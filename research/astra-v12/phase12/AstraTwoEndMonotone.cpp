// AstraTwoEnd: independent bidirectional construction on the joint assignment relaxation.
// Build from phase12/: g++ -std=c++17 -O3 -march=native AstraTwoEnd.cpp -o twoend
// No external witnesses are used; old/AstraJoint.cpp is an unchanged mathematical-model dependency.
#include "twoend_monotone_model.hpp"
namespace twoend {
using namespace routing;
using astra_inc::Assignment;
using JointModel=astra_primal::MonotoneJointModel;
using I = long long;
using Bits = std::bitset<Max>;
using Perm = std::vector<int>;
static I minpair[Max][Max], leftExtra[Max][Max], rightExtra[Max][Max];
static I initialLB, initialL[Max], initialR[Max];
static double stopTime=3.95;
static uint64_t rs=15076213;
uint32_t rand32(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return uint32_t(rs>>16);}
double random01(){return (rand32()+.5)/4294967296.;}
static Perm best;
static double bestLog=-1e300;
static I bestBill=INF;
static I bestLower=0;
static long long built=0,failed=0,nodes=0;
static double bound=100;
static bool pairLookahead=false;

double objective(const Sol &s){
    if(s.bill>capB)return -1e300;
    if(Q+s.arcs.gain<=0)return -1e299;
    return log(double(Q+s.arcs.gain))-double(s.bill)/capB-double(s.arcs.risk)/500000;
}
bool offer(const Perm &p){
    Sol z=eval(p);
    if(z.bill>capB)return false;
    double v=objective(z);
    if(best.empty()||v>bestLog+1e-13){best=p;bestLog=v;bestBill=z.bill; if(Q+z.arcs.gain>0)bestLower=exact::exponential(Q+z.arcs.gain,Q+100000LL*(n-1),-Z(z.bill)*500000-Z(capB)*z.arcs.risk,Z(capB)*500000).lo;return true;}
    return false;
}
void pairInit(){
    initialLB=fixedBill;
    for(int i=0;i<n;i++){initialL[i]=initialR[i]=0;}
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        I a=job[i].tok*job[j].fee,b=job[j].tok*job[i].fee;
        bool ij=preds[j][i]||Hi[i]<=Lo[j],ji=preds[i][j]||Hi[j]<=Lo[i];
        if(ij&&ji)throw runtime_error("inconsistent forced pair");
        I z=ij?a:ji?b:min(a,b);
        initialLB+=z;minpair[i][j]=minpair[j][i]=z;
        // The unavailable direction is never selected at a legal extension.
        leftExtra[i][j]=a-z;rightExtra[i][j]=b-z;
        leftExtra[j][i]=b-z;rightExtra[j][i]=a-z;
        initialL[i]+=a-z;initialR[i]+=b-z;
        initialL[j]+=b-z;initialR[j]+=a-z;
    }
}
struct State{
    Bits left,right,rest;
    Perm lp,rp;
    I dl[Max],dr[Max],lb;
    int l=0,r,li,ri;
    int lsum=0,rsum=0;
    State():r(n-1),li(n),ri(n),lb(initialLB){
        for(int i=0;i<n;i++)rest[i]=true,dl[i]=initialL[i],dr[i]=initialR[i];
        lp.reserve(n);rp.reserve(n);
    }
    pair<int,int> hall() const{
        int hd[Max]={},rel[Max]={};
        for(int i=rest._Find_first();i<n;i=rest._Find_next(i)){
            if(Hi[i]<l||Lo[i]>r)return {-1,n};
            hd[min(Hi[i],r)]++;rel[max(Lo[i],l)]++;
        }
        int z=0,T=-1,U=n;
        for(int t=l;t<=r;t++){
            z+=hd[t];
            if(z>t-l+1)return {-1,n};
            if(z==t-l+1 && T==-1)T=t;
        }
        z=0;
        for(int t=r;t>=l;t--){
            z+=rel[t];
            if(z>r-t+1)return {-1,n};
            if(z==r-t+1 && U==n)U=t;
        }
        return {T,U};
    }
    bool allowed(int j,bool rev,int T,int U)const{
        if(!rest[j])return false;
        if(!rev)return Lo[j]<=l&&Hi[j]>=l&&min(Hi[j],r)<=T&&(preds[j]&~left).none()&&lb+dl[j]<=capB;
        return Lo[j]<=r&&Hi[j]>=r&&max(Lo[j],l)>=U&&(succs[j]&~right).none()&&lb+dr[j]<=capB;
    }
    void choose(int j,bool rev){
        if(!rev){
            lb+=dl[j];left[j]=1;lp.push_back(j);li=j;l++;lsum+=c.O[j];
        }else{
            lb+=dr[j];right[j]=1;rp.push_back(j);ri=j;r--;rsum+=c.O[j];
        }
        rest[j]=0;
        for(int i=rest._Find_first();i<n;i=rest._Find_next(i)){
            dl[i]-=leftExtra[i][j];dr[i]-=rightExtra[i][j];
        }
    }
    Perm complete()const{
        Perm p=lp;p.insert(p.end(),rp.rbegin(),rp.rend());return p;
    }
};
// Cheap guaranteed-geometry constructors that keep a strict pairwise budget bound.
// They do not guarantee budget-feasible completion on arbitrary hard instances.
void fallback(int trials){
    for(int k=0;k<trials && sec()<min(.65,stopTime-.1);k++){
        State s;bool ok=true;
        while(s.l<=s.r){
            auto [T,U]=s.hall();
            int j=-1;bool side=false;double v=1e300;
            for(int q=s.rest._Find_first();q<n;q=s.rest._Find_next(q))for(int rev=0;rev<(k==0?1:2);rev++){
                if(!s.allowed(q,rev,T,U))continue;
                I delta=rev?s.dr[q]:s.dl[q];
                int e=rev?arc[q][s.ri].gain:arc[s.li][q].gain;
                int risk=rev?arc[q][s.ri].risk:arc[s.li][q].risk;
                // k=0 pure bill regret; other deterministic/random tie breaks.
                
                double score=double(delta)*n/capB;
                if(k%4==1)score+=.04*double(rev?n-1-Lo[q]:Hi[q])/n;
                if(k%4==2)score-=.15*(e/100000.-risk/1000.*.12);
                if(k%4==3)score-=.30*(e/100000.-risk/1000.*.12);
                if(k)score+=random01()*.008;
                if(score<v){v=score;j=q;side=rev;}
            }
            if(j<0){ok=false;break;}s.choose(j,side);
        }
        if(ok)offer(s.complete());
    }
}
double scaleUnit();
struct Candidate{int j;I loss,actualA,actualD;double key;bool rev;};

struct Result{
    Perm path;
    I loss=0;
    bool complete=false;
};
struct Branch {
    State s;
    Assignment A,D;
    astra_inc::Tree ta,td;
    vector<I> hist;
    Branch(const State &ss,const Assignment &aa,const Assignment &dd,
           const astra_inc::Tree &ax,const astra_inc::Tree &dx,const vector<I>&h)
        :s(ss),A(aa),D(dd),ta(ax),td(dx),hist(h){}
};
struct Fork {
    shared_ptr<Branch> parent;
    Candidate cand;
    I loss;
    int depth;
};
static vector<Fork> frontier;
static vector<I> referenceLoss;
static I referenceTotal=(1LL<<60);
static long long forksQueued=0,forksPlayed=0,pruned=0,dropped=0;
double priority(const Fork&f){
    I estimated=0;
    if(!referenceLoss.empty())estimated=referenceLoss[min<int>(f.depth,referenceLoss.size()-1)];
    return double(f.loss-estimated);
}
void enqueue(Fork f){
    constexpr int MAX_FRONTIER=350; // bounded memory; hence heuristic
    if(frontier.size()<MAX_FRONTIER){frontier.push_back(move(f));++forksQueued;return;}
    auto w=max_element(frontier.begin(),frontier.end(),[](const Fork&a,const Fork&b){return priority(a)<priority(b);});
    if(priority(f)<priority(*w)){*w=move(f);++forksQueued;}
    ++dropped;
}
template<class Model>
bool cannotImprove(const Model&m,I loss){
    if(bestLower<=0)return false;
    // Compare rigorous integer-rounded endpoints; no floating pruning.
    I lo=bestLower;
    I hi=exact::ub(m.H,m.rootTop-loss+m.constant);
    return hi<=lo;
}
// Candidate choice uses exact bound loss; side and queue order are heuristic.
template<class Model>
Result descend(Model &m, int policy,int noisy,bool saveForks, optional<Fork> seed={}){
    Assignment A=m.arcInit,D=m.slotInit;
    State s;
    vector<I> hist{0};
    I cumloss=0;
    if(seed){
        auto &b=*seed->parent;
        A=b.A;D=b.D;s=b.s;hist=b.hist;
        auto &p=seed->cand;int j=p.j;
        int a=p.rev?j:s.li,c0=p.rev?s.ri:j,t=p.rev?s.r:s.l;
        if(!A.force(a,c0,b.ta)||!D.force(j,t,b.td)){++failed;return {};}
        s.choose(j,p.rev);cumloss=seed->loss;hist.push_back(cumloss);
    }
    while(s.l<=s.r){
        ++nodes;
        if(sec()>stopTime-.10)return {};
        auto [T,U]=s.hall();
        if(T<0||U>=n){++failed;return {};}
        auto arL=A.reverse(s.li),arR=A.forward(s.ri);
        auto dsL=D.forward(s.l),dsR=D.forward(s.r);
        vector<Candidate> cands[2];
        for(int j=s.rest._Find_first();j<n;j=s.rest._Find_next(j)){
            for(int rev=0;rev<2;rev++){
                if(!s.allowed(j,rev,T,U))continue;
                int a=rev?j:s.li,b=rev?s.ri:j,t=rev?s.r:s.l;
                int ss=rev?c.tot-s.rsum-c.O[j]:s.li==n?0:s.lsum-c.O[s.li];
                int sj=rev?ss:s.lsum;
                I ea=m.arcActual(a,b,ss),ed=m.slotActual(j,t,sj);
                I al=A.penalty(a,b,rev?arR:arL),dl=D.penalty(j,t,rev?dsR:dsL);
                if(al>=(1LL<<56)||dl>=(1LL<<56))continue;
                I wa=(*A.matrix)(a,b),wd=(*D.matrix)(j,t);
                if(ea<=-(1LL<<56)||ed<=-(1LL<<56)||wa<=-(1LL<<56)||wd<=-(1LL<<56))continue;
                if(ea>wa||ed>wd)throw runtime_error("actual charge above relaxation");
                I loss=al+dl+(wa-ea)+(wd-ed);
                if(loss<0)throw runtime_error("negative forced loss");
                double key=double(loss);
                double burden=double(rev?s.dr[j]:s.dl[j])/capB;
                if(policy>=2)key+=scaleUnit()*burden*(policy==2?1.:3.);
                if(noisy)key+=scaleUnit()*(.00035+noisy*.0001)*(-log(random01()));
                cands[rev].push_back({j,loss,ea,ed,key,bool(rev)});
            }
        }
        if(pairLookahead&&s.l<s.r){
            // All-candidate two-event lower charge using a SINGLE parent's
            // duals. Two selected arcs/slots have distinct matching rows/cols;
            // their reduced losses may be added, then minimized over k.
            for(int rev=0;rev<2;rev++){
                auto &cv=cands[rev];
                for(auto &p:cv){
                    int j=p.j,a=rev?j:s.li,b=rev?s.ri:j,t=rev?s.r:s.l;
                    int sj=rev?c.tot-s.rsum-c.O[j]:s.lsum;
                    I first=A.u[a]+A.v[b]-p.actualA+D.u[j]+D.v[t]-p.actualD;
                    I second=(1LL<<60);
                    int t2=t+(rev?-1:1);
                    Bits avail=rev?s.right:s.left;avail.set(j);
                    for(int k=s.rest._Find_first();k<n;k=s.rest._Find_next(k)){
                        if(k==j||Lo[k]>t2||Hi[k]<t2)continue;
                        if(rev?(succs[k]&~avail).any():(preds[k]&~avail).any())continue;
                        I more=rev?s.dr[j]+s.dr[k]-rightExtra[k][j]:s.dl[j]+s.dl[k]-leftExtra[k][j];
                        if(s.lb+more>capB)continue;
                        int x=rev?k:j,y=rev?j:k;
                        I wa=(*A.matrix)(x,y),wd=(*D.matrix)(k,t2);
                        if(wa<=-(1LL<<56)||wd<=-(1LL<<56))continue;
                        I optimistic=A.u[x]+A.v[y]-wa+D.u[k]+D.v[t2]-wd;
                        if(optimistic>=second)continue;
                        int sk=rev?sj-c.O[k]:sj+c.O[j],sx=rev?sk:sj;
                        I ea=m.arcActual(x,y,sx),ed=m.slotActual(k,t2,sk);
                        if(ea<=-(1LL<<56)||ed<=-(1LL<<56))continue;
                        I actual=A.u[x]+A.v[y]-ea+D.u[k]+D.v[t2]-ed;
                        second=min(second,actual);
                    }
                    if(second==(1LL<<60)){p.key=1e300;continue;}
                    I look=max(p.loss,first+second);
                    // This is a condition bound, not an exact two-row charge.
                    p.key+=double(look-p.loss);
                }
                cv.erase(remove_if(cv.begin(),cv.end(),[](const Candidate&p){return p.key>=1e299;}),cv.end());
            }
        }
        auto cmp=[](const Candidate& a,const Candidate& b){return a.key<b.key;};
        for(auto &v:cands)sort(v.begin(),v.end(),cmp);
        int side;
        if(cands[0].empty()&&cands[1].empty()){++failed;return {};}
        if(cands[0].empty())side=1;
        else if(cands[1].empty())side=0;
        else if(policy==1)side=(s.l+n-1-s.r)&1;
        else{
            auto regret=[](const vector<Candidate> &v){return v.size()==1?1e200:v[1].key-v[0].key;};
            double x=regret(cands[0]),y=regret(cands[1]);
            if(x==y)side=cands[1][0].key<cands[0][0].key;
            else side=y>x;
        }
        auto &v=cands[side];auto &ta=side?arR:arL;auto &td=side?dsR:dsL;
        // Skip only branches whose exact joint bound is already proved below
        // our validated incumbent. The heuristic frontier is not exhaustive.
        int pick=0;
        while(pick<(int)v.size()&&cannotImprove(m,cumloss+v[pick].loss)){++pick;++pruned;}
        if(pick==(int)v.size()){++failed;return {};}
        if(saveForks&&pick+1<(int)v.size()){
            shared_ptr<Branch> cache;
            for(int k=pick+1;k<min<int>(pick+3,v.size());k++){
                I future=cumloss+v[k].loss;
                if(cannotImprove(m,future)){++pruned;continue;}
                if(!cache)cache=make_shared<Branch>(s,A,D,ta,td,hist);
                enqueue({cache,v[k],future,(int)hist.size()});
            }
        }
        Candidate p=v[pick];int j=p.j;
        int a=side?j:s.li,b=side?s.ri:j,t=side?s.r:s.l;
        if(!A.force(a,b,ta)||!D.force(j,t,td)){++failed;return {};}
        cumloss+=p.loss;hist.push_back(cumloss);
        s.choose(j,side);
    }
    int ss=s.li==n?0:s.lsum-c.O[s.li];
    I ea=m.arcActual(s.li,s.ri,ss);
    if(ea<=-(1LL<<56)){++failed;return {};}
    cumloss+=A.score-ea;
    hist.back()=cumloss;
    Perm p=s.complete();++built;
    if(eval(p).bill>capB){++failed;return {};}
    offer(p);
    if(cumloss<referenceTotal){referenceTotal=cumloss;referenceLoss=move(hist);}
    return {p,cumloss,true};
}
double scaleUnit(){return routing::T;}
} // namespace twoend
int main(int argc,char**argv){
    using namespace routing;
    using namespace twoend;
    if(argc>1)stopTime=min(4.05,max(.15,atof(argv[1])));
    if(argc>2)rs=stoull(argv[2])|1;
    int width=argc>3?atoi(argv[3]):8;
    bool single=argc>4&&string(argv[4])=="single";
    pairLookahead=argc>4&&string(argv[4])=="rc";
    AstraTextReader input;if(!input.load()||!input.finish()){cerr<<"bad input\n";return 2;}
    if(n==1){if(eval({0}).bill<=capB)cout<<"1\n";return 0;}
    pairInit();
    try{
        fallback(20);
        if(n<=9){
            Perm p;Bits seen;
            function<void(I64,I64,int)> rec=[&](I64 cost,I64 tok,int last){
                if(p.size()==size_t(n)){offer(p);return;}
                int t=p.size();
                for(int j=0;j<n;j++)if(!seen[j]&&Lo[j]<=t&&t<=Hi[j]&&(preds[j]&~seen).none()){
                    I64 z=cost+tok*job[j].fee;if(z>capB)continue;
                    seen[j]=1;p.push_back(j);rec(z,tok+job[j].tok,j);p.pop_back();seen[j]=0;
                }
            };rec(fixedBill,0,n);
        }else if(sec()<stopTime-.3){
            JointModel m;
            // Only one fitted model is used. Tightness is a deterministic
            // property of the pairwise bill bound, not a data-set fingerprint.
            long long mu=M;
            if(initialLB*100>=capB*97)mu=8*M;
            else if(initialLB*100>=capB*90)mu=3*M;
            bool ok=m.build(best,mu,min(stopTime*.37,stopTime-.45),width);
            if(ok){
                bound=m.ubScore(m.rootTop);
                int k=0;
                while(sec()<stopTime-.15){
                    optional<Fork> f;
                    if(!single&&k%4!=0&&!frontier.empty()){
                        auto it=min_element(frontier.begin(),frontier.end(),[](const Fork&a,const Fork&b){return priority(a)<priority(b);});
                        f=move(*it);*it=move(frontier.back());frontier.pop_back();++forksPlayed;
                        if(cannotImprove(m,f->loss)){++pruned;continue;}
                    }
                    auto out=descend(m,k%4,k<4?0:k%6+1,!single,move(f));
                    ++k;
                    if(single)break;
                    if(k>=40)break;
                }
            }
        }
    }catch(const exception&ex){cerr<<"model failure: "<<ex.what()<<"\n";}
    if(!best.empty()){
        for(int i=0;i<n;i++)cout<<best[i]+1<<(i+1==n?'\n':' ');
    }else cerr<<"no validated feasible route\n";
    cerr<<fixed<<setprecision(10)<<"TWOEND best="<<(best.empty()?0:astra_primal::score(eval(best)))
        <<" root_upper="<<bound<<" bill="<<bestBill<<" built="<<built<<" failed="<<failed
        <<" nodes="<<nodes<<" forks="<<forksQueued<<" played="<<forksPlayed<<" pruned="<<pruned<<" dropped="<<dropped<<" elapsed="<<sec()<<"\n";
    return best.empty()?3:0;
}
