// AstraTwoEnd: independent bidirectional construction on the joint assignment relaxation.
// Build from phase12/: g++ -std=c++17 -O3 -march=native AstraTwoEnd.cpp -o twoend
// No external witnesses are used; old/AstraJoint.cpp is an unchanged mathematical-model dependency.
#include "primal_model.hpp"
namespace twoend {
using namespace routing;
using astra_inc::Assignment;
using astra_primal::JointModel;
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
static long long built=0,failed=0,nodes=0;
static double bound=100;

double objective(const Sol &s){
    if(s.bill>capB)return -1e300;
    if(Q+s.arcs.gain<=0)return -1e299;
    return log(double(Q+s.arcs.gain))-double(s.bill)/capB-double(s.arcs.risk)/500000;
}
bool offer(const Perm &p){
    Sol z=eval(p);
    if(z.bill>capB)return false;
    double v=objective(z);
    if(best.empty()||v>bestLog+1e-13){best=p;bestLog=v;bestBill=z.bill;return true;}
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
// Joint model has fixed root matrices. The only additional cost for each
// branch is its realized arc/slot charge plus the two exact forced losses.
template<class Model>
Result descend(Model &m, int policy,int noisy){
    Assignment A=m.arcInit,D=m.slotInit;
    State s;
    I cumloss=0;
    while(s.l<=s.r){
        ++nodes;
        if(sec()>stopTime-.08)return {};
        auto [T,U]=s.hall();
        if(T<0||U>=n){++failed;return {};}
        // All left branches use one reverse arc tree / one forward slot tree.
        // All right branches use one forward arc tree / one forward slot tree.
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
                // penalty uses a wide finite sentinel for impossible matches.
                if(al>=(1LL<<56)||dl>=(1LL<<56))continue;
                I wa=(*A.matrix)(a,b),wd=(*D.matrix)(j,t);
                if(ea<=-(1LL<<56)||ed<=-(1LL<<56)||wa<=-(1LL<<56)||wd<=-(1LL<<56))continue;
                if(ea>wa||ed>wd)throw runtime_error("actual charge above relaxation");
                I loss=al+dl+(wa-ea)+(wd-ed);
                if(loss<0)throw runtime_error("negative forced loss");
                // Pure loss is the first policy. Other policies add a heuristic
                // budget-regret ordering penalty only; these are not certificates.
                double key=double(loss);
                double burden=double(rev?s.dr[j]:s.dl[j])/capB;
                if(policy>=2)key+=scaleUnit()*burden*(policy==2?1.:3.);
                if(noisy)key+=scaleUnit()*(.00035+noisy*.0001)*(-log(random01()));
                cands[rev].push_back({j,loss,ea,ed,key,bool(rev)});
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
        Candidate p=cands[side][0];int j=p.j;
        int a=side?j:s.li,b=side?s.ri:j,t=side?s.r:s.l;
        if(!A.force(a,b,side?arR:arL)||!D.force(j,t,side?dsR:dsL)){++failed;return {};}
        cumloss+=p.loss;
        s.choose(j,side);
    }
    // The one unmatched arc connects the two constructed segments.
    int ss=s.li==n?0:s.lsum-c.O[s.li];
    I ea=m.arcActual(s.li,s.ri,ss);
    if(ea<=-(1LL<<56)){++failed;return {};}
    cumloss+=A.score-ea;
    Perm p=s.complete();
    ++built;
    if(eval(p).bill>capB){++failed;return {};}
    offer(p);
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
                    auto out=descend(m,k%4,k<4?0:k%6+1);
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
        <<" nodes="<<nodes<<" elapsed="<<sec()<<"\n";
    return best.empty()?3:0;
}
