// Rank-coupled matching donor / inversion witness reassembly.
// CLI: ./rank_recombine incumbent.out [seconds=1.95] [seed=15076213] [mode=1]
// mode 0: unpriced rank donor, 1: integer slack diffusion donor,
// 2: rank-blind insertion estimate control. All share reassembly DP.
// Warm diagnostic: the incumbent must be generated from the same input;
// seed generation time is not included and results are not end-to-end scores.
#include "singleton_rank_joint.hpp"
namespace recomb {
using namespace astra_rank_diffusion;
mt19937_64 rng(15076213);
double deadline=1.95;
Seq best;Sol bestsol;double bestscore=-1;
long long tested=0,valid=0,accepted=0,dpRuns=0,dpComplete=0,dpWins=0,cycleOffers=0,cyclesTotal=0,witnessRuns=0;
bool offer(Seq p){
    ++tested;Sol x=eval(p);if(x.bill>capB)return false;++valid;
    double s=score(x);if(s>bestscore+1e-12){bestscore=s;bestsol=x;best=move(p);++accepted;return true;}return false;
}
struct Block {int l,r,h,t;I64 o=0,p=0;};
// Complete scalar block-region DP, one label under fixed tangent.
// Real bill lower bounds are safe; one-label resource compression is
// heuristic under hard budget and does not prove nonlinear optimality.
bool reorder(Seq cuts,const Seq&origin,double eta,double stop){
    cuts.push_back(0);cuts.push_back(n);sort(cuts.begin(),cuts.end());cuts.erase(unique(cuts.begin(),cuts.end()),cuts.end());
    int k=cuts.size()-1;if(k<2||k>14||sec()>=stop)return false;
    ++dpRuns;
    Sol old=eval(origin);
    vector<Block>b(k);I64 base=old.bill;L baseG=old.arcs.gain,baseR=old.arcs.risk;
    for(int i=0;i<k;++i){
        auto&z=b[i];z.l=cuts[i];z.r=cuts[i+1];z.h=origin[z.l];z.t=origin[z.r-1];
        for(int t=z.l;t<z.r;++t){z.o+=job[origin[t]].tok;z.p+=job[origin[t]].fee;}
        for(int j=0;j<i;++j)base-=b[j].o*z.p;
        if(i){baseG-=arc[b[i-1].t][z.h].gain;baseR-=arc[b[i-1].t][z.h].risk;}
    }
    int S=1<<k,F=S-1;
    vector<I64> O(S),P(S),minpair(S),lb(S);
    for(int m=1;m<S;++m){
        int j=__builtin_ctz((unsigned)m),a=m&(m-1);
        O[m]=O[a]+b[j].o;P[m]=P[a]+b[j].p;I64 z=minpair[a];
        for(int r=a;r;r&=r-1){int i=__builtin_ctz((unsigned)r);z+=min(b[i].o*b[j].p,b[j].o*b[i].p);}
        minpair[m]=z;
    }
    for(int m=0;m<S;++m)lb[m]=O[m]*P[F^m]+minpair[F^m];
    const double H=max<L>(1,Q+old.arcs.gain);
    struct Label{double value=-1e100;I64 cost=INF;int8_t prev=-1;};
    vector<Label>dp(size_t(S)*k);
    auto at=[&](int m,int i)->Label&{return dp[size_t(m)*k+i];};
    for(int i=0;i<k;++i)if(base+lb[1<<i]<=capB)at(1<<i,i)={0.,0,-1};
    for(int m=1;m<F;++m){
        if((m&255)==0&&sec()>stop)return false;
        for(int r=m;r;r&=r-1){
            int i=__builtin_ctz((unsigned)r);auto z=at(m,i);if(z.cost>=INF)continue;
            for(int q=F^m;q;q&=q-1){
                int j=__builtin_ctz((unsigned)q),nm=m|(1<<j);
                I64 dc=O[m]*b[j].p,c=z.cost+dc;if(base+c+lb[nm]>capB)continue;
                auto a=arc[b[i].t][b[j].h];
                double v=z.value+a.gain/H-a.risk/500000.-eta*double(dc)/capB;
                auto&y=at(nm,j);if(v>y.value+1e-15||(abs(v-y.value)<1e-15&&c<y.cost))y={v,c,int8_t(i)};
            }
        }
    }
    ++dpComplete;bool improved=false;
    for(int i=0;i<k;++i)if(at(F,i).cost<INF){
        Seq order;int m=F,j=i;
        for(;m;){order.push_back(j);int prev=at(m,j).prev;m^=1<<j;j=prev;}
        reverse(order.begin(),order.end());
        Seq p;p.reserve(n);for(int j:order)p.insert(p.end(),origin.begin()+b[j].l,origin.begin()+b[j].r);
        auto s=eval(p);if(s.bill!=base+at(F,i).cost)throw logic_error("block bill identity");
        improved|=offer(move(p));
    }
    if(improved)++dpWins;return improved;
}
Seq successor(const Seq&p){
    Seq a(n+1,n);a[n]=p.front();for(int t=0;t+1<n;++t)a[p[t]]=p[t+1];return a;
}
Seq route(const Seq&a){
    Seq p;int j=a[n];bitset<Max>seen;
    while(j!=n&&int(p.size())<n&&!seen[j]){p.push_back(j);seen.set(j);j=a[j];}
    if(j!=n||int(p.size())!=n)return {};return p;
}
struct Cycle{Seq rows,cuts;L delta=0;};
vector<Cycle> cycles(const Seq&p,const Match&A){
    Seq a=successor(p),own(n+1),cut(n+1);
    for(int i=0;i<=n;++i)own[a[i]]=i;
    cut[n]=0;for(int t=0;t<n;++t)cut[p[t]]=t+1;
    bitset<Max+1>seen;vector<Cycle>c;
    for(int i=0;i<=n;++i)if(!seen[i]){
        Cycle z;
        for(int j=i;!seen[j];j=own[A.mate[j]]){seen.set(j);z.rows.push_back(j);z.cuts.push_back(cut[j]);z.delta+=A.w[j][A.mate[j]]-A.w[j][a[j]];}
        if(z.rows.size()>1)c.push_back(move(z));
    }
    sort(c.begin(),c.end(),[](auto&a,auto&b){return a.delta>b.delta;});
    cyclesTotal+=c.size();return c;
}
unique_ptr<Match> blindMatch(const Seq&p){
    auto A=make_unique<Match>(n+1);vector<int>pos(n+1);pos[n]=-1;
    vector<L>op(n+1),pp(n+1);
    const L H=max<L>(1,Q+eval(p).arcs.gain);
    for(int t=0;t<n;++t){pos[p[t]]=t;op[t+1]=op[t]+job[p[t]].tok;pp[t+1]=pp[t]+job[p[t]].fee;}
    for(int i=0;i<=n;++i)for(int j=0;j<=n;++j)if(i!=j){
        L g=upward(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk,cost=0;
        if(j<n){
            int a=pos[i]+1,b=pos[j];
            if(a<b)cost=job[j].tok*(pp[b]-pp[a])-job[j].fee*(op[b]-op[a]);
            if(a>b+1)cost=job[j].fee*(op[a]-op[b+1])-job[j].tok*(pp[a]-pp[b+1]);
        }
        A->w[i][j]=g-downward(Z(T)*max<L>(0,cost),capB);
    }
    A->solve();return A;
}
void donorPass(const Seq&p,const Match&A,const vector<Cycle>&cs,double stop){
    Seq a=successor(p);
    auto tryset=[&](const Seq& set){
        Seq w=a;for(int z:set)for(int j:cs[z].rows)w[j]=A.mate[j];
        auto q=route(w);++cycleOffers;if(!q.empty())offer(move(q));
    };
    int k=cs.size(),m=min(16,k);
    for(int i=0;i<m&&sec()<stop;++i){
        tryset({i});for(int j=0;j<i&&sec()<stop;++j){tryset({j,i});for(int l=0;l<j&&sec()<stop;++l)tryset({l,j,i});}
    }
    for(int t=0;t<80&&k&&sec()<stop;++t){
        Seq set;for(int z=0;z<k;++z)if(rng()%4==0)set.push_back(z);
        if(!set.empty())tryset(set);
    }
}
vector<pair<L,int>> pressure(const Seq&p,const Joint* m){
    vector<pair<L,int>> weak;
    L H=max<L>(1,Q+eval(p).arcs.gain);
    for(int t=1;t<n;++t){
       int i=p[t-1],j=p[t];L z;
       if(m)z=-m->A->u[i]-m->A->v[j]-m->rankWeight(i,j,t-1);
       else z=-upward(Z(T)*arc[i][j].gain,H)+T/500000*arc[i][j].risk;
       weak.push_back({z,t});
    }
    sort(weak.rbegin(),weak.rend());return weak;
}
// An exact rank resource violation identifies expensive cross-boundary
// membership exchanges: a before i->j with high Δ and b after it with
// low Δ. The pair need not be a locally improving swap; free whole blocks
// around both so true objective can keep favorable within-block arcs.
void addWitness(const Seq&p,int t,Seq&cuts,int width){
    if(t<=0||t>=n)return;
    int i=p[t-1],j=p[t];I64 O=job[i].tok+job[j].tok,P=job[i].fee+job[j].fee;
    vector<pair<I64,int>>left,right;
    for(int a=0;a<t-1;++a){int k=p[a];left.push_back({P*job[k].tok-O*job[k].fee,a});}
    for(int a=t+1;a<n;++a){int k=p[a];right.push_back({P*job[k].tok-O*job[k].fee,a});}
    sort(left.rbegin(),left.rend());sort(right.begin(),right.end());
    for(int k=0;k<width&&k<(int)left.size()&&k<(int)right.size()&&left[k].first>right[k].first;++k){
        int a=left[k].second,b=right[k].second;
        cuts.push_back(a);cuts.push_back(a+1);cuts.push_back(b);cuts.push_back(b+1);
    }
    cuts.push_back(t);
}
int run(int argc,char**argv){
    if(argc<2)return 2;
    AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
    deadline=argc>2?atof(argv[2]):1.95;if(argc>3)rng.seed(stoull(argv[3]));
    int mode=argc>4?atoi(argv[4]):1;
    Seq p(n);ifstream f(argv[1]);for(int&i:p){if(!(f>>i)||i<1||i>n)return 2;--i;}
    if(!offer(p))return 3;double initial=bestscore;
    Joint mdl;unique_ptr<Match>blind;
    if(!mdl.supported()||n<3){for(int i:best)cout<<i+1<<" ";cout<<"\n";return 0;}
    if(mode==2)blind=blindMatch(p);
    else{
        L mu=double(capB-bestsol.bill)*invB<.025?3*M:M;
        if(!mdl.build(p,mu,24))return 4;
        if(mode==1)mdl.iterate(100,min(deadline*.48,deadline-.22));
    }
    auto& A=mode==2?*blind:*mdl.A;const Joint* m=mode==2?nullptr:&mdl;
    auto cs=cycles(p,A);
    donorPass(p,A,cs,min(deadline-.12,sec()+.04));
    // A cut cycle is a global interaction proposal. Test each complete
    // small cycle, larger cycle fragments and pairs of small cycles.
    for(int t=0;t<(int)cs.size()&&sec()<deadline-.06;++t){
        const auto& cc=cs[t].cuts;
        for(int q=0;q<(int)cc.size()&&sec()<deadline-.06;q+=10){
            Seq cuts;for(int r=q;r<min(q+11,(int)cc.size());++r)cuts.push_back(cc[r]);
            Seq orig=best;
            // Map cut identities from original donor witness to task
            // boundaries in current incumbent (if an earlier offer won).
            vector<int>pos(n);for(int k=0;k<n;++k)pos[orig[k]]=k;
            for(int&z:cuts)if(z>0&&z<n)z=pos[p[z-1]]+1;
            reorder(cuts,orig,1.,min(deadline-.025,sec()+.06));
        }
    }
    int trials=0;
    while(sec()<deadline-.055&&n>2){
        Seq orig=best;auto weak=pressure(orig,m);if(weak.empty())break;
        Seq cuts;
        int wid=min<int>(weak.size(),max(5,n/4));
        int t=weak[trials%3==0?trials/3%wid:rng()%wid].second;
        if(mode!=2){addWitness(orig,t,cuts,trials%2+1);++witnessRuns;}
        else{cuts.push_back(t);cuts.push_back(t-1);cuts.push_back(t+1);}
        // Fill a few neighboring / independent frustrated boundaries.
        while(cuts.size()<10){int z=weak[rng()%wid].second;if(find(cuts.begin(),cuts.end(),z)==cuts.end())cuts.push_back(z);else if(wid<12)break;}
        if(cuts.size()>12)cuts.resize(12);
        double eta=1.;
        if(double(capB-bestsol.bill)*invB<.015)eta=trials%3==0?1:trials%3==1?4:12;
        reorder(cuts,orig,eta,min(deadline-.022,sec()+.08));++trials;
    }
    for(int i:best)cout<<i+1<<" ";cout<<"\n";
    cerr<<setprecision(13)<<"initial="<<initial<<" final="<<bestscore<<" gain="<<bestscore-initial
        <<" tested="<<tested<<" valid="<<valid<<" accepted="<<accepted-1<<" cycles="<<cyclesTotal<<" donorOffers="<<cycleOffers
        <<" dpRuns="<<dpRuns<<" dpComplete="<<dpComplete<<" dpWins="<<dpWins<<" witnessRuns="<<witnessRuns
        <<" sweeps="<<mdl.sweeps<<" sec="<<sec()<<"\n";
    return 0;
}
}
int main(int argc,char**argv){try{return recomb::run(argc,argv);}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 5;}}
