// One pending task per true chain. Full Bellman DP on this restricted family.
#define main arc_hist
#include "../../../old/AstraJoint.cpp"
#undef main
#include "../../../phase12/chain_pair_budget.hpp"
#include <sys/resource.h>
namespace carry{
using namespace routing;
constexpr int MaxK=16;
using Mask=unsigned;
struct Level{ L d[MaxK]; Mask active; };
chainpair::Model cover;
int k,H,npoint[Max][MaxK];ofstream geo;
L wt[Max][Max],o[Max],fee[Max];
int lo[Max],hi[Max];
L signedRound(Z p,Z d){return (p>=0?(p+d/2)/d:-((-p+d/2)/d));}
inline int idx(Mask M,int a){Mask z=1u<<a;return (M&(z-1))|((M&-2u*z)>>1);}
inline int low(Mask M){return __builtin_ctz(M);}
inline long double scoreTrue(const Sol&z){
 return 100.L*(Q+z.arcs.gain)/(Q+100000LL*(n-1))*expl(-(long double)z.bill/capB-(long double)z.arcs.risk/500000);
}
Seq best;Sol ref;long double bestScore;long long cells=0,labels=0;int passes=0,over=0;
L scalarMax=0,reference=0;double firstOffset=0;
L solve(const Seq&anchor,bool reverse,bool stat,double deadline){
 Seq seq=anchor;
 if(reverse)std::reverse(seq.begin(),seq.end());
 H=Q+eval(anchor).arcs.gain;
 if(H<10000)return -1;
 for(int i=0;i<n;i++){
  lo[i]=reverse?n-1-Hi[i]:Lo[i];hi[i]=reverse?n-1-Lo[i]:Hi[i];
  o[i]=reverse?job[i].fee:job[i].tok;fee[i]=reverse?job[i].tok:job[i].fee;
  for(int j=0;j<n;j++){
    auto g=reverse?arc[j][i]:arc[i][j];
    wt[i][j]=signedRound(Z(capB)*(Z(500000)*g.gain-Z(H)*g.risk),Z(H)*500000);
  }
 }
 reference=0;L already=0;int last=n;
 for(int i:seq){reference+=wt[last][i]-already*fee[i];already+=o[i];last=i;}
 int full=1<<k,half=full/2;
 vector<Level> layer[2];for(auto&d:layer)d.resize(full);
 vector<uint64_t> trace(size_t(n)*half);
 vector<L> misses(full);
 int current[MaxK],prior[MaxK];fill_n(current,k,n);fill_n(prior,k,n);
 Mask seen=0;L total=0;
 layer[0][0].active=1;layer[0][0].d[0]=0;
 if(stat)firstOffset=sec();
 for(int t=0;t<n;t++){
    if(!(t&3)&&sec()>deadline)return -1;
    int item=seq[t],a=cover.lane[item];Mask A=1u<<a;
    auto prev=layer[t&1].data(),next=layer[1-(t&1)].data();
    L up[MaxK],down[MaxK],w[MaxK][MaxK];Mask need[MaxK]{};
    for(int h=0;h<k;h++){up[h]=wt[current[h]][item];down[h]=wt[prior[h]][item];}
    prior[a]=current[a];current[a]=item;total+=o[item];seen|=A;
    Mask free=seen^A;
    if(geo){for(int b=0;b<k;b++)geo<<int((free>>b)&1)<<" ";geo<<"\n";}
    for(int b=0;b<k;b++){
      npoint[t][b]=current[b];
      if(!(seen>>b&1))continue;
      for(int h=0;h<k;h++){
         w[b][h]=wt[current[h]][current[b]];
         if(current[h]!=n&&(reverse?succs[current[b]][current[h]]:preds[current[b]][current[h]]))need[b]|=1u<<h;
      }
    }
    // Unchanged lanes keep their last pending task. Recompute only subset sums
    // for masks containing the newly scanned lane, which is never in 'free'.
    for(Mask M=free;;M=(M-1)&free){
      misses[M|A]=misses[M]+o[item];
      auto &u=prev[M];auto &v=next[M];next[M|A]=u;
      Mask live=0;uint64_t parent=0;
      const int r=t-__builtin_popcount(M);L tokens=total-misses[M];
      if(u.active && r>=lo[item]&&r<=hi[item]&&!(need[a]&M)){
        L z=LLONG_MIN;int win=-1;
        if(!r){z=0;win=0;}
        else for(Mask x=u.active;x;x&=x-1){
           int h=low(x);L y=u.d[h]+((M>>h&1)?down[h]:up[h]);
           if(y>z)z=y,win=h;
        }
        v.d[a]=z-(tokens-o[item])*fee[item];live|=A;parent|=uint64_t(win)<<(4*a);
      }
      for(Mask s=free^M;s;s&=s-1){
        int b=low(s),j=current[b];auto&origin=next[M|(1u<<b)];
        if(!origin.active||r<lo[j]||r>hi[j]||(need[b]&M))continue;
        L z=LLONG_MIN;int win=-1;
        for(Mask x=origin.active;x;x&=x-1){
           int h=low(x);L y=origin.d[h]+w[b][h];
           if(y>z)z=y,win=h;
        }
        v.d[b]=z-(tokens-o[j])*fee[j];live|=1u<<b;parent|=uint64_t(win)<<(4*b);
      }
      v.active=live;
      trace[size_t(t)*half+idx(M,a)]=parent;
      if(live){cells++;labels+=__builtin_popcount(live);}
      if(!M)break;
    }
 }
 auto&tail=layer[n&1][0];L high=LLONG_MIN;
 for(Mask x=tail.active;x;x&=x-1){
    int b=low(x);L opt=tail.d[b];high=max(high,opt);
    int t=n-1,r=n;Mask M=0;Seq candidate(n);
    while(t>=0){
      int a=cover.lane[seq[t]];
      if(M>>a&1){M^=1u<<a;--t;continue;}
      int prev=trace[size_t(t)*half+idx(M,a)]>>(4*b)&15;
      candidate[--r]=npoint[t][b];
      if(a==b)--t;else M|=1u<<b;
      b=prev;
    }
    if(r||M)throw logic_error("trace");
    L sc=0,u=0;int h=n;
    for(int j:candidate){sc+=wt[h][j]-u*fee[j];u+=o[j];h=j;}
    if(opt!=sc)throw logic_error("wrong Bellman value");
    if(reverse)std::reverse(candidate.begin(),candidate.end());
    auto e=eval(candidate);
    if(e.bill==INF)throw logic_error("bad decoded route");
    if(e.bill>capB){over++;continue;}
    long double val=scoreTrue(e);
    if(val>bestScore)best=candidate,bestScore=val;
 }
 if(high<reference)throw logic_error("missing reference");
 scalarMax=high;passes++;return high-reference;
}
int run(int ac,char**av){
 AstraTextReader in;if(ac<2||!in.load()||!in.finish())return 2;
 Seq anchor(n);ifstream f(av[1]);for(auto&i:anchor){if(!(f>>i)||i<1||i>n)return 2;--i;}
 ref=eval(anchor);if(ref.bill>capB)return 2;
 best=anchor;bestScore=scoreTrue(ref);cover.build();k=cover.chains.size();if(k>MaxK||Q+ref.arcs.gain<10000)return 3;
 if(ac>4){geo.open(av[4]);for(int i=0;i<n;i++)geo<<cover.lane[i]<<" ";geo<<"\n";}
 int mode=ac>2?stoi(av[2]):0;double lim=ac>3?stod(av[3]):3.95;
 L first=solve(anchor,mode&1,true,lim),second=-1;
 if(mode>=2&&first>=0&&sec()<lim)second=solve(best,!(mode&1),false,lim);
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(15)<<"{\"n\":"<<n<<",\"k\":"<<k<<",\"score\":"<<bestScore<<",\"ref\":"<<scoreTrue(ref)<<",\"gain\":"<<bestScore-scoreTrue(ref)<<",\"ready\":"<<firstOffset<<",\"sec\":"<<sec()<<",\"rss\":"<<ru.ru_maxrss<<",\"passes\":"<<passes<<",\"over\":"<<over<<",\"sets\":"<<cells<<",\"labels\":"<<labels<<",\"first\":"<<first<<",\"second\":"<<second<<",\"reference\":"<<reference<<",\"maximum\":"<<scalarMax<<"}\n";
 for(int t=0;t<n;t++)cout<<best[t]+1<<(t+1==n?'\n':' ');return 0;
}
}
int main(int ac,char**av){return carry::run(ac,av);}
