// Strict improvement graph from joint AP exact forcing losses and rank modes.
// Offline diagnosis. n<=500; no assumption that sparse graph is exact TSP.
#include "../phase12/rank_primal_model.hpp"
using namespace routing;
using astra_primal::RankJointModel;
using astra_primal::JointModel;
using I=long long;
static I lossA[Max][Max],lossD[Max][Max],rcD[Max][Max];
static int pos[Max];
static bitset<Max> allowed[Max][Max]; // for arc i->j, ranks of i; dummy rank n
static bool keepArc[Max][Max],keepSlot[Max][Max];
int main(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish()||n<2)return 2;
 try{
  Seq p(n); if(argc>1&&string(argv[1])!="-"){
    ifstream f(argv[1]);for(int&i:p){f>>i;--i;}if(!f)return 2;
  }else{
    iota(p.begin(),p.end(),0);
    while(eval(p).bill>capB&&next_permutation(p.begin(),p.end())){}
  }
  Sol anchor=eval(p);int H=Q+anchor.arcs.gain;if(anchor.bill>capB||H<=0)return 3;
  astra_primal::initPairCost();
  I mu=astra_primal::rootLower*100>=capB*97?8*M:astra_primal::rootLower*100>=capB*90?3*M:M;
  RankJointModel m;
  if(!m.buildCombined(p,mu,1.5,8))return 4;
  I root=m.arcInit.score+m.slotInit.score+m.constant;
  I inc=exact::exponential(H,Q+100000LL*(n-1),-Z(anchor.bill)*500000-Z(capB)*anchor.arcs.risk,Z(capB)*500000).lo;
  I lo=0,hi=64*T;
  // hi is always a certified exclusion threshold for a positive incumbent.
  if(exact::ub(H,root-hi)>inc)hi=128*T;
  if(exact::ub(H,root-hi)>inc)return 5;
  while(lo<hi){I mid=lo+(hi-lo)/2;if(exact::ub(H,root-mid)<=inc)hi=mid;else lo=mid+1;}
  const I limit=lo;
  if(exact::ub(H,root-limit)>inc)throw runtime_error("uncertified threshold");
  // One reverse shortest tree for every row, O(n^3) total.
  size_t a0=0,a1=0,d0=0,d1=0;
  for(int i=0;i<=n;i++){
    auto t=m.arcInit.reverse(i);
    for(int j=0;j<=n;j++){
      I w=(*m.arcMatrix)(i,j);
      lossA[i][j]=m.arcInit.penalty(i,j,t);
      if(w!=astra_inc::FORBIDDEN){++a0;if(lossA[i][j]<limit){++a1;}}
    }
  }
  for(int i=0;i<n;i++){
    auto t=m.slotInit.reverse(i);
    for(int j=0;j<n;j++){
      I w=(*m.slotMatrix)(i,j);
      lossD[i][j]=m.slotInit.penalty(i,j,t);
      rcD[i][j]=w==astra_inc::FORBIDDEN?astra_inc::INF:m.slotInit.u[i]+m.slotInit.v[j]-w;
      if(w!=astra_inc::FORBIDDEN){++d0;if(lossD[i][j]<limit){++d1;keepSlot[i][j]=true;}}
    }
  }
  double forceTime=sec();
  uint64_t rankBefore=0,rankAfter=0,rankStatic=0,arcAfter=0;
  auto can=[&](I base,int i,int j,int t){
    I d=0;
    if(i==n){if(j==n||!keepSlot[j][0])return false;d=lossD[j][0];}
    else if(j==n){if(!keepSlot[i][n-1])return false;d=lossD[i][n-1];}
    else {
      if(!keepSlot[i][t]||!keepSlot[j][t+1])return false;
      d=max({lossD[i][t],lossD[j][t+1],rcD[i][t]+rcD[j][t+1]});
    }
    return d<limit-base;
  };
  int off=(n+1)*m.nb;
  for(const auto&e:graph.edge){
    int i=e.i,j=e.j;
    I w=(*m.arcMatrix)(i,j);
    if(w==astra_inc::FORBIDDEN)continue;
    // exact rank-mode bound and same-root-cell clipping. Bucket pair is
    // unique on a monotonic t scan; arrays avoid per-edge heap allocation.
    static I mode[Max][Max];
    for(int a=0;a<m.nb;a++)for(int b=0;b<m.nb;b++)mode[a][b]=astra_inc::FORBIDDEN;
    m.modes(e,[&](int a,int b,I v){mode[a][b]=min(w,v+m.price[i*m.nb+a]+m.price[off+j*m.nb+b]);});
    int begin=i==n?n:j==n?n-1:max(Lo[i],Lo[j]-1);
    int end=i==n?n:j==n?n-1:min(Hi[i],Hi[j]-1);
    if(i==n)begin=end=n;
    if(j==n)begin=end=n-1;
    for(int t=begin;t<=end;t++){
      if(i!=n&&j!=n){
        int l=max(graph.lo[i][t],graph.lo[j][t+1]-c.O[i]);
        int h=min(graph.hi[i][t],graph.hi[j][t+1]-c.O[i]);
        if(l>h)continue;
      }
      int a=i==n?0:m.rb(t),b=j==n?0:i==n?m.rb(0):m.rb(t+1);
      if(mode[a][b]==astra_inc::FORBIDDEN)continue;
      ++rankBefore;
      if(lossA[i][j]>=limit)continue;
      if(can(lossA[i][j],i,j,t))++rankStatic;
      I base=lossA[i][j]+w-mode[a][b];
      if(base<limit&&can(base,i,j,t)){
        allowed[i][j][t]=true;++rankAfter;keepArc[i][j]=true;
      }
    }
    arcAfter+=keepArc[i][j];
  }
  // Exhaustively verify that every true improving route survives all strict
  // exclusions, including windows and ranks. Do not assert on equal anchor.
  int checked=0,better=0;
  if(n<=8){
    Seq q(n);iota(q.begin(),q.end(),0);
    do {
      auto z=eval(q);if(z.bill>capB)continue;++checked;
      int x=Q+z.arcs.gain;if(!x)continue;
      auto ev=exact::exponential(x,Q+100000LL*(n-1),-Z(z.bill)*500000-Z(capB)*z.arcs.risk,Z(capB)*500000);
      auto anc=exact::exponential(H,Q+100000LL*(n-1),-Z(anchor.bill)*500000-Z(capB)*anchor.arcs.risk,Z(capB)*500000);
      // If route upper interval overlaps incumbent lower, "strict improvement"
      // is not established; test only certified strictly improving routes.
      if(ev.lo<=anc.hi)continue;++better;
      int i=n;
      for(int t=0;t<n;t++){
        int j=q[t];if(!keepSlot[j][t]||!allowed[i][j][i==n?n:t-1])throw runtime_error("excluded proven improving route");
        i=j;
      }
      if(!allowed[i][n][n-1])throw runtime_error("excluded proven improving tail");
    }while(next_permutation(q.begin(),q.end()));
  }
  cout<<fixed<<setprecision(12)<<n<<','<<astra_primal::score(anchor)<<','<<m.ubScore(m.rootTop)<<','<<limit<<','<<a0<<','<<a1<<','<<arcAfter<<','<<d0<<','<<d1<<','<<rankBefore<<','<<rankStatic<<','<<rankAfter<<','<<checked<<','<<better<<','<<forceTime<<','<<sec()<<'\n';
 }catch(const exception&e){cerr<<e.what()<<'\n';return 6;}
}
