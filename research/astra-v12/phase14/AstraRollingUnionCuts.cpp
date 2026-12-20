// V14 exact rounded scalar optimization on implicit chain-ideal layers.
// This is a feasible route generator / scalar relaxation, NOT a nonlinear exact solver.
// g++ -O3 -std=c++17 -march=native phase14/AstraRolling.cpp -o phase14/bin/rolling
// rolling [total_seconds=3.95] [witness|-] [trace_block_limit=48000000]
// Optional live legal witness; output never worse than it.
#define main astra_joint_old_main
#include "../old/AstraJoint.cpp"
#undef main
#include <sys/resource.h>
#include "rolling_affine.hpp"
namespace astra_rolling {
using namespace routing;
using L=long long; using Z=__int128_t;
constexpr L T=10000000000LL,M=1000000,NEG=-(1LL<<62);
constexpr int K=4;
double deadline=3.95;
L bestBill=INF,bestX=0,bestR=0;
long double bestVal=-1;
Seq best;
vector<Seq> supportPaths;
vector<L> prices;
uint64_t scalarUnionCuts=0, affineUnionCuts=0, finishedPrefix=0;
bool unionComplete=false;uint64_t unionNodes=0,unionEdges=0,unionLabels=0,unionCandidates=0,unionCuts=0;
long double preUnion=-1;
int k=0,len[K],stride[K],grid;
vector<Seq> chains;
int own[Max],rankof[Max];
int need[K][Max][K]{},rev[K][K][Max]{};
int low[Max][K]{},high[Max][K]{};
int pl[Max],pu[Max];
L pref[K][Max]{},gr[Max][Max];
L totalReq=0;
using A=array<L,K>;
using P=array<int,K>;
struct Row{uint32_t first,off;uint16_t count;};
vector<Row> rows[Max];
size_t offsets[Max+1]{};
vector<A> dp;
vector<uint16_t> stamp;
vector<unsigned char> traces;
struct Snapshot{int depth;vector<A> vals;};
vector<Snapshot> snapshots;
vector<int> boundaries;
uint64_t visits=0,passes=0,recovers=0;
size_t traceCap=48000000,checkpointBytes=0,peakBlock=0;
L ub=T*100, lastAnchor=0,lastMu=0,lastScalar=NEG,lastScalarBill=INF, cheapBill=INF;
bool geometry=false,timed=false,unsupported=false,clipped=false;
L ceilZ(Z a,L b){Z x=a/b;if(a%b>0)++x;return (L)x;}
L floorZ(Z a,L b){Z x=a/b;if(a%b<0)--x;return (L)x;}
long double value(const Sol&s){return 100.L*(Q+L(s.arcs.gain))/(Q+100000LL*(n-1))*expl(-(long double)s.bill/capB-(long double)s.arcs.risk/500000);}
bool offer(const Seq&p){
 auto e=eval(p);if(e.bill>capB||e.bill>=INF)return false;
 long double val=value(e);
 if(best.empty()||val>bestVal){best=p;bestVal=val;bestBill=e.bill;bestX=Q+e.arcs.gain;bestR=e.arcs.risk;return true;}return false;
}
// Inherited mathematical Hall/EDF warm construction, no table/data lookup.
void warm(){
 for(int mode=0;mode<7&&sec()<deadline-.01;++mode){
  Seq p;bitset<Max> rem;for(int j=0;j<n;++j)rem.set(j);
  int cnt[Max]={},last=n;L o=0;for(int j=0;j<n;++j)++cnt[Hi[j]];
  for(int t=0;t<n;++t){
   int crit=n-1,sum=0;for(int h=t;h<n;++h){sum+=cnt[h];if(sum>=h-t+1){crit=h;break;}}
   int pick=-1;double z=-1e100;
   for(int j=0;j<n;++j)if(rem[j]&&Lo[j]<=t&&Hi[j]<=crit&&!(preds[j]&rem).any()){
    double ratio=double(job[j].tok)/job[j].fee;
    double reward=double(arc[last][j].gain)/max(1LL,Q+85000LL*(n-1))-arc[last][j].risk/500000.;
    double w=mode==0?-ratio:mode==1?-Hi[j]:mode==2?reward:mode==3?reward-o*job[j].fee*invB:mode==4?reward-4*o*job[j].fee*invB:mode==5?reward-.005*ratio/n:reward-.02*ratio/n;
    if(w>z){z=w;pick=j;}
   }
   if(pick<0)break;
   p.push_back(pick);rem.reset(pick);--cnt[Hi[pick]];o+=job[pick].tok;last=pick;
  }
  offer(p);
 }
}
void cover(){
 int mt[Max];fill_n(mt,n,-1);
 for(int i=0;i<n;++i){
  bitset<Max> seen;
  auto aug=[&](auto&&self,int u)->bool{
   for(size_t j=succs[u]._Find_first();j<(size_t)n;j=succs[u]._Find_next(j))if(!seen[j]){
    seen.set(j);if(mt[j]<0||self(self,mt[j])){mt[j]=u;return true;}
   }return false;
  };aug(aug,i);
 }
 int nx[Max];fill_n(nx,n,-1);for(int j=0;j<n;++j)if(mt[j]>=0)nx[mt[j]]=j;
 for(int j=0;j<n;++j)if(mt[j]<0){Seq c;for(int u=j;u>=0;u=nx[u])c.push_back(u);chains.push_back(move(c));}
 stable_sort(chains.begin(),chains.end(),[](const Seq&a,const Seq&b){return a.size()<b.size();});k=chains.size();
 if(k<2||k>K)return;
 grid=1;
 for(int a=k-2;a>=0;--a){stride[a]=grid;grid*=(chains[a].size()+1);}
 for(int a=0;a<k;++a){
  len[a]=chains[a].size();
  for(int x=0;x<len[a];++x){int u=chains[a][x];own[u]=a;rankof[u]=x;pref[a][x+1]=pref[a][x]+job[u].tok;}
 }
 for(int a=0;a<k;++a)for(int x=1;x<=len[a];++x){
  copy_n(need[a][x-1],k,need[a][x]);int u=chains[a][x-1];
  for(size_t v=preds[u]._Find_first();v<(size_t)n;v=preds[u]._Find_next(v))need[a][x][own[v]]=max(need[a][x][own[v]],rankof[v]+1);
 }
 // rev[a][b][y] is largest progress of chain a possible if b has y tasks.
 for(int a=0;a<k;++a)for(int b=0;b<k;++b){int x=0;for(int y=0;y<=len[b];++y){while(x<len[a]&&need[a][x+1][b]<=y)++x;rev[a][b][y]=x;}}
 for(int t=0;t<=n;++t)for(int a=0;a<k;++a){
  while(low[t][a]<len[a]&&Hi[chains[a][low[t][a]]]<t)++low[t][a];
  while(high[t][a]<len[a]&&Lo[chains[a][high[t][a]]]<t)++high[t][a];
 }
 int a=k-2,b=k-1;
 for(int s=0;s<=len[a]+len[b];++s){pl[s]=n+1;pu[s]=-1;for(int x=max(0,s-len[b]);x<=min(len[a],s);++x){
  int y=s-x;if(x>=need[b][y][a]&&y>=need[a][x][b]){pl[s]=min(pl[s],x);pu[s]=max(pu[s],x);}
 }}
}
bool makeGeometry(){
 if(k<2||k>K||grid>2300000)return false;
 P q{};
 for(int t=0;t<=n;++t){
  int sl[K+1]{},sh[K+1]{};for(int a=k-1;a>=0;--a){sl[a]=sl[a+1]+low[t][a];sh[a]=sh[a+1]+high[t][a];}
  uint32_t local=0;
  auto gen=[&](auto&&self,int a,int rem,int idx)->void{
   if(a<0||a>2)return;
   if(a==k-2){
    int b=k-1;if(rem<0||rem>len[a]+len[b])return;
    int l=max({low[t][a],rem-high[t][b],pl[rem]});
    int u=min({high[t][a],rem-low[t][b],pu[rem]});
    for(int c=0;c<a;++c){
     l=max({l,need[c][q[c]][a],rem-rev[b][c][q[c]]});
     u=min({u,rev[a][c][q[c]],rem-need[c][q[c]][b]});
    }
    if(l<=u){rows[t].push_back({uint32_t(idx+l),local,uint16_t(u-l+1)});local+=u-l+1;}return;
   }
   int l=max(low[t][a],rem-sh[a+1]),u=min(high[t][a],rem-sl[a+1]);
   for(int c=0;c<a;++c){l=max(l,need[c][q[c]][a]);u=min(u,rev[a][c][q[c]]);}
   for(int x=l;x<=u;++x){q[a]=x;self(self,a+1,rem-x,idx+x*stride[a]);}
  };
  gen(gen,0,t,0);offsets[t+1]=offsets[t]+local;totalReq+=rows[t].size();
  if(sec()>deadline-.03||totalReq>4000000)return false;
 }
 // Allocate traces one byte per progress cell; checkpoints when cap reached.
 boundaries={0};
 size_t cur=0;
 for(int t=1;t<=n;++t){
  size_t c=offsets[t+1]-offsets[t];
  if(c>traceCap)return false;
  if(cur+c>traceCap){boundaries.push_back(t-1);cur=0;}
  cur+=c;peakBlock=max(peakBlock,cur);
 }
 boundaries.push_back(n);checkpointBytes=0;
 for(size_t b=1;b+1<boundaries.size();++b){int t=boundaries[b];checkpointBytes+=(offsets[t+1]-offsets[t])*sizeof(A);}
 if(checkpointBytes>(56ULL<<20)||peakBlock+checkpointBytes+size_t(grid)*(sizeof(A)+sizeof(uint16_t))+totalReq*sizeof(Row)>(192ULL<<20))return false;
 dp.resize(grid);stamp.resize(grid);traces.resize(peakBlock);
 return true;
}
inline P decode(int idx,int t){
 P q{};int s=0;for(int a=0;a<k-1;++a){q[a]=idx/stride[a];idx%=stride[a];s+=q[a];}q[k-1]=t-s;return q;
}
inline size_t position(int idx,int t){
 auto&r=rows[t];auto it=upper_bound(r.begin(),r.end(),idx,[](int x,const Row&z){return x<int(z.first);});
 if(it==r.begin())throw logic_error("trace row");--it;if(idx>=int(it->first+it->count))throw logic_error("trace interval");return offsets[t]+it->off+idx-it->first;
}
void reset(){fill(stamp.begin(),stamp.end(),0);dp[0].fill(NEG);dp[0][0]=0;stamp[0]=1;}
Snapshot capture(int t){
 Snapshot s{t,{}};s.vals.reserve(offsets[t+1]-offsets[t]);
 for(auto&r:rows[t])for(int i=0;i<r.count;++i)s.vals.push_back(dp[r.first+i]);return s;
}
void restore(int t){
 if(t==0){reset();return;}
 fill(stamp.begin(),stamp.end(),0);
 const Snapshot* s=nullptr;for(auto&x:snapshots)if(x.depth==t)s=&x;
 if(!s)throw logic_error("checkpoint missing");
 size_t j=0;for(auto&r:rows[t])for(int i=0;i<r.count;++i){int idx=r.first+i;dp[idx]=s->vals[j++];stamp[idx]=t+1;}
}
Z coefficient;
L chargeClipBill=INF;
bool mincostMode=false;
inline L charge(L bill){
 if(mincostMode)return bill;
 if(bill>chargeClipBill){clipped=true;return 1LL<<52;}
 Z x=coefficient*bill>>48;
 if(x>(1LL<<52)){clipped=true;return 1LL<<52;}return (L)x;
}
bool span(int from,int to,bool store,size_t base){
 constexpr L neg=NEG;
 for(int t=from+1;t<=to;++t){
  if(sec()>deadline-.006)return false;
  // Descending packed index is a topological overwrite order for a layer:
  // predecessor index <= current; a same-index omitted-chain predecessor is
  // read before overwriting. Stamp filters all obsolete rows.
  size_t rowCounter=0;
  for(auto it=rows[t].rbegin();it!=rows[t].rend();++it){
   const Row&r=*it;
   if((++rowCounter&63)==0&&sec()>deadline-.006)return false;
   P q=decode(r.first+r.count-1,t);
   L oFixed=0;for(int a=0;a<k-2;++a)oFixed+=pref[a][q[a]];
   for(int x=r.count-1;x>=0;--x,--q[k-2],++q[k-1]){
    int idx=r.first+x;
    int last[K];L o=oFixed+pref[k-2][q[k-2]]+pref[k-1][q[k-1]];
    for(int a=0;a<k;++a)last[a]=q[a]?chains[a][q[a]-1]:n;
    A val;val.fill(neg);unsigned char tr=0;
    for(int a=0;a<k;++a)if(q[a]){
     int prev=idx-(a==k-1?0:stride[a]);
     if(stamp[prev]!=t)continue;
     int j=last[a],old=q[a]>=2?chains[a][q[a]-2]:n;
     L b=neg;int pc=0;
     if(t==1)b=0;
     else {
      for(int c=0;c<k;++c)if(dp[prev][c]!=neg){
       L z=dp[prev][c]+gr[c==a?old:last[c]][j];
       if(z>b){b=z;pc=c;}
      }
     }
     if(b==neg)continue;
     val[a]=b-charge((o-job[j].tok)*job[j].fee);tr|=(pc<<(a*2));
    }
    dp[idx]=val;stamp[idx]=t+1;
    if(store)traces[offsets[t]+r.off+x-base]=tr;
    ++visits;
   }
  }
 }
 return true;
}
L scalarPathValue(const Seq&p){
 L o=0,v=0;int old=n;
 for(int j:p){v+=gr[old][j]-charge(o*job[j].fee);o+=job[j].tok;old=j;}
 return v;
}
void bound(L H,L mu,L f){
 if(H<=0||fixedBill>capB)return;
 Z a= Z(f)+ceilZ(Z(T)*(Q-H),H)-floorZ(Z(T)*fixedBill,capB);
 if(mu>=M)a+=ceilZ(Z(T/M)*(mu-M)*(capB-fixedBill),capB);
 else if(cheapBill<INF)a+=ceilZ(Z(T/M)*(mu-M)*(cheapBill-fixedBill),capB);
 // x*exp(-x/H) reaches maximum at x=H. Directed exponent from V11.
 if(a>0)return; // trivial 100 safe, don't evaluate positive huge exponent
 auto ans=exact::exponential(H,Q+100000LL*(n-1),a,T);
 ub=min(ub,ans.hi);
}
bool solve(L H,L mu,Seq& p,bool mincost=false){
 if(sec()>deadline-.01)return false;
 mincostMode=mincost;
 coefficient=((Z(T/M)*mu)<<48)/capB;
 chargeClipBill=coefficient?L(min<Z>(INF,(Z(1LL<<52)<<48)/coefficient)):INF;
 for(int i=0;i<=n;++i)for(int j=0;j<n;++j)
   gr[i][j]=mincost?0:ceilZ(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk;
 snapshots.clear();reset();++passes;
 bool one=boundaries.size()==2;
 for(int z=1;z<(int)boundaries.size();++z){
  int from=boundaries[z-1],to=boundaries[z];if(!span(from,to,one,offsets[from+1])){timed=true;return false;}
  if(z+1<(int)boundaries.size())snapshots.push_back(capture(to));
 }
 L f=NEG;int last=-1,idx=grid-1;
 for(int a=0;a<k;++a)if(dp[idx][a]>f){f=dp[idx][a];last=a;}
 if(last<0)return false;
 if(!mincost){lastAnchor=H;lastMu=mu;lastScalar=f;bound(H,mu,f);}
 p.assign(n,-1);P q{};for(int a=0;a<k;++a)q[a]=len[a];
 for(int z=int(boundaries.size())-1;z>=1;--z){
  int from=boundaries[z-1],to=boundaries[z];size_t base=offsets[from+1];
  if(!one){restore(from);if(!span(from,to,true,base)){timed=true;p.clear();return false;}++recovers;}
  for(int t=to;t>from;--t){
   if(last<0||q[last]<=0)throw logic_error("bad predecessor");
   int pc=(traces[position(idx,t)-base]>>(last*2))&3;
   p[t-1]=chains[last][--q[last]];
   if(last!=k-1)idx-=stride[last];last=pc;
  }
 }
 auto ev=eval(p);
 if(ev.bill>=INF||scalarPathValue(p)!=f)throw logic_error("rolling exact trace/eval mismatch");
 lastScalarBill=ev.bill;
 if(mincost){cheapBill=ev.bill;if(ev.bill-fixedBill!=-f)throw logic_error("mincost mismatch");}
 if(!mincost&&find(prices.begin(),prices.end(),mu)==prices.end())prices.push_back(mu);
 if(find(supportPaths.begin(),supportPaths.end(),p)==supportPaths.end())supportPaths.push_back(p);
 offer(p);return true;
}

// Exact geometry and resource labels on union of sampled scalar path edges.
// This is deliberately restricted to a sampled subgraph, not a global proof.
struct UL{L x,c,r;uint32_t trace;};
struct UT{uint32_t parent;uint16_t j;};
struct UN{
 int idx=0,t=0;P q{};L o=0,d=INF,u=-1;array<L,K> gl{},gu{};array<int,K> next{{-1,-1,-1,-1}};
 array<vector<UL>,K> lab;
};
Z exponentOrder(const UL&a){return Z(a.c)*500000+Z(a.r)*capB;}
void supportSearch(){
 preUnion=bestVal;
 if(best.empty()||sec()>deadline-.03)return;
 if(find(supportPaths.begin(),supportPaths.end(),best)==supportPaths.end())supportPaths.push_back(best);
 if(supportPaths.size()<2)return;
 vector<UN> ns;vector<int> layers[Max];
 unordered_map<uint64_t,int> ids;
 auto state=[&](int idx,int t)->int{
  uint64_t key=uint64_t(t)*grid+idx;auto it=ids.find(key);
  if(it!=ids.end())return it->second;
  int i=ns.size();UN u;u.idx=idx;u.t=t;u.q=decode(idx,t);
  for(int a=0;a<k;++a)u.o+=pref[a][u.q[a]];
  ns.push_back(move(u));ids.emplace(key,i);layers[t].push_back(i);return i;
 };
 int root=state(0,0);
 for(const auto&p:supportPaths){
  if(p.size()!=size_t(n))continue;
  int v=root,idx=0,t=0;
  for(int j:p){
   int a=own[j];if(a!=k-1)idx+=stride[a];
   int w=state(idx,++t);
   if(ns[v].next[a]<0)++unionEdges;ns[v].next[a]=w;v=w;
  }
 }
 unionNodes=ns.size();
 for(int t=n;t>=0;--t)for(int v:layers[t]){
  UN&u=ns[v];if(t==n){u.d=u.u=0;continue;}
  u.gl.fill(INF);u.gu.fill(-1);
  for(int a=0;a<k;++a)if(u.next[a]>=0){
   int j=chains[a][u.q[a]];auto&w=ns[u.next[a]];L c=u.o*job[j].fee;
   u.d=min(u.d,c+w.d);u.u=max(u.u,c+w.u);
   for(int b=0;b<k;++b)if(t==0||u.q[b]>0){int i=t==0?n:chains[b][u.q[b]-1];u.gl[b]=min(u.gl[b],arc[i][j].gain+w.gl[a]);u.gu[b]=max(u.gu[b],arc[i][j].gain+w.gu[a]);}
  }
 }
 if(ns[root].d>=INF||fixedBill+ns[root].d>capB)return;
 // Price the exact sampled suffix DAG at incumbent anchor. No sampled
 // suffix coefficient is used as a global bound.
 L H=max<L>(1,bestX);
 struct Suffix{L val=NEG,c=0,g=0,r=0;int next=-1;};
 struct PriceTable{L mu;vector<array<Suffix,K>> table;L rootA=0;};
 vector<PriceTable> cuts;mincostMode=false;
 if(find(prices.begin(),prices.end(),M)==prices.end())prices.push_back(M);
 for(L mu:prices){
  if(sec()>deadline-.03)break;
  PriceTable cut{mu,vector<array<Suffix,K>>(ns.size())};
  coefficient=((Z(T/M)*mu)<<48)/capB;
  chargeClipBill=coefficient?L(min<Z>(INF,(Z(1LL<<52)<<48)/coefficient)):INF;
  for(int t=n;t>=0;--t)for(int v:layers[t]){
   UN&w=ns[v];
   for(int a=0;a<k;++a)if(t==0||w.q[a]){
    Suffix &best=cut.table[v][a];
    if(t==n){best.val=0;continue;}
    int i=t==0?n:chains[a][w.q[a]-1];
    for(int b=0;b<k;++b)if(w.next[b]>=0){
     int j=chains[b][w.q[b]],q=w.next[b];L c=w.o*job[j].fee;
     const Suffix& child=cut.table[q][b];if(child.val==NEG)continue;
     L val=child.val+ceilZ(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk-charge(c);
     if(val>best.val)best={val,child.c+c,child.g+arc[i][j].gain,child.r+arc[i][j].risk,b};
    }
   }
  }
  const auto &z=cut.table[root][0];L cb=mu>=M?min(capB-fixedBill,ns[root].u):ns[root].d;
  cut.rootA=z.val+ceilZ(Z(T)*(Q-H),H)-floorZ(Z(T)*fixedBill,capB)+ceilZ(Z(T/M)*(mu-M)*cb,capB);
  cuts.push_back(move(cut));
 }
 stable_sort(cuts.begin(),cuts.end(),[](auto&a,auto&b){return a.rootA<b.rootA;});
 // Root-tightest cuts prioritized; all remain individually safe. 8 is a
 // computation cap, not a claim that remaining conditions are redundant.
 if(cuts.size()>8)cuts.resize(8);
 L cacheX=-1,cacheC=-1,cacheR=-1,cacheTh=NEG;
 auto threshold=[&](){if(bestX<=0)return NEG;if(bestX!=cacheX||bestBill!=cacheC||bestR!=cacheR){cacheX=bestX;cacheC=bestBill;cacheR=bestR;cacheTh=floorZ(Z(T)*(bestX-H),bestX)-ceilZ(Z(T)*bestBill,capB)-T/500000*bestR;}return cacheTh;};
 auto reject=[&](int v,int a,const UL&l){
  if(cuts.empty())return false;
  const auto &u=ns[v];L base=ceilZ(Z(T)*(l.x-H),H)-floorZ(Z(T)*l.c,capB)-T/500000*l.r;
  L th=threshold();
  for(auto&cut:cuts){
   const auto &suf=cut.table[v][a];
   L cb=cut.mu>=M?min(capB-l.c,u.u):u.d;
   if(Z(base)+suf.val+ceilZ(Z(T/M)*(cut.mu-M)*cb,capB)<=th)return true;
  }
  return false;
 };

 // Reverse minimum fees prove strict budget rejection.
 vector<UT> tr{{0,0}};
 // Root represents sentinel last task (arbitrarily stored in bucket 0).
 ns[root].lab[0].push_back({Q,fixedBill,0,0});
 size_t live=1;constexpr size_t LIVE_CAP=320000,TRACE_CAP=2000000;
 for(int t=0;t<=n;++t)for(int v:layers[t]){
  if(sec()>deadline-.02||live>LIVE_CAP||tr.size()>TRACE_CAP)return;
  UN&u=ns[v];
  for(int a=0;a<k;++a){
   auto&z=u.lab[a];if(z.empty())continue;
   size_t old=z.size();
   // Increasing c, decreasing x, increasing J ensures all dominators
   // precede the dominated point. Fenwick prefix min over compressed -x.
   if(t>0){
    sort(z.begin(),z.end(),[](const UL&a,const UL&b){
     if(a.c!=b.c)return a.c<b.c;if(a.x!=b.x)return a.x>b.x;
     return exponentOrder(a)<exponentOrder(b);
    });
    vector<L> keys;keys.reserve(z.size());for(auto&l:z)keys.push_back(l.x);
    sort(keys.begin(),keys.end(),greater<L>());keys.erase(unique(keys.begin(),keys.end()),keys.end());
    vector<Z> fen(keys.size()+1,Z(1)<<120);
    size_t m=0;
    for(auto&l:z){
     int j=lower_bound(keys.begin(),keys.end(),l.x,greater<L>())-keys.begin()+1;
     Z val=exponentOrder(l),b=Z(1)<<120;
     for(int i=j;i>0;i-=i&-i)b=min(b,fen[i]);
     if(b<=val){++unionCuts;continue;}
     for(int i=j;i<(int)fen.size();i+=i&-i)fen[i]=min(fen[i],val);
     z[m++]=l;
    }
    z.resize(m);live-=old-m;
    // Strict affine domination at suffix-gain endpoints. Unlike O(m^2)
    // pairwise tests, exact directed endpoint intervals permit O(m log m)
    // batch dominance by a second Fenwick scan.
    if(z.size()>1){
     size_t before=z.size();
     if(!rolling_affine::filter(z,capB,u.gl[a],u.gu[a],[&](){return sec()>deadline-.02;},affineUnionCuts))return;
     live-=before-z.size();
    }
   }
   for(auto&l:z){
    ++unionLabels;
    if((unionLabels&1023)==0&&sec()>deadline-.02)return;
    if(t<n&&reject(v,a,l)){++scalarUnionCuts;continue;}
    // Try the best affordable priced suffix before traversing all deeper
    // resource labels. Selection by floating score is heuristic only;
    // only actual integer eval may update incumbent.
    if(t>0&&t<n){
     int choice=-1;double vv=double(bestVal);
     for(int zc=0;zc<(int)cuts.size();++zc){
      auto&f=cuts[zc].table[v][a];
      if(f.val==NEG||l.c+f.c>capB)continue;
      double val=100.*double(l.x+f.g)/(Q+100000LL*(n-1))*exp(-double(l.c+f.c)/capB-double(l.r+f.r)/500000.);
      if(val>vv+1e-12){choice=zc;vv=val;}
     }
     if(choice>=0){
      Seq p;int oldj=chains[a][u.q[a]-1];p.push_back(oldj);
      for(uint32_t at=l.trace;at;at=tr[at].parent)p.push_back(tr[at].j);
      reverse(p.begin(),p.end());int w=v,b=a;
      while(ns[w].t<n){
       int c=cuts[choice].table[w][b].next;if(c<0)throw logic_error("suffix support backtrace");
       p.push_back(chains[c][ns[w].q[c]]);w=ns[w].next[c];b=c;
      }
      auto e=eval(p);const auto&f=cuts[choice].table[v][a];
      if(e.bill!=l.c+f.c||Q+e.arcs.gain!=l.x+f.g||e.arcs.risk!=l.r+f.r)throw logic_error("support suffix resource mismatch");
      if(offer(p))++finishedPrefix;
     }
    }

    // Every label still uses exact raw resources; reconstruct and evaluate
    // only complete candidates whose true objective improves incumbent.
    if(t==n){
     Sol e{l.c,{int(l.x-Q),int(l.r)}};
     if(value(e)>bestVal){
      Seq p;int j=chains[a][u.q[a]-1];p.push_back(j);
      for(uint32_t at=l.trace;at;at=tr[at].parent)p.push_back(tr[at].j);
      reverse(p.begin(),p.end());
      auto audit=eval(p);
      if(audit.bill!=l.c||Q+audit.arcs.gain!=l.x||audit.arcs.risk!=l.r)throw logic_error("support trace");
      offer(p);
     }
     continue;
    }
    uint32_t trace=l.trace;
    int oldj=n;
    if(t>0)oldj=chains[a][u.q[a]-1];
    bool saved=t==0;
    for(int b=0;b<k;++b)if(u.next[b]>=0){
     UN&w=ns[u.next[b]];int j=chains[b][u.q[b]];
     L c=l.c+u.o*job[j].fee;
     if(c+w.d>capB){++unionCuts;continue;}
     if(live>=LIVE_CAP)return;
     UL child{l.x+arc[oldj][j].gain,c,l.r+arc[oldj][j].risk,trace};
     if(reject(u.next[b],b,child)){++scalarUnionCuts;continue;}
     if(!saved){if(tr.size()>=TRACE_CAP)return;tr.push_back({l.trace,uint16_t(oldj)});trace=tr.size()-1;saved=true;}
     child.trace=trace;w.lab[b].push_back(child);
     ++live;++unionCandidates;
    }
   }
   live-=z.size();vector<UL>().swap(z);
  }
 }
 unionComplete=true;
}
int run(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 if(n==1&&Q==0)Q=1;
 if(argc>1)deadline=atof(argv[1]);
 if(argc>2&&string(argv[2])!="-"){ifstream f(argv[2]);Seq p(n);bool ok=true;for(int &i:p){if(!(f>>i)){ok=false;break;}--i;}if(ok)offer(p);}
 if(argc>3)traceCap=max<size_t>(1,stoull(argv[3]));
 // Diagnostic fixed scalar coefficient for independent enumeration.
 string auditPath=argc>5&&string(argv[4])=="audit"?argv[5]:"";
 bool fixed=argc>5&&auditPath.empty();
 L fixedH=fixed?stoll(argv[4]):1,fixedMu=fixed?stoll(argv[5]):M;
 if(fixed&&(fixedH<=0||fixedH>Q+100000LL*(n-1)||fixedMu<0||fixedMu>512*M))return 2;
 warm();cover();
 if(k==1)offer(chains[0]);
 else if(k>=2&&k<=K&&makeGeometry()){
  geometry=true;
  Seq p;
  int64_t H=max<L>(1,best.empty()?Q+85000LL*(n-1):bestX);
  if(fixed){solve(fixedH,fixedMu,p);}
  else{
   bool ok=solve(H,M,p);
   if(ok){
    if(lastScalarBill>capB||best.empty()){
     L lo=M,hi=2*M;
     // First get minimum cost only if a legal witness is missing.
     if(best.empty())solve(1,0,p,true);
     bool haveHi=false;
     for(;hi<=512*M&&sec()<deadline-.03;lo=hi,hi*=2){
      if(!solve(H,hi,p))break;if(lastScalarBill<=capB){haveHi=true;break;}
     }
     if(haveHi)for(int i=0;i<7&&sec()<deadline-.03;++i){
      L mid=(lo+hi)/2;if(mid==lo||mid==hi||!solve(H,mid,p))break;
      if(lastScalarBill<=capB)hi=mid;else lo=mid;
     }
    }else {
     // Genuine anchor update only, not tuning of local search parameters.
     for(int i=0;i<4&&sec()<deadline-.03;++i){
      L anchor=max<L>(1,bestX);
      if(anchor==H)break;H=anchor;long double before=bestVal;
      if(!solve(H,M,p)||bestVal<=before)break;
     }
    }
   }
  }
 }else unsupported=true;
 if(!fixed&&geometry){vector<A>().swap(dp);vector<uint16_t>().swap(stamp);vector<unsigned char>().swap(traces);vector<Snapshot>().swap(snapshots);for(auto&r:rows)vector<Row>().swap(r);supportSearch();}
 if(!auditPath.empty()){ofstream f(auditPath);for(const auto&p:supportPaths){for(int j:p)f<<j+1<<" ";f<<"\n";}}
 if(!best.empty()){for(int j:best)cout<<j+1<<" ";cout<<"\n";}
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(17)<<"{\"proof\":\"SCALAR_RELAXATION_ONLY\",\"global_exact\":false,\"n\":"<<n<<",\"chains\":"<<k
     <<",\"geometry\":"<<(geometry?"true":"false")<<",\"unsupported\":"<<(unsupported?"true":"false")<<",\"time_cap\":"<<(timed?"true":"false")
     <<",\"cells\":"<<offsets[n+1]<<",\"rows\":"<<totalReq<<",\"grid\":"<<grid<<",\"checkpoints\":"<<max(0,int(boundaries.size())-2)
     <<",\"block_peak\":"<<peakBlock<<",\"checkpoint_bytes\":"<<checkpointBytes
     <<",\"passes\":"<<passes<<",\"recovers\":"<<recovers<<",\"visits\":"<<visits<<",\"clipped\":"<<(clipped?"true":"false")
     <<",\"wall\":"<<sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<",\"score\":"<<bestVal<<",\"score_upper\":"<<double(ub)/T
     <<",\"bill\":"<<bestBill<<",\"cheap_bill\":"<<cheapBill<<",\"scalar_H\":"<<lastAnchor<<",\"scalar_mu\":"<<lastMu
     <<",\"support_paths\":"<<supportPaths.size()<<",\"union_nodes\":"<<unionNodes<<",\"union_edges\":"<<unionEdges<<",\"union_labels\":"<<unionLabels<<",\"union_candidates\":"<<unionCandidates<<",\"union_cuts\":"<<unionCuts<<",\"union_complete\":"<<(unionComplete?"true":"false")<<",\"scalar_union_cuts\":"<<scalarUnionCuts<<",\"affine_union_cuts\":"<<affineUnionCuts<<",\"finished_prefix\":"<<finishedPrefix<<",\"pre_union\":"<<preUnion<<",\"scalar_value\":"<<lastScalar<<",\"scalar_route_bill\":"<<lastScalarBill<<"}\n";
 return best.empty()?3:0;
}
}
int main(int argc,char**argv){try{return astra_rolling::run(argc,argv);}catch(exception&e){cerr<<e.what()<<"\n";return 4;}}
