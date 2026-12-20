// Independent V13 integer triangle-factor relaxation of the true ordering bill.
// Original parser is included under a renamed entrypoint; neither V11 nor V12 is edited.
#define main astra_original_joint_unused
#include "../old/AstraJoint.cpp"
#undef main

namespace tri13 {
using namespace std;
using I = long long;
using Z = __int128_t;
constexpr I INF = (1LL<<60), LIM=(1LL<<56);
constexpr int MAX=501;
inline I checked(Z z){if(z<=-LIM||z>=LIM)throw runtime_error("integer guard");return I(z);}
inline I plus(I a,I b){if(a==INF||b==INF)return INF;return checked(Z(a)+b);}
static mt19937_64 rng(130227);
struct Instance {
 int n=0; I fixed=0,cap=0;
 vector<int> lo,hi;
 vector<bitset<MAX>> pre;
 vector<vector<I>> w; // w[i][j]=true cost of i before j; generic selftest may use synthetic costs
 bool before(int i,int j)const{return pre[j][i]||hi[i]<=lo[j];}
 bool legal(const vector<int>&p)const{
  bitset<MAX> vis;
  if((int)p.size()!=n)return false;
  for(int t=0;t<n;t++){int i=p[t];if(i<0||i>=n||vis[i]||t<lo[i]||t>hi[i]||(pre[i]&~vis).any())return false;vis[i]=1;}return true;
 }
 I bill(const vector<int>&p)const{I s=fixed;for(int t=0;t<n;t++)for(int q=t+1;q<n;q++)s+=w[p[t]][p[q]];return s;}
 static Instance load(){
   routing::AstraTextReader r;if(!r.load()||!r.finish())throw runtime_error("input");
   Instance z;z.n=routing::n;z.fixed=routing::fixedBill;z.cap=routing::capB;
   z.lo.assign(routing::Lo,routing::Lo+z.n);z.hi.assign(routing::Hi,routing::Hi+z.n);
   z.pre.resize(z.n);z.w.assign(z.n,vector<I>(z.n));
   for(int i=0;i<z.n;i++){z.pre[i]=routing::preds[i];for(int j=0;j<z.n;j++)z.w[i][j]=routing::job[i].tok*routing::job[j].fee;}return z;
 }
};
struct Pair {int a,b;I minv=INF;};
struct Link {int i,j,pid;}; // always lane[i]<lane[j]; z=1 iff i before j
struct Cut {
 array<int,3> task;
 array<Link,3> edge;
 array<I,3> msg{};
 unsigned domain=0;
 I minv=INF;
 I energy(int s)const{I v=0;for(int k=0;k<3;k++)if(s>>k&1)v=checked(Z(v)-msg[k]);return v;}
 array<I,2> marginal(int k)const{
   array<I,2> v{INF,INF};for(int s=0;s<8;s++)if(domain>>s&1)v[s>>k&1]=min(v[s>>k&1],energy(s));return v;
 }
 void solve(){minv=INF;for(int s=0;s<8;s++)if(domain>>s&1)minv=min(minv,energy(s));if(minv==INF)throw runtime_error("empty triangle domain");}
};
struct Separation {array<int,3> task{-1,-1,-1};I estimate=0;};
struct Engine {
 const Instance &g;
 int n,k=0;
 vector<vector<int>> chain,need,pidx;
 vector<int> lane,off;
 vector<Pair> pair;
 vector<Cut> cut;
 vector<vector<I>> price,mm0,mm1;
 vector<bitset<MAX>> out,in;
 vector<vector<I>> loss;
 unordered_set<uint64_t> used;
 I constant=0,root=0,bound=0,exact=INF;
 bool audit=false;
 long long solves=0,marg_checks=0,updates=0,positive_updates=0,cut_added=0,tri_scans=0;
 I insert_gain=0,coord_gain=0,min_cut_gain=INF;
 // scratch for one DP (not per pair)
 vector<I> F,D,ca,cb,mp;
 explicit Engine(const Instance&g_,bool check=false,I opt=INF):g(g_),n(g.n),exact(opt),audit(check){build();}
 void build(){
   vector<int> mate(n,-1),owner(n,-1);
   for(int i=0;i<n;i++){
    bitset<MAX> seen;
    function<bool(int)> aug=[&](int x){
     for(int y=0;y<n;y++)if(x!=y&&g.before(x,y)&&!seen[y]){
       seen[y]=1;if(owner[y]<0||aug(owner[y])){owner[y]=x;mate[x]=y;return true;}
     }return false;};
    aug(i);
   }
   lane.assign(n,-1);off.assign(n,-1);
   for(int i=0;i<n;i++)if(owner[i]<0){vector<int>s;for(int j=i;j>=0;j=mate[j]){
       if(lane[j]>=0)throw runtime_error("chain cycle");
       lane[j]=chain.size();off[j]=s.size();s.push_back(j);
     }chain.push_back(move(s));}
   if(find(lane.begin(),lane.end(),-1)!=lane.end())throw runtime_error("bad chain cover");
   k=chain.size();pidx.assign(k,vector<int>(k,-1));
   need.assign(n,vector<int>(k,0));
   constant=g.fixed;
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
      if(g.before(j,i))need[i][lane[j]]=max(need[i][lane[j]],off[j]+1);
      if(lane[i]==lane[j]&&off[i]<off[j])constant=checked(Z(constant)+g.w[i][j]);
   }
   price.assign(n,vector<I>(n));mm0.assign(n,vector<I>(n,INF));mm1=mm0;
   out.resize(n);in.resize(n);loss.assign(n,vector<I>(n));
   bound=constant;
   for(int a=0;a<k;a++)for(int b=a+1;b<k;b++){
     int id=pair.size();pidx[a][b]=pidx[b][a]=id;
     pair.push_back({a,b,INF});
     solve_pair(id);
     bound=checked(Z(bound)+pair[id].minv);
   }
   root=bound;
   if(exact!=INF&&bound>exact)throw runtime_error("root exceeds exact");
 }
 Link link(int i,int j)const {
   if(lane[i]>lane[j])swap(i,j);
   if(lane[i]==lane[j])throw runtime_error("same lane link");
   return {i,j,pidx[lane[i]][lane[j]]};
 }
 array<I,2> marginal(Link e)const{return {mm0[e.i][e.j],mm1[e.i][e.j]};}
 bool allowA(int i,int b,int v,int t,int outside)const{return v>=need[i][b]&&g.lo[i]<=t+outside&&g.hi[i]>=t;}
 void set_edge(int i,int j,I a0,I a1){
   mm0[i][j]=a0;mm1[i][j]=a1;
   out[i].reset(j);in[j].reset(i);out[j].reset(i);in[i].reset(j);loss[i][j]=loss[j][i]=0;
   if(a0==INF&&a1==INF)throw runtime_error("direction both impossible");
   if(a1<a0){out[i].set(j);in[j].set(i);loss[i][j]=a0==INF?INF:checked(Z(a0)-a1);}
   if(a0<a1){out[j].set(i);in[i].set(j);loss[j][i]=a1==INF?INF:checked(Z(a1)-a0);}
 }
 void solve_pair(int id){
   auto &p=pair[id];const auto&A=chain[p.a];const auto&B=chain[p.b];
   int na=A.size(),nb=B.size(),h=nb+1,S=(na+1)*h,outside=n-na-nb;
   F.assign(S,INF);D.assign(S,INF);ca.assign(S,INF);cb.assign(S,INF);
   auto ix=[&](int u,int v){return u*h+v;};
   for(int u=0;u<na;u++){
      I s=0;int i=A[u];
      for(int v=nb;v>=0;v--){
        if(v<nb)s=checked(Z(s)+g.w[i][B[v]]+price[i][B[v]]);
        if(allowA(i,p.b,v,u+v,outside))ca[ix(u,v)]=s;
      }
   }
   for(int v=0;v<nb;v++){
      I s=0;int j=B[v];
      for(int u=na;u>=0;u--){
        if(u<na)s=checked(Z(s)+g.w[j][A[u]]);
        if(allowA(j,p.a,u,u+v,outside))cb[ix(u,v)]=s;
      }
   }
   D.back()=0;
   for(int u=na;u>=0;u--)for(int v=nb;v>=0;v--){
      int x=ix(u,v);if(u<na)D[x]=min(D[x],plus(ca[x],D[ix(u+1,v)]));
      if(v<nb)D[x]=min(D[x],plus(cb[x],D[ix(u,v+1)]));
   }
   if(D[0]==INF)throw runtime_error("empty pair path");
   F[0]=0;
   for(int u=0;u<=na;u++)for(int v=0;v<=nb;v++){
      int x=ix(u,v);if(u<na)F[ix(u+1,v)]=min(F[ix(u+1,v)],plus(F[x],ca[x]));
      if(v<nb)F[ix(u,v+1)]=min(F[ix(u,v+1)],plus(F[x],cb[x]));
   }
   if(F.back()!=D[0])throw runtime_error("forward/backward mismatch");
   p.minv=D[0];++solves;mp.resize(nb+1);
   for(int u=0;u<na;u++){
      for(int v=0;v<=nb;v++)mp[v]=plus(plus(F[ix(u,v)],ca[ix(u,v)]),D[ix(u+1,v)]);
      I left=INF,right=INF;
      for(int v=0;v<nb;v++){left=min(left,mp[v]);mm1[A[u]][B[v]]=left;}
      for(int v=nb-1;v>=0;v--){right=min(right,mp[v+1]);set_edge(A[u],B[v],right,mm1[A[u]][B[v]]);}
   }
   if(audit)audit_pair(id);
 }
 // Independent enumeration: recursively list interleavings, then recompute pair costs and
 // directional min-marginals by all cross pairs. It does not reuse the DP transition costs.
 void audit_pair(int id){
   auto &p=pair[id];auto&A=chain[p.a];auto&B=chain[p.b];int na=A.size(),nb=B.size(),outside=n-na-nb;
   vector<I> a0(na*nb,INF),a1=a0;I best=INF;vector<int> ord;vector<int> r(n,-1);
   function<void(int,int)> rec=[&](int u,int v){
     int t=u+v;
     if(t==na+nb){
       for(int q=0;q<t;q++)r[ord[q]]=q;
       // Audit projected precedence independently.
       for(int i:ord)for(int j:ord)if(i!=j&&g.before(i,j)&&r[i]>=r[j])return;
       I val=0;
       for(int x:A)for(int y:B)val=checked(Z(val)+(r[x]<r[y]?g.w[x][y]+price[x][y]:g.w[y][x]));
       best=min(best,val);
       for(int x=0;x<na;x++)for(int y=0;y<nb;y++){
          auto &a=r[A[x]]<r[B[y]]?a1:a0;a[x*nb+y]=min(a[x*nb+y],val);
       }
       return;
     }
     if(u<na&&g.lo[A[u]]<=t+outside&&g.hi[A[u]]>=t){ord.push_back(A[u]);rec(u+1,v);ord.pop_back();}
     if(v<nb&&g.lo[B[v]]<=t+outside&&g.hi[B[v]]>=t){ord.push_back(B[v]);rec(u,v+1);ord.pop_back();}
   };rec(0,0);
   if(best!=p.minv)throw runtime_error("independent pair min mismatch");
   for(int u=0;u<na;u++)for(int v=0;v<nb;v++){
      if(a0[u*nb+v]!=mm0[A[u]][B[v]]||a1[u*nb+v]!=mm1[A[u]][B[v]])
          throw runtime_error("independent directional min-marginal mismatch");
      marg_checks+=2;
   }
 }
 uint64_t key(array<int,3> v)const{sort(v.begin(),v.end());return (uint64_t(v[0])*MAX+v[1])*MAX+v[2];}
 Separation separate(int scanK=16){
   Separation b;
   for(int i=0;i<n;i++)for(size_t j=out[i]._Find_first();j<(size_t)n;j=out[i]._Find_next(j)){
      I a=loss[i][j];if(a<=b.estimate)continue;
      auto common=out[j]&in[i];int checkedK=0;
      for(size_t t=common._Find_first();t<(size_t)n;t=common._Find_next(t)){
        if(lane[i]==lane[t]||lane[j]==lane[t]||lane[i]==lane[j])continue;
        array<int,3> v{i,(int)j,(int)t};
        if(used.count(key(v)))continue;
        I d=min(a,min(loss[j][t],loss[t][i]));++tri_scans;
        if(d>b.estimate){b.estimate=d;b.task=v;}
        if(++checkedK>=scanK)break;
      }
   }
   return b;
 }
 void update_pair(Link e,I theta){
   auto &p=pair[e.pid];I old=p.minv;
   price[e.i][e.j]=checked(Z(price[e.i][e.j])+theta);
   solve_pair(e.pid);bound=checked(Z(bound)+p.minv-old);
 }
 void add_cut(Separation s){
   if(s.estimate<=0||used.count(key(s.task)))throw runtime_error("invalid separation");
   Cut c;c.task=s.task;
   sort(c.task.begin(),c.task.end(),[&](int x,int y){return lane[x]<lane[y];});
   c.edge={link(c.task[0],c.task[1]),link(c.task[0],c.task[2]),link(c.task[1],c.task[2])};
   array<array<I,2>,3> m;
   for(int e=0;e<3;e++)m[e]=marginal(c.edge[e]);
   I predicted=INF;
   for(int v=0;v<8;v++)if(v!=2&&v!=5){
     I d=0;for(int e=0;e<3;e++){
       I a=m[e][v>>e&1],mn=min(m[e][0],m[e][1]);
       if(a==INF){d=INF;break;}d=checked(Z(d)+a-mn);
     }
     if(d!=INF){c.domain|=1u<<v;predicted=min(predicted,d);}
   }
   if(predicted==INF)throw runtime_error("triangle infeasible");
   if(predicted<s.estimate)throw runtime_error("predicted triangle gain less than bottleneck");
   I old=bound;
   for(int e=0;e<3;e++){
     if(m[e][0]==INF||m[e][1]==INF)continue; // cut's hard domain already reflects unsupported directions
     I theta=checked(Z(m[e][0])-m[e][1]);c.msg[e]=theta;
     update_pair(c.edge[e],theta);
   }
   c.solve();bound=checked(Z(bound)+c.minv);
   if(bound-old!=predicted)throw runtime_error("cut insertion gain not exact");
   if(bound<=old)throw runtime_error("strict cut did not improve");
   used.insert(key(c.task));cut.push_back(c);++cut_added;insert_gain+=predicted;min_cut_gain=min(min_cut_gain,predicted);
   if(exact!=INF&&bound>exact)throw runtime_error("cut exceeds exact");
 }
 bool coord(int cid,int e,bool plateau){
   auto &c=cut[cid];auto a=marginal(c.edge[e]),b=c.marginal(e);
   if(a[0]==INF||a[1]==INF||b[0]==INF||b[1]==INF)return false;
   I mnA=min(a[0],a[1]),mnB=min(b[0],b[1]);
   I predicted=checked(Z(min(plus(a[0],b[0]),plus(a[1],b[1])))-mnA-mnB);
   if(predicted<0)throw runtime_error("negative coordination gain");
   if(predicted==0&&!plateau)return false;
   I x=checked(Z(a[0])-a[1]),y=checked(Z(b[1])-b[0]); // breakpoint interval
   I theta=checked((Z(x)+y)/2);
   if(!theta){if(predicted)throw runtime_error("zero price change on positive delta");return false;}
   I old=bound,oldc=c.minv;
   update_pair(c.edge[e],theta);c.msg[e]=checked(Z(c.msg[e])+theta);c.solve();
   bound=checked(Z(bound)+c.minv-oldc);
   if(bound-old!=predicted)throw runtime_error("coordinate gain not exact");
   ++updates;positive_updates+=predicted>0;coord_gain+=predicted;
   if(exact!=INF&&bound>exact)throw runtime_error("coordinate exceeds exact");
   return true;
 }
 // Optional bounded run. No claim that all violated triangles are separated.
 void run(int maxcuts,int sweeps,double seconds=10.,bool plateau=true){
   auto end=chrono::steady_clock::now()+chrono::duration<double>(seconds);
   auto timeok=[&](){return chrono::steady_clock::now()<end;};
   for(int r=0;r<maxcuts&&timeok();r++){
      auto s=separate(audit?MAX:16);
      if(s.estimate==0)break;
      add_cut(s);
      // Local current triangle updates can be useful before the next separation.
      for(int round=0;round<sweeps&&timeok();round++){
         int recent=(int)cut.size()-1,first=max(0,recent-5);
         for(int i=recent;i>=first&&timeok();i--)for(int e=0;e<3;e++)coord(i,e,plateau);
      }
   }
   // One bounded pass over all retained cut messages.
   if(sweeps>0&&timeok())for(int q=0;q<(int)cut.size()&&timeok();q++)for(int e=0;e<3;e++)coord(q,e,plateau);
   if(bound!=root+insert_gain+coord_gain)throw runtime_error("global bound ledger");
 }

 // Conditional lower bound along a real prefix. Recompute each priced pair scratch
 // once and then use its exact backward potential. All increment entries >=0.
 vector<I> trace(const vector<int>&p){
   if(!g.legal(p))throw runtime_error("trace invalid route");
   vector<int>pos(n);for(int t=0;t<n;t++)pos[p[t]]=t;
   vector<I>add(n,0),ans(n+1);I saved=bound;
   for(int id=0;id<(int)pair.size();id++){
      auto &f=pair[id];I initial=f.minv;solve_pair(id);
      if(f.minv!=initial)throw runtime_error("trace changed pair value");
      const auto&A=chain[f.a];const auto&B=chain[f.b];int na=A.size(),nb=B.size(),h=nb+1,u=0,v=0;
      while(u<na||v<nb){
        bool takeA=v==nb||(u<na&&pos[A[u]]<pos[B[v]]);
        int x=u*h+v,next=takeA?(u+1)*h+v:u*h+(v+1),i=takeA?A[u]:B[v];
        I w=takeA?ca[x]:cb[x];
        if(w==INF||D[x]==INF||D[next]==INF)throw runtime_error("true prefix lost by pair");
        I delta=checked(Z(w)+D[next]-D[x]);
        if(delta<0)throw runtime_error("negative priced pair regret");
        add[pos[i]]=checked(Z(add[pos[i]])+delta);
        if(takeA)++u;else ++v;
      }
   }
   for(auto &c:cut){
      unsigned dom=c.domain;I old=c.minv;
      array<std::pair<int,int>,3> order;
      for(int e=0;e<3;e++)order[e]={min(pos[c.edge[e].i],pos[c.edge[e].j]),e};
      sort(order.begin(),order.end());
      for(auto [t,e]:order){
         int z=pos[c.edge[e].i]<pos[c.edge[e].j];
         for(int v=0;v<8;v++)if(((v>>e)&1)!=z)dom&=~(1u<<v);
         I val=INF;for(int v=0;v<8;v++)if(dom>>v&1)val=min(val,c.energy(v));
         if(val==INF||val<old)throw runtime_error("bad conditional cut");
         add[t]=checked(Z(add[t])+val-old);old=val;
      }
   }
   ans[0]=saved;
   I real=g.bill(p);
   for(int t=0;t<n;t++){ans[t+1]=checked(Z(ans[t])+add[t]);if(ans[t+1]>real)throw runtime_error("prefix lower bound violation");}
   if(ans[n]!=real)throw runtime_error("prefix terminal mismatch");
   return ans;
 }
 // Certificate: for any true permutation, all pair+cut objective prices cancel exactly.
 void verify_route(const vector<int>&p)const{
   if(!g.legal(p))return;
   vector<int>pos(n);for(int t=0;t<n;t++)pos[p[t]]=t;
   I s=constant;
   for(auto &f:pair){
      I v=0;for(int i:chain[f.a])for(int j:chain[f.b])
        v=checked(Z(v)+(pos[i]<pos[j]?g.w[i][j]+price[i][j]:g.w[j][i]));
      if(v<f.minv)throw runtime_error("pair lower bound on real route");
      s=checked(Z(s)+v);
   }
   for(auto &c:cut){
      int b=0;for(int e=0;e<3;e++)if(pos[c.edge[e].i]<pos[c.edge[e].j])b|=1<<e;
      if(!(c.domain>>b&1))throw runtime_error("valid real route lost by cut");
      I v=c.energy(b);if(v<c.minv)throw runtime_error("cut lower bound on real route");
      s=checked(Z(s)+v);
   }
   I truebill=g.bill(p);
   if(s!=truebill)throw runtime_error("price cancellation failure");
   if(bound>truebill)throw runtime_error("real route violated bound");
 }
};
struct Exact {I opt=INF;long long count=0;vector<int>witness;};
Exact exact_global(const Instance&g){
 Exact x;vector<int>p(g.n);iota(p.begin(),p.end(),0);
 do{if(g.legal(p)){++x.count;I v=g.bill(p);if(v<x.opt)x.opt=v,x.witness=p;}}while(next_permutation(p.begin(),p.end()));
 if(x.opt==INF)throw runtime_error("selftest invalid instance");
 return x;
}
long long verify_all(const Instance&g,const Engine&E){
 long long count=0;vector<int>p(g.n);iota(p.begin(),p.end(),0);
 do{if(g.legal(p)){E.verify_route(p);++count;}}while(next_permutation(p.begin(),p.end()));
 return count;
}
Instance gen(int N,int mode){
 Instance g;g.n=N;g.fixed=rng()%101;g.cap=1LL<<50;g.lo.assign(N,0);g.hi.assign(N,N-1);g.pre.resize(N);g.w.assign(N,vector<I>(N));vector<int>p(N),tok(N),fee(N);iota(p.begin(),p.end(),0);shuffle(p.begin(),p.end(),rng);
 for(int i=0;i<N;i++){tok[i]=rng()%21;fee[i]=1+rng()%20;}
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(i!=j)g.w[i][j]=mode==3?I(rng()%60):I(tok[i]*fee[j]);
 // Guarantee known topological/window-legal witness p.
 if(mode!=0){
   for(int t=0;t<N;t++){
      int i=p[t];g.lo[i]=t-int(rng()%(t+1));g.hi[i]=t+int(rng()%(N-t));
      if(mode==1&&rng()%2)g.lo[i]=0,g.hi[i]=N-1;
      for(int q=0;q<t;q++)if(rng()%5==0){g.pre[i].set(p[q]);g.pre[i]|=g.pre[p[q]];}
   }
 }
 return g;
}
void selftest(int R){
 // Pure artificial additive pair fixture, not claimed to be a true rank-one bill.
 Instance f;f.n=3;f.fixed=0;f.cap=100;f.lo={0,0,0};f.hi={2,2,2};f.pre.resize(3);
 f.w={{0,0,7},{5,0,0},{0,9,0}};
 auto ex=exact_global(f);Engine e(f,true,ex.opt);e.run(20,2);
 if(e.root!=0||e.bound!=5||ex.opt!=5||e.cut_added!=1||verify_all(f,e)!=6)throw runtime_error("three-city fixture failed");
 // Two sources: rank-one legitimate bill and adversarial generic pair cost.
 long long routes[4]{},ncase[4]{},added[4]{},improved[4]{},coords[4]{},poscoord[4]{},marg[4]{};
 I total[4]{};
 for(int r=0;r<R;r++){
    int mode=r%4;int N=3+rng()%6;auto g=gen(N,mode);
    auto q=exact_global(g);Engine m(g,true,q.opt);m.run(100,3,10.,true);
    auto ct=verify_all(g,m);if(ct!=q.count)throw runtime_error("route count mismatch");
    ncase[mode]++;routes[mode]+=ct;added[mode]+=m.cut_added;
    improved[mode]+=m.bound>m.root;coords[mode]+=m.updates;poscoord[mode]+=m.positive_updates;marg[mode]+=m.marg_checks;total[mode]+=m.bound-m.root;
 }
 cout<<"fixture_root,fixture_final,fixture_exact\n"<<e.root<<","<<e.bound<<","<<ex.opt<<"\n";
 cout<<"mode,cases,legal_permutations,marginal_checks,cuts,improved,coordinate_updates,positive_coordinate_updates,total_tightening\n";
 for(int a=0;a<4;a++)cout<<a<<","<<ncase[a]<<","<<routes[a]<<","<<marg[a]<<","<<added[a]<<","<<improved[a]<<","<<coords[a]<<","<<poscoord[a]<<","<<total[a]<<"\n";
}
}
#ifndef ASTRA_TRIANGLE_NO_MAIN
int main(int argc,char**argv){
 using namespace tri13;
 auto start=chrono::steady_clock::now();
 try{
  if(argc>1&&string(argv[1])=="--selftest"){
    int R=argc>2?stoi(argv[2]):400;if(argc>3)rng.seed(stoull(argv[3]));selftest(R);return 0;
  }
  int maxcuts=argc>1?stoi(argv[1]):100,sweeps=argc>2?stoi(argv[2]):2;double seconds=argc>3?stod(argv[3]):0.5;
  bool audit=argc>4&&string(argv[4])=="--exhaust";
  auto g=Instance::load();Exact q;if(audit){if(g.n>9)throw runtime_error("exhaust n>9");q=exact_global(g);}
  Engine E(g,audit,q.opt);
  E.run(maxcuts,sweeps,seconds,true);
  long long checked=0;if(audit)checked=verify_all(g,E);
  cout<<g.n<<","<<E.k<<","<<g.cap<<","<<E.root<<","<<E.bound<<","<<E.bound-E.root<<","<<E.cut_added<<","<<E.updates<<","<<E.positive_updates<<","<<E.insert_gain<<","<<E.coord_gain<<","<<E.solves<<","<<E.tri_scans<<","<<E.marg_checks<<","<<checked<<","<<(q.opt==INF?-1:q.opt)<<","<<setprecision(9)<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<"\n";
 }catch(const exception&e){cerr<<"ERROR "<<e.what()<<"\n";return 1;}
}

#endif
