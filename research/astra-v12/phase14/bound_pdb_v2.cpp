// Additive rank-preserving chain-pattern databases and implicit primal search.
// Independent development, no table answers. Run: bound_pdb seconds [warm_file|-] [audit|search]
#define main astra_joint_old_main
#include "../old/AstraJoint.cpp"
#undef main
using namespace routing;
namespace pdb {
using I=long long;
using Z=__int128_t;
constexpr int K=16;
constexpr I SCALE=5000000, NONE=-2147483648LL, CLAMP=-1000000000LL, INF64=(1LL<<60), BAD=-INF64;
using Qs=array<int,K>;
int k, groupMode=0, mu=1000;
vector<Seq> ch;
int len[K], cha[Max], ra[Max], req[Max][K], W[Max][Max];
vector<I> op[K], inside[K];
int lcnt[K][Max+1], hcnt[K][Max+1];
bool split=true,useMerge=true; bool radixOK=true; uint64_t stride[K];
int deadline_ms=3500;
double endt=3.60;
long long anchor=1;
Seq best;
Sol bestSol;
long double bestV=-1;
I floorFee(I c) {return (I)((Z)SCALE*mu*c/((Z)capB*1000));}
I upGain(I g) {return (I)(((Z)SCALE*g+anchor-1)/anchor);}
I scoreWeight(int a,int b){return upGain(arc[a][b].gain)-(SCALE/500000)*arc[a][b].risk;}
long double value(const Sol&s) {return (Q+(long double)s.arcs.gain)*expl(-(long double)s.bill/capB-(long double)s.arcs.risk/500000);}
void offer(const Seq&p) {
 auto s=eval(p);if(s.bill>capB)return;
 auto v=value(s);
 if(v>bestV){best=p;bestV=v;bestSol=s;}
}
void cover(){
 int match[Max];fill_n(match,n,-1);
 for(int i=0;i<n;i++){
   bitset<Max> seen;
   auto aug=[&](auto&& f,int u)->bool{
      for(size_t j=succs[u]._Find_first();j<(size_t)n;j=succs[u]._Find_next(j))if(!seen[j]){
        seen.set(j);if(match[j]<0||f(f,match[j])){match[j]=u;return true;}}
      return false;};
   aug(aug,i);
 }
 int next[Max];fill_n(next,n,-1);
 for(int j=0;j<n;j++)if(match[j]>=0)next[match[j]]=j;
 for(int j=0;j<n;j++)if(match[j]<0){Seq p;for(int u=j;u>=0;u=next[u])p.push_back(u);ch.push_back(move(p));}
 k=ch.size();if(k>K)return; uint64_t product=1;
 for(int a=0;a<k;a++){len[a]=ch[a].size();stride[a]=product;if(product>UINT64_MAX/(len[a]+1)/(k+1))radixOK=false;else product*=len[a]+1;for(int z=0;z<len[a];z++){int j=ch[a][z];cha[j]=a;ra[j]=z;}}
 for(int j=0;j<n;j++)for(size_t v=preds[j]._Find_first();v<(size_t)n;v=preds[j]._Find_next(v))req[j][cha[v]]=max(req[j][cha[v]],ra[v]+1);
 // Forced order by disjoint windows, including common boundary since ranks distinct.
 for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i!=j&&Hi[i]<=Lo[j])req[j][cha[i]]=max(req[j][cha[i]],ra[i]+1);
 for(int a=0;a<k;a++){
   op[a].assign(len[a]+1,0);inside[a]=op[a];
   for(int i=0;i<len[a];i++)op[a][i+1]=op[a][i]+job[ch[a][i]].tok;
   for(int i=len[a]-1;i>=0;i--)inside[a][i]=inside[a][i+1]+op[a][i]*job[ch[a][i]].fee;
   for(int t=0;t<=n;t++){
      for(int j:ch[a]){lcnt[a][t]+=(Hi[j]<t);hcnt[a][t]+=(Lo[j]<t);}
   }
 }
}
struct Cross{
 int a,b;vector<I>d;
 Cross(int aa,int bb):a(aa),b(bb),d((len[a]+1)*(len[b]+1),INF64) {
  auto ix=[&](int i,int j){return i*(len[b]+1)+j;};
  d[ix(len[a],len[b])]=0;
  for(int x=len[a];x>=0;x--)for(int y=len[b];y>=0;y--){
   I v=d[ix(x,y)];
   if(x<len[a]&&y>=req[ch[a][x]][b]&&d[ix(x+1,y)]<INF64)v=min(v,op[b][y]*job[ch[a][x]].fee+d[ix(x+1,y)]);
   if(y<len[b]&&x>=req[ch[b][y]][a]&&d[ix(x,y+1)]<INF64)v=min(v,op[a][x]*job[ch[b][y]].fee+d[ix(x,y+1)]);
   d[ix(x,y)]=v;
  }
 }
 I get(const Qs&q) const{return d[q[a]*(len[b]+1)+q[b]];}
};
vector<Cross> cross;
I costlb(const Qs&q){
 I v=0;for(int a=0;a<k;a++)v+=inside[a][q[a]];
 for(const auto&e:cross){I x=e.get(q);if(x>=INF64)return INF64;v+=x;}return v;
}
bool lexWin(int a,int b){return !preds[a][b]&&!(succs[a]&preds[b]).any();}
struct Pattern{
 int a,b,m,L1,L2,types, ext;
 vector<int> resmin,resmax;
 vector<int> w,wo;
 struct Row {int lo=1,hi=0;size_t off=0;};
 vector<Row> rows;vector<int32_t> V;
 long long cells=0;bool built=false;
 Pattern(int a_,int b_):a(a_),b(b_),m(n-len[a]-(b>=0?len[b]:0)),L1(len[a]),L2(b>=0?len[b]:0),types(b>=0?3:2),ext(types-1){
   resmin.assign(n+1,0);resmax=resmin;
   for(int z=0;z<k;z++)if(z!=a&&z!=b)for(int t=0;t<=n;t++){resmin[t]+=lcnt[z][t];resmax[t]+=hcnt[z][t];}
   rows.resize((L1+1)*(L2+1));size_t off=0;
   for(int x=0;x<=L1;x++)for(int y=0;y<=L2;y++){
     int u=x+y, l=0,h=m;
     if(x)l=max(l,Lo[ch[a][x-1]]+1-u);
     if(x<L1)h=min(h,Hi[ch[a][x]]-u);
     if(b>=0){
       if(y)l=max(l,Lo[ch[b][y-1]]+1-u);
       if(y<L2)h=min(h,Hi[ch[b][y]]-u);
       if(x&&y<req[ch[a][x-1]][b])continue;
       if(y&&x<req[ch[b][y-1]][a])continue;
     }
     while(l<=h&&(resmin[u+l]>l||resmax[u+l]<l))++l;
     while(l<=h&&(resmin[u+h]>h||resmax[u+h]<h))--h;
     if(l<=h){rows[idx(x,y)]={l,h,off};off+=(h-l+1)*types;}
   }
   cells=off;
 }
 int idx(int x,int y)const{return x*(L2+1)+y;}
 I get(int x,int y,int z,int l)const{
   auto&r=rows[idx(x,y)];if(z<r.lo||z>r.hi)return NONE;
   return V[r.off+(z-r.lo)*types+l];
 }
 I get(const Qs&q,int t,int last)const{
   int x=q[a],y=(b>=0?q[b]:0),l=(last==a?0:(b>=0&&last==b?1:ext));
   return get(x,y,t-x-y,l);
 }
 bool samegroup(int a_,int b_) const{return (a_==a&&b_==b)||(a_==b&&b_==a);}
 bool build(double deadline){
   // Arc from anonymous predecessor is the best compatible outside arc at the exact rank.
   w.assign((L1+L2)*(n+1),(int)NONE);wo=w;
   auto half=[](int q){return q>=0?(q+1)/2:q/2;};
   for(int v=0;v<L1+L2;v++){
      int j=v<L1?ch[a][v]:ch[b][v-L1];
      auto *f=w.data()+v*(n+1);
      f[0]=0;
      for(int i=0;i<n;i++)if(cha[i]!=a&&cha[i]!=b&&lexWin(i,j)){
        int vv=split?half(W[i][j]):W[i][j];for(int t=max(Lo[i]+1,Lo[j]);t<=min(Hi[i]+1,Hi[j]);t++)f[t]=max(f[t],vv);
      }
      if(split){
       auto *fout=wo.data()+v*(n+1);
       for(int i=0;i<n;i++)if(cha[i]!=a&&cha[i]!=b&&lexWin(j,i)){
        int vv=half(W[j][i]);for(int t=max(Lo[j]+1,Lo[i]);t<=min(Hi[j]+1,Hi[i]);t++)fout[t]=max(fout[t],vv);
       }
      }
   }
   V.assign(cells,(int32_t)NONE);
   long long visited=0;
   for(int x=L1;x>=0;x--)for(int y=L2;y>=0;y--){
     auto&r=rows[idx(x,y)];if(r.lo>r.hi)continue;
     int j=x<L1?ch[a][x]:-1, h=(b>=0&&y<L2)?ch[b][y]:-1;
     if(j>=0&&b>=0&&y<req[j][b])j=-1;
     if(h>=0&&x<req[h][a])h=-1;
     I o=op[a][x]+(b>=0?op[b][y]:0);
     I c1=j>=0?floorFee(o*job[j].fee):0,c2=h>=0?floorFee(o*job[h].fee):0;
     int prev1=x?ch[a][x-1]:-1, prev2=(b>=0&&y)?ch[b][y-1]:-1;
     auto *cur=V.data()+r.off;
     for(int z=r.hi;z>=r.lo;--z){
       if((++visited&32767)==0&&sec()>deadline)return false;
       int t=x+y+z;
       if(z<resmin[t]||z>resmax[t])continue;
       auto* f=cur+(z-r.lo)*types;
       if(t==n){for(int l=0;l<types;l++)f[l]=0;continue;}
       I vd=z<m?get(x,y,z+1,ext):NONE;
       I v1=j>=0&&Lo[j]<=t&&t<=Hi[j]?get(x+1,y,z,0):NONE;
       I v2=h>=0&&Lo[h]<=t&&t<=Hi[h]?get(x,y+1,z,1):NONE;
       auto mx=[&](I p,int r1,int r2){I v=p;if(v1!=NONE&&r1!=NONE)v=max(v,max(CLAMP,v1+r1-c1));if(v2!=NONE&&r2!=NONE)v=max(v,max(CLAMP,v2+r2-c2));return v==NONE?(int32_t)NONE:(int32_t)max(CLAMP,v);};
       I vd1=vd,vd2=vd;
       if(split&&vd!=NONE){
          if(prev1>=0){I u=wo[(x-1)*(n+1)+t];vd1=u==NONE?NONE:max(CLAMP,vd+u);}
          if(prev2>=0){I u=wo[(L1+y-1)*(n+1)+t];vd2=u==NONE?NONE:max(CLAMP,vd+u);}
       }
       if(prev1>=0&&Lo[prev1]<=t-1&&t-1<=Hi[prev1])f[0]=mx(vd1,j>=0?W[prev1][j]:(int)NONE,h>=0?W[prev1][h]:(int)NONE);
       if(prev2>=0&&Lo[prev2]<=t-1&&t-1<=Hi[prev2])f[1]=mx(vd2,j>=0?W[prev2][j]:(int)NONE,h>=0?W[prev2][h]:(int)NONE);
       if(z||t==0)f[ext]=mx(vd,j>=0?w[x*(n+1)+t]:(int)NONE,h>=0?w[(L1+y)*(n+1)+t]:(int)NONE);
     }
   }
   built=true;return true;
 }
};
vector<unique_ptr<Pattern>> patterns;
vector<int> single, pairId[K];
vector<vector<int>> partitions; // pattern ids
size_t cells=0;
I H(const Qs&q,int t,int last){
 I ans=INF64;
 for(const auto&p:partitions){
   I v=0;bool feasible=1;
   for(int id:p){I u=patterns[id]->get(q,t,last);if(u==NONE){feasible=0;break;}v+=u;}
   if(!feasible)return BAD;
   for(auto &e:cross){
     bool matched=false;for(int id:p)if(patterns[id]->samegroup(e.a,e.b)){matched=true;break;}
     if(!matched){I c=e.get(q);if(c>=INF64)return BAD;v-=floorFee(c);}
   }
   ans=min(ans,v);
 }
 return ans;
}
bool prep(double deadline,int mode){
 patterns.clear();partitions.clear();cells=0;
 for(int a=0;a<k;a++){
   auto p=make_unique<Pattern>(a,-1);
   if(cells+p->cells>45000000||!p->build(deadline))return false;
   cells+=p->cells;patterns.push_back(move(p));
 }
 vector<int> singles(k);iota(singles.begin(),singles.end(),0);partitions.push_back(singles);
 if(mode==0)return true;
 vector<pair<long long,pair<int,int>>> order;
 // Favor pair patterns of largest attainable overlap in rank; actual size used as second factor.
 for(int a=0;a<k;a++)for(int b=a+1;b<k;b++){
   long long w=0;for(int t=0;t<n;t++)w+=min(hcnt[a][t+1]-lcnt[a][t],hcnt[b][t+1]-lcnt[b][t]);
   order.push_back({w,{a,b}});
 }
 sort(order.rbegin(),order.rend());
 vector<vector<int>> pi(k,vector<int>(k,-1));
 for(auto [_,ab]:order){
   auto [a,b]=ab;
   if(sec()>deadline-.03)break;
   auto p=make_unique<Pattern>(a,b);
   if(cells+p->cells>45000000)continue;
   if(!p->build(deadline))break;
   int id=patterns.size();cells+=p->cells;patterns.push_back(move(p));pi[a][b]=pi[b][a]=id;
   vector<int> co;for(int z=0;z<k;z++)if(z!=a&&z!=b)co.push_back(z);co.push_back(id);partitions.push_back(move(co));
   for(int a1=0;a1<k;a1++)if(a1!=a&&a1!=b)for(int b1=a1+1;b1<k;b1++)if(b1!=a&&b1!=b&&pi[a1][b1]>=0){vector<int>pp;for(int z=0;z<k;z++)if(z!=a&&z!=b&&z!=a1&&z!=b1)pp.push_back(z);pp.push_back(id);pp.push_back(pi[a1][b1]);partitions.push_back(move(pp));}
   // Four-pattern combinatorics can overwhelm query. Limit fully built pair DB count.
   if(patterns.size()>=size_t(k+3)||mode==1)break;
 }
 return true;
}
struct State{Qs q{};uint64_t id=0;int t=0,last=-1;I o=0,c=0,g=0,r=0;};
bool advance(const State&s,int a,State&v){
 if(s.q[a]>=len[a])return false;int j=ch[a][s.q[a]];
 if(s.t<Lo[j]||s.t>Hi[j])return false;
 for(int b=0;b<k;b++)if(s.q[b]<req[j][b])return false;
 v=s;v.t++;v.q[a]++;if(radixOK)v.id+=stride[a];v.c+=v.o*job[j].fee;v.o+=job[j].tok;
 for(int b=0;b<k;b++)if(v.q[b]<lcnt[b][v.t])return false;
 int i=s.last<0?n:ch[s.last][s.q[s.last]-1];v.g+=arc[i][j].gain;v.r+=arc[i][j].risk;v.last=a;
 return true;
}
long long expansions=0,completed=0,pruneBudget=0,pruneD=0;
I priority(const State&s){
 I cmin=costlb(s.q);if(cmin>=INF64||cmin+s.c+fixedBill>capB){pruneBudget++;return BAD;}
 I h=H(s.q,s.t,s.last);
 if(h==BAD){pruneD++;return BAD;}
 I v=upGain(s.g)-(SCALE/500000)*s.r-floorFee(s.c)+h;
 return v;
}
}
namespace pdb {
void cheapGreedy(){
 for(int scheme=0;scheme<3&&sec()<endt-.05;scheme++){
  State s;Seq p;
  while(s.t<n){
    int sel=-1;State nx;long double bst=-1e100;
    for(int a=0;a<k;a++){State v;if(!advance(s,a,v))continue;I c=costlb(v.q);if(c>=INF64||fixedBill+v.c+c>capB)continue;
      long double z=-(long double)(v.c+c)/capB;
      if(scheme==1)z+=.005L*(v.g-s.g)/max<I>(1,anchor)-.005L*(v.r-s.r)/500000;
      if(scheme==2)z=-16.L*(v.c+c)/capB+((long double)v.g-s.g)/anchor-(v.r-s.r)/500000.L;
      if(sel<0||z>bst){sel=a;nx=v;bst=z;}
    }
    if(sel<0)break;
    s=nx;p.push_back(ch[sel][s.q[sel]-1]);
  }
  offer(p);
 }
}
struct Node{State s;int par=-1,task=-1;I pri=BAD;int same=-1;bool active=true;};
long long arena_peak=0,rollouts=0,mergeReject=0,mergeDominated=0,mergedStates=0;
bool scalar_ge(const State&a,const State&b){
 Z z=(Z)(a.g-b.g)*500000*1000*capB-(Z)(a.r-b.r)*anchor*1000*capB-(Z)(a.c-b.c)*mu*anchor*500000;
 return z>=0;
}
void search(double deadline){
 // Conservative budget for vectors, hash nodes, queue. Still measure actual RSS externally.
 size_t est=220ULL*1024*1024;est=est>cells*4?est-cells*4:0;
 size_t maxNodes=max<size_t>(10000,min<size_t>(1200000,est/(sizeof(Node)+64)));
 vector<Node> arena;arena.reserve(maxNodes);
 priority_queue<pair<I,int>> pq;
 unordered_map<uint64_t,int> trans;
 if(useMerge&&radixOK){trans.max_load_factor(.85);trans.reserve(maxNodes/2);}
 auto put=[&](const State&s,int par,int j,I p){
   int ni=arena.size(),head=-1;uint64_t key=s.id*(k+1)+(s.last+1);
   if(useMerge&&radixOK){
      auto it=trans.find(key);
      if(it!=trans.end()){
        head=it->second;
        for(int a=head;a>=0;a=arena[a].same){
          const State&u=arena[a].s;
          if(u.c<=s.c&&scalar_ge(u,s)){++mergeReject;return -1;}
        }
        // Every removed label has a representative with no more bill and >= exact scalar score.
        int cur=head, prev=-1;
        while(cur>=0){int next=arena[cur].same;
          if(s.c<=arena[cur].s.c&&scalar_ge(s,arena[cur].s)){
             ++mergeDominated;arena[cur].active=false;
             if(prev<0)head=next;else arena[prev].same=next;
          }else prev=cur;
          cur=next;
        }
        it->second=ni;
      }else trans.emplace(key,ni);
   }
   arena.push_back({s,par,j,p,head,true});return ni;
 };
 State root;I v=priority(root);if(v==BAD)return;
 int rr=put(root,-1,-1,v);pq.push({v,rr});
 while(!pq.empty()&&sec()<deadline&&arena.size()+n*k<maxNodes){
   auto [pr,ix]=pq.top();pq.pop();
   if(!arena[ix].active)continue;
   ++rollouts;
   State s=arena[ix].s;
   while(s.t<n&&sec()<deadline&&arena.size()+k<maxNodes){
     ++expansions;
     int bx=-1;I bv=BAD;
     vector<pair<I,int>> children;
     for(int a=0;a<k;a++){
       State c;if(!advance(s,a,c))continue;
       I pv=priority(c);if(pv==BAD)continue;
       int ni=put(c,ix,ch[a][c.q[a]-1],pv);if(ni<0)continue;
       if(bx<0||pv>bv){bx=ni;bv=pv;}
       children.push_back({pv,ni});
     }
     if(bx<0)break;
     for(auto p:children)if(p.second!=bx)pq.push(p);
     ix=bx;s=arena[ix].s;
   }
   if(s.t==n){
     ++completed;Seq p;for(int i=ix;arena[i].par>=0;i=arena[i].par)p.push_back(arena[i].task);
     reverse(p.begin(),p.end());offer(p);
   }
 }
 arena_peak=max<long long>(arena_peak,arena.size());mergedStates=trans.size();
}
long long auditRoutes=0,auditPrefixes=0;
bool auditOK=true;
void audit(){
 // Enumerate all structural feasible permutations, not merely budget feasible.
 // Test conditional PDB and pair-bill inequalities at every original prefix.
 if(n>10){cerr<<"audit n too large\n";return;}
 Seq p;vector<State> st{State{}};
 function<void(const State&)> dfs=[&](const State&s){
   if(s.t==n){
     auditRoutes++;offer(p);
     for(const State&v:st){
       auditPrefixes++;I cost=s.c-v.c,g=s.g-v.g,r=s.r-v.r;
       I cm=costlb(v.q),h=H(v.q,v.t,v.last);
       if(cm>cost||h==BAD){auditOK=false;cerr<<"FAIL cost/dead t="<<v.t<<'\n';return;}
       // H/SCALE >= G_s/anchor - R_s/500000 - mu*cost_s/(1000B).
       Z den=(Z)anchor*500000*1000*capB;
       Z num=(Z)g*500000*1000*capB-(Z)r*anchor*1000*capB-(Z)mu*cost*anchor*500000;
       if((Z)h*den<num*SCALE){auditOK=false;cerr<<"FAIL scalar t="<<v.t<<" h="<<h<<'\n';return;}
       // Compare *every* stored pattern partition separately too.
       for(const auto& pp:partitions){
          I u=0;for(int id:pp){I z=patterns[id]->get(v.q,v.t,v.last);if(z==NONE){auditOK=false;return;}u+=z;}
          for(auto&e:cross){bool matched=false;for(int id:pp)if(patterns[id]->samegroup(e.a,e.b))matched=true;if(!matched)u-=floorFee(e.get(v.q));}
          if((Z)u*den<num*SCALE){auditOK=false;cerr<<"FAIL partition t="<<v.t<<'\n';return;}
       }
     }
     return;
   }
   for(int a=0;a<k;a++){State v;if(advance(s,a,v)){p.push_back(ch[a][v.q[a]-1]);st.push_back(v);dfs(v);st.pop_back();p.pop_back();}}
 };
 State root;dfs(root);
}
}
int main(int argc,char**argv){
 using namespace pdb;
 if(argc>1)endt=stod(argv[1]);int mode=argc>3?stoi(argv[3]):2;
 string warm=argc>2?argv[2]:"-";string action=argc>4?argv[4]:"search";
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 if(warm!="-"){ifstream f(warm);Seq p;int j;while(f>>j)p.push_back(j-1);offer(p);}
 cover();
 if(k>K){if(best.empty())return 3;for(int j:best)cout<<j+1<<' ';cout<<'\n';cerr<<"{\"unsupported\":true,\"k\":"<<k<<"}\n";return 0;}
 for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)cross.emplace_back(a,b);
 anchor=max<I>(1,Q+40000LL*(n-1));
 cheapGreedy();
 if(bestV>=0)anchor=max<I>(1,Q+bestSol.arcs.gain);
 // Anchor floor protects the fixed-point pattern value representation. This is only a
 // chosen scalarization; any positive anchor gives a valid nonlinear tangent bound.
 anchor=max<I>(anchor,Q+40000LL*(n-1));anchor=max<I>(1,anchor);
 long double initial=bestV;
 int argmu=argc>5?stoi(argv[5]):1000;mu=argmu;split=argc<=6||stoi(argv[6])!=0;useMerge=argc<=7||stoi(argv[7])!=0;
 if(mu<0||mu>512000)return 2;
 for(int i=0;i<=n;i++)for(int j=0;j<n;j++)W[i][j]=scoreWeight(i,j);
 double pstart=sec();
 bool ok=prep(action=="audit"?endt-.01:min(endt-.05,pstart+(endt-pstart)*.48),mode);
 double psec=sec()-pstart;
 I hu=ok?H(Qs{},0,-1):BAD;
 if(action=="audit"){if(!ok)return 4;audit();}
 else if(ok)search(endt-.025);
 // True normalized score UB from chosen tangent (not a proof of primal optimum).
 long double ub=0;if(hu!=BAD&&Q+100000LL*(n-1)>0){
   I cl=costlb(Qs{});
   long double correction=mu>=1000?(mu/1000.L-1)*(capB-fixedBill)/capB:(mu/1000.L-1)*(long double)cl/capB;
   ub=100.L*anchor/max<I>(1,Q+100000LL*(n-1))*expl((long double)Q/anchor-1+(long double)hu/SCALE-(long double)fixedBill/capB+correction);
 }
 if(!best.empty()){for(int i=0;i<n;i++)cout<<best[i]+1<<(i+1==n?'\n':' ');}
 cerr<<setprecision(15)<<"{\"n\":"<<n<<",\"k\":"<<k<<",\"mu\":"<<mu<<",\"anchor\":"<<anchor<<",\"mode\":"<<mode<<",\"patterns\":"<<patterns.size()<<",\"partitions\":"<<partitions.size()<<",\"cells\":"<<cells<<",\"prepare_ok\":"<<(ok?"true":"false")<<",\"prepare_sec\":"<<psec<<",\"root_scalar_ub\":"<<hu<<",\"root_score_ub_approx\":"<<ub<<",\"initial_raw\":"<<initial<<",\"best_raw\":"<<bestV<<",\"expansion\":"<<expansions<<",\"rollouts\":"<<rollouts<<",\"completed\":"<<completed<<",\"arena_peak\":"<<arena_peak<<",\"split\":"<<split<<",\"useMerge\":"<<useMerge<<",\"merge_reject\":"<<mergeReject<<",\"merge_dominated\":"<<mergeDominated<<",\"merge_states\":"<<mergedStates<<",\"budget_reject\":"<<pruneBudget<<",\"projection_reject\":"<<pruneD<<",\"audit_ok\":"<<(auditOK?"true":"false")<<",\"audit_routes\":"<<auditRoutes<<",\"audit_prefixes\":"<<auditPrefixes<<",\"time\":"<<sec()<<"}\n";
 if(!auditOK)return 5;
 return best.empty()?3:0;
}
