// All binary parenthesizations AND all child orientations of a variable-length atom sequence.
// Reuse original reader and interval acceptance, no old file changes.
#define ASTRA_TREE_INCLUDED
#include "tree.cpp"
#undef main
namespace forest{
using namespace ordered_tree;
using Int=__int128_t;
constexpr int K=42;
struct Atom{int x,y,lo,hi;Data v;Int w;};
Atom at[K];int M;
int lower[K][K+1],upper[K][K+1],pmin[K],pmax[K],splitOK[K][K+1];
struct Cell{int first,last;Int w;Data d;};
struct Cache{vector<Cell> q;bool ready=false;};
unordered_map<int,Cache> table;
unsigned long long seen=0,rels=0,expanded=0,allocated=0;
bool freeStarts=true;
int offset[K+1];
Int crossing(int i,int j,int k,int l){return coeff*(px[offset[j]]-px[offset[i]])*(py[offset[l]]-py[offset[k]]);}
Cache none;
Int val[K*K];Data data0[K*K];
Cache& dp(int i,int j,int s){
 if(abortSearch||s<lower[i][j]||s>upper[i][j])return none;
 int key=(i*(K+1)+j)*(Max+1)+(freeStarts?0:s);
 auto &c=table[key];if(c.ready)return c;
 if(!(++seen&1023)&&(sec()>deadline||allocated>2250000||arena.size()>3800000||seen>350000)){abortSearch=true;return none;}
 c.ready=true;
 if(j==i+1){c.q.push_back({i,i,at[i].w,at[i].v});allocated++;return c;}
 struct Pair{Cache *l,*r;Int fee;};vector<Pair> cand;
 for(int h=i+1;h<j;h++){
  auto &a=dp(i,h,s);
  if(!a.q.empty()){
   auto &b=dp(h,j,s+offset[h]-offset[i]);if(!b.q.empty())cand.push_back({&a,&b,crossing(i,h,h,j)});
  }
  if(splitOK[h][j]<i){
   auto &x=dp(h,j,s);
   if(!x.q.empty()){
    auto &y=dp(i,h,s+offset[j]-offset[h]);if(!y.q.empty())cand.push_back({&x,&y,crossing(h,j,i,h)});
   }
  }
  if(abortSearch)return none;
 }
 vector<int> hit;
 int lhs[K*K],rhs[K*K];
 for(auto e:cand){
    ++rels;
    for(auto &a:e.l->q){
       Int base=a.w-e.fee;
       for(auto &b:e.r->q){
         ++expanded;
         int p=a.first*K+b.last;
         Int w=base+b.w+edge[at[a.last].y][at[b.first].x];
         if(w>val[p]){
            if(val[p]==bot)hit.push_back(p);
            val[p]=w;lhs[p]=a.d.id;rhs[p]=b.d.id;
            auto z=arc[initial[at[a.last].y]][initial[at[b.first].x]];
            data0[p]={a.d.g+b.d.g+z.gain,a.d.r+b.d.r+z.risk,a.d.c+b.d.c+L(e.fee/coeff),0};
         }
       }
    }
    if(sec()>deadline){abortSearch=true;return none;}
 }
 c.q.reserve(hit.size());allocated+=hit.size();
 for(int p:hit){
   Data d=data0[p];d.id=int(arena.size());arena.push_back({lhs[p],rhs[p]});
   c.q.push_back({p/K,p%K,val[p],d});
   if(i==0&&j==M){
     if(val[p]>top){top=val[p];topId=d.id;}
     check(d.g,d.r,d.c,d.id);
   }
   val[p]=bot;
 }
 return c;
}
int go(int ac,char**av){
 AstraTextReader input;if(!input.load()||!input.finish()||ac<2)return 2;
 if(n==1&&Q==0)Q=1;
 ifstream f(av[1]);initial.resize(n);
 for(auto&i:initial){if(!(f>>i)||i<1||i>n)return 2;--i;}
 M=min(n,ac>2?atoi(av[2]):32);deadline=ac>3?atof(av[3]):2.8;
 if(M<1||M>K)return 2;
 champ=initial;ev=eval(champ);if(ev.bill>capB)return 2;
 auto e=astra_pareto::exp_interval(ev.bill,ev.arcs.risk,capB);
 H=max(1,Q+ev.arcs.gain);winlo=Int(Q+ev.arcs.gain)*e.lo;winhi=Int(Q+ev.arcs.gain)*e.hi;
 coeff=Int(500000)*H;
 Int initialW=W(ev);long double before=pts(ev);
 for(int i=0;i<n;i++){
   px[i+1]=px[i]+job[initial[i]].tok;py[i+1]=py[i]+job[initial[i]].fee;
   for(int j=0;j<n;j++){
     auto a=arc[initial[i]][initial[j]];
     edge[i][j]=(Int(500000)*a.gain-Int(H)*a.risk)*capB;
   }
 }
 vector<int> ids(n-1);iota(ids.begin(),ids.end(),1);
 stable_sort(ids.begin(),ids.end(),[](int i,int j){return edge[i-1][i]<edge[j-1][j];});
 ids.resize(M-1);sort(ids.begin(),ids.end());ids.push_back(n);
 int belong[Max]{};
 for(int i=0;i<M;i++){
  offset[i+1]=ids[i];auto &a=at[i];a.x=offset[i];a.y=ids[i]-1;
  a.lo=0;a.hi=n-(a.y-a.x+1);
  for(int h=a.x;h<=a.y;h++){
    int u=initial[h];belong[u]=i;a.lo=max(a.lo,Lo[u]-(h-a.x));a.hi=min(a.hi,Hi[u]-(h-a.x));
    if(h==a.x)a.v.id=-1-u;
    else{
      auto z=arc[initial[h-1]][u];a.v.g+=z.gain;a.v.r+=z.risk;
      a.v.c+=(px[h]-px[a.x])*job[u].fee;
      arena.push_back({a.v.id,-1-u});a.v.id=int(arena.size())-1;
    }
  }
  a.w=(Int(500000)*a.v.g-Int(H)*a.v.r)*capB-coeff*a.v.c;
  freeStarts&=a.lo==0&&a.hi==n-(a.y-a.x+1);
 }
 for(int i=0;i<M;i++)for(int j=i+1;j<=M;j++){
   int len=offset[j]-offset[i];upper[i][j]=n-len;splitOK[i][j]=-1;
   for(int h=i;h<j;h++){
     lower[i][j]=max(lower[i][j],at[h].lo+offset[h+1]-offset[h]-len);
     upper[i][j]=min(upper[i][j],at[h].hi);
   }
   for(int a=offset[i];a<offset[j];a++)for(int u:pre[initial[a]])
      if(belong[u]<i)splitOK[i][j]=max(splitOK[i][j],belong[u]);
 }
 fill_n(val,K*K,bot);auto &root=dp(0,M,0);
 if(M==1){top=at[0].w;topId=at[0].v.id;}
 L bill=0;
 if(!abortSearch){
   Seq q;trace(topId,q);auto a=eval(q);bill=a.bill;
   if(a.bill>=INF||W(a)!=top||top<initialW)throw logic_error("bad max");
   if(ac>4){ofstream f(av[4]);for(int i:q)f<<i+1<<' ';f<<'\n';}
 }
 for(int i:champ)cout<<i+1<<' ';cout<<"\n";
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(16)<<"{\"complete_scalar\":"<<!abortSearch<<",\"tree\":2,\"n\":"<<n<<",\"atoms\":"<<M<<",\"before\":"<<before<<",\"score\":"<<pts(ev)<<",\"margin\":\""<<str(top-initialW)<<"\",\"scalar_bill\":"<<bill<<",\"states\":"<<allocated<<",\"calls\":"<<seen<<",\"joins\":"<<rels<<",\"comparisons\":"<<expanded<<",\"seconds\":"<<sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<"}\n";
 return 0;
}
}
int main(int ac,char**av){return forest::go(ac,av);}
