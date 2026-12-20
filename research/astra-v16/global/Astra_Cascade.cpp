// cascade.cpp
#define PROJECT_CORE
#define CASCADE_CORE
// cold.cpp
// reader.hpp
// Input and full-order evaluation from the user-provided V15a research source.

#include <bits/stdc++.h>
using namespace std;
namespace routing {
using I64 = long long;
using Seq = vector<int>;
constexpr int Max=501;
constexpr I64 INF=1LL<<61;
using Clock=chrono::steady_clock;
inline const auto start=Clock::now();
inline double sec(){return chrono::duration<double>(Clock::now()-start).count();}
struct Link {
 int gain=0,risk=0;
 Link operator+(Link b)const{return {gain+b.gain,risk+b.risk};}
 Link operator-(Link b)const{return {gain-b.gain,risk-b.risk};}
};
struct Load {
 I64 tok=0,fee=0;
 Load operator+(Load b)const{return {tok+b.tok,fee+b.fee};}
 Load operator-(Load b)const{return {tok-b.tok,fee-b.fee};}
};
inline I64 flip(Load a,Load b){return b.tok*a.fee-a.tok*b.fee;}
inline int n,Q,Lo[Max],Hi[Max],edges;
inline I64 capB,fixedBill;
inline double invB;
inline Link arc[Max][Max];
inline Load job[Max];
inline Seq pre[Max],post[Max],topo;
inline bitset<Max> preds[Max],succs[Max];
inline bool flat=true,freeRun=true;

struct Sol {
 I64 bill=INF;
 Link arcs;
};
inline Sol eval(const Seq&p) {
 if(int(p.size())!=n)return {};
 bitset<Max> seen;
 Sol a{fixedBill,{}};
 I64 tokens=0;
 int prior=n;
 for(int i=0;i<n;i++) {
    int u=p[i];
    if(u<0||u>=n||seen.test(u)||i<Lo[u]||i>Hi[u]||(preds[u]&~seen).any())return {};
    a.bill+=tokens*job[u].fee;tokens+=job[u].tok;
    a.arcs=a.arcs+arc[prior][u];prior=u;seen.set(u);
 }
 return a;
}
// Task data have nonnegative fixed point fields with at most 3 decimal places.
struct AstraTextReader {
 unsigned char buf[65536];
 size_t cursor=0,available=0;
 int get(){
    if(cursor==available){
        available=fread(buf,1,sizeof(buf),stdin);cursor=0;
        if(!available)return EOF;
    }
    return buf[cursor++];
 }
 static bool space(int c){return c==' ' || (c>=9&&c<=13);}
 static bool digit(int c){return c>='0'&&c<='9';}
 int first(){
    int c=get();while(space(c))c=get();
    return c;
 }
 // Call only after the last expected token.
 bool finish(){return first()==EOF && !ferror(stdin);}
 // Parse a complete whitespace-delimited field. Check the bound BEFORE each
 // multiply, and narrow only after validating the exact (scaled) value.
 template<class T>
 bool number(T& out,I64 lo,I64 hi,bool scaled=false,bool orderId=false){
    int c=first();
    const I64 cap=scaled?hi/1000:hi;
    I64 value=0;
    int remaining=10;
    bool seen=false;
    while(digit(c)){
        if(orderId&&remaining--==0)return false;
        int d=c-'0';
        if(value>cap/10||(value==cap/10&&d>cap%10))return false;
        value=value*10+d;seen=true;c=get();
    }
    if(scaled){
        value*=1000;
        if(c=='.'){
            int factor=100;
            for(c=get();digit(c);c=get()){
                if(!factor)return false;
                value+=factor*(c-'0');factor/=10;seen=true;
            }
        }
    }
    if(!seen||(!space(c)&&c!=EOF)||value<lo||value>hi)return false;
    out=static_cast<T>(value);
    return true;
 }
 bool load(){
    I64 initial;
    if(!number(n,1,Max-1)||!number(initial,1,200000)||
       !number(capB,1,1000000000000000LL))return false;
    invB=1./capB;
    for(int u=0;u<n;u++){
        int quality;
        I64 outputPrice;
        if(!number(quality,0,100000,true)||!number(job[u].tok,0,50000)||
           !number(job[u].fee,1,10000)||!number(outputPrice,1,10000))return false;
        Q+=quality;
        fixedBill+=job[u].fee*initial+job[u].tok*outputPrice;
        flat&=flip(job[u],job[0])==0;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(!number(arc[i][j].gain,0,100000,true))return false;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(!number(arc[i][j].risk,0,1000,true))return false;
    }
    if(!number(edges,0,5000))return false;
    freeRun=edges==0;
    for(int i=0;i<edges;++i){
       int x,y;
       if(!number(x,1,n)||!number(y,1,n)||x==y)return false;
       --x;--y;
       if(preds[y].test(x))return false;
       preds[y].set(x);
       pre[y].push_back(x);post[x].push_back(y);
    }
    int deg[Max];
    for(int u=0;u<n;u++){
       if(!number(Lo[u],1,n)||!number(Hi[u],Lo[u],n))return false;
       --Lo[u];--Hi[u];
       freeRun&=Lo[u]==0&&Hi[u]==n-1;
       deg[u]=pre[u].size();if(!deg[u])topo.push_back(u);
    }
    for(int i=0;i<n;i++){
       if(i>=int(topo.size()))return false;
       int u=topo[i];
       Lo[u]=max(Lo[u],int(preds[u].count()));
       for(int v:post[u]){
         preds[v]|=preds[u];preds[v].set(u);Lo[v]=max(Lo[v],Lo[u]+1);
         if(!--deg[v])topo.push_back(v);
       }
    }
    for(auto it=topo.rbegin();it!=topo.rend();++it){
       int u=*it;Hi[u]=min(Hi[u],n-1-int(succs[u].count()));
       if(Lo[u]>Hi[u])return false;
       for(int v:pre[u]){succs[v]|=succs[u];succs[v].set(u);Hi[v]=min(Hi[v],Hi[u]-1);}
    }
    return true;
 }
};
}




// ticket.hpp

// One block rank closes one appointment and releases one appointment.
// This code needs the V15a routing namespace (reader.hpp) only.
namespace ticket {
using namespace routing;
constexpr int MAXK=6, W=2*MAXK, MASK=1<<W;
using I64=long long;
struct Block {
 int a,b,first,last,lo,hi,rel,req;
 I64 tok,fee;
 vector<int> pre;
};
struct Layer {
 int a[W],close;
};
struct Solver {
 int owner[Max]; vector<Block> blocks;
 mt19937 gen;
 vector<Layer> table;
 vector<unsigned short> masks[MAXK+1];
 vector<unsigned char> pred;
 int count=0,success=0;
 int forbid[Max];
 double theta=0; double deadline;
 Solver(int seed,double until):gen(seed),deadline(until){
   fill(forbid,forbid+Max,-1);
   for(int k=1;k<=MAXK;k++)for(int s=0;s<(1<<(2*k));s++)if(__builtin_popcount(s)==k)masks[k].push_back(s);
 }
 double unif(){return (gen()+.5)/4294967296.;}
 void group(const Seq& p,double H,double avg){
  blocks.clear();
  for(int i=0;i<n;){
   int j=i+1;
   while(j<n&&j-i<10){
    auto a=arc[p[j-1]][p[j]];
    double t=a.gain-H*a.risk/500000.;
    if(unif() < clamp((1.+(55000.-t)/90000.)/avg,.01,1.))break;
    ++j;
   }
   Block z{i,j,p[i],p[j-1],0,n,0,0,0,0,{}};
   for(int t=i;t<j;t++){
    int x=p[t]; owner[x]=blocks.size();
    z.lo=max(z.lo,Lo[x]-(t-i));z.hi=min(z.hi,Hi[x]-(t-i));
    z.tok+=job[x].tok; z.fee+=job[x].fee;
   }
   blocks.push_back(move(z)); i=j;
  }
  for(int i=0;i<n;i++)for(int x:pre[i])if(owner[i]!=owner[x])blocks[owner[i]].pre.push_back(owner[x]);
 }
 // Bidding relaxation. Assign a block to a rank by pricing its two
 // neighboring endpoints as if all other blocks stayed at their old sites.
 // Reverse the bill of every crossed block once, before decoupling moves.
 void bid(double H,double mu,int reach,int *target){
   int m=blocks.size();
   vector<I64> o(m+1),p(m+1);
   vector<double> prices(m);
   vector<int> owned(m,-1);
   vector<vector<pair<int,double>>> rows(m);
   vector<int> waiting;
   auto link=[&](int i,int j){
      if(i<0||j>=m)return 0.;
      auto e=arc[blocks[i].last][blocks[j].first];
      return e.gain-H*e.risk/500000.;
   };
   for(int i=0;i<m;i++){
      o[i+1]=o[i]+blocks[i].tok;p[i+1]=p[i]+blocks[i].fee;
      waiting.push_back(i);
   }
   double mix=unif();
   for(int i=0;i<m;i++){
      auto &b=blocks[i];
      for(int j=max(0,i-reach);j<=min(m-1,i+reach);j++){
         int pos=blocks[j].a;
         if(i!=j&&(pos+10<b.lo||pos-10>b.hi))continue;
         double c=((o[j]-o[i])*b.fee-(p[j]-p[i])*b.tok)*mu*H/capB;
         double eff=(j-1==i?0:link(j-1,i))*(1-mix)+(j+1==i?0:link(i,j+1))*mix;
         rows[i].push_back({j,eff-c+(i==j?0:unif()*8500.)});
      }
      target[i]=i;
   }
   for(int it=0;it<8*m&&!waiting.empty();it++){
      int i=waiting.back();waiting.pop_back();
      int col=-1;double a=-1.e99,b=-1.e99;
      for(auto [j,v]:rows[i]){
         v-=prices[j];
         if(v>a){b=a;a=v;col=j;}else b=max(b,v);
      }
      if(owned[col]!=-1)waiting.push_back(owned[col]);
      owned[col]=i;
      prices[col]+=min(2.e5,a-b)+4500.;
   }
   for(int j=0;j<m;j++)if(owned[j]!=-1)target[owned[j]]=j;
 }

 bool bidding=false;
 void allocate(int k,int reach,double H,double mu){
  int target[Max];
  if(bidding)bid(H,mu,reach?reach:50,target);
  int m=blocks.size(); table.resize(m+1); int a[W],w=k*2;
  vector<int> future;
  for(int i=0;i<w;i++)a[i]=i-k;
  for(int i=k;i<m+k;i++)future.push_back(i);
  
  for(int t=0;t<m;t++){
    auto &f=table[t];
    copy(a,a+w,f.a);
    int c=-1;
    for(int i=0;i<w;i++)if(a[i]<=t&&(c<0||a[i]<a[c]))c=i;
    if(reach&&t>=k&&unif()<.66){
      int choices[W],r=0;
      for(int i=0;i<w;i++)if(a[i]<=t)choices[r++]=i;
      c=choices[gen()%r];
    }
    if(bidding&&t>=k){
      double best=1e99;
      for(int i=0;i<w;i++)if(a[i]<=t){
        double price=max(a[i],target[a[i]])+unif()*2.;
        if(price<best){best=price;c=i;}
      }
    }
    f.close=c;
    int j=0;
    if(reach&&future[0]>t+1&&future[0]<m&&unif()<.56){
      int avail=lower_bound(future.begin(),future.end(),min(m,t+reach+1))-future.begin();
      if(avail)j=gen()%avail;
    }
    if(bidding&&future[0]>t+1&&future[0]<m){
      double best=1e99;
      for(int i=0;i<(int)future.size()&&future[i]<m&&i<=reach;i++){
         int h=future[i];
         double price=min(h,target[h])+unif()*2.;
         if(price<best){best=price;j=i;}
      }
    }
    a[c]=future[j]; future.erase(future.begin()+j);
    if(a[c]<m)blocks[a[c]].rel=t+1;
  }
  copy(a,a+w,table[m].a);
  for(auto&z:blocks)for(int i:z.pre)z.req=max(z.req,blocks[i].rel);
 }
 Seq sweep(const Seq& p,double H,double mu,int k,int reach,double avg) {
  group(p,H,avg);
  allocate(k,reach,H,mu);
  int m=blocks.size(),w=2*k,L=1<<w,D=w+1;
  pred.resize(m*L*D);
  vector<double> x(D*L,-1.e99),y(D*L);
  x[((1<<k)-1)*D+w]=0;
  int rank0=0,prev=n;I64 tok0=0;
  int idx[Max];fill(idx,idx+n,-1);
  double factor=H*mu/capB;
  for(int t=0;t<m;t++){
    if((t&15)==0&&sec()>=deadline)return {};
    auto &f=table[t];int c=f.close; int deny[W]; double v[W][W+1];
    int available=0;
    for(int i=0;i<w;i++)if(0<=f.a[i]&&f.a[i]<m)idx[f.a[i]]=i;
    for(int i=0;i<w;i++)if(0<=f.a[i]&&f.a[i]<m){
      auto &b=blocks[f.a[i]];
      if(b.req>t)continue;
      available|=1<<i; deny[i]=0;
      for(int j:b.pre)if(idx[j]>=0)deny[i]|=1<<idx[j];
      for(int j=0;j<=w;j++){
        int a=j==w?prev:(f.a[j]<0||f.a[j]>=m?n:blocks[f.a[j]].last);
        auto e=arc[a][b.first];
        v[i][j]=e.gain-H*e.risk/500000.-(forbid[a]==b.first?theta:0.);
      }
    }
    for(int i=0;i<w;i++)if(0<=f.a[i]&&f.a[i]<m)idx[f.a[i]]=-1;
    for(int s:masks[k])fill_n(y.data()+s*D,D,-1.e99);
    for(int s:masks[k]){
      int ready=available&~s;
      if(!(s>>c&1))ready&=1<<c;
      if(!ready)continue;
      int rank=rank0; I64 tok=tok0; int tails=0;
      double* val=x.data()+s*D;
      if(val[w]>-1.e90)tails=1<<w;
      for(int q=s;q;q&=q-1){
         int j=__builtin_ctz(q);
         if(val[j]>-1.e90)tails|=1<<j;
         if(f.a[j]>=0&&f.a[j]<m){auto &b=blocks[f.a[j]];rank+=b.b-b.a;tok+=b.tok;}
      }
      if(!tails)continue;
      for(int q=ready;q;q&=q-1){
        int i=__builtin_ctz(q); auto &b=blocks[f.a[i]];
        if((deny[i]&~s)||rank<b.lo||rank>b.hi)continue;
        int u=-1;double best=-1.e99;
        for(int h=tails;h;h&=h-1){
          int j=__builtin_ctz(h);
          double profit=val[j]+v[i][j];
          if(profit>best)best=profit,u=j;
        }
        best-=factor*(tok*b.fee);
        int loc=((s|(1<<i))^(1<<c))*D+(i==c?w:i);
        y[loc]=best; pred[t*L*D+loc]=u;
      }
    }
    if(f.a[c]>=0){auto &b=blocks[f.a[c]];rank0+=b.b-b.a;tok0+=b.tok;prev=b.last;}
    else prev=n;
    x.swap(y);
  }
  int s=0;for(int i=0;i<w;i++)if(table[m].a[i]<m)s|=1<<i;
  int j=max_element(x.begin()+s*D,x.begin()+(s+1)*D)-(x.begin()+s*D);
  if(x[s*D+j]<-1.e90)return {};
  Seq ret(n);int left=n;
  for(int t=m-1;t>=0;t--){
    auto &f=table[t]; int i=j==w?f.close:j; auto &b=blocks[f.a[i]];
    j=pred[t*L*D+s*D+j];s=(s|(1<<f.close))^(1<<i);
    left-=b.b-b.a;
    copy(p.begin()+b.a,p.begin()+b.b,ret.begin()+left);
  }
  count++;return ret;
 }
 static double value(Sol a){
    if(n>1&&Q+a.arcs.gain==0)return -1.e100;
    return log(max(1,Q+a.arcs.gain))-a.bill*invB-a.arcs.risk/500000.;
 }
 Seq run(Seq p,bool pulse=false){
  Seq record=p; Sol top=eval(p);
  auto incumbent=eval(p);
  double mu=1;
  while(sec()+.003<deadline){
    int j=count%7;
    if(pulse&&j==0){
      p=record;incumbent=top;
      fill(forbid,forbid+Max,-1);
      for(int i=1;i<n;i++)forbid[p[i-1]]=p[i];
      theta=2000.+unif()*13500.;
    }else if(pulse)theta=(j==1?theta*.43:0.);
    int k=4+(j==1||j==4||j==6)+(j==6);
    int range=j%3==0?0:(j%3==1?21:65);
    double avg=j%3==0?1:1.+unif()*3.4;
    if(bidding&&j%3==0)avg=1.2+unif()*3.;
    auto r=sweep(p,max(1,Q+incumbent.arcs.gain),mu,k,range,avg);
    if(r.empty())break;
    auto b=eval(r);
    if(b.bill>capB){mu=min(80.,mu*1.7);continue;}
    mu=max(1.,mu*.82);
    if(top.bill>capB||value(b)>value(top)+1.e-12){record=r;top=b;success++;}
    if(theta>0||incumbent.bill>capB||value(b)>value(incumbent)+1.e-12){
      p.swap(r);incumbent=b;
    }
  }
  return record;
 }
};
}


// Adjacency assignment with degree constraints, then deadline-safe
// extraction and exact scalar optimization on independent calendars.
using namespace routing;
struct Guide {
  double H,price[Max],cost[Max][Max];
  I64 delta[Max][Max];
  int match[Max];
  void fit(){
    H=max(1,Q+73000*(n-1));
    Seq order=topo;
    sort(order.begin(),order.end(),[](int x,int y){return job[x].tok*job[y].fee<job[y].tok*job[x].fee;});
    I64 minCost=fixedBill;
    vector<Load> a(n+1);
    for(int t=0;t<n;t++){
      a[t+1]=a[t]+job[order[t]];
      minCost+=a[t].tok*job[order[t]].fee;
    }
    auto lower=[&](Load item)->I64{
      int z=lower_bound(order.begin(),order.end(),item,[](int x,Load y){return job[x].tok*y.fee<y.tok*job[x].fee;})-order.begin();
      return a[z].tok*item.fee+item.tok*(a[n].fee-a[z].fee);
    };
    I64 base[Max];
    for(int i=0;i<n;i++)base[i]=lower(job[i])-job[i].tok*job[i].fee;
    double mu=minCost>capB*.996?10.:1.;
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
      if(i==j){cost[i][j]=1.e13;continue;}
      if(i==n||j==n){cost[i][j]=(i==n?Lo[j]>0:Hi[i]<n-1)?1.e13:0.;continue;}
      delta[i][j]=max<I64>(0,job[i].tok*job[j].fee-job[j].tok*job[i].fee);
      if(Lo[i]>=Hi[j]||Hi[i]+1<Lo[j]||preds[i][j]||(succs[i]&preds[j]).any()){
        cost[i][j]=1.e13;continue;
      }
      Load p=job[i]+job[j];
      I64 change=lower(p)-base[i]-base[j]+2*min(job[i].tok*job[j].fee,job[j].tok*job[i].fee);
      change-=min(job[i].tok*p.fee,p.tok*job[i].fee)+min(job[j].tok*p.fee,p.tok*job[j].fee);
      change+=delta[i][j];
      cost[i][j]=-arc[i][j].gain+H*arc[i][j].risk/500000.+change*H*mu*invB*.35;
    }
    vector<double> u(n+1),v(n+2),w(n+1);vector<int> owner(n+2,-1),via(n+1);
    for(int head=0;head<=n;head++){
       owner[n+1]=head;int c=n+1;
       fill(w.begin(),w.end(),1.e49);bitset<Max> seen;
       do{
         if(c<=n)seen[c]=1;
         double d=1.e50;int r=owner[c],j=-1;
         for(int t=0;t<=n;t++)if(!seen[t]){
           double x=cost[r][t]-u[r]-v[t];
           if(x<w[t]){w[t]=x;via[t]=c;}
           if(w[t]<d){d=w[t];j=t;}
         }
         u[head]+=d;
         for(int t=0;t<=n;t++)if(seen[t])u[owner[t]]+=d,v[t]-=d;else w[t]-=d;
         c=j;
       }while(owner[c]!=-1);
       while(c!=n+1){owner[c]=owner[via[c]];c=via[c];}
    }
    for(int c=0;c<=n;c++){match[owner[c]]=c;price[c]=v[c];}
  }
  Seq extract(double mu,double bias){
    int last=n;Seq p;I64 regret[Max]{};
    bitset<Max> visited;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)regret[i]+=delta[i][j];
    for(int t=0;t<n;t++){
      int ends[Max]{};
      for(int i=0;i<n;i++)if(!visited[i])ends[Hi[i]]++;
      int d=t,count=0;
      for(;d<n;d++){count+=ends[d];if(count>=d-t+1)break;}
      int chosen=-1;double best=1.e60;
      for(int i=0;i<n;i++)if(!visited[i]&&Lo[i]<=t&&Hi[i]<=d&&(preds[i]&~visited).none()){
        double h=mu*regret[i]*invB*H+cost[last][i]-bias*price[i]-13000.*(match[last]==i);
        if(h<best){best=h;chosen=i;}
      }
      if(chosen<0)return {};
      p.push_back(chosen);visited[chosen]=1;last=chosen;
      for(int i=0;i<n;i++)regret[i]-=delta[i][chosen];
    }
    return p;
  }
};
#ifndef PROJECT_CORE
int main(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 double until=argc>1?min(4.02,atof(argv[1])):4.02;
 auto g=make_unique<Guide>();g->fit();
 Seq ans;Sol best;
 auto take=[&](const Seq&p){
   auto v=eval(p);
   if(v.bill<=capB&&(best.bill>capB||ticket::Solver::value(v)>ticket::Solver::value(best))){
      ans=p;best=v;
   }
 };
 for(double mu:{.25,.70,1.50,3.,12.,100.,10000.})for(double b:{.4,1.})take(g->extract(mu,b));
 if(ans.empty())return 3;
 int seed=argc>2?atoi(argv[2]):15076213;
 ticket::Solver s(seed,until);s.bidding=true;
 take(s.run(ans,true));
 for(auto i:ans)cout<<i+1<<' ';
 cout<<'\n';cerr<<"sweeps="<<s.count<<" wins="<<s.success<<" wall="<<sec()<<"\n";
}

#endif


// cascade.hpp

// jumps.hpp

// interlock.hpp

// portable.hpp

namespace portable {
using namespace routing;
constexpr int B=8,K=8,N=1<<B;
constexpr double Bad=-1.e90;
using U=uint64_t;
struct Matrix{
  double val[B][B];unsigned text[B][B];
};
struct Group{
  int n=0,id[B],constraint[B]{},need=0,base=0;
  I64 o=0,p=0;
  unordered_map<U,int> cache;
};
struct Step{double val=Bad;short link=-1;};
struct Solver{
  int owner[Max],where[Max],tag[Max],line[Max],k,m,M,span;
  int end,freeLen[1<<K],fixedLen[Max+1];
  I64 freeTok[1<<K],fixedTok[Max+1];
  double w[Max][Max],H,rate,until=1e100;
  int residual[Max+1];
  vector<Group> cells;
  vector<Matrix> blocks;
  vector<Step> space;
  bool overflow=false;
  long long labels=0,joins=0,mats=0;
  Seq fixed,movable;
  void init(const Seq&p,double mu){
     H=max(1,Q+eval(p).arcs.gain);rate=H*mu*invB;
     for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)w[i][j]=arc[i][j].gain-H*arc[i][j].risk/500000.;
  }
  bool setup(const Seq&p,const Seq&cuts,const Seq&chosen){
     M=int(cuts.size())-1;cells.clear();cells.resize(M);blocks.clear();overflow=false;
     movable=chosen;fixed.clear();k=chosen.size();
     assert(k>=0&&k<=K);
     fill_n(tag,M,-1);
     for(int i=0;i<k;i++)tag[movable[i]]=i;
     for(int a=0;a<M;a++){
        auto&b=cells[a];b.n=cuts[a+1]-cuts[a];assert(b.n>0&&b.n<=B);
        if(tag[a]<0){line[a]=fixed.size();fixed.push_back(a);}
        for(int j=0;j<b.n;j++){
           int x=p[cuts[a]+j];b.id[j]=x;b.o+=job[x].tok;b.p+=job[x].fee;
           owner[x]=a;where[x]=j;
        }
     }
     for(int x=0;x<n;x++)for(int y:pre[x]){
        int a=owner[x],v=owner[y];auto&b=cells[a];
        if(a==v)b.constraint[where[x]]|=1<<where[y];
        else if(tag[v]>=0)b.need|=1<<tag[v];
        else b.base=max(b.base,line[v]+1);
     }
     m=fixed.size();span=B*(k+1);end=1<<k;
     if(1LL*span*(m+1)*end>5500000)return false;
     space.assign((m+1)*end*span,{});
     fixedLen[0]=0;fixedTok[0]=0;
     for(int j=0;j<m;j++){
         auto&b=cells[fixed[j]];
         fixedLen[j+1]=fixedLen[j]+b.n;fixedTok[j+1]=fixedTok[j]+b.o;
     }
     freeLen[0]=0;freeTok[0]=0;
     for(int s=1;s<end;s++){
        int a=__builtin_ctz(s),t=s&(s-1);auto&b=cells[movable[a]];
        freeLen[s]=freeLen[t]+b.n;freeTok[s]=freeTok[t]+b.o;
     }
     return true;
  }
  Matrix* get(int a,int pos){
     auto&b=cells[a];int h=b.n;U pattern=0;
     unsigned allowed[B]{};
     for(int j=0;j<h;j++){
        int x=b.id[j],l=max(0,Lo[x]-pos),r=min(h-1,Hi[x]-pos);
        if(l>r)return nullptr;
        for(int t=l;t<=r;t++)allowed[t]|=1<<j;
     }
     for(int i=0;i<h;i++)pattern|=U(allowed[i])<<(i*8);
     if(auto it=b.cache.find(pattern);it!=b.cache.end())return &blocks[it->second];
     if(blocks.size()>=40000){overflow=true;return nullptr;}
     b.cache[pattern]=blocks.size();blocks.emplace_back();++mats;
     Matrix*mat=&blocks.back();
     int full=(1<<h)-1;I64 amount[N]{};int enter[N]{};
     for(int s=1;s<=full;s++){
        int j=__builtin_ctz(s);amount[s]=amount[s&(s-1)]+job[b.id[j]].tok;
        if(s<full){
           int ok=allowed[__builtin_popcount(s)]&~s;
           for(int z=ok;z;z&=z-1)if((b.constraint[__builtin_ctz(z)]&s)==b.constraint[__builtin_ctz(z)])enter[s]|=z&-z;
        }
     }
     double value[N][B];unsigned word[N][B];
     for(int first=0;first<h;first++){
        fill_n(mat->val[first],h,Bad);
        if(!(allowed[0]>>first&1)||b.constraint[first])continue;
        for(int s=1;s<=full;s++)fill_n(value[s],h,Bad);
        value[1<<first][first]=0;word[1<<first][first]=first;
        for(int s=1<<first;s<full;s++)if(s>>first&1){
           for(int u=enter[s];u;u&=u-1){
              int j=__builtin_ctz(u),x=b.id[j];
              int prev=-1;double best=Bad;
              for(int z=s;z;z&=z-1){
                 int y=__builtin_ctz(z);double v=value[s][y]+w[b.id[y]][x];
                 if(v>best){best=v;prev=y;}
              }
              if(prev>=0){
                 int next=s|(1<<j);value[next][j]=best-rate*(amount[s]*job[x].fee);
                 word[next][j]=(word[s][prev]<<3)|j;
              }
           }
        }
        for(int j=0;j<h;j++)if(value[full][j]>Bad/2){
           mat->val[first][j]=value[full][j];mat->text[first][j]=word[full][j];
        }
     }
     return mat;
  }
  Step* row(int t,int s){return space.data()+((t*end+s)*span);}
  int cell(int t,int axis)const{return axis==k?fixed[t-1]:movable[axis];}
  Seq solve(){
     int firstOffer=-1;
     for(int t=0;t<=m;t++){
        if(sec()>=until)return {};
        for(int s=0;s<end;s++){
           int pos=fixedLen[t]+freeLen[s];if(pos==n)continue;
           Step*old=row(t,s);I64 tok=fixedTok[t]+freeTok[s];
           int last[(K+1)*B],link[(K+1)*B],count=0;
           double gain[(K+1)*B];
           if(!pos){last[count]=n;gain[count]=0;link[count++]=0;}
           else for(int axes=s|((t>0)<<k);axes;axes&=axes-1){
              int i=__builtin_ctz(axes);auto&b=cells[cell(t,i)];
              for(int j=0;j<b.n;j++){
                 int l=i*B+j;if(old[l].val<=Bad/2)continue;
                 last[count]=b.id[j];gain[count]=old[l].val;link[count++]=l;
              }
           }
           if(!count)continue;
           ++labels;
           for(int ax=((end-1)^s)|((t<m)<<k);ax;ax&=ax-1){
             int i=__builtin_ctz(ax),a=i==k?fixed[t]:movable[i];
             auto&b=cells[a];if((b.need&~s)||b.base>t)continue;
             auto*P=get(a,pos);if(overflow)return {};if(!P)continue;
             Step*next=row(t+(i==k),i==k?s:(s|1<<i))+i*B;
             double bill=rate*(tok*b.p);
             for(int f=0;f<b.n;f++){
                double best=Bad;int source=0,x=b.id[f];
                for(int j=0;j<count;j++){
                   double v=gain[j]+w[last[j]][x];if(v>best)best=v,source=link[j];
                }
                for(int j=0;j<b.n;j++){
                   double v=best+P->val[f][j]-bill;
                   if(v>next[j].val){next[j].val=v;next[j].link=source*B+f;}
                }
                joins+=count+b.n;
             }
           }
        }
     }
     auto*tail=row(m,end-1);int arg=-1;
     for(int j=0;j<span;j++)if(tail[j].val>Bad/2&&(arg<0||tail[j].val>tail[arg].val))arg=j;
     if(arg<0)return {};
     Seq q(n);int t=m,s=end-1;
     for(int step=M;step;step--){
        int ax=arg/B,last=arg%B,a=cell(t,ax),code=row(t,s)[arg].link;
        if(ax==k)--t;else s^=1<<ax;
        int pos=fixedLen[t]+freeLen[s];auto&b=cells[a];
        auto*P=get(a,pos);assert(P);
        unsigned path=P->text[code%B][last];
        for(int j=b.n-1;j>=0;j--){q[pos+j]=b.id[path&7];path>>=3;}
        arg=code/B;
     }
     assert(eval(q).bill!=INF);return q;
  }
};
}


namespace interlock {
using namespace routing;
using namespace portable;
using Bits=bitset<Max>;
struct Graph:Solver {
 struct Jump{int to,id,need,action;};
 struct Node{
    Bits set;int pos=0;I64 tok=0;int offset;
    vector<Jump> exits;
    Seq tail;short code[Max]{};
    void add(int x){if(!code[x]){tail.push_back(x);code[x]=tail.size();}}
 };
 struct Choice{double score=Bad;int parent=-1,id;unsigned path;};
 vector<Node> layer;vector<Choice> records;
 vector<Bits> chosen;int axis[Max];
 int count=0;
 int create(Bits set){
    int id=layer.size();layer.emplace_back();auto&v=layer.back();v.set=set;v.pos=set.count();
    for(int x=set._Find_first();x<n;x=set._Find_next(x))v.tok+=job[x].tok;
    return id;
 }
 int atom(Bits set){
    Group q;
    for(int x=set._Find_first();x<n;x=set._Find_next(x))q.id[q.n++]=x,q.o+=job[x].tok,q.p+=job[x].fee;
    assert(q.n>=1&&q.n<=B);
    for(int j=0;j<q.n;j++)for(int i=0;i<q.n;i++)if(preds[q.id[j]][q.id[i]])q.constraint[j]|=1<<i;
    int a=cells.size();cells.push_back(move(q));return a;
 }
 bool connect(int u,int v,const Bits&set,int act=-1){
    Bits need;
    for(int x=set._Find_first();x<n;x=set._Find_next(x))need|=preds[x];
    need&=~set;need&=~layer[u].set;
    int r=0;
    for(int x=need._Find_first();x<n;x=need._Find_next(x)){
       if(axis[x]<0)return false;r|=1<<axis[x];
    }
    int a=act<0?atom(set):act;
    layer[u].exits.push_back({v,a,r,act});
    for(int j=0;j<cells[a].n;j++)layer[v].add(cells[a].id[j]);
    return true;
 }
 bool build(const vector<vector<Bits>>&bands,const vector<Bits>&move){
    layer.clear();cells.clear();blocks.clear();overflow=false;chosen=move;
    fill_n(axis,n,-1);k=chosen.size();assert(k<=K);end=1<<k;
    for(int i=0;i<k;i++){
       int a=atom(chosen[i]);assert(a==i);
       for(int j=0;j<cells[a].n;j++)axis[cells[a].id[j]]=i;
    }
    freeLen[0]=0;freeTok[0]=0;
    for(int s=1;s<end;s++){
       int a=__builtin_ctz(s),t=s&(s-1);freeLen[s]=freeLen[t]+cells[a].n;freeTok[s]=freeTok[t]+cells[a].o;
    }
    Seq prev{create({})};layer.front().add(n);
    for(const auto&z:bands){
       Seq next;
       for(auto&set:z){
          auto v=create(set);
          for(int u:prev)if((layer[u].set&~set).none())connect(u,v,set&~layer[u].set);
          next.push_back(v);
       }
       prev.swap(next);
    }
    assert(prev.size()==1);
    int work=0;
    for(int i=0;i<int(layer.size());i++){
       for(int j=0;j<k;j++)connect(i,i,chosen[j],j);
       auto&v=layer[i];v.offset=work;work+=v.tail.size()*end;
       if(work>3500000)return false;
    }
    records.assign(work,{});return work>0;
 }
 int start(int j,int mask)const{return layer[j].offset+mask*layer[j].tail.size();}
 Seq optimize(){
    int root=start(0,0);records[root].score=0;
    for(int v=0;v<int(layer.size());v++){
       if(sec()>until)return {};
       auto&src=layer[v];
       for(int s=0;s<end;s++){
          int begin=start(v,s),length=src.tail.size(),pos=src.pos+freeLen[s],valid=0;
          int id[Max];I64 tok=src.tok+freeTok[s];
          for(int i=0;i<length;i++)if(records[begin+i].score>Bad/2)id[valid++]=i;
          if(!valid)continue;
          ++labels;
          for(auto edge:src.exits){
             if(edge.need&~s)continue;
             int next=s;
             if(edge.action>=0){
                int bit=1<<edge.action;if(s&bit)continue;next|=bit;
             }
             int a=edge.id;auto&b=cells[a];
             auto*P=get(a,pos);if(overflow)return {};if(!P)continue;
             int to=start(edge.to,next);auto&out=layer[edge.to];
             double bill=rate*(b.p*tok);
             for(int f=0;f<b.n;f++){
                double best=Bad;int source=-1;
                for(int j=0;j<valid;j++){
                   int z=id[j];double val=records[begin+z].score+w[src.tail[z]][b.id[f]];
                   if(val>best)best=val,source=begin+z;
                }
                for(int j=0;j<b.n;j++)if(P->val[f][j]>Bad/2){
                   auto&d=records[to+out.code[b.id[j]]-1];
                   double val=best+P->val[f][j]-bill;
                   if(val>d.score)d={val,source,a,P->text[f][j]};
                }
                joins+=b.n+valid;
             }
          }
       }
    }
    int last=start(layer.size()-1,end-1),goal=-1;
    for(int i=last;i<int(records.size());i++)if(records[i].score>Bad/2&&(goal<0||records[i].score>records[goal].score))goal=i;
    if(goal<0)return {};
    Seq q;
    while(goal!=root){
       auto&d=records[goal];auto&b=cells[d.id];unsigned text=d.path;
       for(int j=0;j<b.n;j++){q.push_back(b.id[text&7]);text>>=3;}
       goal=d.parent;
    }
    reverse(q.begin(),q.end());assert(eval(q).bill!=INF);return q;
 }
};
}


namespace jumps {
using namespace routing;
using namespace interlock;
struct Chart:Graph{
 bool build_jumps(const vector<vector<Bits>>&bands,int jump){
   layer.clear();cells.clear();blocks.clear();overflow=false;chosen.clear();
   fill_n(axis,n,-1);k=0;end=1;freeLen[0]=0;freeTok[0]=0;
   vector<int> head(n+2);
   head[0]=create({});layer.front().add(n);
   for(int t=1;t<=n;t++){
      head[t]=layer.size();
      for(const auto&s:bands[t])create(s);
      if(layer.size()>15000)return false;
   }
   head[n+1]=layer.size();
   assert(head[n]+1==head[n+1]);
   for(int t=1;t<=n;t++){
      if(sec()>=until)return false;
      for(int v=head[t];v<head[t+1];v++){
         auto &b=layer[v];
         for(int u=head[max(0,t-jump)];u<head[t];u++){
            auto&a=layer[u];
            if((a.set&~b.set).none())connect(u,v,b.set&~a.set);
            if(cells.size()>38000)return false;
         }
      }
   }
   int work=0;
   for(auto&v:layer){v.offset=work;work+=v.tail.size();if(work>3000000)return false;}
   records.assign(work,{});return work>0;
 }
};
}


namespace cascade {
using namespace routing;
using namespace interlock;
struct Chart:jumps::Chart{
   Seq fold(){
      int root=start(0,0);records[root].score=0;
      int first[Max],id[Max],origin[portable::B];double init[portable::B];
      I64 amount[portable::N];amount[0]=0;
      double value[portable::N][portable::B];unsigned word[portable::N][portable::B];
      for(int v=0;v<int(layer.size());v++){
         if(sec()>until)return {};
         auto &src=layer[v];int head=src.offset,count=0;
         for(int i=0;i<int(src.tail.size());i++)if(records[head+i].score>Bad/2)id[count++]=i;
         if(!count)continue;
         labels++;
         for(auto e:src.exits){
            auto &out=layer[e.to];auto&b=cells[e.id];int h=b.n,full=(1<<h)-1;
            auto*row=records.data()+head;
            int allowed[portable::B]{};
            for(int i=0;i<h;i++){
               int x=b.id[i],lo=max(0,Lo[x]-src.pos),hi=min(h-1,Hi[x]-src.pos);
               if(lo>hi)break;
               for(int t=lo;t<=hi;t++)allowed[t]|=1<<i;
            }
            if(!allowed[0])continue;
            ++mats;
            for(int i=0;i<h;i++){
               init[i]=Bad;origin[i]=-1;
               if((allowed[0]>>i&1)&&!b.constraint[i])for(int l=0;l<count;l++){
                  int r=id[l];double cand=row[r].score+w[src.tail[r]][b.id[i]];
                  if(cand>init[i])init[i]=cand,origin[i]=head+r;
               }
            }
            for(int s=1;s<=full;s++){
               int low=__builtin_ctz(s);amount[s]=amount[s&(s-1)]+job[b.id[low]].tok;
               int mask=allowed[__builtin_popcount(s)-1];
               for(int z=s;z;z&=z-1){
                  int j=__builtin_ctz(z),prev=s^(1<<j);
                  double &dst=value[s][j];dst=Bad;
                  if(!(mask>>j&1)||(b.constraint[j]&prev)!=b.constraint[j])continue;
                  if(!prev){dst=init[j];word[s][j]=j;continue;}
                  int arg=-1;
                  for(int r=prev;r;r&=r-1){
                     int k=__builtin_ctz(r);double val=value[prev][k]+w[b.id[k]][b.id[j]];
                     if(val>dst)dst=val,arg=k;
                  }
                  if(arg>=0){
                     dst-=rate*(amount[prev]*job[b.id[j]].fee);
                     word[s][j]=(word[prev][arg]<<3)|j;
                  }
               }
            }
            double bill=rate*(b.p*src.tok);
            for(int j=0;j<h;j++)if(value[full][j]>Bad/2){
               auto &dst=records[out.offset+out.code[b.id[j]]-1];
               double z=value[full][j]-bill;unsigned t=word[full][j];
               if(z>dst.score)dst={z,origin[t>>(3*(h-1))],e.id,t};
            }
         }
      }
      int goal=-1;
      for(int i=layer.back().offset;i<int(records.size());i++)if(records[i].score>Bad/2&&(goal<0||records[i].score>records[goal].score))goal=i;
      if(goal<0)return {};
      Seq q;
      while(goal!=root){
         auto&d=records[goal];auto&b=cells[d.id];unsigned text=d.path;
         for(int j=0;j<b.n;j++){q.push_back(b.id[text&7]);text>>=3;}
         goal=d.parent;
      }
      reverse(q.begin(),q.end());assert(eval(q).bill!=INF);return q;
   }
};
}


// jumps.cpp


// activate.hpp

// many.hpp

namespace many {
using namespace routing;
constexpr int K=16, N=Max+1, S=1<<20;
using Mask=bitset<Max>;
using Byte=unsigned char;
using Vec=Byte __attribute__((vector_size(16)));
struct Key{
  Vec x{};
  unsigned hash()const{
    uint64_t a,b;memcpy(&a,&x,8);memcpy(&b,(const char*)&x+8,8);
    uint64_t z=a*0xd6e8feb86659fd93ULL+b*0x9e3779b97f4a7c15ULL;
    return unsigned((z^(z>>29))*0x94d049bb133111ebULL>>44);
  }
  bool operator==(const Key&v)const{return !memcmp(&x,&v.x,16);}
};
struct Entry{Key key;int first,stop;};
struct Multi{
  int k=0,axis[N],rank[N],capacity,turn=0,head[S],when[S]{};
  int order[N],anti[K+1],volume=0,count=0,cap=0;
  I64 pref[K][256]{};
  Mask pred[N],allowed[N];Key principal[N];
  vector<Entry> states;
  vector<unsigned> back;
  vector<double> cost;
  double deadline,H;
  // The true precedence cover is sufficient. Synthetic common-order arcs
  // are optional and are handled only by the antichain enumerator.
  bool cover(){
    int left[N],right[N],seen[N]{};
    fill(left,left+n,-1);fill(right,right+n,-1);
    auto add=[&](auto&&self,int x,int t)->bool{
       if(seen[x]==t)return false;seen[x]=t;
       for(int y:post[x])if(left[y]<0){left[y]=x;return true;}
       for(int y:post[x])if(self(self,left[y],t)){left[y]=x;return true;}
       return false;
    };
    for(int i=0;i<n;i++)add(add,topo[i],i+1);
    for(int i=0;i<n;i++)if(left[i]>=0)right[left[i]]=i;
    k=0;
    for(int i:topo)if(left[i]<0){
       if(k>=K)return false;
       int l=0;
       for(int j=i;j>=0;j=right[j]){
          if(l==255)return false;
          axis[j]=k;rank[j]=++l;
          pref[k][l]=pref[k][l-1]+job[j].tok;
       }
       k++;
    }
    return true;
  }
  bool enumerate(Mask m,int d){
    volume+=d;count++;
    if(volume>cap||count>S*.7||((count&4095)==0&&sec()>=deadline))return false;
    for(int i=m._Find_first();i<n;i=m._Find_next(i)){
      if(!enumerate(m&allowed[i],d+1))return false;
    }
    return true;
  }
  bool build(const vector<Seq>&pool,int take,int span,int lim,bool synthetic=false){
    Mask all;
    for(int i=0;i<n;i++){all[i]=1;order[i]=pool[0][i];}
    for(int i=0;i<n;i++)pred[i]=all;
    for(int j=0;j<take;j++){
       Mask m;for(int x:pool[j]){pred[x]&=m;m.set(x);}
    }
    if(synthetic){
       // Use the consensus order itself when the original width is too large.
       int last[K]{},length[K]{};k=0;
       for(int i=0;i<n;i++){
         int x=order[i],j=-1;
         for(int a=0;a<k;a++)if(length[a]<255&&pred[x][order[last[a]]]&&(j<0||last[j]<last[a]))j=a;
         if(j<0){if(k>=K)return false;j=k++;}
         axis[x]=j;rank[x]=++length[j];last[j]=i;
         pref[j][rank[x]]=pref[j][rank[x]-1]+job[x].tok;
       }
    }
    Mask old;
    for(int i=0;i<n;i++){
       int x=order[i];
       if(i>span)old.set(order[i-1-span]);
       pred[x]|=old;
       Key z{};z.x[axis[x]]=rank[x];
       for(int a=pred[x]._Find_first();a<n;a=pred[x]._Find_next(a)){
         if(span<n)pred[x]|=pred[a];
         auto u=principal[a].x;z.x=z.x>u?z.x:u;
       }
       principal[x]=z;
       allowed[i].reset();
       for(int j=0;j<i;j++)if(!pred[x][order[j]])allowed[i][j]=1;
    }
    volume=count=0;cap=lim;
    return enumerate(all,0);
  }
  int slot(const Key&x)const{
    int j=x.hash();while(when[j]==turn&&!(states[head[j]].key==x))j=(j+1)&(S-1);
    return j;
  }
  bool visit(const Mask&m,int d,Key q){
    int first=back.size();
    if((states.size()&1023)==0&&sec()>=deadline)return false;
    if(d==0){cost.push_back(0);back.push_back(n);}
    else{
       int t=0;I64 sum=0;
       for(int a=0;a<k;a++){t+=q.x[a];sum+=pref[a][q.x[a]];}
       for(int j=0;j<d;j++){
         int x=anti[j],from=0;double best=-1e99;
         if(Lo[x]<=t-1&&Hi[x]>=t-1){
            Key v=q;v.x[axis[x]]--;
            int pos=slot(v);
            assert(when[pos]==turn);
            auto &parent=states[head[pos]];
            for(int a=parent.first;a<parent.stop;a++){
               auto e=arc[back[a]&511][x];
               double z=cost[a]+e.gain-H*e.risk/500000.;
               if(z>best)best=z,from=a;
            }
         }
         cost.push_back(best-H*invB*((sum-job[x].tok)*job[x].fee));
         back.push_back((unsigned(from)<<9)|x);
       }
    }
    int h=slot(q);assert(when[h]!=turn);when[h]=turn;head[h]=states.size();
    states.push_back({q,first,(int)back.size()});
    for(int a=m._Find_first();a<n;a=m._Find_next(a)){
       anti[d]=order[a];auto p=principal[order[a]].x;
       Key r{q.x>p?q.x:p};
       if(!visit(m&allowed[a],d+1,r))return false;
    }
    return true;
  }
  Seq solve(double h){
    H=h;turn++;cost.clear();back.clear();states.clear();
    cost.reserve(volume+1);back.reserve(volume+1);states.reserve(count);
    Mask m;for(int i=0;i<n;i++)m[i]=true;
    if(!visit(m,0,{}))return {};
    assert((int)states.size()==count&&(int)cost.size()==volume+1);
    int p=max_element(cost.begin()+states.back().first,cost.end())-cost.begin();
    if(cost[p]<-1e90)return {};
    Seq q(n);for(int i=n-1;i>=0;i--)q[i]=back[p]&511,p=back[p]>>9;
    return q;
  }
};
}


namespace activation {
using namespace routing;
double points(const Seq&p){
  auto a=eval(p);if(a.bill>capB)return -1;
  return 100.*max(n==1?1:0,Q+a.arcs.gain)/max(1,Q+100000*(n-1))*exp(-a.bill*invB-a.arcs.risk/500000.);
}
struct Project{
  struct Move {int a,b;double merit;Seq q;};
  double weight[Max][Max];
  int index[Max];
  double H,mu;
  vector<Move> choices;
  int count=0,solved=0,improved=0;long long states=0;
  mt19937 g{15076213};
  double unif(){return (g()+.5)/4294967296.;}
  void collect(const Seq&p,double until){
    choices.clear();auto ev=eval(p);H=max(1,Q+ev.arcs.gain);
    mu=ev.bill>capB*.9999?6.:1.;
    for(int x=0;x<n;x++)for(int y=0;y<n;y++)weight[x][y]=arc[x][y].gain-H*arc[x][y].risk/500000.;
    for(int i=0;i<n;i++)index[p[i]]=i;
    vector<tuple<double,int,int>> opportunities;
    for(int i=0;i<n;i++){
      int x=p[i];
      for(int j=0;j<n;j++){
        int y=p[j];
        if(j==i||j==i+1||preds[x][y]||Lo[x]>=Hi[y]||Hi[x]+1<Lo[y]||(succs[x]&preds[y]).any())continue;
        double v=weight[x][y]-.5*((i+1<n?weight[x][p[i+1]]:0)+(j?weight[p[j-1]][y]:0));
        if(v<-12000.)continue;
        opportunities.emplace_back(v,i,j);
      }
    }
    int take=min<int>(opportunities.size(),14*n);
    partial_sort(opportunities.begin(),opportunities.begin()+take,opportunities.end(),greater<>());
    vector<I64> sum(n+1),cost(n+1);
    for(int i=0;i<n;i++){
      sum[i+1]=sum[i]+job[p[i]].tok;
      cost[i+1]=cost[i]+sum[i]*job[p[i]].fee;
    }
    for(int h=0;h<take;h++){
      if((h&63)==0&&sec()>=until)return;
      auto [premium,i,j]=opportunities[h];int x=p[i],y=p[j],a=min(i,j),b=max(i,j);
      int target=clamp((i+j)/2,max(Lo[x],Lo[y]-1),min(Hi[x],Hi[y]-1));
      Move best{x,y,-1.e100,{}};
      int left[Max],right[Max];
      for(int split:{a,b,target}){
        int nl=0,nr=0;
        for(int t=a+1;t<b;t++){
          int z=p[t];
          if(preds[x][z]||preds[y][z])left[nl++]=z;
          else if(succs[x][z]||succs[y][z])right[nr++]=z;
          else if(t<split)left[nl++]=z;else right[nr++]=z;
        }
        if(a+nl<Lo[x]||a+nl>Hi[x]||a+nl+1<Lo[y]||a+nl+1>Hi[y])continue;
        left[nl++]=x;left[nl++]=y;copy_n(right,nr,left+nl);nl+=nr;
        I64 tok=sum[a],bill=0;bool ok=true;int edits=0,last=a?p[a-1]:n;
        double extra=0;
        for(int t=a;t<=b;t++){
          int z=left[t-a];if(t<Lo[z]||t>Hi[z]){ok=false;break;}
          if(last!=n&&index[last]+1!=index[z])edits++;
          extra+=weight[last][z]-weight[t?p[t-1]:n][p[t]];
          bill+=tok*job[z].fee;tok+=job[z].tok;last=z;
        }
        if(!ok)continue;
        int next=b+1<n?p[b+1]:n;
        extra+=weight[last][next]-weight[p[b]][next];
        if(next!=n&&index[last]+1!=index[next])edits++;
        I64 diff=bill-(cost[b+1]-cost[a]);
        double merit=premium-.35*max(0.,diff*H*mu*invB)+.25*extra/max(1,edits)-2800*edits;
        if(merit>best.merit){
          best.merit=merit;best.q=p;copy_n(left,nl,best.q.begin()+a);
        }
      }
      if(!best.q.empty())choices.push_back(move(best));
    }
  }
  Seq solve(Seq p,double until,int limit=200000){
    auto d=make_unique<many::Multi>();d->deadline=until;
    collect(p,until);double best=points(p);
    while(sec()<until-.005&&!choices.empty()){
      vector<pair<double,int>> v;double noise=count?30000.*unif():0;
      for(int i=0;i<int(choices.size());i++)v.emplace_back(choices[i].merit+noise*unif(),i);
      int r=min<int>(v.size(),192);
      partial_sort(v.begin(),v.begin()+r,v.end(),greater<>());
      vector<Seq> pool{p};for(int i=0;i<r;i++)pool.push_back(choices[v[i].second].q);
      int hi=pool.size(),lo=1;
      while(hi>lo&&sec()<until-.003){
        int mid=(hi+lo+1)/2;
        if(d->build(pool,mid,n,limit,true))lo=mid;else hi=mid-1;
      }
      count++;
      if(lo<2||!d->build(pool,lo,n,limit,true)){
        if(count>8)break;
        continue;
      }
      solved++;states+=d->volume;
      auto q=d->solve(H*mu);
      if(q.empty())break;
      auto val=points(q);
      if(val>best+1.e-10){
        best=val;p=q;improved++;collect(p,until);
      }
    }
    return p;
  }
};
}


using namespace routing;
using interlock::Bits;
template<class Base> struct Driver:Base{
 using Base::until; using Base::init; using Base::build_jumps; using Base::optimize;
 mt19937 g{15076213};
 int attempts=0,complete=0,updates=0;
 vector<Seq> parents;
 vector<vector<Bits>> bands;
 activation::Project gen;
 Seq order;
 void refresh(const Seq&p){
    gen.collect(p,until);order.resize(gen.choices.size());iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[&](int a,int b){return gen.choices[a].merit>gen.choices[b].merit;});
 }
 int fill(const Seq&p){
   bands.assign(n+1,{});int nodes=0;
   auto append=[&](const Seq&v){
      Bits q;
      for(int j=1;j<=n;j++){
        q.set(v[j-1]);auto&r=bands[j];
        if(find(r.begin(),r.end(),q)==r.end())r.push_back(q),nodes++;
      }
   };
   append(p);
   shuffle(parents.begin(),parents.end(),g);
   for(auto&v:parents){
      if(nodes>=n*2)break;append(v);
   }
   int h=attempts;
   vector<int> chosen=order;
   if(h>0){
      vector<pair<double,int>> a;
      for(int i:order)a.emplace_back(-gen.choices[i].merit-(g()%85000),i);
      sort(a.begin(),a.end());for(int i=0;i<int(a.size());i++)chosen[i]=a[i].second;
   }
   for(int i:chosen){
      if(nodes>=4*n)break;append(gen.choices[i].q);
   }
   return nodes;
 }
 Seq run(Seq p,double limit){
   until=limit;double score=activation::points(p);refresh(p);
   while(sec()<until-.01){
      init(p,eval(p).bill>capB*.9998?1+g()%100:1.);
      int nlabels=fill(p);attempts++;
      if(!build_jumps(bands,5))continue;
      auto q=optimize();if(q.empty())break;
      complete++;double z=activation::points(q);
      if(z>score+1.e-10){score=z;p=q;updates++;refresh(p);}
   }
   return p;
 }
};
#ifndef CASCADE_CORE
using JumpRun=Driver<jumps::Chart>;
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish()||n<2)return 2;
 ifstream f(argv[1]);Seq p(n);for(int&i:p){if(!(f>>i))return 3;--i;}
 auto s=make_unique<JumpRun>();
 if(argc>3){
   ifstream g(argv[3]);Seq q(n);
   while(g){
      for(int&x:q){if(!(g>>x))break;--x;}
      if(!g||activation::points(q)<0)break;
      if(find(s->parents.begin(),s->parents.end(),q)==s->parents.end())s->parents.push_back(q);
   }
   s->parents.push_back(p);for(auto&q:s->parents)if(activation::points(q)>activation::points(p))p=q;
 }
 double start=activation::points(p);if(start<0)return 4;
 auto q=s->run(p,sec()+atof(argv[2]));
 cerr<<setprecision(12)<<argv[1]<<" "<<s->attempts<<" "<<s->complete<<" "<<s->mats<<" "<<s->labels<<" "<<s->updates<<" "<<start<<" "<<activation::points(q)-start<<" "<<sec()<<"\n";
 for(int x:q)cout<<x+1<<" ";
}

#endif


using namespace routing;
struct Solve:Driver<cascade::Chart>{
 Seq solve(Seq p,double deadline){
    until=deadline;double high=activation::points(p);refresh(p);
    while(sec()<until-.012){
       init(p,eval(p).bill>capB*.9998?1+g()%100:1.);
       fill(p);attempts++;
       if(!build_jumps(bands,5)){
          if(attempts>1000)break;
          continue;
       }
       auto q=fold();if(q.empty())break;
       complete++;double z=activation::points(q);
       if(z>high+1.e-10){
          high=z;updates++;p=q;
          refresh(p);
       }
    }
    return p;
 }
};
int main(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 auto a=make_unique<Guide>();a->fit();
 Seq p;double high=-1;
 for(double mu:{.25,.70,1.50,3.,12.,100.,10000.})for(double h:{.4,1.}){
    Seq q=a->extract(mu,h);double v=activation::points(q);
    if(v>high)high=v,p=q;
 }
 if(p.empty())return 3;
 a.reset();auto s=make_unique<Solve>();
 double until=argc>1?min(3.93,atof(argv[1])):3.80;
 auto q=n>=2?s->solve(p,until):p;
 if(eval(q).bill>capB)return 4;
 for(int x:q)cout<<x+1<<" ";
 cout<<"\n";
 cerr<<setprecision(14)<<high<<" "<<activation::points(q)<<" "<<s->complete<<" "<<s->labels<<" "<<s->updates<<" "<<sec()<<" "<<s->mats<<"\n";
}

