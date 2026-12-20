// joined.cpp
// Standalone single-thread experiment. Depends only on the current input.
#define PROJECT_CORE
#define NETWORK_CORE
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


// network.cpp

// network.hpp

namespace network{
using namespace routing;
using Mask=bitset<Max>;
struct Curve{
 struct Piece{I64 x,y;double w,h;};
 Piece part[Max+1];
 int r=0;
 double base[Max];I64 total,minbill,coordinate[Max];
 void build(){
    Seq q(n);iota(q.begin(),q.end(),0);
    sort(q.begin(),q.end(),[](int a,int b){return job[a].tok*job[b].fee<job[b].tok*job[a].fee;});
    total=0;I64 y=0;double w=0;r=0;minbill=fixedBill;
    for(int x:q){
       auto [o,p]=job[x];
       minbill+=total*p;
       if(o)part[r++]={total,y,w,double(p)/o};
       coordinate[x]=total;base[x]=o*(y+.5*p)-total*p;w+=o*(y+.5*p);total+=o;y+=p;
    }
    part[r]={total,y,w,0.};
 }
 pair<double,double> F(I64 t)const{
    int l=0,u=r;while(l<u){int m=(l+u+1)/2;if(part[m].x<=t)l=m;else u=m-1;}
    auto a=part[l];double z=t-a.x;
    return {a.y+z*a.h,a.w+z*(a.y+.5*z*a.h)};
 }
};
struct Solver{
 struct Block{
    Mask items,anc,des;
    int count=0,lo=0,hi=0;
    I64 o=0,p=0;
    double q=0,debt=0,prepaid=0;
 };
 struct Snap{int i,j,a,b;Block old;int changes;};
 struct Edit{int i,j;double u,v;};
 vector<Edit> inverse;
 int mateRow[Max],mateCol[Max];
 double leftPrice[Max],rightPrice[Max];
 int ticket=0,seenAt[Max]{},settledAt[Max]{},prior[Max],settled[Max];
 double dist[Max];
 long long repairs=0,relax=0;
#ifdef CHECK_NETWORK
 long long dualChecks=0;
 void verifyAP() {
    for(int a=0;a<=n;a++)if(to[a]<0){
       int b=mateCol[a];
       assert(from[b]<0&&mateRow[b]==a&&edge[a][b]);
       assert(abs(cost[a][b]-leftPrice[a]-rightPrice[b])<1.e-5);
       for(int z:out[a])if(from[z]<0){
          ++dualChecks;assert(cost[a][z]-leftPrice[a]-rightPrice[z]>=-1.e-5);
       }
    }
 }
#endif
 bool dynamic=false,charged=false;
 double reserve[Max][Max];
 double unit(int i,I64 s)const{
    if(i>=n)return 0;
    return job[i].fee*double(s)+potential.base[i]+potential.F(s).second-potential.F(s+job[i].tok).second;
 }
 double prepay(int i,int j)const{
    if(i==n)return max(0.,unit(j,0)*.5);
    if(j==n)return max(0.,unit(i,potential.total-job[i].tok)*.5);
    auto [o,p]=job[i]+job[j];
    I64 l=0,h=potential.total-o;
    while(l<h){
       I64 t=(l+h)/2;
       if(potential.F(t+o).first-potential.F(t).first>p)l=t+1;else h=t;
    }
    auto value=[&](I64 t){return .5*(unit(i,t)+unit(j,t+job[i].tok));};
    return max(0.,l==0?value(l):min(value(l),value(l-1)));
 }
// placement.inc
 // The placement assignment prices a lower envelope of Smith debt.
 bool joint=false;
 double tau[Max][Max],rho[Max],sigma[Max],prefixPrice[Max],paid=0;
 struct Mark{
    int rank[Max],count[Max]{},m=0;
    I64 balance[Max]{},sum=0,mass[Max];
    void change(int x,int z){
       int i=rank[x];m+=z;I64 v=z*mass[i];sum+=v;
       for(;i<=n;i+=i&-i){count[i]+=z;balance[i]+=v;}
    }
    I64 least(int need)const{
       int i=0;I64 h=0;
       for(int w=256;w;w/=2){
          int j=i+w;
          if(j<=n&&count[j]<=need){need-=count[j];h+=balance[j];i=j;}
       }
       return h;
    }
 };
 void slots(){
    potential.build();
    Seq order(n);iota(order.begin(),order.end(),0);
    sort(order.begin(),order.end(),[](int a,int b){return job[a].tok<job[b].tok;});
    Seq open[Max],close[Max];
    for(int i=0;i<n;i++){open[Lo[i]].push_back(i);close[Hi[i]+1].push_back(i);}
    for(int x=0;x<n;x++){
       Mark b;
       for(int i=0;i<n;i++){b.rank[order[i]]=i+1;b.mass[i+1]=job[order[i]].tok;}
       int seen=0;I64 forced=0;Mask can;
       for(int y=0;y<n;y++)if(x!=y){
          if(preds[x][y]){++seen;forced+=job[y].tok;}
          else if(!succs[x][y])can.set(y);
       }
       for(int t=0;t<n;t++){
          for(int y:open[t])if(can[y])b.change(y,1);
          for(int y:close[t])if(can[y]){b.change(y,-1);++seen;forced+=job[y].tok;}
          int k=t-seen;tau[x][t]=1e40;
          if(t<Lo[x]||t>Hi[x]||k<0||k>b.m)continue;
          I64 lo=forced+b.least(k),hi=forced+b.sum-b.least(b.m-k);
          I64 pos=clamp(potential.coordinate[x],lo,hi);
          tau[x][t]=max(0.,unit(x,pos));
       }
    }
    fill_n(rho,n,0);fill_n(sigma,n,0);
    double d[Max];int mate[Max],via[Max];fill_n(mate,n,-1);
    for(int x=0;x<n;x++){
       mate[n]=x;int t=n;Mask done;
       fill_n(d,n,1e60);
       do{
          int i=mate[t],j=-1;double step=1e50;
          for(int y=0;y<n;y++)if(!done[y]){
             double c=tau[i][y]-rho[i]-sigma[y];
             if(c<d[y]){d[y]=c;via[y]=t;}
             if(d[y]<step||(d[y]==step&&mate[y]==-1)){step=d[y];j=y;}
          }
          assert(j>=0&&step<1e35);
          rho[x]+=step;
          for(int y=0;y<n;y++)if(done[y])rho[mate[y]]+=step,sigma[y]-=step;else d[y]-=step;
          t=j;done[t]=1;
       }while(mate[t]>=0);
       while(t<n){mate[t]=mate[via[t]];t=via[t];}
    }
    prefixPrice[0]=0;paid=0;
    for(int i=0;i<n;i++){prefixPrice[i+1]=prefixPrice[i]+sigma[i];paid+=rho[i]+sigma[i];}
 }
 double jointCharge(int i,int j)const{
    if(i==n)return max(0.,.5*(unit(j,0)-rho[j]-sigma[0]));
    if(j==n)return max(0.,.5*(unit(i,potential.total-job[i].tok)-rho[i]-sigma[n-1]));
    double best=1e80,high=-1e80;
    for(int t=max(Lo[i],Lo[j]-1);t<=min(Hi[i],Hi[j]-1);t++){
       if(tau[i][t]>1e35||tau[j][t+1]>1e35)continue;
       double credit=rho[i]+rho[j]+sigma[t]+sigma[t+1];
       best=min(best,tau[i][t]+tau[j][t+1]-credit);high=max(high,credit);
    }
    if(high<-1e70)return 0;
    return max({0.,.5*best,prepay(i,j)-.5*high});
 }


 double reduced(int i,int j)const{
   return dynamic?max(0.,cost[i][j]-leftPrice[i]-rightPrice[j]):red[i][j];
 }
 void save(int i){
   int j=mateCol[i];
   inverse.push_back({i,j,leftPrice[i],rightPrice[j]});
 }
 void rollback(size_t count){
   while(inverse.size()>count){
      auto e=inverse.back();inverse.pop_back();
      mateCol[e.i]=e.j;mateRow[e.j]=e.i;leftPrice[e.i]=e.u;rightPrice[e.j]=e.v;
   }
 }
 // Remove row i and column j. A shortest alternating path repairs the matching.
 bool force(int i,int j,double&margin){
    if(!dynamic){margin-=red[i][j];return true;}
    if(mateCol[i]==j)return true;
    margin-=reduced(i,j);
    if(!noPrune&&margin<threshold-1e-5)return false;
    int root=mateRow[j],m=0;
    ++repairs;++ticket;
    using Point=pair<double,int>;
    priority_queue<Point,vector<Point>,greater<Point>> open;
    open.push({0.,root});dist[root]=0;seenAt[root]=ticket;
    while(!open.empty()){
       auto [w,x]=open.top();open.pop();
       if(settledAt[x]==ticket)continue;
       if(!noPrune&&w>margin-threshold+1.e-5)return false;
       if(x==i){
          margin-=w;
          save(i);
          for(int t=0;t<m;t++){
             int a=settled[t];save(a);
             double shift=w-dist[a];leftPrice[a]+=shift;rightPrice[mateCol[a]]-=shift;
          }
          int y=mateCol[i];
          for(int z=i;z!=root;z=prior[z]){
             int a=prior[z];mateRow[y]=a;swap(mateCol[a],y);
          }
          assert(y==j);mateCol[i]=j;mateRow[j]=i;
          return true;
       }
       settledAt[x]=ticket;settled[m++]=x;relax++;
       for(int y:out[x])if(from[y]<0&&y!=j){
          int z=mateRow[y];if(settledAt[z]==ticket)continue;
          double v=w+reduced(x,y);
          if(seenAt[z]!=ticket||v<dist[z]){
             seenAt[z]=ticket;dist[z]=v;prior[z]=x;open.push({v,z});
          }
       }
    }
    return false;
 }
 struct Degree{
    int count=0,other=0;
    void add(int i){count++;other^=i;}
    void del(int i){count--;other^=i;}
 };
 Curve potential;
 Block frag[Max+1];
 Snap stack[Max];int locked=0;
 int to[Max],from[Max],first[Max+1],last[Max+1];
 Degree rows[Max],cols[Max];
 Seq out[Max],in[Max];
 Mask edge[Max];
 double cost[Max][Max],red[Max][Max],upper,rate,H,until;
 bool noPrune=false,inner=false,orderBranch=false;
 bool defects=false;
 int orig[Max],rev[Max],order[Max];
 long long completed=0;
 int mode=0,seen=0,nodeLimit=50000,wins=0,solves=0,leaves=0,added=0;
 long long calls=0,steps=0;
 double anchorScore,bestScore,maximumScalar=-1e100,threshold=0;
 Seq best,anchor;
 double points(const Sol&a)const{
    if(a.bill>capB)return -1;
    return 100.*max(n==1?1:0,Q+a.arcs.gain)/max(1,Q+100000*(n-1))*exp(-a.arcs.risk/500000.-a.bill*invB);
 }
 void clear(const Seq&p){
    best=anchor=p;auto e=eval(p);anchorScore=bestScore=points(e);
    H=max(1,Q+e.arcs.gain);rate=H*invB;
    potential.build();
    for(int i=0;i<=n;i++){
       edge[i].reset();out[i].clear();in[i].clear();
       for(int j=0;j<=n;j++)cost[i][j]=H*arc[i][j].risk/500000.-arc[i][j].gain;
    }
    added=0;threshold=0;maximumScalar=-1e100;add(p);
    iota(order,order+n+1,0);
    int last=n;for(int x:p){orig[last]=x;rev[x]=last;last=x;}
    orig[last]=n;rev[n]=last;
 }
 void insert(int i,int j){
    if(edge[i][j])return;
    out[i].push_back(j);in[j].push_back(i);edge[i].set(j);added++;
 }
 void add(const Seq&q){int prev=n;for(int y:q){insert(prev,y);prev=y;}insert(prev,n);}
 void assign(){
    for(int i=0;i<=n;i++)for(int j:out[i]){
      reserve[i][j]=joint?jointCharge(i,j):(charged?prepay(i,j):0.);
      cost[i][j]=H*arc[i][j].risk/500000.-arc[i][j].gain+rate*reserve[i][j];
    }
    double u[Max]{},v[Max]{},w[Max];int mate[Max+1],via[Max];
    fill_n(mate,n+2,-1);
    for(int i=0;i<=n;i++){
       int c=n+1;mate[c]=i;Mask done,live;
       double offset=0;double start[Max];Seq visited;
       do{
         int a=mate[c],next=-1;double d=1e100;
         for(int j:out[a])if(!done[j]){
            double h=cost[a][j]-u[a]-v[j]+offset;
            if(!live[j]||h<w[j]){live[j]=1;w[j]=h;via[j]=c;}
         }
         for(int j=live._Find_first();j<=n;j=live._Find_next(j))if(w[j]<d){d=w[j];next=j;}
         assert(next!=-1);c=next;offset=d;start[c]=offset;live[c]=0;done[c]=1;
         visited.push_back(c);
       }while(mate[c]!=-1);
       u[i]+=offset;
       for(int j:visited)if(mate[j]!=-1){
          double d=offset-start[j];u[mate[j]]+=d;v[j]-=d;
       }
       while(c!=n+1){mate[c]=mate[via[c]];c=via[c];}
    }
    inverse.clear();upper=0;
    for(int i=0;i<=n;i++){
       upper-=cost[mate[i]][i];mateRow[i]=mate[i];mateCol[mate[i]]=i;leftPrice[i]=u[i];rightPrice[i]=v[i];
       for(int j:out[i]){
          red[i][j]=cost[i][j]-u[i]-v[j];
          assert(red[i][j]>-1e-5);red[i][j]=max(0.,red[i][j]);
       }
       sort(out[i].begin(),out[i].end(),[&](int x,int y){return red[i][x]<red[i][y];});
    }
    auto e=eval(anchor);
    upper-=e.arcs.gain-H*e.arcs.risk/500000.;
    upper+=rate*(e.bill-potential.minbill-(joint?paid:0.));
    threshold=-(rate-H*invB)*(capB-e.bill);
 }
 void initialize(){
    for(int i=0;i<=n+1;i++){
       auto&f=frag[i];f=Block{};first[i]=last[i]=i;
       if(i<n){
          f.items.set(i);f.anc=preds[i];f.des=succs[i];
          f.lo=Lo[i];f.hi=Hi[i];f.count=1;f.o=job[i].tok;f.p=job[i].fee;f.q=potential.base[i]-(joint?rho[i]:0.);
       }
       if(i>n){f.lo=f.hi=n;continue;}
       rows[i]={};cols[i]={};to[i]=from[i]=-1;
       for(int j:out[i])rows[i].add(j);
       for(int j:in[i])cols[i].add(j);
    }
    locked=seen=0;
 }
 double debt(const Block&x,int a,int b){
    I64 s=0;
    if(a==n)s=0;
    else if(b==n+1)s=potential.total-x.o;
    else if(!inner||charged)return x.debt;
    else{
       I64 l=0,h=potential.total-x.o;
       for(int k=0;k<8&&l<h;k++){
          I64 t=(l+h)/2;
          if(potential.F(t+x.o).first-potential.F(t).first>x.p)l=t+1;else h=t;
       }
       s=(l+h)/2;
       auto [y0,w0]=potential.F(s);auto [y1,w1]=potential.F(s+x.o);
       double slope=x.p+y0-y1;
       return max(x.debt,x.p*double(s)+x.q+w0-w1+slope*((slope<0?h:l)-s));
    }
    double w=x.p*double(s)+x.q+potential.F(s).second-potential.F(s+x.o).second;
    if(charged){
        if(joint){
           int pos=a==n?0:n-x.count;
           w-=prefixPrice[pos+x.count]-prefixPrice[pos];
           if(a<n)w+=.5*(rho[a]+sigma[pos]);
           if(b<n)w+=.5*(rho[b]+sigma[pos+x.count-1]);
        }
        w-=x.prepaid;
        if(a<n)w-=.5*unit(a,s);
        if(b<n)w-=.5*unit(b,s+x.o-job[b].tok);
    }
    return max(x.debt,w);
 }
 struct Choice{int row,col;};
 Choice pending[2*Max+1];
 int count;
 bool lock(int i,int j,double&margin){
    if(to[i]>=0||from[j]>=0)return to[i]==j;
    int k=j==n?n+1:j,a=first[i],b=last[k];
    auto&x=frag[a];const auto&y=frag[k];
    if(a==k||(x.anc&y.items).any())return false;
    int lo=max(x.lo,y.lo-x.count),hi=min(x.hi,y.hi-x.count);
    if(lo>hi)return false;
    if(a==n&&(y.anc&~(x.items|y.items)).any())return false;
    if(b==n+1&&(x.des&~(x.items|y.items)).any())return false;
    int edits=inverse.size();if(!force(i,j,margin))return false;
    stack[locked++]={i,j,a,b,x,edits};
    x.items|=y.items;x.anc|=y.anc;x.des|=y.des;
    x.lo=lo;x.hi=hi;x.count+=y.count;
    x.q+=y.q+x.o*y.p;x.o+=y.o;x.p+=y.p;
    x.prepaid+=y.prepaid+reserve[i][j];x.debt+=y.debt;double d=debt(x,a,b);margin-=rate*(d-x.debt);x.debt=d;
    first[b]=a;last[a]=b;to[i]=j;from[j]=i;
#ifdef CHECK_NETWORK
    if(dynamic)verifyAP();
#endif
    bool ok=noPrune||margin>=threshold-1e-5;
    for(int u:out[i])if(from[u]<0){
       auto&z=cols[u];z.del(i);
       if(z.count==0)ok=false;
       else if(z.count==1)pending[count++]={z.other,u};
    }
    for(int v:in[j])if(to[v]<0){
       auto&z=rows[v];z.del(j);
       if(z.count==0)ok=false;
       else if(z.count==1)pending[count++]={v,z.other};
    }
    ++steps;
    return ok;
 }
 void restore(int before){
    while(locked>before){
       auto&z=stack[--locked];int i=z.i,j=z.j,k=j==n?n+1:j;
       for(int u:out[i])if(from[u]<0)cols[u].add(i);
       for(int v:in[j])if(to[v]<0)rows[v].add(j);
       rollback(z.changes);to[i]=from[j]=-1;first[z.b]=k;last[z.a]=i;frag[z.a]=z.old;
    }
 }
 void explore(double margin){
    if(++seen>nodeLimit||((seen&1023)==0&&sec()>=until)){seen=nodeLimit;return;}
    ++calls;
    for(int h=0;h<count;h++){
       auto [i,j]=pending[h];if(!lock(i,j,margin))return;
    }
    if(locked==n+1){
       Seq q;int x=n;for(int i=0;i<n;i++){x=to[x];assert(x<n);q.push_back(x);}
       assert(to[x]==n);auto a=eval(q);assert(a.bill<INF);
       auto e=eval(anchor);double actual=a.arcs.gain-e.arcs.gain-H*(a.arcs.risk-e.arcs.risk)/500000.-rate*(a.bill-e.bill);
       assert(abs(actual-margin)<1.e-4);
       maximumScalar=max(maximumScalar,actual);
       double value=points(a);++leaves;
       if(value>bestScore+1e-10){best=q;bestScore=value;wins++;}
       return;
    }
    if(defects){
       // Close pending deviations first. Otherwise choose a fresh component.
       int i=-1;
       for(int t=locked-1;t>=0;t--){
          int r=rev[stack[t].j];if(to[r]<0){i=r;break;}
       }
       int d=locked;
       if(i<0){
          if(locked){
             int x=n;Seq q;q.reserve(n);
             for(int t=0;t<n;t++){
                x=to[x]>=0?to[x]:orig[x];if(x==n)break;
                q.push_back(x);
             }
             if(int(q.size())==n){
                auto a=eval(q);++completed;double v=points(a);
                if(v>bestScore+1e-10){best=q;bestScore=v;wins++;}
             }
          }
          for(int a=0;a<=n;a++)if(to[order[a]]<0){i=order[a];break;}
          assert(i>=0);
          pending[0]={i,orig[i]};count=1;
          explore(margin);restore(d);
          if(seen>=nodeLimit)return;
       }
       for(int pass=0;pass<2;pass++){
          for(int y:out[i])if(y!=orig[i]&&from[y]<0&&int(to[rev[y]]<0)==pass){
             if(!noPrune&&reduced(i,y)>margin-threshold+1e-5)continue;
             pending[0]={i,y};count=1;
             explore(margin);restore(d);if(seen>=nodeLimit)return;
          }
       }
       return;
    }
    int i=last[n];assert(i<=n&&to[i]==-1);
    if(orderBranch&&rows[i].count>2){
       for(int t=0;t<=n;t++)if(to[t]<0&&rows[t].count<rows[i].count){i=t;if(rows[i].count==2)break;}
    }
    int depth=locked;
    for(int y:out[i])if(from[y]<0){
       if(!noPrune&&reduced(i,y)>margin-threshold+1e-5)continue;
       pending[0]={i,y};count=1;
       explore(margin);restore(depth);
       if(seen>=nodeLimit)return;
    }
 }
 void search(double stop){
    until=stop;assign();initialize();count=0;
    for(int i=0;i<=n;i++){
       if(rows[i].count==1)pending[count++]={i,rows[i].other};
       if(cols[i].count==1)pending[count++]={cols[i].other,i};
    }
    ++solves;
#ifdef CHECK_NETWORK
    verifyAP();
#endif
    explore(upper);restore(0);
 }
};
}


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
struct Population:network::Solver{
 mt19937 g{15076213};
 activation::Project gen;
 vector<Seq> parents;
 long long runs=0;
 Seq improve(Seq p,double limit){
    if(joint)slots();
    auto prepare=[&](){
       gen.collect(p,limit);
       sort(gen.choices.begin(),gen.choices.end(),[](auto&a,auto&b){return a.merit>b.merit;});
    };
    prepare();nodeLimit=32000;
    while(sec()<limit-.006){
       clear(p);
       int size=min<int>(parents.size(),2+g()%5);
       if(!parents.empty()&&runs%4!=3&&!defects){
         Seq order(parents.size());iota(order.begin(),order.end(),0);
         if(runs>0)shuffle(order.begin(),order.end(),g);
         for(int j=0;j<size;j++)add(parents[order[j]]);
       }
       int target=(2.05+g()%160*.01)*n;
       if(defects){
           shuffle(order,order+n+1,g);target=n+1+min(n,90+int(g()%500));
           if(runs%3==0&&!parents.empty())add(parents[g()%parents.size()]);
       }
       if(runs%2||parents.empty()||defects){
          vector<pair<double,int>> candidates;
          int m=min<int>(9*n,gen.choices.size());
          for(int i=0;i<m;i++)candidates.push_back({gen.choices[i].merit+double(g()%70000),i});
          sort(candidates.rbegin(),candidates.rend());
          for(auto [price,i]:candidates){
             if(added>=target)break;
             add(gen.choices[i].q);
          }
       }
       ++runs;inner=(runs%4==0);orderBranch=runs%3==0;
       if(eval(p).bill>capB*.9998)rate*=1+g()%81;
       search(limit);
       if(best!=p){p=best;prepare();}
    }
    return p;
 }
};
#ifndef NETWORK_CORE
int main(int argc,char**argv){
 AstraTextReader in;if(argc<3||!in.load()||!in.finish()||n<2)return 2;
 ifstream f(argv[1]);Seq p(n);
 for(int&i:p){if(!(f>>i))return 3;--i;}
 auto g=make_unique<Population>();double start=g->points(eval(p));if(start<0)return 4;
 if(argc>=4){
   ifstream h(argv[3]);Seq q(n);
   while(h.good()){
     for(int&i:q){if(!(h>>i))break;--i;}
     if(!h||eval(q).bill>capB)break;
     if(q!=p&&find(g->parents.begin(),g->parents.end(),q)==g->parents.end())g->parents.push_back(q);
   }
   sort(g->parents.begin(),g->parents.end(),[&](auto&a,auto&b){return g->points(eval(a))>g->points(eval(b));});
 }
 if(!g->parents.empty()&&g->points(eval(g->parents[0]))>start){
    swap(p,g->parents[0]);start=g->points(eval(p));
 }
 g->dynamic=argc>=5&&(atoi(argv[4])&1);g->charged=argc>=5&&(atoi(argv[4])&2);g->defects=argc>=5&&(atoi(argv[4])&4);
 g->joint=argc>=5&&(atoi(argv[4])&8);if(g->joint)g->charged=true;
 auto q=g->improve(p,sec()+atof(argv[2]));
 cerr<<setprecision(13)<<argv[1]<<" "<<g->solves<<" "<<g->calls<<" "<<g->steps<<" "<<g->leaves<<" "<<g->wins<<" "<<start<<" "<<g->points(eval(q))-start<<" "<<sec()<<"\n";
 for(int x:q)cout<<x+1<<" ";
}

#endif


int main(int argc,char**argv){
 AstraTextReader in;
 if(!in.load()||!in.finish())return 2;
 double until=argc>1?min(4.,atof(argv[1])):3.90;
 auto guide=make_unique<Guide>();guide->fit();
 Seq p;double best=-1;
 for(double mu:{.25,.70,1.50,3.,12.,100.,10000.})for(double b:{.40,1.}){
    auto q=guide->extract(mu,b);double z=activation::points(q);
    if(z>best){p=q;best=z;}
 }
 if(p.empty())return 3;
 guide.reset();Seq answer=p;double initial=best;
 long long nodes=0,repairs=0;int graphs=0,updates=0;
 if(n>=2&&sec()<until-.05){
    auto s=make_unique<Population>();
    if(argc>2)s->g.seed(strtoul(argv[2],nullptr,10));
    s->joint=s->charged=s->dynamic=s->defects=true;
    answer=s->improve(p,until-.04);
    nodes=s->calls;repairs=s->repairs;graphs=s->solves;updates=s->wins;
 }
 if(eval(answer).bill>capB)return 4;
 for(int x:answer)cout<<x+1<<" ";
 cout<<"\n";
 cerr<<setprecision(14)<<initial<<" "<<activation::points(answer)<<" "<<graphs<<" "<<nodes<<" "<<updates<<" "<<sec()<<" "<<repairs<<"\n";
}

