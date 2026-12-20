#pragma once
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
