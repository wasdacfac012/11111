// Rolling membership prices. Offline integer upper bound only. No external library.
#include "common.hpp"
using namespace routing;
using exact::ensure;
constexpr int K=40; int anchor[Max];
int k,lim;
L H,mu,base,ap,red[Max][Max],a[Max][Max],b[Max][Max];
using Mask=bitset<Max>;
Mask must[Max],after[Max];
struct Arc{int y,c; array<int,Max> left,right;};
vector<Arc> out[Max];
L U[Max],V[Max];
void readPrices(istream &f){
  L oldlim,oldbase,claim,oldlift; int nn,np,ne;
  f>>nn>>H>>mu>>oldlim>>oldbase>>claim>>oldlift>>np>>ne;
  ensure(f&&n==nn&&n>k&&H>0&&H<=Q+100000*(n-1)&&mu>=M&&mu<=100*M,"header");
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j&&(preds[i][j]||Hi[j]<=Lo[i]))must[i][j]=true;
  L lower=0;
  for(;;){
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(must[j][i])must[j]|=must[i];
    lower=fixedBill;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
      L x=job[i].tok*job[j].fee,y=job[j].tok*job[i].fee;
      lower+=must[i][j]?y:must[j][i]?x:min(x,y);
    }
    ensure(lower<=capB,"no budget");
    bool change=false;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(!must[i][j]&&!must[j][i]&&flip(job[i],job[j])>capB-lower)
       must[j][i]=true,change=true;
    if(!change)break;
  }
  for(int i=0;i<n;i++){
    ensure(!must[i][i],"cyclic");
    for(int j=0;j<n;j++)if(must[j][i])after[i].set(j);
  }
  base=(T/M)*(mu-M)-downward(Z(T/M)*mu*lower,capB);
  ensure(base==oldbase,"Smith base");
  int count=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(!must[i][j]&&!must[j][i]){
    int u,v;L c,d,e,g;
    f>>u>>v>>c>>d>>e>>g;
    L delta=flip(job[i],job[j]);
    ensure(f&&u==(delta>=0?i:j)&&v==(delta>=0?j:i),"pair order");
    for(L h:{c,d,e,g})ensure(h>=-100000000000LL&&h<=100000000000LL,"pair price");
    ensure(c+d+e+g==downward(Z(T/M)*mu*abs(delta),capB),"split");
    a[u][v]=c;b[u][v]=d;a[v][u]=-e;b[v][u]=-g;
    base-=e+g;count++;
  }
  ensure(count==np,"pair count");
  ap=0;
  for(int i=0;i<=n;i++){
    int unused; f>>U[i]>>V[i]>>unused;
    for(L x:{U[i],V[i]})ensure(f&&x>=-100000000000000LL&&x<=100000000000000LL,"potential");
    ap-=U[i]+V[i];
  }
  ensure(ap==claim,"AP");
  int nz=0;
  for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
    red[i][j]=INF;
    if(i==j)continue;
    Mask l,r;
    if(i==n){
      if(Lo[j]||must[j].any())continue;
      r.set();
    }else if(j==n){
      if(Hi[i]!=n-1||after[i].any())continue;
      l.set();
    }else{
      if(must[i][j])continue;
      int lo=max(Lo[i],Lo[j]-1),hi=min(Hi[i],Hi[j]-1);
      if(lo>hi)continue;
      l=must[i]|must[j];r=after[i]|after[j];
      for(int v=0;v<n;v++){
        if(Hi[v]<lo+2)l.set(v);
        if(Lo[v]>=hi)r.set(v);
      }
      l.reset(i);l.reset(j);r.reset(i);r.reset(j);
      if((l&r).any()||int(l.count())>hi||int(r.count())>n-2-lo)continue;
      l.set(i);r.set(j);
    }
    L w=upward(Z(T)*arc[i][j].gain,H)-20000LL*arc[i][j].risk;
    for(int v=0;v<n;v++){
      L z=a[i][v]+b[j][v];
      if(l[v]||(!r[v]&&z<0))w-=z;
    }
    L d=-U[i]-V[j]-w;
    ensure(d>=0,"infeasible arc prices");
    red[i][j]=d;
    if(d>=lim)continue;
    ensure(++nz<=12000,"low-edge cap");
    out[i].emplace_back();Arc &e=out[i].back();e.y=j;e.c=int(d);
    for(int v=0;v<n;v++){
      L z=a[i][v]+b[j][v];
      e.left[v]=r[v]?lim:l[v]?0:int(clamp(z,0LL,L(lim)));
      e.right[v]=l[v]?lim:r[v]?0:int(clamp(-z,0LL,L(lim)));
    }
  }
}
