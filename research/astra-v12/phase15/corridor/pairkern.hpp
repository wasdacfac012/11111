// Lagrange degree prices on two-chain projections. Offline upper bound only.
#define main previous_bound_ignored
#include "../../old/AstraJoint.cpp"
#undef main
#include "../../phase12/chain_pair_budget.hpp"
#include <sys/resource.h>
namespace pairdual{
using namespace routing;
chainpair::Model cover;
int H,k;L p[Max],q[Max],w[Max][Max];int go[Max],gi[Max];
L charge(L c){return downward(Z(T)*min(c,capB),capB);}
struct Grid{
 int a,b,x,y,width;vector<L>A,B;vector<unsigned char> can;
 Grid(int i,int j):a(i),b(j){
   auto&u=cover.chains[a];auto&v=cover.chains[b];x=u.size();y=v.size();width=y+1;
   can.resize((x+1)*(y+1));A.resize(can.size());B.resize(can.size());
   VL p1(x+1),p2(y+1);for(int i=0;i<x;i++)p1[i+1]=p1[i]+job[u[i]].tok;
   for(int j=0;j<y;j++)p2[j+1]=p2[j]+job[v[j]].tok;
   vector<int> na(x),nb(y);
   for(int i=0;i<x;i++)for(int j=0;j<y;j++){
     if(cover.hardBefore(v[j],u[i]))na[i]=j+1;
     if(cover.hardBefore(u[i],v[j]))nb[j]=i+1;
   }
   for(int i=0;i<=x;i++)for(int j=0;j<=y;j++){
      int t=i+j-1,h=i*width+j,z=t+n-x-y;
      if(i&&na[i-1]<=j&&Lo[u[i-1]]<=z&&Hi[u[i-1]]>=t){can[h]|=1;A[h]=charge(p2[j]*job[u[i-1]].fee);}
      if(j&&nb[j-1]<=i&&Lo[v[j-1]]<=z&&Hi[v[j-1]]>=t){can[h]|=2;B[h]=charge(p1[i]*job[v[j-1]].fee);}
   }
 }
};
vector<Grid> grids;
L X[64000],Y[64000];unsigned char prevX[64000],prevY[64000];
L reduced(int i,int j){return max<L>(0,w[i][j]-p[i]-q[j]);}
void use(int i,int j){++go[i];++gi[j];}
L pairDP(Grid&g){
 auto&u=cover.chains[g.a];auto&v=cover.chains[g.b];
 X[0]=Y[0]=0;
 for(int i=0;i<=g.x;i++)for(int j=!i;j<=g.y;j++){
    int h=i*g.width+j;X[h]=Y[h]=-inf;
    if(g.can[h]&1){
       int f=h-g.width;L z=j?reduced(v[j-1],u[i-1]):0;
       bool cross=Y[f]>-inf&&Y[f]+z>X[f];
       if(cross||X[f]>-inf)X[h]=(cross?Y[f]+z:X[f])-g.A[h];
       prevX[h]=cross;
    }
    if(g.can[h]&2){
       int f=h-1;L z=i?reduced(u[i-1],v[j-1]):0;
       bool cross=X[f]>-inf&&X[f]+z>Y[f];
       if(cross||Y[f]>-inf)Y[h]=(cross?X[f]+z:Y[f])-g.B[h];
       prevY[h]=cross;
    }
 }
 int i=g.x,j=g.y,h=i*g.width+j;bool onX=X[h]>=Y[h];L res=max(X[h],Y[h]);
 if(res<=-inf)throw logic_error("projection");
 while(i||j){
    int h=i*g.width+j;
    if(onX){
       if(prevX[h]){if(j&&reduced(v[j-1],u[i-1]))use(v[j-1],u[i-1]);onX=false;}
       --i;
    }else{
       if(prevY[h]){if(i&&reduced(u[i-1],v[j-1]))use(u[i-1],v[j-1]);onX=true;}
       --j;
    }
 }
 return res;
}
L chargeBase;
L dual(){
 fill_n(go,n,0);fill_n(gi,n,0);
 L res=-chargeBase;int s=-1,t=-1;
 for(int i=0;i<n;i++){
    res+=p[i]+q[i];if(!Lo[i]&&(s==-1||q[i]<q[s]))s=i;
    if(Hi[i]==n-1&&(t==-1||p[i]<p[t]))t=i;
 }
 res-=q[s]+p[t];++gi[s];++go[t];
 for(auto&a:cover.chains)for(size_t i=1;i<a.size();i++){
  int u=a[i-1],v=a[i];L z=reduced(u,v);if(z){res+=z;use(u,v);}
 }
 for(auto &g:grids)res+=pairDP(g);
 return res;
}
}
