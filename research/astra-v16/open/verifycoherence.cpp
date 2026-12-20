// Independent primal and dual audit of the auxiliary convex rank model.
#include <bits/stdc++.h>
using namespace std;
constexpr int N=24;
int n;
vector<int> pre[N],post[N];
struct Potential{
  int m=2,axis[N]{},low[N]{},high[N]{};
  bool reverse=false;float expectedRank[N]{},projected[N][N]{},supply[N]{},demand[N]{},s2[N][N]{};
};
#include "coherence.inc"
int main(){
 mt19937 rng(519277);
 double largest=0,maxviol=0,maxres=0;int close=0;
 for(int rep=0;rep<300;rep++){
    n=3+rng()%13;Potential d;double r[N]{};
    for(int i=0;i<n;i++)pre[i].clear(),post[i].clear();
    for(int i=0;i<n;i++){
       d.low[i]=rng()%(i+1);d.high[i]=i+rng()%(n-i);
       r[i]=d.expectedRank[i]=rng()%n;
       d.s2[i][1]=rng()%10;
       for(int j=0;j<i;j++)if(rng()%4==0){
          pre[i].push_back(j);post[j].push_back(i);
          d.low[i]=max(d.low[i],d.low[j]+1);
       }
       for(int j=0;j<n;j++)if(i!=j&&rng()%3==0){
          float p=d.projected[i][j]=(rng()%1001)*.001;
          d.supply[i]+=p;d.demand[j]+=p;
       }
    }
    for(int i=n-1;i>=0;i--)for(int j:post[i])d.high[i]=min(d.high[i],d.high[j]-1);
    RankFit q;q.fit(d);
    double grad[N]{},z[N]{},dual=0,F=0;
    for(auto&e:q.link){
       assert(e.z>=e.lo&&e.z<=e.hi);
       grad[e.x]-=e.z;grad[e.y]+=e.z;dual-=e.z;
    }
    for(int i=0;i<n;i++){
       grad[i]+=q.price[i];
       dual-=q.price[i]*(q.price[i]>0?d.high[i]:d.low[i]);
       dual+=grad[i]*r[i]-.5*grad[i]*grad[i];
       maxres=max(maxres,abs(r[i]-grad[i]-q.f[i]));
       z[i]=clamp(q.f[i],double(d.low[i]),double(d.high[i]));
       for(int j:pre[i]){
          maxviol=max(maxviol,q.f[j]+1-q.f[i]);
          z[i]=max(z[i],z[j]+1);
       }
       assert(z[i]<=d.high[i]+1.e-9);
       F+=.5*(z[i]-r[i])*(z[i]-r[i]);
    }
    for(auto&e:q.link)if(e.hi>0)F+=e.hi*abs(z[e.y]-z[e.x]-1);
    largest=max(largest,F-dual);assert(F+1.e-7>=dual);close+=F-dual<1.e-4;
 }
 cout<<"n_instances 300 gap_below_1e-4 "<<close<<" max_gap "<<largest<<" max_residual "<<maxres<<" max_unrepaired_violation "<<maxviol<<"\n";
}
