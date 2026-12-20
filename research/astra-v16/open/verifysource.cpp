#include <bits/stdc++.h>
using namespace std;
constexpr int N=24;int n;
struct Data{int axis[N],after[N];};
#include "source.inc"
int main(){
 mt19937 rnd(9185544);long long samples=0;int actions=0;
 double worst=0;
 for(int test=0;test<300;test++){
    Data d;int m=2+rnd()%5;n=2*m;int h[N];double q[N];
    source=ConditionalSource();
    for(int x=0;x<n;x++){
       d.axis[x]=x%m;d.after[x]=x<m&&rnd()%4?x+m:n;
       if(x<m)h[x]=x;
       for(int y=0;y<x;y++)if(d.axis[y]!=d.axis[x]){
          int gate=rnd()%7;
          source.record(x,y,rnd()%15,rnd()%15,gate!=0,gate!=1,.4);
       }
    }
    source.prepare(d);
    source.base(h,m,q);
    for(int a=0;a<m;a++){
       int z=d.after[h[a]];
       double got=source.advance(h,m,q,a,z);
       vector<pair<int,int>> edges;
       int id[N];unsigned need=0;
       for(int i=0;i<m;i++){
          id[i]=i==a?z:h[i];
          if(id[i]==n)continue;
          need|=1u<<i;
          for(int j=0;j<i;j++)if(id[j]!=n)edges.emplace_back(i,j);
       }
       double expected=0;
       for(int mask=0;mask<(1<<edges.size());mask++){
          double prob=1;unsigned possible=need;
          for(int b=0;b<int(edges.size());b++){
             auto [i,j]=edges[b];if(mask>>b&1)swap(i,j);
             possible&=~(1u<<j);
             prob*=source.p[id[i]][id[j]];
          }
          samples++;
          if(possible)expected+=prob;
       }
       actions++;
       worst=max(worst,abs(got-expected));
       assert(abs(got-expected)<1.e-10);
    }
 }
 cout<<setprecision(12)<<"models 300 actions "<<actions<<" tournaments "<<samples<<" abs_err "<<worst<<"\n";
}
