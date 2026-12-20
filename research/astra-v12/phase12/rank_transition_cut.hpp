#pragma once
// Independent rank/arc transition-variation cut separator.
// Integer certificates with common denominator 'scale'; x is (n+1)^2, y is n^2.
// The dummy n is always outside S, and z_n=0.
#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <vector>
namespace rankcuts {
using I = int64_t;
using Matrix = std::vector<std::vector<I>>;
struct Cut {
 std::vector<unsigned char> s,lambda;  // lambda_t in {0,1} multiplies z_t-z_(t+1)
 I rhs=0,lhs=0;
 I violation()const {return rhs-lhs;}
};
inline Cut evaluate(const Matrix&x,const Matrix&y,const std::vector<unsigned char>&s,const std::vector<unsigned char>&lambda) {
 const int n=y.size(); Cut c{s,lambda,0,0}; std::vector<I>z(n+1);
 for(int i=0;i<n;++i)if(s[i]){
  for(int t=0;t<n;++t)z[t]+=y[i][t];
  for(int j=0;j<=n;++j)if(j==n||!s[j])c.lhs+=x[i][j];
 }
 for(int t=0;t<n;++t)if(lambda[t])c.rhs+=z[t]-z[t+1];
 return c;
}
inline Cut separateSet(const Matrix&x,const Matrix&y,const std::vector<unsigned char>&s) {
 const int n=y.size(); std::vector<I>z(n+1); std::vector<unsigned char>lambda(n);
 for(int i=0;i<n;++i)if(s[i])for(int t=0;t<n;++t)z[t]+=y[i][t];
 for(int t=0;t<n;++t)lambda[t]=z[t]>z[t+1];
 return evaluate(x,y,s,lambda);
}
struct Dinic {
 struct E{int v,r;I c;};
 std::vector<std::vector<E>>g;
 std::vector<int>level,it;
 Dinic(int n):g(n),level(n),it(n){}
 void add(int u,int v,I c){
  if(c<0)throw std::logic_error("negative capacity");
  if(c==0||u==v)return;
  E a{v,int(g[v].size()),c},b{u,int(g[u].size()),0};g[u].push_back(a);g[v].push_back(b);
 }
 bool bfs(int s,int t){std::fill(level.begin(),level.end(),-1);std::queue<int>q;q.push(s);level[s]=0;
  while(!q.empty()){int u=q.front();q.pop();for(const auto&e:g[u])if(e.c>0&&level[e.v]<0){level[e.v]=level[u]+1;q.push(e.v);}}
  return level[t]>=0;
 }
 I dfs(int u,int t,I f){if(u==t)return f;for(int &k=it[u];k<(int)g[u].size();++k){E&e=g[u][k];if(e.c&&level[e.v]==level[u]+1){I z=dfs(e.v,t,std::min(e.c,f));if(z){e.c-=z;g[e.v][e.r].c+=z;return z;}}}return 0;}
 I flow(int s,int t){I f=0;while(bfs(s,t)){std::fill(it.begin(),it.end(),0);while(I z=dfs(s,t,std::numeric_limits<I>::max()/4))f+=z;}return f;}
};
inline Cut separateTime(const Matrix&x,const Matrix&y,const std::vector<unsigned char>&lambda) {
 const int n=y.size(),sink=n,source=n+1;Dinic f(n+2);I positives=0;
 for(int i=0;i<n;++i){
  I a=0;for(int t=0;t<n;++t)if(lambda[t])a+=y[i][t]-(t+1<n?y[i][t+1]:0);
  if(a>0){f.add(source,i,a);positives+=a;}else if(a<0)f.add(i,sink,-a);
  for(int j=0;j<=n;++j)f.add(i,j,x[i][j]);
 }
 I flow=f.flow(source,sink);f.bfs(source,sink);
 std::vector<unsigned char>s(n);for(int i=0;i<n;++i)s[i]=f.level[i]>=0;
 Cut c=evaluate(x,y,s,lambda);
 if(c.violation()!=positives-flow)throw std::logic_error("mincut certificate mismatch");
 return c;
}
inline Matrix permutationX(const std::vector<int>&mate,I scale=1) {
 const int n=mate.size();Matrix x(n,std::vector<I>(n));
 for(int i=0;i<n;++i)x[i][mate[i]]=scale;return x;
}
inline Matrix permutationY(const std::vector<int>&pos,I scale=1) {
 const int n=pos.size();Matrix y(n,std::vector<I>(n));
 for(int i=0;i<n;++i)y[i][pos[i]]=scale;return y;
}
struct IntegralStats {
 int cycles=0,strongest=0,positive=0,pairViolations=0,segments=0;
 int dummyStarts=0,dummyEnds=0;
 std::vector<unsigned char>s;
};
// O(n²) separation over all directed consecutive segments of each matching
// cycle (dummy-containing component becomes an open path of real tasks).
inline IntegralStats integralSegments(const std::vector<int>&mate,const std::vector<int>&pos) {
 const int n=pos.size(); IntegralStats r; r.s.assign(n,0);
 std::vector<unsigned char>seen(n+1),occ(n+2);
 r.dummyStarts=(pos[mate[n]]!=0); // normal no self-dummy
 for(int i=0;i<n;++i)if(mate[i]==n)r.dummyEnds=(pos[i]!=n-1);
 for(int i=n;i>=0;--i)if(!seen[i]){
  std::vector<int>v;int p=i;bool dummy=false;
  do{seen[p]=1;if(p==n)dummy=true;else v.push_back(p);p=mate[p];}while(p!=i);
  ++r.cycles;
  // n visited first, so its cycle ordering begins after dummy.
  const int m=v.size();if(!m)continue;
  for(int a=0;a<m;++a){
   std::fill(occ.begin(),occ.end(),0);int runs=0;
   for(int k=0;k<(dummy?m-a:m);++k){
    int q=v[(a+k)%m],t=pos[q]+1;
    runs+=1-int(occ[t-1])-int(occ[t+1]);occ[t]=1;
    int crossings=(!dummy&&k+1==m)?0:1;
    // Full cyclic component identical whichever starting point.
    if(!dummy&&k+1==m&&a>0)continue;
    int violation=runs-crossings;
    ++r.segments;r.positive+=violation>0;
    if(k==1&&violation>0)++r.pairViolations;
    if(violation>r.strongest){
     r.strongest=violation;std::fill(r.s.begin(),r.s.end(),0);
     for(int t2=0;t2<=k;++t2)r.s[v[(a+t2)%m]]=1;
    }
   }
  }
 }
 return r;
}
}
