#include<bits/stdc++.h>
using namespace std;
#include "core.hpp"
int main(){
 mt19937 R(329733);long long leaves=0,total=0;double err=0;
 for(int k=0;k<200;k++){
  int n=2+R()%5;
  vector<vector<vector<double>>>p(n,vector<vector<double>>(n,vector<double>(n)));
  for(auto&g:p)for(auto&v:g){
    double s=0;for(auto&x:v)s+=x=1+R()%70;
    for(auto&x:v)x/=s;
  }
  vector<vector<double>>m(n,vector<double>(n)),z=m,a=m,b=m;
  vector<int>x(n),cnt(n);
  auto dfs=[&](auto&& dfs,int t,double w)->void{
    if(t==n){
      ++leaves;fill(cnt.begin(),cnt.end(),0);
      for(int i=n-1;i>=0;i--){
        cnt[x[i]]++;m[i][x[i]]+=w;
        for(int j=0;j<n;j++)if(!cnt[j])a[i][j]+=w;else if(cnt[j]==1)b[i][j]+=w;
      }
      return;
    }
    for(int j=0;j<n;j++)x[t]=j,dfs(dfs,t+1,w*p[t][t?x[t-1]:0][j]);
  };
  dfs(dfs,0,1.);
  Renewal r(n);r.full();
  for(int i=n-1;i>=0;i--){
   r.step(i==n-1,m[i],[&](int j,int y){return p[i+1][j][y];},n);
   for(int j=0;j<n;j++){
    auto f=r.mean[j];err=max({err,abs(f.zero-a[i][j]),abs(f.one-b[i][j])});total+=2;
   }
  }
 }
 cout<<leaves<<" walks "<<total<<" checks "<<err<<" error\n";assert(err<1e-9);
}
