#include<bits/stdc++.h>
using namespace std;
#define CHECK_PRICE
#include "alloc.hpp"
int main(){
 mt19937 R(13579001);
 int bad=0,tests=2400;long long leaves=0;
 for(int t=0;t<tests;t++){
   int n=1+R()%7,m=1+R()%6;
   vector<vector<double>>a(n,vector<double>(m)),p(m,vector<double>(n+1));
   for(auto&x:a)for(double&y:x)y=R()%6?int(R()%41)-20:1e60;
   for(auto&x:p){for(double&y:x)y=int(R()%23)-11;sort(x.begin(),x.end());}
   vector<int>z(m),b;
   double best=1e60;
   auto dfs=[&](auto&& self,int i,double s)->void{
     if(i==n){++leaves;best=min(best,s);return;}
     for(int j=0;j<m;j++)if(a[i][j]<1e50){
       double d=a[i][j]+p[j][z[j]++];self(self,i+1,s+d);--z[j];
     }
   };
   dfs(dfs,0,0.);
   double x=allocate_rows(a,[&](int j,int t){return p[j][t];},b);
   assert(x==best);bad+=x>1e50;
 }
 cout<<tests<<" instances "<<bad<<" infeasible "<<leaves<<" assignments all matched\n";
}
