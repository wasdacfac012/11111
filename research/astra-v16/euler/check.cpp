#include<bits/stdc++.h>
using namespace std;
#include "reconnect.hpp"
int main(){
 mt19937 R(735158);long long all=0,one=0,impossible=0;
 for(int t=0;t<5000;t++){
   int n=2+R()%22;vector<int>p(n),ord;vector<Switch>pool;
   iota(p.begin(),p.end(),0);ord=p;shuffle(p.begin(),p.end(),R);shuffle(ord.begin(),ord.end(),R);
   for(int j=1;j<n;j+=2)if(R()%5)pool.emplace_back(ord[j-1],ord[j]);
   int c[24][24];for(auto&r:c)for(int&i:r)i=int(R()%51)-25;
   auto cost=[&](int i,int j){return c[i][j];};
   auto value=[&](const vector<int>&v){
       if(v.empty())return INT_MAX;
       int i=0,f=0,s=0;do{f+=cost(i,v[i]);s++;i=v[i];}while(i);
       return s==n?f:INT_MAX;
   };
   auto z=connect(p,pool,cost);int opt=INT_MAX;
   for(int m=0;m<(1<<pool.size());m++){
      auto q=p;for(int h=m;h;h&=h-1){auto [x,y]=pool[__builtin_ctz(h)];swap(q[x],q[y]);}
      int u=value(q);all++;one+=u<INT_MAX;opt=min(opt,u);
   }
   assert(value(z)==opt);assert(z.empty()==(opt==INT_MAX));impossible+=z.empty();
 }
 cout<<"5000 arbitrary covers "<<all<<" assignments "<<one<<" tours "<<impossible<<" impossible cases, all matched\n";
}
