#include <bits/stdc++.h>
using namespace std;
using I64=long long;
using Wide=__int128_t;
using Seq=vector<int>;
constexpr int Max=501;
constexpr I64 Scale=10000000000LL;
constexpr I64 Infinity=1LL<<60;
int n,Lo[Max],Hi[Max];
I64 capB, fixedBill, Q, den;
struct Job { I64 tok,fee; } job[Max];
Seq pre[Max],post[Max],topo;
bitset<Max> preds[Max],succs[Max];
I64 edge[Max][Max];
I64 down(Wide x,Wide y){
 assert(y>0);
 Wide a=x/y-(x%y<0);
 assert(a>=-Infinity&&a<=Infinity);
 return I64(a);
}
I64 readMilli(){
 string a;cin>>a;
 auto k=a.find('.');
 if(k==string::npos)return stoll(a)*1000;
 string f=a.substr(k+1);
 assert(f.size()<=3);
 f.resize(3,'0');
 return 1000*stoll(a.substr(0,k))+stoll(f);
}
void parse(I64 tangent){
 I64 init;cin>>n>>init>>capB;
 assert(n>0&&n<Max&&capB>0);
 for(int i=0;i<n;i++){
  Q+=readMilli();
  I64 b;cin>>job[i].tok>>job[i].fee>>b;
  fixedBill+=job[i].fee*init+b*job[i].tok;
 }
 den=Q+tangent;
 assert(den>0);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)
  edge[i][j]=-down(-Wide(Scale)*readMilli(),den);
 for(int i=0;i<n;i++)for(int j=0;j<n;j++)
  edge[i][j]-=readMilli()*(Scale/500000);
 int m;cin>>m;
 while(m--){
  int u,v;cin>>u>>v;--u;--v;post[u].push_back(v);pre[v].push_back(u);
 }
 int deg[Max];
 for(int u=0;u<n;u++){
  cin>>Lo[u]>>Hi[u];--Lo[u];--Hi[u];
  deg[u]=pre[u].size();if(!deg[u])topo.push_back(u);
 }
 assert(cin);
 for(int i=0;i<n;i++){
  int u=topo.at(i);
  for(int v:pre[u]){
   preds[u]|=preds[v];preds[u].set(v);
   Lo[u]=max(Lo[u],Lo[v]+1);
  }
  Lo[u]=max(Lo[u],int(preds[u].count()));
  for(int v:post[u])if(!--deg[v])topo.push_back(v);
 }
 for(int i=n-1;i>=0;i--){
  int u=topo[i];
  for(int v:post[u]){
   succs[u]|=succs[v];succs[u].set(v);
   Hi[u]=min(Hi[u],Hi[v]-1);
  }
  Hi[u]=min(Hi[u],n-int(succs[u].count())-1);
  assert(Lo[u]<=Hi[u]);
 }
}
void report(I64 best){
 I64 x=down(Wide(den-Q)*Scale,den)-best;
 assert(x>0&&x<10*Scale);
 I64 term=Scale,total=Scale;
 for(int k=1;k<=22;k++){
  term=down(Wide(term)*x,k*Scale);
  total+=term;
 }
 I64 micro=-down(-Wide(100000000)*den*Scale,
                 Wide(Q+100000*(n-1))*total);
 cout<<micro<<'\n';
}
