// Isolate the contraction and shortest exchange updates from routing.
#include "model.hpp"
#include "transport.hpp"
#include "restrict.hpp"
Model m;
long long checks=0,edgesTested=0,strictGap=0;
L brute(vector<int> s,vector<int>d,const Travel&t){
  int k=int(s.size());assert(k==int(d.size()));
  vector<L> a(1<<k,INF);a[0]=0;
  for(int h=0;h<(1<<k)-1;++h){
    int i=__builtin_popcount(h);
    for(int j=0;j<k;j++)if(!(h&(1<<j)))
      a[h|(1<<j)]=min(a[h|(1<<j)],a[h]+t.d[s[i]][d[j]]);
  }
  return a.back();
}
L validate(Live&f,int *a,int *b,const Travel&t,bool detailed){
 ++checks;int cnt[Max]{},dual[Max]{};
 vector<int>s,d;
 for(int i=0;i<=n;i++)cnt[t.cl[i]]+=b[i]-a[i];
 for(int i=0;i<=n;i++){
    for(int x=0;x<cnt[i];x++)s.push_back(i);
    for(int x=0;x<-cnt[i];x++)d.push_back(i);
 }
 if(detailed)assert(brute(s,d,t)==f.total);
 L paid=0;
 for(int i=0;i<f.k;i++){
    cnt[f.s[i]]--;cnt[f.d[i]]++;
    paid+=t.d[f.s[i]][f.d[i]];
    for(int j=0;j<f.k;j++)assert(f.u[i]+t.d[f.s[j]][f.d[j]]-f.u[j]<=t.d[f.s[i]][f.d[j]]);
 }
 assert(paid==f.total);
 for(int i=0;i<=n;++i)assert(!cnt[i]);
 return f.total;
}
void test(mt19937&rng,int sz,int budget){
 n=sz-1;for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)m.cost[i][j]=int(rng()%budget);
 m.assign();road.load(m);Calendar close;close.build(road,false,true);
 int a[Max],b[Max];fill_n(a,n+1,1);fill_n(b,n+1,1);
 Seq order(n+1);iota(order.begin(),order.end(),0);shuffle(order.begin(),order.end(),rng);
 Live f,g;
 for(int step=0;step<=n;step++){int x=close.order[step];if(step)close.pop(road);f.repair(road);validate(f,a,b,road,n<=12);
    b[x]=0;f.prepare(road,x);
    int pick=-1,c=0;
    for(int y=0;y<=n;y++)if(a[y]){
       if(n>12&&pick>=0)continue;
       a[y]=0;int delta=f.delta(road,y,x);g.extend(f,road,y,x);
       assert(g.total==f.total+delta);
       validate(g,a,b,road,n<=12);
       a[y]=1;if(rng()%++c==0)pick=y;
       ++edgesTested;
    }
    assert(pick>=0);
    g.extend(f,road,pick,x);f=g;a[pick]=0;
 }
 assert(f.k==0&&f.total==0);
}
int main(){
 mt19937 rng(18539);
 for(int i=0;i<1500;i++)test(rng,2+rng()%11,1+rng()%35);
 for(int i=0;i<25;i++)test(rng,40+rng()%140,1+rng()%1000000);
 cout<<"checks "<<checks<<" transitions "<<edgesTested<<" violations 0\n";
}
