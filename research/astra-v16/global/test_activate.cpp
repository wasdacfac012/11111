#include "reader.hpp"
#include "activate.hpp"
using namespace routing;
int main(){
 mt19937 g(34813);long long proposals=0,total=0,accepted=0,improve=0;
 auto gen=make_unique<activation::Project>();auto d=make_unique<many::Multi>();
 d->deadline=1e9;
 for(int z=0;z<700;z++){
   n=3+g()%6;Q=n*50000;fixedBill=0;capB=20000000000LL;invB=1./capB;
   Seq p(n);iota(p.begin(),p.end(),0);
   for(int i=0;i<n;i++){
     Lo[i]=z%2?g()%(i+1):0;Hi[i]=z%2?n-1-g()%(n-i):n-1;
     preds[i].reset();succs[i].reset();
     for(int j=0;j<i;j++)if(z%3&&g()%5==0){preds[i][j]=1;preds[i]|=preds[j];}
     for(int j=0;j<i;j++)if(preds[i][j])succs[j][i]=1;
     job[i]={(int)(g()%50001),(int)(1+g()%10000)};
     for(int j=0;j<n;j++)arc[i][j]={(int)(g()%100001),(int)(g()%1001)};
     arc[i][n]=arc[n][i]={};
   }
   gen->collect(p,1e9);vector<Seq> pool{p};vector<int> relation(n,(1<<n)-1);
   for(auto&v:gen->choices){
      proposals++;
      auto t=find(v.q.begin(),v.q.end(),v.a);
      assert(t+1<v.q.end()&&*(t+1)==v.b&&eval(v.q).bill<=capB);
      pool.push_back(v.q);
   }
   for(auto&v:pool){int seen=0;for(int x:v){relation[x]&=seen;seen|=1<<x;}}
   assert(d->build(pool,pool.size(),n,50000,true));
   int H=Q+eval(p).arcs.gain;
   auto q=d->solve(H);assert(!q.empty()&&eval(q).bill<=capB);
   auto scalar=[&](const Seq&p){
      auto a=eval(p);return __int128(500000)*capB*a.arcs.gain-__int128(H)*(500000*a.bill+__int128(capB)*a.arcs.risk);
   };
   auto best=scalar(p);auto u=p;
   do{
      total++;bool ok=true;int mask=0;
      for(int i=0;i<n;i++){
        int x=u[i];if((relation[x]&~mask)||Lo[x]>i||Hi[x]<i){ok=false;break;}mask|=1<<x;
      }
      if(ok){accepted++;best=max(best,scalar(u));}
   }while(next_permutation(u.begin(),u.end()));
   assert(scalar(q)==best);improve+=best>scalar(p);
 }
 cout<<"cases=700 proposals="<<proposals<<" permutations="<<total<<" admitted="<<accepted<<" better_scalar="<<improve<<" discrepancies=0\n";
}
