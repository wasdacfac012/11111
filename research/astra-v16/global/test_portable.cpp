#include "reader.hpp"
#include "portable.hpp"
using namespace routing;
int main(){
 mt19937 g(99731);long long total=0,accepted=0,better=0,reversed=0;
 auto d=make_unique<portable::Solver>();
 for(int z=0;z<900;z++){
   n=3+g()%6;Q=50000*n;capB=20000000000LL;invB=1./capB;
   Seq p(n);iota(p.begin(),p.end(),0);
   for(int i=0;i<n;i++){
      Lo[i]=z%2?g()%(i+1):0;Hi[i]=z%2?n-1-g()%(n-i):n-1;
      preds[i].reset();pre[i].clear();
      for(int j=0;j<i;j++)if(z%3&&g()%4==0){preds[i][j]=1;preds[i]|=preds[j];pre[i].push_back(j);}
      job[i]={(int)(g()%50001),(int)(1+g()%10000)};
      for(int j=0;j<n;j++)arc[i][j]={(int)(g()%100001),(int)(g()%1001)};
      arc[i][n]=arc[n][i]={};
   }
   Seq cuts{0},mobile;
   while(cuts.back()<n)cuts.push_back(min(n,cuts.back()+1+int(g()%4)));
   for(int j=1;j<int(cuts.size());j++)if(g()%2)mobile.push_back(j-1);
   int mu=g()%11+1;d->init(p,mu);
   assert(d->setup(p,cuts,mobile));
   auto q=d->solve();assert(!q.empty()&&eval(q).bill!=INF);
   auto valid=[&](const Seq&v){
      int last=-1,used=0,stationary=-1;
      for(int i:v){
         int b=d->owner[i];if(b==last)continue;
         if(used>>b&1)return false;
         if(d->tag[b]<0){if(b<stationary)return false;stationary=b;}
         used|=1<<b;last=b;
      }
      return eval(v).bill!=INF;
   };
   auto score=[&](const Seq&v){
      auto w=eval(v);
      return __int128(500000)*capB*w.arcs.gain-__int128((int)d->H)*(500000LL*mu*w.bill+__int128(capB)*w.arcs.risk);
   };
   assert(valid(q));auto best=score(p);Seq t=p;
   do{total++;if(!valid(t))continue;accepted++;best=max(best,score(t));}while(next_permutation(t.begin(),t.end()));
   assert(score(q)==best);better+=best>score(p);
 }
 cout<<"cases=900 permutations="<<total<<" accepted="<<accepted<<" improve="<<better<<" matrices="<<d->mats<<" discrepancies=0\n";
}
