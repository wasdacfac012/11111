#include "reader.hpp"
#include "jumps.hpp"
using namespace routing;using interlock::Bits;
int main(){
 mt19937 g(99731);long long total=0,accepted=0,better=0,reversed=0;
 auto d=make_unique<jumps::Chart>();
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
   vector<vector<Bits>> bands(n+1);
   for(int k=0;k<5;k++){
      Seq perm=p;if(k)shuffle(perm.begin(),perm.end(),g);
      Bits s;
      for(int t=1;t<=n;t++){
         s.set(perm[t-1]);auto&v=bands[t];
         if(find(v.begin(),v.end(),s)==v.end())v.push_back(s);
      }
   }
   int mu=g()%11+1, jump=1+g()%min(6,n);d->init(p,mu);
   assert(d->build_jumps(bands,jump));
   auto q=d->optimize();assert(!q.empty()&&eval(q).bill!=INF);
   auto valid=[&](const Seq&v){
      int last=0;Bits seen;
      for(int t=1;t<=n;t++){
         seen.set(v[t-1]);if(t>last+jump)return false;
         if(find(bands[t].begin(),bands[t].end(),seen)!=bands[t].end())last=t;
      }
      return last==n&&eval(v).bill!=INF;
   };
   auto score=[&](const Seq&v){
      auto w=eval(v);
      return __int128(500000)*capB*w.arcs.gain-__int128((int)d->H)*(500000LL*mu*w.bill+__int128(capB)*w.arcs.risk);
   };
   assert(valid(p)&&valid(q));auto best=score(p);Seq t=p,champ=p;
   do{total++;if(!valid(t))continue;accepted++;if(best<score(t))best=score(t),champ=t;}while(next_permutation(t.begin(),t.end()));
   assert(score(q)==best);better+=best>score(p);
 }
 cout<<"cases=900 permutations="<<total<<" accepted="<<accepted<<" improve="<<better<<" matrices="<<d->mats<<" discrepancies=0\n";
}
