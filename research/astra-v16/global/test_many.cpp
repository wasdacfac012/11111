#include "reader.hpp"
#include "many.hpp"
using namespace routing;
int main(){
 auto d=make_unique<many::Multi>();mt19937 g(15076213);
 long long total=0,both=0,valid=0,gain=0,ideals=0,states=0;
 for(int it=0;it<1100;it++){
   n=2+g()%7;Q=50000*n;capB=123456789123;invB=1./capB;
   int H=Q+g()%100000*n,mu=1+g()%5;
   Seq p(n),q(n),x(n),pos(n),target(n);
   iota(x.begin(),x.end(),0);p=q=x;shuffle(p.begin(),p.end(),g);shuffle(q.begin(),q.end(),g);
   if(it%10==0)q=Seq(p.rbegin(),p.rend());
   if(it%10==1)q=p;
   vector<Seq> pool{p,q}; int k=it%6;
   for(int i=0;i<k;i++){auto v=x;shuffle(v.begin(),v.end(),g);pool.push_back(v);}
   int span=it%2?n:1+g()%n;
   for(int i=0;i<n;i++)pos[p[i]]=i,target[q[i]]=i;
   vector<bitset<Max>> rel(n);for(auto&v:rel)v.set();
   for(auto&z:pool){bitset<Max> done;for(int t:z){rel[t]&=done;done[t]=1;}}
   topo=p;
   for(int x=0;x<n;x++){
     post[x].clear();
     for(int y=0;y<n;y++)if(rel[y][x]&&g()%2)post[x].push_back(y);
   }
   for(int i=0;i<n;i++){
      job[i]={(int)(g()%50001),(int)(1+g()%10000)};
      Lo[i]=g()%(min(pos[i],target[i])+1);Hi[i]=n-1-g()%(n-max(pos[i],target[i]));
      for(int j=0;j<n;j++)arc[i][j]={(int)(g()%100001),(int)(g()%1001)};
      arc[n][i]={};
   }
   mu=1;
   auto score=[&](const Seq&r){
      I64 g=0,k=0,C=0,T=0;
      int last=n;
      for(int i:r){g+=arc[last][i].gain;k+=arc[last][i].risk;C+=T*job[i].fee;T+=job[i].tok;last=i;}
      return __int128(capB)*(500000*g-__int128(H)*k)-__int128(500000)*H*mu*C;
   };
   auto fits=[&](const Seq&r){
      for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(rel[r[j]][r[i]]||pos[r[j]]-pos[r[i]]>span)return 0;
      for(int i=0;i<n;i++)if(i<Lo[r[i]]||i>Hi[r[i]])return 1;
      return 2;
   };
   __int128 best=score(p);
   vector<unsigned> seen(1<<n);
   do{
     ++total;int ok=fits(x);
     if(!ok)continue;
     both++;
     int s=0;for(int i:x){s|=1<<i;seen[s]|=1<<i;}
     if(ok==2){valid++;best=max(best,score(x));}
   }while(next_permutation(x.begin(),x.end()));
   d->deadline=1.e9;
   assert(d->cover()&&d->build(pool,pool.size(),span,100000));
   Seq w=d->solve(H);
   assert(!w.empty()&&fits(w)==2&&score(w)==best);
   int t=1,r=1;for(unsigned m:seen)t+=m>0,r+=__builtin_popcount(m);
   assert(d->count==t&&d->volume+1==r);ideals+=t;states+=r;gain+=best>score(p);
 }
 cout<<"instances=1100 permutations="<<total<<" consensus="<<both<<" valid="<<valid<<" ideals="<<ideals<<" states="<<states<<" better_than_first="<<gain<<" mismatches=0\n";
}
