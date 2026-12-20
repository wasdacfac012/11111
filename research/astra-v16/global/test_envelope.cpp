#include "reader.hpp"
#include "consensus.hpp"
using namespace routing;
int main(){
 auto d=make_unique<consensus::Envelope>();mt19937 g(15076213);
 long long total=0,both=0,valid=0,gain=0,ideals=0,states=0;
 for(int it=0;it<1100;it++){
   n=2+g()%7;Q=50000*n;capB=123456789123;invB=1./capB;
   int H=Q+g()%100000*n,mu=1+g()%5;
   Seq p(n),q(n),x(n),pos(n),target(n);
   iota(x.begin(),x.end(),0);p=q=x;shuffle(p.begin(),p.end(),g);shuffle(q.begin(),q.end(),g);
   if(it%10==0)q=Seq(p.rbegin(),p.rend());
   if(it%10==1)q=p;
   for(int i=0;i<n;i++)pos[p[i]]=i,target[q[i]]=i;
   for(int i=0;i<n;i++){
      job[i]={(int)(g()%50001),(int)(1+g()%10000)};
      Lo[i]=g()%(min(pos[i],target[i])+1);Hi[i]=n-1-g()%(n-max(pos[i],target[i]));
      for(int j=0;j<n;j++)arc[i][j]={(int)(g()%100001),(int)(g()%1001)};
      arc[n][i]={};
   }
   auto score=[&](const Seq&r){
      I64 g=0,k=0,C=0,T=0;
      int last=n;
      for(int i:r){g+=arc[last][i].gain;k+=arc[last][i].risk;C+=T*job[i].fee;T+=job[i].tok;last=i;}
      return __int128(capB)*(500000*g-__int128(H)*k)-__int128(500000)*H*mu*C;
   };
   auto fits=[&](const Seq&r){
      for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(pos[r[i]]<pos[r[j]]&&target[r[i]]<target[r[j]])return 0;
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
   Seq w=d->solve(p,q,H,mu,1e9);
   assert(!w.empty()&&fits(w)==2&&score(w)==best);
   int t=1,r=1;for(unsigned m:seen)t+=m>0,r+=__builtin_popcount(m);
   assert(d->ideals==t&&d->amount==r);ideals+=t;states+=r;gain+=best>max(score(p),score(q));
 }
 cout<<"instances=1100 permutations="<<total<<" consensus="<<both<<" valid="<<valid<<" ideals="<<ideals<<" states="<<states<<" strict_improvements="<<gain<<" mismatches=0\n";
}
