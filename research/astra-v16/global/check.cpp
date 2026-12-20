#include "reader.hpp"
#include "ticket.hpp"
using namespace routing;
using N=__int128_t;
int main(){
 mt19937 gen(271828);
 long long total=0,admit=0,changed=0,pulse=0;
 constexpr int tests=1000;
 for(int z=0;z<tests;z++){
   n=3+gen()%6; Q=0;fixedBill=0; capB=10000000+gen()%1000000000;invB=1./capB;
   Seq p(n);iota(p.begin(),p.end(),0);
   for(int i=0;i<n;i++){
     pre[i].clear();job[i]={(int)(gen()%50001),(int)(1+gen()%10000)};
     Q+=gen()%100001;Lo[i]=(z%3?gen()%(i+1):0);Hi[i]=(z%3?i+gen()%(n-i):n-1);
     if(z%4)for(int j=0;j<i;j++)if(gen()%8==0)pre[i].push_back(j);
     for(int j=0;j<n;j++)arc[i][j]={(int)(gen()%100001),(int)(gen()%1001)};
     arc[n][i]={};
   }
   ticket::Solver s(gen(),1.e9);
   if(z%2){s.bidding=true;s.theta=gen()%15001;pulse++;for(int i=1;i<n;i++)s.forbid[i-1]=i;}
   int H=1+Q+65000*(n-1),mu=(1+gen()%15),k=1+gen()%4;
   auto q=s.sweep(p,H,mu,k,z%3?7:0,z%4?1.:2.);
   assert(int(q.size())==n);changed+=q!=p;
   auto score=[&](Seq route){
      I64 C=0,G=0,R=0,L=0;
      int j=n,rank=0;int seen=0;
      for(int i:route){
        assert(!(seen>>i&1));
        if(rank<Lo[i]||rank>Hi[i])return -(N(1)<<120);
        for(int x:pre[i])if(!(seen>>x&1))return -(N(1)<<120);
        seen|=1<<i;rank++;
        C+=L*job[i].fee;L+=job[i].tok;
        G+=arc[j][i].gain-(s.forbid[j]==i?I64(s.theta):0);
        R+=arc[j][i].risk;j=i;
      }
      return N(capB)*(500000*G-N(H)*R)-N(500000)*H*mu*C;
   };
   int m=s.blocks.size();Seq a(m);iota(a.begin(),a.end(),0);
   N best=-(N(1)<<120); bool found=false;
   do{
     total++;bool ok=true;Seq perm;
     for(int t=0;t<m;t++){
       auto&f=s.table[t];
       if(find(f.a,f.a+2*k,a[t])==f.a+2*k){ok=false;break;}
       auto&b=s.blocks[a[t]];
       for(int i=b.a;i<b.b;i++)perm.push_back(i);
     }
     if(!ok)continue;
     N v=score(perm);if(v==-(N(1)<<120))continue;
     admit++;best=max(best,v);found|=q==perm;
   }while(next_permutation(a.begin(),a.end()));
   if(!found||score(q)!=best){cerr<<z<<" failed\n";return 1;}
 }
 cout<<"tests="<<tests<<" alternate_pricing="<<pulse<<" block_permutations="<<total<<" admitted="<<admit<<" changed="<<changed<<" discrepancies=0\n";
}
