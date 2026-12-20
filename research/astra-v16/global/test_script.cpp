#include "reader.hpp"
#include "script.hpp"
using namespace routing;
int main(){
 mt19937 g(324833);long long total=0,legal=0,selected=0,better=0,length=0;
 auto d=make_unique<scriptdp::Engine>();
 for(int z=0;z<1000;z++){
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
   Seq s=p,q=p;vector<Seq> pool{p};
   for(int j=1+g()%9;j>0;j--){shuffle(q.begin(),q.end(),g);pool.push_back(q);s=d->merge(s,q);}
   auto present=[&](const Seq&w){
      int i=0;for(int x:s)if(x==w[i]&&++i==n)return true;
      return false;
   };
   length+=s.size();
   for(auto&v:pool){selected++;assert(present(v));}
   int H=Q+eval(p).arcs.gain,mu=g()%7+1;
   d->price(H);auto ans=d->solve(s,mu*H*invB,1e100);
   assert(!ans.empty()&&eval(ans).bill<=capB&&present(ans));
   auto scalar=[&](const Seq&a){
      auto v=eval(a);return __int128(500000)*capB*v.arcs.gain-__int128(H)*(__int128(capB)*v.arcs.risk+500000LL*mu*v.bill);
   };
   q=p;auto best=scalar(p);
   do{
       total++;
       if(eval(q).bill>capB||!present(q))continue;
       legal++;best=max(best,scalar(q));
   }while(next_permutation(q.begin(),q.end()));
   assert(scalar(ans)==best);better+=best>scalar(p);
 }
 cout<<"cases=1000 merged_routes="<<selected<<" length_sum="<<length<<" permutations="<<total<<" legal_in_domain="<<legal<<" strict_scalar_improve="<<better<<" peak_last="<<d->peak<<" mismatches=0\n";
}
