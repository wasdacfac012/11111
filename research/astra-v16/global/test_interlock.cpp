#include "reader.hpp"
#include "interlock.hpp"
using namespace routing;using interlock::Bits;
int main(){
 mt19937 g(99731);long long total=0,accepted=0,better=0,reversed=0;
 auto d=make_unique<interlock::Graph>();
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
   vector<Bits> moving;vector<vector<Bits>> bands;Bits used;
   for(int i=1;i<n;){
      if(g()%3){i++;continue;}
      Bits q;int e=min(n,i+1+int(g()%3));for(;i<e;i++)q.set(i);used|=q;moving.push_back(q);
   }
   Seq base;for(int i:p)if(!used[i])base.push_back(i);
   Bits q0;
   for(int i=0;i<int(base.size());){
      int right=min(int(base.size()),i+1+int(g()%3));
      while(i<right){q0.set(base[i++]);if(i<int(base.size())&&base[i]-base[i-1]>1)break;}
      vector<Bits> row{q0};
      if(i<int(base.size()))for(int t=0;t<5;t++){
         Bits y=q0;y.reset(base[g()%i]);y.set(base[i+g()%(base.size()-i)]);
         if(find(row.begin(),row.end(),y)==row.end())row.push_back(y);
      }
      bands.push_back(row);
   }
   int mu=g()%11+1;d->init(p,mu);
   assert(d->build(bands,moving));
   auto q=d->optimize();assert(!q.empty()&&eval(q).bill!=INF);
   auto valid=[&](const Seq&v){
      int step=0;Bits seen;
      for(int i=0;i<n;){
         int a=d->axis[v[i]];
         if(a>=0){
            int j=i+moving[a].count();if(j>n)return false;
            for(;i<j;i++)if(d->axis[v[i]]!=a)return false;
         }else{
            if(step>=int(bands.size()))return false;
            auto&row=bands[step++];int j=i+row[0].count()-seen.count();
            if(j>n)return false;for(;i<j;i++)seen.set(v[i]);
            if(find(row.begin(),row.end(),seen)==row.end())return false;
         }
      }
      return step==int(bands.size())&&eval(v).bill!=INF;
   };
   auto score=[&](const Seq&v){
      auto w=eval(v);
      return __int128(500000)*capB*w.arcs.gain-__int128((int)d->H)*(500000LL*mu*w.bill+__int128(capB)*w.arcs.risk);
   };
   assert(valid(p)&&valid(q));auto best=score(p);Seq t=p,champ=p;
   do{total++;if(!valid(t))continue;accepted++;if(best<score(t))best=score(t),champ=t;}while(next_permutation(t.begin(),t.end()));
   if(score(q)!=best){
   cerr<<"err z="<<z<<" n="<<n<<" matrix="<<d->mats<<"\n";
   for(int i=0;i<n;i++)cerr<<i<<" "<<Lo[i]<<" "<<Hi[i]<<" "<<preds[i].to_ullong()<<"\n";
   for(auto&a:moving)cerr<<"m: "<<a.to_ullong()<<"\n";
   for(auto&r:bands){cerr<<"b: ";for(auto&a:r)cerr<<a.to_ullong()<<" ";cerr<<"\n";}
   for(int x:q)cerr<<x<<" ";cerr<<"\n";
   for(int x:champ)cerr<<x<<" ";cerr<<"\n";return 1;
   }better+=best>score(p);
 }
 cout<<"cases=900 permutations="<<total<<" accepted="<<accepted<<" improve="<<better<<" matrices="<<d->mats<<" discrepancies=0\n";
}
