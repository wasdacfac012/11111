#include "reader.hpp"
#include "axis.hpp"
#include "activate.hpp"
using namespace routing;
int main(){
 mt19937 g(950223);long long accepted=0,total=0,witness=0,better=0,states=0,reverseCount=0;
 auto v=make_unique<axes::Solver>();auto h=make_unique<activation::Project>();
 for(int z=0;z<900;z++){
   n=3+g()%6;Q=n*50000;capB=20000000000LL;invB=1./capB;
   Seq p(n);iota(p.begin(),p.end(),0);
   for(int i=0;i<n;i++){
      pre[i].clear();post[i].clear();preds[i].reset();succs[i].reset();
      job[i]={(int)(g()%50001),(int)(g()%10000+1)};
      Lo[i]=z%2?g()%(i+1):0;Hi[i]=z%2?n-1-g()%(n-i):n-1;
      for(int j=0;j<i;j++)if(z%3&&g()%6==0){
        pre[i].push_back(j);post[j].push_back(i);preds[i][j]=1;preds[i]|=preds[j];
      }
      for(int j=0;j<i;j++)if(preds[i][j])succs[j][i]=1;
      for(int j=0;j<n;j++)arc[i][j]={(int)(g()%100001),(int)(g()%1001)};
      arc[n][i]=arc[i][n]={};
   }
   h->collect(p,1e100);
   bool rev=g()%2;reverseCount+=rev;
   int width=2+g()%7;
   vector<Seq> pool{p};
   for(auto&w:h->choices){
      if(g()%3==0)continue;
      pool.push_back(w.q);
      if(!v->cover(pool,pool.size(),width,rev))pool.pop_back();
   }
   assert(v->cover(pool,pool.size(),width,rev)&&v->allocate(100000,g()%13,g));states+=v->volume;
   int H=h->H,mu=1+g()%12;
   auto valid=[&](const Seq&u){
     if(eval(u).bill>capB)return false;
     int count[axes::K]{},maxrank=-1;
     for(int t=0;t<n;t++){
        int x=u[rev?n-t-1:t],a=v->owner[x];
        if(v->ref[v->chain[a][++count[a]]]!=x)return false;
        maxrank=max(maxrank,v->place[x]);
        for(int b=0;b<v->k;b++)if(v->prefix[maxrank][b]-count[b]>v->cap[maxrank][b])return false;
     }
     return true;
   };
   for(auto&u:pool){assert(valid(u));witness++;}
   auto score=[&](const Seq&q){
      auto e=eval(q);
      return (__int128)500000*capB*e.arcs.gain-(__int128)H*((__int128)capB*e.arcs.risk+500000LL*mu*e.bill);
   };
   auto ans=v->solve(H,mu,1e100);
   assert(!ans.empty()&&valid(ans));
   auto best=score(p);Seq q=p;
   do{
      total++;if(!valid(q))continue;accepted++;
      best=max(best,score(q));
   }while(next_permutation(q.begin(),q.end()));
   assert(best==score(ans));
   better+=best>score(p);
 }
 cout<<"cases=900 reverse="<<reverseCount<<" selected_routes="<<witness<<" dp_states="<<states<<" permutations="<<total<<" accepted="<<accepted<<" better="<<better<<" mismatches=0\n";
}
