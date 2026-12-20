#include "io.hpp"
#include "shuffle.hpp"
using namespace interlace16;
I scalar(const Sol&a,int H){return I(500000LL*a.arcs.gain-1LL*H*a.arcs.risk)*capB-I(500000)*H*(a.bill-fixedBill);}
int main(){
 mt19937 r(819257);
 long long checked=0,orders=0,admit=0,unseen=0,states=0,labels=0,legal=0,hit=0;
 for(int test=0;test<220;test++){
   n=3+r()%6;Q=fixedBill=0;capB=1000000000000LL;
   int initial=1+r()%200000;
   Seq ref(n);iota(ref.begin(),ref.end(),0);shuffle(ref.begin(),ref.end(),r);
   for(int i=0;i<n;i++){
     int x=ref[i];pre[x].clear();preds[x].reset();
     job[x]={int(r()%50000),int(1+r()%10000)};
     Q+=r()%100001;fixedBill+=initial*job[x].fee+job[x].tok*(1+r()%10000);
     Lo[x]=(test%3==0)?0:r()%(i+1);
     Hi[x]=(test%3==0)?n-1:i+r()%(n-i);
     for(int j=0;j<i;j++)if(r()%6==0){
        int y=ref[j];pre[x].push_back(y);preds[x]|=preds[y];preds[x].set(y);
     }
     for(int y=0;y<n;y++)arc[x][y]={int(r()%100001),int(r()%1001)};
     arc[n][x]={};
   }
   capB=eval(ref).bill;invB=1./capB;
   Mask g;do{for(int i=0;i<n;i++)g[i]=r()%2;}while(g.none()||g.count()==unsigned(n));
   vector<Seq> pool{ref};int m=1+r()%7;
   Seq p(n);iota(p.begin(),p.end(),0);
   vector<Seq> all;
   do{
      ++orders;Sol a=eval(p);
      if(a.bill==INF)continue;
      all.push_back(p);
      if(a.bill<=capB){
         ++legal;
         if(int(pool.size())<m)pool.push_back(p);
         else if(r()%legal<unsigned(m))pool[r()%m]=p;
      }
   }while(next_permutation(p.begin(),p.end()));
   set<int> cuts[2];cuts[0].insert(0);cuts[1].insert(0);
   for(auto&q:pool){
      int v[2]{};for(int x:q){int side=g[x];v[side]|=1<<x;cuts[side].insert(v[side]);}
   }
   int H=Q+eval(pool[0]).arcs.gain;
   Product d;auto answer=d.solve(pool,g,H);assert(d.complete);
   ++checked;states+=d.states;labels+=d.labels;
   I opt=invalid;
   for(auto&q:all){
      int v[2]{};bool ok=true;
      for(int x:q){int side=g[x];v[side]|=1<<x;if(!cuts[side].count(v[side])){ok=false;break;}}
      if(!ok)continue;
      ++admit;opt=max(opt,scalar(eval(q),H));
   }
   if(find(pool.begin(),pool.end(),answer)==pool.end())++unseen;
   assert(d.best==opt&&scalar(eval(answer),H)==opt);
   hit+=eval(answer).bill<=capB;
 }
 cout<<"tests="<<checked<<" permutations="<<orders<<" legal="<<legal<<" supported_before_budget="<<admit<<" states="<<states<<" labels="<<labels<<" new_opt="<<unseen<<" budget_ok="<<hit<<" errors=0\n";
}
