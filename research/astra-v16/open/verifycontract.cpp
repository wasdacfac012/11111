#include "io.hpp"
#include "contract.hpp"
using namespace contract16;using I=Wide;
I scalar(const Sol&a,int H){return I(500000LL*a.arcs.gain-1LL*H*a.arcs.risk)*capB-I(500000)*H*(a.bill-fixedBill);}
int main(){
 mt19937 r(819257);
 long long checked=0,orders=0,admit=0,unseen=0,states=0,labels=0,legal=0,hit=0;
 for(int test=0;test<220;test++){
   n=5+r()%4;Q=fixedBill=0;capB=1000000000000LL;
   int initial=1+r()%200000;
   Seq ref(n);iota(ref.begin(),ref.end(),0);shuffle(ref.begin(),ref.end(),r);
   for(int i=0;i<n;i++)post[i].clear();
   for(int i=0;i<n;i++){
     int x=ref[i];pre[x].clear();preds[x].reset();
     job[x]={int(r()%50000),int(1+r()%10000)};
     Q+=r()%100001;fixedBill+=initial*job[x].fee+job[x].tok*(1+r()%10000);
     Lo[x]=(test%3==0)?0:r()%(i+1);
     Hi[x]=(test%3==0)?n-1:i+r()%(n-i);
     for(int j=0;j<i;j++)if(r()%6==0){
        int y=ref[j];pre[x].push_back(y);post[y].push_back(x);preds[x]|=preds[y];preds[x].set(y);
     }
     for(int y=0;y<n;y++)arc[x][y]={int(r()%100001),int(r()%1001)};
     arc[n][x]={};
   }
   capB=eval(ref).bill;invB=1./capB;
   Seq ranking(n-1);iota(ranking.begin(),ranking.end(),1);shuffle(ranking.begin(),ranking.end(),r);
   auto obj=make_unique<Family>();auto&d=*obj;
   int H=Q+eval(ref).arcs.gain;
   int cap=8+r()%50;
   auto ans=d.threshold(ref,ranking,cap,1e50);
   assert(!ans.empty());
   Wide opt=-(Wide(1)<<124);
   Seq p(n);iota(p.begin(),p.end(),0);
   do{
      ++orders;auto a=eval(p);if(a.bill==INF)continue;
      ++legal;
      int loc[Max]{};for(int j=0;j<n;j++)loc[p[j]]=j;
      bool ok=true;
      for(int j=1;j<n;j++)if(d.locked[j]&&loc[ref[j]]!=loc[ref[j-1]]+1)ok=false;
      if(!ok)continue;++admit;
      opt=max(opt,scalar(a,H));
   }while(next_permutation(p.begin(),p.end()));
   Wide internal=0;I64 total=0;
   for(int j=0;j<n;j++){
      if(d.locked[j]){
        auto a=arc[ref[j-1]][ref[j]];internal+=Wide(500000LL*a.gain-1LL*H*a.risk)*capB;
        internal-=Wide(500000)*H*total*job[ref[j]].fee;
      }else total=0;
      total+=job[ref[j]].tok;
   }
   assert(d.top+internal==opt);
   ++checked;states+=d.graph[d.root].sets;labels+=d.graph[d.root].labels;
   if(ans!=ref)++unseen;hit+=eval(ans).bill<=capB;
   if(d.locked.count()){
      d.locked[ranking[d.locked.count()-1]]=0;
      assert(d.prepare({ref})<0);
   }
 }
 cout<<"tests="<<checked<<" permutations="<<orders<<" legal="<<legal<<" supported_before_budget="<<admit<<" states="<<states<<" labels="<<labels<<" new_opt="<<unseen<<" budget_ok="<<hit<<" errors=0\n";
}
