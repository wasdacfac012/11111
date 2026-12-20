#include "io.hpp"
#include "release.hpp"
using namespace release16;using I=Exact;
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
   auto run=[&](auto& d,int D){
     vector<Seq> c(D);
     int key[Max];vector<int> axes(n);
     for(int i=0;i<n;i++)axes[i]=i<D?i:r()%D;
     shuffle(axes.begin(),axes.end(),r);
     for(int i=0;i<n;i++){
       key[ref[i]]=axes[i];c[axes[i]].push_back(ref[i]);
     }
     int H=Q+eval(ref).arcs.gain;
     d.init(c,ref,(1u<<(D-1))-1);
     auto ans=d.solve(H);assert(d.complete);
     I opt=-(I(1)<<124);Seq p(n);iota(p.begin(),p.end(),0);
     do{
       ++orders;
       Sol a=eval(p);if(a.bill==INF)continue;
       ++legal;
       bool ok=true;int pos[K]{};
       for(int x:p)if(c[key[x]][pos[key[x]]++]!=x){ok=false;break;}
       if(!ok)continue;
       ++admit;
       opt=max(opt,scalar(a,H));
     }while(next_permutation(p.begin(),p.end()));
     assert(opt==d.optimum&&opt==scalar(eval(ans),H));
     states+=d.reachable;labels+=d.arrivals;++checked;
     if(ans!=ref)++unseen;
     hit+=eval(ans).bill<=capB;
   };
   if(test%2){Subspace<4> d;run(d,4);}else{Subspace<5>d;run(d,5);}
 }
 cout<<"tests="<<checked<<" permutations="<<orders<<" legal="<<legal<<" supported_before_budget="<<admit<<" states="<<states<<" labels="<<labels<<" new_opt="<<unseen<<" budget_ok="<<hit<<" errors=0\n";
}
