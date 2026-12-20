#include "reader.hpp"
#include "integer_bound.hpp"
using namespace routing;
using namespace certificate;
int main(){
 mt19937 g(510228);
 long long total=0,valid=0,budget=0,positive=0,checks=0;
 auto d=make_unique<Run>();
 for(int z=0;z<1200;z++){
   n=2+g()%7;Q=50000*n;capB=100000000000LL;fixedBill=40000;
   Seq p(n);iota(p.begin(),p.end(),0);
   for(int i=0;i<n;i++){
      Lo[i]=z%2?g()%(i+1):0;Hi[i]=z%2?n-1-g()%(n-i):n-1;
      preds[i].reset();succs[i].reset();
      for(int j=0;j<i;j++)if(z%3&&g()%4==0){preds[i][j]=1;preds[i]|=preds[j];}
      for(int j=0;j<i;j++)if(preds[i][j])succs[j].set(i);
      job[i]={(int)(g()%50001),(int)(1+g()%10000)};
      if(z%4==0||g()%9==0)job[i].tok=0;
      for(int j=0;j<n;j++)arc[i][j]={(int)(g()%100001),(int)(g()%1001)};
      arc[i][n]=arc[n][i]={};
   }
   auto ref=eval(p);capB=z%3?ref.bill+g()%1000000:100000000000LL;
   int H=Q+ref.arcs.gain;d->estimate();positive+=d->slot.answer>0;
   vector<pair<Z,Z>> cert;
   for(bool joint:{true,false})for(int mu:{1,2,16,256})cert.push_back(d->bound(H,mu,joint));
   do{
      total++;auto a=eval(p);if(a.bill==INF)continue;valid++;
      L z1=0,z2=2*d->slot.answer;int x=n;
      for(int i=0;i<=n;i++){
         int y=i<n?p[i]:n;assert(d->plain[x][y]<BIG&&d->charge[x][y]<BIG);
         z1+=d->plain[x][y];z2+=d->charge[x][y];x=y;
      }
      assert(z1<=4*(a.bill-d->M)&&z2<=4*(a.bill-d->M));
      if(a.bill>capB)continue;
      budget++;
      for(auto [N,D]:cert){
         Z exact=(D/H)*(Q+a.arcs.gain-H)*500000-D*a.arcs.risk-(D/capB)*a.bill*500000;
         assert(exact<=N*500000);checks++;
      }
   }while(next_permutation(p.begin(),p.end()));
 }
 cout<<"cases=1200 permutations="<<total<<" structural="<<valid<<" budget_legal="<<budget<<" positive_slot_bound="<<positive<<" rational_checks="<<checks<<" mismatches=0\n";
}
