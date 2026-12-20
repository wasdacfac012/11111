#define CHECK_NETWORK
#include "reader.hpp"
#include "network.hpp"
using namespace routing;
int main(){
 mt19937 g(28733);long long total=0,legal=0,better=0,nonzero=0,checked=0;
 auto d=make_unique<network::Solver>();
 for(int z=0;z<1200;z++){
   n=3+g()%6;Q=50000*n;capB=20000000000LL;invB=1./capB;
   Seq p(n);iota(p.begin(),p.end(),0);
   for(int i=0;i<n;i++){
      Lo[i]=z%2?g()%(i+1):0;Hi[i]=z%2?n-1-g()%(n-i):n-1;
      preds[i].reset();succs[i].reset();pre[i].clear();
      for(int j=0;j<i;j++)if(z%3&&g()%4==0){preds[i][j]=1;preds[i]|=preds[j];pre[i].push_back(j);}
      for(int j=0;j<i;j++)if(preds[i][j])succs[j].set(i);
      job[i]={(int)(g()%50001),(int)(1+g()%10000)};
      if(z%4==0||g()%9==0)job[i].tok=0;
      for(int j=0;j<n;j++)arc[i][j]={(int)(g()%100001),(int)(g()%1001)};
      arc[i][n]=arc[n][i]={};
   }
   if(z%5==1){capB=eval(p).bill+1+g()%5000000;invB=1./capB;}
   d->clear(p);Seq q=p;
   if(z%5==1)d->rate*=g()%70+1;
   for(int h=g()%7;h>0;h--){shuffle(q.begin(),q.end(),g);d->add(q);}
   for(int a=0;a<=n;a++)for(int b=0;b<=n;b++)if(a!=b&&g()%13==0)d->insert(a,b);
   d->slots();nonzero+=d->paid>1e-4; q=p;double best=d->anchorScore;int count=0;
   do{
     total++;bool ok=true;int last=n;
     for(int x:q){if(!d->edge[last][x]){ok=false;break;}last=x;}
     if(!ok||!d->edge[last][n])continue;
     auto a=eval(q);if(a.bill==INF)continue;
     I64 token=0;double paid=0;
     for(int t=0;t<n;t++){
        int x=q[t];double v=d->unit(x,token);
        assert(d->tau[x][t]<=v+1e-4);
        assert(d->rho[x]+d->sigma[t]<=d->tau[x][t]+1e-4);
        token+=job[x].tok;paid+=v;++checked;
     }
     assert(abs(paid-(a.bill-d->potential.minbill))<1e-4);
     count++;best=max(best,d->points(a));
   }while(next_permutation(q.begin(),q.end()));
   legal+=count;better+=best>d->anchorScore+1e-10;
   d->defects=(z/4)%2;d->charged=(z/2)%2;d->joint=d->charged&&(z/8)%2;d->dynamic=z%2;d->noPrune=true;d->inner=g()%2;d->nodeLimit=1000000;d->orderBranch=g()%2;
   int seen=d->leaves;d->search(1e100);
   assert(d->seen<d->nodeLimit&&d->leaves-seen==count);
   assert(abs(best-d->bestScore)<1e-8);
   d->bestScore=d->anchorScore;d->best=p;
   d->orderBranch=!d->orderBranch;d->inner=!d->inner;d->defects=!d->defects;d->charged=!d->charged;d->joint=d->charged&&(z/8)%2;d->dynamic=!d->dynamic;d->noPrune=false;d->search(1e100);
   assert(d->seen<d->nodeLimit&&abs(best-d->bestScore)<1e-8);
 }
 cout<<"cases=1200 permutations="<<total<<" valid_support="<<legal<<" strict_improve="<<better<<" nodes="<<d->calls<<" links="<<d->steps<<" repairs="<<d->repairs<<" settled="<<d->relax<<" priced_instances="<<nonzero<<" slot_checks="<<checked<<" ap_dual_checks="<<d->dualChecks<<" discrepancies=0\n";
}
