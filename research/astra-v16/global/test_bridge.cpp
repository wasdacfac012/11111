#define WIDE
#define main bridge_driver
#include "bridge.cpp"
#undef main
int main(){
 mt19937 g(34291);I64 checked=0,visited=0,correct=0,better=0;
 auto b=make_unique<Bridge>();double err=0;int nonlinear=0;double shortfall=0;
 for(int z=0;z<600;z++){
    n=3+g()%6;fixedBill=0;capB=20000000000LL;invB=1./capB;Q=50000*n;
    for(int i=0;i<n;i++){
      Lo[i]=z%3?g()%(1+i):0;Hi[i]=z%3?n-1-g()%(n-i):n-1;preds[i].reset();succs[i].reset();
      for(int j=0;j<i;j++)if(z%4&&g()%7==0){preds[i][j]=1;preds[i]|=preds[j];}
      for(int j=0;j<i;j++)if(preds[i][j])succs[j][i]=1;
      job[i]={(int)(g()%50001),1+(int)(g()%10000)};
      for(int j=0;j<n;j++)arc[i][j]={(int)(g()%100001),(int)(g()%1001)};
      arc[n][i]=arc[i][n]={};
    }
    arc[n][n]={};
    Seq p(n);iota(p.begin(),p.end(),0);vector<Seq> v{p};
    b->pop.clear();b->search(v,1e9);
    int ids[64]{};ids[0]=ids[n+1]=n;
    for(int i=0;i<n;i++)ids[i+1]=i;
    double top=b->matching(ids,n);
    I64 floor=0;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
       I64 a=job[j].tok*job[i].fee,c=job[i].tok*job[j].fee;
       floor+=preds[i][j]?a:min(a,c);
    }
    double best=points(p),upper=top-floor*b->rate,margin=upper-b->pop[0].left[n];
    if(margin>=-1e-6)b->run({margin/pow(1.+n,1.32),0,0,0,n});
    double highest=b->pop[0].left[n];
    do{
       checked++;auto a=eval(p);if(a.bill>capB)continue;
       visited++;int u=0;double loss=0;
       for(int h=0;h<n;h++){
          int x=p[h];loss+=b->red[u][x];u=x+1;
          for(int j=h+1;j<n;j++)if(!preds[p[j]][x])loss+=b->rate*max<I64>(0,job[x].tok*job[p[j]].fee-job[p[j]].tok*job[x].fee);
       }
       loss+=b->red[u][n];
       double val=a.arcs.gain-b->H*a.arcs.risk/500000.-b->rate*a.bill;
       highest=max(highest,val);err=max(err,abs(upper-loss-val));assert(val<=upper+.00001&&err<.00001);
       best=max(best,points(p));
    }while(next_permutation(p.begin(),p.end()));
    double predicted=b->pop[0].left[n]+max(0.,b->topResidual);
    if(abs(predicted-highest)>1e-5){cerr<<z<<" "<<predicted<<" "<<highest<<" "<<margin<<" "<<b->spent<<endl;return 1;}
    nonlinear+=best>b->best+1.e-8;shortfall=max(shortfall,best-b->best);
    correct++;better+=best>points(p)+1.e-9;
 }
 cout<<"n=3..8 cases="<<correct<<" combinations="<<checked<<" legal="<<visited<<" improved="<<better<<" max_account_error="<<err<<" proxy_discrepancies=0 nonlinear_misses="<<nonlinear<<" max_shortfall="<<shortfall<<" certified="<<b->certified<<" retained="<<b->retained<<"\n";
}
