#include "reader.hpp"
#include "section.hpp"
using namespace routing;
int main(){
 mt19937 g(32903);long long tests=0,valid=0,positive=0;
 auto s=make_unique<section::Search>();double discrepancy=0,err=0;
 for(int z=0;z<1200;z++){
   n=3+g()%10;Q=50000*n;capB=100000000000LL;invB=1./capB;fixedBill=0;
   Seq p(n);iota(p.begin(),p.end(),0);
   for(int i=0;i<n;i++){
     Lo[i]=z%2?g()%(i+1):0;Hi[i]=z%2?n-1-g()%(n-i):n-1;
     preds[i].reset();succs[i].reset();pre[i].clear();
     for(int j=0;j<i;j++)if(z%3&&g()%7==0){preds[i][j]=1;preds[i]|=preds[j];pre[i].push_back(j);}
     job[i]={(int)(g()%50001),(int)(1+g()%10000)};
     if(z%5==0)job[i].tok=job[i].fee*4;
     if(z%7==0||g()%7==0)job[i].tok=0;
     for(int j=0;j<n;j++)arc[i][j]={(int)(g()%100001),(int)(g()%1001)};
     arc[i][n]=arc[n][i]={};
   }
   arc[n][n]={};
   Seq cuts;int lo=z%3?0:g()%(n-1),hi=z%4?n:lo+2+g()%(n-lo-1);
   for(int j=lo;j<=hi;j++)cuts.push_back(j);
   int remain=2+g()%(min(8,hi-lo)-1);
   while((int)cuts.size()>remain+1)cuts.erase(cuts.begin()+1+g()%(cuts.size()-2));
   assert(s->prepare(p,cuts));
   int m=s->m;Seq q(m);iota(q.begin(),q.end(),0);
   auto merit=[&](const Seq&t){auto a=eval(t);return a.arcs.gain-s->H*a.arcs.risk/500000.-s->rate*a.bill;};
   double baseline=merit(p),best=0;
   do{
     tests++;Seq w=p;int a=lo;
     for(int i:q)for(int t=cuts[i];t<cuts[i+1];t++)w[a++]=p[t];
     if(eval(w).bill>capB)continue;
     valid++;
     int prev=m;I64 tok=0;double gap=s->margin;
     for(int h=0;h<=m;h++){
        int i=h<m?q[h]:m;
        assert(s->allowed[prev][i]);
        double actual=s->edge(prev,i,tok-s->block[prev].o);
        double diff=actual-s->charge[prev][i];
        assert(s->rate*diff>=-1.e-6&&s->red[prev][i]>=0);
        gap-=s->red[prev][i]+s->rate*diff;
        prev=i;tok+=s->block[i].o;
     }
     auto z=merit(w)-baseline;best=max(best,z);
     discrepancy=max(discrepancy,abs(z-gap));
     if(abs(z-gap)>=1.e-5){
       cerr<<setprecision(15)<<n<<" "<<lo<<" "<<hi<<" "<<m<<" "<<z<<" "<<gap<<" "<<s->margin<<endl;
       for(int i=0;i<n;i++)cerr<<job[i].tok<<","<<job[i].fee<<" ";cerr<<endl;
       for(int i:cuts)cerr<<i<<" ";cerr<<endl;
       for(int i:q)cerr<<i<<" ";cerr<<endl;
       for(int j=0;j<=m;j++)cerr<<"block "<<j<<" "<<s->block[j].o<<" "<<s->block[j].p<<" "<<s->block[j].s<<" "<<s->block[j].w<<endl;
       return 1;
     }
   }while(next_permutation(q.begin(),q.end()));
   s->spent=0;s->highestLeaf=0;s->high=0;s->maxWork=200000;s->rounds++;
   s->visit((1ULL<<m)-1,m,0,lo,0,s->margin);
   assert(s->spent<s->maxWork);
   err=max(err,abs(best-s->highestLeaf));assert(abs(best-s->highestLeaf)<1.e-5);
   positive+=best>.00001;
 }
 cout<<"cases=1200 permutations="<<tests<<" legal="<<valid<<" strict_improve="<<positive<<" max_loss_error="<<discrepancy<<" max_scalar_error="<<err<<" mismatches=0\n";
}
