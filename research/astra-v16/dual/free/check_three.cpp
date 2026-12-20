#define main three_entry
#include "three.cpp"
#undef main
namespace independent {
using namespace routing;
long long comparisons=0;
void test(){
 mt19937 rng(918190);
 for(int trial=0;trial<105;++trial){
   n=2+trial%7;Q=50000*n;fixedBill=12007;capB=100000000000LL;
   for(int i=0;i<n;++i){
      job[i].fee=1000+rng()%5000;
      job[i].tok=4*job[i].fee+int(rng()%4001);
      for(int j=0;j<n;++j)arc[i][j]=trial%7==0?Link{20000,100}:Link{int(rng()%100001),int(rng()%1001)};
   }
   c=Cost{};c.build(0,0,M,Q+50000*(n-1),1);
   VL price(n);
   for(int i=0;i<n;++i)price[i]=L(rng()%300000001)-150000000;
   int step=*min_element(c.O,c.O+n)/(1+rng()%4);
   for(int r=0;r<2;++r){
     auto w=make_unique<Walk>();w->rev=r;w->init(step,n-1,c.H);
     w->verify(price);
     int K=w->K;VL val((K+1)*n*(n+1)*(n+1),-inf);
     auto at=[&](int t,int i,int k,int h)->L&{return val[((t*n+i)*(n+1)+k)*(n+1)+h];};
     for(int t=K;t>=0;--t)for(int i=0;i<n;++i)
       for(int k=0;k<=n;++k)for(int h=0;h<=n;++h){
         int z=w->id(t,i);L v=-inf;
         int left=t+c.O[i]/step,right=t+(c.O[i]+step-1)/step;
         if(w->pen[z]!=inf){
           for(int y=left;y<=min(right,K);++y){
             if(y==K){v=max(v,0LL);continue;}
             for(int j=0;j<n;++j)if(i!=j&&j!=k&&j!=h&&at(y,j,i,k)!=-inf)v=max(v,at(y,j,i,k)+w->earn[i][j]);
           }
           if(v!=-inf)v-=w->pen[z]+price[i];
         }
         at(t,i,k,h)=v;
         auto&row=w->table[z].get(k);
         L stored=(h<n&&row.pick==h)?row.next:row.best;
         if(v!=stored){cerr<<trial<<" "<<r<<" "<<t<<" "<<i<<" "<<k<<" "<<h<<" "<<v<<" "<<stored<<endl;abort();}
         ++comparisons;
       }
   }
 }
}
}
int main(){independent::test();cout<<"PASS 105 cases n=2..8 forward/reverse full tensor comparisons "<<independent::comparisons<<"\n";}
