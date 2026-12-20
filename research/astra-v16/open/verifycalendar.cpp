#include <bits/stdc++.h>
using namespace std;
constexpr int M=512;
struct Mask{
 uint64_t x[8]{};
 void set(int i){x[i/64]|=1ull<<(i%64);}
};
struct B {
 int n,lo[M],hi[M],bydue[M];
 float pnode[M][M],tau=1,slope=1;
 #include "calendar.inc"
};
int main(){
 mt19937 rng(876123);
 auto a=make_unique<B>();auto&b=*a;
 size_t trials=0;double emax=0,violation=0;
 for(int rep=0;rep<100;rep++){
   int n=b.n=3+rng()%11;
   vector<int> p(n);iota(p.begin(),p.end(),0);
   for(int i=0;i<n;i++){
      b.bydue[i]=i;b.lo[i]=rng()%n;b.hi[i]=b.lo[i]+rng()%(n-b.lo[i]);
      for(int t=0;t<n;t++)b.pnode[t][i]=rng()%5?(rng()%100)*.01:0;
   }
   shuffle(b.bydue,b.bydue+n,rng);shuffle(p.begin(),p.end(),rng);
   vector<int> due(n);for(int i=0;i<n;i++)due[b.bydue[i]]=i;
   b.initCalendar();
   for(int t=0;t<n-1;t++){
      b.layerCalendar(t);Mask mask;
      for(int i=t;i<n;i++)mask.set(due[p[i]]);
      auto par=b.parentCalendar(mask);
      int R=n-t-1,m[8],step[8],size=1;
      for(int k=0;k<8;k++){m[k]=R*(k+1)/8-R*k/8;step[k]=size;size*=m[k]+1;}
      for(int h=t;h<n;h++){
        ++trials;
        double y[8]{},q[8]{};
        vector<double> dp(size);dp[0]=1.;
        for(int i=t;i<n;i++)if(i!=h){
          int x=p[i];
          double r[8]{},total=0;
          for(int k=0;k<8;k++){
            for(int u=t+1+R*k/8;u<t+1+R*(k+1)/8;u++)
                if(b.lo[x]<=u&&u<=b.hi[x])r[k]+=b.pnode[u][x];
            total+=r[k];
          }
          for(int k=0;k<8;k++){
             double a=total>0?r[k]/total:double(m[k])/R;
             q[k]=(a*R+double(m[k])/R)/(R+1);
             y[k]+=q[k];
          }
          for(int z=size-1;z>=0;z--)if(dp[z]){
             for(int k=0;k<8;k++)if(z/step[k]%(m[k]+1)<m[k])dp[z+step[k]]+=dp[z]*q[k];
             dp[z]=0;
          }
        }
        double G=0;for(int k=0;k<8;k++)if(m[k])G+=m[k]*log(y[k]/m[k]);
        double g=b.conditionalCalendar(par,p[h]);
        emax=max(emax,abs(g-G));
        violation=max(violation,log(dp.back())-g);
        assert(emax<1e-4&&violation<1e-4);
      }
   }
 }
 cout<<"matrices 100 states "<<trials<<" max_error "<<emax<<" max_positive_violation "<<violation<<"\n";
}
