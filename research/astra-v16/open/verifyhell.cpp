#include <bits/stdc++.h>
using namespace std;
constexpr int N=16,K=8;
struct Audit{
 int axis[N]{},m=3,l[K]{};
 #include "hell.inc"
};
int main(){
 mt19937 rnd(91853022);
 Audit A;
 A.axis[1]=1;
 double maxdiff=0,mindiff=0,tv=0;
 auto kl=[](vector<double> const& p,vector<double>const &q){
    double z=0;
    for(int i=0;i<int(p.size());i++)if(p[i]>0)z+=p[i]*log(p[i]/q[i]);return z;
 };
 for(int test=0;test<2000;test++){
    int n=A.l[2]=2+rnd()%100;
    auto make=[&](){vector<double> p(n+1);double total=0;
       for(auto&x:p)total+=x=1.+(rnd()%1000000);
       for(auto&x:p)x/=total;
       return p;
    };
    auto p=make(),q=make();
    vector<double> r(n+1);
    double tot=0;
    for(int i=0;i<=n;i++){
        A.squareRoot[0][2][i]=sqrt(p[i]);
        A.squareRoot[1][2][i]=sqrt(q[i]);
        tot+=r[i]=sqrt(p[i]*q[i]);
    }
    for(auto&x:r)x/=tot;
    double expected=kl(r,p)+kl(r,q);
    double d=A.inconsistency(0,1);
    assert(abs(expected-d)<2.e-6);
    maxdiff=max(maxdiff,abs(expected-d));
    for(int v=0;v<5;v++){
       auto t=make();
       double gap=kl(t,p)+kl(t,q)-expected;
       mindiff=min(mindiff,gap);assert(gap>=-1.e-12);
       tv=max(tv,abs(gap-2.*kl(t,r)));
    }
 }
 cout<<setprecision(12)<<"tested 2000 distributions 10000 competitors max_absdiff "<<maxdiff
     <<" min_residual "<<mindiff<<" max_KL_identity_error "<<tv<<"\n";
}
