#define main astra_joint_old_main
#include "../old/AstraJoint.cpp"
#undef main
#include "pareto_nonlinear.hpp"
using namespace std;
using namespace routing;
int main(){
 mt19937_64 rng(202612200501ULL);
 int changed=0,interval_changed=0;long double diff=0,bdiff=0;
 uint64_t points=0,conditioned=0;
 auto up=[](astra_nonlinear::L x,astra_nonlinear::L den,astra_nonlinear::I num,astra_nonlinear::I divisor){
    return astra_nonlinear::L(exact::exponential(x,den,num,divisor).hi);
 };
 const int runs=2000;
 for(int z=0;z<runs;++z){
    constexpr int den=1000;
    int q=rng()%301;
    const int k=1+rng()%6,m=2+rng()%20;
    L budget=1000000;
    vector<array<L,3>> p;
    L lo=den,hi=0;
    for(int i=0;i<m;++i){
      L x=q+rng()%(den-q+1),cost=rng()%(budget+1),risk=rng()%500001;
      p.push_back({x,cost,risk});lo=min(lo,x);hi=max(hi,x);++points;
    }
    std::vector<astra_nonlinear::Cut> cuts;
    for(int i=0;i<k;++i){
       L H=1+rng()%den,val=-inf;
       for(auto a:p){
         val=max(val,upward(Z(T)*(a[0]-q),H)-T/500000*a[2]-downward(Z(T)*a[1],budget));
       }
       cuts.push_back({H,val});
    }
    L old=100*T,one=old;
    for(auto c:cuts){
       old=min(old,L(astra_nonlinear::one(c,q,den,T,0,den,up)));
       one=min(one,L(astra_nonlinear::one(c,q,den,T,lo,hi,up)));
    }
    L bound=astra_nonlinear::envelope(cuts,q,den,T,lo,hi,up);
    if(one<old){++interval_changed;bdiff+=(old-one)/(long double)T;}
    if(bound<one){++changed;diff+=(one-bound)/(long double)T;}
    assert(bound<=one&&one<=old);
    for(auto x:p)if(x[0]>0){
       L witness=exact::exponential(x[0],den,-Z(x[1])*500000-Z(budget)*x[2],Z(budget)*500000).lo;
       assert(bound>=witness);++conditioned;
    }
    // Independently evaluate the continuous-valued envelope at every
    // integer gain in the complete permitted range.
    long double brute=0;
    for(L x=max<L>(1,lo);x<=hi;++x){
       long double v=std::numeric_limits<long double>::infinity();
       for(auto c:cuts)
          v=min(v,100.L*x/den*expl((long double)c.val/T+(long double)(q-x)/c.H));
       brute=max(brute,v);
    }
    brute=min(brute,100.L);
    if((long double)bound/T+1e-12L<brute){cerr<<"unsafe "<<z<<" "<<bound<<" "<<brute<<"\n";return 2;}
    // Rounding errors may cause a small gap; not an approximation algorithm.
    if((long double)bound/T-brute>1e-7L){cerr<<"not exact gain-envelope maximum "<<z<<" "<<bound<<" "<<brute<<"\n";return 3;}
 }
 cout<<"nonlinear envelope seed=202612200501 cases="<<runs<<" feasible abstract points="<<points<<" checked="<<conditioned<<" interval improvement="<<interval_changed<<" average points="<<(double)(bdiff/runs)<<" multi-cut improvement="<<changed<<" average additional points="<<(double)(diff/runs)<<"\n";
}
