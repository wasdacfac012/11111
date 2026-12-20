// Exhaustive verification of the conditional two-ended dual bound on one input.
// Run on small_exact inputs, NOT part of the timed solver.
#include "primal_model.hpp"
#define main astra_twoend_main
#include "AstraTwoEndMonotone.cpp"
#undef main
using namespace twoend;
using namespace routing;
static uint64_t routes=0,interleavings=0,steps=0,checked=0;
static vector<int> optimum;
static long double maxscore=-1;
static void verifyRoute(JointModel&m,const Perm&p,int trips){
    Sol z=eval(p);if(z.bill>capB)return;++routes;
    // exact integer-scaled tangent objective, excluding the common (Q-H)/H
    Z denominator=Z(m.H)*500000*capB;
    Z target=Z(T)*500000*capB*z.arcs.gain-Z(T)*m.H*capB*z.arcs.risk
            -Z(T/M)*m.mu*m.H*500000*z.bill
            +Z(T/M)*(m.mu-M)*denominator;
    auto check=[&](I w){if(Z(w)*denominator<target)throw runtime_error("conditional upper under legal route");++checked;};
    check(m.rootTop+m.constant);
    long double sc=100.L*(Q+z.arcs.gain)/(Q+100000.L*(n-1))*expl(-((long double)z.bill/capB)-((long double)z.arcs.risk/500000));
    if(sc>maxscore){maxscore=sc;optimum=p;}
    for(int trial=0;trial<trips;trial++){
        Assignment A=m.arcInit,D=m.slotInit;State s;I actual=0;
        for(int k=0;k<n;k++){
            bool rev=trial==0?false:trial==1?true:(rand32()&1);
            int j=rev?p[s.r]:p[s.l],t=rev?s.r:s.l;
            int a=rev?j:s.li,b=rev?s.ri:j;
            auto [T0,U0]=s.hall();
            if(!s.allowed(j,rev,T0,U0))throw runtime_error("removed a feasible route by geometry/budget");
            int ss=rev?c.tot-s.rsum-c.O[j]:s.li==n?0:s.lsum-c.O[s.li];
            int sj=rev?ss:s.lsum;
            I ea=m.arcActual(a,b,ss),ed=m.slotActual(j,t,sj);
            auto ta=rev?A.forward(b):A.reverse(a);auto td=D.forward(t);
            I al=A.penalty(a,b,ta),dl=D.penalty(j,t,td);
            if(al>=astra_inc::INF||dl>=astra_inc::INF)throw runtime_error("lost a feasible match");
            I before=A.score+D.score+actual;
            I loss=al+dl+(*A.matrix)(a,b)-ea+(*D.matrix)(j,t)-ed;
            if(loss<0)throw runtime_error("negative relaxation loss");
            if(!A.force(a,b,ta)||!D.force(j,t,td))throw runtime_error("failed a feasible branch");
            if(!A.valid()||!D.valid())throw runtime_error("invalid inherited dual");
            actual+=ea+ed;
            if(A.score+D.score+actual!=before-loss)throw runtime_error("wrong telescoping loss");
            s.choose(j,rev);
            check(A.score+D.score+actual+m.constant);
            ++steps;
        }
        I ea=m.arcActual(s.li,s.ri,s.li==n?0:s.lsum-c.O[s.li]);
        if(ea>(*A.matrix)(s.li,s.ri)||s.complete()!=p)throw runtime_error("incorrect closing arc");
        actual+=ea;
        check(actual+m.constant);
        ++interleavings;
    }
}
int main(int argc,char**argv){
    AstraTextReader input;if(!input.load()||!input.finish())return 2;
    if(n>9||n<2)return 2;
    pairInit();fallback(3);
    // For verification, deliberately test eta >1 and trained prices.
    JointModel m;
    long long mu=(argc>1?atoll(argv[1]):3)*routing::M;
    if(!m.build(best,mu,1.0,4, min(n,5)))return 3;
    Perm p(n);iota(p.begin(),p.end(),0);
    int maxTrips=argc>2?atoi(argv[2]):3;
    do{verifyRoute(m,p,maxTrips);}while(next_permutation(p.begin(),p.end()));
    if(routes==0)throw runtime_error("expected a feasible test");
    cout<<n<<","<<routes<<","<<interleavings<<","<<steps<<","<<checked<<","<<fixed<<setprecision(12)<<maxscore<<"\n";
}
