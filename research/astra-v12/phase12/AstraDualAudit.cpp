// Offline analysis, not a timed solver: exact decomposition of fixed-price dual gap.
#include "primal_model.hpp"
using namespace astra_primal;
using namespace routing;
Seq readp(const string &f){
    ifstream in(f);Seq p(n);for(int &i:p){in>>i;--i;}
    if(!in||eval(p).bill>capB)throw runtime_error("invalid route");
    return p;
}
void analyze(const JointModel &m,const Seq&p,const string &label){
    Sol z=eval(p);
    I64 staticA=0,staticD=0,realA=0,realD=0;
    int prev=n,s=0;
    for(int t=0;t<n;t++){
        int j=p[t];
        I64 a=m.arcActual(prev,j,s-c.O[prev]),d=m.slotActual(j,t,s);
        I64 wa=(*m.arcMatrix)(prev,j),wd=(*m.slotMatrix)(j,t);
        if(a<=-(1LL<<56)||d<=-(1LL<<56)||a>wa||d>wd)throw runtime_error("route failure during audit");
        staticA+=wa;staticD+=wd;realA+=a;realD+=d;s+=c.O[j];prev=j;
    }
    I64 a=m.arcActual(prev,n,s-c.O[prev]),wa=(*m.arcMatrix)(prev,n);
    if(a<=-(1LL<<56)||a>wa)throw runtime_error("ending failure");
    staticA+=wa;realA+=a;
    long double den=Q+100000.L*(n-1),X=Q+z.arcs.gain,H=m.H,eta=(long double)m.mu/M;
    if(X==0)throw runtime_error("zero quality route");
    long double g=(long double)z.arcs.gain/H,loss=(long double)z.bill/capB+(long double)z.arcs.risk/500000.,tangent=g-loss-(eta-1)*((long double)z.bill/capB-1);
    long double slack=(long double)(realA+realD+m.constant)/T-tangent;
    long double nonlinear=(X/H-1)-logl(X/H);
    long double budget=(eta-1)*(1-(long double)z.bill/capB);
    long double ap=(long double)(m.arcInit.score-staticA)/T,dp=(long double)(m.slotInit.score-staticD)/T;
    long double av=(long double)(staticA-realA)/T,dv=(long double)(staticD-realD)/T;
    long double logUB=logl(100*H/den)+(Q-H)/H+(long double)(m.rootTop+m.constant)/T;
    long double logS=logl(100*X/den)-loss;
    if(fabsl((logUB-logS)-(ap+dp+av+dv+slack+nonlinear+budget))>1e-8)throw runtime_error("decomposition mismatch");
    cout<<setprecision(14)<<label<<","<<n<<","<<m.H<<","<<eta<<","<<expl(logS)<<","<<expl(logUB)<<","<<
        ap<<","<<dp<<","<<av<<","<<dv<<","<<slack<<","<<nonlinear<<","<<budget<<","<<logUB-logS<<"\n";
}
int main(int argc,char **argv){
    if(argc<2)return 2;
    try{
        AstraTextReader input;if(!input.load()||!input.finish())return 2;
        Seq anchor=readp(argv[1]);JointModel m;initPairCost();
        L mu=rootLower*100>=capB*97?8*M:rootLower*100>=capB*90?3*M:M;
        if(!m.build(anchor,mu,1.6,8))return 2;
        analyze(m,anchor,"baseline");
        if(argc>=3){Seq other=readp(argv[2]);analyze(m,other,"candidate");}
    }catch(const exception&e){cerr<<e.what()<<"\n";return 2;}
}
