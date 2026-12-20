// Independent root diagnostic, no solution construction. Witness used only
// to anchor H and report the gap. Same multipliers for both directions.
#define main astra_joint_unused_main
#include "../old/AstraJoint.cpp"
#undef main
#include "chain_regret_sym.hpp"
using namespace routing;
using chainpair::Model;
using chainpair::RegretArcModel;
using chainpair::SymmetricRegretArcModel;
int main(int argc,char**argv){
    try{
        if(argc<2)throw runtime_error("provide witness");
        AstraTextReader rd;if(!rd.load()||!rd.finish()||n<2)throw runtime_error("bad input");
        Seq p(n);ifstream f(argv[1]);for(int&i:p){if(!(f>>i)||i<1||i>n)throw runtime_error("bad witness");--i;}
        auto witness=eval(p);if(witness.bill>capB)throw runtime_error("infeasible witness");
        int H=max(1,Q+witness.arcs.gain);
        I64 trueLo=Q+witness.arcs.gain>0?exact::exponential(Q+witness.arcs.gain,Q+100000LL*(n-1),
          -Z(witness.bill)*500000-Z(capB)*witness.arcs.risk,Z(capB)*500000).lo:0;
        Model m;m.build();double tc=sec();
        I64 LB=fixedBill+m.initialRemaining;
        RegretArcModel r(m);double tr=sec();
        SymmetricRegretArcModel s(r);double ts=sec();
        I64 R=0,S=0;int prev=n;
        for(int k=0;k<=n;k++){
            int j=k==n?n:p[k];
            if(r.cost(prev,j)>=routing::INF||s.cost(prev,j)>=routing::INF)throw logic_error("witness edge excluded");
            R+=r.cost(prev,j);S+=s.cost(prev,j);prev=j;
        }
        if(R>2*(witness.bill-LB)||S>4*(witness.bill-LB))throw logic_error("witness overcharge");
        I64 ub0=exact::Perfect,ub1=exact::Perfect,ub2=exact::Perfect,mu0=0,mu1=0,mu2=0;
        int count=0;
        for(I64 mu:{1000000LL,2000000LL,5000000LL,14000000LL,50000000LL}){
            try{
                Match A(n+1),B(n+1),D(n+1);
                for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(r.cost(i,j)<routing::INF){
                    I64 g=upward(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk;
                    A.w[i][j]=g;
                    B.w[i][j]=g-downward(Z(T/M)*mu*r.cost(i,j),2*capB);
                    if(s.cost(i,j)<routing::INF)
                        D.w[i][j]=g-downward(Z(T/M)*mu*s.cost(i,j),4*capB);
                }
                A.solve();B.solve();D.solve();
                I64 cn=(T/M)*(mu-M)-downward(Z(T/M)*mu*LB,capB);
                I64 a=exact::ub(H,cn+A.score),b=exact::ub(H,cn+B.score),d=exact::ub(H,cn+D.score);
                if(min({a,b,d})<trueLo||b>a||d>a)throw logic_error("unsafe bound under witness");
                if(a<ub0)ub0=a,mu0=mu;
                if(b<ub1)ub1=b,mu1=mu;
                if(d<ub2)ub2=d,mu2=mu;
                count++;
            }catch(const overflow_error&){continue;}
        }
        if(!count)throw runtime_error("all multiplier weights rejected");
        cout<<setprecision(16)<<n<<","<<m.chains.size()<<","<<LB<<","<<witness.bill<<","<<trueLo/(double)T
          <<","<<ub0/(double)T<<","<<ub1/(double)T<<","<<ub2/(double)T<<","<<mu0<<","<<mu1<<","<<mu2
          <<","<<R<<","<<S<<","<<tc<<","<<tr-tc<<","<<ts-tr<<","<<sec()-ts<<","<<sec()<<","<<count<<"\n";
    }catch(const exception&e){cerr<<"No certificate: "<<e.what()<<"\n";return 2;}
}
