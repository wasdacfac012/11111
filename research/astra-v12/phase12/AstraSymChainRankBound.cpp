// Same-instance witness anchored root-bound comparison diagnostic.
// g++ -O3 -std=c++17 -march=native AstraChainRankBound.cpp -o chain_rank_bound
// CLI: chain_rank_bound witness.out chain|mass [seconds=2.4] [mu=0(auto)]
#include "chain_sym_rank_joint.hpp"
int main(int argc,char**argv){
    using namespace astra_chainrank;
    AstraTextReader rd;if(!rd.load()||!rd.finish()||argc<3||n<2)return 2;
    Seq p(n);ifstream f(argv[1]);for(int&j:p){if(!(f>>j)||j<1||j>n)return 2;--j;}
    Sol s=eval(p);if(s.bill>capB||Q+s.arcs.gain<=0)return 3;
    double end=argc>3?atof(argv[3]):2.4;
    L mu=argc>4?atoll(argv[4]):0;
    if(!mu)mu=double(capB-s.bill)*invB<.025?8*M:M;
    double old=0,unpriced=0,priced=0,modelTime=0;
    int k=0;bool trained=false;
    if(string(argv[2])=="chain"){
        chainpair::Model cm;cm.build();k=cm.chains.size();
        if(k>32&&n>220)return 4;
        ChainRankJointModel m;
        if(!m.build(cm,p,mu,end,8,24))return 5;
        modelTime=sec();unpriced=m.ubScore(m.unpricedTop);priced=m.ubScore(m.rootTop);trained=m.trained;
        Match pure(n+1);
        for(int i=0;i<=n;++i)for(int j=0;j<=n;++j){
            I64 e=m.regret->cost(i,j);
            if(e<routing::INF)pure.w[i][j]=m.benefit(i,j)-m.costHalf(e);
        }
        pure.solve();old=m.ubScore(pure.score);
    }else if(string(argv[2])=="mass"){
        JointModel m;if(!m.build(p,mu,end,8))return 6;
        modelTime=sec();priced=m.ubScore(m.rootTop);trained=m.trained;
    }else return 7;
    cout<<setprecision(13)<<n<<","<<k<<","<<(Q+s.arcs.gain)<<","<<mu<<","<<score(s)<<","<<old<<","<<unpriced<<","<<priced<<","<<trained<<","<<modelTime<<","<<sec()<<"\n";
}
