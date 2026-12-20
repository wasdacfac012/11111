// V14 sparse-only anytime probe, derived by including unchanged V13 core.
// Full graph or no claim. Early incumbent/upper even when Pareto interrupted.
#include "warm_chain_core.hpp"

int main(int argc,char**argv) {
  using namespace astra_chain;
  try {
    stopAt=argc>1?atof(argv[1]):.45;mode=1;resourceVariant="full";
    AstraTextReader input;
    if(!input.load()||!input.finish())return 2;
    if(n==1&&Q==0)Q=1;
    if(argc>2&&string(argv[2])!="-") {
      ifstream f(argv[2]);Seq p(n);
      for(int&i:p){if(!(f>>i)||i<1||i>n)return 2;--i;}
      string extra;if(f>>extra)return 2;
      if(eval(p).bill>capB)return 2;
      offer(p);
    }
    warm();cover();
    double setupEnd=0;
    if(!unsupported&&resourceGraph.build(min(stopAt*.65,stopAt-.025))) {
      sparseUsed=true;setupEnd=sec();
      if(resourceGraph.feasible) {
        resourceGraph.train(min(stopAt-.015,sec()+max(.015,(stopAt-sec())*.35)));
        if(sec()<stopAt) resourceGraph.search();
        else {
          int at=resourceGraph.state(0,k);
          rootHi=resourceGraph.nonlinearUB(0,at,Q,fixedBill,0,resourceGraph.tangent(0,at,Q,fixedBill,0));
          interrupted=true;
        }
      } else rootHi=0;
    } else {
      interrupted=true;
      rootHi=I(Q+100000LL*(n-1))*astra_pareto::P;
    }
    const bool complete=sparseUsed&&!interrupted&&!unsupported;
    const bool exact=complete&&have&&otherHi<=bestLo;
    I upper=complete?max(bestHi,otherHi):max({bestHi,otherHi,rootHi});
    if(have){for(int j:best)cout<<j+1<<" ";cout<<"\n";}
    cerr<<setprecision(14)<<"{\"proof\":\""<<(exact?"GLOBAL_OPTIMUM":complete?"COMPLETE_NUMERIC_INTERVAL":sparseUsed?"FRONTIER_CAP":"GRAPH_CAP")
        <<"\",\"global_exact\":"<<(exact?"true":"false")
        <<",\"graph_ready\":"<<(sparseUsed?"true":"false")
        <<",\"n\":"<<n<<",\"chains\":"<<k<<",\"nodes\":"<<resourceGraph.size()
        <<",\"states\":"<<resourceGraph.totalStates<<",\"setup\":"<<setupEnd
        <<",\"score_lower\":"<<pts(bestLo)<<",\"score_upper\":"<<pts(upper)
        <<",\"raw_lo\":\""<<show(bestLo)<<"\",\"raw_upper\":\""<<show(upper)
        <<"\",\"scale\":"<<astra_pareto::P<<",\"normalizer\":"<<Q+100000LL*(n-1)
        <<",\"time\":"<<sec()<<",\"expanded_labels\":"<<expandedLabels<<",\"cuts\":"<<resourceGraph.cuts.size()<<"}\n";
    return have?0:3;
  }catch(const exception&e){cerr<<e.what()<<"\n";return 4;}
}
