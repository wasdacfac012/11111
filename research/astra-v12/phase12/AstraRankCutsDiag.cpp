// Offline rank-cut certificate diagnostic, not a routing solver.
#include "rank_primal_model.hpp"
#include "chain_pair_budget.hpp"
#include "rank_transition_cut.hpp"
using namespace astra_primal;
using namespace routing;
using RC=rankcuts::Cut;
template<class Model>void diag(const Model&m,const string&label){
 auto mate=m.arcInit.mate,pos=m.slotInit.mate;
 auto x=rankcuts::permutationX(mate),y=rankcuts::permutationY(pos);
 auto stats=rankcuts::integralSegments(mate,pos);
 auto c=rankcuts::separateSet(x,y,stats.s);I64 strongest=c.violation(),chainv=0;
 chainpair::Model cp;cp.build();
 for(const auto&chain:cp.chains){
   vector<unsigned char>s(n);for(int i:chain)s[i]=1;
   auto v=rankcuts::separateSet(x,y,s);
   chainv=max<I64>(chainv,v.violation());
   if(v.violation()>c.violation())c=move(v);
 }
 I64 cutflow=c.violation();
 for(int iter=0;iter<5;++iter){
  auto next=rankcuts::separateTime(x,y,c.lambda);
  if(next.violation()<=c.violation())break;
  c=rankcuts::separateSet(x,y,next.s);cutflow=max<I64>(cutflow,c.violation());
 }
 cout<<setprecision(12)<<label<<","<<n<<","<<m.ubScore(m.rootTop)<<","<<stats.cycles<<","
 <<stats.segments<<","<<stats.positive<<","<<stats.pairViolations<<","<<strongest<<","
 <<chainv<<","<<cutflow<<","<<stats.dummyStarts<<","<<stats.dummyEnds<<","<<cp.chains.size()<<","
 <<count(c.s.begin(),c.s.end(),1)<<","<<c.rhs<<","<<c.lhs<<","<<sec()<<"\n";
}
int main(int argc,char**argv){
 if(argc<3)return 2;
 try{
  AstraTextReader r;if(!r.load()||!r.finish())return 2;
  vector<int>w(n);ifstream in(argv[1]);for(int&i:w){in>>i;--i;}if(!in||eval(w).bill>capB)return 3;
  initPairCost();L mu=rootLower*100>=capB*97?8*M:rootLower*100>=capB*90?3*M:M;
  int mode=atoi(argv[2]);
  if(mode==0){JointModel m;if(!m.build(w,mu,1.5,8))return 4;diag(m,"mass");}
  else if(mode==1){RankJointModel m;if(!m.build(w,mu,1.5,8))return 4;diag(m,"rank");}
  else {RankJointModel m;if(!m.buildCombined(w,mu,1.85,8))return 4;diag(m,"combined");}
 }catch(const exception&e){cerr<<e.what()<<"\n";return 5;}
}
