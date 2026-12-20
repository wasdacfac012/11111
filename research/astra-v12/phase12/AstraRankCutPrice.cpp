// Offline one-cut exact Lagrangian line-search diagnostic; not a routing solver.
#include "rank_primal_model.hpp"
#include "chain_pair_budget.hpp"
#include "rank_transition_cut.hpp"
#define main astra_rank_cut_diag_main
#include "AstraRankCutsDiag.cpp"
#undef main
using astra_inc::Assignment;
using astra_inc::Matrix;
template<class Model>void priceDiag(const Model&m,const string&label){
 auto x=rankcuts::permutationX(m.arcInit.mate),y=rankcuts::permutationY(m.slotInit.mate);
 auto stat=rankcuts::integralSegments(m.arcInit.mate,m.slotInit.mate);
 auto cut=rankcuts::separateSet(x,y,stat.s);
 for(int iter=0;iter<4;++iter){
  auto z=rankcuts::separateTime(x,y,cut.lambda);
  if(z.violation()<=cut.violation())break;
  cut=rankcuts::separateSet(x,y,z.s);
 }
 I64 original=m.arcInit.score+m.slotInit.score,best=original,bestMu=0,evals=0,bestViol=cut.violation();
 int bestSeg=stat.strongest;
 auto at=[&](I64 mu){
  auto A=make_shared<Matrix>(n+1),D=make_shared<Matrix>(n);
  for(int i=0;i<=n;++i)for(int j=0;j<=n;++j){
   L w=(*m.arcMatrix)(i,j);
   if(w!=astra_inc::FORBIDDEN&&i<n&&cut.s[i]&&(j==n||!cut.s[j]))w+=mu;
   (*A)(i,j)=w;
  }
  for(int i=0;i<n;++i)for(int t=0;t<n;++t){
   L w=(*m.slotMatrix)(i,t);
   int h=int(cut.lambda[t])-(t?int(cut.lambda[t-1]):0);
   if(w!=astra_inc::FORBIDDEN&&cut.s[i])w-=mu*h;
   (*D)(i,t)=w;
  }
  Assignment a,d;if(!a.solve(A)||!d.solve(D))throw runtime_error("repriced AP impossible");
  auto cx=rankcuts::permutationX(a.mate),cy=rankcuts::permutationY(d.mate);
  auto cc=rankcuts::evaluate(cx,cy,cut.s,cut.lambda);
  I64 top=a.score+d.score;
  ++evals;
  if(top<best){
   best=top;bestMu=mu;bestViol=cc.violation();
   bestSeg=rankcuts::integralSegments(a.mate,d.mate).strongest;
  }
  return cc.violation();
 };
 if(cut.violation()>0){
  I64 lo=0,hi=max<I64>(1,T/max(1,n)/32);
  // Exact AP at sampled multipliers; chosen active slope used to bracket.
  // Report best tested value, not certified exact continuous dual optimum.
  for(int step=0;step<6;++step){if(at(hi)<=0)break;lo=hi;hi*=2;}
  for(int step=0;step<7&&hi-lo>1;++step){I64 mid=(hi+lo)/2;if(at(mid)>0)lo=mid;else hi=mid;}
 }
 cout<<setprecision(13)<<label<<","<<n<<","<<cut.violation()<<","<<m.ubScore(original)<<","<<m.ubScore(best)<<","
 <<m.ubScore(original)-m.ubScore(best)<<","<<bestMu<<","<<bestViol<<","<<stat.strongest<<","<<bestSeg<<","<<evals<<","<<sec()<<"\n";
}
int main(int argc,char**argv){
 if(argc<3)return 2;
 try{
  AstraTextReader r;if(!r.load()||!r.finish())return 2;
  vector<int>w(n);ifstream in(argv[1]);for(int&i:w){in>>i;--i;}if(!in||eval(w).bill>capB)return 3;
  initPairCost();L mu=rootLower*100>=capB*97?8*M:rootLower*100>=capB*90?3*M:M;
  int mode=atoi(argv[2]);
  if(mode==0){JointModel m;if(!m.build(w,mu,1.5,8))return 4;priceDiag(m,"mass");}
  else if(mode==1){RankJointModel m;if(!m.build(w,mu,1.5,8))return 4;priceDiag(m,"rank");}
  else {RankJointModel m;if(!m.buildCombined(w,mu,1.85,8))return 4;priceDiag(m,"combined");}
 }catch(const exception&e){cerr<<e.what()<<"\n";return 5;}
}
