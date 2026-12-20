// Export conditioned upper-bound parameters for group_last_ap using original Joint prices.
#include "../phase12/rank_primal_model.hpp"
#include "group_budget_extrema.hpp"
using namespace routing;using namespace astra_primal;
int main(int argc,char**argv){if(argc!=3&&argc!=4)return 2;AstraTextReader r;if(!r.load()||!r.finish()||n<2)return 3;try{
 Seq w(n);ifstream wf(argv[1]);for(int&i:w){wf>>i;--i;}if(!wf||eval(w).bill>capB)return 4;Sol e=eval(w);if(Q+e.arcs.gain<=0)return 4;
 initPairCost();L mu=rootLower*100>=capB*97?8*M:rootLower*100>=capB*90?3*M:M;
 RankJointModel model;if(!model.buildCombined(w,mu,1.85,8))return 5;
 const auto &A=*model.arcMatrix,&D=*model.slotMatrix;const auto &ap=model.arcInit,&dp=model.slotInit;L top=ap.score+dp.score;
 vector<L>RA(A.w.size()),RD(D.w.size());for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)RA[i*(n+1)+j]=A(i,j)==astra_inc::FORBIDDEN?astra_inc::FORBIDDEN:ap.u[i]+ap.v[j]-A(i,j);
 for(int i=0;i<n;i++)for(int t=0;t<n;t++)RD[i*n+t]=D(i,t)==astra_inc::FORBIDDEN?astra_inc::FORBIDDEN:dp.u[i]+dp.v[t]-D(i,t);
 vector<int>prefix(n+1);for(int t=0;t<n;t++)prefix[t+1]=prefix[t]+c.O[w[t]];
 vector<L>extra(n+1),bridge((n+1)*n,0); // Fixed suffix modes and incoming bridge end-specific slack.
 for(int t=n-1;t>=0;t--){int i=w[t],j=t+1<n?w[t+1]:n;L x=model.arcActual(i,j,prefix[t],t),y=model.slotActual(i,t,prefix[t]);
  if(x==astra_inc::FORBIDDEN||y==astra_inc::FORBIDDEN||x>A(i,j)||y>D(i,t))throw logic_error("invalid fixed suffix mode");
  extra[t]=extra[t+1]+A(i,j)-x+D(i,t)-y;
 }
 for(int t=1;t<=n;t++){int j=t<n?w[t]:n;for(int s=0;s<t;s++){int i=w[s];if(A(i,j)==astra_inc::FORBIDDEN)continue;L x=model.arcActual(i,j,prefix[t]-c.O[i],t-1);
   if(x!=astra_inc::FORBIDDEN&&x<=A(i,j))bridge[t*n+i]=A(i,j)-x; // if not a verified mode, use original upper weight; no unsafe deletion
 }}
 L threshold=downward(Z(T)*e.arcs.gain,model.H)-T/500000*e.arcs.risk-upward(Z(T)*e.bill,capB)-model.constant;
 L cutoff=top-threshold;
 auto save=[&](const char*path){ofstream out(path,ios::binary);int32_t nn=n;out.write((char*)&nn,4);out.write((char*)RA.data(),8*RA.size());out.write((char*)RD.data(),8*RD.size());for(int32_t i:w)out.write((char*)&i,4);out.write((char*)&cutoff,8);out.write((char*)extra.data(),8*extra.size());out.write((char*)bridge.data(),8*bridge.size());return bool(out);};
 if(argc==4&&!save(argv[3]))return 6; // identical-root unstrengthened snapshot
 // Conditional exact rank-one bill extrema under the unrestricted-prefix relaxation.
 vector<L>o(n),p(n);for(int i=0;i<n;i++){o[i]=job[i].tok;p[i]=job[i].fee;}
 auto ranges=group_budget::build(w,o,p,fixedBill);long long impossible=0,positive=0;L maxCredit=0;
 for(int t=1;t<=n;t++)for(int s=0;s<t;s++){int i=w[s];auto q=group_budget::cut(ranges.at(t,i),capB,model.mu,T,M);
  if(q.infeasible){bridge[t*n+i]=1LL<<60;impossible++;}else if(q.extra){bridge[t*n+i]+=q.extra;positive++;maxCredit=max(maxCredit,q.extra);}}
 if(!save(argv[2]))return 6;
 cout<<"n "<<n<<" top "<<top<<" constant "<<model.constant<<" cutoff "<<cutoff<<" suffix_extra "<<extra[0]<<" witness_score "<<setprecision(14)<<score(e)<<" root_ub "<<model.ubScore(top)<<" time "<<sec()<<" budget_impossible "<<impossible<<" positive_credit "<<positive<<" max_credit "<<maxCredit<<" mu "<<model.mu<<"\n";
 return 0;
 }catch(exception&e){cerr<<e.what()<<endl;return 7;}}
