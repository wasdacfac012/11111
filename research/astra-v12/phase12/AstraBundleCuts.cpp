// Bundle direction of structurally violated assignment inequalities.
// Build: g++ -O3 -std=c++17 -march=native AstraBundleCuts.cpp -o AstraBundleCuts
#define ASTRA_CONFLICT_NO_MAIN
#include "AstraConflict.cpp"
#undef ASTRA_CONFLICT_NO_MAIN
namespace bundle {
using namespace routing;
using namespace blocks;
using namespace cuts;
using namespace conflict;
struct Direction{
 vector<vector<int>> d;
 L rhs=0;int cuts=0,pairN=0,dagN=0,hallN=0,pathN=0,cycleN=0;
 Direction():d(n+1,vector<int>(n+1)){}
 void add(const vector<Lock>&v,const Seq&support){
   if(support.empty())return;rhs+=support.size()-1;cuts++;
   for(int k:support)d[v[k].i][v[k].j]++;
 }
 void addCycle(const Seq&s){
   rhs+=s.size()-1;cuts++;cycleN++;
   for(int i:s)for(int j:s)d[i][j]++;
 }
 L count(const Match&M)const{
    L c=0;for(int i=0;i<=n;i++)c+=d[i][M.mate[i]];return c;
 }
};
Direction direction(Check &c){
 Direction D;auto ins=inspect(c.arcs);for(auto&s:ins.cycles)D.addCycle(s);
 auto v=locks(c);auto pairs=pairCuts(v);
 for(auto&p:pairs){D.add(v,{p.a,p.b});D.pairN++;}
 // Include a sequence of independent conflict certificates extracted by
 // hypothetical edge deletions; each support is a subset of the ORIGINAL
 // selected assignment, hence every certificate violates by one at root.
 int k=v.size();vector<char>on(k,1);vector<double>jitter(k,1);
 vector<vector<int>> adj(k);vector<int>deg(k);
 for(auto&p:pairs){adj[p.a].push_back(p.b);adj[p.b].push_back(p.a);deg[p.a]++;deg[p.b]++;}
 // Remove most conflicting edges only in this auxiliary proof extractor.
 for(;;){
    int a=-1;double z=1e100;for(int i=0;i<k;i++)if(on[i]&&deg[i]){double q=v[i].value/deg[i];if(q<z)z=q,a=i;}
    if(a<0)break;on[a]=0;for(int i:adj[a])if(on[i])deg[i]--;
 }
 removeSubcycles(v,on,jitter);
 for(int t=0;t<min(k,80)&&sec()<stopAt-.18;t++){
    Partition p(v,on);Seq co=p.badPath();
    if(!co.empty())D.pathN++;
    else {co=p.badDag();if(!co.empty())D.dagN++;else{co=p.badHall();if(!co.empty())D.hallN++;}}
    if(co.empty())break;
    D.add(v,co);on[weak(co,v,jitter)]=0;
 }
 return D;
}
struct Line{
 L lambda=0,intercept=0,slope=0,value=0;
};
Line applyOracle(const Match &base,const Direction&D,L lambda,Match&res,int&loose){
 res=base;for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(D.d[i][j]&&res.w[i][j]!=-inf)res.w[i][j]-=lambda*D.d[i][j];
 loose+=repair(res);
 L c=D.count(res);
 return {lambda,res.score+lambda*c,D.rhs-c,res.score+lambda*D.rhs};
}
// For a fixed nonnegative direction, the upper-bound objective is a
// convex piecewise-linear function of lambda. Each matching is a global
// supporting line with exact slope rhs - number of selected cut terms.
// Bracket opposite slopes; use their supporting-line intersection to
// locate the next point. A zero-slope active line certifies minimum
// in the continuous 1D problem. Only improving tested integer points
// are accepted; finite search does not promise a global coordinate min.
L minimize(Match&M,const Direction&D,L &constant,int&oracles,int&loose,int&zero,double end){
 if(D.cuts==0)return 0;
 Line lo{0,M.score,D.rhs-D.count(M),M.score},hi;
 if(lo.slope>=0)return 0; // all generated cuts should be violated
 unique_ptr<Match>best;L bestV=M.score,bestL=0;
 L t=max<L>(1,T/max(10000,n*1000));
 bool upper=false;
 for(int j=0;j<16&&sec()<end;j++){
   Match res(n+1);
   Line e=applyOracle(M,D,t,res,loose);oracles++;
   if(e.value<=bestV){bestV=e.value;bestL=t;best=make_unique<Match>(move(res));}
   if(!e.slope){zero++;break;}
   if(e.slope>0){hi=e;upper=true;break;}
   lo=e;t*=2;
 }
 for(int j=0;upper&&j<12&&sec()<end&&hi.lambda-lo.lambda>1;j++){
   L den=hi.slope-lo.slope;
   L x=(lo.intercept-hi.intercept)/den;
   x=max(lo.lambda+1,min(hi.lambda-1,x));
   Match res(n+1);Line e=applyOracle(M,D,x,res,loose);oracles++;
   if(e.value<=bestV){bestV=e.value;bestL=x;best=make_unique<Match>(move(res));}
   if(!e.slope){zero++;break;}
   if(e.slope>0)hi=e;else lo=e;
 }
 if(best){M=move(*best);constant+=bestL*D.rhs;}
 return bestL;
}
int run(int argc,char**argv){
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 stopAt=argc>1?min(4.,atof(argv[1])):2.;
 int mode=argc>2?atoi(argv[2]):1;
 if(argc>3)rng.seed(strtoull(argv[3],nullptr,10));
 Pack simple(false);if(!simple.propagate())return 3;trials(simple,18);double unit=bestScore;
 if(n<2){for(int x:best)cout<<x+1<<' ';cout<<'\n';return best.empty()?3:0;}
 int alpha=0;for(int i=0;i<n;i++)if(!job[i].tok)alpha=1;
 int H=max(1,Q+(best.empty()?85000*(n-1):eval(best).arcs.gain));
 c.build(alpha,0,M,H,n>=350?18:32);graph.build();
 Check k;k.verify({},0,false);
 if(sec()<stopAt*.30&&n>=15){opt.build(7,k.arcs);opt.lbfgs(24,.005,min(stopAt*.40,sec()+.22));Check q;q.verify(opt.x,0,false);if(q.top<k.top)k=move(q);}
 auto base=getArcs(k);patch(base,12);double rootScore=bestScore;
 auto z=inspect(k.arcs);int initCycles=z.realCycles, minCycles=z.realCycles;
 int initPair=pairCuts(locks(k)).size(),minPair=initPair;
 int initPath=paths(z,n).size(),minPath=initPath;
 L root=k.top,co=0,bestV=root,fixed=-downward(Z(T/M)*M*c.C,capB);
 double rootTime=sec();
 int rep=0,oracle=0,loose=0,zeros=0,accepted=0;
 long long pairN=0,dagN=0,hallN=0,pathN=0,cycleN=0;
 for(;sec()<stopAt-.07;rep++){
   if(!mode){patch(base,6);continue;}
   if(rep>90)break;
   Direction D=direction(k);if(!D.cuts)break;
   pairN+=D.pairN;dagN+=D.dagN;hallN+=D.hallN;pathN+=D.pathN;cycleN+=D.cycleN;
   L lam=minimize(k.arcs,D,co,oracle,loose,zeros,stopAt-.10);
   if(!lam)break;accepted++;
   bestV=min(bestV,k.arcs.score+k.slot.score+co);
   auto s=inspect(k.arcs);minCycles=min(minCycles,s.realCycles);
   minPair=min<int>(minPair,pairCuts(locks(k)).size());minPath=min<int>(minPath,paths(s,n).size());
   if(s.realCycles==0)offer(s.route,n);
   patch(getArcs(k),5);
   if(rep%3==2&&sec()<stopAt-.16){auto v=locks(k);auto pp=pairCuts(v);Pack p(true);if(repairPack(v,pp,p,rep))trials(p,6);}
 }
 if(mode)while(sec()<stopAt-.08)patch(getArcs(k),6);
 cerr<<setprecision(12)<<"mode="<<mode<<" unit="<<unit<<" root_primal="<<rootScore<<" best_primal="<<bestScore
  <<" cycles_start="<<initCycles<<" cycles_min="<<minCycles<<" conflicts_pair_start="<<initPair<<" conflicts_pair_min="<<minPair
  <<" conflicts_path_start="<<initPath<<" conflicts_path_min="<<minPath
  <<" root_bound="<<exact::show(exact::ub(H,root+fixed))<<" best_bound="<<exact::show(exact::ub(H,bestV+fixed))
  <<" bundles="<<rep<<" accepted="<<accepted<<" oracles="<<oracle<<" zero_slope="<<zeros<<" avg_loose="<<(oracle?1.*loose/oracle:0.)
  <<" pair_cuts="<<pairN<<" dag_cuts="<<dagN<<" hall_cuts="<<hallN<<" path_cuts="<<pathN<<" cycle_cuts="<<cycleN
  <<" root_time="<<rootTime<<" sec="<<sec()<<" valid="<<totalValid<<"/"<<totalTrial<<'\n';
 if(best.empty())return 3;for(int x:best)cout<<x+1<<' ';cout<<'\n';return 0;
}
}
#ifndef ASTRA_BUNDLE_NO_MAIN
int main(int argc,char**argv){try{return bundle::run(argc,argv);}catch(exception&e){cerr<<e.what()<<'\n';return 2;}}
#endif
