// Single-process research driver: main uses the original exact parser once.
// V10 state loaded by explicit typed copy; no process spawning or temp files.
namespace warm_single {
using S=vector<int>;
using Z=astra_pareto::I;
struct Candidate{S p; routing::Sol v;Z lo=-1,hi=-1;};
Candidate champion;
bool take(const S&p,bool proof=false){
 auto v=routing::eval(p);
 if(v.bill>routing::capB)return false;
 auto e=astra_pareto::exp_interval(v.bill,v.arcs.risk,routing::capB);
 long long x=routing::Q+v.arcs.gain;
 Candidate w{p,v,Z(x)*e.lo,Z(x)*e.hi};
 if(champion.lo<0||w.lo>champion.hi||(proof&&w.hi>=champion.lo)){champion=move(w);return true;}
 return false;
}
bool sparse_pass(double goal,bool warmOnly=false){
 using namespace astra_chain;
 stopAt=goal;mode=1;resourceVariant="full";
 interrupted=memory=false;rootHi=0;otherHi=-1;live=0;
 vector<Trace>{{0,0}}.swap(trace);
 resourceGraph=SparseResource{};
 if(champion.lo>=0)offer(champion.p);
 if(!warmOnly)warm();
 bool graph=!unsupported&&resourceGraph.build(min(goal-.025,sec()+max(.015,(goal-sec())*.65)));
 sparseUsed=graph;
 bool proof=false;
 if(graph&&resourceGraph.feasible){
  resourceGraph.train(min(goal-.018,sec()+max(.015,(goal-sec())*.35)));
  if(sec()<goal)resourceGraph.search();
  else interrupted=true;
  proof=!interrupted&&have&&otherHi<=bestLo;
 }
 if(have){
   Sol v=eval(best);
   if(v.bill<=capB){
     auto e=interval(Q+v.arcs.gain,v.bill,v.arcs.risk);
     if(proof&&champion.lo>=0&&e.second<champion.lo)proof=false;
     take(best,proof);
   }else proof=false;
 }
 if(proof)cerr<<"single exact validated progress="<<resourceGraph.size()<<" states="<<resourceGraph.totalStates<<"\n";
 // Release all graph and trace heap before possible mature V10 stage.
 resourceGraph=SparseResource{};
 vector<Trace>{{0,0}}.swap(trace);
 return proof;
}
void mature(double budget,uint64_t seed){
 using namespace warm_v10r;
 n=routing::n;Q=routing::Q;aB=routing::capB;bd=routing::fixedBill;br=1./aB;
 be=routing::flat;bh=routing::freeRun;cY=routing::topo;
 for(int i=0;i<n;++i){
  Lo[i]=routing::Lo[i];Hi[i]=routing::Hi[i];zu[i]={routing::job[i].tok,routing::job[i].fee};
  ye[i]=routing::pre[i];cd[i]=routing::post[i];cf[i]=routing::preds[i];cP[i]=routing::succs[i];
  for(int j=0;j<n;++j){
   zF[i][j]={routing::arc[i][j].gain,routing::arc[i][j].risk};
   yb[i][j]=(zF[i][j].bj<<13)+zF[i][j].ct;
  }
 }
 if(champion.lo>=0)bs(champion.p);
 YL=Zi::now();bA=budget;cM=seed?seed:15076213;
 search();
 if(!za&&!YW()&&au.aw<=aB&&yy()<bA-.035)chase(bA-.028,be?.188:bh?.081:.089);
 if(!zE.empty())take(zE);
}
void rolling(double goal){
 using namespace astra_rolling;
 constexpr auto M=astra_rolling::M;
 deadline=goal;
 if(champion.lo>=0)offer(champion.p);
 warm();cover();
 if(k==1)offer(chains[0]);
 else if(k>=2&&k<=K&&makeGeometry()){
  geometry=true;Seq p;L H=max<L>(1,best.empty()?Q+85000LL*(n-1):bestX);
  if(solve(H,M,p)){
   if(lastScalarBill>capB||best.empty()){
    L lo=M,hi=2*M;
    if(best.empty())solve(1,0,p,true);
    bool haveHi=false;
    for(;hi<=512*M&&sec()<deadline-.03;lo=hi,hi*=2){
     if(!solve(H,hi,p))break;
     if(lastScalarBill<=capB){haveHi=true;break;}
    }
    if(haveHi)for(int i=0;i<7&&sec()<deadline-.03;++i){
     L mid=(lo+hi)/2;if(mid==lo||mid==hi||!solve(H,mid,p))break;
     if(lastScalarBill<=capB)hi=mid;else lo=mid;
    }
   }else for(int i=0;i<4&&sec()<deadline-.03;++i){
    L a=max<L>(1,bestX);if(a==H)break;H=a;long double before=bestVal;
    if(!solve(H,M,p)||bestVal<=before)break;
   }
  }
 }
 if(!best.empty())take(best);
}
int solve(int argc,char**argv){
 routing::AstraTextReader input;
 if(!input.load()||!input.finish())return 2;
 if(routing::n==1&&routing::Q==0)routing::Q=1;
 double limit=argc>1?min(4.05,atof(argv[1])):4.05;
 uint64_t seed=argc>2?strtoull(argv[2],nullptr,10):15076213;
 astra_chain::cover();
 int width=astra_chain::k;bool proof=false,sparse=false;
 if(width<=16&&routing::sec()<.3){
  // Record graph readiness even after sparse_pass releases its heap.
  double t=min(.52,limit*.25);
  proof=sparse_pass(t);
  sparse=astra_chain::sparseUsed;
 }
 string mode=proof?"exact":"mature";
 if(!proof){
  double reserve=0;
  if(champion.lo>=0&&sparse)reserve=.72;
  else if(champion.lo>=0&&width>=2&&width<=4)reserve=.94;
  double rest=limit-routing::sec()-reserve-.08;
  if(rest>.12)mature(rest,seed);
#if defined(__GLIBC__)
  malloc_trim(0);
#endif
  double after=limit-routing::sec()-.035;
  if(after>.12&&sparse){
   proof=sparse_pass(limit-.04,true);mode=proof?"exact":"sparse-warm";
  }else if(after>.12&&width>=2&&width<=4){
   rolling(limit-.04);mode="rolling-warm";
  }
 }
 // Only original feasible complete route may leave the program.
 if(champion.lo<0)return 3;
 for(int i=0;i<routing::n;++i)cout<<champion.p[i]+1<<(i+1==routing::n?'\n':' ');
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 long long den=routing::Q+100000LL*(routing::n-1);
 long double raw=100.L*(routing::Q+champion.v.arcs.gain)/den*expl(-(long double)champion.v.bill/routing::capB-(long double)champion.v.arcs.risk/500000.);
 cerr<<setprecision(14)<<"{\"proof\":\""<<(proof?"GLOBAL_OPTIMUM":"INCUMBENT")<<"\",\"global_exact\":"<<(proof?"true":"false")
   <<",\"width\":"<<width<<",\"mode\":\""<<mode<<"\",\"score\":"<<raw<<",\"wall\":"<<routing::sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<"}\n";
 return 0;
}
}
int main(int argc,char**argv){try{return warm_single::solve(argc,argv);}catch(const exception&e){cerr<<e.what()<<"\n";return 4;}}
