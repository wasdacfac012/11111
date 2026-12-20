namespace warm_single {
bool sparse_pass(double goal,bool warmOnly=false){
 using namespace astra_chain;
 struct ReleaseGraph {
   ~ReleaseGraph(){astra_chain::resourceGraph=astra_chain::SparseResource{}; vector<astra_chain::Trace>().swap(astra_chain::trace);}
 } releaseGraph;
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
  if(!warmOnly)proof=price_stage(sec()+max(0.,(goal-sec())*.72));
  stopAt=goal;
  if(!proof){
  resourceGraph.train(min(goal-.018,sec()+max(.015,(goal-sec())*.35)));
  if(sec()<goal)resourceGraph.search();
  else interrupted=true;
  proof=!interrupted&&have&&otherHi<=bestLo;
  }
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
 return proof;
}
void general(double until,uint64_t seed,bool handoff){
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
 YL=Zi::now();bA=until-routing::sec();if(bA<=.04)return;cM=seed?seed:15076213;
 if(handoff&&champion.lo>=0)yj();else search();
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
}
