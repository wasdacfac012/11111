// Independent experiment: cycle-cover contraction and weighted block scheduling.
// Depends on the user's original AstraJoint.cpp, not on main_908.cpp.
// g++ -O3 -std=c++17 -march=native AstraBlocks.cpp -o AstraBlocks
#define main astra_joint_bound_main
#include "../old/AstraJoint.cpp"
#undef main
namespace blocks {
using namespace routing;
using BS = bitset<Max>;
const double neg=-1e100;
double stopAt=3.75;
mt19937_64 rng(2026122101ULL);
double rnd(){return (rng()>>11)*0x1.0p-53;}
Seq best; double bestScore=-1;
int totalValid=0,totalTrial=0,bestBlockCount=0;
double score(Sol x){
  if(x.bill>capB)return -1;
  double denom=Q+100000LL*(n-1);
  return denom?100.*(Q+x.arcs.gain)/denom*exp(-double(x.bill)/capB-double(x.arcs.risk)/500000.):0;
}
void offer(Seq path,int bc){
  ++totalTrial;
  const Sol s=eval(path);
  double v=score(s);
  if(v>=0){++totalValid;if(v>bestScore){best=move(path);bestScore=v;bestBlockCount=bc;}}
}
struct Block{
 Seq p;
 BS pre,suc;
 L o=0,price=0,bill=0;
 int g=0,r=0,l=0,h=0;
 int len()const{return int(p.size());}
 bool on()const{return !p.empty();}
};
struct Pack{
 vector<Block>b;
 vector<int> belong;
 int m;
 Pack(bool close){
   b.resize(n);belong.resize(n);m=n;
   for(int i=0;i<n;i++){
     auto& z=b[i];z.p={i};z.o=job[i].tok;z.price=job[i].fee;z.l=Lo[i];z.h=Hi[i];
     z.pre=close?graph.prec[i]:preds[i];z.suc=close?graph.succ[i]:succs[i];belong[i]=i;
   }
 }
 int sumLen(const BS& s)const{
   int x=0;
   for(size_t i=s._Find_first();i<(size_t)n;i=s._Find_next(i))x+=b[i].len();
   return x;
 }
 bool mergeArc(int from,int to,int maxLen){
   int a=belong[from],d=belong[to];if(a==d)return false;
   auto&A=b[a];auto&B=b[d];
   if(A.p.back()!=from||B.p.front()!=to||A.len()+B.len()>maxLen)return false;
   BS pre=A.pre|B.pre,suc=A.suc|B.suc;
   pre.reset(a);pre.reset(d);suc.reset(a);suc.reset(d);
   if(A.pre[d]||(pre&suc).any())return false;
   int len=A.len()+B.len(),lo=max({A.l,B.l-A.len(),sumLen(pre)}),hi=min({A.h,B.h-A.len(),n-len-sumLen(suc)});
   if(lo>hi)return false;
   // New reachability consists of old reachability and pre->merged->suc.
   for(size_t x=pre._Find_first();x<(size_t)n;x=pre._Find_next(x)){b[x].suc|=suc;b[x].suc.set(a);}
   for(size_t y=suc._Find_first();y<(size_t)n;y=suc._Find_next(y)){b[y].pre|=pre;b[y].pre.set(a);}
   for(int j=0;j<n;j++)if(b[j].on()){b[j].pre.reset(d);b[j].suc.reset(d);}
   A.pre=pre;A.suc=suc;A.l=lo;A.h=hi;
   A.bill+=B.bill+A.o*B.price;A.o+=B.o;A.price+=B.price;
   A.g+=B.g+arc[from][to].gain;A.r+=B.r+arc[from][to].risk;
   for(int x:B.p)belong[x]=a;
   A.p.insert(A.p.end(),B.p.begin(),B.p.end());
   B.p.clear();--m;
   return true;
 }
 // Tighten start windows using the contracted DAG. Failure means this
 // particular set of forced contiguous arcs is infeasible.
 bool propagate(){
  vector<int> deg(n);Seq order;
  for(int i=0;i<n;i++)if(b[i].on()){
    deg[i]=b[i].pre.count();
    if(!deg[i])order.push_back(i);
    b[i].l=max(b[i].l,sumLen(b[i].pre));b[i].h=min(b[i].h,n-b[i].len()-sumLen(b[i].suc));
  }
  for(int k=0;k<(int)order.size();k++){
    int i=order[k];
    if(b[i].l>b[i].h)return false;
    for(size_t j=b[i].suc._Find_first();j<(size_t)n;j=b[i].suc._Find_next(j)){
      b[j].l=max(b[j].l,b[i].l+b[i].len());
      if(!--deg[j])order.push_back(j);
    }
  }
  if(int(order.size())!=m)return false;
  for(auto it=order.rbegin();it!=order.rend();it++){
    int i=*it;
    for(size_t j=b[i].pre._Find_first();j<(size_t)n;j=b[i].pre._Find_next(j))b[j].h=min(b[j].h,b[i].h-b[j].len());
    if(b[i].l>b[i].h)return false;
  }
  return true;
 }
};
struct Compact{
 int m;
 vector<Block> a;
 vector< vector<L> > excess;
 vector<int> orig;
 vector< vector<int> > suc;
 L base;
 vector<L> extra0;
 vector<int> due0,deg0;
 vector<double> rat;
 Compact(const Pack&p):m(p.m),excess(m,vector<L>(m)),suc(m),extra0(m),due0(n),deg0(m),rat(m){
   for(int i=0;i<n;i++)if(p.b[i].on()){orig.push_back(i);a.push_back(p.b[i]);}
   base=fixedBill;
   for(int i=0;i<m;i++){
    auto &A=a[i];base+=A.bill;due0[A.h+A.len()-1]+=A.len();
    rat[i]=double(A.o)/A.price;
    for(int j=i+1;j<m;j++){
      auto &B=a[j];
      L x=A.o*B.price,y=B.o*A.price;
      L z=A.suc[orig[j]]?x:B.suc[orig[i]]?y:min(x,y);
      base+=z;excess[i][j]=x-z;excess[j][i]=y-z;
      extra0[i]+=x-z;extra0[j]+=y-z;
    }
    for(int j=0;j<m;j++)if(A.suc[orig[j]]){suc[i].push_back(j);deg0[j]++;}
   }
 }
 // This uses an exact monotone budget lower bound for the contracted model.
 // Ignoring release cuts for blocks of length>1 weakens the feasibility
 // test but never certifies an invalid output; candidate routes get rechecked.
 bool construct(double mu,double gainBias,double deadlineBias,double noise,double posBias,bool pureCost=false){
   if(base>capB)return false;
   auto extra=extra0;
   auto deg=deg0,due=due0; vector<char> live(m,1);
   Seq path;path.reserve(n);L lb=base;
   int time=0,prior=n,H=max(1,Q+85000*(n-1));
   vector<double> jitter(m);
   while(time<n){
     // deadline budget: available free slots before finishing deadlines.
     int cnt=0;
     int slack[Max],fSlack[Max];
     for(int d=time;d<n;d++){cnt+=due[d];slack[d]=d-time+1-cnt;if(slack[d]<0)return false;fSlack[d]=d==time?(cnt?slack[d]:n+1):min(fSlack[d-1],cnt?slack[d]:n+1);}
     int pick=-1;double val=neg;
     for(int i=0;i<m;i++)if(live[i]&&!deg[i]){
        auto&A=a[i];
        if(time<A.l||time>A.h||lb+extra[i]>capB)continue;
        int d=A.h+A.len()-1;
        if(d>time&&fSlack[d-1]<A.len())continue;
        // Internal rewards/risks are constant over block schedules.
        // The boundary choice carries exact pair excess relative to a
        // feasible independent-direction relaxation, not just current bill.
        const auto edge=arc[prior][A.p.front()];
        double q=double(edge.gain)/H-double(edge.risk)/500000.;
        double ch=double(extra[i])/capB;
        double urg=double(n)/(A.h-time+1);
        double preference=posBias*abs(time-(A.l+A.h)*.5)/n;
        double x= pureCost?-ch-rat[i]*1e-10:gainBias*q-mu*ch+deadlineBias*urg*1e-5-preference*1e-3;
        if(noise)x+=noise*(rnd()-.5)/n;
        if(x>val){val=x;pick=i;}
     }
     if(pick<0)return false;
     const auto&A=a[pick];live[pick]=0;
     due[A.h+A.len()-1]-=A.len();
     lb+=extra[pick];
     path.insert(path.end(),A.p.begin(),A.p.end());
     time+=A.len();prior=A.p.back();
     for(int j:suc[pick])--deg[j];
     for(int j=0;j<m;j++)if(live[j])extra[j]-=excess[j][pick];
   }
   offer(move(path),m);return true;
 }
};
struct Candidate {int i,j;double weight;};
vector<Candidate> getArcs(Check&k){
 vector<Candidate> v;
 auto&A=k.arcs;auto&S=k.slot;
 for(int i=0;i<n;i++){
    int j=A.mate[i];if(j>=n)continue;
    L row=inf,col=inf;
    for(int h=0;h<=n;h++)if(h!=j&&A.w[i][h]!=-inf)row=min(row,-A.w[i][h]-A.u[i]-A.v[h]);
    for(int h=0;h<=n;h++)if(h!=i&&A.w[h][j]!=-inf)col=min(col,-A.w[h][j]-A.u[h]-A.v[j]);
    L rank=inf;
    for(int t=max(Lo[i],Lo[j]-1);t<=min(Hi[i],Hi[j]-1);t++){
       if(S.w[i][t]!=-inf&&S.w[j][t+1]!=-inf)rank=min(rank,-S.w[i][t]-S.u[i]-S.v[t]-S.w[j][t+1]-S.u[j]-S.v[t+1]);
    }
    if(rank==inf)continue;
    double w=double(min({row,col, L(1000000000)}))/T-.5*double(rank)/T;
    const auto e=arc[i][j];
    w+=.25*(double(e.gain)/max(1,c.H)-double(e.risk)/500000.);
    v.push_back({i,j,w});
 }
 return v;
}
void trials(const Pack&p,int reps){
 Compact s(p);
 for(int r=0;r<reps&&sec()<stopAt-.04;r++){
    double mu=r==0?1:r==1?8:r==2?0.2:exp((rnd()*2-1)*3);
    double db=r<3?.5:exp((rnd()*2-1)*3);
    double pos=r<3?0:.8*rnd();
    double noise=r<3?0:.30*rnd();
    s.construct(mu,1,db,noise,pos,r==1);
 }
}
int run(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 if(argc>1)stopAt=min(4.,atof(argv[1]));
 if(argc>2)rng.seed(strtoull(argv[2],nullptr,10));
 // Always try original unit tasks before constructing costly relaxations.
 // This portfolio is independent of the root assignment; record its score
 // separately as a diagnostic of actual added value.
 Pack single(false);
 if(!single.propagate())return 3;
 trials(single,22);
 double unitScore=bestScore;
 if(n==1||sec()>stopAt-.20){for(int x:best)cout<<x+1<<' ';cout<<'\n';return best.empty()?3:0;}
 int alpha=0;for(int i=0;i<n;i++)if(!job[i].tok)alpha=1;
 vector<Candidate> candidates;
 try{
   int H=Q+(best.empty()?85000*(n-1):eval(best).arcs.gain);
   if(H==0)H=1;
   c.build(alpha,0,1000000,H,n>=350?18:32);
   graph.build();
   Check head;head.verify({},0,false);
   candidates=getArcs(head);
   // The matched root arcs already constitute a cycle cover.
   // Price one sparse set of modes, then use a second arc/position pair.
   if(sec()<stopAt*.30&&n>=15){
      opt.build(7,head.arcs);opt.lbfgs(28,.004,min(stopAt*.46,sec()+.32));
      Check priced;priced.verify(opt.x,0,false);
      if(priced.top<=head.top){
        auto pr=getArcs(priced);
        candidates.insert(candidates.end(),pr.begin(),pr.end());
      }
   }
 }catch(exception&e){cerr<<"assignment exception "<<e.what()<<'\n';}
 int packs=0,merged=0,feasiblePack=0;
 for(int trial=0;!candidates.empty()&&sec()<stopAt-.06;trial++){
   Pack p(true);
   int limit=trial%7==0?3:trial%7==1?5:trial%7==2?8:trial%7==3?14:trial%7==4?2:trial%7==5?4:6;
   double jitter=(trial<7?.00002:.003)/max(1,n)*300;
   auto a=candidates;
   for(auto&x:a)x.weight+=jitter*(rnd()-.5);
   sort(a.begin(),a.end(),[](auto&x,auto&y){return x.weight>y.weight;});
   for(auto&x:a){
      if(trial%5==0&&rnd()<.18)continue;
      p.mergeArc(x.i,x.j,limit);
   }
   ++packs;merged+=n-p.m;
   if(!p.propagate())continue;
   ++feasiblePack;int before=totalValid;
   trials(p,trial<7?12:6);
   // Splitting by reconstructing a partial subset of contractions deliberately
   // avoids attributing infeasible blocks to the original instance.
   if(totalValid==before&&trial<14&&sec()<stopAt-.08){
     Pack q(true);for(auto&x:a)if(rnd()<.45)q.mergeArc(x.i,x.j,min(4,limit));
     if(q.propagate())trials(q,8);
   }
 }
 while(sec()<stopAt-.04&&best.empty())trials(single,20);
 cerr<<setprecision(10)<<"unit="<<unitScore<<" best="<<bestScore<<" valid="<<totalValid<<"/"<<totalTrial
     <<" packs="<<packs<<" propagated="<<feasiblePack<<" merges="<<merged<<" winning_blocks="<<bestBlockCount<<" sec="<<sec()<<'\n';
 if(best.empty())return 3;
 for(int x:best)cout<<x+1<<' ';cout<<'\n';return 0;
}
}
#ifndef ASTRA_BLOCKS_NO_MAIN
int main(int argc,char**argv){try{return blocks::run(argc,argv);}catch(exception&e){cerr<<e.what()<<endl;return 2;}}
#endif
