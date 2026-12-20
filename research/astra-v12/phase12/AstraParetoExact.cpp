// Astra V12 independent exact/anytime solver for n<=22.
// g++ -O3 -std=c++17 -march=native AstraParetoExact.cpp -o astra_pareto
// Usage ./astra_pareto [brute|pareto|affine|envelope] [internal_seconds=3.8]
//                     [max_live_labels=550000] [max_live_states=200000]
// The route is the only stdout output. JSON on stderr describes proof status.
// No external witness or saved path is read.
#define main astra_joint_old_main
#include "../old/AstraJoint.cpp"
#undef main
#include "pareto_envelope.hpp"
#include <sys/resource.h>
namespace pareto_solver {
using namespace routing;
using AP=astra_pareto::Label;
using SF=astra_pareto::Suffix;
using astra_pareto::I; using Mask=uint32_t;
constexpr int MAXN=22;
constexpr int64_t CI=1LL<<60;
constexpr int64_t UNKNOWN=-1;
using Route=array<uint8_t,MAXN>;
int mode=3; double stopAt=3.8,oracleStop=.5;
size_t maxLabels=550000,maxStates=200000;
Mask full;
Mask pm[MAXN],slot[MAXN],incoming[MAXN];
int64_t mn[MAXN][MAXN],mx[MAXN][MAXN];
vector<int> os;
vector<int64_t> memo;
uint64_t budgetStates=0,statesExpanded=0,labelsAdded=0,labelsExpanded=0,pairDeletes=0,
         affineDeletes=0,unionDeletes=0,upperDeletes=0,budgetDeletes=0,bruteComplete=0;
size_t liveLabels=0,peakLabels=0,peakStates=0;
bool oracleInterrupted=false,interrupted=false,memoryCapped=false;
#ifdef ASTRA_ANYTIME_ROLLOUT
uint64_t guidedNodes=0,guidedCompletions=0;
bool guidedStopped=false;
#endif
bool incumbent=false;
Route bestRoute{};
L bestX=0,bestC=0,bestR=0;
I bestLow=0,bestHigh=0,otherHigh=-1,rootHigh=0;
long double bestApprox=-1;
inline int pop(Mask m){return __builtin_popcount(m);}
inline int bit(Mask m){return __builtin_ctz(m);}
inline Mask candidates(Mask m){
  int t=pop(m);
  if(t==n)return 0;
  Mask a=slot[t]&~m,q=a;
  while(q){int j=bit(q);q&=q-1;if(pm[j]&~m)a&=~(1u<<j);}
  return a;
}
inline I exactJ(L C,L R){return I(C)*500000+I(capB)*R;}
inline pair<I,I> lineInterval(L X,L C,L R){
  auto a=astra_pareto::exp_interval(C,R,capB);
  return {I(X)*a.lo,I(X)*a.hi};
}
inline long double approx(L X,L C,L R){
  return (long double)X*expl(-(long double)C/capB-(long double)R/500000.);
}
void submit(const Route& p,L X,L C,L R){
   if(C>capB)return;
   auto [a,b]=lineInterval(X,C,R);
   long double z=approx(X,C,R);
   if(incumbent&&X==bestX&&exactJ(C,R)==exactJ(bestC,bestR))return;
   if(!incumbent||a>bestHigh||(b>=bestLow&&z>bestApprox)){
       if(incumbent)otherHigh=max(otherHigh,bestHigh);
       incumbent=true;bestLow=a;bestHigh=b;bestApprox=z;bestRoute=p;bestC=C;bestR=R;bestX=X;
   }else otherHigh=max(otherHigh,b);
}
void submitRoute(const Route& p){
    Seq seq(n);
    for(int i=0;i<n;++i)seq[i]=p[i];
    auto a=eval(seq);
    if(a.bill<=capB)submit(p,Q+a.arcs.gain,a.bill,a.arcs.risk);
}
// Exact budget-only suffix DP (independent of last). If interrupted, do not
// cache an unproven INF or finite result. Completed memo entries remain valid.
L minBill(Mask m){
 if(m==full)return 0;
 auto &old=memo[m];if(old!=UNKNOWN)return old;
 if((++budgetStates&2047)==0&&sec()>oracleStop){oracleInterrupted=true;return UNKNOWN;}
 if(oracleInterrupted)return UNKNOWN;
 L ans=CI;
 for(Mask q=candidates(m);q;q&=q-1){
    int j=bit(q);
    L b=minBill(m|1u<<j);
    if(b==UNKNOWN)return UNKNOWN;
    if(b<CI)ans=min(ans,L(os[m])*job[j].fee+b);
 }
 return old=ans;
}
void warm(){
 // A handful of deterministic legal-window greedy paths, scored normally.
 // Small exact solver need not spend much time on these.
 for(int scheme=0;scheme<5;++scheme){
   Route p{};Mask m=0;int last=n;
   for(int t=0;t<n;++t){
      Mask q=candidates(m);int pick=-1;long double val=-1e100L;
      int firstTight=n-1,cnt=0;
      for(int h=t;h<n;++h){
         for(int j=0;j<n;++j)if(!(m>>j&1)&&Hi[j]==h)++cnt;
         if(cnt>=h-t+1){firstTight=h;break;}
      }
      for(;q;q&=q-1){int j=bit(q);if(Hi[j]>firstTight)continue;
          long double smith=(long double)job[j].tok/job[j].fee;
          L damage=0;for(int k=0;k<n;++k)if(k!=j&&!(m>>k&1))damage+=job[j].tok*job[k].fee-mn[j][k];
          long double score=arc[last][j].gain/100000.L-arc[last][j].risk/1000.L*.07;
          long double s;
          if(scheme==0)s=-smith;
          else if(scheme==1)s=-damage;
          else if(scheme==2)s=score;
          else if(scheme==3)s=score-10.L*damage/capB;
          else s=score-100.L*damage/capB;
          if(pick<0||s>val){pick=j;val=s;}
      }
      if(pick<0)break;
      p[t]=pick;m|=1u<<pick;last=pick;
   }
   if(m==full)submitRoute(p);
 }
}
struct Bound { SF s; L riskLo=0; bool feasible=true; };
Bound stateBound(Mask m,int last){
 Bound b;
 Mask rem=full^m;
 L suffixFee=0;
 for(Mask q=rem;q;q&=q-1)suffixFee+=job[bit(q)].fee;
 b.s.min_cost=b.s.max_cost=L(os[m])*suffixFee;
 for(Mask q=rem;q;q&=q-1){
    int j=bit(q);L lo=100000,hi=0,rlo=1000;
    // all legal completion predecessors must be among remaining jobs or last.
    Mask pred=(rem&~(1u<<j))&incoming[j];
    if(last==n)lo=rlo=0; // virtual initial arc; no uniqueness penalty
    else if(incoming[j]>>last&1)lo=hi=arc[last][j].gain,rlo=arc[last][j].risk;
    if(pred==0&&last<n&&!(incoming[j]>>last&1)){b.feasible=false;return b;}
    for(;pred;pred&=pred-1){
       int i=bit(pred);
       lo=min(lo,L(arc[i][j].gain));hi=max(hi,L(arc[i][j].gain));rlo=min(rlo,L(arc[i][j].risk));
    }
    b.s.min_gain+=lo;b.s.max_gain+=hi;b.riskLo+=rlo;
    for(Mask p=q&(q-1);p;p&=p-1){
       int i=bit(p);b.s.min_cost+=mn[j][i];b.s.max_cost+=mx[j][i];
    }
 }
 if(mode&&memo[m]!=UNKNOWN){
    if(memo[m]>=CI)b.feasible=false;
    else b.s.min_cost=memo[m];
 }
 if(b.s.min_cost>b.s.max_cost)b.feasible=false;
 return b;
}
I labelUpper(const AP& a,const Bound& b){
    if(!b.feasible||I(a.cost)+b.s.min_cost>capB)return -1;
    return lineInterval(a.x+b.s.max_gain,a.cost+b.s.min_cost,a.risk+b.riskLo).second;
}
#ifdef ASTRA_ANYTIME_ROLLOUT
I rawUpper(L X,L C,L R,const Bound& b){
   if(!b.feasible||I(C)+b.s.min_cost>capB)return -1;
   return lineInterval(X+b.s.max_gain,C+b.s.min_cost,R+b.riskLo).second;
}
struct GChild{int j;L X,C,R;I ub;};
void guidedDFS(Mask m,int last,L X,L C,L R,Route& p,double deadline,I ub){
    if(guidedStopped)return;
    if((++guidedNodes&31)==0&&sec()>deadline){guidedStopped=true;return;}
    if(incumbent&&ub<=bestLow)return;
    if(m==full){++guidedCompletions;submit(p,X,C,R);return;}
    int t=pop(m);GChild ch[MAXN];int used=0;
    for(Mask q=candidates(m);q;q&=q-1){
       int j=bit(q);Mask nm=m|1u<<j;
       L x=X+arc[last][j].gain,c=C+L(os[m])*job[j].fee,r=R+arc[last][j].risk;
       if(c>capB)continue;
       auto b=stateBound(nm,j);
       I u=rawUpper(x,c,r,b);
       if(u<0||(incumbent&&u<=bestLow))continue;
       ch[used++]={j,x,c,r,u};
    }
    sort(ch,ch+used,[](auto&a,auto&b){return a.ub>b.ub;});
    for(int k=0;k<used&&!guidedStopped;++k){
       auto z=ch[k];p[t]=z.j;
       guidedDFS(m|1u<<z.j,z.j,z.X,z.C,z.R,p,deadline,z.ub);
    }
}
bool guidedPhase(double deadline){
    if(sec()>=deadline)return false;
    guidedStopped=false;Route p{};
    guidedDFS(0,n,Q,fixedBill,0,p,deadline,rootHigh);
    return !guidedStopped;
}
#endif
struct Stored{AP a;Route p;I ub;};
struct State{
    Bound b;
    vector<Stored> labels;
};
using Layer=unordered_map<uint64_t,State>;
bool unionCovers(const AP& a,const vector<Stored>&v,const SF& b,int skip=-1){
    vector<AP> tmp; tmp.reserve(v.size());
    for(int j=0;j<(int)v.size();++j)if(j!=skip)tmp.push_back(v[j].a);
    return astra_pareto::envelope(a,tmp,b,capB);
}
void insert(Layer& next,Mask m,int last,L X,L C,L R,const Route& p,size_t otherStates){
    if(C>capB){++budgetDeletes;return;}
    if(m==full){++bruteComplete;submit(p,X,C,R);return;}
    if(memo[m]!=UNKNOWN&& (memo[m]>=CI||I(C)+memo[m]>capB)){++budgetDeletes;return;}
    uint64_t key=(uint64_t(m)<<5)|last;
    auto it=next.find(key);
    if(it==next.end()){
       if(next.size()+otherStates>=maxStates){interrupted=memoryCapped=true;return;}
       auto b=stateBound(m,last);
       if(!b.feasible||I(C)+b.s.min_cost>capB){++budgetDeletes;return;}
       it=next.emplace(key,State{b,{}}).first;
       peakStates=max(peakStates,next.size()+otherStates);
    }
    auto& s=it->second;auto& z=s.labels;
    if(I(C)+s.b.s.min_cost>capB){++budgetDeletes;return;}
    AP a(X,C,R,capB);
    I ub=labelUpper(a,s.b);
    if(incumbent&&ub<=bestLow){++upperDeletes;return;}
    for(auto& l:z){
       if(astra_pareto::old_pareto(l.a,a,capB)){++pairDeletes;return;}
       if(mode>=2&&astra_pareto::pairwise(l.a,a,s.b.s,capB)){++affineDeletes;return;}
    }
    if(mode>=3&&z.size()>=2&&unionCovers(a,z,s.b.s)){++unionDeletes;return;}
    auto end=remove_if(z.begin(),z.end(),[&](const auto& l){
       if(astra_pareto::old_pareto(a,l.a,capB)){++pairDeletes;return true;}
       if(mode>=2&&astra_pareto::pairwise(a,l.a,s.b.s,capB)){++affineDeletes;return true;}
       return false;
    });
    liveLabels-=z.end()-end;z.erase(end,z.end());
    if(liveLabels>=maxLabels){interrupted=memoryCapped=true;return;}
    z.push_back({a,p,ub});++liveLabels;++labelsAdded;peakLabels=max(peakLabels,liveLabels);
    if(mode>=3&&z.size()>=3)for(int j=0;j<(int)z.size()-1;){
       if(unionCovers(z[j].a,z,s.b.s,j)){
          z.erase(z.begin()+j);--liveLabels;++unionDeletes;
       }else ++j;
    }
}
void layered(){
 Layer cur,next;Route p{};
 if(memo[0]!=UNKNOWN&&(memo[0]>=CI||I(fixedBill)+memo[0]>capB))return;
 for(Mask q=candidates(0);q&&!interrupted;q&=q-1){
    int j=bit(q);p[0]=j;
    insert(cur,1u<<j,j,Q,fixedBill,0,p,0);
 }
 uint64_t time_counter=0;
 for(int t=1;t<n&&!interrupted&&!cur.empty();++t){
    next.clear();
    for(auto& kv:cur){
       if(interrupted)break;
       ++statesExpanded;
       Mask m=kv.first>>5;int last=kv.first&31;
       Mask qs=candidates(m);
       for(auto& l:kv.second.labels){
          if((++time_counter&127)==0&&sec()>stopAt){interrupted=true;break;}
          ++labelsExpanded;
          if(incumbent&&l.ub<=bestLow){++upperDeletes;continue;}
          Route path=l.p;
          for(Mask q=qs;q;q&=q-1){
             int j=bit(q);path[t]=j;
             insert(next,m|(1u<<j),j,l.a.x+arc[last][j].gain,l.a.cost+L(os[m])*job[j].fee,
                    l.a.risk+arc[last][j].risk,path,cur.size());
             if(interrupted)break;
          }
          if(interrupted)break;
       }
    }
    if(interrupted)break;
    for(auto& kv:cur)liveLabels-=kv.second.labels.size();
    cur.clear();cur.swap(next);
    if(sec()>stopAt&&t+1<n&&!cur.empty()){interrupted=true;break;}
 }
 // If interrupted, any dropped candidate is represented by its still
 // present parent in cur. Root upper also remains rigorous if this is empty.
 if(interrupted){
    I frontier=0;
    for(auto& kv:cur)for(auto& l:kv.second.labels)frontier=max(frontier,l.ub);
    for(auto& kv:next)for(auto& l:kv.second.labels)frontier=max(frontier,l.ub);
    // Initial insertion could hit memory cap before all starts are covered.
    if(statesExpanded)rootHigh=min(rootHigh,max({frontier,bestHigh,otherHigh}));
 }
}
void brute(Mask m,int last,L X,L C,L R,Route &p){
 if(interrupted)return;
 if((++labelsExpanded&255)==0&&sec()>stopAt){interrupted=true;return;}
 if(m==full){++bruteComplete;submit(p,X,C,R);return;}
 int t=pop(m);
 for(Mask q=candidates(m);q;q&=q-1){
    int j=bit(q);L nc=C+L(os[m])*job[j].fee;
    if(nc>capB){++budgetDeletes;continue;}
    p[t]=j;brute(m|1u<<j,j,X+arc[last][j].gain,nc,R+arc[last][j].risk,p);
 }
}
string i128str(I z){
 bool neg=z<0;if(neg)z=-z;string s;do{s.push_back(char('0'+z%10));z/=10;}while(z);if(neg)s.push_back('-');reverse(s.begin(),s.end());return s;
}
long double scoreUnits(I z){
 L normal=Q+100000LL*(n-1);if(normal<=0)return 0;
 return 100.L*(long double)z/astra_pareto::P/normal;
}
int run(int argc,char**argv){
 AstraTextReader read;
 if(!read.load()||!read.finish()||n>MAXN){cerr<<"unsupported or invalid input (n<=22 required)\n";return 2;}
 if(n==1&&Q==0)Q=1; // scorer convention: zero denominator means quality factor one
 if(argc>1){
   string m=argv[1];if(m=="brute")mode=0;else if(m=="pareto")mode=1;else if(m=="affine")mode=2;else if(m=="envelope")mode=3;else return 2;
 }
 if(argc>2)stopAt=atof(argv[2]);if(argc>3)maxLabels=stoull(argv[3]);if(argc>4)maxStates=stoull(argv[4]);
 if(stopAt<=0||maxLabels<10||maxStates<10||maxLabels>650000||maxStates>240000)return 2;
 full=(1u<<n)-1;
 for(int i=0;i<n;++i){
    for(int j=0;j<n;++j){
      if(preds[i][j])pm[i]|=1u<<j;
      if(i!=j&&!preds[i][j]&&!(succs[i]&preds[j]).any())incoming[j]|=1u<<i;
      L a=job[i].tok*job[j].fee,b=job[j].tok*job[i].fee;
      if(preds[j][i]||Hi[i]<=Lo[j])mn[i][j]=mx[i][j]=a;
      else if(preds[i][j]||Hi[j]<=Lo[i])mn[i][j]=mx[i][j]=b;
      else mn[i][j]=min(a,b),mx[i][j]=max(a,b);
    }
    for(int t=Lo[i];t<=Hi[i];++t)slot[t]|=1u<<i;
 }
 os.assign(size_t(full)+1,0);
 for(Mask m=1;m<=full;++m){int j=bit(m);os[m]=os[m^(1u<<j)]+job[j].tok;}
 warm();
 if(mode){
   memo.assign(size_t(full)+1,UNKNOWN);memo[full]=0;
   oracleStop=min(stopAt*.32,sec()+.65);
   L exactBill=minBill(0);
   if(exactBill>=0&&exactBill<CI&&I(exactBill)+fixedBill<=capB){
      Route p{};Mask m=0;int t=0;
      while(m!=full){
         for(Mask q=candidates(m);q;q&=q-1){
            int j=bit(q);Mask nm=m|1u<<j;
            if(memo[nm]!=UNKNOWN&&memo[m]==L(os[m])*job[j].fee+memo[nm]){
               p[t++]=j;m=nm;break;
            }
         }
      }
      submitRoute(p);
   }
 }
 if(fixedBill<=capB){
    AP a(Q,fixedBill,0,capB);
    auto b=stateBound(0,n);rootHigh=labelUpper(a,b);
    if(mode){
#ifdef ASTRA_ANYTIME_ROLLOUT
       bool proved=false;
       if(n>=14&&sec()<stopAt-.18)proved=guidedPhase(min(stopAt,sec()+min(.55,stopAt*.15)));
       if(!proved){if(sec()<stopAt)layered();else interrupted=true;}
       // Memory capped layer frontier retains its rigorous certificate; use
       // remaining external budget on complete DFS branches, never pretend
       // the skipped layered states no longer exist.
       if(interrupted&&memoryCapped&&sec()<stopAt-.03&&guidedPhase(stopAt)){
           interrupted=false;memoryCapped=false;
       }
#else
       if(sec()<stopAt)layered();else interrupted=true;
#endif
    }else{Route p{};brute(0,n,Q,fixedBill,0,p);}
 }
 // Full state graph was explored/pruned; only interval ambiguity between
 // completed competitors can keep us from asserting which route is exact.
 bool complete=!interrupted;
 bool certified=complete&&incumbent&&otherHigh<=bestLow;
 I upper=complete?max(bestHigh,otherHigh):max({bestHigh,otherHigh,rootHigh});
 if(!incumbent&&complete)upper=0;
 string status=certified?"GLOBAL_OPTIMUM":complete?(incumbent?"COMPLETE_NUMERIC_INTERVAL":"INFEASIBLE_PROVED"):(memoryCapped?"MEMORY_FRONTIER_CAP":"TIME_FRONTIER_CAP");
 if(incumbent){
   Seq p(n);for(int i=0;i<n;++i)p[i]=bestRoute[i];
   auto ev=eval(p);
   if(ev.bill!=bestC||Q+ev.arcs.gain!=bestX||ev.arcs.risk!=bestR||ev.bill>capB){cerr<<"incumbent internal validation failed\n";return 5;}
   for(int j:p)cout<<j+1<<" ";cout<<"\n";
 }
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(17)
     <<"{\"proof\":\""<<status<<"\",\"complete\":"<<(complete?"true":"false")<<",\"global_exact\":"<<(certified?"true":"false")
     <<",\"incumbent\":"<<(incumbent?"true":"false")<<",\"score_lo\":"<<scoreUnits(bestLow)<<",\"global_upper\":"<<scoreUnits(upper)
     <<",\"raw_lo\":\""<<i128str(bestLow)<<"\",\"raw_upper\":\""<<i128str(upper)<<"\",\"raw_scale\":"<<astra_pareto::P<<",\"normalizer\":"<<Q+100000LL*(n-1)
     <<",\"score_approx\":"<<(incumbent?scoreUnits(I(bestApprox*astra_pareto::P)):0)<<",\"time\":"<<sec()<<",\"peak_kib\":"<<ru.ru_maxrss
     <<",\"budget_states\":"<<budgetStates<<",\"oracle_interrupted\":"<<(oracleInterrupted?"true":"false")
     <<",\"expanded_states\":"<<statesExpanded<<",\"expanded_labels\":"<<labelsExpanded<<",\"added_labels\":"<<labelsAdded
     <<",\"peak_labels\":"<<peakLabels<<",\"peak_states\":"<<peakStates<<",\"pair_deletes\":"<<pairDeletes
     <<",\"affine_deletes\":"<<affineDeletes<<",\"union_deletes\":"<<unionDeletes<<",\"upper_deletes\":"<<upperDeletes
     <<",\"budget_deletes\":"<<budgetDeletes<<",\"complete_paths\":"<<bruteComplete
#ifdef ASTRA_ANYTIME_ROLLOUT
     <<",\"guided_nodes\":"<<guidedNodes<<",\"guided_completions\":"<<guidedCompletions
#endif
     <<"}\n";
 return incumbent?0:3;
}
}
int main(int argc,char**argv){try{return pareto_solver::run(argc,argv);}catch(exception&e){cerr<<e.what()<<"\n";return 4;}}
