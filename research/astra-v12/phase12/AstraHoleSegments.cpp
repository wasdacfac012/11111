// Exact nonlinear optimization of dispersed hole segments, with conditional last state.
// Original V11 parser/evaluator reused without modifying the supplied source.
// This is a warm-start improvement module, NOT a standalone competition proof.
// g++ -O3 -std=c++17 -march=native AstraHoleExact.cpp -o astra_holes
// CLI: ./astra_holes WITNESS.out [seconds=1.9] [seed=15076213]
// The witness must be generated from the same input. For a timed portfolio,
// generate that witness live within the total budget; development diagnostics
// may use an already generated path but cannot call such time a full solver.
#define main astra_joint_old_main
#include "../old/AstraJoint.cpp"
#undef main
#include "pareto_envelope.hpp"
namespace astra_holes {
using namespace routing;
using I=astra_pareto::I;
using AP=astra_pareto::Label;
using SF=astra_pareto::Suffix;
using Mask=uint32_t;
using Code=__uint128_t;
constexpr int MAXK=16;
constexpr int64_t CI=1LL<<61;
struct Bound {L cmin=CI,cmax=-1,gmin=CI,gmax=-1,rmin=CI;};
int countTrials=0, countComplete=0, countImproved=0;
uint64_t labelNodes=0, labelCuts=0, resourceStates=0;
double endTime=1.9;
mt19937_64 rng(15076213);
double random01(){return (rng()>>11)*0x1.0p-53;}
inline int pop(Mask m){return __builtin_popcount(m);}
inline int lowbit(Mask m){return __builtin_ctz(m);}
inline long double value(L X,L C,L R){
 return X*expl(-(long double)C/capB-(long double)R/500000.);
}
inline long double score(const Sol& s){
 if(s.bill>capB)return -1;
 L denom=Q+100000LL*(n-1);
 return denom?100*value(Q+s.arcs.gain,s.bill,s.arcs.risk)/denom:100*expl(-(long double)s.bill/capB);
}
inline pair<I,I> objectiveInterval(L X,L C,L R){
 auto z=astra_pareto::exp_interval(C,R,capB);
 return {I(X)*z.lo,I(X)*z.hi};
}
struct Model{
 int k;
 Mask full;
 Seq origin,holes,vars;
 L X0=0,C0=0,R0=0;
 L out[MAXK]{},fee[MAXK]{};
 L cellC[MAXK][MAXK]{},cellG[MAXK][MAXK]{},cellR[MAXK][MAXK]{};
 Mask allowed[MAXK]{},preMask[MAXK]{};
 vector<int> sumOut;
 vector<int> internalSuffix,needLast,offset;
 L aminG=100000,amaxG=0,aminR=1000;
 vector<Bound> resource;
 vector<long double> linear;
 vector<int8_t> linearNext;
 bool interrupted=false;
 double deadline;
 Model(const Seq& p,Seq h,double stop):k(h.size()),full(k>=1&&k<=MAXK?(1u<<k)-1:0),origin(p),holes(move(h)),deadline(stop){
    if(k<1||k>MAXK||!is_sorted(holes.begin(),holes.end()))throw invalid_argument("bad holes");
    vector<int> isHole(n,-1),pos(n),fixedPos(n,-1);
    for(int t=0;t<k;++t){
       if(holes[t]<0||holes[t]>=n||(t&&holes[t-1]>=holes[t]))throw invalid_argument("holes must be distinct");
       isHole[holes[t]]=t;vars.push_back(p[holes[t]]);
    }
    for(int t=0;t<n;++t){pos[p[t]]=t;if(isHole[t]<0)fixedPos[p[t]]=t;}
    vector<L> OP(n+1),FP(n+1);
    C0=fixedBill;X0=Q;
    for(int t=0;t<n;++t){
       int j=p[t];
       OP[t+1]=OP[t];FP[t+1]=FP[t];
       if(isHole[t]<0){
          C0+=OP[t]*job[j].fee;
          OP[t+1]+=job[j].tok;FP[t+1]+=job[j].fee;
          if(t&&isHole[t-1]<0){X0+=arc[p[t-1]][j].gain;R0+=arc[p[t-1]][j].risk;}
       }
    }
    for(int a=0;a<k;++a){
       int j=vars[a];out[a]=job[j].tok;fee[a]=job[j].fee;
       int lo=Lo[j],hi=Hi[j];
       for(int i=0;i<n;++i)if(fixedPos[i]>=0){
          if(preds[j][i])lo=max(lo,fixedPos[i]+1);
          if(succs[j][i])hi=min(hi,fixedPos[i]-1);
       }
       for(int b=0;b<k;++b)if(preds[j][vars[b]])preMask[a]|=1u<<b;
       for(int t=0;t<k;++t){
          int at=holes[t];
          if(lo<=at&&at<=hi)allowed[t]|=1u<<a;
          cellC[a][t]=job[j].fee*OP[at]+job[j].tok*(FP[n]-FP[at+1]);
          if(at&&isHole[at-1]<0){cellG[a][t]+=arc[p[at-1]][j].gain;cellR[a][t]+=arc[p[at-1]][j].risk;}
          if(at+1<n&&isHole[at+1]<0){cellG[a][t]+=arc[j][p[at+1]].gain;cellR[a][t]+=arc[j][p[at+1]].risk;}
       }
    }
    internalSuffix.assign(k+1,0);needLast.assign(k+1,0);
    for(int t=k-1;t>=0;--t){
       needLast[t]=(t>0&&holes[t]==holes[t-1]+1);
       internalSuffix[t]=internalSuffix[t+1]+needLast[t];
    }
    for(int a=0;a<k;++a)for(int b=0;b<k;++b)if(a!=b){
       aminG=min<L>(aminG,arc[vars[a]][vars[b]].gain);
       amaxG=max<L>(amaxG,arc[vars[a]][vars[b]].gain);
       aminR=min<L>(aminR,arc[vars[a]][vars[b]].risk);
    }
    offset.resize(size_t(full)+2,0);
    for(Mask m=0;m<=full;++m)offset[m+1]=offset[m]+(needLast[pop(m)]?k:1);
    sumOut.assign(size_t(full)+1,0);
    resource.resize(size_t(full)+1);
    linear.resize(size_t(full)+1,-1.e100L);
    linearNext.resize(size_t(full)+1,-1);
    for(Mask m=1;m<=full;++m){int a=lowbit(m);sumOut[m]=sumOut[m^(1u<<a)]+out[a];}
 }
 Mask choices(Mask m)const{
    if(m==full)return 0;
    Mask z=allowed[pop(m)]&~m,q=z;
    while(q){int j=lowbit(q);q&=q-1;if(preMask[j]&~m)z&=~(1u<<j);}
    return z;
 }
 L costStep(Mask m,int j,int t)const{return L(sumOut[m])*fee[j]+cellC[j][t];}
 Seq decode(Code code)const{
    Seq p=origin;
    for(int t=0;t<k;++t)p[holes[t]]=vars[int((code>>(5*t))&31)];
    return p;
 }
 bool modelEval(Code code,L& X,L& C,L& R)const{
    X=X0;C=C0;R=R0;Mask m=0;int last=-1;
    for(int t=0;t<k;++t){
       int j=int((code>>(5*t))&31);
       if(j>=k||!(choices(m)>>j&1))return false;
       C+=costStep(m,j,t);X+=cellG[j][t];R+=cellR[j][t];
       if(needLast[t]){X+=arc[vars[last]][vars[j]].gain;R+=arc[vars[last]][vars[j]].risk;}
       m|=1u<<j;last=j;
    }
    return true;
 }
 // Exact single-resource suffix table for cost and unary gain/risk.
 // Variable-variable arc terms are added with safe interval bounds per
 // state below. Last is required only at an uncompleted contiguous edge.
 bool buildBounds(L H){
    resource[full]={0,0,0,0,0};linear[full]=0;
    H=max<L>(1,H);
    for(Mask m=full;m-->0;){
       if((m&1023u)==0&&sec()>deadline){interrupted=true;return false;}
       auto& b=resource[m];int t=pop(m);
       for(Mask z=choices(m);z;z&=z-1){
          int j=lowbit(z);Mask nm=m|1u<<j;auto& q=resource[nm];
          if(q.cmin>=CI)continue;
          L C=costStep(m,j,t),G=cellG[j][t],R=cellR[j][t];
          b.cmin=min(b.cmin,C+q.cmin);b.cmax=max(b.cmax,C+q.cmax);
          b.gmin=min(b.gmin,G+q.gmin);b.gmax=max(b.gmax,G+q.gmax);
          b.rmin=min(b.rmin,R+q.rmin);
          // Exact scalar DP on original nonlinear tangent only as an
          // incumbent generator (never a nonlinear optimality proof).
          long double v=(long double)G/H-(long double)C/capB-(long double)R/500000.+linear[nm];
          if(v>linear[m]){linear[m]=v;linearNext[m]=j;}
       }
       if(b.cmin<CI)++resourceStates;
    }
    return resource[0].cmin<CI;
 }
 Bound bound(Mask m,int last)const{
    Bound b=resource[m];if(b.cmin>=CI||m==full)return b;
    int t=pop(m),edges=internalSuffix[t];
    b.gmin+=L(edges)*aminG;b.gmax+=L(edges)*amaxG;b.rmin+=L(edges)*aminR;
    if(needLast[t]){
       L gmin=100000,gmax=0,rmin=1000;bool found=false;
       for(Mask q=choices(m);q;q&=q-1){
         int j=lowbit(q);if(resource[m|1u<<j].cmin>=CI)continue;
         auto a=arc[vars[last]][vars[j]];
         gmin=min<L>(gmin,a.gain);gmax=max<L>(gmax,a.gain);rmin=min<L>(rmin,a.risk);found=true;
       }
       if(!found){b.cmin=CI;return b;}
       b.gmin+=gmin-aminG;b.gmax+=gmax-amaxG;b.rmin+=rmin-aminR;
    }
    return b;
 }
 struct Candidate{
    AP label;
    Code code;
    Candidate(AP a,Code p):label(a),code(p){}
 };
 struct Result{Seq p;bool complete=false,strict=false;L X=0,C=0,R=0;I otherHigh=-1;};
 Result solve(bool unionMode=false,bool certify=true){
    auto orig=eval(origin);
    if(orig.bill>capB)throw invalid_argument("hole origin infeasible");
    Result result;result.p=origin;result.X=Q+orig.arcs.gain;result.C=orig.bill;result.R=orig.arcs.risk;
    auto incumbentPair=objectiveInterval(result.X,result.C,result.R);
    Code identity=0;
    for(int t=0;t<k;++t)identity|=Code(t)<<(5*t);
    L x,c,r;
    if(!modelEval(identity,x,c,r)||x!=result.X||c!=result.C||r!=result.R)throw logic_error("hole identity billing mismatch");
    if(!buildBounds(result.X))return result;
    auto offer=[&](Code code,L X,L C,L R){
       if(C>capB)return;
       auto uv=objectiveInterval(X,C,R);
       I J=I(C)*500000+I(capB)*R,oldJ=I(result.C)*500000+I(capB)*result.R;
       if(X==result.X&&J==oldJ)return;
       // Prefer provably strict progress; ambiguous floating ties never
       // replace the valid incumbent. Report incomplete numeric proof if
       // competitor's upper exceeds the chosen route's lower.
       if(uv.first>incumbentPair.second){
          result.otherHigh=max(result.otherHigh,incumbentPair.second);
          Seq p=decode(code);auto ev=eval(p);
          if(ev.bill!=C||Q+ev.arcs.gain!=X||ev.arcs.risk!=R||ev.bill>capB)throw logic_error("hole scoring mismatch");
          result.p=move(p);result.X=X;result.C=C;result.R=R;incumbentPair=uv;
       }else result.otherHigh=max(result.otherHigh,uv.second);
    };
    // inexpensive complete scalar candidate and exact least-cost candidate.
    for(int mode=0;mode<2;++mode){
       Mask m=0;Code code=0;
       for(int t=0;t<k;++t){
          int j=-1;
          if(mode==0)j=linearNext[m];
          else for(Mask z=choices(m);z;z&=z-1){int a=lowbit(z);if(resource[m].cmin==costStep(m,a,t)+resource[m|1u<<a].cmin){j=a;break;}}
          if(j<0)break;
          code|=Code(j)<<(5*t);m|=1u<<j;
       }
       if(m==full&&modelEval(code,x,c,r))offer(code,x,c,r);
    }
    vector<vector<Candidate>> dp(offset.back());
    size_t live=0;
    constexpr size_t cap=350000;
    auto add=[&](Mask m,int last,L X,L C,L R,Code code){
       auto b=bound(m,last);
       if(b.cmin>=CI||I(C)+b.cmin>capB){++labelCuts;return;}
       if(m==full){offer(code,X,C,R);return;}
       // Cheap exact tangent sufficient pruning before exp evaluation.
       L xu=X+b.gmax,cu=C+b.cmin,ru=R+b.rmin;
       I K=I(capB)*500000,ju=I(cu)*500000+I(capB)*ru,jb=I(result.C)*500000+I(capB)*result.R;
       if(xu==0||(result.X>0&&I(xu-result.X)*K<=(ju-jb)*result.X)){++labelCuts;return;}
       if(objectiveInterval(xu,cu,ru).second<=incumbentPair.first){++labelCuts;return;}
       auto& z=dp[offset[m]+(needLast[pop(m)]?last:0)];I j=I(C)*500000+I(capB)*R;
       for(auto& o:z)if(o.label.cost<=C&&o.label.x>=X&&o.label.j(capB)<=j){++labelCuts;return;}
       AP a(X,C,R,capB);SF s{b.gmin,b.gmax,b.cmin,b.cmax};
       for(auto& o:z)if(astra_pareto::pairwise(o.label,a,s,capB)){++labelCuts;return;}
       if(unionMode&&z.size()>=2){
          vector<AP> v;v.reserve(z.size());for(auto& o:z)v.push_back(o.label);
          if(astra_pareto::envelope(a,v,s,capB)){++labelCuts;return;}
       }
       auto e=remove_if(z.begin(),z.end(),[&](const Candidate&o){return astra_pareto::pairwise(a,o.label,s,capB);});
       labelCuts+=z.end()-e;live-=z.end()-e;z.erase(e,z.end());
       if(live>=cap){interrupted=true;return;}
       z.emplace_back(a,code);++live;
    };
    add(0,0,X0,C0,R0,0);
    uint64_t cnt=0;
    for(Mask m=0;m<full&&!interrupted;++m){
       if((m&1023u)==0&&sec()>deadline){interrupted=true;break;}
       int t=pop(m);Mask ch=choices(m);
       for(int last=0;last<(needLast[t]?k:1)&&!interrupted;++last){
         auto& z=dp[offset[m]+last];
         for(auto& a:z){
            if((++cnt&127u)==0&&sec()>deadline){interrupted=true;break;}
            ++labelNodes;
            L X=a.label.x,C=a.label.cost,R=a.label.risk;
            for(Mask q=ch;q;q&=q-1){
               int j=lowbit(q);L g=cellG[j][t],r=cellR[j][t];
               if(needLast[t]){g+=arc[vars[last]][vars[j]].gain;r+=arc[vars[last]][vars[j]].risk;}
               add(m|1u<<j,j,X+g,C+costStep(m,j,t),R+r,a.code|(Code(j)<<(5*t)));
               if(interrupted)break;
            }
            if(interrupted)break;
         }
         live-=z.size();vector<Candidate>().swap(z);
       }
    }
    result.complete=!interrupted;
    result.strict=result.complete&&result.otherHigh<=incumbentPair.first;
    if(!certify)result.strict=false;
    return result;
 }
};

struct PairGraph{
 vector<L> outPref,feePref;
 vector<bitset<Max>> prefix;
 vector<vector<double>> weight;
 vector<pair<int,int>> pairs;
#ifdef ASTRA_HOLE_CYCLES
 vector<vector<double>> directed;
 vector<pair<double,Seq>> cycleSeeds;
#endif
 vector<double> best;
 const Seq& path;
 Sol base;
 PairGraph(const Seq& p):outPref(n+1),feePref(n+1),prefix(n+1),weight(n,vector<double>(n,-1.e100)),best(n,-1.e100),path(p),base(eval(p)){
    for(int i=0;i<n;++i){outPref[i+1]=outPref[i]+job[p[i]].tok;feePref[i+1]=feePref[i]+job[p[i]].fee;prefix[i+1]=prefix[i];prefix[i+1].set(p[i]);}
    for(int i=0;i<n;++i)for(int j=i+2;j<n;++j){
       int a=p[i],b=p[j];
       if(i<Lo[b]||i>Hi[b]||j<Lo[a]||j>Hi[a])continue;
       bitset<Max> crossed=prefix[j+1]^prefix[i];
       if((succs[a]&crossed).any()||(preds[b]&crossed).any())continue;
       L op=outPref[j]-outPref[i+1],pp=feePref[j]-feePref[i+1];
       L dc=(job[b].tok-job[a].tok)*pp+(job[a].fee-job[b].fee)*op+job[b].tok*job[a].fee-job[a].tok*job[b].fee;
       L dg=0,dr=0;
       auto change=[&](int u,int v,int aa,int bb){dg+=arc[aa][bb].gain-arc[u][v].gain;dr+=arc[aa][bb].risk-arc[u][v].risk;};
       if(i)change(p[i-1],a,p[i-1],b);
       change(a,p[i+1],b,p[i+1]);
       change(p[j-1],b,p[j-1],a);
       if(j+1<n)change(b,p[j+1],a,p[j+1]);
       L H=max<L>(1,Q+base.arcs.gain);
       // Used only to choose a neighborhood; never a deletion certificate.
       double z=double(dg)/H-double(dr)/500000.-double(dc)/capB;
       weight[i][j]=weight[j][i]=z;best[i]=max(best[i],z);best[j]=max(best[j],z);pairs.push_back({i,j});
    }
    sort(pairs.begin(),pairs.end(),[&](auto a,auto b){return weight[a.first][a.second]>weight[b.first][b.second];});
#ifdef ASTRA_HOLE_CYCLES
    // Directed task->slot linearization. Unlike pair swaps, short positive
    // assignment cycles can avoid requiring any positive transposition.
    directed.assign(n,vector<double>(n,-1.e100));
    vector<Seq> top(n);
    L H=max<L>(1,Q+base.arcs.gain);
    for(int t=0;t<n;++t){
       int a=p[t];L pg=0,pr=0;
       if(t){pg+=arc[p[t-1]][a].gain;pr+=arc[p[t-1]][a].risk;}
       if(t+1<n){pg+=arc[a][p[t+1]].gain;pr+=arc[a][p[t+1]].risk;}
       for(int s=0;s<n;++s)if(abs(t-s)>1){
          int b=p[s];if(t<Lo[b]||t>Hi[b])continue;
          // Conservative one-item precedence check except destination item
          // which this candidate assignment would remove.
          int l=min(t,s)+1,h=max(t,s);
          auto crossed=prefix[h]^prefix[l];
          if((s<t?(succs[b]&crossed):(preds[b]&crossed)).any())continue;
          L g=-pg,r=-pr;
          if(t){g+=arc[p[t-1]][b].gain;r+=arc[p[t-1]][b].risk;}
          if(t+1<n){g+=arc[b][p[t+1]].gain;r+=arc[b][p[t+1]].risk;}
          L dc=(job[b].fee-job[a].fee)*outPref[t]+(job[b].tok-job[a].tok)*(feePref[n]-feePref[t+1]);
          directed[t][s]=double(g)/H-double(r)/500000.-double(dc)/capB;
          top[t].push_back(s);
       }
       if(top[t].size()>12){nth_element(top[t].begin(),top[t].begin()+12,top[t].end(),[&](int a,int b){return directed[t][a]>directed[t][b];});top[t].resize(12);}
    }
    // Enumerate short 3-cycles using bounded directed adjacency. The
    // cycle is merely a proposal to the exact hole subproblem.
    for(int i=0;i<n;++i)for(int j:top[i])if(j>i)for(int k:top[j])if(k>i&&k!=j&&abs(k-i)>1&&abs(k-j)>1&&directed[k][i]>-1.e90){
       double z=directed[i][j]+directed[j][k]+directed[k][i];
       cycleSeeds.push_back({z,Seq{i,j,k}});
    }
    if(cycleSeeds.size()>size_t(max(16,n))){
       nth_element(cycleSeeds.begin(),cycleSeeds.begin()+max(16,n),cycleSeeds.end(),[](auto&a,auto&b){return a.first>b.first;});
       cycleSeeds.resize(max(16,n));
    }
    sort(cycleSeeds.begin(),cycleSeeds.end(),[](auto&a,auto&b){return a.first>b.first;});
#endif
 }
 Seq choose(int target,int trial)const{
#ifdef ASTRA_HOLE_CYCLES
    if(pairs.empty()&&cycleSeeds.empty())return {};
#else
    if(pairs.empty())return {};
#endif
    Seq h;bitset<Max> banned; 
    auto add=[&](int j){h.push_back(j);banned.set(j);if(j)banned.set(j-1);if(j+1<n)banned.set(j+1);};
    // Alternate deterministic highest-ranked seeds and wider randomized,
    // avoiding input fingerprints or case-specific knobs.
#ifdef ASTRA_HOLE_CYCLES
    if(!cycleSeeds.empty()&&(trial%2==0||pairs.empty())&&target>=3){
       size_t width=min<size_t>(cycleSeeds.size(),max(16,n/2));
       size_t idx=trial%4==0?min<size_t>(trial/4,width-1):size_t(rng()%width);
       for(int j:cycleSeeds[idx].second)add(j);
    }else
#endif
    {
       if(pairs.empty())return {};
       size_t width=min<size_t>(pairs.size(),max(16,n/2));
       size_t idx=trial%3==0?min<size_t>(trial/3,width-1):size_t(rng()%width);
       add(pairs[idx].first);add(pairs[idx].second);
    }
    while((int)h.size()<target){
       int pick=-1;double top=-1.e100;
       for(int i=0;i<n;++i)if(!banned[i]){
          double mx=-1.e100,acc=0;int connected=0;
          for(int j:h){
              double w=weight[i][j];
#ifdef ASTRA_HOLE_CYCLES
              // One-way replacement alternatives may connect an otherwise
              // empty swap graph; still do not promise feasibility.
              w=max({w,directed[i][j]*.5,directed[j][i]*.5});
#endif
              if(w>-1.e90){mx=max(mx,w);acc+=w;++connected;}
          }
          if(!connected)continue;
          // Nearby legal assignment alternatives form a movable subgraph;
          // random perturbation multiplies scales by 1/n, not test features.
          double z=mx+.15*acc/connected+.05*(best[i]>-1.e90?best[i]:0)+.35*(random01()-.5)/max(1,n);
          if(z>top){top=z;pick=i;}
       }
       if(pick<0)break;add(pick);
    }
    sort(h.begin(),h.end());return h;
 }
};
// Choose scattered seed positions, then deliberately free their neighboring
// arcs. This breaks the isolated-slot limitation while retaining small subsets.
Seq segmentHoles(const Seq&p,const PairGraph& graph,int target,int trial){
   Seq seed;
   if(trial%3!=2&&!graph.pairs.empty())seed=graph.choose(max(2,target/2),trial);
   else{
      vector<pair<double,int>> weak;
      L H=max<L>(1,Q+graph.base.arcs.gain);
      for(int t=0;t+1<n;++t){
         double v=double(100000-arc[p[t]][p[t+1]].gain)/H+double(arc[p[t]][p[t+1]].risk)/500000.;
         weak.push_back({v+.35*(random01()-.5)/max(1,n),t});
      }
      sort(weak.rbegin(),weak.rend());
      bitset<Max> used;
      for(auto [q,t]:weak)if(!used[t]&&!used[t+1]){
         used.set(t);used.set(t+1);seed.push_back(t);seed.push_back(t+1);
         if((int)seed.size()>=target)break;
      }
   }
   bitset<Max> seen;Seq h;
   auto add=[&](int t){if(t>=0&&t<n&&!seen[t]&&(int)h.size()<target){seen.set(t);h.push_back(t);}};
   for(int t:seed)add(t);
   L H=max<L>(1,Q+graph.base.arcs.gain);
   auto loss=[&](int a,int b){return double(100000-arc[p[a]][p[b]].gain)/H+double(arc[p[a]][p[b]].risk)/500000.;};
   for(int t:seed){
       double a=(t>0&&!seen[t-1])?loss(t-1,t):-1;
       double b=(t+1<n&&!seen[t+1])?loss(t,t+1):-1;
       if(a<0&&b<0)continue;
       add(a>b?t-1:t+1);
   }
   // Fill remaining slots by growing the already selected segments.
   while((int)h.size()<target){
      int best=-1;double z=-1;
      for(int t:h)for(int d:{-1,1})if(t+d>=0&&t+d<n&&!seen[t+d]){
          double v=loss(min(t,t+d),max(t,t+d))+.1*random01()/max(1,n);
          if(v>z){z=v;best=t+d;}
      }
      if(best<0)break;add(best);
   }
   sort(h.begin(),h.end());return h;
}
Seq improve(Seq current,double deadline){
 unique_ptr<PairGraph> graph;
 long double curScore=score(eval(current));int trial=0;
 while(sec()<deadline-.015){
    if(!graph)graph=make_unique<PairGraph>(current);
    int target=trial%5==4?14:12;
    target=min(target,n);
    auto holes=segmentHoles(current,*graph,target,trial);++trial;
    if(holes.size()<2)break;
    double stop=min(deadline,sec()+(holes.size()>=14?.15:.065));
    Model model(current,holes,stop);auto r=model.solve(false,false);
    ++countTrials;countComplete+=r.complete;
    long double s=score(eval(r.p));
    if(s>curScore+1.e-13L){current=move(r.p);curScore=s;++countImproved;graph.reset();}
 }
 return current;
}
int run(int argc,char**argv){
 AstraTextReader input;
 if(argc<2||!input.load())return 2;
 Seq p(n);
 if(string(argv[1])=="-"){
    for(int&i:p){if(!input.number(i,1,n,false,true))return 2;--i;}
 }else{
    ifstream f(argv[1]);for(int&i:p){if(!(f>>i)||i<1||i>n)return 2;--i;}
 }
 if(!input.finish()||eval(p).bill>capB)return 3;
 if(argc>2)endTime=atof(argv[2]);if(argc>3)rng.seed(stoull(argv[3]));
 long double before=score(eval(p));
 Seq out;bool fixedComplete=false,fixedCertified=false;
 if(argc>4){
    if(string(argv[4])!="--fixed-holes")return 2;
    Seq h;for(int a=5;a<argc;++a)h.push_back(atoi(argv[a])-1);sort(h.begin(),h.end());
    Model model(p,h,endTime);auto res=model.solve(true,true);
    out=move(res.p);fixedComplete=res.complete;fixedCertified=res.strict;
 }else out=improve(p,endTime);
 auto ev=eval(out);
 if(ev.bill>capB)return 4;
 for(int j:out)cout<<j+1<<" ";cout<<"\n";
 cerr<<setprecision(16)<<"{\"before\":"<<before<<",\"after\":"<<score(ev)<<",\"trials\":"<<countTrials<<",\"complete_neighborhoods\":"<<countComplete<<",\"accepted\":"<<countImproved<<",\"label_nodes\":"<<labelNodes<<",\"label_cuts\":"<<labelCuts<<",\"resource_states\":"<<resourceStates<<",\"fixed_hole_complete\":"<<(fixedComplete?"true":"false")<<",\"fixed_hole_certified\":"<<(fixedCertified?"true":"false")<<",\"time\":"<<sec()<<"}\n";
 return 0;
}
}
int main(int argc,char**argv){try{return astra_holes::run(argc,argv);}catch(exception&e){cerr<<e.what()<<"\n";return 5;}}
