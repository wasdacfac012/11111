#ifndef ASTRA_PARETO_ENVELOPE_HPP
#define ASTRA_PARETO_ENVELOPE_HPP
#include <cstdint>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <limits>
#include <utility>

// Independent exact pruning primitives. Score scale cancels because a label
// denotes the same already-visited set and last vertex as its competitors.
// Costs include any fixed bill in all labels, in the original integer units.
namespace astra_pareto {
using I = __int128_t;
using L = std::int64_t;
constexpr L P = L(1) << 56;
constexpr L risk_scale = 500000;
struct ExpInterval { L lo, hi; };
inline I ceil_div_pos(I a, I b) { return a/b + (a%b != 0); }

// Certified interval for P*exp(-(C/B + R/500000)).
// For feasible prefix C<=B, 0<=R<=499000, exponent in [-2,0].
// Refuse invalid ranges rather than applying unjustified pruning.
inline ExpInterval exp_interval(L cost, L risk, L budget) {
    if (budget <= 0 || budget > 1000000000000000LL ||
        cost < 0 || cost > budget || risk < 0 || risk > risk_scale)
        throw std::invalid_argument("prefix exponent out of proved range");
    I num=I(cost)*risk_scale + I(budget)*risk;
    I den=I(budget)*risk_scale*4;
    // 2^56 * num <= 2^56*10^21 < 2^127.
    I yl=I(P)*num/den;
    I yh=ceil_div_pos(I(P)*num,den);
    I lo=P, hi=P, tl=P, th=P;
    for (int k=1;k<=24;++k) {
        tl=tl*yl/(I(P)*k);
        th=ceil_div_pos(th*yh,I(P)*k);
        if (k&1) { lo-=th; hi-=tl; }
        else { lo+=tl; hi+=th; }
    }
    // Remaining Taylor absolute error < P*(1/2)^25/25! < 1.
    --lo; ++hi;
    for (int t=0;t<2;++t) {
        lo=lo*lo/P;
        hi=ceil_div_pos(hi*hi,P);
    }
    return {L(lo),L(std::min<I>(hi,P))};
}

struct Label {
    L x, cost, risk;
    ExpInterval slope;
    Label(L x,L cost,L risk,L budget): x(x),cost(cost),risk(risk),slope(exp_interval(cost,risk,budget)) {
        if (x<0 || x>100000000) throw std::invalid_argument("gain range");
    }
    I j(L b) const { return I(cost)*risk_scale + I(b)*risk; }
};
struct Suffix {
    L min_gain=0, max_gain=0;
    L min_cost=0, max_cost=0;
};
inline bool compatible(const Label& v,const Label& cand,const Suffix& s,L budget) {
    // v remains budget-feasible for every suffix that is feasible for cand.
    return v.cost <= cand.cost || I(v.cost)+s.max_cost <= budget;
}
inline bool exact_same(const Label& a,const Label& b) {
    return a.x==b.x && a.cost==b.cost && a.risk==b.risk;
}
inline bool old_pareto(const Label& a,const Label& b,L budget) {
    // A stronger version of separate risk+cost ordering, already safe.
    return a.cost<=b.cost && a.x>=b.x && a.j(budget)<=b.j(budget);
}
inline I lower_diff(const Label& a,const Label& b,L g) {
    return I(a.slope.lo)*(I(a.x)+g) - I(b.slope.hi)*(I(b.x)+g);
}
inline bool pairwise(const Label& a,const Label& b,const Suffix& s,L budget) {
    if (!compatible(a,b,s,budget)) return false;
    if (a.x>=b.x && a.j(budget)<=b.j(budget)) return true;
    return lower_diff(a,b,s.min_gain)>=0 && lower_diff(a,b,s.max_gain)>=0;
}

// Certifies complete coverage of integer suffix-gain range by the union of
// domains where some other label's lower affine line beats cand's upper line.
// Each such domain is a prefix, suffix, empty, or full interval: at most two
// extrema are needed. O(k) time and O(1) workspace; skip optionally excludes
// a current candidate when testing whether an existing label can be deleted.
inline bool envelope(const Label& cand,const std::vector<Label>& others,
                     const Suffix& s,L budget,int skip=-1) {
    if (I(cand.cost)+s.min_cost>budget) return true;
    if (s.min_gain<0 || s.max_gain<s.min_gain)
        throw std::invalid_argument("gain interval");
    L covered_lo=s.min_gain-1, covered_hi=s.max_gain+1;
    for (int h=0;h<(int)others.size();++h) {
        if (h==skip) continue;
        const auto& a=others[h];
        if (!compatible(a,cand,s,budget)) continue;
        if (a.x>=cand.x && a.j(budget)<=cand.j(budget)) return true;
        I dl=lower_diff(a,cand,s.min_gain), dr=lower_diff(a,cand,s.max_gain);
        if (dl>=0 && dr>=0) return true;
        if (dl<0 && dr<0) continue;
        I slope=I(a.slope.lo)-cand.slope.hi;
        if (dl>=0) {
            // slope<0, last integer where dl+slope*(g-lo)>=0.
            covered_lo=std::max(covered_lo,s.min_gain+L(dl/(-slope)));
        } else {
            // slope>0, first integer where difference becomes nonnegative.
            covered_hi=std::min(covered_hi,s.min_gain+L(ceil_div_pos(-dl,slope)));
        }
        if (covered_lo+1>=covered_hi) return true;
    }
    return false;
}

// A safe conditional cost bound based on all independently cheapest pair
// orientations. Entries pair_min[i][j] symmetric; pair_max symmetric.
// The caller should encode transitive precedence and provably forced order.
struct PrefixBill {
    int n;
    std::vector<L> out, price;
    std::vector<std::vector<L>> mn,mx;
    std::vector<L> delta, max_delta;
    std::vector<unsigned char> live;
    L lower,upper;
    PrefixBill(std::vector<L> outputs,std::vector<L> prices,L fixed,
               const std::vector<std::vector<unsigned char>>& forced_before)
        :n((int)outputs.size()),out(std::move(outputs)),price(std::move(prices)),
         mn(n,std::vector<L>(n)),mx(n,std::vector<L>(n)),delta(n),max_delta(n),
         live(n,1),lower(fixed),upper(fixed) {
        for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){
            L a=out[i]*price[j],b=out[j]*price[i];
            if(forced_before[i][j])mn[i][j]=mx[i][j]=a;
            else if(forced_before[j][i])mn[i][j]=mx[i][j]=b;
            else mn[i][j]=std::min(a,b),mx[i][j]=std::max(a,b);
            mn[j][i]=mn[i][j];mx[j][i]=mx[i][j];
            lower+=mn[i][j];upper+=mx[i][j];
        }
        for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(i!=j){
            delta[i]+=out[i]*price[j]-mn[i][j];
            max_delta[i]+=out[i]*price[j]-mx[i][j];
        }
    }
    // Only call for topologically/window-legal next tasks; delta is then >=0.
    L lower_if(int j) const { return lower+delta[j]; }
    L upper_if(int j) const { return upper+max_delta[j]; }
    void take(int j){
        if(j<0||j>=n||!live[j])throw std::invalid_argument("prefix choice");
        lower+=delta[j];upper+=max_delta[j];live[j]=0;
        for(int k=0;k<n;++k)if(live[k]){
            delta[k]-=out[k]*price[j]-mn[k][j];
            max_delta[k]-=out[k]*price[j]-mx[k][j];
        }
    }
};
}
#endif

namespace astra_chain {
using namespace routing;
using AP=astra_pareto::Label;using SF=astra_pareto::Suffix;
using I=astra_pareto::I;
constexpr int KMAX=16;
constexpr L CI=1LL<<60,UNKNOWN=-1;
using ID=uint64_t;
using Progress=array<uint16_t,KMAX>;
int k=0,mode=2;
string resourceVariant="full";
double stopAt=3.65,oracleStop=0,scalarStop=0;
ID product=0;
vector<Seq> ch;
array<ID,KMAX> stride{};
array<int,KMAX> len{};
int rankOf[Max],chainOf[Max];
int req[Max][KMAX]{};
vector<vector<L>> op,pp,gMin,gMax,rMin,inside;
struct Cross{
   int a,b,width;
   vector<L> lo,hi;
};
vector<Cross> cross;
I bestLo=0,bestHi=0,otherHi=-1,rootHi=0;
bool have=false,interrupted=false,memory=false,unsupported=false,oracleInterrupted=false,scalarInterrupted=false,radixOK=true;
long double bestApprox=-1;
Seq best;
Sol bestSol;
uint64_t budgetStates=0,scalarStates=0,expandedStates=0,expandedLabels=0,addedLabels=0,
  paretoCuts=0,affineCuts=0,unionCuts=0,upperCuts=0,budgetCuts=0,completePaths=0;
size_t live=0,peakLive=0,peakStates=0;
vector<L> denseMemo;
unordered_map<ID,L> sparseMemo;
bool dense=false;
inline I J(L c,L r){return I(c)*500000+I(capB)*r;}
inline pair<I,I> interval(L x,L c,L r){auto e=astra_pareto::exp_interval(c,r,capB);return {I(x)*e.lo,I(x)*e.hi};}
inline long double value(L x,L c,L r){return x*expl(-(long double)c/capB-(long double)r/500000.);}
void offer(const Seq&p){
 auto a=eval(p);if(a.bill>capB)return;
 L x=Q+a.arcs.gain,c=a.bill,r=a.arcs.risk;
 auto v=interval(x,c,r);long double z=value(x,c,r);
 if(have&&x==Q+bestSol.arcs.gain&&J(c,r)==J(bestSol.bill,bestSol.arcs.risk))return;
 if(!have||v.first>bestHi||(v.second>=bestLo&&z>bestApprox)){
    if(have)otherHi=max(otherHi,bestHi);
    have=true;best=p;bestSol=a;bestLo=v.first;bestHi=v.second;bestApprox=z;
 }else otherHi=max(otherHi,v.second);
}
void warm(){
 // Always valid EDF/Hall candidates; scoring only chooses among safe
 // structural continuations, never discards a path on a heuristic proof.
 for(int scheme=0;scheme<7&&sec()<stopAt-.05;++scheme){
   Seq p;bitset<Max> active;for(int j=0;j<n;++j)active.set(j);
   int last=n;L os=0;int cnt[Max]={};
   for(int j=0;j<n;++j)++cnt[Hi[j]];
   for(int t=0;t<n;++t){
      int crit=n-1,sum=0;
      for(int h=t;h<n;++h){sum+=cnt[h];if(sum>=h-t+1){crit=h;break;}}
      int pick=-1;long double v=-1e100L;
      for(int j=0;j<n;++j)if(active[j]&&Lo[j]<=t&&Hi[j]<=crit&&!(preds[j]&active).any()){
         long double ratio=(long double)job[j].tok/job[j].fee;
         long double reward=(long double)arc[last][j].gain/max(1,Q+85000*(n-1))-(long double)arc[last][j].risk/500000.;
         long double z;
         if(scheme==0)z=-ratio;
         else if(scheme==1)z=-Hi[j];
         else if(scheme==2)z=reward;
         else if(scheme==3)z=reward-1.0L*os*job[j].fee/capB;
         else if(scheme==4)z=reward-4.0L*os*job[j].fee/capB;
         else if(scheme==5)z=reward-.005L*ratio/n;
         else z=reward-.02L*ratio/n;
         if(pick<0||z>v){pick=j;v=z;}
      }
      if(pick<0)break;
      p.push_back(pick);active.reset(pick);--cnt[Hi[pick]];os+=job[pick].tok;last=pick;
   }
   offer(p);
 }
}
void cover(){
 int match[Max];fill_n(match,n,-1);
 for(int i=0;i<n;++i){
    bitset<Max> seen;
    auto aug=[&](auto&& self,int u)->bool{
       for(size_t j=succs[u]._Find_first();j<(size_t)n;j=succs[u]._Find_next(j))if(!seen[j]){
          seen.set(j);
          if(match[j]<0||self(self,match[j])){match[j]=u;return true;}
       }
       return false;
    };
    aug(aug,i);
 }
 int next[Max];fill_n(next,n,-1);
 for(int j=0;j<n;++j)if(match[j]>=0)next[match[j]]=j;
 for(int j=0;j<n;++j)if(match[j]<0){
    Seq a;
    for(int u=j;u>=0;u=next[u])a.push_back(u);
    ch.push_back(move(a));
 }
 k=ch.size();
 if(k>KMAX){unsupported=true;return;}
 product=1;
 for(int a=0;a<k;++a){
    len[a]=ch[a].size();stride[a]=radixOK?product:0;
    if(radixOK){
       if(product>numeric_limits<ID>::max()/ID(len[a]+1)/(k+1)){radixOK=false;product=0;}
       else product*=len[a]+1;
    }
    for(int t=0;t<len[a];++t){int u=ch[a][t];chainOf[u]=a;rankOf[u]=t;}
 }
 for(int u=0;u<n;++u)for(size_t v=preds[u]._Find_first();v<(size_t)n;v=preds[u]._Find_next(v))
    req[u][chainOf[v]]=max(req[u][chainOf[v]],rankOf[v]+1);
}
void tables(){
 vector<L> minG(n,100000),maxG(n,0),minR(n,1000);
 for(int j=0;j<n;++j){
    bool found=false;
    for(int i=0;i<n;++i)if(i!=j&&!preds[i][j]&&!(succs[i]&preds[j]).any()){
       minG[j]=min<L>(minG[j],arc[i][j].gain);maxG[j]=max<L>(maxG[j],arc[i][j].gain);minR[j]=min<L>(minR[j],arc[i][j].risk);found=true;
    }
    if(!found)minG[j]=minR[j]=0;
 }
 op.resize(k);pp.resize(k);gMin.resize(k);gMax.resize(k);rMin.resize(k);inside.resize(k);
 for(int a=0;a<k;++a){
    int m=len[a];op[a].assign(m+1,0);pp[a]=op[a];gMin[a]=op[a];gMax[a]=op[a];rMin[a]=op[a];inside[a]=op[a];
    for(int t=0;t<m;++t){
       int j=ch[a][t];op[a][t+1]=op[a][t]+job[j].tok;pp[a][t+1]=pp[a][t]+job[j].fee;
       gMin[a][t+1]=gMin[a][t]+minG[j];gMax[a][t+1]=gMax[a][t]+maxG[j];rMin[a][t+1]=rMin[a][t]+minR[j];
    }
    for(int t=m-1;t>=0;--t)inside[a][t]=inside[a][t+1]+job[ch[a][t]].tok*(pp[a][m]-pp[a][t+1]);
 }
 for(int a=0;a<k;++a)for(int b=a+1;b<k;++b){
    Cross c{a,b,len[b]+1,{},{}};
    int z=(len[a]+1)*c.width;c.lo.assign(z,0);c.hi=c.lo;
    for(int t=len[a]-1;t>=0;--t)for(int u=len[b]-1;u>=0;--u){
       int i=ch[a][t],j=ch[b][u];L x=job[i].tok*job[j].fee,y=job[j].tok*job[i].fee,m,M;
       if(preds[j][i]||Hi[i]<=Lo[j])m=M=x;
       else if(preds[i][j]||Hi[j]<=Lo[i])m=M=y;
       else m=min(x,y),M=max(x,y);
       int h=t*c.width+u;
       c.lo[h]=m+c.lo[h+1]+c.lo[h+c.width]-c.lo[h+c.width+1];
       c.hi[h]=M+c.hi[h+1]+c.hi[h+c.width]-c.hi[h+c.width+1];
    }
    cross.push_back(move(c));
 }
}
inline Progress decode(ID id){
 Progress q{};
 for(int a=k-1;a>=0;--a){q[a]=id/stride[a];id%=stride[a];}
 return q;
}
inline int depth(const Progress&q){int t=0;for(int a=0;a<k;++a)t+=q[a];return t;}
inline L output(const Progress&q){L o=0;for(int a=0;a<k;++a)o+=op[a][q[a]];return o;}
inline int ready(const Progress&q,int t,int a){
 if(q[a]>=len[a])return -1;
 int j=ch[a][q[a]];
 if(t<Lo[j]||t>Hi[j])return -1;
 for(int b=0;b<k;++b)if(q[b]<req[j][b])return -1;
 return j;
}
L getMemo(ID id){
 if(dense)return denseMemo[id];
 auto it=sparseMemo.find(id);return it==sparseMemo.end()?UNKNOWN:it->second;
}
void setMemo(ID id,L v){if(dense)denseMemo[id]=v;else sparseMemo.emplace(id,v);}
L mincost(ID id,Progress&q,int t,L o){
 if(id==product-1)return 0;
 L v=getMemo(id);if(v!=UNKNOWN)return v;
 if((++budgetStates&1023)==0&&(sec()>oracleStop||(!dense&&sparseMemo.size()>450000))){oracleInterrupted=true;return UNKNOWN;}
 if(oracleInterrupted)return UNKNOWN;
 L ans=CI;
 for(int a=0;a<k;++a){int j=ready(q,t,a);if(j<0)continue;
    ++q[a];L b=mincost(id+stride[a],q,t+1,o+job[j].tok);--q[a];
    if(b==UNKNOWN)return UNKNOWN;
    if(b<CI)ans=min(ans,o*job[j].fee+b);
 }
 setMemo(id,ans);return ans;
}
void budgetOracle(){
 dense=product<=5000000;
 if(dense)denseMemo.assign(product,UNKNOWN);else sparseMemo.reserve(100000);
 setMemo(product-1,0);
 oracleStop=min(stopAt*.27,sec()+.60);
 Progress q{};
 L b=mincost(0,q,0,0);
 if(b<0||b>=CI||b+fixedBill>capB)return;
 Seq p;ID id=0;L o=0;
 for(int t=0;t<n;++t){
    bool found=false;
    for(int a=0;a<k;++a){int j=ready(q,t,a);if(j<0)continue;
       L z=getMemo(id+stride[a]);
       if(z>=0&&getMemo(id)==o*job[j].fee+z){p.push_back(j);++q[a];id+=stride[a];o+=job[j].tok;found=true;break;}
    }
    if(!found)return;
 }
 offer(p);
}
struct Bound{SF s;L rmin=0;bool feasible=true;};
Bound bounds(ID id,const Progress&q){
 Bound b;L o=0,p=0;
 for(int a=0;a<k;++a){
    o+=op[a][q[a]];p+=pp[a][len[a]]-pp[a][q[a]];
    b.s.min_cost+=inside[a][q[a]];b.s.max_cost+=inside[a][q[a]];
    b.s.min_gain+=gMin[a][len[a]]-gMin[a][q[a]];
    b.s.max_gain+=gMax[a][len[a]]-gMax[a][q[a]];
    b.rmin+=rMin[a][len[a]]-rMin[a][q[a]];
 }
 if(id==0){b.s.min_gain=0;b.rmin=0;}
 b.s.min_cost+=o*p;b.s.max_cost+=o*p;
 for(auto& c:cross){
    int h=q[c.a]*c.width+q[c.b];b.s.min_cost+=c.lo[h];b.s.max_cost+=c.hi[h];
 }
 L v=getMemo(id);
 if(v>=CI)b.feasible=false;
 else if(v>=0)b.s.min_cost=v;
 if(b.s.min_cost>b.s.max_cost)b.feasible=false;
 return b;
}
I ub(L x,L c,L r,const Bound&b){
 if(!b.feasible||I(c)+b.s.min_cost>capB)return -1;
 return interval(x+b.s.max_gain,c+b.s.min_cost,r+b.rmin).second;
}
void scalarSeed(long double eta){
 // Full scalar DP on a modest progress product, used solely to get a
 // high-quality feasible incumbent before the nonlinear exact search.
 if(product*(k+1)>1800000||sec()>stopAt-.2)return;
 ID size=product*(k+1);
 vector<long double> memo(size,1.e100L);
 vector<int8_t> nxt(size,-1);
 scalarStop=min(stopAt*.54,sec()+.42);scalarInterrupted=false;
 L H=have?Q+bestSol.arcs.gain:Q+85000LL*(n-1);H=max<L>(1,H);
 Progress q{};
 auto f=[&](auto&& self,ID id,int last,int t,L o)->long double{
    if(t==n)return 0;
    ID key=id*(k+1)+last;auto& m=memo[key];if(m<1.e90L)return m;
    if((++scalarStates&1023)==0&&sec()>scalarStop){scalarInterrupted=true;return -1.e100L;}
    if(scalarInterrupted)return -1.e100L;
    long double ans=-1.e100L;int pick=-1;
    int prev=last==k?n:ch[last][q[last]-1];
    for(int a=0;a<k;++a){int j=ready(q,t,a);if(j<0)continue;
       ++q[a];long double z=self(self,id+stride[a],a,t+1,o+job[j].tok);--q[a];
       if(scalarInterrupted)return -1.e100L;
       if(z<-1.e90L)continue;
       z+=(long double)arc[prev][j].gain/H-(long double)arc[prev][j].risk/500000.-eta*o*job[j].fee/capB;
       if(z>ans){ans=z;pick=a;}
    }
    nxt[key]=pick;return m=ans;
 };
 ID id=0;int last=k;L o=0;
 long double top=f(f,id,last,0,0);
 if(top<-1.e90L||scalarInterrupted)return;
 Seq p;
 for(int t=0;t<n;++t){
    int a=nxt[id*(k+1)+last];if(a<0)return;
    int j=ch[a][q[a]++];p.push_back(j);id+=stride[a];last=a;o+=job[j].tok;
 }
 offer(p);
}
struct Trace{uint32_t parent;uint16_t task;};
vector<Trace> trace{{0,0}};
Seq recover(uint32_t id,int final){
 Seq p{final};for(;id;id=trace[id].parent)p.push_back(trace[id].task);
 reverse(p.begin(),p.end());return p;
}
struct Stored{AP a;uint32_t trace;I upper;};
struct State{Bound b;vector<Stored> z;};
using Layer=unordered_map<ID,State>;
bool covered(const AP& a,const vector<Stored>& z,const SF& s,int skip=-1){
 vector<AP> b;b.reserve(z.size());for(int i=0;i<(int)z.size();++i)if(i!=skip)b.push_back(z[i].a);
 return astra_pareto::envelope(a,b,s,capB);
}
constexpr size_t labelCap=380000,stateCap=140000,traceCap=2500000;
void insert(Layer& next,ID id,const Progress&q,int last,L X,L C,L R,uint32_t parent,int j,size_t other){
 if(C>capB){++budgetCuts;return;}
 if(id==product-1){++completePaths;auto p=recover(parent,j);auto v=eval(p);if(v.bill!=C||Q+v.arcs.gain!=X||v.arcs.risk!=R)throw logic_error("complete chain trace/model mismatch");offer(p);return;}
 L cv=getMemo(id);if(cv>=CI||(cv>=0&&I(C)+cv>capB)){++budgetCuts;return;}
 ID key=id*(k+1)+last;
 auto it=next.find(key);
 if(it==next.end()){
    if(next.size()+other>=stateCap){interrupted=memory=true;return;}
    auto b=bounds(id,q);if(!b.feasible||I(C)+b.s.min_cost>capB){++budgetCuts;return;}
    it=next.emplace(key,State{b,{}}).first;peakStates=max(peakStates,next.size()+other);
 }
 auto &s=it->second;auto &z=s.z;
 if(I(C)+s.b.s.min_cost>capB){++budgetCuts;return;}
 // Cheap sufficient tangent prune, then exact exponential upper.
 L XU=X+s.b.s.max_gain,CU=C+s.b.s.min_cost,RU=R+s.b.rmin;
 if(have&&Q+bestSol.arcs.gain>0){
    L H=Q+bestSol.arcs.gain;
    if(I(XU-H)*I(capB)*500000 <= (J(CU,RU)-J(bestSol.bill,bestSol.arcs.risk))*H){++upperCuts;return;}
 }
 I up=ub(X,C,R,s.b);
 if(have&&up<=bestLo){++upperCuts;return;}
 I jj=J(C,R);
 for(auto& a:z)if(a.a.cost<=C&&a.a.x>=X&&a.a.j(capB)<=jj){++paretoCuts;return;}
 AP a(X,C,R,capB);
 if(mode>=1){
    for(auto& x:z)if(astra_pareto::pairwise(x.a,a,s.b.s,capB)){++affineCuts;return;}
 }
 if(mode>=2&&z.size()>=2&&covered(a,z,s.b.s)){++unionCuts;return;}
 auto end=remove_if(z.begin(),z.end(),[&](const Stored& x){
    if(astra_pareto::old_pareto(a,x.a,capB)){++paretoCuts;return true;}
    if(mode>=1&&astra_pareto::pairwise(a,x.a,s.b.s,capB)){++affineCuts;return true;}
    return false;
 });
 live-=z.end()-end;z.erase(end,z.end());
 if(live>=labelCap||trace.size()>=traceCap){interrupted=memory=true;return;}
 trace.push_back({parent,uint16_t(j)});z.push_back({a,uint32_t(trace.size()-1),up});
 ++live;++addedLabels;peakLive=max(peakLive,live);
 if(mode>=2&&z.size()>=3)for(int h=0;h<(int)z.size()-1;){
    if(covered(z[h].a,z,s.b.s,h)){z.erase(z.begin()+h);--live;++unionCuts;}
    else ++h;
 }
}
void layered(){
 Layer cur,next;Progress q{};
 for(int a=0;a<k&&!interrupted;++a){
    int j=ready(q,0,a);if(j<0)continue;
    ++q[a];insert(cur,stride[a],q,a,Q,fixedBill,0,0,j,0);--q[a];
 }
 for(int t=1;t<n&&!interrupted&&!cur.empty();++t){
    next.clear();
    if(sec()>stopAt){interrupted=true;break;}
    for(auto& kv:cur){
       if(interrupted)break;
       ID id=kv.first/(k+1);int last=kv.first%(k+1);q=decode(id);L o=output(q);int old=ch[last][q[last]-1];
       ++expandedStates;array<int,KMAX> js{};
       for(int a=0;a<k;++a)js[a]=ready(q,t,a);
       for(auto& l:kv.second.z){
          if((++expandedLabels&63)==0&&sec()>stopAt){interrupted=true;break;}
          if(have&&l.upper<=bestLo){++upperCuts;continue;}
          for(int a=0;a<k&&!interrupted;++a){
             int j=js[a];if(j<0)continue;
             ++q[a];insert(next,id+stride[a],q,a,l.a.x+arc[old][j].gain,l.a.cost+o*job[j].fee,
                           l.a.risk+arc[old][j].risk,l.trace,j,cur.size());--q[a];
          }
       }
    }
    if(interrupted)break;
    for(auto& kv:cur)live-=kv.second.z.size();
    cur.clear();cur.swap(next);
 }
 // All children not yet materialized are still bounded by a live parent.
 // If initial fan-out was capped, retain the original root upper instead.
 if(interrupted&&expandedStates){
    I f=0;
    for(auto& kv:cur)for(auto& l:kv.second.z)f=max(f,l.upper);
    for(auto& kv:next)for(auto& l:kv.second.z)f=max(f,l.upper);
    rootHi=min(rootHi,max({f,bestHi,otherHi}));
 }
}

// V13: build the complete sparse legal progress DAG before label expansion.
// Product of chain lengths is NOT an appropriate gate for sparse windows.
struct ProgressHash{
    size_t operator()(const Progress& q) const noexcept{
        // Ordinary collision-resolving state hash, not an input fingerprint.
        uint64_t z=1469598103934665603ULL;
        for(int a=0;a<k;++a){z^=q[a];z*=1099511628211ULL;}
        return size_t(z);
    }
};
struct RNode{
    Progress q{};L output=0,mp=CI,cmin=CI,cmax=-1;
    int t=0;array<int,KMAX> child{};uint32_t lastMask=0,off=0;
    RNode(){child.fill(-1);}
};
struct RCut{
    L mu=0;vector<L> suffix;
};
struct SparseResource{
    vector<RNode> v;
    unordered_map<Progress,int,ProgressHash> locate;
    vector<int> gmin,gmax,rmin;
    vector<RCut> cuts;
    L H=1;
    size_t totalStates=0,edgeCount=0,trimmedEdges=0,deadNodes=0;
    bool built=false,feasible=false;
    uint64_t cutTrials=0,cutStates=0,cutRejects=0,resourceRejects=0;
    int fullNode=-1;
    size_t size()const{return v.size();}
    inline int state(int node,int last)const{
        return v[node].off+__builtin_popcount(v[node].lastMask&((1u<<last)-1u));
    }
    inline int previous(int node,int last)const{
        return last==k?n:ch[last][v[node].q[last]-1];
    }
    bool build(double deadline){
        v.reserve(40000);locate.reserve(40000);
        RNode root;root.mp=0;v.push_back(root);locate.emplace(root.q,0);
        for(size_t h=0;h<v.size();++h){
            if((h&255)==0&&(sec()>deadline||v.size()>180000))return false;
            auto q=v[h].q;int t=v[h].t;L o=v[h].output,mp=v[h].mp;
            if(t==n){fullNode=h;continue;}
            for(int a=0;a<k;++a){
                int j=ready(q,t,a);if(j<0)continue;
                ++q[a];auto it=locate.find(q);int z;
                if(it==locate.end()){
                    z=v.size();locate.emplace(q,z);
                    RNode nn;nn.q=q;nn.t=t+1;nn.output=o+job[j].tok;v.push_back(nn);
                }else z=it->second;
                --q[a];
                v[h].child[a]=z;++edgeCount;
                v[z].mp=min(v[z].mp,mp+o*job[j].fee);
            }
        }
        built=true;
        // q lookup is no longer needed after the complete graph has been built.
        unordered_map<Progress,int,ProgressHash>().swap(locate);
        if(fullNode<0)return true; // exact structural infeasibility.
        v[fullNode].cmin=v[fullNode].cmax=0;
        for(int h=(int)v.size()-1;h>=0;--h)if(h!=fullNode){
            auto& w=v[h];
            for(int a=0;a<k;++a)if(w.child[a]>=0){
                auto& z=v[w.child[a]];if(z.cmin>=CI)continue;
                L c=w.output*job[ch[a][w.q[a]]].fee;
                w.cmin=min(w.cmin,c+z.cmin);w.cmax=max(w.cmax,c+z.cmax);
            }
        }
        if(v[0].cmin>=CI||I(fixedBill)+v[0].cmin>capB)return true;
        feasible=true;v[0].lastMask=1u<<k;
        // A retained edge belongs to at least one budget-feasible route:
        // minimum-cost prefix to its source and min-cost suffix from its
        // destination concatenate, irrespective of the last task.
        for(size_t h=0;h<v.size();++h){
            auto& w=v[h];
            for(int a=0;a<k;++a)if(w.child[a]>=0){
                auto& z=v[w.child[a]];L c=w.output*job[ch[a][w.q[a]]].fee;
                if(z.cmin>=CI||I(fixedBill)+w.mp+c+z.cmin>capB){
                    w.child[a]=-1;++trimmedEdges;
                }else z.lastMask|=1u<<a;
            }
        }
        // Exact cmin/cmax on the retained graph. cmin of any budget-
        // compatible node is unaltered; cmax can be tightened.
        for(int h=(int)v.size()-1;h>=0;--h)if(h!=fullNode){
            auto& w=v[h];w.cmin=CI;w.cmax=-1;
            for(int a=0;a<k;++a)if(w.child[a]>=0){
                auto&z=v[w.child[a]];
                L c=w.output*job[ch[a][w.q[a]]].fee;
                if(z.cmin<CI){w.cmin=min(w.cmin,c+z.cmin);w.cmax=max(w.cmax,c+z.cmax);}
            }
        }
        for(auto& w:v){
            w.off=totalStates;
            totalStates+=__builtin_popcount(w.lastMask);
            if(!w.lastMask)++deadNodes;
        }
        if(totalStates>600000)return false;
        gmin.assign(totalStates,INT_MAX);gmax.assign(totalStates,-1);rmin.assign(totalStates,INT_MAX);
        for(int h=(int)v.size()-1;h>=0;--h){
            auto&w=v[h];
            for(uint32_t m=w.lastMask;m;m&=m-1){
                int last=__builtin_ctz(m),at=state(h,last);
                if(h==fullNode){gmin[at]=gmax[at]=rmin[at]=0;continue;}
                int i=previous(h,last);
                for(int a=0;a<k;++a)if(w.child[a]>=0){
                    int j=ch[a][w.q[a]],dst=state(w.child[a],a);
                    if(gmax[dst]<0)continue;
                    gmin[at]=min(gmin[at],arc[i][j].gain+gmin[dst]);
                    gmax[at]=max(gmax[at],arc[i][j].gain+gmax[dst]);
                    rmin[at]=min(rmin[at],arc[i][j].risk+rmin[dst]);
                }
            }
        }
        // A structural/budget feasible root yields a complete min-bill trace.
        Seq p;int h=0;
        while(h!=fullNode){
            auto&w=v[h];bool ok=false;
            for(int a=0;a<k;++a)if(w.child[a]>=0){
                int j=ch[a][w.q[a]],z=w.child[a];
                if(w.cmin==w.output*job[j].fee+v[z].cmin){p.push_back(j);h=z;ok=true;break;}
            }
            if(!ok)throw logic_error("sparse min bill trace");
        }
        offer(p);
        if(!have)throw logic_error("sparse budget graph lost its witness");
        return true;
    }
    bool makeCut(L mu,double deadline,L& routeBill){
        size_t cutCap=max<size_t>(1,min<size_t>(14,(24ULL<<20)/max<size_t>(1,totalStates*sizeof(L))));
        if(sec()>deadline||cuts.size()>=cutCap)return false;
        ++cutTrials;
        RCut cut;cut.mu=mu;cut.suffix.assign(totalStates,-inf);
        vector<int8_t> pick(totalStates,-1);
        for(int h=(int)v.size()-1;h>=0;--h){
            if((h&127)==0&&sec()>deadline)return false; // do not use partial tables
            auto&w=v[h];
            // Same cost increment for all last states at this progress vertex.
            L charge[KMAX]{};
            for(int a=0;a<k;++a)if(w.child[a]>=0){
                int j=ch[a][w.q[a]];
                charge[a]=downward(Z(T/M)*mu*w.output*job[j].fee,capB);
            }
            for(uint32_t m=w.lastMask;m;m&=m-1){
                int last=__builtin_ctz(m),at=state(h,last);++cutStates;
                if(h==fullNode){cut.suffix[at]=0;continue;}
                int i=previous(h,last);L best=-inf;int b=-1;
                for(int a=0;a<k;++a)if(w.child[a]>=0){
                    int j=ch[a][w.q[a]],dst=state(w.child[a],a);
                    if(cut.suffix[dst]==-inf)continue;
                    L val=upward(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk-charge[a]+cut.suffix[dst];
                    if(val>best){best=val;b=a;}
                }
                cut.suffix[at]=best;pick[at]=b;
            }
        }
        Seq p;int h=0,last=k;
        while(h!=fullNode){
            int a=pick[state(h,last)];if(a<0)return false;
            p.push_back(ch[a][v[h].q[a]]);h=v[h].child[a];last=a;
        }
        auto ev=eval(p);if(ev.bill>=INF)throw logic_error("scalar sparse trace invalid");
        routeBill=ev.bill;offer(p);
        cuts.push_back(move(cut));return true;
    }
    void trainOnce(L anchor,double deadline){
        H=max<L>(1,anchor);cuts.clear();
        L cost=0;L lo=M,hi=M;
        if(!makeCut(M,deadline,cost))return;
        if(cost>capB){
            // Monotone multiplier bracket. Exact upper bounds remain valid
            // even if integer upward rounding changes which tied path wins.
            lo=M;
            for(hi=2*M;hi<=512*M;hi*=2){
                if(!makeCut(hi,deadline,cost))return;
                if(cost<=capB)break;lo=hi;
            }
            if(hi<=512*M&&cost<=capB){
                for(int it=0;it<5;++it){
                    L mid=(lo+hi)/2;
                    if(mid==lo||mid==hi||!makeCut(mid,deadline,cost))break;
                    if(cost<=capB)hi=mid;else lo=mid;
                }
            }
        }else{
            // Low multipliers exploit guaranteed future minimum cost;
            // high ones price labels that have already spent more.
            for(L mu:{0LL,M/2,2*M,4*M})if(!makeCut(mu,deadline,cost))break;
        }
    }
    void train(double deadline){
        if(sec()>=deadline||resourceVariant=="resource")return;
        if(resourceVariant=="single"){
            H=max<L>(1,Q+bestSol.arcs.gain);L cost=0;
            if(makeCut(M,deadline,cost)){
                L anchor=max<L>(1,Q+bestSol.arcs.gain);
                if(anchor!=H&&sec()<deadline-.02){
                    auto saved=move(cuts);L oldH=H;cuts.clear();H=anchor;
                    if(!makeCut(M,deadline,cost)){cuts=move(saved);H=oldH;}
                }
            }
            return;
        }
        L anchor=Q+bestSol.arcs.gain;
        double first=min(deadline,sec()+max(.015,(deadline-sec())*.45));
        trainOnce(anchor,first);
        if(cuts.empty())return;
        L next=Q+bestSol.arcs.gain;
        if(next!=H&&sec()<deadline-.025){
            // Keep first valid prices if a second table cannot finish.
            auto saved=move(cuts);L oldH=H;
            trainOnce(next,deadline);
            if(cuts.empty()){cuts=move(saved);H=oldH;}
        }
    }
    // Bound T[(X_final-H)/H-R/B_r-C/B] for this prefix. The suffix
    // scalar DP prices cost with eta=mu/M. Correct it using exact cmin,
    // cmax and the prefix's remaining hard budget, not root slack.
    L tangent(int node,int at,L X,L C,L R)const{
        if(cuts.empty())return inf;
        auto&w=v[node];
        L fixed=upward(Z(T)*(X-H),H)-T/500000*R-downward(Z(T)*C,capB);
        L ans=inf;
        for(auto& cut:cuts){
            L cb=cut.mu>=M?min<L>(capB-C,w.cmax):w.cmin;
            L val=fixed+cut.suffix[at]+upward(Z(T/M)*(cut.mu-M)*cb,capB);
            ans=min(ans,val);
        }
        return ans;
    }
    L threshold()const{
        if(!have)return -inf;
        L x=Q+bestSol.arcs.gain;
        if(x<=0)return -inf;
        // log(x/H) >= 1-H/x for all positive x. Thus this rounded
        // value is a *lower* endpoint of the incumbent log score ratio.
        return downward(Z(T)*(x-H),x)-upward(Z(T)*bestSol.bill,capB)-T/500000*bestSol.arcs.risk;
    }
    I simpleUB(int node,int at,L X,L C,L R)const{
        auto&w=v[node];
        if(w.cmin>=CI||I(C)+w.cmin>capB||gmax[at]<0)return -1;
        return interval(X+gmax[at],C+w.cmin,R+rmin[at]).second;
    }
    I nonlinearUB(int node,int at,L X,L C,L R,L tv)const{
        I plain=simpleUB(node,at,X,C,R);
        if(plain<0||tv==inf)return plain;
        L lo=X+gmin[at],hi=X+gmax[at],x=clamp(H,lo,hi);
        if(x<=0)return 0;
        // Max of x*exp(-x/H) on the allowed quality interval is at
        // clamp(H,lo,hi). Reuse original V11 directed exponent routine.
        L den=Q+100000LL*(n-1);
        L scoreUpper=exact::exponential(x,den,Z(T)*(H-x)+Z(H)*tv,Z(T)*H).hi;
        I uu=astra_pareto::ceil_div_pos(I(scoreUpper)*astra_pareto::P*den,I(100)*T);
        return min(plain,uu);
    }
    void search(){
        int root=state(0,k);
        rootHi=nonlinearUB(0,root,Q,fixedBill,0,tangent(0,root,Q,fixedBill,0));
        vector<vector<Stored>> lab(totalStates);
        constexpr size_t capLabels=240000,capTrace=1500000;
        // First insert root; its trace is the sentinel. No fake task.
        AP startLabel(Q,fixedBill,0,capB);lab[root].push_back({startLabel,0,rootHi});live=1;addedLabels=1;
        L currentThreshold=threshold();L lastBestX=Q+bestSol.arcs.gain,lastBestC=bestSol.bill,lastBestR=bestSol.arcs.risk;
        auto add=[&](int node,int last,L X,L C,L R,uint32_t parent,int j){
            if(C>capB||I(C)+v[node].cmin>capB){++budgetCuts;return;}
            if(node==fullNode){
               ++completePaths;auto p=recover(parent,j);auto z=eval(p);
               if(z.bill!=C||Q+z.arcs.gain!=X||z.arcs.risk!=R)throw logic_error("sparse trace mismatch");
               offer(p);L xx=Q+bestSol.arcs.gain;
               if(xx!=lastBestX||bestSol.bill!=lastBestC||bestSol.arcs.risk!=lastBestR){
                   currentThreshold=threshold();lastBestX=xx;lastBestC=bestSol.bill;lastBestR=bestSol.arcs.risk;
               }
               return;
            }
            int at=state(node,last);auto&w=v[node];if(gmax[at]<0){++resourceRejects;return;}
            L tv=tangent(node,at,X,C,R);
            if(tv<=currentThreshold){++cutRejects;return;}
            auto& z=lab[at];I jj=J(C,R);
            for(auto& a:z)if(a.a.cost<=C&&a.a.x>=X&&a.a.j(capB)<=jj){++paretoCuts;return;}
            AP a(X,C,R,capB);SF s{gmin[at],gmax[at],w.cmin,w.cmax};
            if(mode>=1)for(auto& l:z)if(astra_pareto::pairwise(l.a,a,s,capB)){++affineCuts;return;}
            if(mode>=2&&z.size()>=2&&covered(a,z,s)){++unionCuts;return;}
            I up=nonlinearUB(node,at,X,C,R,tv);
            if(up<=bestLo){++upperCuts;return;}
            auto e=remove_if(z.begin(),z.end(),[&](const Stored& l){
                if(astra_pareto::old_pareto(a,l.a,capB)){++paretoCuts;return true;}
                if(mode>=1&&astra_pareto::pairwise(a,l.a,s,capB)){++affineCuts;return true;}
                return false;
            });
            live-=z.end()-e;z.erase(e,z.end());
            if(live>=capLabels||trace.size()>=capTrace){interrupted=memory=true;return;}
            trace.push_back({parent,uint16_t(j)});z.push_back({a,uint32_t(trace.size()-1),up});++live;++addedLabels;peakLive=max(peakLive,live);
            // Active capacity is not a mathematical RSS guarantee; retain
            // conservative memory caps and the external 256 MiB limit.
            if(mode>=2&&z.size()>=3)for(int h=0;h<(int)z.size()-1;){
                if(covered(z[h].a,z,s,h)){z.erase(z.begin()+h);--live;++unionCuts;}
                else ++h;
            }
        };
        for(size_t h=0;h<v.size()&&!interrupted;++h){
            if((h&127)==0&&sec()>stopAt){interrupted=true;break;}
            auto&w=v[h];
            for(uint32_t m=w.lastMask;m&&!interrupted;m&=m-1){
                int last=__builtin_ctz(m),at=state(h,last);auto& z=lab[at];
                if(z.empty())continue;
                ++expandedStates;
                int i=previous(h,last);
                for(auto& l:z){
                    if((++expandedLabels&63)==0&&sec()>stopAt){interrupted=true;break;}
                    if(l.upper<=bestLo){++upperCuts;continue;}
                    for(int a=0;a<k&&!interrupted;++a)if(w.child[a]>=0){
                        int j=ch[a][w.q[a]];
                        add(w.child[a],a,l.a.x+arc[i][j].gain,l.a.cost+w.output*job[j].fee,l.a.risk+arc[i][j].risk,l.trace,j);
                    }
                }
                // Never remove a partially expanded state on interruption;
                // its upper covers any branch not yet inserted.
                if(!interrupted){live-=z.size();vector<Stored>().swap(z);}
            }
        }
        if(interrupted){
            I frontier=0;
            for(auto& z:lab)for(auto& l:z)frontier=max(frontier,l.upper);
            rootHi=min(rootHi,max({frontier,bestHi,otherHi}));
        }
    }
};
SparseResource resourceGraph;
bool sparseUsed=false;
string show(I x){bool neg=x<0;if(neg)x=-x;string s;do{s.push_back(char('0'+x%10));x/=10;}while(x);if(neg)s.push_back('-');reverse(s.begin(),s.end());return s;}
long double pts(I x){return 100.L*(long double)x/astra_pareto::P/(Q+100000LL*(n-1));}

}

namespace astra_chain {
// Exact integral support functions, rational logarithm lower certificates.
auto &rg=resourceGraph;
using ZZ=__int128_t;
struct Plane {L h; vector<ZZ> u; ZZ cutoff;};
vector<Plane> bank;
uint64_t calls=0,cut=0,leaf=0,floors=0,passes=0;
Seq path;
ZZ floorRatio(ZZ x,ZZ d){return x/d-(x%d<0);}
ZZ threshold(L H){
 const ZZ x=Q+bestSol.arcs.gain;
 const ZZ s=x+H,delta=x-H;
 if(x==0)return -(ZZ(1)<<124);
 const ZZ num=delta>=0?2*delta:2*delta*s,den=delta>=0?s:s*s-delta*delta;
 const ZZ u=ZZ(H)*500000*capB;
 return (ZZ(H-Q)*500000*capB-ZZ(H)*capB*bestSol.arcs.risk-ZZ(500000)*H*(bestSol.bill-fixedBill))
      + (u/den)*num+floorRatio((u%den)*num,den);
}
ZZ edgeW(L H,L g,L r,L c){
 return (ZZ(500000)*g-ZZ(H)*r)*capB - ZZ(500000)*H*c;
}
void refresh(){for(auto &p:bank)p.cutoff=threshold(p.h);}
L price(L H){
 Plane plane{H,vector<ZZ>(rg.totalStates),0};vector<signed char> pick(rg.totalStates,-1);
 for(int h=(int)rg.size()-1;h>=0;--h){
    if(!(h&255)&&sec()>stopAt)return -1;
    auto &w=rg.v[h];if(h==rg.fullNode)continue;
    for(unsigned m=w.lastMask;m;m&=m-1){
      int l=__builtin_ctz(m),at=rg.state(h,l),i=rg.previous(h,l);
      ZZ z=-(ZZ(1)<<124);
      for(int a=0;a<k;++a)if(w.child[a]>=0){
        int j=ch[a][w.q[a]];
        auto e=arc[i][j];ZZ v=edgeW(H,e.gain,e.risk,w.output*job[j].fee)+plane.u[rg.state(w.child[a],a)];
        if(v>z){z=v;pick[at]=a;}
      }
      if(pick[at]<0)throw logic_error("unreachable terminal");
      plane.u[at]=z;
    }
 }
 Seq p;
 for(int h=0,l=k;h!=rg.fullNode;){
   int a=pick[rg.state(h,l)];p.push_back(ch[a][rg.v[h].q[a]]);h=rg.v[h].child[a];l=a;
 }
 auto v=eval(p);if(v.bill>=INF||edgeW(H,v.arcs.gain,v.arcs.risk,v.bill-fixedBill)!=plane.u[0])throw logic_error("bad trace");
 offer(p);++passes;bank.push_back(move(plane));refresh();
 sort(bank.begin(),bank.end(),[](auto&a,auto&b){return (long double)(a.u[0]-a.cutoff)/a.h<(long double)(b.u[0]-b.cutoff)/b.h;});
 size_t limit=min<size_t>(12,(32ULL<<20)/(sizeof(ZZ)*rg.totalStates));
 if(bank.size()>limit)bank.pop_back();
 return Q+v.arcs.gain;
}
bool visit(int h,int l,L g,L r,L c){
 if(!(++calls&16383)&&sec()>stopAt)return false;
 auto &w=rg.v[h];if(c+w.cmin+fixedBill>capB){++floors;return true;}
 int at=rg.state(h,l);
 for(auto &p:bank)if(edgeW(p.h,g,r,c)+p.u[at]<=p.cutoff){++cut;return true;}
 if(h==rg.fullNode){++leaf;ZZ old=bestLo;offer(path);if(old!=bestLo)refresh();return true;}
 int i=rg.previous(h,l);
 pair<ZZ,int> tries[KMAX];int m=0;
 auto &p=bank[0];
 for(int a=0;a<k;++a)if(w.child[a]>=0){
   int j=ch[a][w.q[a]];auto e=arc[i][j];ZZ v=edgeW(p.h,e.gain,e.risk,w.output*job[j].fee)+p.u[rg.state(w.child[a],a)];
   tries[m++]={-v,a};
 }
 sort(tries,tries+m);
 for(int f=0;f<m;f++){
   int a=tries[f].second,j=ch[a][w.q[a]];auto e=arc[i][j];path.push_back(j);
   if(!visit(w.child[a],a,g+e.gain,r+e.risk,c+w.output*job[j].fee))return false;
   path.pop_back();
 }
 return true;
}

bool price_stage(double end){
 stopAt=end;
 L lo=1,hi=Q+100000LL*(n-1),h=max(1,Q+bestSol.arcs.gain);
 while(lo<=hi&&sec()<stopAt){
   L x=price(h);if(x<0)break;
   if(bank[0].u[0]<=bank[0].cutoff||x==h)break;
   if(x>h)lo=h+1;else hi=h-1;
   h=(lo+hi)/2;
 }
 bool complete=!bank.empty()&&sec()<stopAt&&visit(0,k,0,0,0);
 cerr<<"Tangent passes="<<passes<<" calls="<<calls<<" leaves="<<leaf<<" complete="<<complete<<"\n";
 vector<Plane>().swap(bank);path.clear();
 return complete&&have&&otherHi<=bestLo;
}
}
