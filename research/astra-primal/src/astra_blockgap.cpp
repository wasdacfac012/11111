// AstraJoint. A stand-alone upper-bound calculator, no solution generation.
// Input is the instance, optionally followed by a 1-based permutation
// when the first argument is '-'. Without arguments, no witness is used.
// Build with -std=c++17 -O3. See RESULTS.md for diagnostics and assumptions.
#include <bits/stdc++.h>
using namespace std;
namespace routing {
using I64 = long long;
using Seq = vector<int>;
constexpr int Max=501;
constexpr I64 INF=1LL<<61;
using Clock=chrono::steady_clock;
inline const auto start=Clock::now();
inline double sec(){return chrono::duration<double>(Clock::now()-start).count();}
struct Link {
 int gain=0,risk=0;
 Link operator+(Link b)const{return {gain+b.gain,risk+b.risk};}
 Link operator-(Link b)const{return {gain-b.gain,risk-b.risk};}
};
struct Load {
 I64 tok=0,fee=0;
 Load operator+(Load b)const{return {tok+b.tok,fee+b.fee};}
 Load operator-(Load b)const{return {tok-b.tok,fee-b.fee};}
};
inline I64 flip(Load a,Load b){return b.tok*a.fee-a.tok*b.fee;}
inline int n,Q,Lo[Max],Hi[Max],edges;
inline I64 capB,fixedBill;
inline double invB;
inline Link arc[Max][Max];
inline Load job[Max];
inline Seq pre[Max],post[Max],topo;
inline bitset<Max> preds[Max],succs[Max];
inline bool flat=true,freeRun=true;

struct Sol {
 I64 bill=INF;
 Link arcs;
};
inline Sol eval(const Seq&p) {
 if(int(p.size())!=n)return {};
 bitset<Max> seen;
 Sol a{fixedBill,{}};
 I64 tokens=0;
 int prior=n;
 for(int i=0;i<n;i++) {
    int u=p[i];
    if(u<0||u>=n||seen.test(u)||i<Lo[u]||i>Hi[u]||(preds[u]&~seen).any())return {};
    a.bill+=tokens*job[u].fee;tokens+=job[u].tok;
    a.arcs=a.arcs+arc[prior][u];prior=u;seen.set(u);
 }
 return a;
}
// Task data have nonnegative fixed point fields with at most 3 decimal places.
struct AstraTextReader {
 unsigned char buf[65536];
 size_t cursor=0,available=0;
 int get(){
    if(cursor==available){
        available=fread(buf,1,sizeof(buf),stdin);cursor=0;
        if(!available)return EOF;
    }
    return buf[cursor++];
 }
 static bool space(int c){return c==' ' || (c>=9&&c<=13);}
 static bool digit(int c){return c>='0'&&c<='9';}
 int first(){
    int c=get();while(space(c))c=get();
    return c;
 }
 // Call only after the last expected token.
 bool finish(){return first()==EOF && !ferror(stdin);}
 // Parse a complete whitespace-delimited field. Check the bound BEFORE each
 // multiply, and narrow only after validating the exact (scaled) value.
 template<class T>
 bool number(T& out,I64 lo,I64 hi,bool scaled=false,bool orderId=false){
    int c=first();
    const I64 cap=scaled?hi/1000:hi;
    I64 value=0;
    int remaining=10;
    bool seen=false;
    while(digit(c)){
        if(orderId&&remaining--==0)return false;
        int d=c-'0';
        if(value>cap/10||(value==cap/10&&d>cap%10))return false;
        value=value*10+d;seen=true;c=get();
    }
    if(scaled){
        value*=1000;
        if(c=='.'){
            int factor=100;
            for(c=get();digit(c);c=get()){
                if(!factor)return false;
                value+=factor*(c-'0');factor/=10;seen=true;
            }
        }
    }
    if(!seen||(!space(c)&&c!=EOF)||value<lo||value>hi)return false;
    out=static_cast<T>(value);
    return true;
 }
 bool load(){
    I64 initial;
    if(!number(n,1,Max-1)||!number(initial,1,200000)||
       !number(capB,1,1000000000000000LL))return false;
    invB=1./capB;
    for(int u=0;u<n;u++){
        int quality;
        I64 outputPrice;
        if(!number(quality,0,100000,true)||!number(job[u].tok,0,50000)||
           !number(job[u].fee,1,10000)||!number(outputPrice,1,10000))return false;
        Q+=quality;
        fixedBill+=job[u].fee*initial+job[u].tok*outputPrice;
        flat&=flip(job[u],job[0])==0;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(!number(arc[i][j].gain,0,100000,true))return false;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(!number(arc[i][j].risk,0,1000,true))return false;
    }
    if(!number(edges,0,5000))return false;
    freeRun=edges==0;
    for(int i=0;i<edges;++i){
       int x,y;
       if(!number(x,1,n)||!number(y,1,n)||x==y)return false;
       --x;--y;
       if(preds[y].test(x))return false;
       preds[y].set(x);
       pre[y].push_back(x);post[x].push_back(y);
    }
    int deg[Max];
    for(int u=0;u<n;u++){
       if(!number(Lo[u],1,n)||!number(Hi[u],Lo[u],n))return false;
       --Lo[u];--Hi[u];
       freeRun&=Lo[u]==0&&Hi[u]==n-1;
       deg[u]=pre[u].size();if(!deg[u])topo.push_back(u);
    }
    for(int i=0;i<n;i++){
       if(i>=int(topo.size()))return false;
       int u=topo[i];
       Lo[u]=max(Lo[u],int(preds[u].count()));
       for(int v:post[u]){
         preds[v]|=preds[u];preds[v].set(u);Lo[v]=max(Lo[v],Lo[u]+1);
         if(!--deg[v])topo.push_back(v);
       }
    }
    for(auto it=topo.rbegin();it!=topo.rend();++it){
       int u=*it;Hi[u]=min(Hi[u],n-1-int(succs[u].count()));
       if(Lo[u]>Hi[u])return false;
       for(int v:pre[u]){succs[v]|=succs[u];succs[v].set(u);Hi[v]=min(Hi[v],Hi[u]-1);}
    }
    return true;
 }
};
}


// Equal-length block transport. The original route is kept unless improving
// under exact original-instance validation.
#include "astra_gap.hpp"
namespace blockgap {
using namespace routing;
using L=I64;
struct Unit { int a,b;L o=0,p=0;int lo=0,hi=0;bool mobile=false; };
struct Run {
 Seq best;
 long double objective;
 mt19937_64 rng;
 double end;
 int trials=0, wins=0, maxmob=0, phases=0;
 Run(Seq p,uint64_t seed,double until):best(move(p)),objective(score(eval(best))),rng(seed),end(until){}
 static long double score(const Sol&p){
   int q=Q+p.arcs.gain;
   return p.bill<=capB&&q>0?logl((long double)q)-(long double)p.bill/capB-(long double)p.arcs.risk/500000.L:-1e100L;
 }
 bool expired(){return sec()>=end-.008;}
 double avg(int a,int b){return a==n||b==n?0.:arc[a][b].gain-49.*arc[a][b].risk;}
 vector<int> select(int k,int style){
    vector<pair<double,int>> scored;
    vector<bitset<Max>> edgeBan(n-k+1);
    for(int t=0;t+k<=n;t++){
       double weak=0, interior=0;
       if(t)weak+=avg(best[t-1],best[t]);
       if(t+k<n)weak+=avg(best[t+k-1],best[t+k]);
       for(int h=0;h<k;h++){
          int i=best[t+h];edgeBan[t]|=preds[i]|succs[i];
          if(h)interior+=avg(best[t+h-1],i);
       }
       double random=generate_canonical<double,32>(rng);
       double merit=random;
       if(style%4!=3)merit+=(style%4==0?.8:style%4==1?1.4:.25)*(-weak+interior/max(1,k-1))/125000.;
       scored.push_back({merit,t});
    }
    sort(scored.begin(),scored.end(),greater<pair<double,int>>());
    vector<int> answer;bitset<Max> banned,occupy;
    for(auto [merit,t]:scored){
       bool ok=true;
       for(int i=t;i<t+k;i++)if(occupy[i]||banned[best[i]]){ok=false;break;}
       if(!ok)continue;
       answer.push_back(t);banned|=edgeBan[t];
       for(int i=max(0,t-1);i<min(n,t+k+1);i++)occupy.set(i);
    }
    sort(answer.begin(),answer.end());return answer;
 }
 bool pass(const vector<int>&start,int length){
    if(start.size()<2||expired())return false;
    vector<Unit> f; vector<int> ranks,idx(n);
    int old=0;L base=fixedBill,quality=Q;
    for(int a:start){if(old<a)f.push_back({old,a,0,0,0,0,false});f.push_back({a,a+length,0,0,0,0,true});old=a+length;}
    if(old<n)f.push_back({old,n,0,0,0,0,false});
    int m=f.size();vector<int> positions;
    for(const auto& x:f)positions.push_back(x.a);
    vector<L> O(m),P(m);vector<int> lo(m),hi(m);
    for(int j=0;j<m;j++){
       auto &q=f[j];int low=0, high=n-(q.b-q.a);
       if(q.mobile)ranks.push_back(j);
       for(int k=q.a;k<q.b;k++){
          int i=best[k];idx[i]=j;
          base+=q.o*job[i].fee;q.o+=job[i].tok;q.p+=job[i].fee;
          low=max(low,Lo[i]-(k-q.a));high=min(high,Hi[i]-(k-q.a));
          if(k>q.a)quality+=arc[best[k-1]][i].gain;
       }
       if(q.mobile){
          lo[j]=lower_bound(positions.begin(),positions.end(),low)-positions.begin();
          hi[j]=upper_bound(positions.begin(),positions.end(),high)-positions.begin()-1;
       }else lo[j]=hi[j]=j;
       if(lo[j]>j||hi[j]<j)return false;
       O[j]=q.o;P[j]=q.p;
    }
    vector<pair<int,int>> edges;vector<bitset<Max>> dedup(m);
    for(int i=0;i<n;i++)for(int j:post[i]){
       int a=idx[i],b=idx[j];if(a!=b&&!dedup[a].test(b)){dedup[a].set(b);edges.push_back({a,b});}
    }
    Seq ord(m);iota(ord.begin(),ord.end(),0);
    auto gain=[&](int i,int j){return arc[best[f[i].b-1]][best[f[j].a]].gain;};
    auto risk=[&](int i,int j){return arc[best[f[i].b-1]][best[f[j].a]].risk;};
    ++phases;maxmob=max(maxmob,(int)ranks.size());
    if(!astra_gap::improve(ord,ranks,O,P,lo,hi,edges,quality,base,capB,gain,risk,[&](){return expired();},6))return false;
    Seq proposal;proposal.reserve(n);
    for(int x:ord)proposal.insert(proposal.end(),best.begin()+f[x].a,best.begin()+f[x].b);
    auto actual=eval(proposal);auto gain_real=score(actual);
    if(gain_real<=objective+1e-16L)return false;
    objective=gain_real;best.swap(proposal);++wins;return true;
 }
 void run(int kmax, int limit){
   static constexpr int sizes[]={2,3,4,5,7,9,3,2,6,4,2,8};
   while(!expired()&&(!limit||trials<limit)&&n>4){
     int k=max(2,min({sizes[trials%12],n/3,kmax}));
     auto selection=select(k,trials);
     pass(selection,k); ++trials;
   }
 }
};
}
int main(int argc,char**argv){
 using namespace routing;
 if(argc<2)return 2;
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 3;
 Seq p;ifstream inp(argv[1]);int i;while(inp>>i)p.push_back(i-1);
 if(eval(p).bill>capB)return 4;
 blockgap::Run e(move(p),argc>3?strtoull(argv[3],nullptr,10):15076213,argc>2?atof(argv[2]):.95);
 e.run(argc>5?atoi(argv[5]):9,argc>4?atoi(argv[4]):0);
 if(eval(e.best).bill>capB)return 5;
 for(int k=0;k<n;++k)cout<<e.best[k]+1<<(k+1==n?'\n':' ');
 cerr<<"trials="<<e.trials<<" accepted="<<e.wins<<" phases="<<e.phases<<" max_mobile="<<e.maxmob<<" seconds="<<sec()<<'\n';
}
