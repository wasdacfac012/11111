// Exact all-start two-band sweep on an incumbent; development diagnostic.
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


#include "../src/portfolio_pair.hpp"
#include "spatial_sweep.hpp"
namespace all_bands {
using namespace routing;
using namespace astra_portfolio;
struct Pack {
    std::vector<astra_spatial::BandOpt> p;
    std::vector<Opt> w;
};
struct Stat {
   std::size_t bands=0,nodes=0,comparisons=0,visited=0;
   int accepted=0,paired=0,rescued=0;
   bool all_enumerated=true,complete=false;
};
Seq run(const Seq& warm,double end,int maxlen,Stat& stat){
   Seq answer=warm;
   Pack V;
   const auto init=eval(warm);
   const LL B=capB,X=Q+init.arcs.gain,slack=B-init.bill;
   double build_end=std::min(.50*end,end-.035);
   auto stop_build=[&]{return sec()>=build_end||V.p.size()>80000;};
   auto stop=[&]{return sec()>=end-.014;};
   for(int k=2;k<=maxlen&&k<=n;++k){
      int step=k%2?1:-1;
      for(int i=step>0?0:n-k;0<=i&&i+k<=n;i+=step){
         if(stop_build()){stat.all_enumerated=false;break;}
         auto r=astra_band::enumerate(warm,i,i+k,n,
           [&](int t){return std::make_pair(Lo[t],Hi[t]);},
           [&](int a,int b){return preds[b][a];},
           [&](int a){return std::make_pair(job[a].tok,job[a].fee);},
           [&](int a,int b){return std::make_pair(arc[a][b].gain,arc[a][b].risk);},stop_build);
         astra_band::pareto_joint(r.options,capB);
         stat.all_enumerated&=r.complete;
         ++stat.bands;stat.visited+=r.visited;
         for(const auto&q:r.options){
            if(!q.dc&&!q.dg&&!q.dr)continue;
            V.p.push_back({i,i+k,q.dc,q.dg,q.dr});
            V.w.push_back(q);
         }
      }
      if(!stat.all_enumerated)break;
   }
   Delta d{};
   int left=-1,right=-1;
   for(int i=0;i<(int)V.p.size();++i){
      if(stop()){stat.all_enumerated=false;break;}
      const auto o=V.p[i];
      if(o.dc>slack)continue;
      auto x=Delta{o.dg,o.dr,o.dc};++stat.comparisons;
      if(compare(X,x,d,B,stop)==1){d=x;left=i;right=-1;}
   }
   if(!stop()){
      auto r=astra_spatial::best_two(V.p,X,slack,B,stop);
      stat.nodes=r.nodes;stat.comparisons+=r.comparisons;
      stat.complete=r.complete&&stat.all_enumerated;
      if(r.left>=0){
         auto x=Delta{r.dg,r.dr,r.dc};
         auto a=compare(X,x,d,B,stop);
         if(a==1){left=r.left;right=r.right;d=x;}
         else if(a==2)stat.complete=false;
      }
   }
   if(left>=0){
      for(int i:{left,right})if(i>=0)
         std::copy_n(V.w[i].order.begin(),V.p[i].r-V.p[i].l,answer.begin()+V.p[i].l);
      auto q=eval(answer);
      if(q.bill>B||q.bill!=init.bill+d.c||q.arcs.gain!=init.arcs.gain+d.g||q.arcs.risk!=init.arcs.risk+d.r)throw std::logic_error("sweep final accounting failed");
      stat.accepted=1;stat.paired=right>=0;
      stat.rescued=right>=0&&std::max(V.p[left].dc,V.p[right].dc)>slack;
   }
   return answer;
}
}
int main(int argc,char**argv){
   using namespace routing;
   if(argc<2)return 2;
   AstraTextReader rd;if(!rd.load()||!rd.finish())return 3;
   Seq p;std::ifstream f(argv[1]);int a;
   while(f>>a)p.push_back(a-1);
   if(eval(p).bill>capB)return 4;
   all_bands::Stat s;
   try{p=all_bands::run(p,argc>2?std::atof(argv[2]):.50,argc>4?std::clamp(std::atoi(argv[4]),2,8):6,s);}
   catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 5;}
   for(int j=0;j<n;++j)std::cout<<p[j]+1<<(j+1==n?'\n':' ');
   std::cerr<<"trials=1 bands="<<s.bands<<" visited="<<s.visited<<" nodes="<<s.nodes<<" comparisons="<<s.comparisons
    <<" accepted="<<s.accepted<<" paired="<<s.paired<<" rescued="<<s.rescued<<" all_enumerated="<<s.all_enumerated
    <<" complete="<<s.complete<<" seconds="<<sec()<<'\n';
}
