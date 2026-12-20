// Astra budget portfolio: conditionally exact local bands and coupled price-bill joins.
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


#include "portfolio_pair.hpp"
namespace project {
using namespace routing;
using namespace astra_portfolio;
struct Config {double end=.55;uint64_t seed=15076213;int rounds=0,bank=14;std::string mode="pair",guide="conflict";bool proof=false;std::vector<std::pair<int,int>> fixed;};
struct Bank {int l=0,h=0;std::vector<Opt> o;bool complete=true;};
struct Move {int l=-1,li=-1,r=-1,ri=-1;Delta d;};
struct Stat {
 long long trials=0,bands=0,options=0,visited=0,pairs=0,rescues=0,accepted=0,twoband=0,completed=0,crosswin=0,compares=0,proposals=0,supported=0,weak=0;
 LL last_c1=0,last_c2=0,last_slack=0;
};
constexpr double Bad=1e100;
template<class Stop>
std::vector<int> hungarian(const std::vector<double>& w,int n,Stop stop) {
 std::vector<double> u(n+1),v(n+1),d(n+1); std::vector<int> p(n+1),way(n+1);
 std::vector<unsigned char> used(n+1);
 for(int i=1;i<=n;++i){
   if(stop())return {};
   p[0]=i;int j=0;
   std::fill(d.begin(),d.end(),Bad);std::fill(used.begin(),used.end(),0);
   do{
     if(stop())return {};
     used[j]=1;int a=p[j],best=-1;double dx=Bad;
     for(int b=1;b<=n;++b)if(!used[b]){
       double z=w[(a-1)*n+b-1];
       if(z<Bad){z-=u[a]+v[b];if(z<d[b]){d[b]=z;way[b]=j;}}
       if(d[b]<dx){dx=d[b];best=b;}
     }
     if(best<0)return {};
     for(int b=0;b<=n;++b){if(used[b]){u[p[b]]+=dx;v[b]-=dx;}else if(d[b]<Bad)d[b]-=dx;}
     j=best;
   }while(p[j]);
   do{int a=way[j];p[j]=p[a];j=a;}while(j);
 }
 std::vector<int> ans(n);for(int j=1;j<=n;++j)ans[p[j]-1]=j-1;return ans;
}
struct Event {int x,y,z,k;double weight;}; // incumbent ranks x,y[,z] and relaxed preferred start k
struct Search {
 Config cfg; Stat s; Seq p; Sol obj; std::mt19937_64 rng;
 std::vector<Event> clashes; std::vector<double> help;
 explicit Search(Config a,Seq q):cfg(std::move(a)),p(std::move(q)),obj(eval(p)),rng(cfg.seed){}
 bool stop()const{return sec()>=cfg.end-.013;}
 double ur(){return std::generate_canonical<double,32>(rng);}
 LL X()const{return Q+obj.arcs.gain;}
 double edge(int u,int v)const{return double(arc[u][v].gain)/std::max(1LL,X())-double(arc[u][v].risk)/500000.;}
 bool gt(Delta a,Delta b,bool& ok){
    ++s.compares;
    int k=compare(X(),a,b,capB,[&](){return stop();});
    if(k==2){ok=false;return false;}
    return k>0;
 }
 void guide(){
    help.assign(n,0.);clashes.clear(); 
    for(int r=0;r<n;r++){
       auto i=p[r];int a=r?p[r-1]:n,b=r+1<n?p[r+1]:n;
       help[r]=-edge(a,i)-edge(i,b);
    }
    if(cfg.guide=="random"||cfg.guide=="weak"||n<4||cfg.end-sec()<.075)return;
    const double horizon=std::min(cfg.end-.03,sec()+std::min(.12,(cfg.end-sec())*.28));
    auto timeup=[&](){return sec()>=horizon;};
    int N=n+1;
    std::vector<double> A(N*N,Bad),D(n*n,Bad);
    for(int i=0;i<n;i++){
       if((i&7)==0&&timeup())return;
       int j=p[i];
       for(int k=std::max(0,i-10);k<std::min(n,i+11);++k){
          int h=p[k];
          if(j!=h&&!preds[j][h]&&!(succs[j]&preds[h]).any()&&std::max(Lo[j],Lo[h]-1)<=std::min(Hi[j],Hi[h]-1))
              A[i*N+k]=-edge(j,h);
          if(k<Lo[j]||k>Hi[j])continue;
          if(i==k){D[i*n+k]=0.;continue;}
          int l=k?p[k-1]:n,r=k+1<n?p[k+1]:n;
          if(l==j)l=h;
          if(r==j)r=h;
          D[i*n+k]=edge(l,h)+edge(h,r)-edge(l,j)-edge(j,r)+.00011*std::abs(i-k);
       }
       if(Lo[j]==0&&preds[j].none())A[n*N+i]=0.;
       if(Hi[j]==n-1&&succs[j].none())A[i*N+n]=0.;
       if(i+1<n)A[i*N+i+1]=-edge(p[i],p[i+1]); // validated anchor stays representable
    }
    A[n*N]=0.; // actual dummy start is column 0
    A[(n-1)*N+n]=0.;
    auto a=hungarian(A,N,timeup);if(a.empty())return;
    std::vector<int> d;
    if(cfg.guide=="conflict"){d=hungarian(D,n,timeup);if(d.empty())return;}
    for(int i=0;i<n;++i){
       int k=a[i];
       if(k>=n||k==i+1)continue;
       ++s.proposals;
       if(std::abs(i-k)>=8)continue;
       if(!d.empty()&&d[k]==d[i]+1)continue;
       int j=p[i],v=p[k];int h=i+1<n?p[i+1]:n,l=k?p[k-1]:n;
       double w=std::max(0.00003,2*edge(j,v)-edge(j,h)-edge(l,v));
       int want=d.empty()?i:d[i];
       clashes.push_back({i,k,-1,want,w});
       int h2=a[k];
       if(h2<n&&h2!=i&&std::max({i,k,h2})-std::min({i,k,h2})<8&&(d.empty()||d[h2]!=d[i]+2)){
          double w2=std::max(.0,edge(p[k],p[h2])-(k+1<n?edge(p[k],p[k+1]):0.));
          clashes.push_back({i,k,h2,want,w+w2});
       }
    }
 }
 // Exact structural support of a pinned adjacency fragment in an incumbent band.
 bool support_at(int l,int h,const Event&e,int t)const{
    int m=h-l;
    int lower[8],upper[8];
    for(int a=0;a<m;a++){lower[a]=std::max(l,Lo[p[l+a]]);upper[a]=std::min(h-1,Hi[p[l+a]]);}
    lower[e.x-l]=upper[e.x-l]=t;lower[e.y-l]=upper[e.y-l]=t+1;
    if(e.z>=0)lower[e.z-l]=upper[e.z-l]=t+2;
    for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)if(preds[p[l+b]][p[l+a]])lower[b]=std::max(lower[b],lower[a]+1);
    for(int b=m-1;b>=0;b--)for(int a=0;a<b;a++)if(preds[p[l+b]][p[l+a]])upper[a]=std::min(upper[a],upper[b]-1);
    unsigned used=0;
    for(int r=l;r<h;r++){
       int z=-1;
       for(int a=0;a<m;a++)if(!(used>>a&1)&&lower[a]<=r&&upper[a]>=r&&(z<0||upper[a]<upper[z]))z=a;
       if(z<0)return false;
       used|=1u<<z;
    }
    return true;
 }
 double support(int l,int h,const Event&e)const{
    if(e.x<l||e.x>=h||e.y<l||e.y>=h||(e.z>=0&&(e.z<l||e.z>=h)))return 0.;
    int u=p[e.x],v=p[e.y];
    int a=std::max({l,Lo[u],Lo[v]-1}),b=std::min({h-2,Hi[u],Hi[v]-1});
    if(e.z>=0){int z=p[e.z];a=std::max(a,Lo[z]-2);b=std::min({b,h-3,Hi[z]-2});}
    if(a>b)return 0.;
    double val=0.;
    for(int t=a;t<=b;t++)if(support_at(l,h,e,t))
      val=std::max(val,e.weight/(1.+.20*std::abs(e.k-t)));
    return val;
 }
 std::vector<std::pair<int,int>> pick(){
    if(!cfg.fixed.empty())return cfg.fixed;
    std::vector<std::pair<double,int>> rank;
    std::vector<std::pair<LL,int>> refunds;
    static const int lens[]={5,6,5,7,6,8};
    int len=std::min(n,lens[s.trials%6]);
    for(int l=0;l+len<=n;++l){
       int h=l+len;
       double w=0.;
       if(cfg.guide!="random"){
          for(int t=l;t<h;t++)w+=help[t];
          w*=.21;
          if((s.trials%4)!=0){for(const auto&e:clashes)w+=.8*support(l,h,e);}
       }
       w+=(n<=12?1.:.8)*(.004*ur());
       if(s.trials%3==2){
         auto a=job[p[l]],b=job[p[h-1]];
         double swapcost=double(a.tok*b.fee-b.tok*a.fee);
         if(cfg.guide!="random")w+=.10*std::abs(swapcost)/std::max(1LL,capB/n);
       }
       rank.emplace_back(w,l);
       if(cfg.guide!="random"){
          // Componentwise Smith surplus is optimistic. Ranking only; exact
          // enumeration below recovers the actually feasible refund donors.
          LL credit=0;
          for(int i=l;i<h;i++)for(int j=i+1;j<h;j++){
             auto a=job[p[i]],b=job[p[j]];
             if(!preds[p[j]][p[i]]&&Lo[p[j]]<=i&&Hi[p[i]]>=j)
                 credit+=std::max(0LL,a.tok*b.fee-b.tok*a.fee);
          }
          refunds.emplace_back(credit,l);
       }
    }
    int K=std::min<int>(cfg.bank,rank.size());
    partial_sort(rank.begin(),rank.begin()+K,rank.end(),std::greater<std::pair<double,int>>());
    std::vector<std::pair<int,int>> ans;
    int quota=std::max(0,cfg.guide=="random"?0:K/3);
    for(int k=0;k<K-quota;++k)ans.emplace_back(rank[k].second,rank[k].second+len);
    if(quota){
      std::sort(refunds.begin(),refunds.end(),std::greater<std::pair<LL,int>>());
      for(auto [saving,l]:refunds){
         if((int)ans.size()>=K||saving==0)break;
         if(std::find(ans.begin(),ans.end(),std::make_pair(l,l+len))==ans.end())ans.emplace_back(l,l+len);
      }
    }
    for(int k=0;(int)ans.size()<K&&k<K;++k){
       int l=rank[k].second;
       if(std::find(ans.begin(),ans.end(),std::make_pair(l,l+len))==ans.end())ans.emplace_back(l,l+len);
    }
    // When highest priorities cluster, inject distributed refund/donor opportunities.
    int fallback=std::min(n-len+1,3);
    for(int k=0;k<fallback;++k){
       int u=(n-len)*(2*k+1)/(2*fallback);
       u=std::min(n-len,u+int(rng()%unsigned(std::max(1,len-1))));
       if(std::find(ans.begin(),ans.end(),std::make_pair(u,u+len))==ans.end())ans.emplace_back(u,u+len);
    }
    return ans;
 }
 Move single(const std::vector<Bank>& bank,bool& ok){
    Move best;
    LL slack=capB-obj.bill;
    for(int l=0;l<(int)bank.size();++l){
      for(int j=0;j<(int)bank[l].o.size();++j){
       Opt b=bank[l].o[j];
       auto d=delta(b);
       if(d.c<=slack&&gt(d,best.d,ok))best={l,j,-1,-1,d};
       if(!ok||stop())return best;
      }
    }
    return best;
 }
 Move connected(const std::vector<Bank>& bank,Move best,bool& ok,bool reject_over){
    LL slack=capB-obj.bill;
    for(int l=0;l<(int)bank.size();++l)for(int r=l+1;r<(int)bank.size();++r){
       if(stop()){ok=false;return best;}
       if(!(bank[l].h<bank[r].l||bank[r].h<bank[l].l))continue;
       auto no_effect=[](const Bank& b){
          return b.o.empty()||(b.o.size()==1&&b.o[0].dc==0&&b.o[0].dg==0&&b.o[0].dr==0);
       };
       if(no_effect(bank[l])||no_effect(bank[r]))continue;
       ++s.pairs;
       auto d=join(bank[l].o,bank[r].o,X(),slack,capB,reject_over,[&]{return stop();});
       s.compares+=d.comparisons;ok&=d.complete;
       if(d.l>=0&&gt(d.d,best.d,ok))best={l,d.l,r,d.r,d.d};
       if(!ok)return best;
    }
    return best;
 }
 bool round(){
    ++s.trials;
    auto R=pick();
    bool clean=true;
    std::vector<Bank> B;B.reserve(R.size());
    for(auto [a,b]:R){
       if(stop()){clean=false;break;}
       auto v=astra_band::enumerate(p,a,b,n,
             [&](int u){return std::make_pair(Lo[u],Hi[u]);},
             [&](int u,int v){return preds[v][u];},
             [&](int u){return std::make_pair(job[u].tok,job[u].fee);},
             [&](int u,int v){return std::make_pair(arc[u][v].gain,arc[u][v].risk);},
             [&](){return stop();});
       astra_band::pareto_joint(v.options,capB);
       s.visited+=v.visited;s.options+=v.options.size();++s.bands;
       if(std::any_of(clashes.begin(),clashes.end(),[&](const Event&e){return support(a,b,e)>0.;}))++s.supported;
       else ++s.weak;
       clean&=v.complete;
       B.push_back({a,b,std::move(v.options),v.complete});
    }
    bool ok=true;
    Move one=single(B,ok),go=one;
    if(cfg.mode!="one"&&!stop()&&ok)go=connected(B,go,ok,cfg.mode=="nodebt");
    if(cfg.mode=="audit"&&!stop()&&ok){
       bool ok2=true;auto limited=connected(B,one,ok2,true);
       auto score=[&](Delta d){
          LL norm=Q+100000LL*(n-1);
          if(!norm)return 100*expl(-static_cast<long double>(obj.bill)/capB);
          return 100.*(X()+d.g)/norm*expl(-static_cast<long double>(obj.bill+d.c)/capB
                                        -static_cast<long double>(obj.arcs.risk+d.r)/500000.);
       };
       std::cerr<<std::setprecision(14)<<"audit_same_bank=1 anchor="<<score({})<<" one="<<score(one.d)
                <<" nodebt="<<score(limited.d)<<" pair="<<score(go.d)<<" audit_complete="<<(clean&&ok&&ok2&&!stop())
                <<" one_cost="<<one.d.c<<" nodebt_cost="<<limited.d.c<<" pair_cost="<<go.d.c<<'\n';
    }
    clean&=ok&&!stop();
    if(clean)++s.completed;
    if(go.l<0)return false;
    Seq q=p;
    auto put=[&](int k,int j0) {
      const auto& b=B[k];const auto& opt=b.o[j0];
      std::copy_n(opt.order.begin(),b.h-b.l,q.begin()+b.l);
    };
    put(go.l,go.li);
    if(go.r>=0)put(go.r,go.ri);
    auto nv=eval(q);
    if(nv.bill>capB||nv.bill!=obj.bill+go.d.c||nv.arcs.gain!=obj.arcs.gain+go.d.g||nv.arcs.risk!=obj.arcs.risk+go.d.r)
       throw std::logic_error("band additivity or feasibility check failed");
    s.last_slack=capB-obj.bill;s.last_c1=B[go.l].o[go.li].dc;s.last_c2=go.r>=0?B[go.r].o[go.ri].dc:0;
    if(go.r>=0){
       ++s.twoband;
       if(std::max(s.last_c1,s.last_c2)>s.last_slack)++s.rescues;
       bool ok0=true;
       if(gt(go.d,one.d,ok0))++s.crosswin;
    }
    ++s.accepted;p.swap(q);obj=nv;return true;
 }
 void run(){
    if(n<2)return;
    guide();
    while(!stop()&&(!cfg.rounds||s.trials<cfg.rounds)){
       bool yes=round();
       if(!cfg.fixed.empty())break;
       if(yes&&cfg.guide!="random"&&cfg.guide!="weak"&&s.accepted%5==0&&!stop())guide();
    }
 }
};
}
int main(int argc,char**argv){
 using namespace routing;using namespace project;
 if(argc<2)return 2;
 Config c;
 if(argc>2)c.end=std::atof(argv[2]);
 if(argc>3)c.seed=std::strtoull(argv[3],nullptr,10);
 if(argc>4)c.rounds=std::atoi(argv[4]);
 if(argc>5)c.mode=argv[5];
 if(argc>6)c.guide=argv[6];
 if(argc>7)c.bank=std::clamp(std::atoi(argv[7]),2,24);
 for(int i=8;i<argc;i++){
    int a,b;if(std::sscanf(argv[i],"%d:%d",&a,&b)!=2)return 2;c.fixed.emplace_back(a,b);
 }
 if(c.mode!="pair"&&c.mode!="one"&&c.mode!="nodebt"&&c.mode!="audit")return 2;
 if(c.guide!="conflict"&&c.guide!="weak"&&c.guide!="random"&&c.guide!="arc")return 2;
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 3;
 Seq p;std::ifstream f(argv[1]);int a;
 while(f>>a)p.push_back(a-1);
 if(eval(p).bill>capB)return 4;
 Search s(c,p);
 try{s.run();}catch(const std::exception& e){std::cerr<<"portfolio exception: "<<e.what()<<'\n';return 5;}
 auto&v=s.s;
 std::cerr<<"trials="<<v.trials<<" accepted="<<v.accepted<<" paired="<<v.twoband<<" crosswin="<<v.crosswin<<" rescued="<<v.rescues
   <<" bands="<<v.bands<<" options="<<v.options<<" visited="<<v.visited<<" pairs="<<v.pairs<<" comparisons="<<v.compares<<" complete="<<v.completed
   <<" ap_proposals="<<v.proposals<<" supported_bands="<<v.supported<<" other_bands="<<v.weak
   <<" last_slack="<<v.last_slack<<" last_c1="<<v.last_c1<<" last_c2="<<v.last_c2<<" bill="<<s.obj.bill<<" seconds="<<sec()<<'\n';
 for(int j=0;j<n;++j)std::cout<<s.p[j]+1<<(j+1==n?'\n':' ');
 return 0;
}
