// Conditional cross-band transfer; development only, not a frozen timed solver.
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
namespace conditioned_transfer {
using namespace routing;
using namespace astra_portfolio;
struct Pair{int i,j,head,tail;double p;};
struct Band{int l,h;};
struct Search{
 Seq p;Sol obj;double end;uint64_t seed;std::mt19937_64 rng;
 size_t tries=0,geometry=0,legal=0,changed=0,trial=0,arc_hit=0,band_options=0;
 static long double quality(const Sol& x){
    if(x.bill>capB)return -1e90L;
    int X=Q+x.arcs.gain;
    return X>0?logl((long double)X)-(long double)x.bill/capB-(long double)x.arcs.risk/500000.L:-1e90L;
 }
 Search(Seq q,double e,uint64_t s):p(std::move(q)),obj(eval(p)),end(e),seed(s),rng(s){}
 bool stop()const{return sec()>=end-.012;}
 double u(){return std::generate_canonical<double,32>(rng);}
 double v(int i,int j)const{return double(arc[i][j].gain)/std::max(1,Q+obj.arcs.gain)-double(arc[i][j].risk)/500000.;}
 double edgeAt(const Seq& w,int k)const{return v(k?w[k-1]:n,k<n?w[k]:n);}
 Sol raw(const Seq& p0)const{
    I64 T=0;int last=n;
    Sol x{fixedBill,{}};
    for(int u:p0){x.bill+=T*job[u].fee;T+=job[u].tok;x.arcs=x.arcs+arc[last][u];last=u;}
    return x;
 }
 bool fix(int i,int j,Band A,Band B,int u,int v){
    if(stop()||A.h>=B.l||i<A.l||i>=A.h||j<B.l||j>=B.h||A.h-A.l<2||B.h-B.l<2)return false;
    if(A.l<0||B.h>n||A.h-A.l>8||B.h-B.l>8)return false;
    ++tries;
    Seq q=p;std::swap(q[i],q[j]);
    int new_a=q[i],new_b=q[j];
    if(Lo[new_a]>=A.h||Hi[new_a]<A.l||Lo[new_b]>=B.h||Hi[new_b]<B.l)return false;
    std::vector<int> r(n);for(int k=0;k<n;k++)r[q[k]]=k;
    auto same=[&](int a,int b){return a>=A.l&&a<A.h&&b>=A.l&&b<A.h||a>=B.l&&a<B.h&&b>=B.l&&b<B.h;};
    for(int a:{new_a,new_b}){
       for(int b:pre[a])if(!same(r[a],r[b])&&r[b]>r[a])return false;
       for(int b:post[a])if(!same(r[a],r[b])&&r[b]<r[a])return false;
    }
    ++geometry;
    auto opts=[&](Band z){
       auto x=astra_band::enumerate(q,z.l,z.h,n,
          [&](int a){return std::make_pair(Lo[a],Hi[a]);},
          [&](int a,int b){return preds[b][a];},
          [&](int a){return std::make_pair(job[a].tok,job[a].fee);},
          [&](int a,int b){return std::make_pair(arc[a][b].gain,arc[a][b].risk);},
          [&]{return stop();},false);
       astra_band::pareto_joint(x.options,capB);band_options+=x.options.size();
       return x.options;
    };
    // The provisional crossing exchange may violate windows or local DAG order;
    // only its algebraic bill and arcs are evaluated before exact band repair.
    auto raw0=raw(q);auto a=opts(A);auto b=opts(B);
    auto best=join(a,b,Q+raw0.arcs.gain,capB-raw0.bill,capB,false,[&]{return stop();});
    if(best.l<0)return false;
    std::copy_n(a[best.l].order.begin(),A.h-A.l,q.begin()+A.l);
    std::copy_n(b[best.r].order.begin(),B.h-B.l,q.begin()+B.l);
    const auto ans=eval(q);
    if(ans.bill>capB||ans.bill!=raw0.bill+best.d.c||ans.arcs.gain!=raw0.arcs.gain+best.d.g||ans.arcs.risk!=raw0.arcs.risk+best.d.r)
       throw std::logic_error("conditioned membership accounting or feasibility");
    ++legal;
    Delta inc{obj.arcs.gain,obj.arcs.risk,obj.bill},newdelta{ans.arcs.gain,ans.arcs.risk,ans.bill};
    int k=compare(Q,newdelta,inc,capB,[&]{return stop();});
    if(k==2||k<=0)return false;
    for(int h=0;h+1<n;h++)if(q[h]==u&&q[h+1]==v){++arc_hit;break;}
    ++changed;p.swap(q);obj=ans;return true;
 }
 Band centered(int t,int w,int offset)const{
    int l=std::clamp(t-offset,0,std::max(0,n-w));
    return {l,l+w};
 }
 std::vector<Pair> offers(){
    std::vector<Pair> out;
    for(int x=0;x+1<n&&!stop();x++){
       std::vector<Pair> q;
       int i=x+1,a=p[x],b=p[i];
       for(int j=0;j<n;j++){
          if(std::abs(j-i)<4)continue;
          int c=p[j];
          if(Lo[c]>i+5||Hi[c]<i-5||Lo[b]>j+5||Hi[b]<j-5||preds[a][c]||(succs[a]&preds[c]).any())continue;
          auto fee=std::max(0.,double(job[b].tok)*job[c].fee-double(job[c].tok)*job[b].fee);
          double s=v(a,c)-v(a,b)-(j&&j<n?.20*v(p[j-1],c):0.)+.00032*u()-.11*fee/capB;
          q.push_back({std::min(i,j),std::max(i,j),a,c,s});
       }
       int K=std::min<int>(4,q.size());
       std::partial_sort(q.begin(),q.begin()+K,q.end(),[](const Pair&a,const Pair&b){return a.p>b.p;});
       out.insert(out.end(),q.begin(),q.begin()+K);
    }
    std::stable_sort(out.begin(),out.end(),[](const Pair&a,const Pair&b){return a.p>b.p;});
    return out;
 }
 void run(){
    if(n<5)return;
    const int lens[]={5,6,7,5,6,8,4};
    auto c=offers();if(c.empty())return;
    for(int pos=0;!stop();++pos){
       if(pos>=int(c.size())*2){
          if(changed==0)break;
          c=offers();if(c.empty())break;pos=0;
       }
       auto z=c[pos<c.size()?pos:rng()%c.size()];
       int w=std::min(n,lens[trial++%7]),i=z.i,j=z.j;
       auto a=centered(i,w,pos%4?1:int(rng()%unsigned(w)));
       auto b=centered(j,w,pos%3?2:int(rng()%unsigned(w)));
       if(a.h>=b.l){
          auto k=(i+j)/2;
          a.h=std::min(a.h,k);b.l=std::max(b.l,k+1);
       }
       if(fix(i,j,a,b,z.head,z.tail)&&changed%6==0&&!stop()){
          c=offers();if(c.empty())break;pos=0;
       }
    }
 }
};
}
int main(int argc,char**argv){
 using namespace routing;using namespace conditioned_transfer;
 if(argc<2)return 2;
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 3;
 Seq p;std::ifstream f(argv[1]);int a;while(f>>a)p.push_back(a-1);
 if(eval(p).bill>capB)return 4;
 Search x(p,argc>2?std::atof(argv[2]):.65,argc>3?std::strtoull(argv[3],nullptr,10):15076213);
 try{
  if(argc>4){
    int i,j,a,b,c,d;
    if(std::sscanf(argv[4],"%d:%d:%d:%d:%d:%d",&i,&j,&a,&b,&c,&d)!=6)return 2;
    x.fix(i,j,{a,b},{c,d},n,n);
  }else x.run();
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 5;}
 for(int k=0;k<n;k++)std::cout<<x.p[k]+1<<(k+1==n?'\n':' ');
 std::cerr<<"trials="<<x.tries<<" admissible_memberships="<<x.geometry<<" legal="<<x.legal<<" accepted="<<x.changed
   <<" arc_hit="<<x.arc_hit<<" band_options="<<x.band_options<<" seconds="<<sec()<<'\n';
}
