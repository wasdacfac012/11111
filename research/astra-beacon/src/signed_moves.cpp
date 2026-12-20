// Exact constant-time filters for oriented 2/3-cut neighborhoods.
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


#include "exact_score_compare.hpp"
namespace signed_move {
using namespace routing;
using Z=__int128_t;
struct Candidate { int a=0,b=0,c=0; bool sw=false,ra=false,rb=false; };
struct Span {
 int lo,hi;bool rev;
 int size()const{return hi-lo;}
 int first()const{return rev?hi-1:lo;}
 int last()const{return rev?lo:hi-1;}
};
struct Result{bool legal=false;I64 bill=0;Link gr;};
struct Oracle {
 Seq p;
 Sol start0;
 int N;
 vector<int> matrix;
 array<vector<array<int,Max>>,4> sparse;
 vector<I64> op,pp,bill,self;
 vector<Link> fwd,rev;
 Oracle(const Seq&p0):p(p0),start0(eval(p)),N(n+1),matrix(N*N),op(N),pp(N),bill(N),self(N),fwd(N),rev(N){
   vector<int> pos(n);for(int i=0;i<n;i++)pos[p[i]]=i;
   for(int u=0;u<n;u++)for(int v:post[u])matrix[(pos[u]+1)*N+pos[v]+1]=1;
   for(int i=1;i<N;i++)for(int j=1;j<N;j++)matrix[i*N+j]+=matrix[(i-1)*N+j]+matrix[i*N+j-1]-matrix[(i-1)*N+j-1];
   for(auto& u:sparse)u.resize(10);
   for(int i=0;i<n;i++){
     int u=p[i];op[i+1]=op[i]+job[u].tok;pp[i+1]=pp[i]+job[u].fee;bill[i+1]=bill[i]+op[i]*job[u].fee;
     self[i+1]=self[i]+job[u].tok*job[u].fee;
     fwd[i+1]=fwd[i]+(i?arc[p[i-1]][u]:Link{});
     rev[i+1]=rev[i]+(i?arc[u][p[i-1]]:Link{});
     sparse[0][0][i]=Lo[u]-i;sparse[1][0][i]=-Hi[u]+i;
     sparse[2][0][i]=Lo[u]+i;sparse[3][0][i]=-Hi[u]-i;
   }
   for(auto&w:sparse)for(int r=1;r<=8;r++)for(int i=0;i+(1<<r)<=n;i++)
      w[r][i]=max(w[r-1][i],w[r-1][i+(1<<(r-1))]);
 }
 int edges(int a,int b,int c,int d)const{return matrix[b*N+d]-matrix[b*N+c]-matrix[a*N+d]+matrix[a*N+c];}
 int maxq(int key,int l,int h)const{
   int q=31-__builtin_clz((unsigned)(h-l));
   return max(sparse[key][q][l],sparse[key][q][h-(1<<q)]);
 }
 bool ok(Span s,int r)const{
   if(s.rev&&edges(s.lo,s.hi,s.lo,s.hi))return false;
   int key=s.rev?2:0,lim=s.rev?r+s.hi-1:r-s.lo;
   return lim>=maxq(key,s.lo,s.hi)&&lim<=-maxq(key+1,s.lo,s.hi);
 }
 I64 out(Span s)const{return op[s.hi]-op[s.lo];}
 I64 price(Span s)const{return pp[s.hi]-pp[s.lo];}
 I64 diff(Span s)const{
   if(!s.rev)return 0;
   I64 C=bill[s.hi]-bill[s.lo]-op[s.lo]*price(s);
   return out(s)*price(s)-(self[s.hi]-self[s.lo])-2*C;
 }
 Link gdiff(Span s)const{
   return s.rev?(rev[s.hi]-rev[s.lo+1])-(fwd[s.hi]-fwd[s.lo+1]):Link{};
 }
 Result get(Candidate m)const{
    int a=m.a,b=m.b,c=m.c;
    Span A{a,b,m.ra},B{b,c,m.rb};
    const bool single=b==c;
    if(single){
       if(!ok(A,a))return {};
       int u=a?p[a-1]:n,v=b<n?p[b]:n;
       Link d=gdiff(A)+arc[u][p[A.first()]]+arc[p[A.last()]][v]-arc[u][p[a]]-arc[p[b-1]][v];
       return {true,start0.bill+diff(A),start0.arcs+d};
    }
    if(m.sw&&edges(a,b,b,c))return {};
    Span X=m.sw?B:A,Y=m.sw?A:B;
    if(!ok(X,a)||!ok(Y,a+X.size()))return {};
    int u=a?p[a-1]:n,v=c<n?p[c]:n;
    Link d=gdiff(A)+gdiff(B)+arc[u][p[X.first()]]+arc[p[X.last()]][p[Y.first()]]+arc[p[Y.last()]][v]
           -arc[u][p[a]]-arc[p[b-1]][p[b]]-arc[p[c-1]][v];
    I64 C=start0.bill+diff(A)+diff(B)+(m.sw?out(B)*price(A)-out(A)*price(B):0);
    return {true,C,start0.arcs+d};
 }
 Seq apply(Candidate m)const{
    Seq q=p;
    if(m.ra)std::reverse(q.begin()+m.a,q.begin()+m.b);
    if(m.rb)std::reverse(q.begin()+m.b,q.begin()+m.c);
    if(m.sw)std::rotate(q.begin()+m.a,q.begin()+m.b,q.begin()+m.c);
    return q;
 }
};
struct Search{
 Seq p;double end;std::mt19937_64 gen;size_t trials=0,legal=0,fit=0,accepted=0,tests=0,positive=0,max_span=0,verified=0;
 bool random=false,check=false;
 Search(Seq a,double e,uint64_t s):p(move(a)),end(e),gen(s){}
 bool stop()const{return sec()>=end-.014;}
 bool runonce(int pass){
   Oracle o(p);Result best{true,o.start0.bill,o.start0.arcs};
   Candidate bm;bool found=false;
   const auto J=[&](Result x){return Z(500000)*x.bill+Z(capB)*x.gr.risk;};
   const Z K=Z(500000)*capB;const I64 X=Q+o.start0.arcs.gain;const Z J0=J(best);
   auto offer=[&](Candidate q){
      ++tests;auto x=o.get(q);
      if(check&&((tests&31)==0)){
         auto v=eval(o.apply(q));++verified;
         if(x.legal!=(v.bill<INF)||(x.legal&&(x.bill!=v.bill||x.gr.gain!=v.arcs.gain||x.gr.risk!=v.arcs.risk)))
             throw logic_error("rank oracle mismatch");
      }
      if(!x.legal)return;
      ++legal;if(x.bill>capB)return;
      ++fit;
      if(X>0&&K*(x.gr.gain-o.start0.arcs.gain)<=X*(J(x)-J0))return;
      ++positive;
      int v=astra_exact_compare::compare(Q+x.gr.gain,J(x),Q+best.gr.gain,J(best),K,[&]{return stop();});
      if(v==1){found=true;bm=q;best=x;}
   };
   // Exact scans of the one reversed-fragment neighborhood.
   for(int a=0;a<n&&!stop();a++)for(int b=a+2;b<=n;b++){
      offer({a,b,b,false,true,false});
      if(o.edges(a,b,a,b))break; // internal precedence obstruction monotone with b
   }
   vector<array<int,3>> cuts;
   auto add=[&](int a,int b,int c){
      array<int,3> q{a,b,c};sort(q.begin(),q.end());
      if(q[0]<0||q[2]>n||q[0]==q[1]||q[1]==q[2])return;
      cuts.push_back(q);
   };
   constexpr int bound=44000;
   if(random){
       for(int k=0;k<bound;k++)add(gen()%(n+1),gen()%(n+1),gen()%(n+1));
   }else{
       for(int a=0;a+2<=n;a++)for(int b=a+1;b<=min(n-1,a+6);b++)for(int c=b+1;c<=min(n,b+6);c++)add(a,b,c);
       vector<int> pos(n);for(int i=0;i<n;i++)pos[p[i]]=i;
       vector<int> weak(n+1);iota(weak.begin(),weak.end(),0);
       long double denom=max(1LL,X);
       auto val=[&](int i,int j){return double(arc[i][j].gain/denom-arc[i][j].risk/500000.L);};
       sort(weak.begin(),weak.end(),[&](int l,int r){return val(l?p[l-1]:n,l<n?p[l]:n)<val(r?p[r-1]:n,r<n?p[r]:n);});
       for(int i=0;i<n&&!stop();i++){
          vector<pair<double,int>> targets;
          for(int j=0;j<n;j++)if(j!=p[i]&&!preds[p[i]][j])targets.push_back({val(p[i],j),pos[j]});
          int k=min<int>(8,targets.size());
          partial_sort(targets.begin(),targets.begin()+k,targets.end(),greater<pair<double,int>>());
          for(int h=0;h<k;h++){
             int j=targets[h].second;
             for(int z=0;z<6;z++){
                int q=z<3?weak[(i*17+h*7+z*11+pass*9)%min(32,n+1)]:gen()%(n+1);
                add(i+1,j,q);add(i+1,j+1,q);
             }
          }
       }
   }
   sort(cuts.begin(),cuts.end());cuts.erase(unique(cuts.begin(),cuts.end()),cuts.end());
   shuffle(cuts.begin(),cuts.end(),gen);if(cuts.size()>bound)cuts.resize(bound);
   for(auto x:cuts){
      if(stop())break;
      auto [a,b,c]=x;
      for(bool sw:{false,true})for(bool ra:{false,true})for(bool rb:{false,true}){
         if(!ra&&!rb)continue; // forward-only pair exchange is already mature-baseline machinery.
         offer({a,b,c,sw,ra,rb});
      }
   }
   if(!found)return false;
   auto q=o.apply(bm);auto w=eval(q);
   if(w.bill!=best.bill||w.bill>capB||w.arcs.gain!=best.gr.gain||w.arcs.risk!=best.gr.risk)throw logic_error("final rank oracle mismatch");
   max_span=max(max_span,(size_t)(bm.c-bm.a));p=move(q);++accepted;return true;
 }
 void run(){
    for(int k=0;k<5&&!stop();k++){++trials;if(!runonce(k)&&k>0)break;}
 }
};
}
int main(int argc,char**argv){
 if(argc<2)return 2;
 routing::AstraTextReader r;if(!r.load()||!r.finish())return 3;
 routing::Seq p;ifstream a(argv[1]);int x;while(a>>x)p.push_back(x-1);
 if(routing::eval(p).bill>routing::capB)return 4;
 signed_move::Search s(p,argc>2?atof(argv[2]):.45,argc>3?strtoull(argv[3],nullptr,10):15076213);
 s.random=argc>4&&string(argv[4])=="random";s.check=argc>5&&atoi(argv[5]);
 try{s.run();}catch(const exception&e){cerr<<e.what()<<'\n';return 5;}
 for(int i=0;i<routing::n;i++)cout<<s.p[i]+1<<(i+1==routing::n?'\n':' ');
 cerr<<"trials="<<s.trials<<" tested="<<s.tests<<" legal="<<s.legal<<" budget_legal="<<s.fit<<" tangent_positive="<<s.positive
     <<" accepted="<<s.accepted<<" max_span="<<s.max_span<<" independent_checks="<<s.verified<<" seconds="<<routing::sec()<<'\n';
}
