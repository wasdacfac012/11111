
#define CLOSURE_COMPRESS
#define STORE_TRIPLES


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

namespace orientation {
using namespace routing;
using Mask=bitset<Max>;
using L=I64;
struct Flow{
 struct Cell{L left;int dest,next;};
 vector<Cell> g;vector<int> head,cur,layer,queue;
 Flow(int size):head(size,-1),cur(size),layer(size),queue(size){}
 int link(int a,int b,L cap){
    int id=g.size();g.push_back({cap,b,head[a]});head[a]=id;
    g.push_back({0,a,head[b]});head[b]=id+1;return id;
 }
 bool bfs(){
    fill(layer.begin(),layer.end(),-1);queue[0]=0;layer[0]=0;
    int t=1;
    for(int p=0;p<t;p++){
       int u=queue[p];if(layer[1]>=0&&layer[u]>=layer[1])break;
       for(int j=head[u];j>=0;j=g[j].next){
          auto &a=g[j];
          if(a.left&&layer[a.dest]<0)queue[t++]=a.dest,layer[a.dest]=layer[u]+1;
       }
    }
    cur=head;return layer[1]>=0;
 }
 L dfs(int u,L take){
    if(u==1)return take;
    for(int &j=cur[u];j>=0;j=g[j].next){
       Cell &a=g[j];
       if(a.left&&layer[a.dest]==layer[u]+1){
          L b=dfs(a.dest,min(take,a.left));
          if(b){a.left-=b;g[j^1].left+=b;return b;}
       }
    }
    return 0;
 }
 L run(){L value=0;while(bfs())while(L d=dfs(0,INF))value+=d;return value;}
};
struct Quote{
#ifdef STORE_TRIPLES
 struct Span{int u,k,v;L w;};
 vector<Span> terms;
#endif
 Mask past[Max],future[Max];
 L base=0,smith=0,gain=0;
 L D[Max][Max]{},add[Max][Max]{},forced[Max][Max]{};
 L X[Max][Max]{},Y[Max][Max]{};
 int id[Max][Max]{},edge[Max][Max]{},votes[Max]{},nodes=2,links=0,active=0;
 int before[Max],after[Max];
 void setup(bool useFlow=true,bool allWindows=true){
    for(int i=0;i<n;i++){
       past[i]=preds[i];future[i]=succs[i];
       for(int j=0;j<n;j++)if(i!=j&&Hi[j]<=Lo[i])past[i][j]=1,future[j][i]=1;
    }
    for(int k=0;k<n;k++)for(int i=0;i<n;i++)if(past[i][k])past[i]|=past[k];
    for(int k=0;k<n;k++)for(int i=0;i<n;i++)if(future[i][k])future[i]|=future[k];
    base=smith=2*fixedBill;
#ifdef CLOSURE_COMPRESS
    Seq order=topo;
    if(order.empty()){order.resize(n);iota(order.begin(),order.end(),0);}
    stable_sort(order.begin(),order.end(),[](int i,int j){return flip(job[i],job[j])>0;});
    int index[Max];for(int i=0;i<n;i++)index[order[i]]=i;
    for(int i=0;i<n;i++){
       before[i]=after[i]=index[i];
       for(int j=0;j<n;j++){
          if(past[i][j])after[i]=max(after[i],index[j]);
          if(future[i][j])before[i]=min(before[i],index[j]);
       }
    }
#endif
    vector<pair<int,int>> pair={{-1,-1},{-1,-1}};
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
       L c=job[i].tok*job[j].fee,p=job[j].tok*job[i].fee;
       if(i<j)smith+=2*min(c,p);
       if(past[j][i])base+=2*c;
       else if(!past[i][j]){
          base+=min(c,p);
#ifdef CLOSURE_COMPRESS
          if(before[i]>=after[j]||before[j]>=after[i]){
             D[i][j]=2*max(0LL,c-p);
             votes[i]+=2*(index[j]<index[i]);
             continue;
          }
#endif
          id[i][j]=nodes++;pair.emplace_back(i,j);
       }
    }
    Flow f(nodes);
    vector<std::pair<int,int>> relations;
    if(useFlow)for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(future[i][j]&&(future[i]&past[j]).none())
        if(preds[j][i]||allWindows)relations.emplace_back(i,j);
    constexpr int maxClauses=2600000;
    if(2LL*n*relations.size()>maxClauses)stable_sort(relations.begin(),relations.end(),[](auto a,auto b){
        return flip(job[a.first],job[a.second])<flip(job[b.first],job[b.second]);
    });
    f.g.reserve(2LL*(nodes+min<long long>(maxClauses,2LL*n*relations.size())));
    for(int h=2;h<nodes;h++){
       auto [i,j]=pair[h];L val=flip(job[i],job[j]);
       edge[i][j]=val>=0?f.link(0,h,val):f.link(h,1,-val);
    }
    for(auto [i,j]:relations){
       if(links+2*n>maxClauses)break;
       for(int k=0;k<n;k++){
          if(!id[i][k]||!id[j][k])continue;
          f.link(id[j][k],id[i][k],INF);f.link(id[k][i],id[k][j],INF);links+=2;
       }
    }
    gain=f.run();base+=gain;
    for(int h=2;h<nodes;h++){
       auto [i,j]=pair[h];int e=edge[i][j];
       if(flip(job[i],job[j])>=0)D[j][i]+=f.g[e].left;
       else D[i][j]+=f.g[e].left;
       votes[i]+=int(f.layer[h]<0)+int(f.layer[id[j][i]]>=0);
       for(int a=f.head[h];a!=-1;a=f.g[a].next){
          auto &b=f.g[a];if((a&1)||b.dest==1)continue;
          L paid=f.g[a^1].left;if(!paid)continue;
          auto [x,y]=pair[b.dest];++active;
#ifdef STORE_TRIPLES
          if(i==x)terms.push_back({j,i,y,paid});else terms.push_back({x,j,i,paid});
#endif
#ifdef PRINT_RIBBONS
          if(i==x)cout<<j<<" "<<i<<" "<<y<<" "<<paid<<"\n";
          else cout<<x<<" "<<j<<" "<<i<<" "<<paid<<"\n";
#endif
          if(i==x)add[i][j]+=paid,add[i][y]-=paid;
          else add[j][x]+=paid,add[j][i]-=paid;
       }
    }
    for(int i=0;i<n;i++)votes[i]+=2*int(past[i].count());
 }
 void directions(){
    for(int i=0;i<n;i++)for(int a=0;a<n;a++){
       if(i==a||past[i][a])for(int k=0;k<n;k++)X[i][k]+=D[a][k];
       if(i==a||future[i][a])for(int k=0;k<n;k++)Y[i][k]+=D[k][a];
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
       if(past[i][j]){forced[i][j]=INF;continue;}
       L loss=0;
       for(int k=0;k<n;k++){
          if(k==j||future[j][k])loss+=X[i][k];
          else if(k!=i&&!past[i][k])loss+=min(X[i][k],Y[j][k]);
       }
       forced[i][j]=loss;
    }
 }
 struct State{
    Mask seen;L inc[Max]{},value=0;
    void start(const Quote&q){
       value=q.base;
       for(int i=0;i<n;i++)inc[i]=accumulate(q.D[i],q.D[i]+n,0LL);
    }
    void take(const Quote&q,int i){
       assert(inc[i]>=0&&!seen[i]);value+=inc[i];seen.set(i);
       for(int j=0;j<n;j++)if(!seen[j])inc[j]+=q.add[j][i]-q.D[j][i];
    }
 };
 Seq construct(int mode)const{
    State s;s.start(*this);Seq p;
    for(int t=0;t<n;t++){
       int count[Max]{},last=n-1,x=-1;
       for(int j=0;j<n;j++)if(!s.seen[j])++count[Hi[j]];
       for(int i=t,k=t;i<n;i++)if((k+=count[i])>i){last=i;break;}
       for(int j=0;j<n;j++)if(!s.seen[j]&&Lo[j]<=t&&Hi[j]<=last&&(past[j]&~s.seen).none()){
          if(x<0){x=j;continue;}
          L test=mode==0?flip(job[j],job[x]):mode==1?votes[x]-votes[j]:s.inc[x]-s.inc[j];
          if(test>0||(!test&&flip(job[j],job[x])>0))x=j;
       }
       if(x<0||Hi[x]<t)return {};
       s.take(*this,x);p.push_back(x);
    }
    assert(s.value==2*eval(p).bill);return p;
 }
};
}

namespace orientation {
struct Proof{
 struct Entry{Mask seen;L value=INF;};
 vector<Entry> memo;
 Mask need[Max];
 uint64_t key[Max];
 Quote q;
 L best=INF,visits=0,pruned=0,dominated=0,taken=0;
 Seq answer;bool complete=false;
 double end=3.65;
 void update(const Seq&p){
    auto v=eval(p);
    if(v.bill<best)best=v.bill,answer=p;
 }
 void visit(Quote::State &s,Seq &p,uint64_t code){
    if((++visits&255)==0&&sec()>end)throw runtime_error("time");
    if(s.value>=2*best){++pruned;return;}
    int t=p.size();
    if(t==n){assert(2*eval(p).bill==s.value);update(p);return;}
    auto &e=memo[code&(memo.size()-1)];
    if(s.seen==e.seen&&s.value>=e.value){++dominated;return;}
    e={s.seen,s.value};
    int due[Max]{},last=n-1;
    for(int j=0;j<n;j++)if(!s.seen[j])++due[Hi[j]];
    for(int i=t,k=t;i<n;i++)if((k+=due[i])>i){last=i;break;}
    vector<pair<L,int>> steps;
    for(int i=0;i<n;i++)if(!s.seen[i]&&Lo[i]<=t&&Hi[i]>=t&&Hi[i]<=last&&(need[i]&~s.seen).none()){
       if(s.value+s.inc[i]>=2*best){++pruned;continue;}
       steps.emplace_back(s.inc[i],i);
    }
    sort(steps.begin(),steps.end());
    for(auto [a,i]:steps){
       if(s.value+a>=2*best)break;
       p.push_back(i);s.seen.set(i);s.value+=a;++taken;
       for(int j=0;j<n;j++)if(!s.seen[j])s.inc[j]+=q.add[j][i]-q.D[j][i];
       visit(s,p,code^key[i]);
       for(int j=0;j<n;j++)if(!s.seen[j])s.inc[j]-=q.add[j][i]-q.D[j][i];
       s.value-=a;s.seen.reset(i);p.pop_back();
    }
 }
 void run(bool useFlow,int mode=2){
    q.setup(useFlow);
    for(int i=0;i<3;i++)update(q.construct(i));
    cerr<<"smith="<<q.smith/2<<" lb2="<<q.base<<" gain2="<<q.gain<<" links="<<q.links<<" active="<<q.active<<" construct="<<best<<" cut_sec="<<sec();
    if(best==INF)return;
    if(2*best==q.base){complete=true;return;}
    if(!mode||sec()>end)return;
    if(mode==2)q.directions();
    mt19937_64 rng(142323019);
    for(int i=0;i<n;i++){
       key[i]=rng();need[i]=q.past[i];
       for(int j=0;j<n;j++)if(i!=j&&q.base+q.forced[i][j]>=2*best)need[i].set(j);
    }
    memo.resize(1<<18);Seq p;Quote::State first;first.start(q);
    try{visit(first,p,0);complete=true;}catch(const runtime_error&){}
 }
};
}

namespace orientation {
struct Seal:Proof{
 L extra=0,lifts=0;
 int passes=0;
 // The conditioned instance contains every strict improvement to best.
 bool reduce(){
    for(int x=0;x<n;x++)need[x]=q.past[x];
    while(true){
       ++passes;L gap=2*best-q.base;
       if(gap<=0)return false;
       bool change=false;
       for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(q.D[i][j]>=gap&&!need[i][j]){
          need[i].set(j);change=true;++extra;
       }
       if(!change)return true;
       for(int k=0;k<n;k++)for(int i=0;i<n;i++)if(need[i][k])need[i]|=need[k];
       for(int i=0;i<n;i++)if(need[i][i]||int(need[i].count())>Hi[i])return false;
       int keep=0;
       for(auto [u,k,v,w]:q.terms){
          if(need[u][k]||need[k][v])continue;
          if(need[k][u]&&need[v][k]){q.base+=w;continue;}
          if(need[k][u]){q.D[k][v]+=w;++lifts;continue;}
          if(need[v][k]){q.D[u][k]+=w;++lifts;continue;}
          q.terms[keep++]={u,k,v,w};
       }
       q.terms.resize(keep);
       for(int i=0;i<n;i++)for(int j=0;j<i;j++){
          auto &a=q.D[i][j],&b=q.D[j][i];
          if(need[j][i]){q.base+=a;a=b=0;continue;}
          if(need[i][j]){q.base+=b;a=b=0;continue;}
          L least=min(a,b);q.base+=least;a-=least;b-=least;
       }
    }
 }
 void execute(){
    q.setup(true);
    for(int i=0;i<3;i++)update(q.construct(i));
    if(best==INF)return;
    cerr<<"smith="<<q.smith/2<<" lb2="<<q.base<<" gain2="<<q.gain<<" links="<<q.links<<" active="<<q.active<<" construct="<<best<<" cut_sec="<<sec()<<" ";
    if(!reduce()){complete=true;return;}
    if(sec()>end)return;
    for(int j=0;j<n;j++)fill_n(q.add[j],n,0);
    for(auto [u,k,v,w]:q.terms)q.add[k][u]+=w,q.add[k][v]-=w;
    mt19937_64 rng(142323019);for(int i=0;i<n;i++)key[i]=rng();
    memo.resize(1<<18);Seq p;Quote::State first;first.start(q);
    try{visit(first,p,0);complete=true;}catch(const runtime_error&){}
 }
};
}

using namespace orientation;
int main(){
 AstraTextReader f;if(!f.load()||!f.finish())return 2;
 auto p=make_unique<Seal>();p->execute();
 cerr<<"updates="<<p->extra<<" passes="<<p->passes<<" moved="<<p->lifts<<" conditional2="<<p->q.base
     <<" nodes="<<p->visits<<" pruned="<<p->pruned<<" dominated="<<p->dominated
     <<" best="<<p->best<<" budget="<<capB<<" proof="<<p->complete<<" sec="<<sec()<<"\n";
 if(p->answer.empty()||p->best>capB)return 3;
 for(int x:p->answer)cout<<x+1<<" ";cout<<"\n";
}
