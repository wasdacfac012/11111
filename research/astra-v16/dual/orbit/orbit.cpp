// Standalone rectangular skeleton matching study. Input and exact replay from user-supplied AstraJoint.cpp.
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
// Variable-length matched slot orbits. All integer resources recovered as a Boolean quadratic.
namespace orbit {
using namespace routing;
using Z=__int128_t;
using LD=long double;
constexpr int K=16;
struct Cost{
    I64 bill=0,gain=0,risk=0;
    Cost operator+(Cost b)const{return {bill+b.bill,gain+b.gain,risk+b.risk};}
    Cost operator-(Cost b)const{return {bill-b.bill,gain-b.gain,risk-b.risk};}
    Cost operator*(int m)const{return {bill*m,gain*m,risk*m};}
    bool operator==(Cost p)const{return bill==p.bill&&gain==p.gain&&risk==p.risk;}
    LD value()const{return bill<=capB?100.L*(Q+gain)/max(1.,Q+100000.*(n-1))*expl(-LD(risk)/500000-LD(bill)/capB):-1.L;}
};
Cost read_cost(const Seq&p){
    auto v=eval(p);return {v.bill,v.arcs.gain,v.arcs.risk};
}
Cost link(int x,int y){return {0,arc[x][y].gain,arc[x][y].risk};}
struct Block{
    int first,last,begin,end,lo,hi;
    Load load;
};
struct Orbit{
    int m=0,k=0,raw=0;
    Seq p,q;Block b[Max];int perm[Max],color[Max],label[Max];
    Cost linear[K]{},cross[K][K]{},base;
    int at(int t,unsigned mask)const{return color[t]>=0&&(mask>>color[t]&1)?perm[t]:t;}
    void make(const Seq&x,const Seq&y,double split,mt19937_64&rng){
        p=x;q=y;
        base=read_cost(p);int pos[Max],start[Max];
        for(int i=0;i<n;++i)pos[q[i]]=i;
        m=0;
        for(int l=0;l<n;){
            int r=l+1;
            while(r<n&&pos[p[r]]==pos[p[r-1]]+1&&generate_canonical<double,32>(rng)>=split)++r;
            auto &u=b[m];u={p[l],p[r-1],l,r,0,n,{}};
            for(int t=l;t<r;++t){
                int v=p[t];u.lo=max(u.lo,Lo[v]+l-t);u.hi=min(u.hi,Hi[v]+l-t);
                u.load=u.load+job[v];
            }
            start[p[l]]=m++;
            l=r;
        }
        for(int i=0,h=0;i<m;++i){perm[i]=start[q[h]];h+=b[perm[i]].end-b[perm[i]].begin;}
        fill_n(color,m,-1);
        raw=k=0;
        for(int i=0;i<m;++i)if(perm[i]!=i&&color[i]<0){
            ++raw;int c=k<K?k++:int(rng()%K);
            for(int j=i;color[j]<0;j=perm[j])color[j]=c;
        }
        for(int i=0;i<k;++i){linear[i]={};fill_n(cross[i],k,Cost{});}
        auto add=[&](int c,int d,Cost val){
            if(c==d)linear[c]=linear[c]+val;
            else{cross[c][d]=cross[c][d]+val;cross[d][c]=cross[c][d];}
        };
        I64 total=0,delta[K]={};
        for(int i=0;i<m;++i){
            int c=color[i],j=perm[i];
            auto u=b[i].load;
            if(c!=-1){
                auto diff=b[j].load-u;
                linear[c].bill+=total*diff.fee;
                for(int a=0;a<k;++a)if(delta[a])add(a,c,{delta[a]*diff.fee,0,0});
            }
            for(int a=0;a<k;++a)linear[a].bill+=delta[a]*u.fee;
            if(c!=-1)delta[c]+=b[j].load.tok-u.tok;
            total+=u.tok;
            if(i){
                int d=color[i-1],t=perm[i-1];
                auto v00=link(b[i-1].last,b[i].first),v01=link(b[i-1].last,b[j].first);
                auto v10=link(b[t].last,b[i].first),v11=link(b[t].last,b[j].first);
                if(c!=-1)linear[c]=linear[c]+v01-v00;
                if(d!=-1)linear[d]=linear[d]+v10-v00;
                if(c!=-1&&d!=-1)add(c,d,v11-v10-v01+v00);
            }
        }
        for(int i=0;i<k;++i)assert(delta[i]==0);
    }
    Seq materialize(unsigned mask)const{
        Seq s;s.reserve(n);
        for(int i=0;i<m;++i){
            auto&z=b[at(i,mask)];
            s.insert(s.end(),p.begin()+z.begin,p.begin()+z.end);
        }
        return s;
    }
    bool windows(unsigned mask)const{
        int t=0;
        for(int i=0;i<m;++i){
            auto&z=b[at(i,mask)];
            if(t<z.lo||t>z.hi)return false;
            t+=z.end-z.begin;
        }
        return true;
    }
    template<class Fn>void visit(Fn callback)const{
        Cost d[K],f=base;copy_n(linear,k,d);unsigned mask=0;
        callback(0u,f);
        for(unsigned t=1,tmax=1u<<k;t<tmax;++t){
            int j=__builtin_ctz(t);
            int sign=(mask>>j)&1?-1:1;
            mask^=1u<<j;
            f=f+d[j]*sign;
            callback(mask,f);
            for(int i=0;i<k;++i)d[i]=d[i]+cross[j][i]*sign;
        }
    }
};
struct Run{
    Seq answer;Cost best{};LD high=-1;
    I64 cubes=0,points=0,replay=0,good=0,wins=0,sumK=0,clamped=0;
    int kmax=0;
    vector<Seq> pool;
    void accept(const Seq&p,Cost x){
       if(x.value()>high){high=x.value();best=x;answer=p;}
    }
    bool eligible(Cost f)const{
       if(f.bill>capB)return false;
       if(Q+best.gain==0)return f.gain>0;
       return Z(500000)*capB*(f.gain-best.gain)>Z(Q+best.gain)*(Z(capB)*(f.risk-best.risk)+Z(500000)*(f.bill-best.bill));
    }
    void step(const Orbit&a){
        ++cubes;sumK+=a.raw;kmax=max(kmax,a.raw);clamped+=a.raw>K;
        a.visit([&](unsigned m,Cost x){
            ++points;
            if(!eligible(x)||x.value()<=high||!a.windows(m))return;
            ++replay;
            Seq p=a.materialize(m);Cost y=read_cost(p);
            if(y.bill>capB)return;
            assert(y==x);
            ++good;
            if(y.value()>high){++wins;accept(p,y);}
        });
    }
};
}
#ifndef SELFTEST
int main(int argc,char**argv){
    using namespace orbit;
    if(argc<2)return 2;
    AstraTextReader reader;if(!reader.load()||!reader.finish())return 3;
    int steps=argc>=3?atoi(argv[2]):256;
    mt19937_64 rng(argc>=4?atoll(argv[3]):15076213);
    ifstream f(argv[1]);
    Run r;
    while(true){
        Seq x(n);if(!(f>>x[0]))break;
        for(int i=1;i<n;++i)if(!(f>>x[i]))return 4;
        for(int&i:x)--i;
        auto y=read_cost(x);if(y.bill>capB)return 5;
        r.accept(x,y);
        if(find(r.pool.begin(),r.pool.end(),x)==r.pool.end())r.pool.push_back(x);
    }
    if(r.pool.empty())return 6;
    LD old=r.high;double t0=sec();Orbit a;
    int count=r.pool.size();
    for(int t=0;t<steps&&count>1;++t){
        Seq x=(t%4<3)?r.answer:r.pool[rng()%count];
        int j=t<count?t:int(rng()%count);
        if(r.pool[j]==x)j=(j+1)%count;
        double cut=t<count?0:t%4?generate_canonical<double,32>(rng):1.;
        a.make(x,r.pool[j],cut,rng);r.step(a);
    }
    cerr<<setprecision(14)<<old<<' '<<r.high<<' '<<count<<' '<<r.cubes<<' '<<r.points<<' '<<r.replay<<' '<<r.good<<' '<<r.wins<<' '<<r.sumK<<' '<<r.kmax<<' '<<r.clamped<<' '<<sec()-t0<<'\n';
    for(int v:r.answer)cout<<v+1<<" ";
    cout<<"\n";
}
#endif
