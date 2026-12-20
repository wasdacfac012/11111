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
struct Pair{
   int l,r;
};
struct Weights{int a,b; double y[4];};
constexpr int N=Max+2;
struct Board{
    int k=0;int a[N],b[N],va[N],vb[N];
    Seq p,q;
    Pair wire[N];
    int l[N],r[N];
    Load d[N];int len[N];
    Cost pole;
    void pairup(int *f,int *v,int offset){
        for(int i=0;i<=n;++i){
            if(f[i]>i){
                v[i]=v[f[i]]=k;
                l[k]=2*i+offset;r[k]=2*f[i]+offset;
                ++k;
            }else if(f[i]==i)v[i]=-1;
        }
    }
    int source(int i)const{return i?p[i-1]:n;}
    int target(int i)const{return i<n?p[i]:n;}
    void build(const Seq&x,const Seq&y,mt19937_64&rng){
        p=x;q=y;pole=read_cost(p);k=0;
        int slot[N],m[N],seen[N]={};
        for(int i=0;i<=n;i++)slot[target(i)]=i;
        m[0]=slot[q[0]];
        int cut[N];for(int i=0;i<n;++i)cut[p[i]]=i+1;
        for(int i=0;i<n;++i)m[cut[q[i]]]=slot[i+1<n?q[i+1]:n];
        for(int i=0;i<=n;++i)if(!seen[i]){
            Seq c;
            for(int u=i;!seen[u];u=m[u])seen[u]=1,c.push_back(u);
            int sz=c.size(),rot=rng()%sz;
            for(int j=0;j<sz;++j){
                a[c[j]]=c[(rot+sz-j)%sz];
                b[c[j]]=c[(rot+sz+1-j)%sz];
            }
        }
        pairup(a,va,0);pairup(b,vb,1);
        Load accum[N]{};
        for(int i=0;i<n;i++)accum[i+1]=accum[i]+job[p[i]];
        for(int h=0;h<k;h++){
            d[h]=accum[r[h]/2]-accum[l[h]/2];
            len[h]=r[h]/2-l[h]/2;
        }
        for(int i=0;i<=n;++i)assert(b[a[i]]==m[i]);
    }
    int chord(int i,int j)const{
        return (l[i]<l[j]&&l[j]<r[i]&&r[i]<r[j])-(l[j]<l[i]&&l[i]<r[j]&&r[j]<r[i]);
    }
    Seq realize(const int*f)const{
        Seq s;s.reserve(n);int cut=0;
        bool seen[N]={};
        for(int t=0;t<=n;t++){
            if(seen[cut])return {};
            seen[cut]=true;
            int mid=va[cut]>=0&&f[va[cut]]?a[cut]:cut;
            int nxt=vb[mid]>=0&&f[vb[mid]]?b[mid]:mid;
            if(nxt==n)return t==n?s:Seq{};
            s.push_back(p[nxt]);cut=nxt+1;
        }
        return {};
    }
};
struct DP:Board{
    alignas(64) double G[N][N],W[N][N],A[N],B[N],C[N],D[N];
    double H,mu,lam[N];Weights e[N];
    int status[N]; // -1 undecided, 0 straight, 1 switched
    double inverse(){
        double det=1;
        for(int i=0;i<k;++i)for(int j=0;j<k;++j){
            W[i][j]=i==j?lam[i]:chord(i,j);
            G[i][j]=i==j?1.:0.;
        }
        for(int t=0;t<k;++t){
            double x=W[t][t];assert(x>0);
            det*=x;
            for(int j=t;j<k;++j)W[t][j]/=x;
            for(int j=0;j<=t;++j)G[t][j]/=x;
            for(int i=0;i<k;++i)if(i!=t&&W[i][t]){
                double f=W[i][t];
                for(int j=t+1;j<k;++j)W[i][j]-=f*W[t][j];
                for(int j=0;j<=t;++j)G[i][j]-=f*G[t][j];
            }
        }
        return det;
    }
    void prepare(double h,double penalty){
        H=h;mu=penalty;fill_n(status,k,-1);
        for(int i=0;i<=n;++i){
            auto&z=e[i];z.a=va[i];z.b=vb[i];
            for(int mask=0;mask<4;mask++){
                Cost g=orbit::link(source(mask&1?a[i]:i),target(mask&2?b[i]:i));
                z.y[mask]=double(g.gain)-H*g.risk/500000.;
            }
        }
    }
    double prob(int i,int t=-1,double h=0,int force=0)const{
        if(i<0)return 0;
        if(status[i]>=0)return status[i];
        if(i==t)return force;
        return 1-lam[i]*(G[i][i]+(t<0?0:h*G[i][t]*G[t][i]));
    }
    double effect(int i,int j,int t,double h)const{
        return G[i][j]+(t<0?0:h*G[i][t]*G[t][j]);
    }
    double expectedEdges(int t=-1,double h=0,int force=0)const{
        double ans=0;
        for(int u=0;u<=n;++u){
            auto&z=e[u];int i=z.a,j=z.b;
            double a=prob(i,t,h,force),b=prob(j,t,h,force);
            double ab=a*b;
            if(i>=0&&j>=0&&status[i]<0&&status[j]<0&&i!=t&&j!=t)
                ab-=lam[i]*lam[j]*effect(i,j,t,h)*effect(j,i,t,h);
            ans+=z.y[0]+(z.y[1]-z.y[0])*a+(z.y[2]-z.y[0])*b+(z.y[3]-z.y[2]-z.y[1]+z.y[0])*ab;
        }
        return ans;
    }
    double expectedCost()const{
        double s=pole.bill;
        for(int i=0;i<k;++i)for(int j=0;j<i;++j)s+=.5*(G[i][j]-G[j][i])*(d[i].tok*d[j].fee-d[j].tok*d[i].fee);
        return s;
    }
    double costCoef(int t)const{
        double a=0,b=0,c=0,d0=0;
        for(int i=0;i<k;i++){
            a+=d[i].tok*G[i][t];b+=d[i].fee*G[t][i];
            c+=d[i].fee*G[i][t];d0+=d[i].tok*G[t][i];
        }
        return .5*(a*b-c*d0);
    }
    double stepFactor(int t,int x)const{
        return x?lam[t]/(1-lam[t]*G[t][t]):-1/G[t][t];
    }
    void commit(int t,int x,double h){
        status[t]=x;
        copy_n(G[t],k,A);
        for(int i=0;i<k;i++){
            double u=h*G[i][t];
            for(int j=0;j<k;++j)G[i][j]+=u*A[j];
        }
        if(!x)for(int i=0;i<k;++i)G[i][t]=G[t][i]=0;
    }
    double run(mt19937_64&rng,int mode=0){
        Seq order(k);iota(order.begin(),order.end(),0);shuffle(order.begin(),order.end(),rng);
        double cost=expectedCost();
        for(int t:order){
            double p=prob(t),b=costCoef(t);int x=p>.5;
            if(p>1.e-8&&p<1.-1.e-8){
                auto score=[&](int v){
                    double h=stepFactor(t,v);
                    return expectedEdges(t,h,v)-mu*H/capB*(cost+h*b);
                };
                x=score(1)>score(0);
            }
            double h=stepFactor(t,x);cost+=h*b;
            commit(t,x,h);
        }
        return cost;
    }
};
// A general pairwise order penalty is an additional linear observable on skew(G).
// R[i,j] means a penalty when task in anchor slot i precedes task in anchor slot j.
struct PairDP:DP{
 alignas(64) double R[N][N],J[N][N],pref[N][N];
 double basePair=0;
 void setupPair(){
    basePair=0;
    for(int i=0;i<=n;i++)pref[0][i]=pref[i][0]=0;
    for(int i=0;i<n;i++){
       double z=0;
       for(int j=0;j<n;j++){
          if(i<j)basePair+=R[i][j];
          z+=R[i][j];
          pref[i+1][j+1]=pref[i][j+1]+z;
       }
    }
    auto rect=[&](int i,int j){
       int x=l[i]/2,y=r[i]/2,a=l[j]/2,b=r[j]/2;
       return (pref[y][b]-pref[y][a])-(pref[x][b]-pref[x][a]);
    };
    for(int i=0;i<k;++i){
       J[i][i]=0;
       for(int j=0;j<i;++j)J[i][j]=.5*(rect(i,j)-rect(j,i)),J[j][i]=-J[i][j];
    }
 }
 double expectedPair()const{
    double z=basePair;
    for(int i=0;i<k;i++)for(int j=0;j<k;j++)z+=J[i][j]*G[i][j];
    return z;
 }
 double pairCoef(int t)const{
    double z=0;
    for(int i=0;i<k;i++)if(G[i][t]!=0){
       double s=0;
       for(int j=0;j<k;++j)s+=J[i][j]*G[t][j];
       z+=G[i][t]*s;
    }
    return z;
 }
 void pressure(int mode){
    int rank[N];for(int i=0;i<n;i++)rank[q[i]]=i;
    for(int i=0;i<n;i++){
       auto u=p[i];
       for(int j=0;j<n;j++){
          auto v=p[j];
          R[i][j]=0;
          if(i<=j)continue;
          bool same=rank[u]>rank[v];
          if(preds[u].test(v)||Hi[v]<Lo[u]){
             R[i][j]=200000.;
          }else if(mode>0&&same){
             // Penalize common order violations that could cause window failures.
             int up=i>Hi[v],down=j<Lo[u];
             R[i][j]+=up||down?40000.:0.;
             if(mode>=2)R[i][j]+=20000./max(1,n)*(i-j);
          }
       }
    }
    setupPair();
 }
 double decide(mt19937_64&rng){
    Seq order(k);iota(order.begin(),order.end(),0);shuffle(order.begin(),order.end(),rng);
    double cost=expectedCost();
    for(int t:order){
       double p=prob(t),b=costCoef(t);int x=p>.5;
       if(p>1.e-8&&p<1.-1.e-8){
          double d=pairCoef(t)+mu*H/capB*b;
          auto score=[&](int v){
             double h=stepFactor(t,v);
             return expectedEdges(t,h,v)-d*h;
          };
          x=score(1)>score(0);
       }
       double h=stepFactor(t,x);cost+=h*b;
       commit(t,x,h);
    }
    return cost;
 }
};

}
#ifndef SELFTEST
int main(int argc,char**argv){
 using namespace orbit;
 if(argc<2)return 2;
 AstraTextReader reader;if(!reader.load()||!reader.finish())return 3;
 int steps=argc>=3?atoi(argv[2]):12;
 mt19937_64 rng(argc>=4?atoll(argv[3]):15076213);
 ifstream f(argv[1]);vector<Seq> pool;
 while(true){
   Seq x(n);if(!(f>>x[0]))break;
   for(int i=1;i<n;++i)if(!(f>>x[i]))return 4;
   for(int&i:x)--i;
   auto y=read_cost(x);if(y.bill>capB)return 5;
   if(find(pool.begin(),pool.end(),x)==pool.end())pool.push_back(x);
 }
 if(pool.empty())return 6;
 sort(pool.begin(),pool.end(),[](const Seq&x,const Seq&y){return read_cost(x).value()>read_cost(y).value();});
 Seq ans=pool[0];Cost best=read_cost(ans);LD old=best.value();double t0=sec();
 auto obj=make_unique<PairDP>();auto&v=*obj;
 int cnt=0,wins=0,valid=0,bad=0,changed=0,mixed=0,total=0,large=0;
 for(int step=0;step<steps&&pool.size()>=2;++step){
    int j=1+step%(pool.size()-1);
    v.build(ans,pool[j],rng);
    v.prepare(max(1.,double(Q+best.gain)),1);
    int flavor=step%6;
    v.pressure(flavor%3);
    fill_n(v.lam,v.k,flavor<3?1.:8.);
    v.inverse();double bill=v.decide(rng);
    ++cnt;total+=v.k;large=max(large,v.k);
    auto y=v.realize(v.status);
    if(y.empty()){++bad;continue;}
    mixed+=y!=ans&&y!=pool[j];
    auto c=read_cost(y);if(c.bill>capB)continue;
    ++valid;changed+=y!=ans&&y!=pool[j];
    if(abs(c.bill-bill)>2.){cerr<<"bill mismatch "<<fixed<<c.bill<<" "<<bill<<"\n";return 7;}
    if(c.value()>best.value()){ans=y;best=c;++wins;}
 }
 cerr<<setprecision(14)<<old<<' '<<best.value()<<' '<<pool.size()<<' '<<cnt<<' '<<total<<' '<<mixed<<' '<<valid<<' '<<wins<<' '<<changed<<' '<<large<<' '<<bad<<' '<<sec()-t0<<'\n';
 for(int v:ans)cout<<v+1<<" ";
 cout<<"\n";
}
#endif
