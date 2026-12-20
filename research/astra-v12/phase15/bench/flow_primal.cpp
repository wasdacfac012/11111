// Single-threaded diagnostic. No recipe, no identifier and no saved path in the program.
// Uses the repository's input, assignment and integer exponential enclosure.
#define main archive_joint_main
#include "../../old/AstraJoint.cpp"
#undef main
namespace timed {
using namespace routing;
using exact::ensure;
struct E {int i,j,cut; double w;};
struct Cdf{int i,j,s;};
struct Best{
 L top=-inf,second=-inf;int from=-1;
 inline void add(L v,int i){if(v>top){second=top;top=v;from=i;}else if(v>second)second=v;}
 inline L except(int i)const{return from==i?second:top;}
};
struct Flow {
 int H,k,dim;
 L root,bill,base,record,witness; L row[Max],col[Max];
 L w[Max][Max];bool allowed[Max][Max]{};
 vector<Cdf> cuts;vector<vector<int>> at;int offset[Max][Max];
 vector<pair<int,int>> cand;
 vector<vector<E>> pairs;
 vector<int> active[Max];
 VD x;
 double b[Max][Max],F[Max][Max],C[Max][Max],P[Max][Max],Hstar[Max][Max];
 double q[Max][Max],tempo;
 Seq ref;
 void build(const Seq&seed,int keep,int stride){
   ensure(n>=2&&flat,"only equal-ratio n>=2");
   ref=seed;
   auto y=eval(ref);ensure(y.bill<=capB,"infeasible"); H=Q+89000*(n-1);ensure(H>=10000,"H too small");
   bill=downward(Z(T)*y.bill,capB);
   witness=downward(Z(T)*y.arcs.gain,H)-20000LL*y.arcs.risk;
   auto ap=make_unique<Match>(n+1);
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
     if(i==j)continue;
     if(i==n){if(Lo[j]>0)continue;}
     else if(j==n){if(Hi[i]!=n-1)continue;}
     else if(preds[i][j]||(succs[i]&preds[j]).any()||Lo[i]+1>Hi[j]||Lo[j]>Hi[i]+1)continue;
     ap->w[i][j]=upward(Z(T)*arc[i][j].gain,H)-20000LL*arc[i][j].risk;
   }
   ap->solve();base=ap->score;record=base;
   for(int i=0;i<=n;i++){row[i]=-ap->u[i];col[i]=-ap->v[i];}
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
      allowed[i][j]=ap->w[i][j]!=-inf;
      w[i][j]=allowed[i][j]?ap->w[i][j]+ap->u[i]+ap->v[j]:-inf;ensure(w[i][j]<=0,"reduced");
   }
   dim=n;at.resize(n);
   for(int i=0;i<n;i++)for(int j:post[i]){
     for(int s=max(0,Lo[j]-1);s<=min(n-2,Hi[i]);s+=stride){
      at[s+1].push_back(dim);cuts.push_back({i,j,s});dim++;
    }
   }
   k=keep;
   x.assign(dim,0);for(int c=n;c<dim;c++)x[c]=.085;
   for(int t=0;t<n;t++)for(int i=0;i<n;i++)if(Lo[i]<=t&&Hi[i]>=t)active[t].push_back(i);
   set<pair<int,int>> st;
   for(int i=0;i<n;i++){
      for(int rev=0;rev<2;rev++){
        vector<pair<L,int>> a;
        for(int j=0;j<n;j++)if(rev?allowed[j][i]:allowed[i][j])a.emplace_back(-(rev?w[j][i]:w[i][j]),j);
        sort(a.begin(),a.end());int cnt=0;
        for(auto [d,j]:a){ if(cnt++>=k)break;st.insert(rev?make_pair(j,i):make_pair(i,j));}
      }
   }
   for(auto [i,j,s]:cuts)if(allowed[i][j])st.insert({i,j});
   for(int t=1;t<n;t++)st.insert({ref[t-1],ref[t]});
   ensure(1LL*st.size()*n<=5200000LL,"sparse workspace cap");
   cand.assign(st.begin(),st.end());
   pairs.resize(n);
   for(auto [i,j]:cand)for(int t=max(Lo[i]+1,Lo[j]);t<=min(Hi[i]+1,Hi[j]);t++)pairs[t].push_back({i,j,0,0});
   for(int t=1;t<n;t++){
     for(int m:at[t]){auto [i,j,s]=cuts[m-n];offset[i][j]=m;}
     for(auto&e:pairs[t])e.cut=offset[e.i][e.j];
     for(int m:at[t]){auto [i,j,s]=cuts[m-n];offset[i][j]=0;}
   }
   cerr<<"variables "<<dim<<" active arcs "<<cand.size()<<" layers "<<n<<" build "<<sec()<<'\n';
 }
 // Integer certificate. Lambda_s*(1[a<s] - 1[b<=s+1] + 1[a=s and b=s+1])>=0 for each precedence a<b.
 L verify(const VD&y){
    auto p=make_unique<array<array<L,Max>,Max>>();
    auto price=[](double a){ensure(isfinite(a)&&abs(a)<100.,"price range");return llround(Scale*a);};
    int id=n;for(auto [u,v,s]:cuts){
       L l=price(y[id]*y[id]); ++id;
       if(s)(*p)[s-1][u]+=l;
       (*p)[s+1][v]-=l;
    }
    L total=base;
    for(int i=0;i<n;i++){
       L sum=-price(y[i]);total-=sum;
       for(int t=n-1;t>=0;t--){sum+=(*p)[t][i];(*p)[t][i]=sum;}
    }
    Best a[Max],b0[Max];
    for(int i:active[0])if(allowed[n][i])a[i].add(w[n][i]+(*p)[0][i],n);
    for(int t=1;t<n;t++){
       for(int m:at[t]){auto [i,j,s]=cuts[m-n];w[i][j]+=price(y[m]*y[m]);}
       for(int j:active[t])b0[j]=Best{};
       for(int i:active[t-1])if(a[i].top!=-inf)
         for(int j:active[t])if(allowed[i][j]){
            L v=a[i].except(j);if(v!=-inf)b0[j].add(v+w[i][j]+(*p)[t][j],i);
         }
       for(int j:active[t])a[j]=b0[j];
       for(int m:at[t]){auto [i,j,s]=cuts[m-n];w[i][j]-=price(y[m]*y[m]);}
    }
    L best=-inf;for(int i:active[n-1])if(allowed[i][n]&&a[i].top!=-inf)best=max(best,a[i].top+w[i][n]);
    ensure(best!=-inf,"empty state");total+=best;
    ensure(total>=witness,"invalid certificate");record=min(record,total);return total;
 }
 void prepare(double t){
    tempo=t;
    for(auto [i,j]:cand)q[i][j]=exp(max(-460.,w[i][j]/(Scale*t)));
    for(int i=0;i<n;i++){
        q[n][i]=allowed[n][i]?exp(max(-460.,w[n][i]/(Scale*t))):0;
        q[i][n]=allowed[i][n]?exp(max(-460.,w[i][n]/(Scale*t))):0;
    }
    for(int r=1;r<n;r++)for(E&e:pairs[r])e.w=q[e.i][e.j];
 }
 double objective(const VD&y,VD&gr){
    gr.assign(dim,0.);
    double ans=base/Scale;
    for(int i=0;i<n;i++){ans+=y[i];gr[i]=1.;}
    for(int t=0;t<n;t++)fill_n(b[t],n,0.);
    int id=n;
    for(auto [u,v,s]:cuts){
       double d=y[id]*y[id];++id;
       if(s)b[s-1][u]+=d;
       b[s+1][v]-=d;
    }
    for(int i=0;i<n;i++)b[n-1][i]-=y[i];
    for(int t=n-2;t>=0;t--)for(int i=0;i<n;i++)b[t][i]+=b[t+1][i];
    for(int t=0;t<n;t++){
        auto a=C[t],z=F[t];
        if(!t){for(int i:active[t])a[i]=q[n][i];}
        else{
           fill_n(a,n,0.);auto f=F[t-1];
           for(auto&e:pairs[t]){
               if(e.cut)e.w=q[e.i][e.j]*exp(min(110.,y[e.cut]*y[e.cut]/tempo));
               a[e.j]+=f[e.i]*e.w;
            }
        }
        double m=-1e50;
        for(int i:active[t])if(a[i]>0)m=max(m,b[t][i]);
        double sum=0;
        for(int i:active[t]){
           z[i]=a[i]>0?a[i]*exp(max(-240.,(b[t][i]-m)/tempo)):0;
           sum+=z[i];
        }
        if(!(sum>1e-250))return 1e100;
        ans+=m+tempo*log(sum);
        for(int i:active[t])z[i]/=sum;
    }
    double f=0;
    for(int i:active[n-1])f+=P[n-1][i]=F[n-1][i]*q[i][n];
    if(!(f>1e-250))return 1e100;
    ans+=tempo*log(f);for(int i:active[n-1])P[n-1][i]/=f;
    double r[Max];
    for(int t=n-1;t>0;t--){
       for(int j:active[t])r[j]=C[t][j]>1e-250?P[t][j]/C[t][j]:0;
       auto z=P[t-1];fill_n(z,n,0.);
       for(const auto&e:pairs[t]){
           double u=e.w*r[e.j];z[e.i]+=u;
           if(e.cut)gr[e.cut]+=2*y[e.cut]*u*F[t-1][e.i];
       }
       for(int i:active[t-1])z[i]*=F[t-1][i];
    }
    for(int i=0;i<n;i++){
       double v=0;
       for(int t=0;t<n;t++)Hstar[t][i]=v+=(t>=Lo[i]&&t<=Hi[i]?P[t][i]:0.);
       gr[i]-=v;
    }
    id=n;
    for(auto [u,v,s]:cuts){
        gr[id]+=2*y[id]*((s?Hstar[s-1][u]:0.)-Hstar[s+1][v]);id++;
    }
    return ans;
 }
 void fit(int its,double temp,double deadline){
    prepare(temp);struct Step{VD s,y;double a,r;};deque<Step>cache;
    auto dot=[](const VD&x,const VD&y){return inner_product(x.begin(),x.end(),y.begin(),0.);};
    VD g,g2,d,z(dim);double val=objective(x,g),h=temp;int it=0;
    for(;it<its&&sec()<deadline;it++){
        d=g;
        for(auto p=cache.rbegin();p!=cache.rend();++p){
           p->a=p->r*dot(p->s,d);for(int i=0;i<dim;i++)d[i]-=p->a*p->y[i];
        }
        for(double&u:d)u*=h;
        for(auto&t:cache){
           double a=t.a-t.r*dot(t.y,d);for(int i=0;i<dim;i++)d[i]+=a*t.s[i];
        }
        double gd=dot(g,d);if(gd<1e-13)break;
        double step=1.,nv;
        for(;;){
           for(int i=0;i<dim;i++)z[i]=x[i]-step*d[i];
           nv=objective(z,g2);
           if(nv<=val-1e-4*step*gd||step<1e-8)break;
           step*=.5;
        }
        if(step<1e-8)break;
        Step q;q.s.resize(dim);q.y.resize(dim);
        for(int i=0;i<dim;i++){q.s[i]=z[i]-x[i];q.y[i]=g2[i]-g[i];}
        double sy=dot(q.s,q.y);
        if(sy>1e-14){q.r=1./sy;h=min(1.,sy/dot(q.y,q.y));cache.push_back(move(q));if(cache.size()>25)cache.pop_front();}
        x.swap(z);g.swap(g2);val=nv;
    }
    L t=verify(x);
    cerr<<"tau "<<temp<<" it "<<it<<" loss "<<val-witness/Scale<<" verified "<<(t-witness)/Scale<<" upper "<<exact::show(exact::ub(H,t-bill))<<" elapsed "<<sec()<<'\n';
 }
};
}

namespace legacy {
namespace routing {
using I64 = long long;
using Seq = vector<int>;
constexpr int Max=501;
constexpr double rho=2.e-6;
constexpr I64 INF=1LL<<61;
using Clock=chrono::steady_clock;
inline const auto start=Clock::now();
inline double sec(){return chrono::duration<double>(Clock::now()-start).count();}
inline double limit=4.12;
inline uint64_t state=20261208;
inline unsigned rng(){
 state^=state>>12;state^=state<<25;state^=state>>27;
 return (state*2685821657736338717ULL)>>32;
}
inline int rnd(int k){return (uint64_t(rng())*k)>>32;}
inline double roll(){return (rng()+.5)/4294967296.;}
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
 double util()const{
    int x=Q+arcs.gain;
    if(bill==INF || (x==0 && n>1))return -1e100;
    return log(double(max(1,x)))-bill*invB-rho*arcs.risk;
 }
 bool beats(const Sol&b)const{
    if(bill>capB || b.bill>capB)return bill<b.bill;
    return util()>b.util()+1.e-13;
 }
};
inline Sol bestSol,cheap;
inline Seq ans,backup;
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
inline void keep(const Seq&p){
 Sol a=eval(p);
 if(a.bill<cheap.bill){cheap=a;backup=p;}
 if(a.beats(bestSol)){bestSol=a;ans=p;}
}
inline bool valid(){return bestSol.bill<=capB && int(ans.size())==n;}
inline bool writeBest(){
 if(!valid())return false;
 auto check=eval(ans);
 if(check.bill!=bestSol.bill||check.arcs.gain!=bestSol.arcs.gain||check.arcs.risk!=bestSol.arcs.risk)return false;
 for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
 return true;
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
 // Call only after the last expected token, with no trailing order.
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
namespace globalpath {
using namespace routing;
constexpr int N=Max;
inline int edf(){
 vector<int> release[N];int deg[N];
 priority_queue<pair<int,int>> ready;
 for(int i=0;i<n;i++){release[Lo[i]].push_back(i);deg[i]=int(pre[i].size());}
 Seq z;z.reserve(n);
 for(int t=0;t<n;t++){
    for(int i:release[t])if(!deg[i])ready.push({-Hi[i],i});
    if(ready.empty())return 0;
    int x=ready.top().second;ready.pop();
    if(Hi[x]<t)return 0;
    z.push_back(x);for(int y:post[x])if(--deg[y]==0&&Lo[y]<=t)ready.push({-Hi[y],y});
 }
 keep(z);return valid();
}
}

namespace slots {
using namespace routing;
constexpr int M=512;
using U=uint64_t;
struct Mask {
 U x[8]{};
 inline void set(int j){x[j>>6]|=U(1)<<(j&63);}
 inline void reset(int j){x[j>>6]&=~(U(1)<<(j&63));}
 inline bool has(int j)const{return x[j>>6]>> (j&63)&1;}
};
static inline int pop(U &x){int j=__builtin_ctzll(x);x&=x-1;return j;}
struct Model {
    int lo[M],hi[M],bydue[M];
    bool rev;
    U salt[M];
    double D,tauBase;
    alignas(64) float arcValue[M][M];
    alignas(64) double arcK[M][M],arcT[M][M],expt[M][M],fo[M][M],ba[M][M];
    alignas(64) float u[M][M],late[M][M];
    double price[M],zPrice[M],occ[M],tau;
    double fit;
    double cutoff;
    int length[M];
    int active[M][M];
    double precedence=.6;
    alignas(64) float cumulative[M][M],pnode[M][M];
    Mask before[M];
    float bias[M][M]{};
    // Damped probability messages for direct predecessor and successor events.
    // Link a path of categorical slots I_t with the rank variables Z_i using
    // 1{I_t=i}=1{Z_i=t}. Every edge of the precedence DAG carries two
    // cavity CDFs instead of reusing the marginal of either endpoint.
    struct Coupling{
        int a,b;
        float left[M],right[M];
    };
    vector<Coupling> dag;
    alignas(64) float pres[M][M],y[M][M],nextPres[M][M];
    double damp=.48,back=.95,frac=.8,slack=.02,distinct=.8,weight1=.8;
    double settle=.5;
    int bp=1;
    void newRound(){
        dag.clear();
        for(int i=0;i<n;i++){
            fill_n(pres[i],n,1.f);
            for(int j:(rev?pre[i]:post[i]))if(hi[i]>=lo[j]){
                dag.emplace_back();auto &e=dag.back();e.a=i;e.b=j;
                fill_n(e.left,n,1.f);fill_n(e.right,n,1.f);
            }
        }
    }
    void updateLinks(){
        const float ceps=slack;
        for(int i=0;i<n;i++){
           float *h=y[i];
           fill_n(nextPres[i],n,1.f);
           for(int t=lo[i];t<=hi[i];t++){
              double p=clamp(double(pnode[t][i])/max(.2,1.-settle+settle*occ[i]),0.,.999);
              double num=p/(max(1.e-9,expt[t][i])*max(.01,1.-distinct*p));
              h[t]=float(num*pres[i][t]*max(1.f,bias[t][i]));
           }
        }
        for(auto&e:dag){
            int i=e.a,j=e.b;
            float *h=y[i],*z=y[j],xx[M];
            double sum=0;
            for(int t=lo[i];t<=hi[i];t++){
                xx[t]=h[t]/(1+back*(e.left[t]-1));sum+=xx[t];
            }
            double part=1./max(1.e-30,sum),a=0;
            for(int t=lo[i];t<=hi[i];t++){
                if(t>=lo[j]){
                   float nw=(ceps+a*part)/(1+ceps);
                   nw=frac*nw+(1-frac)*e.right[t];
                   e.right[t]=nw;nextPres[j][t]*=nw;
                }
                a+=xx[t];
            }
            sum=0;
            for(int t=lo[j];t<=hi[j];t++){
                xx[t]=z[t]/(1+back*(e.right[t]-1));sum+=xx[t];
            }
            part=1./max(1.e-30,sum);a=0;
            for(int t=hi[j];t>=lo[j];t--){
                if(t<=hi[i]){
                    float nw=(ceps+a*part)/(1+ceps);
                    nw=frac*nw+(1-frac)*e.left[t];
                    e.left[t]=nw;nextPres[i][t]*=nw;
                }
                a+=xx[t];
            }
        }
        for(int i=0;i<n;i++){
            double sum=0;
            for(int t=lo[i];t<=hi[i];t++){
                float a=nextPres[i][t]=max(1.e-14f,nextPres[i][t]);
                y[i][t]*=a/max(1.e-14f,pres[i][t]);pres[i][t]=a;sum+=y[i][t];
            }
            double part=1./max(1.e-30,sum);
            double scale=0,target=0;
            for(int t=lo[i];t<=hi[i];t++){
                double x=clamp(y[i][t]*part,0.,.99);
                float v=max(1.e-12f,pres[i][t])*max(1.f,bias[t][i])/max(.01,1.-distinct*x);
                v=powf(v,weight1);
                nextPres[i][t]=v;
                scale+=expt[t][i]*pnode[t][i];target+=v*pnode[t][i];
            }
            double c=clamp(scale/max(1.e-30,target),1.e-2,1.e2);
            for(int t=lo[i];t<=hi[i];t++){
                expt[t][i]=(1.-damp)*expt[t][i]+damp*c*nextPres[i][t];
            }
        }
    }

    void updateDAG(){
        if(!precedence)return;
        for(int i=0;i<n;i++){
           double sum=0;
           for(int t=0;t<n;t++){
              if(t>=lo[i]&&t<=hi[i])sum+=pnode[t][i];
              cumulative[i][t]=clamp(sum/max(1.e-12,occ[i]),0.,1.);
           }
        }
        for(int i=0;i<n;i++){
           const auto &prev=rev?post[i]:pre[i];
           const auto &next=rev?pre[i]:post[i];
           if(prev.empty()&&next.empty())continue;
           for(int t=lo[i];t<=hi[i];t++){
              double v=1;
              for(int j:prev)v*=.02+(t?cumulative[j][t-1]:0.f);
              for(int j:next)v*=1.02-cumulative[j][t];
              expt[t][i]=.61*expt[t][i]+.39*pow(max(1.e-15,v),precedence)*max(1.f,bias[t][i]);
           }
        }
    }
    inline bool eligible(int j,const Mask &m)const{
        U missing=0;
        for(int u=0;u<8;u++)missing|=before[j].x[u]&m.x[u];
        return missing==0;
    }
    Link edge(int a,int b)const{return rev?arc[b][a]:arc[a][b];}
    // For equal token/fee ratios, a neighboring swap changes no bill term.
    // Reverse orientation swaps the windows and direction of every arc.
    void init(bool reverseFlag,double target){
        rev=reverseFlag;
        D=target;
        for(int i=0;i<n;i++){
            lo[i]=rev?n-1-Hi[i]:Lo[i];hi[i]=rev?n-1-Lo[i]:Hi[i];
            bydue[i]=i;
            salt[i]=U(rng())<<32 | rng();
        }
        sort(bydue,bydue+n,[&](int i,int j){return hi[i]<hi[j];});
        for(int i=0;i<n;i++)before[i]=Mask{};
        for(int k=0;k<n;k++){
            const auto &after=rev?pre[bydue[k]]:post[bydue[k]];
            for(int u:after)before[u].set(k);
        }
        for(int t=0;t<n;t++){
            length[t]=0;
            for(int j=0;j<n;j++)if(lo[j]<=t&&t<=hi[j])active[t][length[t]++]=j;
        }
        vector<double> gaps;
        for(int i=0;i<n;i++){
            vector<float> temp;
            for(int j=0;j<n;j++){
                Link e=edge(i,j);
                float w=float(e.gain-rho*D*e.risk);
                int x=rev?j:i,y=rev?i:j;
                if(i==j||lo[i]+1>hi[j]||lo[j]>hi[i]+1||preds[x][y]||(preds[y]&succs[x]).any())w=-1.e9;
                arcValue[i][j]=w;
                if(w>-1.e8)temp.push_back(w);
            }
            if(temp.size()>5){
                nth_element(temp.begin(),temp.begin()+4,temp.end(),greater<float>());
                gaps.push_back((*max_element(temp.begin(),temp.begin()+4)-temp[4])*.38);
            }
        }
        if(gaps.empty())tauBase=6400;else{
            nth_element(gaps.begin(),gaps.begin()+gaps.size()/2,gaps.end());
            tauBase=clamp(gaps[gaps.size()/2],1600.,11500.);
        }
    }
    // Gibbs chain on all n time slots. Repeats are temporarily allowed.
    void matrix(){
        double top=0;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)top=max(top,double(arcValue[i][j]));
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            double x=(arcValue[i][j]-top)/tau;
            arcK[i][j]=arcT[j][i]=x<-180?0.:exp(x);
        }
        for(int t=0;t<n;t++){
            fill_n(expt[t],n,0.);
            for(int r=0;r<length[t];r++){
                int j=active[t][r];
                expt[t][j]=max(1.f,bias[t][j]);
            }
        }
    }
    static inline void addScaled(double* __restrict__ a,const double* __restrict__ b,double v,int count){
        for(int i=0;i<count;i++)a[i]+=v*b[i];
    }
    struct Hop {int i,j;double w;};
    vector<Hop> hop;
    vector<int> stepArc[M];
    vector<double> arr[M],dep[M];
    int degree=1800;
    double cutoffArc=.002;
    // Retain both orientations of promising pairs and forbid immediate returns
    // in the relaxed walk. The final permutation already forbids all repeats.
    void prohibit(){
       vector<tuple<double,int,int>> pairs;
       if(degree)for(int i=0;i<n;i++)for(int j=0;j<i;j++){
          if(!arcK[i][j]||!arcK[j][i])continue;
          double q=arcK[i][j]*arcK[j][i]*exp((price[i]+price[j])/tau);
          if(q>cutoffArc)pairs.emplace_back(q,i,j);
       }
       sort(pairs.begin(),pairs.end(),greater<>());
       hop.clear();
       for(int t=0;t<n;t++)stepArc[t].clear();
       for(auto [v,i,j]:pairs){
          if(int(hop.size())>=degree)break;
          for(int r=0;r<2;r++){
             for(int t=max(lo[i],lo[j]-1);t<=min(hi[i],hi[j]-1);t++)stepArc[t].push_back(hop.size());
             hop.push_back({i,j,arcK[i][j]});
             swap(i,j);
          }
       }
       for(int t=0;t<n;t++){
          arr[t].assign(hop.size(),0.);
          dep[t].assign(hop.size(),0.);
       }
    }
    inline void correctF(double*f,int t){
       if(t<2)return;
       for(int e:stepArc[t-1]){
          auto a=hop[e];f[a.j]-=arr[t-2][e^1]*a.w;
       }
    }
    inline void correctB(double*b,int t,double*adjust){
       for(int e:stepArc[t]){
          auto a=hop[e];
          double k=a.w*expt[t+1][a.j]*zPrice[a.j];
          b[a.i]-=dep[t+1][e^1]*k;
          dep[t][e]=max(0.,ba[t+1][a.j]-dep[t+1][e^1])*k;
          if(t)adjust[a.i]+=arr[t-1][e^1]*dep[t][e];
       }
    }
    inline double subtract(int t,int e)const{
       auto a=hop[e];
       double b=ba[t+1][a.j],f=fo[t][a.i];
       double p=t?arr[t-1][e^1]:0,q=dep[t+1][e^1];
       return a.w*expt[t+1][a.j]*zPrice[a.j]*(f*b-max(0.,f-p)*max(0.,b-q));
    }

    bool fb(bool finish,double pressure){
        if(sec()>cutoff)return false;
        for(int i=0;i<n;i++)zPrice[i]=exp(clamp(price[i]/tau,-130.,130.));
        for(int t=0;t<n;t++){
            if((t&31)==0&&sec()>cutoff)return false;
            auto f=fo[t];double z=0;
            if(t){
                fill_n(f,n,0.);
                for(int r=0;r<length[t-1];r++){
                    int i=active[t-1][r];
                    if(fo[t-1][i]>1.e-32)addScaled(f,arcK[i],fo[t-1][i],n);
                }
            }else fill_n(f,n,1.);
            correctF(f,t);
            for(int r=0;r<length[t];r++){
                int i=active[t][r];double x=max(0.,f[i])*expt[t][i]*zPrice[i];
                f[i]=x;z=max(z,x);
            }
            if(z<1.e-250)return false;
            z=1./z;
            for(int r=0;r<length[t];r++)f[active[t][r]]*=z;
            if(t)for(int e:stepArc[t-1]){
                auto a=hop[e];
                double x=fo[t-1][a.i]-(t>=2?arr[t-2][e^1]:0);
                arr[t-1][e]=max(0.,x)*a.w*expt[t][a.j]*zPrice[a.j]*z;
            }
        }
        if(sec()>cutoff)return false;
        fill_n(occ,n,0.);
        if(finish)fill_n(late[n],n,0.);
        alignas(64) double massleft[M]{};
        for(int t=n-1;t>=0;t--){
            if((t&31)==0&&sec()>cutoff)return false;
            auto b=ba[t];double z=0;
            if(t+1<n){
                fill_n(b,n,0.);
                for(int r=0;r<length[t+1];r++){
                    int j=active[t+1][r];
                    double q=ba[t+1][j]*expt[t+1][j]*zPrice[j];
                    if(q>1.e-32)addScaled(b,arcT[j],q,n);
                }
            }else fill_n(b,n,1.);
            double total=0;
            alignas(64) double adjust[M]{};
            correctB(b,t,adjust);
            for(int r=0;r<length[t];r++){
                int i=active[t][r];b[i]=max(0.,b[i]);z=max(z,b[i]);total+=max(0.,fo[t][i]*b[i]-adjust[i]);
            }
            if(z<1.e-240||total<1.e-240)return false;
            z=1./z;
            if(finish)fill_n(u[t],n,-1.e20f);
            for(int r=0;r<length[t];r++){
                int i=active[t][r];
                double prob=max(0.,fo[t][i]*b[i]-adjust[i])/total;
                occ[i]+=prob;pnode[t][i]=prob;
                b[i]*=z;
                if(finish){
                    u[t][i]=price[i]+tau*log(max(b[i]*expt[t][i],1.e-66));
                    massleft[i]+=prob;
                }
            }
            for(int e:stepArc[t])dep[t][e]*=z;
            if(finish)for(int i=0;i<n;i++)late[t][i]=massleft[i];
        }
        fit=0;
        for(int i=0;i<n;i++)fit+=fabs(occ[i]-1);
        fit/=n;
        if(finish){
            for(int i=0;i<n;i++)for(int t=0;t<n;t++){
                double prob=min(1.,late[t][i]/max(1.e-20,occ[i]));
                late[t][i]=pressure*tau*log(max(prob,1.e-7));
            }
        }
        return true;
    }
    static constexpr int HIST=16;
    double residual[M],lastF[M],lastP[M],step[HIST][M],diff[HIST][M],wD[HIST][HIST];
    int startH=2,freeze=7,memory=13;
    double correction=0;
    double speed=.66,ridge=.001;
    // Regularized least-squares mixing of centered log-occupancy residuals.
    void accelerate(int k){
        double avg=0,err=0;
        for(int i=0;i<n;i++){
            double h=clamp(occ[i],1.e-18,1000.);
            residual[i]=-log(h);
            if(correction)residual[i]*=pow(max(.2,min(4.,h)),correction);
            avg+=residual[i];
        }
        int h=min(memory,max(0,k-startH)),h0=h?(k-startH-1)%memory:0;
        for(int i=0;i<n;i++){
            residual[i]-=avg/n;
            err+=residual[i]*residual[i];
            if(h){
               step[h0][i]=price[i]/tau-lastP[i];
               diff[h0][i]=residual[i]-lastF[i];
            }
            lastP[i]=price[i]/tau;lastF[i]=residual[i];
        }
        double A[HIST][HIST+1]{},sc[HIST]{};
        auto dot=[](const double* p,const double* q){
           double sum=0.;for(int i=0;i<n;i++)sum+=p[i]*q[i];
           return sum;
        };
        for(int j=0;j<h;j++){
           wD[h0][j]=wD[j][h0]=dot(diff[h0],diff[j]);
        }
        for(int i=0;i<h;i++){
           for(int j=0;j<h;j++)A[i][j]=wD[i][j];
           A[i][i]+=1.e-15+ridge*(err+A[i][i]);
           A[i][h]=dot(diff[i],residual);
        }
        for(int i=0;i<h;i++)for(int j=0;j<h;j++)if(j!=i){
           double x=A[j][i]/A[i][i];
           for(int a=i;a<=h;a++)A[j][a]-=x*A[i][a];
        }
        for(int i=0;i<h;i++)sc[i]=A[i][h]/A[i][i];
        double rate=h?speed:.46;
        double sqr=0;
        for(int i=0;i<n;i++){
            double d=rate*residual[i];
            for(int a=0;a<h;a++)d-=sc[a]*(step[a][i]+rate*diff[a][i]);
            residual[i]=d;sqr+=d*d;
        }
        double scale=min(1.,sqrt(4*err/max(sqr,1.e-20)));
        double total=0;
        for(int i=0;i<n;i++){
            price[i]+=tau*scale*residual[i];
            total+=price[i];
        }
        for(int i=0;i<n;i++)price[i]=clamp(price[i]-total/n,-120*tau,120*tau);
    }

    double factor=.90,overlap=.80,priorWeight=.65;
    int rounds=25;
    // Warm dual prices from a time-overlap weighted transport relaxation.
    void preload(){
       if(!factor||!rounds)return;
       vector<double> kernel(size_t(n)*n);
       double row[M],col[M];
       for(int i=0;i<n;i++){
          row[i]=col[i]=1.;
          for(int j=0;j<n;j++){
             double w=0;
             if(arcK[i][j]>0){
                int z=1+min(hi[i],hi[j]-1)-max(lo[i],lo[j]-1);
                double d=sqrt((hi[i]-lo[i]+1.)*(hi[j]-lo[j]+1.));
                w=pow(max(1,z)/d,overlap)*arcK[i][j];
             }
             kernel[i*n+j]=w;
          }
       }
       for(int k=0;k<rounds;k++){
          for(int i=0;i<n;i++){
             double *p=kernel.data()+i*n;
             double sum=0;
             for(int j=0;j<n;j++)sum+=p[j]*col[j];
             row[i]=clamp(1./max(sum,1.e-18),1.e-18,1.e18);
          }
          fill_n(col,n,0.);
          for(int i=0;i<n;i++)addScaled(col,kernel.data()+i*n,row[i],n);
          for(int j=0;j<n;j++)col[j]=clamp(1./max(col[j],1.e-18),1.e-18,1.e18);
       }
       double sum=0;
       for(int i=0;i<n;i++){
          price[i]=priorWeight*price[i]+factor*tau*log(row[i]*col[i]);
          sum+=price[i];
       }
       for(int i=0;i<n;i++)price[i]-=sum/n;
    }

    bool solveField(double temp,double q,int iterations,double last){
        tau=tauBase*temp;cutoff=last;
        matrix();
        for(int i=0;i<n;i++){
            double z=0;for(int t=lo[i];t<=hi[i];t++)z+=expt[t][i];
            price[i]=-tau*log(max(1.e-12,z));
        }
        preload();prohibit();if(bp)newRound();
        double best=1.e30,chosen[M]{};
        for(int k=0;k<iterations;k++){
            if(!fb(false,q))return false;
            if(k>=2&&k<iterations-freeze){if(bp)updateLinks();else updateDAG();}
            if(k==iterations-freeze)best=1.e30;
            if(fit<best){best=fit;copy(price,price+n,chosen);}
            accelerate(k);
        }
        copy(chosen,chosen+n,price);
        return fb(true,q);
    }
};
}

namespace slots {
constexpr int WMAX=5200;
struct Wave: Model {
    struct Route {
        Mask rem;
        U hash;
        int last,trace;
        double score;
    };
    struct Step {
        int prev,j;
    };
    struct Proposal {
        int parent,j;
        float rank,cond;
        bool operator<(const Proposal&o)const{return rank>o.rank;}
    };
    struct Pick {
        int j;float factor,priority;
        bool operator<(const Pick&o)const{return priority>o.priority;}
    };
    struct Row {
        int tag,sz;
        Pick opt[M];
    };
    Row row[M];
    int serial=0;
    int due[M];
    float penalty[64][256],target[M],future[M];
    static constexpr int HSIZE=1<<16;
    int label[HSIZE]{},index[HSIZE];
    U key[HSIZE];
    vector<Route> a0,a1;
    vector<Step> bk;
    vector<Proposal> pc,chosen;
    int beam,kth,tuid=0;
    float pressure(const Mask &m)const{
        auto p=(const unsigned char*)m.x;
        float z=0;
        for(int x=0;x<(n+7)/8;x++)z+=penalty[x][p[x]];
        return z;
    }
    // First saturated deadline of the remaining interval matching.
    // With monotone propagated windows, a ready job at this cut is safe.
    int deadline(const Mask &m,int t)const{
        int done=t;
        for(int z=0;z<(n+63)/64;z++){
            U w=m.x[z];
            if(!w)continue;
            int h=hi[bydue[64*z+__builtin_ctzll(w)]];
            if(h==n-1)break;
            int k=__builtin_popcountll(w);
            if(done+k<=h){done+=k;continue;}
            while(w){
                int x=bydue[64*z+pop(w)];
                if(hi[x]==done++||hi[x]==n-1)return hi[x];
            }
        }
        return n-1;
    }
    void makeLayer(int t){
        ++serial;
        for(int i=0;i<n;i++){
            future[i]=hi[i]<=t?0:late[t+1][i];
            target[i]=u[t][i]-future[i];
        }
        for(int x=0;x<(n+7)/8;x++){
            auto f=penalty[x];f[0]=0;
            for(int j=1;j<256;j++){
                int i=8*x+__builtin_ctz(j);
                f[j]=f[j&(j-1)]+(i<n?future[bydue[i]]:0);
            }
        }
    }
    inline float arcWeight(int last,int j)const{return last==n?0:arcValue[last][j];}
    void beginRow(int i,int t){
        auto&d=row[i];
        d.tag=serial;
        for(int x=0;x<length[t];x++){
            int j=active[t][x];
            float z=arcWeight(i,j)+target[j];
            d.opt[x]={j,z,z+adjust[i][j]};
        }
        d.sz=length[t];
        if(d.sz>kth){
            d.sz=kth;
            nth_element(d.opt,d.opt+kth,d.opt+length[t]);
        }
    }
    inline void generate(int t,int l){
        auto& x=a0[l];
        int h=deadline(x.rem,t);
        float score=x.score+pressure(x.rem);
        auto& d=row[x.last];if(d.tag!=serial)beginRow(x.last,t);
        int z=pc.size();float v0=rowCondition(l,x.last,x.rem);
        auto push=[&](Pick o){
            int j=o.j;if(hi[j]>h||!x.rem.has(due[j])||!eligible(j,x.rem))return;
            float cost=score+o.factor;
            float cc=v0+colCondition(l,x.last,j,x.rem);pc.push_back({l,j,cost+float(tau)*influence*cc,cc});
        };
        for(int i=0;i<d.sz;i++)push(d.opt[i]);
        if(int(pc.size())==z&&d.sz<length[t]){
            Pick q={-1,-1.e38f};
            for(int i=d.sz;i<length[t];i++){
                auto r=d.opt[i];
                if(r.factor>q.factor&&hi[r.j]<=h&&x.rem.has(due[r.j])&&eligible(r.j,x.rem))q=r;
            }
            if(q.j>=0)push(q);
        }
    }
    // Keep high-scoring distinct fronts by a 64-bit sketch. It affects only
    // proposal diversity. A full independent order check still gates output.
    void filter(){
        ++tuid;chosen.clear();
        int offset=0,total=pc.size();
        for(;;){
            int part=min(total,offset+beam+(beam>>2));
            if(part<total)nth_element(pc.begin()+offset,pc.begin()+part,pc.end());
            for(int r=offset;r<part;r++){
                auto ins=pc[r];
                U h=a0[ins.parent].hash^(salt[ins.j]*0xD1342543DE82EF95ULL);
                unsigned v=unsigned(h>>48);
                while(label[v]==tuid&&key[v]!=h)v=(v+1)&(HSIZE-1);
                if(label[v]!=tuid){
                    label[v]=tuid;key[v]=h;index[v]=int(chosen.size());
                    chosen.push_back(ins);
                }else if(ins.rank>chosen[index[v]].rank)chosen[index[v]]=ins;
            }
            if(int(chosen.size())>=beam||part==total)break;
            offset=part;
        }
        if(int(chosen.size())>beam){
            nth_element(chosen.begin(),chosen.begin()+beam,chosen.end());chosen.resize(beam);
        }
    }
    void extend(){
        a1.clear();r1.clear();
        for(auto&v:chosen){
            auto&q=a0[v.parent];int j=v.j;
            copyFlow(v.parent,q.last,j,v.cond);auto z=q;
            z.rem.reset(due[j]);
            z.hash^=salt[j];
            z.score+=arcWeight(q.last,j)+price[j];
            z.last=j;z.trace=int(bk.size());bk.push_back({q.trace,j});
            a1.push_back(z);
        }
        a0.swap(a1);r0.swap(r1);
    }
    // Pairwise marginal flow integrated over all compatible consecutive slots.
    // For the residual assignment, keep the tail as an uncommitted row and
    // terminal as an uncommitted column. Each edge fixes a row and a column.
    struct Arc {int x;float w;};
    struct Remain {
        alignas(64) float out[M],in[M];float value; Remain(){}
    };
    vector<Remain> r0,r1;
    Remain startFlow;
    alignas(64) float pairmass[M][M],pairT[M][M];
    vector<Arc> outflow[M],inflow[M];
    float elastic=1,mix=.3,slope=.5,adap=.0;
    float influence=.6,minimum=.004,eps=.015,logTab[10001];
    bool flowReady=false;
    float adjust[M][M],calibrate=0;
    double arcent=0,scalePoint=0;
    // Estimate the residual cost before truncating the trial list.
    void adjustRows(){
        double h=0,profit=0;
        for(int j=0;j<n;j++){
           float loss=0;
           for(auto a:inflow[j]){
              float p=a.w/startFlow.out[a.x];
              loss+=remaining(p);
              h-=p*logf(p);
              if(a.x!=n)profit+=a.w*edge(a.x,j).gain;
           }
           if(calibrate){
               for(int i=0;i<=n;i++)adjust[i][j]=loss*calibrate*tau;
               for(auto a:inflow[j]){
                  adjust[a.x][j]-=(remaining(a.w/startFlow.out[a.x])+remaining(a.w/startFlow.in[j]))*calibrate*tau;
               }
           }
        }
        arcent=h/n;scalePoint=profit/max(n-1,1);
    }
    timed::Flow *rankflow=nullptr;
    void projected(){
       auto& g=*rankflow;
       double v=g.H*.001;
       tau=v*g.tempo;
       for(int i=0;i<=n;i++){
           fill_n(pairmass[i],n+1,0);fill_n(pairT[i],n+1,0);
           outflow[i].clear();inflow[i].clear();
           startFlow.out[i]=startFlow.in[i]=eps;
       }
       if(!flowReady){
          for(int i=0;i<=10000;i++)logTab[i]=log(max(.0001,1.-i*.0001));
          flowReady=true;
       }
       for(int i=0;i<n;i++){
          price[i]=v*(-g.x[i]-(g.row[i]+g.col[i])/::routing::Scale);
          double rem=0;
          for(int t=hi[i];t>=lo[i];--t){
             int h=rev?n-1-t:t;
             rem+=g.P[h][i];
             late[t][i]=slope*tau*log(max(1e-7,min(1.,rem)));
             double local=rev?g.F[h][i]:(g.C[h][i]>1e-180?g.P[h][i]/g.C[h][i]:0);
             u[t][i]=tau*log(max(1e-40,local))-v*(rev?g.row[i]:g.col[i])/::routing::Scale;
          }
          late[n][i]=0;
       }
       auto put=[&](int i,int j,double w){if(rev)swap(i,j);pairmass[i][j]+=w;};
       for(int i:g.active[0])put(n,i,g.P[0][i]);
       for(int i:g.active[n-1])put(i,n,g.P[n-1][i]);
       for(int t=1;t<n;t++)for(const auto &e:g.pairs[t]){
          if(g.C[t][e.j]>1e-180)put(e.i,e.j,g.F[t-1][e.i]*e.w*g.P[t][e.j]/g.C[t][e.j]);
       }
       for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
           float w=pairmass[i][j];
           if(w<minimum){pairmass[i][j]=0;continue;}
           pairT[j][i]=w;outflow[i].push_back({j,w});inflow[j].push_back({i,w});
           startFlow.out[i]+=w;startFlow.in[j]+=w;
       }
       startFlow.value=0;
       r0.clear();r0.push_back(startFlow);
    }
    void prepareFlow(){
       if(rankflow){projected();return;}

       for(int i=0;i<=n;i++){
           fill_n(pairmass[i],n+1,0);fill_n(pairT[i],n+1,0);
           outflow[i].clear();inflow[i].clear();
           startFlow.out[i]=startFlow.in[i]=eps;
       }
       if(!flowReady){
          for(int i=0;i<=10000;i++)logTab[i]=log(max(.0001,1.-i*.0001));
          flowReady=true;
       }
       alignas(64) double tail[M],z[M],entry=0,exit=0;
       for(int i=0;i<n;i++){
          if(!lo[i])entry+=fo[0][i]*ba[0][i];
          if(hi[i]==n-1)exit+=fo[n-1][i];
       }
       for(int i=0;i<n;i++){
          if(!lo[i])pairmass[n][i]=fo[0][i]*ba[0][i]/entry;
          if(hi[i]==n-1)pairmass[i][n]=fo[n-1][i]/exit;
       }
       for(int t=0;t+1<n;t++){
           fill_n(tail,n,0.);
           for(int r=0;r<length[t+1];r++){
               int j=active[t+1][r];
               tail[j]=ba[t+1][j]*expt[t+1][j]*zPrice[j];
           }
           double norm=0;
           for(int r=0;r<length[t];r++){
              int i=active[t][r];if(fo[t][i]<1.e-16)continue;
              double x=0;
              for(int j=0;j<n;j++)x+=arcK[i][j]*tail[j];
              norm+=x*fo[t][i];
           }
           for(int e:stepArc[t])norm-=subtract(t,e);
           if(norm<1.e-150)continue;
           for(int e:stepArc[t]){
              auto a=hop[e];pairmass[a.i][a.j]-=float(subtract(t,e)/norm);
           }
           for(int r=0;r<length[t];r++){
              int i=active[t][r];if(fo[t][i]<1.e-16)continue;
              double f=fo[t][i]/norm;
              for(int j=0;j<n;j++)pairmass[i][j]+=float(f*arcK[i][j]*tail[j]);
           }
       }
       for(int i=0;i<=n;i++){
           for(int j=0;j<=n;j++){
               float w=pairmass[i][j];
               if(w<minimum){pairmass[i][j]=0;continue;}
               pairT[j][i]=w;outflow[i].push_back({j,w});inflow[j].push_back({i,w});
               startFlow.out[i]+=w;startFlow.in[j]+=w;
           }
       }
       startFlow.value=0;
       r0.clear();r0.push_back(startFlow);r1.clear();r0.reserve(beam+2);r1.reserve(beam+2);
    }
    inline float remaining(float x)const{
       return logTab[clamp(int(x*10000+.5f),0,10000)];
    }
    // Delete an assigned row and column in the Gibbs transport matrix.
    // For remaining submatrix M, out=b, in=c, m rows, partial normalizer
    // sum_i log b_i + sum_j log c_j + alpha (m - sum M)
    // + gamma/2 [sum_i(1-b_i)^2 + sum_j(1-c_j)^2].
    // The linear term restores duplicated missing mass. The separable
    // quadratic proxies the row/column covariance after dual scaling.
    // It is only a ranking heuristic. eps and normalized logs regularize
    // a row/column with no remaining retained edge.
    inline float rowCondition(int pos,int tail,const Mask &m)const{
       auto&v=r0[pos];
       float ans=v.value-remaining(1-v.out[tail]/startFlow.out[tail]);
       for(auto&e:outflow[tail])if(e.x==n||m.has(due[e.x]))ans+=remaining(e.w/v.in[e.x])+mix*e.w*(1-v.in[e.x]+.5*e.w);
       return ans;
    }
    inline float colCondition(int pos,int tail,int j,const Mask &m)const{
       auto&v=r0[pos];
       float ans=-remaining(1-(v.in[j]-pairmass[tail][j])/startFlow.in[j]);
       ans+=elastic*(v.out[tail]+v.in[j]-pairmass[tail][j]-1.f);
       for(auto&e:inflow[j])if(e.x!=n&&m.has(due[e.x]))ans+=remaining(e.w/v.out[e.x])+mix*e.w*(1-v.out[e.x]+.5*e.w);
       float a=1-v.out[tail],b=1-v.in[j]+pairmass[tail][j];
       return ans-.5f*mix*(a*a+b*b);
    }
    void copyFlow(int pos,int tail,int j,float value){
       auto&v=r0[pos];r1.emplace_back();
       auto&u=r1.back();u.value=value;
       for(int i=0;i<=n;i++){
           u.out[i]=v.out[i]-pairT[j][i];u.in[i]=v.in[i]-pairmass[tail][i];
       }
    }

    alignas(64) float votes[M][M]{},hist[M][M]{};
    double gain=.9,temperature=.55,saturation=.20,retention=.6,position=.0;
    int depth=6,epochs=0;
    // Aggregate earlier incomplete populations into soft time/edge potentials.
    void prior(){
       if(!epochs)return;
       for(int i=0;i<n;i++)for(int j=0;j<n;j++){
          float &v=rev?votes[j][i]:votes[i][j];
          if(v>0){
             arcValue[i][j]+=gain*tauBase*temperature*double(v)/(saturation+v);
             v*=retention;
          }
       }
       if(position){
          for(int i=0;i<n;i++){
             double avg=0;
             for(int j=0;j<n;j++)avg+=hist[i][j];
             if(avg<=0)continue;
             double sum=0;
             int delta=max(2,(hi[i]-lo[i])/10);
             for(int j=0;j<delta;j++)sum+=hist[i][j];
             for(int j=0;j<n;j++){
               if(j>=delta+1)sum-=hist[i][j-delta-1];
               if(j+delta<n)sum+=hist[i][j+delta];
               bias[rev?n-1-j:j][i]=exp(position*sum/avg);
             }
             for(int j=0;j<n;j++)hist[i][j]*=retention;
          }
       }
    }
    // Only unfinished fronts contribute. No complete route seeds a new pass.
    void learn(int t){
       if(t<=depth||t+1==n||a0.empty())return;
       float w=1.f/int(a0.size());
       for(const auto &x:a0){
          int at=x.trace;
          for(int s=0;s<depth;s++)at=bk[at].prev;
          int j=bk[at].j,i=bk[bk[at].prev].j;
          if(rev)votes[j][i]+=w;
          else votes[i][j]+=w;
          if(position)hist[j][rev?n-1-(t-depth):t-depth]+=w;
       }
    }

    int stage=0;I64 nearest=INF;double peak=0,peakCost=0;int validEnds=0;
    inline double pts(const Sol& s)const{
        return s.bill==INF?0:100.*exp(s.util())/max(1.,Q+100000.*(n-1));
    }
    bool finish(){
        nearest=INF;peak=peakCost=0;validEnds=0;
        Seq p(n);
        for(auto&r:a0){
            int z=r.trace;
            for(int i=n-1;i>=0;i--){
                p[rev?n-1-i:i]=bk[z].j;
                z=bk[z].prev;
            }
            auto d=eval(p);
            nearest=min(nearest,d.bill);
            if(d.bill<=capB)validEnds++;
            if(pts(d)>peak){peak=pts(d);peakCost=d.bill*invB;}
            if(d.beats(bestSol))keep(p);
        }
        return true;
    }
    // Each pass starts from the empty prefix and opens n consecutive slots.
    bool run(int width,int k,double stop){
        stage=0;
        for(int i=0;i<n;i++)due[bydue[i]]=i;
        beam=min(WMAX,width);kth=k;
        prepareFlow();adjustRows();Route origin{};origin.trace=-1;origin.last=n;for(int j=0;j<n;j++)origin.rem.set(j);
        a0.clear();a0.push_back(origin);a0.reserve(beam+2);a1.reserve(beam+2);
        bk.clear();bk.reserve(n*beam+1);pc.reserve(beam*kth+32);chosen.reserve(3*beam+4);
        for(int t=0;t<n;t++){
            if(sec()>stop)return false;
            makeLayer(t);
            pc.clear();
            for(int p=0;p<int(a0.size());p++)generate(t,p);
            if(pc.empty())return false;
            filter();extend();stage=t+1;if(gain||position)learn(t);
        }
        return finish();
    }
};
}

using namespace slots;

}

int main(int argc,char**argv){
 using namespace legacy::slots;
 const double deadline=argc>1?clamp(atof(argv[1]),.05,4.05):4.05;
 state=argc>2?strtoull(argv[2],nullptr,10):15076213;
 if(!state)state=4176523;
 limit=deadline;
 AstraTextReader read;
 if(!read.load()||!read.finish()||!flat)return 2;
 if(!legacy::globalpath::edf())return 3;
 namespace q=::routing;
 q::Q=Q;q::n=n;q::fixedBill=fixedBill;q::capB=capB;q::flat=flat;
 for(int i=0;i<n;i++){
    q::job[i]={job[i].tok,job[i].fee};
    q::Lo[i]=Lo[i];q::Hi[i]=Hi[i];q::pre[i]=pre[i];q::post[i]=post[i];q::preds[i]=preds[i];q::succs[i]=succs[i];
    for(int j=0;j<n;j++)q::arc[i][j]={arc[i][j].gain,arc[i][j].risk};
 }
 auto d=make_unique<Wave>();double previous=0,lastWidth=0;
 try{
   auto g=make_unique<timed::Flow>();g->build(ans,9,10);
   d->rankflow=g.get();
   for(double t:{.065,.036}){
     if(sec()>deadline*.50)break;
     g->fit(68,t,deadline*.54); ::routing::VD gradient;g->objective(g->x,gradient);
     for(int rev:{0,1}){
       if(sec()>deadline-.08)break;
       d->init(rev,g->H);
       d->eps=.012;d->minimum=.003;d->calibrate=.72;
       d->elastic=.86;d->mix=.5;d->influence=1.3;d->slope=.5;d->adap=0;
       int width=int(830.0*min(2.,pow(430./max(100,n),1.1)));
       double begin=sec();bool ok=d->run(width,14,deadline-.02);
       cerr<<"projected "<<rev<<" "<<ok<<" nstage "<<d->stage<<" elapsed "<<sec()-begin<<" pts "<<d->pts(bestSol)<<'\n';
     }
   }
   d->rankflow=nullptr;
 }catch(exception&e){cerr<<"projection skipped: "<<e.what()<<'\n';}
 return writeBest()?0:1;
}
