// Astra V11. The four independent experimental search branches, not a
// single contest submission. The other V10 programs are unchanged.
// Pick a branch for an instance in the corresponding class.
// g++ -std=c++17 -O3 -march=native -ffast-math -DASTRA_PART=1 Astra_V11.cpp -o flat
// g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 -ffp-contract=fast -DASTRA_PART=2 Astra_V11.cpp -o free
// g++ -std=c++17 -O3 -DFINAL_BUILD -DASTRA_PART=3 Astra_V11.cpp -o lattice
// g++ -std=c++17 -O3 -march=native -DASTRA_PART=4 Astra_V11.cpp -o tight
// ./flat auto 4.03 15076213 2.35 < instance.in > order.out
// Default is part 1. The benchmark accounts separately for a common
// instance classifier in its wall-time budget. See the research note.
#ifndef ASTRA_PART
#define ASTRA_PART 1
#endif
#if ASTRA_PART == 1
// Constructive flat-cost solver for precedence constraints and position windows.
// Standalone C++17. Input and exact validator derive from the project core.
// The forward/backward field and residual-flow layer specialize the project
// slots model. No input fingerprint, stored ordering, or local route editing.
#include <bits/stdc++.h>
using namespace std;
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
    void prepareFlow(){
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
int main(int argc,char**argv){
 double deadline=argc>2?clamp(atof(argv[2]),.01,4.12):4.12;
 state=argc>3?strtoull(argv[3],nullptr,10):4176523;
 if(!state)state=4176523;
 limit=deadline;
 AstraTextReader read;
 if(!read.load()||!read.finish()||!flat)return 2;
 if(!globalpath::edf())return 3;
 auto d=make_unique<Wave>();double previous=0,lastWidth=0;
 double heading=.47;
 for(int t=0;t<9;t++){
    double now=sec();if(now+.080>=deadline)break;
    int width=int(830.0*min(2.,pow(430./max(100,n),1.1)));
    if(t)width*=1.20;
    d->init(t%2,max(1.,Q+(89000.0+(t?(d->scalePoint-89000.)*d->adap:0))*(n-1)));
    d->eps=.012;d->minimum=.003;
    d->precedence=.72;
    d->speed=.44;d->ridge=.0001;d->startH=2;
    d->memory=12;d->freeze=5;d->correction=0;
    d->factor=.95;d->overlap=.80;d->priorWeight=.53;d->rounds=24;
    d->calibrate=.72;
    // Entropy of the preceding residual flow and mean occupancy error
    // determine the next pass temperature. Neither is a certificate.
    if(t){
        double ratio=clamp(exp(.18*(1.62-d->arcent)+min(.18,d->fit)*.50),.84,1.25);
        heading=clamp(heading*ratio,.39,.67);
    }
    double theta=heading*(t%3==0?1.:t%3==1?.91:1.08);
    d->gain=1.45;d->saturation=.26;d->depth=4;
    d->retention=.6;d->position=.45;d->epochs=t;d->temperature=theta;d->prior();
    // Spend additional work on immediate return walks only when the
    // previous occupancy residual was substantial.
    d->degree=t&&d->fit>1./sqrt(double(n))?144:0;d->cutoffArc=0;
    d->bp=1;d->damp=.4;d->back=.95;d->frac=.8;d->slack=.02;
    d->distinct=.33;d->weight1=.78;d->settle=0;
    d->elastic=.86;d->mix=.5;d->influence=1.3;d->slope=.5;d->adap=0;
    if(!d->solveField(theta,d->slope,22,deadline-.022))break;
    double prep=sec();if(prep+.050>=deadline)break;
    if(t&&previous>.0)width=max(72,min(width,int(lastWidth*(deadline-prep-.020)/previous*.78)));
    bool done=d->run(width,14,deadline-.020);
    previous=sec()-prep;lastWidth=width;
#ifdef TRACE
    fprintf(stderr,"phase %d prepare %.4f run %.4f width %d stage %d tau %.1f fit %.4f ent %.4f expg %.2f score %.8f\n",t,prep-now,previous,width,d->stage,d->tau,d->fit,d->arcent,d->scalePoint,d->pts(bestSol));
#endif
    if(!done)break;
 }
 return writeBest()?0:1;
}

#elif ASTRA_PART == 2
// Standalone full-window branch. Expects a single instance on standard input.
// Uses the project reader, the slot dual, and in-run weighted arc marginals.
// Every beam pass begins from an empty set. There is no warm path input.
#include <bits/stdc++.h>
using namespace std;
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
    int lo[M],hi[M],bydue[M],byratio[M];
    Load a[M];
    int feeRank[M];
    bool rev;
    U salt[M];
    double tbar,fbar;
    double mass[M],skew[M],slope[M],start[M],cumul[M],integ[M],unpriced[M],scale;
    I64 smith;
    float horizon;
    double D,tauBase;
    alignas(64) float pen[M][M],arcValue[M][M];
    alignas(64) double arcK[M][M],arcT[M][M],expt[M][M],fo[M][M],ba[M][M];
    alignas(64) float u[M][M],late[M][M];
    double price[M],zPrice[M],occ[M],minPen[M],maxGain[M],tau,eta;
    double expBill,expGain,fit;
    double cutoff;
    int length[M];
    int active[M][M];
    int validCount;
    // H'' is the Smith-sorted load slope. Extend linearly at the endpoints.
    double H(double t)const{
       if(t<=0)return 0;
       int q=upper_bound(start,start+n+1,t)-start-1;
       double dx=t-start[q];
       return integ[q]+dx*(cumul[q]+.5*dx*(q<n?slope[q]:0));
    }
    double loss(int j,double s)const{
        return max(0.,(H(s+mass[j])-H(s)-skew[j]*s-unpriced[j])*scale);
    }
    inline float charge(int j,float s)const {
        int a=int(s);
        return pen[a][j]+(s-a)*(pen[a+1][j]-pen[a][j]);
    }
    Link edge(int a,int b)const{return rev?arc[b][a]:arc[a][b];}
    void offer(Seq order){
        if(rev)reverse(order.begin(),order.end());
        keep(order);
    }
    void init(bool reverseFlag,double target=0){
        rev=reverseFlag;
        tbar=fbar=0; validCount=0;
        for(int i=0;i<n;i++){
            a[i]=job[i];if(rev)swap(a[i].tok,a[i].fee);
            lo[i]=rev?n-1-Hi[i]:Lo[i];hi[i]=rev?n-1-Lo[i]:Hi[i];
            tbar+=a[i].tok;fbar+=a[i].fee;
            bydue[i]=byratio[i]=i;
            salt[i]=U(rng())<<32 | rng();
        }
        sort(bydue,bydue+n,[&](int i,int j){return hi[i]<hi[j];});
        sort(byratio,byratio+n,[&](int i,int j){return flip(a[i],a[j])>0;});
        tbar=max(1.e-4,tbar/n);fbar=max(1.e-4,fbar/n);
        smith=fixedBill;
        start[0]=cumul[0]=integ[0]=0;
        I64 tok=0;
        for(int k=0;k<n;k++){
            int i=byratio[k];feeRank[i]=k;
            smith+=tok*a[i].fee;tok+=a[i].tok;
            mass[i]=.5*(a[i].tok/tbar+a[i].fee/fbar);
            skew[i]=.5*(a[i].tok/tbar-a[i].fee/fbar);
            slope[k]=skew[i]/mass[i];
            double v=mass[i];
            start[k+1]=start[k]+v;
            cumul[k+1]=cumul[k]+skew[i];
            integ[k+1]=integ[k]+v*(cumul[k]+.5*skew[i]);
            unpriced[i]=integ[k+1]-integ[k]-skew[i]*start[k];
        }
        horizon=start[n];
        double g=0;
        for(int i=0;i<n;i++){
            int hiG=0;
            for(int j=0;j<n;j++)if(i!=j)hiG=max(hiG,edge(i,j).gain);
            g+=hiG;
        }
        D=target>0?target:max(1.,Q+.92*g);
        scale=2*tbar*fbar*D*invB;
        for(int i=0;i<n;i++){
            minPen[i]=1.e100;
            for(int t=0;t<=n+1;t++)pen[t][i]=float(loss(i,t));
        }
        for(int t=0;t<n;t++){
            length[t]=0;
            for(int j=0;j<n;j++)if(lo[j]<=t&&t<=hi[j]){
                active[t][length[t]++]=j;
                minPen[j]=min(minPen[j],double(pen[t][j]));
            }
        }
        vector<double> gaps;
        for(int i=0;i<n;i++){
            vector<float> temp;
            for(int j=0;j<n;j++){
                Link e=edge(i,j);
                float w=float(e.gain-rho*D*e.risk);
                if(i==j||lo[i]+1>hi[j]||lo[j]>hi[i]+1)w=-1.e9;
                arcValue[i][j]=w;
                if(w>-1.e8){
                    int t=min(hi[i],max(lo[i],max(lo[j]-1,min(hi[j]-1,(feeRank[i]+feeRank[j])/2))));
                    temp.push_back(w-.25*(pen[t][i]+pen[t+1][j]-minPen[i]-minPen[j]));
                }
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
    // In a feasible interval matching over [t,n), removing an eligible job
    // assigned to t preserves feasibility iff it ends no later than the first
    // saturated deadline. Intervals strictly to the right are unaffected.
    inline int gate(const Mask&m,int t)const{
        int passed=0;
        for(int j=0;j<n;j++){
            int x=bydue[j];
            if(m.has(x)&&hi[x]==t+passed++)return hi[x];
        }
        return n-1;
    }
    void seed(){
        for(int scheme=0;scheme<5;scheme++){
            Mask m;for(int i=0;i<n;i++)m.set(i);
            Seq p; p.reserve(n);double s=0;
            for(int t=0;t<n;t++){
                int z=gate(m,t),pick=-1;
                double best=1.e100;
                for(int x=0;x<length[t];x++){
                    int j=active[t][x]; if(!m.has(j)||hi[j]>z)continue;
                    double merit=feeRank[j];
                    if(scheme==1)merit=(pen[t][j]-pen[t+1][j]);
                    if(scheme==2)merit=feeRank[j]-n*.1/(hi[j]+1-t);
                    if(scheme==3)merit=pen[t][j]-minPen[j]+.1*(feeRank[j]-t)-2*(pen[t+1][j]-pen[t][j]);
                    if(scheme==4)merit=feeRank[j]+.25*hi[j];
                    if(merit<best)best=merit,pick=j;
                }
                if(pick<0)return;
                m.reset(pick);p.push_back(pick);s+=mass[pick];
            }
            offer(move(p));
        }
    }
    // Gibbs chain on all n time slots. Repeats are temporarily allowed.
    alignas(64) float sk[M][M],st[M][M];
    double factor[M];
    alignas(64) float posterior[M][M]{};
    double normalization=0,memory=0,champ=0;
    void matrix(){
        double top=0;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)top=max(top,double(arcValue[i][j]));
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            double x=(arcValue[i][j]-top)/tau+memory*(rev?posterior[j][i]:posterior[i][j]);
            arcK[i][j]=arcT[j][i]=x<-180?0.:exp(x);
            sk[i][j]=st[j][i]=float(arcK[i][j]);
        }
        for(int t=0;t<n;t++){
            fill_n(expt[t],n,0.);
            for(int r=0;r<length[t];r++){
                int j=active[t][r];
                double z=-eta*(pen[t][j]-minPen[j])/tau;
                expt[t][j]=exp(max(-180.,z));
            }
        }
    }
    static inline void addScaled(double* __restrict__ a,const double* __restrict__ b,double v,int count){
        for(int i=0;i<count;i++)a[i]+=v*b[i];
    }
    static inline void scaled(float* __restrict__ a,const float* __restrict__ b,float v,int count){
        for(int i=0;i<count;i++)a[i]+=v*b[i];
    }
    bool fb(bool finish,double pressure){
        if(sec()>cutoff)return false;
        objective=-accumulate(price,price+n,0.)/tau;
        for(int i=0;i<n;i++)zPrice[i]=exp(clamp(price[i]/tau,-130.,130.));
        bool fp=tau>1800&&!finish;
        for(int i=0;i<n;i++)if(zPrice[i]>1e16)fp=false;
        alignas(64) float buf[M];
        for(int t=0;t<n;t++){
            auto f=fo[t];double z=0;
            if(t&&fp){
                fill_n(buf,n,0.f);
                for(int i=0;i<n;i++)if(fo[t-1][i]>1.e-18)scaled(buf,sk[i],float(fo[t-1][i]),n);
                for(int i=0;i<n;i++)f[i]=buf[i];
            }else if(t){
                fill_n(f,n,0.);
                for(int r=0;r<length[t-1];r++){
                    int i=active[t-1][r];
                    if(fo[t-1][i]>1.e-18)addScaled(f,arcK[i],fo[t-1][i],n);
                }
            }else fill_n(f,n,1.);
            for(int r=0;r<length[t];r++){
                int i=active[t][r];double x=f[i]*expt[t][i]*zPrice[i];
                f[i]=x;z=max(z,x);
            }
            if(z<1.e-250)return false;factor[t]=z;objective+=log(z);
            z=1./z;
            for(int r=0;r<length[t];r++)f[active[t][r]]*=z;
        }
        if(sec()>cutoff)return false;
        double finalMass=0;for(int h=0;h<length[n-1];h++)finalMass+=fo[n-1][active[n-1][h]];objective+=log(finalMass);fill_n(occ,n,0.);
        expBill=0;
        if(finish)fill_n(late[n],n,0.);
        alignas(64) double massleft[M]{};
        for(int t=n-1;t>=0;t--){
            auto b=ba[t];double z=0;
            if(t+1<n&&fp){
                fill_n(buf,n,0.f);
                for(int j=0;j<n;j++){
                    double q=ba[t+1][j]*expt[t+1][j]*zPrice[j];
                    if(q>1.e-18)scaled(buf,st[j],float(q),n);
                }
                for(int i=0;i<n;i++)b[i]=buf[i];
            }else if(t+1<n){
                fill_n(b,n,0.);
                for(int r=0;r<length[t+1];r++){
                    int j=active[t+1][r];
                    double q=ba[t+1][j]*expt[t+1][j]*zPrice[j];
                    if(q>1.e-18)addScaled(b,arcT[j],q,n);
                }
            }else fill_n(b,n,1.);
            double total=0;
            for(int r=0;r<length[t];r++){
                int i=active[t][r];z=max(z,b[i]);total+=fo[t][i]*b[i];
            }
            if(z<1.e-240||total<1.e-240)return false;
            z=1./z;
            if(finish)fill_n(u[t],n,-1.e20f);
            for(int r=0;r<length[t];r++){
                int i=active[t][r];
                double prob=fo[t][i]*b[i]/total;
                occ[i]+=prob;
                expBill+=prob*pen[t][i];
                b[i]*=z;
                if(finish){
                    u[t][i]=price[i]+eta*minPen[i]+tau*log(max(b[i],1.e-66));
                    massleft[i]+=prob;
                }
            }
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
    alignas(64) double overlap[M][M];double normalize=1.;
    // Balance one-edge occupancy projected over overlapping positions.
    // A balanced static orientation supplies both endpoint prices for the
    // dual of the whole path. This remains a guiding relaxation.
    void pairPrior(){
        if(!normalize||n<3)return;
        for(int i=0;i<n;i++)fill_n(overlap[i],n,0.);
        for(int t=0;t+1<n;t++){
            for(int r=0;r<length[t];r++){
                int j=active[t][r];double a=expt[t][j];
                if(a>1.e-15)addScaled(overlap[j],expt[t+1],a,n);
            }
        }
        double row[M]{},col[M]{},tot[M],logn=log(double(n));
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            double z=exp((price[i]+price[j])/tau);
            overlap[i][j]*=arcK[i][j]*z;
        }
        // Dummy endpoints account for the possibly very different quality
        // of beginning/ending a task instead of connecting it to another.
        for(int i=0;i<n;i++){
            double z=exp(price[i]/tau);
            overlap[i][n]=expt[n-1][i]*z;
            overlap[n][i]=expt[0][i]*z;
        }
        overlap[n][n]=0;
        for(int r=0;r<14;r++){
           fill_n(tot,n+1,0.);
           for(int i=0;i<=n;i++){
               auto f=overlap[i];double s=0;
               for(int j=0;j<=n;j++)s+=f[j];
               s=1./max(1.e-130,s);row[i]+=log(s);
               for(int j=0;j<=n;j++)tot[j]+=f[j]*=s;
           }
           for(int j=0;j<=n;j++){tot[j]=1./max(1.e-130,tot[j]);col[j]+=log(tot[j]);}
           for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)overlap[i][j]*=tot[j];
        }
        for(int i=0;i<n;i++)price[i]+=normalize*tau*(row[i]+col[i]);
        double mean=accumulate(price,price+n,0.)/n;
        for(int i=0;i<n;i++)price[i]=clamp(price[i]-mean,-110*tau,110*tau);
    }
    // Convex dual: log Z(y)-sum y. The derivatives are job occupancies minus
    // one. A diagonal secant preconditioner accelerates rare assignments.
    double previousPrice[M]{},priorTau=0;
    double objective=0;
    bool solveField(double beta,double temp,double q,int iterations,double last){
        eta=beta;tau=tauBase*temp;cutoff=last;
        matrix();
        for(int i=0;i<n;i++){
            double z=0;for(int t=lo[i];t<=hi[i];t++)z+=expt[t][i];
            price[i]=-tau*log(max(1.e-12,z));
        }
        if(memory>0&&priorTau>0){
            double a=clamp(1.0-abs(log(priorTau/tau))*.5,.60,.995);
            if(a<.92)pairPrior();else a=1.;
            for(int i=0;i<n;i++)price[i]+=a*(previousPrice[i]-price[i]);
        }else pairPrior();
        constexpr int K=7;
        struct Pair {double s[M],y[M],r,alpha;};
        Pair h[K];int hist=0;
        double prevObj=1.e50,best=1.e60,chosen[M]{},lastX[M]{},lastG[M]{},step[M]{};
        double dot=0,gn=0,diag[M],x[M],g[M],direction[M],length=1.;
        auto inner=[](const double*a,const double*b){
            double v=0;for(int i=0;i<n;i++)v+=a[i]*b[i];return v;
        };
        for(int k=0;k<iterations;k++){
            if(!fb(false,q))return false;
            if(objective<best){best=objective;copy(price,price+n,chosen);}
            for(int i=0;i<n;i++){
                x[i]=price[i]/tau;g[i]=occ[i]-1.;
                double v=max(1.e-16,occ[i]);
                diag[i]=fabs(g[i])<.001?1.:clamp(log(v)/g[i],.005,24.);
            }
            if(k&&objective>prevObj+1.e-4*length*dot+1.e-7){
                length*=clamp(-.5*dot*length/max(1.e-14,objective-prevObj-length*dot),.08,.50);
                for(int i=0;i<n;i++)price[i]=(lastX[i]+length*step[i])*tau;
                continue;
            }
            if(k){
                auto&z=h[hist%K];double a=0;
                for(int i=0;i<n;i++){
                    z.s[i]=x[i]-lastX[i];z.y[i]=g[i]-lastG[i];a+=z.s[i]*z.y[i];
                }
                if(a>1.e-12){z.r=1./a;hist++;}else hist=0;
            }
            if(fit<.0002)break;
            int low=max(0,hist-K);
            copy(g,g+n,direction);
            for(int l=hist-1;l>=low;l--){
                auto&o=h[l%K];o.alpha=inner(o.s,direction)*o.r;
                for(int i=0;i<n;i++)direction[i]-=o.alpha*o.y[i];
            }
            double scale=.5;
            if(hist){
                auto&o=h[(hist-1)%K];double z=0;
                for(int i=0;i<n;i++)z+=diag[i]*o.y[i]*o.y[i];
                scale=clamp(1./(z*o.r),.10,1.35);
            }
            for(int i=0;i<n;i++)direction[i]*=diag[i]*scale;
            for(int l=low;l<hist;l++){
                auto&o=h[l%K];double s=o.alpha-inner(o.y,direction)*o.r;
                for(int i=0;i<n;i++)direction[i]+=s*o.s[i];
            }
            double mean=accumulate(direction,direction+n,0.)/n;
            for(int i=0;i<n;i++){
                lastX[i]=x[i];lastG[i]=g[i];
                step[i]=clamp(x[i]+mean-direction[i],-115.,115.)-x[i];
                price[i]=(x[i]+step[i])*tau;
            }
            dot=inner(g,step);prevObj=objective;length=1.;
        }
        copy(chosen,chosen+n,price);
        if(!fb(true,q))return false;
        double mean=accumulate(price,price+n,0.)/n;
        if(fit<.3){
           for(int i=0;i<n;i++)previousPrice[i]=price[i]-mean;
           priorTau=tau;
        }
        return true;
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
        float s;
        double score;
    };
    struct Step {
        int prev,j;
    };
    struct Proposal {
        int parent,j;
        float rank,cond,raw;
        bool operator<(const Proposal&o)const{return rank>o.rank;}
    };
    struct Pick {
        int j;float factor;
        bool operator<(const Pick&o)const{return factor>o.factor;}
    };
    struct Row {
        int tag,sz;
        Pick opt[M];
    };
    Row row[M]{};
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
    float jitter=0;
    float pressure(const Mask &m)const{
        auto p=(const unsigned char*)m.x;
        float z=0;
        for(int x=0;x<(n+7)/8;x++)z+=penalty[x][p[x]];
        return z;
    }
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
            target[i]=u[t][i]-future[i]-eta*pen[t][i];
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
        int limit=kth;
        float lower=-1.e37f;
        if(d.tag&&d.sz>=limit&&i!=n){
            lower=1.e37f;
            for(int z=0;z<limit;z++){
                int j=d.opt[z].j;
                lower=min(lower,arcValue[i][j]+target[j]);
            }
        }
        d.tag=serial;
        int keep=0;
        alignas(64) float value[M];
        if(i==n)copy_n(target,n,value);
        else for(int j=0;j<n;j++)value[j]=arcValue[i][j]+target[j];
        for(int j=0;j<n;j++)if(value[j]>=lower)d.opt[keep++]={j,value[j]};
        d.sz=min(limit,keep);
        if(d.sz<keep)nth_element(d.opt,d.opt+d.sz,d.opt+keep);
    }
    inline void generate(int t,int l){
        auto& x=a0[l];
        int h=n-1;
        float score=x.score+pressure(x.rem);
        auto& d=row[x.last];if(d.tag!=serial)beginRow(x.last,t);
        int z=pc.size();float v0=rowCondition(l,x.last,x.rem); 
        auto push=[&](Pick o){
            int j=o.j;if(hi[j]>h||!x.rem.has(due[j]))return;
            float cost=score+o.factor+eta*(pen[t][j]-charge(j,x.s));
            if(prediction&&t+1<n)cost+=continuation(x.rem,j);
            if(jitter)cost+=jitter*(roll()-.5);
            cheapPush(l,x.last,j,cost,v0);
        };
        for(int i=0;i<d.sz;i++)push(d.opt[i]);
        if(int(pc.size())==z&&d.sz<length[t]){
            Pick q={-1,-1.e38f};
            for(int k=0;k<(n+63)/64;k++){
                U w=x.rem.x[k];
                while(w){
                    int j=bydue[k*64+pop(w)];
                    float v=arcWeight(x.last,j)+target[j];
                    if(v>q.factor)q={j,v};
                }
            }
            if(q.j>=0)push(q);
        }
    }
    float maxrow[M],rounding[M];
    vector<float> sortedValues;
    inline void cheapPush(int l,int x,int j,float cost,float rowPart){
        float rest=r0[l].in[j]-pairmass[x][j];
        float potential=rowPart-remaining(1-rest/startFlow.in[j]);
        // For remaining rows z, log(1-P_zj/v_z) <= -P_zj/maxrow[j].
        // The grid-rounded logarithms and float subtractions need slack.
        float bound=potential-max(0.f,rest-eps)/maxrow[j]+rounding[j];
        pc.push_back({l,j,cost+float(tau)*influence*bound,rowPart,cost});
    }
    void filter(){
        ++tuid;chosen.clear();
        int offset=0,total=pc.size();
        while(offset<total){
            int part=min(total,offset+beam+(beam>>1));
            if(part<total)nth_element(pc.begin()+offset,pc.begin()+part,pc.end());
            for(int r=offset;r<part;r++){
                auto ins=pc[r];
                auto&parent=a0[ins.parent];
                ins.cond+=colCondition(ins.parent,parent.last,ins.j,parent.rem);
                ins.rank=ins.raw+float(tau)*influence*ins.cond;
                U h=parent.hash^(salt[ins.j]*0xD1342543DE82EF95ULL);
                unsigned v=unsigned(h>>48);
                while(label[v]==tuid&&key[v]!=h)v=(v+1)&(HSIZE-1);
                if(label[v]!=tuid){
                    label[v]=tuid;key[v]=h;index[v]=int(chosen.size());
                    chosen.push_back(ins);
                }else if(ins.rank>chosen[index[v]].rank)chosen[index[v]]=ins;
            }
            if(part==total)break;
            if(int(chosen.size())>=beam){
                sortedValues.clear();for(auto&t:chosen)sortedValues.push_back(t.rank);
                nth_element(sortedValues.begin(),sortedValues.begin()+beam-1,sortedValues.end(),greater<float>());
                if(sortedValues[beam-1]>pc[part].rank+1.f)break;
            }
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
            z.score+=arcWeight(q.last,j)+price[j]+eta*minPen[j]-eta*charge(j,q.s);
            z.s+=mass[j];z.last=j;z.trace=int(bk.size());bk.push_back({q.trace,j});
            a1.push_back(z);
        }
        a0.swap(a1);r0.swap(r1);
    }
    // Pairwise marginal flow integrated over all compatible consecutive slots.
    // For the residual assignment, keep the tail as an uncommitted row and
    // terminal as an uncommitted column. Each edge fixes a row and a column.
    // Entropic projection of the integrated time flow on assignment marginals.
    // tau_pair / tau_slot = 1/cooling. The two temperatures address different
    // constraints: exposure at a position versus a committed adjacency.
    double cooling=1.;int sweeps=0;
    void rebalance(){
       if(cooling==1.&&!sweeps)return;
       if(cooling!=1.)for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
          auto &p=pairmass[i][j];p=p<1.e-13?0.f:powf(p,float(cooling));
       }
       alignas(64) float sum[M];
       for(int t=0;t<sweeps;t++){
          fill_n(sum,n+1,0.f);
          for(int i=0;i<=n;i++){
             float z=0;
             for(int j=0;j<=n;j++)z+=pairmass[i][j];
             float iz=1.f/max(z,1.e-20f);
             for(int j=0;j<=n;j++){
                float w=pairmass[i][j]*iz;pairmass[i][j]=w;sum[j]+=w;
             }
          }
          for(int j=0;j<=n;j++)sum[j]=1.f/max(1.e-20f,sum[j]);
          for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)pairmass[i][j]*=sum[j];
       }
    }
    struct Arc {int x;float w;};
    struct Remain {
        alignas(64) float out[M],in[M];float value;
    };
    vector<Remain> r0,r1;
    Remain startFlow;
    alignas(64) float pairmass[M][M],pairT[M][M];
    vector<Arc> outflow[M],inflow[M];
    float influence=.6,minimum=.004,eps=.015,logTab[10001];
    bool flowReady=false;
    // Two sets of exclusion messages on the complete assignment.
    // Bipartite edge i->j cannot serve two different in/out ports.
    alignas(64) float hleft[M][M], hright[M][M], edgeprior[M][M];
    static constexpr float bethePower=.53, useEvidence=-.16, globalImpulse=.2, hot=1.49;
    static constexpr int iters=14;int steps=0;
    void cavity(){
        ++steps;
        if(steps<3||!iters)return;
        const float damp=.37f,b=bethePower;
        const int m=n+1;
        for(int i=0;i<m;i++)for(int j=0;j<m;j++){
            hleft[i][j]=hright[i][j]=1.f;
            edgeprior[i][j]=pairmass[i][j];
        }
        for(int z=0;z<iters;z++){
            alignas(64) float sums[M]{};
            for(int i=0;i<m;i++){
                float row=0;
                for(int j=0;j<m;j++)row+=edgeprior[i][j]*hright[i][j];
                for(int j=0;j<m;j++){
                    float e=edgeprior[i][j];
                    float v=1.f/max(1.e-9f,row-b*e*hright[i][j]);
                    hleft[i][j]=v+damp*(hleft[i][j]-v);
                    sums[j]+=e*hleft[i][j];
                }
            }
            for(int i=0;i<m;i++)for(int j=0;j<m;j++){
                float e=edgeprior[i][j];
                float u=1.f/max(1.e-9f,sums[j]-b*e*hleft[i][j]);
                hright[i][j]=u+damp*(hright[i][j]-u);
            }
        }
        for(int i=0;i<m;i++)for(int j=0;j<m;j++){
            float odds=edgeprior[i][j]*hleft[i][j]*hright[i][j];
            pairmass[i][j]=odds/(1+b*odds);
        }
    }
    void bridge(){
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            if(memory>0&&useEvidence){
                float w=memory*(rev?posterior[j][i]:posterior[i][j]);
                arcValue[i][j]+=useEvidence*tau*w;
            }
        }
        if(steps<3||globalImpulse==0)return;
        // The cavity odds obtained above have a per-row and per-column gauge.
        // For complete routes gauge terms cancel. Learn the nongauge remainder.
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            double x=pairmass[i][j],p=edgeprior[i][j];
            if(x>0&&p>0)arcValue[i][j]+=globalImpulse*tau*log(clamp(x/p,.025,12.));
        }
    }

    void prepareFlow(){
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
           for(int i=0;i<n;i++)norm+=fo[t+1][i]*ba[t+1][i];
           norm*=factor[t+1];
           if(norm<1.e-150)continue;
           for(int r=0;r<length[t];r++){
              int i=active[t][r];if(fo[t][i]<1.e-11)continue;
              double f=fo[t][i]/norm;
              for(int j=0;j<n;j++)pairmass[i][j]+=float(f*arcK[i][j]*tail[j]);
           }
       }
       rebalance();if(n>=250){cavity();bridge();}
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
    inline float rowCondition(int pos,int tail,const Mask &m)const{
       auto&v=r0[pos];
       float ans=v.value-remaining(1-v.out[tail]/startFlow.out[tail]);
       for(auto&e:outflow[tail])if(e.x==n||m.has(due[e.x]))ans+=remaining(e.w/v.in[e.x]);
       return ans;
    }
    inline float colCondition(int pos,int tail,int j,const Mask &m)const{
       auto&v=r0[pos];
       float ans=-remaining(1-(v.in[j]-pairmass[tail][j])/startFlow.in[j]);
       for(auto&e:inflow[j])if(e.x!=n&&m.has(due[e.x]))ans+=remaining(e.w/v.out[e.x]);
       return ans;
    }
    void copyFlow(int pos,int tail,int j,float value){
       auto&v=r0[pos];r1.emplace_back();
       auto&u=r1.back();u.value=value;
       for(int i=0;i<=n;i++){
           u.out[i]=v.out[i]-pairT[j][i];u.in[i]=v.in[i]-pairmass[tail][i];
       }
    }
    // Fixed point for the tangent log coefficient on high reward/risk
    // covariance inputs. Separately priced waves always start from time zero.
    double tangent=0,sensitivity=1,Dlo=0,Dhi=0,previousD=0,previousF=0;
    bool calibrate(){
        double x=0,y=0,x2=0,xy=0,z=0;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
            auto l=edge(i,j);
            x+=l.gain;y+=l.risk;
            x2+=double(l.gain)*l.gain;xy+=double(l.gain)*l.risk;++z;
        }
        if(z<=0||(xy-x*y/z)*rho*D<.38*max(1.,x2-x*x/z))return false;
        Dlo=Q;Dhi=Q+(n-1)*100000.;
        double L=Dlo,H=Dhi;
        const double theta=max(600.,.77*tauBase);
        double grade[M];
        for(int it=0;it<12;it++){
            double d=.5*(L+H);
            double g=0,cov=0;
            for(int i=0;i<n;i++){
                double best=-1.e10;
                for(int j=0;j<n;j++){
                    auto e=edge(i,j);double w=e.gain-rho*d*e.risk;
                    int t=max(lo[i],min(hi[i],max(lo[j]-1,min(hi[j]-1,(feeRank[i]+feeRank[j])/2))));
                    if(i==j||lo[i]+1>hi[j]||lo[j]>hi[i]+1)w=-1.e10;
                    else w-=.31*(pen[t][i]+pen[t+1][j]-minPen[i]-minPen[j])*d/D;
                    grade[j]=w;best=max(best,w);
                }
                if(best<-1.e9)continue;
                double z=0,u=0,v=0,uv=0;
                for(int j=0;j<n;j++){
                    if(grade[j]<best-17*theta)continue;
                    double f=exp((grade[j]-best)/theta);
                    auto e=edge(i,j);z+=f;u+=f*e.gain;v+=f*e.risk;uv+=f*e.gain*e.risk;
                }
                g+=u/z;cov+=uv/z-u/z*v/z;
            }
            if(Q+g*(n-1)/n>d)L=d;else H=d;
            sensitivity=1+max(0.,rho*cov/theta);
        }
        tangent=.5*(L+H);
        return true;
    }
    void observed(double realized){
        if(!tangent||!realized)return;
        double f=realized-D;
        if(previousD&&fabs(D-previousD)>1.e4){
            double slope=-(f-previousF)/(D-previousD);
            if(slope>.5&&slope<100.)sensitivity=.7*slope+.3*sensitivity;
        }
        if(f<0)Dhi=D;else Dlo=D;
        previousD=D;previousF=f;
        tangent=clamp(D+.93*f/max(1.,sensitivity),Dlo+.025*(Dhi-Dlo),Dhi-.025*(Dhi-Dlo));
        tangent=clamp(tangent,min(D,realized),max(D,realized));
    }
    struct Conditional {
       int id[4];
       float loss[16];
    };
    Conditional cond[M];
    float prediction=.75;
    void nextFields(int t){
        if(t+1==n)return;
        alignas(64) double arrival[M]{};
        for(int r=0;r<length[t+1];r++){
           int k=active[t+1][r];arrival[k]=ba[t+1][k]*expt[t+1][k]*zPrice[k];
        }
        for(int k=0;k<length[t];k++){
           int j=active[t][k];
           auto&c=cond[j];
           int ids[4]{};double best[4]{},sum=0;
           for(auto e:outflow[j]){
              int y=e.x;if(y==n)continue;
              double q=arcK[j][y]*arrival[y];sum+=q;
              if(q<=best[3])continue;
              int i=3;
              while(i&&q>best[i-1])best[i]=best[i-1],ids[i]=ids[i-1],--i;
              best[i]=q;ids[i]=due[y];
           }
           for(int i=0;i<4;i++)c.id[i]=ids[i];
           double a[16]{};c.loss[0]=0;
           for(int i=1;i<16;i++){
              a[i]=best[__builtin_ctz(i)]+a[i&(i-1)];
              c.loss[i]=float(prediction*tau*remaining(a[i]/(.04*sum+sum+1.e-60)));
           }
        }
    }
    float continuation(const Mask&m,int j)const{
        auto&c=cond[j];
        int h=int(m.has(c.id[0]))+2*int(m.has(c.id[1]))+4*int(m.has(c.id[2]))+8*int(m.has(c.id[3]));
        return c.loss[h^15];
    }
    double realized=0;int stage=0;I64 nearest=INF;double peak=0,peakCost=0;int validEnds=0;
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
            if(pts(d)>peak){peak=pts(d);realized=Q+d.arcs.gain;peakCost=d.bill*invB;}
            if(d.beats(bestSol))keep(p);
        }
        if(validEnds>0){
            double count=0;
            if(peak>champ){
                double w=exp(max(-4.,(champ-peak)*n/24.));
                for(int i=0;i<n;i++)for(int j=0;j<n;j++)posterior[i][j]*=w;
                normalization*=w;champ=peak;
            }
            double admission=exp(max(-4.,(peak-champ)*n/24.));
            for(auto&r:a0){
                int z=r.trace;
                for(int i=n-1;i>=0;i--){p[rev?n-1-i:i]=bk[z].j;z=bk[z].prev;}
                auto d=eval(p);
                if(d.bill>capB)continue;
                double w=exp(max(-40.,(pts(d)-peak)*n/100.));
                count+=w;
            }
            for(auto&r:a0){
                int z=r.trace;
                for(int i=n-1;i>=0;i--){p[rev?n-1-i:i]=bk[z].j;z=bk[z].prev;}
                auto d=eval(p);
                if(d.bill>capB)continue;
                double w=exp(max(-40.,(pts(d)-peak)*n/100.))/count;
                for(int i=1;i<n;i++)posterior[p[i-1]][p[i]]+=w*admission;
            }
            normalization+=admission;
        }
        return true;
    }
    bool run(int width,int k,double stop,double mix=0.){
        stage=0;
        for(int i=0;i<n;i++)due[bydue[i]]=i;
        beam=min(WMAX,width);kth=k;jitter=mix*tau;
        prepareFlow();
        for(int i=0;i<=n;i++){
            maxrow[i]=eps;
            for(auto z:inflow[i])maxrow[i]=max(maxrow[i],startFlow.out[z.x]);
            rounding[i]=.002f+.00006f*inflow[i].size();
        }
        Route origin{};origin.trace=-1;origin.last=n;for(int j=0;j<n;j++)origin.rem.set(j);
        a0.clear();a0.push_back(origin);a0.reserve(beam+2);a1.reserve(beam+2);
        bk.clear();bk.reserve(n*beam+1);pc.reserve(beam*kth+32);chosen.reserve(3*beam+4);
        for(int t=0;t<n;t++){
            if(sec()>stop)return false;
            makeLayer(t);if(prediction)nextFields(t);
            pc.clear();
            for(int p=0;p<int(a0.size());p++)generate(t,p);
            if(pc.empty())return false;
            filter();extend();stage=t+1;
        }
        return finish();
    }
};
}
using namespace slots;
int main(int argc,char**argv){
 if(argc>1&&string(argv[1])!="auto")return 2;
 double deadline=argc>2?atof(argv[2]):4.12;deadline-=.061;state=argc>3?strtoull(argv[3],nullptr,10):4176523;
 if(!state)state=4176523;
 limit=deadline;
 AstraTextReader read;
 if(!read.load()||!read.finish()||!freeRun)return 2;
 auto m=make_unique<Wave>();
 m->init(false);m->seed();if(n==1)return writeBest()?0:1;if(m->calibrate())m->init(false,m->tangent);
 double eta=1.;
 int successes=0;
 double cycle=0,prev=0,lastWidth=0;

#ifdef TRACE
   fprintf(stderr,"start %.5f pts %.6f smith %.6f bill %.6f tau %.2f\n",sec(),m->pts(bestSol),m->smith*invB,bestSol.bill*invB,m->tauBase);
#endif
 for(int trial=0;trial<40&&sec()<deadline-.040;trial++){
   double s=sec();
   if(trial){
      if(cycle*.44>deadline-s-.030)break;
      m->init(trial%2,m->tangent);
   }
   double theta=trial%3==0?1.:trial%3==1?.8:1.3;

   int width=trial<2?430:min(900,300+30*trial),k=trial<2?16:13,iterations=trial<2?13:7;
   theta*=.74;if(trial>=2)theta=.49+.25*roll();
   m->memory=trial>=2?(trial%5==0?.42:1.18)/max(1.,m->normalization):0;
   double pressure=.65;
   m->influence=.58;m->minimum=.003;m->eps=.01;m->prediction=.62;
   m->cooling=trial<2||n<250?1.6:m->hot;m->sweeps=6;m->normalize=1.;
   if(sec()>deadline-.075&&n>=300)break;
   if(!m->solveField(eta,theta,pressure,iterations,deadline-.022))break;
   double a=sec();
   if(trial&&prev>.0){
      int suggested=int(lastWidth*min(2.5,(deadline-a-.032)/prev*.72));
      width=max(70,min(width,suggested));
   }
   if(sec()>deadline-.060&&n>=300)break;
   bool ok=m->run(width,k,deadline-.020);

#ifdef TRACE
   fprintf(stderr,"p%d w%d t%.4f seq%d start%.3f prep%.3f wave%.3f tau%.0f fit%.3f eta%.2f est%.6f feas%d peak%.6f b%.5f min%.5f best%.7f\n",trial,width,sec(),m->stage,s,a-s,sec()-a,m->tau,m->fit,eta,m->smith*invB+m->expBill/m->D,m->validEnds,m->peak,m->peakCost,m->nearest*invB,m->pts(bestSol));
#endif
   if(!ok)break;

#ifdef TRACE
   fprintf(stderr,"coeff %.4f actual %.4f slope %.4f\n",m->D,m->realized,m->sensitivity);
#endif
   if(m->Dhi>0)m->observed(m->realized);
   else if(m->realized>0)m->tangent=m->D+.8*(m->realized-m->D);
   prev=sec()-a;cycle=sec()-s;lastWidth=width;
   double overflow=(m->peakCost-m->smith*invB)/max(1.e-7,1.-m->smith*invB);
   double factor=pow(max(.1,overflow*1.08),1.18);
   if(m->validEnds)++successes;
   if(!successes)factor=max(1.45,factor);
   eta=clamp(eta*factor,1.,90.);
 }
 return writeBest()?0:1;
}

#elif ASTRA_PART == 3
// Standalone multi-chain experimental solver. Reads one original instance from stdin.
// Build with g++ -O3 -std=c++17 AstraLattice.cpp -o lattice
// Command: ./lattice auto 4.03 5723951 2.35 < original.in
#ifndef FINAL_BUILD
#define FINAL_BUILD 1
#endif
// Section solver.cpp
// Section input.hpp
// Shared parser, original score and output validator from our V7 framework.
#include <bits/stdc++.h>
using namespace std;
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
 // Require the original problem and EOF.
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

#if defined(__x86_64__) && defined(__GNUC__)
#include <immintrin.h>
#endif
namespace routing {
namespace transport {
// Section domain.hpp
// All indices are zero-based.  The final task number n denotes a dummy.
constexpr int K=16, R=122, N=Max, D=N+K, CAP=22400;
constexpr float Bad=-1.e12f, Forbidden=1.e6f;
struct Options{
   int passes=5, iters=4, reverse=0, width=0, trace=0, rounds=5, lag=9, sample=26;
   float price=.73f, thermal=.48f, edgeT=.58f, proj=.50f, ent=.15f, fit=.54f;
   float alpha=.51f, beta=.22f, pair=.25f, gamma=.70f, center=.48f;
   float look=.56f, open=.16f, gate=1.f, first=.012f, delay=.013f;
   float contact=.13f,tether=.08f, chronology=.25f, protect=.075f;
   float floorT=.64f, weight=.0f, hist=.06f, ridge=.11f, curvature=.03f;
   float freeEnd=.26f, meet=.0f, expected=65000.f;
   float transport=.28f,range=.13f;
   int clusters=0;
   int tangent=5;float adapt=.5f,trigger=.05f;float torque=.042f;int sticky=52;float surge=5000.f;
   int refresh=2;float force=.046f,fall=.48f,capgap=3.2f;
   int retain=60,keep=0,spread=6,squares=1,diag=0,dual=1;
   float aperture=18.f, firstTime=.44f;
   float metric=.065f,amplitude=.20f,persistence=.945f;
   float assignment=0,symmetric=.50f,sink=.55f;
   int balance=6;
   int useArc=1, strength=0, vectorized=1;
};
struct Cut{
   uint8_t p[K]{};
   bool operator==(const Cut& r)const{return memcmp(p,r.p,K)==0;}
   unsigned hash()const{
      uint64_t a,b;memcpy(&a,p,8);memcpy(&b,p+8,8);
      uint64_t h=(a*0x9403bbedce74d479ULL)^(b*0x8ebc6af09c88c6e3ULL);
      return unsigned(((h^(h>>33))*0x9e3779b97f4a7c15ULL)>>32);
   }
};
struct Cover{
   int m=0,l[K]{},axis[N]{},at[K][R]{},idx[N]{};
   bool build(){
      int prev[N],next[N],mark[N]{};
      fill_n(prev,n,-1);fill_n(next,n,-1);
      auto augment=[&](auto&& self,int x,int t)->bool{
         if(mark[x]==t)return false;
         mark[x]=t;
         for(int y:post[x])if(prev[y]==-1){prev[y]=x;return true;}
         for(int y:post[x])if(self(self,prev[y],t)){prev[y]=x;return true;}
         return false;
      };
      for(int k=0;k<n;k++)augment(augment,topo[k],k+1);
      for(int x=0;x<n;x++)if(prev[x]>=0)next[prev[x]]=x;
      for(int h:topo)if(prev[h]<0){
         if(m==K)return false;
         for(int x=h;x>=0;x=next[x]){
            if(l[m]>=R-1)return false;
            axis[x]=m;idx[x]=l[m];at[m][l[m]++]=x;
         }
         at[m][l[m]]=n;++m;
      }
      return m>=2;
   }
   Cut flip(Cut q)const{
      for(int j=0;j<m;j++)q.p[j]=l[j]-q.p[j];
      return q;
   }
};
struct Oriented{
   const Cover *cover;
   int m,l[K]{},at[K][R]{},rank[N]{},axis[N]{},after[N]{},low[N]{},high[N]{};
   vector<int> need[N];
   bool reverse;
   I64 out[N]{},in[N]{},pending[N]{};
   void setup(const Cover &c,bool r){
      cover=&c;m=c.m;reverse=r;
      for(int x=0;x<n;x++){
         axis[x]=c.axis[x];
         low[x]=r?n-1-Hi[x]:Lo[x];
         high[x]=r?n-1-Lo[x]:Hi[x];
         out[x]=r?job[x].fee:job[x].tok;
         in[x]=r?job[x].tok:job[x].fee;
         for(int u:r?post[x]:pre[x])if(c.axis[u]!=c.axis[x])need[x].push_back(u);
      }
      for(int a=0;a<m;a++){
         l[a]=c.l[a];at[a][l[a]]=n;
         for(int j=l[a]-1;j>=0;j--){
            int x=at[a][j]=c.at[a][r?l[a]-1-j:j];
            rank[x]=j;after[x]=at[a][j+1];pending[x]=in[x]+pending[after[x]];
         }
      }
   }
   bool prior(int x,int y)const{return low[x]<high[y]&&!(reverse?succs[x]:preds[x])[y];}
   bool contact(int x,int y)const{return x!=y&&prior(x,y)&&low[y]<=high[x]+1
      &&(axis[x]!=axis[y]||after[x]==y);}
   bool allowed(const Cut& q,int x,int k)const{
      if(low[x]>k||high[x]<k)return false;
      for(int y:need[x])if(q.p[axis[y]]<=rank[y])return false;
      return true;
   }
   int id(int a,int i)const{return i<l[a]?at[a][i]:n+a;}
};
struct Schedule {
   float debit[N][N]{},base[N]{},gain[N][N]{},linear=0;
   struct Shift{float delta,add;};
   Shift step[N][N]{};
   float next[N][N]{};
   void compile(const Oriented& g){
      for(int x=0;x<n;x++){
         int z=g.after[x];
         for(int y=0;y<=n;y++){
            float d=debit[y][z]-debit[y][x];
            step[x][y]={d,debit[z][y]};
            next[x][y]=y==n||!g.contact(x,y)?Bad:gain[x][y]-d;
         }
      }
   }
   float charge(const Oriented& g,const Cut& q,int x)const{
      float z=base[x];
      for(int j=0;j<g.m;j++)z+=debit[x][g.at[j][q.p[j]]];
      return z;
   }
};
double points(const Sol& value){
   return value.bill>capB?0:100.*(Q+value.arcs.gain)/max(1,Q+100000*(n-1))
      *exp(-value.bill*invB-rho*value.arcs.risk);
}

// Section potential.hpp
// A projection maximizes the value of all future internal contacts only.
// No arc credit is granted for a contact from an old projected endpoint.
struct Potential:Oriented {
   struct Cell{float a,b,bare,val,ra,rb,pa,pb;};
   Cell grid[R][R];
   float raw[N][N]{},tau[N][N]{},bonus[N][N]{},taken[N][N]{},penalty[N][N]{};
   float left[N]{},right[N]{},supply[N]{},demand[N]{},mean[N][K]{},s2[N][K]{};
   float expectedRank[N]{};
   unsigned char physical[N][N]{};
   double d0=0,mu=0,strictRoot=0,fixed=0;
   Schedule cold;
   Options opt;
// Section transport.hpp
// Fractional transport prices for the counted third chains.  For arc x->y
// both tasks see the same count on every chain outside their own.  The
// indicator of the count bucket belongs simultaneously to two path factors
// and to the physical assignment.  Price disagreements are learned online.
static constexpr int G=8;
struct Bucket{
   float phi[G]{},mass[G]{},rhs[G]{};
   int small=0,large=0;
};
Bucket vertex[N][K];
float projected[N][N]{};
int group[K][R]{};
void domains(){
   for(int j=0;j<m;j++)for(int k=0;k<=l[j];k++)group[j][k]=min(G-1,G*k/(l[j]+1));
   for(int x=0;x<n;x++)for(int j=0;j<m;j++){
      int a=0,b=l[j];
      if(j!=axis[x])for(int k=0;k<l[j];k++){
         int y=at[j][k];
         if(!prior(x,y))a=max(a,k+1);
         if(!prior(y,x))b=min(b,k);
      }
      vertex[x][j].small=group[j][a];vertex[x][j].large=group[j][b];
   }
}
float half(int x,const Cut& q)const{
   float v=0;
   for(int j=0;j<m;j++)if(axis[x]!=j)v+=vertex[x][j].phi[group[j][q.p[j]]];
   return .5f*v;
}
template<bool Learn>
float transfer(int x,int y,float amount){
   int a=axis[x],b=axis[y];float total=0;
   for(int j=0;j<m;j++){
      if(j==a&&j==b)continue;
      auto& u=vertex[x][j];auto& v=vertex[y][j];
      int g=-1;
      if(j==a)g=group[j][rank[x]+1];
      else if(j==b)g=group[j][rank[y]];
      else{
         int lo=max(u.small,v.small),hi=min(u.large,v.large);
         if(lo>hi)return Forbidden;
         float best=Forbidden;
         for(int h=lo;h<=hi;h++){
            float z=u.phi[h]+v.phi[h];
            // Any minimizing group gives a legal subgradient.  Only ties
            // use the most likely count according to the preceding grids.
            if(z<best||(z==best&&(u.mass[h]+v.mass[h]>u.mass[g]+v.mass[g]))){
               best=z;g=h;
            }
         }
      }
      total+=u.phi[g]+v.phi[g];
      if constexpr(Learn){
         if(j!=a)u.rhs[g]+=.5f*amount;
         if(j!=b)v.rhs[g]+=.5f*amount;
      }
   }
   return .5f*total;
}
void clearMoments(){
   memset(projected,0,sizeof(projected));
   for(int x=0;x<n;x++)for(int j=0;j<m;j++){
      auto& u=vertex[x][j];fill_n(u.mass,G,0.f);fill_n(u.rhs,G,0.f);
   }
}
void adjust(int epoch){
   for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(projected[x][y]>.00002f)
      transfer<true>(x,y,projected[x][y]);
   float rate=opt.transport/sqrtf(1+.45f*epoch);
   for(int x=0;x<n;x++)for(int j=0;j<m;j++)if(j!=axis[x]){
      auto& u=vertex[x][j];
      float z[G],avg=0;
      float scale=1.f/max(.25f,.5f*(supply[x]+demand[x]));
      for(int h=0;h<G;h++){
         z[h]=scale*u.rhs[h]-u.mass[h];
         avg+=z[h]*u.mass[h];
      }
      for(int h=0;h<G;h++){
         float mid=.76f*z[h]+.12f*(z[max(0,h-1)]+z[min(G-1,h+1)]);
         float q=.82f*u.phi[h]+rate*(mid-avg);
         u.phi[h]=clamp(q,-opt.range,opt.range);
      }
   }
}

   void cost(int a,int b){
      I64 h[R]{};
      for(int i=l[a]-1;i>=0;i--){
         int x=at[a][i];
         for(int j=l[b]-1;j>=0;j--){
            int y=at[b][j];
            I64 u=prior(x,y)?h[j]+out[x]*pending[y]:INF;
            I64 v=prior(y,x)?h[j+1]+out[y]*pending[x]:INF;
            I64 z=h[j]=min(u,v);
            tau[x][y]=u>=INF?Forbidden:float((u-z)*mu);
            tau[y][x]=v>=INF?Forbidden:float((v-z)*mu);
         }
      }
      fixed+=mu*h[0];
   }
   void init(const Cover& c,bool r,Options settings){
      opt=settings;setup(c,r);
      d0=max(1.,Q+double(opt.expected)*(n-1));mu=1.e4*invB;
      fixed=mu*fixedBill;
      for(int x=0;x<n;x++){
         fixed+=mu*out[x]*pending[after[x]];
         for(int y=0;y<n;y++){
            Link e=reverse?arc[y][x]:arc[x][y];
            raw[x][y]=float(1.e4*e.gain/d0-.02*e.risk);
            physical[x][y]=contact(x,y)&&
              (reverse?(succs[y]&preds[x]):(succs[x]&preds[y])).none();
         }
      }
      for(int x=0;x<n;x++){
         float a[N],b[N];int t=clamp(int(.028*n),0,n-1);
         for(int y=0;y<n;y++)a[y]=raw[x][y],b[y]=raw[y][x];
         nth_element(a,a+t,a+n,greater<float>());nth_element(b,b+t,b+n,greater<float>());
         left[x]=.5f*a[t];right[x]=.5f*b[t];
      }
      for(int a=0;a<m;a++)for(int b=0;b<a;b++)cost(a,b);
      domains();
   }
   static float soft(float x,float y,float temp){
      if(temp<=0)return max(x,y);
      float gap=fabsf(x-y);
      return max(x,y)+(gap>12*temp?0:temp*log1pf(expf(-gap/temp)));
   }
   float inconsistency(int x,int y){
      int a=axis[x],b=axis[y];
      if(a==b||m<=2)return 0;
      float d=0;
      for(int c=0;c<m;c++)if(c!=a&&c!=b){
         float step=mean[x][c]-mean[y][c];
         d+=min(8.f,step*step/(1.f+s2[x][c]+s2[y][c]));
      }
      return d/(m-2);
   }
   void prepare(bool hard,bool match){
      if(match&&opt.chronology!=0)for(int x=0;x<n;x++)for(int y=0;y<n;y++){
         if(!physical[x][y]||raw[x][y]<left[x]+right[y]-4.f)continue;
         float d=inconsistency(x,y);
         penalty[x][y]=opt.chronology*min(5.f,d);
      }
      memset(mean,0,sizeof(mean));memset(s2,0,sizeof(s2));
      if(!hard)clearMoments();
      fill_n(supply,n,0.f);fill_n(demand,n,0.f);
      for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(physical[x][y]){
         float w=raw[x][y]-left[x]-right[y]-(hard?0:penalty[x][y]);
         // The correction cannot exceed m times the absolute price cap.
         // Outside that guard the exact positive part is zero.
         if(opt.transport!=0&&w>=-m*opt.range-(hard?0:3.5f))
            w-=transfer<false>(x,y,0);
         float s=axis[x]==axis[y]?1.f/(m-1):1.f;
         bonus[x][y]=s*soft(0,w,hard?0:opt.edgeT);
         if(!hard)taken[x][y]=s*(w<-12*opt.edgeT?0:w>12*opt.edgeT?1:1.f/(1+expf(-w/opt.edgeT)));
      }
   }
   template<bool Hard,bool Store>
   double project(int a,int b,Schedule* field){
      int na=l[a],nb=l[b];float temp=Hard?0:opt.thermal;
      auto relax=[&](const Cell& c,int x,int u,int v,float& p){
         if(u==n&&v==n){p=0;return 0.f;}
         float leftValue=c.a+bonus[x][u],rightValue=c.b+bonus[x][v];
         float value=soft(leftValue,rightValue,temp);
         if constexpr(!Hard)p=leftValue-value<-12*temp?0:expf((leftValue-value)/temp);
         return value;
      };
      for(int i=na;i>=0;i--)for(int j=nb;j>=0;j--){
         auto& h=grid[i][j];h={Bad,Bad,0,0,0,0,0,0};
         if(i==na&&j==nb)continue;
         int x=at[a][i],y=at[b][j];
         float px=Bad,py=Bad;
         if(i<na&&tau[x][y]<Forbidden*.5f){
            Cell& c=grid[i+1][j];
            h.a=relax(c,x,after[x],y,h.ra)-tau[x][y]+vertex[x][b].phi[group[b][j]];px=c.bare-tau[x][y];
         }
         if(j<nb&&tau[y][x]<Forbidden*.5f){
            Cell& c=grid[i][j+1];
            h.b=relax(c,y,x,after[y],h.rb)-tau[y][x]+vertex[y][a].phi[group[a][i]];py=c.bare-tau[y][x];
         }
         h.val=soft(h.a,h.b,temp);
         if constexpr(Store){
            if constexpr(!Hard){
               h.bare=soft(px,py,temp);
               h.val=opt.proj*(h.val-h.bare)+opt.ent*h.bare;
            }
         }
      }
      if constexpr(Store){
         auto record=[&](int x,int y,int i,int j,int ni,int nj,int ei,int ej,int fi,int fj){
             if(x==n)return;
             float bound=grid[ei][ej].val-grid[fi][fj].val;
             if(y==n){field->base[x]+=bound;return;}
             if(tau[x][y]>=Forbidden*.5f)return;
             field->debit[x][y]=tau[x][y]+grid[i][j].val-grid[ni][nj].val-bound;
         };
         for(int i=0;i<=na;i++)for(int j=0;j<=nb;j++){
            int x=at[a][i],y=at[b][j];
            record(x,y,i,j,i+1,j,i,nb,i+1,nb);
            record(y,x,i,j,i,j+1,na,j,na,j+1);
         }
      }
      if constexpr(!Hard){
         Cell& root=grid[0][0];
         float best=soft(root.a,root.b,temp);
         root.pa=expf((root.a-best)/temp);root.pb=max(0.f,1-root.pa);
         auto flux=[&](Cell& c,float p,float z,int x,int y,int w,int axisB,int j){
            if(z<1.e-9f)return;
            mean[x][axisB]+=j*z;s2[x][axisB]+=j*j*z;
            float m1=p*z,m2=z-m1;c.pa+=m1;c.pb+=m2;
            float u=m1*taken[x][y],v=m2*taken[x][w];
            if(opt.transport!=0){
               projected[x][y]+=u;projected[x][w]+=v;
               vertex[x][axisB].mass[group[axisB][j]]+=z;
            }
            supply[x]+=u+v;demand[y]+=u;demand[w]+=v;
         };
         for(int i=0;i<=na;i++)for(int j=0;j<=nb;j++){
            auto& h=grid[i][j];int x=at[a][i],y=at[b][j];
            if(i<na)flux(grid[i+1][j],h.ra,h.pa,x,after[x],y,b,j);
            if(j<nb)flux(grid[i][j+1],h.rb,h.pb,y,x,after[y],a,i);
         }
      }
      return grid[0][0].val;
   }
   void finishStats(){
      for(int x=0;x<n;x++){
         expectedRank[x]=rank[x];
         for(int c=0;c<m;c++)if(c!=axis[x]){
            s2[x][c]=max(0.f,s2[x][c]-mean[x][c]*mean[x][c]);
            expectedRank[x]+=mean[x][c];
         }
      }
   }
   void endpoint(Schedule& f,float fraction){
      for(int x=0;x<=n;x++)for(int y=0;y<=n;y++)
         f.gain[x][y]=raw[x][y]-fraction*(left[x]+right[y]);
   }
   // Future pair grids value only internal contacts.  The physical arc
   // leaving the current cut must be charged separately, even when the
   // previous move was already conditioned on.
   double bridge(const Cut& q,int t,int k,float terminal)const{
      if(k==n)return -left[t];
      double best=Bad;
      for(int a=0;a<m;a++){
         int y=at[a][q.p[a]];
         if(y<n&&allowed(q,y,k))
            best=max(best,double(raw[t][y])-left[t]-right[y]-half(y,q));
      }
      return best+terminal;
   }
   double exact(Schedule* f){
      prepare(true,false);
      double u=-fixed;
      for(int a=0;a<m;a++)for(int b=0;b<a;b++)
         u+=f?project<true,true>(a,b,f):project<true,false>(a,b,nullptr);
      for(int x=0;x<n;x++)u+=left[x]+right[x];
      if(f)endpoint(*f,1);
      return strictRoot=u;
   }
   bool build(double until){
      for(int t=0;t<=opt.iters;t++){
         if(sec()>=until-.024)return false;
         prepare(false,t>=1);
         for(int a=0;a<m;a++)for(int b=0;b<a;b++){
            if(t==opt.iters)project<false,true>(a,b,&cold);
            else project<false,false>(a,b,nullptr);
         }
         finishStats();
         if(t!=opt.iters&&opt.transport!=0)adjust(t);
         if(t!=opt.iters)for(int x=0;x<n;x++){
            left[x]+=opt.fit*logf(max(.04f,supply[x]));
            right[x]+=opt.fit*logf(max(.04f,demand[x]));
         }
      }
      endpoint(cold,opt.price);
      if(opt.weight!=0||opt.trace){
         auto f=make_unique<Schedule>();
         double u=exact(f.get());
         for(int x=0;x<n;x++){
            cold.base[x]+=opt.weight*(f->base[x]-cold.base[x]);
            for(int y=0;y<n;y++)cold.debit[x][y]+=opt.weight*(f->debit[x][y]-cold.debit[x][y]);
         }
         if(opt.trace){
            float start=Bad,last=Bad;Cut empty;
            for(int x=0;x<n;x++){
               if(rank[x]==0&&allowed(empty,x,0))start=max(start,f->gain[n][x]-half(x,empty));
               if(after[x]==n&&high[x]==n-1)last=max(last,f->gain[x][n]-half(x,cover->flip(empty)));
            }
            float force=Bad;
            for(int a=0;a<m;a++){
               int x=at[a][0];if(!allowed(empty,x,0))continue;
               Cut q=empty;++q.p[a];
               force=max(force,float(f->gain[n][x]-f->charge(*this,empty,x)+bridge(q,x,1,last)));
            }
            double ub=100*d0/(Q+100000.*(n-1))*exp(Q/d0-1+(u+min(start+last,force))*1.e-4);
            fprintf(stderr,"hard_diagnostic reverse=%d ub=%.9f charge=%.3f\n",int(reverse),ub,u);
         }
      }
      for(int x=0;x<n;x++)cold.base[x]+=opt.open*logf(float(l[axis[x]]-rank[x]));
      return true;
   }
};

// Section account.hpp
// Diagnostic for a completed schedule. This code is not consulted during
// construction and does not supply a permutation to any search routine.
struct Statement{
   double root=0,truth=0,gridLoss=0,ghost=0,degree=0,transport=0,ends=0,nonlinear=0;
   double excess()const{return gridLoss+ghost+degree+transport+ends;}
   double error()const{return root-truth-excess();}
   void inspect(Potential& p,const Seq& order){
      auto s=eval(order);if(s.bill>capB)return;
      double start=Bad,finish=Bad,credit=0,expected=0;
      Cut q,full=p.cover->flip(q);
      double core=p.exact(nullptr),projected=core+p.fixed;
      for(int x=0;x<n;x++){
         projected-=p.left[x]+p.right[x];
         if(!p.rank[x]&&p.allowed(q,x,0))start=max(start,-double(p.right[x])-p.half(x,q));
         if(p.after[x]==n&&p.high[x]==n-1)finish=max(finish,-double(p.left[x])-p.half(x,full));
      }
      root=core+start+finish;
      truth=1.e4*s.arcs.gain/p.d0-.02*s.arcs.risk-s.bill*p.mu;
      double ratio=(Q+s.arcs.gain)/p.d0;
      nonlinear=ratio>0?1.e4*(ratio-1-log(ratio)):INFINITY;
      int prior=n,recent[K][K];
      for(auto& row:recent)fill_n(row,K,n);
      for(int k=0;k<n;k++){
         int x=order[p.reverse?n-1-k:k],a=p.axis[x];
         if(prior<n){
            double market=p.transfer<false>(prior,x,0);
            double actual=p.half(prior,q)+p.half(x,q);
            double w=p.raw[prior][x]-p.left[prior]-p.right[x]-market;
            degree+=max(0.,-w);
            transport+=actual-market;
            ghost-=max(0.,w);
         }else ends+=start+p.right[x]+p.half(x,q);
         for(int b=0;b<p.m;b++)if(b!=a){
            int y=p.at[b][q.p[b]],last=recent[a][b];
            double z=p.bonus[last][x];
            credit+=z;
            expected+=z+p.vertex[x][b].phi[p.group[b][q.p[b]]]-p.tau[x][y];
            recent[a][b]=recent[b][a]=x;
         }
         ++q.p[a];prior=x;
      }
      ends+=finish+p.left[prior]+p.half(prior,q);
      ghost+=credit;gridLoss=projected-expected;
   }
   void show(const Potential& p)const{
      double value=100*p.d0/(Q+100000.*(n-1))*exp(Q/p.d0-1+root*1.e-4);
      fprintf(stderr,"audit bound=%.10f grid=%.5f phantom=%.5f degree=%.5f third=%.5f ends=%.5f tangent=%.5f error=%.7g\n",
         value,gridLoss,ghost,degree,transport,ends,nonlinear,error());
   }
};

// Section assignment.hpp
// A second bound in the same gauge. Transfer half of a symmetric
// nonnegative grid regret to each incident physical arc.  The two ends of
// an arc must agree on the progress of every third chain.
struct Assignment {
   float regret[N][D]{},market[N][N]{},u[N]{},v[N]{};
   struct Allowed{int lo,hi;};
   Allowed interval[N][K];
   double bound=0;
   void energy(const Potential& d,int a,int b,float share){
      float cost[R][R];
      int la=d.l[a],lb=d.l[b];
      for(int i=0;i<=la;i++)for(int j=0;j<=lb;j++){
         float z=!i&&!j?0:Forbidden;
         if(i)z=min(z,cost[i-1][j]+d.tau[d.at[a][i-1]][d.at[b][j]]);
         if(j)z=min(z,cost[i][j-1]+d.tau[d.at[b][j-1]][d.at[a][i]]);
         cost[i][j]=z;
      }
      for(int i=0;i<=la;i++)for(int j=0;j<=lb;j++){
         int x=d.at[a][i],y=d.at[b][j];
         if(cost[i][j]>=Forbidden*.5f)continue;
         if(i<la)regret[x][d.id(b,j)]=max(0.f,d.tau[x][y]+share*(cost[i][j]-cost[i+1][j]));
         if(j<lb)regret[y][d.id(a,i)]=max(0.f,d.tau[y][x]+share*(cost[i][j]-cost[i][j+1]));
      }
   }
   float bridge(const Potential& d,int x,int y)const{
      float cost=0;
      for(int j=0;j<d.m;j++){
         int a=d.axis[x],b=d.axis[y];
         if(j==a)cost+=regret[y][d.id(a,d.rank[x]+1)];
         else if(j==b)cost+=regret[x][d.id(b,d.rank[y])];
         else{
            int lower=max(interval[x][j].lo,interval[y][j].lo);
            int upper=min(interval[x][j].hi,interval[y][j].hi);
            float best=Forbidden;
            for(int t=lower;t<=upper;t++){
               int z=d.id(j,t);
               best=min(best,regret[x][z]+regret[y][z]);
            }
            cost+=best;
         }
      }
      return .5f*cost;
   }
   void prices(const Potential& d,const Options& o){
      for(int a=0;a<d.m;a++)for(int b=0;b<a;b++)energy(d,a,b,o.symmetric);
      for(int x=0;x<n;x++)for(int b=0;b<d.m;b++){
         auto& p=interval[x][b];p={0,d.l[b]};
         if(b==d.axis[x])continue;
         for(int j=0;j<d.l[b];j++){
            int z=d.at[b][j];
            if(!d.prior(x,z))p.lo=max(p.lo,j+1);
            if(!d.prior(z,x))p.hi=min(p.hi,j);
         }
      }
      for(int x=0;x<=n;x++)fill_n(market[x],n+1,Bad);
      for(int x=0;x<n;x++){
         for(int y=0;y<n;y++)if(d.physical[x][y]){
            float raw=d.raw[x][y];
            float tax=raw>d.left[x]+d.right[y]-5.f?bridge(d,x,y):0;
            market[x][y]=raw-tax;
         }
         if(!d.rank[x]&&d.low[x]==0){
            float tax=0;for(int j=0;j<d.m;j++)tax+=regret[x][d.id(j,0)];
            market[n][x]=-.5f*tax;
         }
         if(d.after[x]==n&&d.high[x]==n-1){
            float tax=0;for(int j=0;j<d.m;j++)tax+=regret[x][d.id(j,d.l[j])];
            market[x][n]=-.5f*tax;
         }
         v[x]=d.right[x];
      }
      for(int t=0;t<o.balance;t++){
         float temp=max(.10f,o.sink*(1.f-.55f*t/max(1,o.balance)));
         for(int i=0;i<=n;i++){
            float best=Bad,z=0;
            for(int j=0;j<=n;j++)best=max(best,market[i][j]-v[j]);
            for(int j=0;j<=n;j++){
               float h=market[i][j]-v[j]-best;
               if(h>-12*temp)z+=expf(h/temp);
            }
            u[i]=best+temp*logf(max(1.f,z));
         }
         float best[N],z[N]{};
         fill_n(best,n+1,Bad);
         for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)best[j]=max(best[j],market[i][j]-u[i]);
         for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
            float h=market[i][j]-u[i]-best[j];
            if(h>-12*temp)z[j]+=expf(h/temp);
         }
         for(int j=0;j<=n;j++)v[j]=best[j]+temp*logf(max(1.f,z[j]));
      }
      bound=-d.fixed;
      for(int i=0;i<=n;i++){
         u[i]=Bad;
         for(int j=0;j<=n;j++)u[i]=max(u[i],market[i][j]-v[j]);
         bound+=u[i]+v[i];
      }
      if(o.trace){
         double ub=100*d.d0/(Q+100000.*(n-1))*exp(Q/d.d0-1+bound*1.e-4);
         fprintf(stderr,"assignment reverse=%d ub=%.9f\n",int(d.reverse),ub);
      }
   }
   void install(Potential& d,const Options& o){
      prices(d,o);
      auto& f=d.cold;
      for(int x=0;x<n;x++){
         float boundary=0;
         for(int b=0;b<d.m;b++)if(b!=d.axis[x]){
            float h=regret[x][d.id(b,d.l[b])];boundary+=h;
            for(int j=0;j<d.l[b];j++){
               int y=d.at[b][j];
               if(d.tau[x][y]>=Forbidden*.5f)continue;
               f.debit[x][y]+=o.assignment*(regret[x][y]-h-f.debit[x][y]);
            }
         }
         f.base[x]+=o.assignment*(boundary+o.open*logf(float(d.l[d.axis[x]]-d.rank[x]))-f.base[x]);
      }
      for(int x=0;x<=n;x++)for(int y=0;y<=n;y++){
         float z=d.raw[x][y]-o.price*(u[x]+v[y]);
         f.gain[x][y]+=o.assignment*(z-f.gain[x][y]);
      }
   }
};

// Section memory.hpp
struct Sample{Cut q;int id;float mass;};
struct Forest {
   struct Node{Cut q;int id,task,parent;float mass;};
   vector<Sample> seed[N];
   vector<Node> node;
   int start[N+1]{},stop[N+1]{},direction=0;
   void harvest(const Potential& d,const vector<unsigned>& trace,const int offset[N],int depth){
      direction=d.reverse;
      int stamp[2*CAP]{},index[2*CAP];
      constexpr int cap=336;
      node.reserve(min(cap*depth,38000));
      for(int k=min(depth,n-1);k>0;--k){
         start[k]=int(node.size());
         auto collect=[&](Cut q,int id,float mass)->int{
            if(stamp[id]==k){
               auto& p=node[index[id]];
               p.mass=min(80.f,p.mass+mass);
               return index[id];
            }
            if(int(node.size())>=start[k]+cap)return -1;
            stamp[id]=k;index[id]=int(node.size());
            int x=trace[offset[k]+id]&511;
            node.push_back({q,id,x,-1,mass});
            return index[id];
         };
         for(auto& p:seed[k])collect(p.q,p.id,p.mass);
         for(int h=start[k+1];h<stop[k+1];h++){
            int id=trace[offset[k+1]+node[h].id]>>9;
            Cut z=node[h].q;--z.p[d.axis[node[h].task]];
            int parent=collect(z,id,.98f*node[h].mass);
            node[h].parent=parent;
         }
         stop[k]=int(node.size());
      }
   }
};
// A fitted history value function on single tasks and two-chain cuts.
// Reversed partial trajectory samples provide the targets.  No terminal
// permutation and no coordinates from an outside algorithm are used.
struct Calibration{
   struct Row{
      Cut q;
      int t,x;
      float reward,wt,err,gradient;
   };
   struct Unit{
      float value=0,grad=0,count=0;
      void update(float rate,float shrink){
         if(count>.0001f)value=(1-shrink)*value+rate*grad/(count+.08f);
         grad=0;
      }
   };
   vector<Row> samples;
   Unit item[N],last[N],surface[D][D];
   float reliability[N]{},visit[N]{},edge[N][N]{},activity[N]{};
   float empiricalRank[N]{},rankSq[N]{};
   float incoming[N]{},outgoing[N]{};
   void fit(Potential& d,Schedule& f,const Forest& h,const Options& opt){
      int count=int(h.node.size());
      samples.resize(count);
      for(int k=1;k<n;k++)for(int i=h.start[k];i<h.stop[k];i++){
         const auto& p=h.node[i];
         float w=sqrtf(p.mass);
         int t=p.task;
         empiricalRank[t]+=w*(n-k);rankSq[t]+=w*(n-k)*(n-k);visit[t]+=w;
         if(p.parent<0)continue;
         const auto& parent=h.node[p.parent];
         int x=parent.task,a=d.axis[x];
         Cut q=d.cover->flip(parent.q);
         float r=f.gain[t][x]-f.charge(d,q,x);
         samples[i]={q,t,x,r,w,0,0};
         edge[t][x]+=w;incoming[x]+=w;outgoing[t]+=w;
         item[x].count+=w;item[x].value+=w*r;
         last[x].count+=w;last[t].count+=w;
         for(int b=0;b<d.m;b++)if(b!=a){
            int y=d.id(b,q.p[b]),z=d.id(a,q.p[a]+1);
            surface[min(x,y)][max(x,y)].count+=w;
            surface[min(z,y)][max(z,y)].count+=w;
         }
      }
      for(int x=0;x<n;x++){
         item[x].value=opt.center*item[x].value/(item[x].count+1.f);
         if(visit[x]>0){
            empiricalRank[x]/=visit[x];rankSq[x]=max(0.f,rankSq[x]/visit[x]-empiricalRank[x]*empiricalRank[x]);
         }else empiricalRank[x]=d.expectedRank[x];
      }
      // Eligibility traces on a branching forest. The reverse pass returns
      // derivatives of the squared multi-step residual to every shared edge.
      auto cell=[&](int x,int y)->Unit&{return surface[min(x,y)][max(x,y)];};
      vector<float> norm(count),desc(count);
      float gamma=opt.gamma;
      for(int i=count-1;i>=0;i--)if(samples[i].wt){
         int p=h.node[i].parent;
         norm[i]=1+gamma*norm[p];
         desc[i]=samples[i].wt;
      }
      for(int i=0;i<count;i++)if(samples[i].wt)desc[h.node[i].parent]+=gamma*desc[i];
      for(int iter=0;iter<opt.rounds;iter++){
         for(int i=count-1;i>=0;i--){
            auto& r=samples[i];if(!r.wt)continue;
            int x=r.x,a=d.axis[x],z=d.id(a,r.q.p[a]+1);
            float value=item[x].value+last[r.t].value-last[x].value;
            for(int b=0;b<d.m;b++)if(b!=a){
               int y=d.id(b,r.q.p[b]);
               value+=cell(x,y).value-cell(z,y).value;
            }
            int p=h.node[i].parent;
            r.err=r.reward-value+gamma*samples[p].err;
            r.gradient=r.wt*r.err/norm[i];
         }
         for(int i=0;i<count;i++){
            auto& r=samples[i];if(!r.wt)continue;
            int x=r.x,a=d.axis[x],z=d.id(a,r.q.p[a]+1);
            samples[h.node[i].parent].gradient+=gamma*r.gradient;
            float g=r.wt*r.gradient/max(.01f,desc[i]);
            item[x].grad+=g;last[r.t].grad+=g;last[x].grad-=g;
            for(int b=0;b<d.m;b++)if(b!=a){
               int y=d.id(b,r.q.p[b]);
               cell(x,y).grad+=g;cell(z,y).grad-=g;
            }
         }
         for(int x=0;x<n;x++){
            item[x].update(opt.alpha,opt.ridge);last[x].update(opt.beta,opt.ridge);
         }
         for(int u=0;u<n+d.m;u++)for(int v=u+1;v<n+d.m;v++)
            surface[u][v].update(opt.pair/max(2,d.m-1),opt.ridge);
      }
      for(int x=0;x<n;x++){
         int a=d.axis[x],z=d.id(a,d.rank[x]+1);
         f.base[x]+=item[x].value+opt.delay*empiricalRank[x];
         for(int b=0;b<d.m;b++)if(b!=a){
            int v=d.id(b,d.l[b]);
            float boundary=cell(x,v).value-cell(z,v).value;
            f.base[x]+=boundary;
            for(int k=0;k<d.l[b];k++){
               int y=d.at[b][k];
               f.debit[x][y]+=cell(x,y).value-cell(z,y).value-boundary;
            }
         }
      }
      f.linear=opt.delay;
      for(int x=0;x<=n;x++)for(int y=0;y<=n;y++)f.gain[x][y]+=last[y].value-last[x].value;
      // A physical contact is split by the cut iff exactly one endpoint
      // has been visited.  Its first difference is again a two-axis term.
      for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(edge[x][y]){
         float w=opt.contact*edge[x][y]/(1.f+sqrtf(outgoing[x]*incoming[y]));
         float z=clamp(1.f+d.raw[x][y]-d.left[x]-d.right[y],.10f,3.f);
         edge[x][y]=w*z;
      }
      for(int x=0;x<n;x++){
         for(int b=0;b<d.m;b++){
            float total=0;
            for(int j=d.l[b]-1;j>=0;j--){
               int y=d.at[b][j];float w=edge[x][y]+edge[y][x];
               if(b==d.axis[x])f.base[x]+=d.rank[x]<j?w:-w;
               else{total+=w;f.debit[x][y]+=2*total;}
            }
            f.base[x]-=total;
         }
      }
   }
};

// Section scan.hpp
// A factorized empirical feasibility field over depth and progress.
// It changes admission priority only, never the global objective.
struct Support {
// Section replies.hpp
// Reverse partial paths give discounted continuation residuals.  A small
// collection of separated supports supplies a max-of-cones interpolation.
static int distance(const Cut& a,const Cut& b){
#if defined(__x86_64__)
   __m128i p=_mm_loadu_si128((const __m128i*)a.p),q=_mm_loadu_si128((const __m128i*)b.p);
   auto d=_mm_sad_epu8(p,q);
   return _mm_cvtsi128_si32(d)+_mm_cvtsi128_si32(_mm_srli_si128(d,8));
#else
   int z=0;for(int i=0;i<K;i++)z+=abs(int(a.p[i])-int(b.p[i]));return z;
#endif
}
struct Match {
   const Cut *best=nullptr,*other=nullptr;
   float value=Bad,next=Bad;
   float move(const Cut& q,int a,float k)const{
      float result=value+(q.p[a]<best->p[a]?k:-k);
      if(other&&next+k>result)result=max(result,next+(q.p[a]<other->p[a]?k:-k));
      return result;
   }
};
struct Set {
   Cut point[24];
   float utility[24];
   int count=0;
   Match find(const Cut& q,float rate)const{
      Match m;
      for(int i=0;i<count;i++){
         float z=utility[i]-rate*distance(q,point[i]);
         if(z>m.value)m.next=m.value,m.other=m.best,m.value=z,m.best=point+i;
         else if(z>m.next)m.next=z,m.other=point+i;
      }
      return m;
   }
};
Set cluster[N];
void learn(const Potential& d,const Schedule& f,const Forest& h,const Options& opt){
   vector<float> score(h.node.size());
   int m=clamp(opt.clusters,0,24);
   for(int u=1;u<n;u++){
      int k=n-u,beg=h.start[u],end=h.stop[u];
      if(beg==end)continue;
      struct Point{Cut q;float value;int closest;};
      vector<Point> candidates;
      float mean=0,square=0;
      for(int i=beg;i<end;i++){
         const auto& p=h.node[i];
         if(p.parent<0&&u!=1)continue;
         int x=p.task;
         if(p.parent<0)score[i]=f.gain[x][n];
         else{
            const auto& back=h.node[p.parent];
            Cut q=d.cover->flip(back.q);
            float w=f.gain[x][back.task]-f.charge(d,q,back.task)+f.linear*(k+1);
            score[i]=w+opt.persistence*score[p.parent];
         }
         float v=score[i];mean+=v;square+=v*v;
         candidates.push_back({d.cover->flip(p.q),v,0});
      }
      if(candidates.empty())continue;
      mean/=candidates.size();
      float sigma=sqrtf(.5f+max(0.f,square/candidates.size()-mean*mean));
      for(auto& p:candidates)p.value=opt.amplitude*clamp((p.value-mean)/sigma,-2.5f,2.5f);
      auto& receiver=cluster[k];
      for(int j=0;j<m;j++){
         int y=-1;float hi=Bad;
         for(int i=0;i<int(candidates.size());i++){
            auto& p=candidates[i];if(j&&p.closest==0)continue;
            float key=p.value+.65f*opt.metric*min(24,p.closest);
            if(key>hi)y=i,hi=key;
         }
         if(y<0)break;
         auto& best=candidates[y];
         receiver.point[j]=best.q;
         receiver.utility[j]=best.value;
         ++receiver.count;
         for(auto& p:candidates){
            int r=distance(p.q,best.q);
            p.closest=j?min(r,p.closest):r;
         }
      }
   }
}

   struct Slice{float value[N]{},move[N]{},offset=0;};
   Slice layer[N];
   struct Sticky {
      struct Slot{Cut q;uint16_t next;};
      vector<Slot> items;
      int t[512]{};
      void put(Cut q){
         int i=q.hash()&511;
         while(t[i])i=(i+1)&511;
         items.push_back({q,0});
         t[i]=int(items.size());
      }
      int locate(const Cut&q)const{
         int i=q.hash()&511;
         while(t[i]){
            if(items[t[i]-1].q==q)return t[i]-1;
            i=(i+1)&511;
         }return -1;
      }
   };
   Sticky network[N];
   void interlock(const Potential&d){
      network[0].put({});network[n].put(d.cover->flip({}));
      for(int k=0;k<n;k++)for(auto& token:network[k].items){
         auto q=token.q;
         for(int a=0;a<d.m;a++)if(q.p[a]<d.l[a]){
            ++q.p[a];if(network[k+1].locate(q)>=0)token.next|=uint16_t(1<<a);
            --q.p[a];
         }
      }
   }
   void fill(const Potential& d,const Forest& h,const Options& opt){
      for(int k=1;k<n;k++){
         int u=n-k;auto& s=layer[k];
         if(h.stop[u]==h.start[u])continue;
         for(int a=0;a<d.m;a++){
            float mass[R]{},mean=0,total=0;int len=d.l[a];
            for(int i=h.start[u];i<h.stop[u];i++){
               const auto& v=h.node[i];
               int j=len-v.q.p[a];float w=sqrtf(v.mass);
               mass[j]+=w;total+=w;mean+=j*w;
            }
            mean/=total;
            float var=0,rank[R],left=0;
            for(int i=0;i<=len;i++){
               var+=mass[i]*(i-mean)*(i-mean);
               left=.68f*left+mass[i];rank[i]=left;
            }
            float right=0,high=0;
            for(int i=len;i>=0;i--){
               rank[i]+=.68f*right;right=.68f*right+mass[i];high=max(high,rank[i]);
            }
            float sigma=sqrtf(.75f+var/total);
            for(int i=0;i<=len;i++){
               float z=fabsf(i-mean)/sigma;
               rank[i]=opt.hist*logf((rank[i]+.018f*high)/(1.018f*high))-opt.curvature*min(3.f,z)*z;
            }
            s.offset+=rank[len];
            for(int i=0;i<len;i++){
               int x=d.at[a][i];s.value[x]=rank[i]-rank[len];s.move[x]=rank[i+1]-rank[i];
            }
         }
      }
   }
};
struct Explore{
   struct State{
      Cut q;uint16_t heads[K],tail[2],due,group,old,carry;
      float toll[K],value[2];
   };
   struct Choice{float key,score;unsigned path;};
   struct Slot{Cut q;Choice pick[2];uint16_t carry=0;};
   vector<State> rows,tmp;
   vector<Slot> pool;
   vector<unsigned> links,trace;
   int offset[N]{},depth=0,clan[CAP+1]{};
   float discount[CAP+1]{};
   int bestIds[CAP];
   long work=0,attempt=0,admit=0;
   double amount=0;int samples=0;
   template<bool Second>
   static inline float forecast(const Potential& d,const Schedule& f,const State& s,int x,float blend){
      auto a=f.next[x];int y=d.after[x];
      float top[4]={Bad,Bad,Bad,Bad};
      if constexpr(!Second){
          #pragma GCC unroll 16
          for(int j=0;j<K;j++)top[j&3]=max(top[j&3],a[s.heads[j]]-s.toll[j]);
          float r=max(max(top[0],top[1]),max(top[2],top[3]));
          if(y!=n&&f.gain[x][y]-f.base[y]>r-1.3f){
             float w[4]={f.base[y],0,0,0};auto row=f.debit[y];
             #pragma GCC unroll 16
             for(int j=0;j<K;j++)w[j&3]+=row[s.heads[j]];
             r=max(r,f.gain[x][y]-((w[0]+w[1])+(w[2]+w[3])));
          }
          return r;
      }else{
          float r=Bad,runner=Bad;
          for(int j=0;j<d.m;j++){
             float z=a[s.heads[j]]-s.toll[j];
             if(z>r)runner=r,r=z;else runner=max(runner,z);
          }
          if(y!=n&&f.gain[x][y]-f.base[y]>runner-1.f){
             float z=f.gain[x][y]-f.base[y];
             for(int j=0;j<d.m;j++)z-=f.debit[y][s.heads[j]];
             if(z>r)runner=r,r=z;else runner=max(runner,z);
          }
          return r+blend*max(0.f,1.f+runner-r);
      }
   }
   static float two(const Potential& d,const Schedule& f,const State& s,int x,int k,const Options& o){
      if(k+2>=n)return forecast<false>(d,f,s,x,0);
      State tmp;
      int a=d.axis[x],z=d.after[x];tmp.q=s.q;++tmp.q.p[a];
      float reset=f.base[z];
      auto shift=f.step[x];
      for(int b=0;b<K;b++){
         int y=tmp.heads[b]=s.heads[b];
         tmp.toll[b]=s.toll[b]+shift[y].delta;
         reset+=shift[y].add;
      }
      tmp.heads[a]=z;tmp.toll[a]=reset;
      float best=Bad,runner=Bad;int y=n,r=n;
      for(int j=0;j<d.m;j++){
         int w=tmp.heads[j];
         if(w==n||!d.allowed(tmp.q,w,k+1))continue;
         float value=f.gain[x][w]-tmp.toll[j];
         if(value>best)runner=best,r=y,best=value,y=w;
         else if(value>runner)runner=value,r=w;
      }
      if(y==n)return Bad;
      float scale=o.tether;
      float a1=max(-12.f,forecast<false>(d,f,tmp,y,0));
      float score=best+scale*a1;
      if(r!=n&&runner+4*scale>score)
         score=max(score,runner+scale*max(-12.f,forecast<false>(d,f,tmp,r,0)));
      return score+scale*f.linear*(k+2);
   }
   void sample(const Potential& d,const Options& o,Forest& h,int k,int size){
      if(k>=n||!size)return;
      int take=min(size,o.sample);
      for(int i=0;i<take;i++){
         int p=int(1LL*size*i/take);
         h.seed[k].push_back({rows[p].q,p*2,1.f});
      }
      if(k%7&&k!=n-1)return;
      int top=min(size,o.sample*2);
      iota(bestIds,bestIds+size,0);
      if(top<size)nth_element(bestIds,bestIds+top,bestIds+size,[&](int u,int v){
         return pool[u].pick[0].key>pool[v].pick[0].key;
      });
      for(int i=0;i<top;i++){
         int p=bestIds[i];
         h.seed[k].push_back({rows[p].q,p*2,2.f});
      }
   }
   void finish(const Potential& d,int size){
      for(int i=0;i<size;i++)for(int h=0;h<2;h++){
         if(rows[i].tail[h]==n)continue;
         Seq z(n);int id=i*2+h;
         for(int k=n;k>0;k--){
            unsigned via=trace[offset[k]+id];
            z[d.reverse?n-k:k-1]=via&511;
            id=via>>9;
         }
         Sol s=eval(z);keep(z);
         if(s.bill!=INF&&n>1){amount+=double(s.arcs.gain)/(n-1);++samples;}
      }
   }
   struct Batch{
      alignas(64) float score[K],key[K];
      unsigned alt=0;
   };
#if defined(__x86_64__) && defined(__GNUC__)
   template<bool Guided> __attribute__((target("avx512f,avx512bw,avx2")))
   static unsigned vectors(const State& r,const Schedule& f,const Support::Slice* s,float threshold,
                       float linear,Batch& batch){
      auto h=_mm512_cvtepu16_epi32(_mm256_loadu_si256((const __m256i*)r.heads));
      auto a=_mm512_add_ps(_mm512_i32gather_ps(h,f.gain[r.tail[0]],4),_mm512_set1_ps(r.value[0]));
      auto b=_mm512_add_ps(_mm512_i32gather_ps(h,f.gain[r.tail[1]],4),_mm512_set1_ps(r.value[1]));
      auto score=_mm512_add_ps(_mm512_sub_ps(_mm512_max_ps(a,b),_mm512_loadu_ps(r.toll)),_mm512_set1_ps(linear));
      auto key=score;
      if constexpr(Guided){
         float z=s->offset+_mm512_reduce_add_ps(_mm512_i32gather_ps(h,s->value,4));
         key=_mm512_add_ps(_mm512_add_ps(key,_mm512_set1_ps(z)),_mm512_i32gather_ps(h,s->move,4));
      }
      _mm512_store_ps(batch.score,score);_mm512_store_ps(batch.key,key);
      batch.alt=_mm512_cmp_ps_mask(a,b,_CMP_LT_OQ);
      return _mm512_cmp_ps_mask(key,_mm512_set1_ps(threshold),_CMP_GE_OQ)&
             _mm512_cmp_epi32_mask(h,_mm512_set1_epi32(n),_MM_CMPINT_LT);
   }
#endif
   template<bool Guided>
   static unsigned basic(const State& r,const Schedule& f,const Support::Slice* s,float threshold,
                       float linear,Batch& batch){
      float score=0;unsigned candidates=0;
      if constexpr(Guided){
         score=s->offset;for(int i=0;i<K;i++)score+=s->value[r.heads[i]];
      }
      for(int i=0;i<K;i++){
         int x=r.heads[i];if(x==n)continue;
         float a=r.value[0]+f.gain[r.tail[0]][x],b=r.value[1]+f.gain[r.tail[1]][x];
         batch.alt|=unsigned(a<b)<<i;
         batch.score[i]=max(a,b)-r.toll[i]+linear;
         batch.key[i]=batch.score[i]+score;
         if constexpr(Guided)batch.key[i]+=s->move[x];
         candidates|=unsigned(batch.key[i]>=threshold)<<i;
      }
      return candidates;
   }
   template<bool Guided>
   void run(const Potential& d,const Schedule& f,const Options& o,Forest& h,const Support* b,double until){
      int cap=o.width?clamp(o.width,24,CAP):CAP;
      int H=1;while(H<cap*d.m*1.30)H*=2;
      links.assign(H,0);rows.resize(cap);tmp.resize(cap);pool.reserve(cap*d.m);
      trace.reserve(size_t(n)*2*cap);
      for(int j=1;j<=cap;j++)discount[j]=o.protect*logf(float(j));
      auto& root=rows[0];root.q={};root.tail[0]=root.tail[1]=n;
      root.value[0]=0;root.value[1]=Bad;root.due=n;root.old=root.group=0;
      root.carry=0;
      if constexpr(Guided)if(!b->network[0].items.empty())root.carry=b->network[0].items[0].next;
      for(int a=0;a<K;a++){
         int x=root.heads[a]=a<d.m?d.at[a][0]:n;
         root.toll[a]=f.charge(d,root.q,x);
         if(x<n)root.due=min<int>(root.due,d.high[x]);
      }
      double check=sec();if(check>until-.014)return;
      int width=o.width?cap:clamp(int(2.26e6*(until-check)/n),120,cap);
      int count=1,spent=0;float prior=Bad,trend=0,future=0,guard=o.gate;
      unsigned period=0;
      for(int k=0;k<n;k++){
         double now=sec();
         if(now>=until-.003)return;
         if(k%7==0&&k>0&&!o.width){
            double speed=spent/max(.000001,now-check);
            int newWidth=int(clamp(.952*(until-now-.016)*speed/(n-k),24.,double(cap)));
            width=clamp(newWidth,max(24,width/2),min(cap,width*3/2+48));
            spent=0;check=now;
         }
         if(until-now<.044&&!o.width)
            width=min(width,clamp(int((until-now-.003)*490000/(n-k)),10,cap));
         work+=count;spent+=count;
         int B=1;while(B<count*d.m*1.30)B*=2;
         unsigned stamp=++period<<20;
         constexpr unsigned mask=(1u<<20)-1;
         const Support::Slice* assist=Guided?&b->layer[k+1]:nullptr;
         const float cutoff=k>=n-12?Bad:prior+trend-guard;
         const float threshold=cutoff-future-.64f;
         pool.clear();
         for(int i=0;i<count;i++){
            auto& parent=rows[i];
            if(parent.due<k)continue;
            Support::Match match;
            if constexpr(Guided){
               if(o.clusters&&k+1<n)match=b->cluster[k+1].find(parent.q,o.metric);
            }
            float gate=threshold;
            if constexpr(Guided)if(match.best)gate-=match.value+o.metric;
            Batch batch;unsigned active;
#if defined(__x86_64__) && defined(__GNUC__)
            if(o.vectorized&&__builtin_cpu_supports("avx512bw")&&__builtin_cpu_supports("avx2"))
                active=vectors<Guided>(parent,f,assist,gate,k*f.linear,batch);
            else
#endif
                active=basic<Guided>(parent,f,assist,gate,k*f.linear,batch);
            if constexpr(Guided)active|=parent.carry;
            if(parent.due==k){
               unsigned urgent=0;
               for(int j=0;j<d.m;j++)if(parent.heads[j]!=n&&d.high[parent.heads[j]]==k)urgent|=1u<<j;
               if(urgent&(urgent-1))continue;
               active&=urgent;
            }
            for(;active;active&=active-1){
               int a=__builtin_ctz(active),x=parent.heads[a];
               if(!d.allowed(parent.q,x,k))continue;
               ++attempt;
               float value=batch.score[a],key=batch.key[a];
               if constexpr(Guided)if(match.best)key+=match.move(parent.q,a,o.metric);
               if(k+1==n)key+=f.gain[x][n];
               else{
                  float v=o.strength==2?two(d,f,parent,x,k,o):
                          o.strength?forecast<true>(d,f,parent,x,o.tether):forecast<false>(d,f,parent,x,0);
                  if(v<=Bad*.5f)v=-12.f;
                  key+=o.look*(v+(k+1)*f.linear);
               }
               if(key<cutoff&&!(Guided&&(parent.carry>>a&1)))continue;
               ++admit;
               Cut q=parent.q;++q.p[a];
               unsigned path=unsigned(i<<5)|unsigned(a<<1)|((batch.alt>>a)&1u);
               Choice c{key,value,path};
               unsigned p=q.hash()&(B-1);
               while((links[p]&~mask)==stamp&&!(pool[links[p]&mask].q==q))p=(p+1)&(B-1);
               if((links[p]&~mask)!=stamp){
                  links[p]=stamp|unsigned(pool.size());
                  pool.push_back({q,{c,{Bad,Bad,0}}});
               }else{
                  auto& best=pool[links[p]&mask].pick;
                  if(c.key>best[0].key)best[1]=best[0],best[0]=c;
                  else if(c.key>best[1].key)best[1]=c;
               }
            }
         }
         if(pool.empty()){
            if(prior>Bad/2){prior=Bad;--k;continue;}
            return;
         }
         if(prior>Bad/2){
            float ratio=float(pool.size())/width;
            guard=clamp(guard*clamp(1.43f-.235f*ratio,.7f,1.42f),.42f*o.gate,2.2f*o.gate);
         }
         if(o.protect>0&&k>=2*o.lag){
            fill_n(clan,cap+1,0);
            for(auto& q:pool)++clan[rows[q.pick[0].path>>5].old];
            for(auto& q:pool)q.pick[0].key-=discount[min(cap,clan[rows[q.pick[0].path>>5].old])];
         }
         if constexpr(Guided)if(o.sticky&&k+1<n){
            for(auto& item:b->network[k+1].items){
               unsigned p=item.q.hash()&(B-1);
               while((links[p]&~mask)==stamp&&!(pool[links[p]&mask].q==item.q))p=(p+1)&(B-1);
               if((links[p]&~mask)==stamp){
                  auto& slot=pool[links[p]&mask];
                  slot.carry=item.next;
                  slot.pick[0].key+=o.surge;
               }
            }
         }
         if(int(pool.size())>width){
            nth_element(pool.begin(),pool.begin()+width,pool.end(),[](const Slot& u,const Slot& v){
               return u.pick[0].key>v.pick[0].key;
            });
            float mark=pool[width].pick[0].key;
            if(prior>Bad/2)trend=.78f*trend+.22f*clamp(mark-prior,-7.f,7.f);
            prior=mark;pool.resize(width);
         }else prior=Bad;
         count=int(pool.size());offset[k+1]=int(trace.size());
         float estimate=0;
         for(int i=0;i<count;i++){
            auto& state=tmp[i];const Slot& entry=pool[i];
            unsigned via=entry.pick[0].path;
            const State& parent=rows[via>>5];
            int a=(via>>1)&15,x=parent.heads[a],z=d.after[x];
            state.q=entry.q;state.carry=entry.carry;
            for(int e=0;e<2;e++){
               unsigned path=entry.pick[e].path;
               state.value[e]=entry.pick[e].score;
               int y=state.tail[e]=state.value[e]<=Bad/2?n:rows[path>>5].heads[(path>>1)&15];
               trace.push_back((((path>>5)*2+(path&1))<<9)|unsigned(y));
            }
            bool split=k%o.lag==0;
            state.group=split?i:parent.group;state.old=split?parent.group:parent.old;
            memcpy(state.heads,parent.heads,sizeof(state.heads));state.heads[a]=z;
            state.due=parent.due;
            if(parent.due==d.high[x]){
               int due=n;
               for(int j=0;j<d.m;j++)if(state.heads[j]!=n)due=min(due,d.high[state.heads[j]]);
               state.due=due;
            }
            auto move=f.step[x];
            float price[4]={f.base[z],0,0,0};
            #pragma GCC unroll 16
            for(int j=0;j<K;j++){
               auto b=move[parent.heads[j]];
               state.toll[j]=parent.toll[j]+b.delta;
               price[j&3]+=b.add;
            }
            state.toll[a]=(price[0]+price[1])+(price[2]+price[3]);
            if(!(i&31)&&k+1<n){
               float v=o.strength==2?two(d,f,parent,x,k,o):forecast<false>(d,f,parent,x,0);
               estimate+=o.look*(max(-10.f,v)+(k+1)*f.linear);
            }
         }
         future=.72f*future+.28f*estimate/max(1,(count+31)/32);
         rows.swap(tmp);depth=k+1;sample(d,o,h,k+1,count);
      }
      finish(d,count);
   }
};

// Section join.hpp
// All support points are incomplete ideals except the two deterministic
// boundary points.  Intersections and unions of ideals are ideals as well.
// Time windows are still checked on every actual transition.
struct Ledger {
   static constexpr int MaxWidth=1520;
   struct Point{Cut cut;};
   struct Level {
      vector<Cut> cut;
      unsigned short table[4096]{};
      int find(const Cut& q)const{
         unsigned h=q.hash()&4095;
         while(table[h]){
            int j=table[h]-1;
            if(cut[j]==q)return j;
            h=(h+1)&4095;
         }
         return -1;
      }
      bool add(const Cut& q){
         if(int(cut.size())>=MaxWidth)return false;
         unsigned h=q.hash()&4095;
         while(table[h]){
            if(cut[table[h]-1]==q)return false;
            h=(h+1)&4095;
         }
         cut.push_back(q);table[h]=cut.size();return true;
      }
   };
   Level row[N];
   struct Ray{int lo,hi;vector<Cut> path;};
   vector<Ray> paths[2];
   int total=0,extra=0,states=0;
// Section expand.hpp
// Progress states recovered by global consensus across unfinished forests.
// Keys are at most sixteen independent chain counts, hence copied atomically.
struct Anchor { Cut cut; float weight; };
vector<Anchor> core[N];
int layerRows[N]{};
void sampleCloud(const Potential& d,const Forest& forest) {
   const Options& u=d.opt;
   for(int k=1;k<n;k++) {
      int layer=d.reverse?n-k:k;
      int lo=forest.start[k],hi=forest.stop[k];
      int all=hi-lo;
      if(all<=0)continue;
      auto& list=core[layer];
      size_t first=list.size();
      for(int i=lo;i<hi;i++){
         auto& v=forest.node[i];
         Cut q=d.reverse?d.cover->flip(v.q):v.q;
         list.push_back({q,v.mass});
      }
      int stop=min(all,u.keep);
      auto cmp=[](const Anchor&a,const Anchor&b){return a.weight>b.weight;};
      if(all>stop) {
         nth_element(list.begin()+first,list.begin()+first+stop,list.end(),cmp);
         list.resize(first+stop);
      }
   }
}
static bool suitable(const Cover& c,const Cut&q,int a,int i) {
   if(i>c.l[a]||i<0)return false;
   if(!i)return true;
   int t=c.at[a][i-1];
   for(int x:pre[t])if(c.axis[x]!=a && q.p[c.axis[x]]<=c.idx[x])return false;
   return true;
}
bool insert(const Cover& c,Cut q,int a,int k,int dir) {
   int i=q.p[a]+dir,h=k+dir;
   if(h<1||h>=n||i>c.l[a]||i<0)return false;
   if(dir>0) {
      int x=c.at[a][i-1];
      if(Lo[x]>=h)return false;
      for(int y:pre[x])if(c.axis[y]!=a && q.p[c.axis[y]]<=c.idx[y])return false;
   }else{
      int x=c.at[a][i];
      if(Hi[x]<h)return false;
      for(int y:post[x])if(c.axis[y]!=a && q.p[c.axis[y]]>c.idx[y])return false;
   }
   q.p[a]=i;
   return row[h].add(q);
}
// Section dual.hpp
// Inside/outside pricing over all factor states. The inside label of a
// directed edge (q -> q+e_a) ends in a, and its continuation excludes it.
// No complete path is decoded. The posterior used for further expansion
// collects *all* cuts admitting a path of a given price, in either order.
struct Dual {
   static constexpr int Z=1780000;
   struct Edge{ float prefix,cost,external; int begin,link; uint16_t task,dest; };
   int head[MaxWidth],next[MaxWidth],offset[N+1]{};
   vector<Edge> edges;
   bool compute(Ledger& graph,const Options&o,const Cover&c,float expected,double end,bool close=false){
      graph.row[0].add({});graph.row[n].add(c.flip({}));head[0]=-1;
      auto score=make_unique<float[][N]>(N);
      float norm=1.e4/max(1.,Q+double(expected)*(n-1));
      double mu=1.e4*invB;
      for(int x=0;x<n;x++)for(int y=0;y<n;y++)
         score[x][y]=norm*arc[x][y].gain-.02f*arc[x][y].risk;
      vector<int> winner;
      if(close)winner.reserve(Z);
      edges.reserve(Z);
      for(int k=1;k<=n;k++){
         if(sec()>end-.004)return false;
         offset[k]=edges.size();
         auto& live=graph.row[k];
         for(int i=0;i<int(live.cut.size());i++){
            Cut z=live.cut[i];
            I64 tokens=0;
            for(int a=0;a<c.m;a++)if(z.p[a])tokens+=graph.prefix[c.at[a][z.p[a]-1]];
            next[i]=-1;
            for(int a=0;a<c.m;a++)if(z.p[a]){
               int x=c.at[a][--z.p[a]];
               if(Lo[x]>=k||Hi[x]<k-1){++z.p[a];continue;}
               int p=graph.row[k-1].find(z);
               if(p>=0)for(int y:pre[x])if(z.p[c.axis[y]]<=c.idx[y]){p=-1;break;}
               ++z.p[a];
               if(p<0||(k>1&&head[p]<0))continue;
               if(edges.size()>=Z)return false;
               float best=k>1?Bad:0;int via=-1;
               for(int t=head[p];t>=0;t=edges[t].link){
                  Edge& h=edges[t];float z=h.prefix+score[h.task][x];
                  if(z>best)best=z,via=t;
               }
               if(close)winner.push_back(via);
               float cost=float(mu*(tokens-job[x].tok)*job[x].fee);
               edges.push_back({best-cost,cost,k==n?0.f:Bad,head[p],next[i],(uint16_t)x,(uint16_t)i});
               next[i]=int(edges.size())-1;
            }
         }
         copy_n(next,live.cut.size(),head);
      }
      if(head[0]==-1)return false;
      offset[n+1]=int(edges.size());
      if(close){
         graph.states=edges.size();
         float lo=0,hi=100000;
         for(int round=0;round<o.tangent;round++){
            int choose=-1;float top=Bad;
            for(int e=head[0];e>=0;e=edges[e].link){
               if(edges[e].prefix>top)choose=e,top=edges[e].prefix;
               Seq p(n);int t=e;
               for(int i=n-1;i>=0;i--){if(t<0){p.clear();break;}p[i]=edges[t].task;t=winner[t];}
               if(!p.empty())keep(p);
            }
            if(choose<0||n<2)return false;
            int sum=0;
            for(int e=choose;winner[e]>=0;e=winner[e])sum+=arc[edges[winner[e]].task][edges[e].task].gain;
            float actual=float(sum)/(n-1);
            if(o.diag)fprintf(stderr,"tangent t=%.4f z=%.2f x=%.2f value=%.9f\n",sec(),expected,actual,points(bestSol));
            if(sec()>=end-.013||round+1>=o.tangent||fabsf(actual-expected)<50)break;
            if(actual<expected)hi=expected,lo=max(lo,actual);
            else lo=expected,hi=min(hi,actual);
            expected=.5f*(lo+hi);
            norm=1.e4/max(1.,Q+double(expected)*(n-1));
            for(int x=0;x<n;x++)for(int y=0;y<n;y++)
               score[x][y]=norm*arc[x][y].gain-.02f*arc[x][y].risk;
            for(int k=2;k<=n;k++){
               if(sec()>end-.004)return true;
               for(int i=offset[k];i<offset[k+1];i++){
                  Edge& e=edges[i];float top=Bad;
                  for(int t=e.begin;t>=0;t=edges[t].link){
                     Edge& b=edges[t];float w=b.prefix+score[b.task][e.task];
                     if(w>top)top=w,winner[i]=t;
                  }
                  e.prefix=top-e.cost;
               }
            }
         }
         return true;
      }
      long mass=0,safe=0;
      for(int k=n;k>0;k--){
         if(sec()>end)return false;
         float slice[MaxWidth];fill_n(slice,graph.row[k].cut.size(),Bad);
         float sum=Bad;
         for(int i=offset[k];i<offset[k+1];i++){
            Edge& e=edges[i];
            if(e.external<Bad*.5f)continue;
            float val=e.prefix+e.external;
            slice[e.dest]=max(slice[e.dest],val);sum=max(sum,val);++safe;
            if(k==1)continue;
            float w=e.external-e.cost;
            for(int t=e.begin;t>=0;t=edges[t].link){
               Edge& h=edges[t];h.external=max(h.external,w+score[h.task][e.task]);
            }
         }
         if(k==n)continue;
         auto& layer=graph.core[k];layer.clear();
         for(int i=0;i<int(graph.row[k].cut.size());i++)if(slice[i]>sum-o.aperture){
            layer.push_back({graph.row[k].cut[i],slice[i]});
         }
         if(int(layer.size())>max(o.spread,o.retain)){
            nth_element(layer.begin(),layer.begin()+max(o.spread,o.retain),layer.end(),[](const Anchor&x,const Anchor&y){return x.weight>y.weight;});
            layer.resize(max(o.spread,o.retain));
         }
         sort(layer.begin(),layer.end(),[](const Anchor&x,const Anchor&y){return x.weight>y.weight;});
         mass+=layer.size();
      }
      if(o.diag)fprintf(stderr,"dual t=%.5f edges=%zu safe=%ld mass=%ld\n",sec(),edges.size(),safe,mass);
      return true;
   }
};

void expand(const Cover& c,const Options&o,float expected,double end) {
   if(o.keep>0)for(int k=1;k<n;k++){
      auto& layer=core[k];
      vector<Anchor> tmp;tmp.reserve(layer.size());
      for(auto &v:layer){
         if(row[k].add(v.cut))tmp.push_back(v);
         else{
            int p=row[k].find(v.cut);
            if(p>=0)tmp[p].weight+=v.weight;
         }
      }
      total+=tmp.size();
      if(int(tmp.size())>o.spread){
         nth_element(tmp.begin(),tmp.begin()+o.spread,tmp.end(),[](const Anchor&a,const Anchor&b){return a.weight>b.weight;});
         tmp.resize(o.spread);
      }
      sort(tmp.begin(),tmp.end(),[](const Anchor&a,const Anchor&b){return a.weight>b.weight;});
      layer.swap(tmp);
   }
   if(o.dual){
      auto p=make_unique<Dual>();bool ok=p->compute(*this,o,c,expected,end);
      if(ok&&o.retain>0)for(int k=1;k<n;k++){
         auto& level=row[k];auto& layer=core[k];
         level.cut.clear();memset(level.table,0,sizeof(level.table));
         for(int j=0;j<min(o.retain,int(layer.size()));j++)level.add(layer[j].cut);
      }
      if(o.diag&&!ok)fprintf(stderr,"incomplete dual t=%.6f\n",sec());
   }
   for(int i=0;i<o.spread;i++){
      if(sec()>end)break;
      for(int k=1;k<n;k++)if(i<int(core[k].size())){
         auto q=core[k][i].cut;
         for(int a=0;a<c.m;a++)for(int dx:{-1,1}){
            extra+=insert(c,q,a,k,dx);
            if(i>=o.squares)continue;
            int s=q.p[a]+dx;
            if(s<0||s>c.l[a])continue;
            q.p[a]=s;
            for(int b=a+1;b<c.m;b++)for(int dy:{-1,1}) {
               int t=q.p[b]+dy;
               if(t<0||t>c.l[b])continue;
               q.p[b]=t;
               int level=k+dx+dy;
               if(level>=1&&level<n)extra+=row[level].add(q);
               q.p[b]-=dy;
            }
            q.p[a]-=dx;
         }
      }
   }
}
void project(const Potential&d,routing::transport::Support& b,Schedule& f,const Options&o,float expected,double end) {
   if(sec()>end-.03)return;
   auto dual=make_unique<Dual>();bool ok=dual->compute(*this,o,*d.cover,expected,end);
   if(!ok){if(o.diag)fprintf(stderr,"no projection t=%.5f\n",sec());return;}
   if(o.torque!=0)twist(d,f,o);
   total=0;
   for(int k=1;k<n;k++){
      auto& layer=core[k];auto& list=row[k];if(layer.empty())continue;
      if(o.retain>0){
         list.cut.clear();memset(list.table,0,sizeof(list.table));
         for(int i=0;i<min(int(layer.size()),o.retain);i++)list.add(layer[i].cut);
         total+=list.cut.size();
      }
      auto& net=b.network[d.reverse?n-k:k];
      if(o.sticky)for(int i=0;i<min({int(layer.size()),o.sticky,180});i++){
         auto q=layer[i].cut;net.put(d.reverse?d.cover->flip(q):q);
      }
      auto& s=b.layer[d.reverse?n-k:k];float base=layer[0].weight;
      for(int a=0;a<d.m;a++){
         float odds[R];int len=d.l[a];fill_n(odds,len+1,-o.capgap);
         for(auto& p:layer){
            int j=d.reverse?len-p.cut.p[a]:p.cut.p[a];
            odds[j]=max(odds[j],p.weight-base);
         }
         for(int i=1;i<=len;i++)odds[i]=max(odds[i],odds[i-1]-o.fall);
         for(int i=len-1;i>=0;i--)odds[i]=max(odds[i],odds[i+1]-o.fall);
         s.offset+=o.force*odds[len];
         for(int i=0;i<len;i++){
            int x=d.at[a][i];s.value[x]+=o.force*(odds[i]-odds[len]);s.move[x]+=o.force*(odds[i+1]-odds[i]);
         }
      }
   }
   if(o.sticky)b.interlock(d);
}
void twist(const Potential&d,Schedule&f,const Options&o) {
   auto surface=make_unique<float[][D]>(D);
   for(int k=1;k<n;k++){
      auto& layer=core[k];if(layer.empty())continue;
      float top=layer[0].weight;
      for(auto& point:layer){
         if(point.weight<top-o.capgap)break;
         int id[K];auto q=d.reverse?d.cover->flip(point.cut):point.cut;
         for(int a=0;a<d.m;a++)id[a]=d.id(a,q.p[a]);
         for(int a=0;a<d.m;a++){
            auto cell=surface[id[a]];
            float w=point.weight-top+o.capgap;
            for(int b=0;b<a;b++)cell[id[b]]=max(cell[id[b]],w);
         }
      }
   }
   for(int a=0;a<d.m;a++)for(int b=0;b<a;b++){
      int u[R],v[R];int la=d.l[a],lb=d.l[b];
      for(int i=0;i<=la;i++)u[i]=d.id(a,i);
      for(int j=0;j<=lb;j++)v[j]=d.id(b,j);
      for(int i=0;i<=la;i++)for(int j=0;j<=lb;j++){
         auto& x=surface[u[i]][v[j]];
         if(i)x=max(x,surface[u[i-1]][v[j]]-o.fall);
         if(j)x=max(x,surface[u[i]][v[j-1]]-o.fall);
      }
      for(int i=la;i>=0;i--)for(int j=lb;j>=0;j--){
         auto& x=surface[u[i]][v[j]];
         if(i<la)x=max(x,surface[u[i+1]][v[j]]-o.fall);
         if(j<lb)x=max(x,surface[u[i]][v[j+1]]-o.fall);
         surface[v[j]][u[i]]=x;
      }
   }
   for(int x=0;x<n;x++){
      int a=d.axis[x],nx=d.id(a,d.rank[x]+1);
      for(int b=0;b<d.m;b++)if(b!=a){
         int last=d.id(b,d.l[b]);
         float z=o.torque*(surface[x][last]-surface[nx][last]);
         f.base[x]+=z;
         for(int j=0;j<d.l[b];j++){
            int y=d.at[b][j];
            f.debit[x][y]+=o.torque*(surface[x][y]-surface[nx][y])-z;
         }
      }
   }
}

   void take(const Potential& d,const Forest& forest){
      if(d.opt.keep){sampleCloud(d,forest);return;}
      for(int k=1;k<n;k++){
         int u=d.reverse?n-k:k;
         for(int t=forest.start[k];t<forest.stop[k];t++){
            Cut q=forest.node[t].q;
            total+=row[u].add(d.reverse?d.cover->flip(q):q);
         }
      }
      if(d.opt.meet<=0)return;
      for(int k=n-2;k>n/2;k-=max(4,n/9)){
         int size=forest.stop[k]-forest.start[k];
         for(int j=0;j<min(size,7);j++){
            int z=forest.start[k]+j*size/min(size,7);
            Ray r;
            r.lo=d.reverse?n-k:k;r.hi=r.lo;
            while(z>=0){
               const auto& p=forest.node[z];
               r.path.push_back(d.reverse?d.cover->flip(p.q):p.q);
               z=p.parent;
            }
            if(r.path.size()<6)continue;
            if(d.reverse)r.hi+=int(r.path.size())-1;
            else{r.lo-=int(r.path.size())-1;reverse(r.path.begin(),r.path.end());}
            paths[d.reverse].push_back(move(r));
         }
      }
   }
   void close(const Cover& c,int quota,double end){
      if(paths[0].empty()||paths[1].empty())return;
      for(int t=0;t<quota;t++){
         if(sec()>=end)return;
         int a=t%4==2,b=t%4!=3;
         const auto& x=paths[a][(uint32_t(t)*0x904683f1u)%paths[a].size()];
         const auto& y=paths[b][(uint32_t(t+31)*0x923ab0c5u)%paths[b].size()];
         int width=7;
         for(int i=x.lo;i<=x.hi;i++){
            auto& p=x.path[i-x.lo];
            for(int j=max(y.lo,i-width);j<=min(y.hi,i+width);j++){
               auto& r=y.path[j-y.lo];Cut lo=p,hi=r;int k=0;
               for(int h=0;h<c.m;h++){
                  if(lo.p[h]>hi.p[h])swap(lo.p[h],hi.p[h]);
                  k+=lo.p[h];
               }
               if(k==min(i,j)||k<=0||i+j-k>=n)continue;
               extra+=row[k].add(lo);extra+=row[i+j-k].add(hi);
            }
         }
      }
   }
   struct Energy{float value[K];};
   void solve(const Cover& c,float expected,double end){
      if(sec()>=end-.012)return;
      row[0].add({});row[n].add(c.flip({}));
      int offset[N]{};
      for(int k=1;k<=n;k++)offset[k]=offset[k-1]+int(row[k-1].cut.size());
      vector<uint8_t> prev(size_t(offset[n]+1)*K,255);
      vector<Energy> old(MaxWidth),now(MaxWidth);
      auto val=make_unique<float[][N]>(N);
      double d0=max(1.,Q+double(expected)*(n-1));
      for(int x=0;x<n;x++)for(int y=0;y<n;y++)val[x][y]=float(1.e4*arc[x][y].gain/d0-.02*arc[x][y].risk);
      double mu=1.e4*invB;
      for(int k=1;k<=n;k++){
         if(sec()>=end-.003)return;
         for(int i=0;i<int(row[k].cut.size());i++){
            Cut q=row[k].cut[i];int tail[K];I64 tok=0;
            for(int j=0;j<c.m;j++){
               tail[j]=q.p[j]?c.at[j][q.p[j]-1]:n;
               if(tail[j]!=n)tok+=prefix[tail[j]];
            }
            for(int a=0;a<c.m;a++){
               int x=tail[a];now[i].value[a]=Bad;
               if(x==n||Lo[x]>=k||Hi[x]<k-1)continue;
               --q.p[a];
               int u=row[k-1].find(q);
               if(u>=0)for(int y:pre[x])if(q.p[c.axis[y]]<=c.idx[y]){u=-1;break;}
               if(u>=0){
                  int from=K;float best=Bad;
                  if(k==1)best=0;
                  else for(int b=0;b<c.m;b++){
                     if(old[u].value[b]<Bad/2)continue;
                     int y=b==a?c.at[a][q.p[a]-1]:tail[b];
                     float score=old[u].value[b]+val[y][x];
                     if(score>best)best=score,from=b;
                  }
                  if(best>Bad/2){
                     now[i].value[a]=best-float(mu*(tok-job[x].tok)*job[x].fee);
                     prev[(offset[k]+i)*K+a]=from;
                     states++;
                  }
               }
               ++q.p[a];
            }
         }
         old.swap(now);
      }
      for(int j=0;j<c.m;j++)if(old[0].value[j]>Bad/2){
         Cut q=row[n].cut[0];int a=j;Seq p(n);
         for(int k=n;k>0;k--){
            int i=row[k].find(q);
            if(i<0||a>=c.m||!q.p[a]){p.clear();break;}
            p[k-1]=c.at[a][--q.p[a]];
            a=prev[(offset[k]+i)*K+a];
         }
         if(!p.empty())keep(p);
      }
   }
   I64 prefix[N]{};
   void initialize(const Cover& c){
      for(int a=0;a<c.m;a++){
         I64 sum=0;for(int j=0;j<c.l[a];j++){int x=c.at[a][j];prefix[x]=sum+=job[x].tok;}
      }
   }
};


static void rescue(){
   int count[N],done[N]{};
   for(int i=0;i<n;i++)count[i]=int(pre[i].size());
   Seq order;
   for(int k=0;k<n;k++){
      int best=-1;
      for(int x=0;x<n;x++)if(!done[x]&&!count[x]&&Lo[x]<=k){
         if(best<0||Hi[x]<Hi[best]||(Hi[x]==Hi[best]&&flip(job[x],job[best])>0))best=x;
      }
      if(best<0||Hi[best]<k)return;
      done[best]=1;order.push_back(best);
      for(int y:post[best])--count[y];
   }
   keep(order);
}
static void search(const Options& o,double end){
   Cover c;
   if(!c.build())return;
   auto graph=make_unique<Ledger>();graph->initialize(c);
   unique_ptr<Potential> model[2];
   unique_ptr<Forest> previous;
   int rounds=clamp(o.passes,1,9),count=0;
   double sum=0;
   double startD=o.expected;
   auto estimate=[&](){return startD!=o.expected?startD:(count?sum/count:o.expected);};
   double stop=end-min(.16*(end-sec()),double(o.freeEnd));
   for(int phase=0;phase<rounds;phase++){
      double t=sec();if(t>stop-.064)break;
      double until=t+(stop-t)/(rounds-phase);
      int reverse=(phase+o.reverse)&1;
      if(!model[reverse]){
         model[reverse]=make_unique<Potential>();
         model[reverse]->init(c,reverse,o);
         // A slow machine may consume the phase's entire allocation while
         // pricing.  Initialization observes the global search reserve.
         if(!model[reverse]->build(stop-.120))break;
         double ready=sec();
         if(ready>until-.095)until=min(stop,ready+(stop-ready)/(rounds-phase));
         if(o.assignment!=0){
            auto market=make_unique<Assignment>();
            market->install(*model[reverse],o);
         }
      }
      auto& d=*model[reverse];
      auto f=make_unique<Schedule>(d.cold);
      if(o.adapt>0&&startD!=o.expected){
         double derivative=1.e4/(Q+startD*(n-1))-1.e4/d.d0;
         for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            auto e=reverse?arc[j][i]:arc[i][j];
            f->gain[i][j]+=float(derivative*(e.gain-startD));
         }
      }
      auto support=make_unique<Support>();
      if(previous&&!previous->node.empty()){
         auto calibration=make_unique<Calibration>();
         calibration->fit(d,*f,*previous,o);
         support->fill(d,*previous,o);
         if(o.refresh>0&&phase>=o.refresh&&!o.keep)graph->project(d,*support,*f,o,estimate(),until-.180);
         if(o.clusters)support->learn(d,*f,*previous,o);
      }else{
         f->linear=o.first;
         for(int i=0;i<n;i++)f->base[i]+=o.first*d.expectedRank[i];
      }
      f->compile(d);
      auto samples=make_unique<Forest>();
      auto stage=make_unique<Explore>();
      double now=sec();
      if(!previous||(o.curvature==0&&o.hist==0&&!o.clusters))stage->run<false>(d,*f,o,*samples,nullptr,until);
      else stage->run<true>(d,*f,o,*samples,support.get(),until);
      sum+=stage->amount;count+=stage->samples;
      if(o.adapt>0&&stage->samples>0){
         double actual=stage->amount/stage->samples;
         double diam=fabs(actual-startD)*(n-1)/(Q+startD*(n-1));
         if(diam>=o.trigger||startD!=o.expected)startD=clamp((1-o.adapt)*startD+o.adapt*actual,1000.,100000.);
         else if(phase+1==rounds)startD=sum/count;
         if(o.diag)fprintf(stderr,"slope x=%.2f d=%.2f\n",actual,startD);
      }
      previous.reset();
      if(sec()<end-.026){
         samples->harvest(d,stage->trace,stage->offset,stage->depth);
         graph->take(d,*samples);previous=move(samples);
      }
      if(o.trace||o.diag)fprintf(stderr,"phase %d end=%.5f setup=%.5f depth=%d work=%ld attempt=%ld admit=%ld cuts=%d nodes=%zu points=%.10f\n",
         phase,sec(),now-t,stage->depth,stage->work,stage->attempt,stage->admit,graph->total,
         previous?previous->node.size():0,points(bestSol));
   }
   if(!o.trace)model[0].reset();
   model[1].reset();previous.reset();
   if(o.freeEnd>0&&sec()<end-.02){
      if(o.keep>0||o.dual)graph->expand(c,o,estimate(),sec()+o.firstTime*(end-sec()));
      if(o.diag)fprintf(stderr,"layers t=%.6f total=%d extra=%d\n",sec(),graph->total,graph->extra);
      if(o.meet>0)graph->close(c,int(o.meet),sec()+.17*(end-sec()));
      if(o.tangent){
          auto finish=make_unique<Ledger::Dual>();
          bool got=finish->compute(*graph,o,c,estimate(),end,true);
          finish.reset();
          if(!got&&sec()<end-.024)graph->solve(c,estimate(),end);
      }else graph->solve(c,estimate(),end);
      if(o.trace||o.diag)fprintf(stderr,"ledger states=%d extra=%d end=%.5f points=%.10f\n",graph->states,graph->extra,sec(),points(bestSol));
   }
   if(o.trace&&model[0]&&valid()){
      Statement stats;stats.inspect(*model[0],ans);stats.show(*model[0]);
   }
}
static void configure(Options& o,int argc,char** argv){
#ifndef FINAL_BUILD
   for(int i=5;i<argc;i++){
      string s=argv[i];auto pos=s.find('=');if(pos==string::npos)continue;
      float v=atof(s.c_str()+pos+1);s.resize(pos);
#define OP(X) if(s==#X){o.X=v;continue;}
      OP(adapt) OP(trigger) OP(tangent) OP(torque) OP(sticky) OP(surge) OP(refresh) OP(force) OP(fall) OP(capgap) OP(retain) OP(dual) OP(firstTime) OP(aperture) OP(keep) OP(spread) OP(squares) OP(diag) OP(passes) OP(iters) OP(reverse) OP(width) OP(trace) OP(rounds) OP(lag) OP(sample)
      OP(price) OP(thermal) OP(edgeT) OP(proj) OP(ent) OP(fit)
      OP(alpha) OP(beta) OP(pair) OP(gamma) OP(center)
      OP(look) OP(open) OP(gate) OP(first) OP(delay)
      OP(contact) OP(tether) OP(chronology) OP(protect)
      OP(floorT) OP(weight) OP(hist) OP(ridge) OP(curvature)
      OP(freeEnd) OP(meet) OP(expected) OP(useArc) OP(strength) OP(vectorized)
      OP(transport) OP(range)
      OP(clusters) OP(metric) OP(amplitude) OP(persistence)
      OP(assignment) OP(symmetric) OP(sink) OP(balance)
#undef OP
   }
#endif
}
}
}
#ifndef CHECK_BUILD
int main(int argc,char** argv){
   using namespace routing;using namespace routing::transport;
   double end=argc>2?atof(argv[2]):4.12;
   if(!(end>0&&end<=4.12))end=4.12;
   AstraTextReader input;
   if(!input.load()||!input.finish())return 2;
   Options o;
   configure(o,argc,argv);
   try{search(o,end);}catch(const bad_alloc&){}
   if(!valid())rescue();
   if(o.trace)fprintf(stderr,"record %.7f %.10f\n",sec(),points(bestSol));
   return writeBest()?0:1;
}
#endif

#elif ASTRA_PART == 4



#include <bits/stdc++.h>
using namespace std;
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
 // Call only after the last expected token, including the warm order if any.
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
 bool seed(){
    Seq v(n);
    for(int&x:v){
       if(!number(x,1,n,false,true))return false;
       --x;
    }
    if(!finish()||eval(v).bill>capB)return false;
    keep(v);return valid();
 }
};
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
    int lo[M],hi[M],bydue[M],byratio[M];
    Load a[M];
    int feeRank[M];
    bool rev;
    U salt[M];
    double tbar,fbar;
    double mass[M],skew[M],slope[M],start[M],cumul[M],integ[M],unpriced[M],scale;
    I64 smith;
    float horizon;
    double D,tauBase;
    alignas(64) float pen[M][M],arcValue[M][M];
    alignas(64) double arcK[M][M],arcT[M][M],expt[M][M],fo[M][M],ba[M][M];
    alignas(64) float u[M][M],late[M][M];
    double price[M],zPrice[M],occ[M],minPen[M],maxGain[M],tau,eta;
    double expBill,expGain,fit;
    double cutoff;
    int length[M];
    int active[M][M];
    int validCount;
    // H'' is the Smith-sorted load slope. Extend linearly at the endpoints.
    double H(double t)const{
       if(t<=0)return 0;
       int q=upper_bound(start,start+n+1,t)-start-1;
       double dx=t-start[q];
       return integ[q]+dx*(cumul[q]+.5*dx*(q<n?slope[q]:0));
    }
    double loss(int j,double s)const{
        return max(0.,(H(s+mass[j])-H(s)-skew[j]*s-unpriced[j])*scale);
    }
    float grid[M][M];
    inline float charge(int j,float s)const {
        int a=int(s);
        return grid[a][j]+(s-a)*(grid[a+1][j]-grid[a][j]);
    }
    Link edge(int a,int b)const{return rev?arc[b][a]:arc[a][b];}
    // A basic cut for an arbitrary path. Define A(x) as the sum of
    // absolute determinants against all singleton tasks. For one
    // compressed arc x->y the increment of the lower bound for 2C
    // is det(x,y)+A(x)+A(y)-A(x+y), or zero if left uncompressed.
    I64 seg[M][M]{};
    double fieldShare=.42,chargeShare=.0;
    void pairTable(){
       int r[M];iota(r,r+n,0);
       sort(r,r+n,[](int i,int j){return flip(job[i],job[j])>0;});
       Load cum[M]{};for(int i=0;i<n;i++)cum[i+1]=cum[i]+job[r[i]];
       auto distance=[&](Load x){
           int l=0,h=n;
           while(l<h){int i=(l+h)/2;if(flip(job[r[i]],x)>0)l=i+1;else h=i;}
           return flip(cum[l],x)+flip(x,cum[n]-cum[l]);
       };
       I64 z[M];for(int i=0;i<n;i++)z[i]=distance(job[i]);
       for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
          seg[i][j]=max<I64>(0,z[i]+z[j]-distance(job[i]+job[j])-flip(job[i],job[j]));
       }
    }
    inline double chargePair(int i,int j)const{
       return (rev?seg[j][i]:seg[i][j])*(.25*D*invB);
    }
    void addPrice(){
       if(!fieldShare)return;
       for(int i=0;i<n;i++){
          for(int j=0;j<n;j++)if(arcValue[i][j]>-1.e8)arcValue[i][j]-=fieldShare*eta*chargePair(i,j);
          minPen[i]*=(1.-fieldShare);
       }
       for(int t=0;t<n;t++)for(int j=0;j<n;j++)pen[t][j]*=(1.-fieldShare);
    }
    inline double truePrice(int last,int j,float load) const{
       return (1.-chargeShare)*charge(j,load)+(chargeShare-fieldShare)*chargePair(last,j);
    }

    void offer(Seq order){
        if(rev)reverse(order.begin(),order.end());
        keep(order);
    }
    void init(bool reverseFlag,double target=0){
        rev=reverseFlag;
        tbar=fbar=0; validCount=0;
        for(int i=0;i<n;i++){
            a[i]=job[i];if(rev)swap(a[i].tok,a[i].fee);
            lo[i]=rev?n-1-Hi[i]:Lo[i];hi[i]=rev?n-1-Lo[i]:Hi[i];
            tbar+=a[i].tok;fbar+=a[i].fee;
            bydue[i]=byratio[i]=i;
            salt[i]=U(rng())<<32 | rng();
        }
        sort(bydue,bydue+n,[&](int i,int j){return hi[i]<hi[j];});
        sort(byratio,byratio+n,[&](int i,int j){return flip(a[i],a[j])>0;});
        tbar=max(1.e-4,tbar/n);fbar=max(1.e-4,fbar/n);
        smith=fixedBill;
        start[0]=cumul[0]=integ[0]=0;
        I64 tok=0;
        for(int k=0;k<n;k++){
            int i=byratio[k];feeRank[i]=k;
            smith+=tok*a[i].fee;tok+=a[i].tok;
            mass[i]=.5*(a[i].tok/tbar+a[i].fee/fbar);
            skew[i]=.5*(a[i].tok/tbar-a[i].fee/fbar);
            slope[k]=skew[i]/mass[i];
            double v=mass[i];
            start[k+1]=start[k]+v;
            cumul[k+1]=cumul[k]+skew[i];
            integ[k+1]=integ[k]+v*(cumul[k]+.5*skew[i]);
            unpriced[i]=integ[k+1]-integ[k]-skew[i]*start[k];
        }
        horizon=start[n];
        double g=0;
        for(int i=0;i<n;i++){
            int hiG=0;
            for(int j=0;j<n;j++)if(i!=j)hiG=max(hiG,edge(i,j).gain);
            g+=hiG;
        }
        D=target>0?target:max(1.,Q+.92*g);
        scale=2*tbar*fbar*D*invB;
        for(int i=0;i<n;i++){
            minPen[i]=1.e100;
            for(int t=0;t<=n+1;t++){
               grid[t][i]=float(loss(i,t));
               pen[t][i]=float(loss(i,start[min(t,n)]));
            }
        }
        for(int t=0;t<n;t++){
            length[t]=0;
            for(int j=0;j<n;j++)if(lo[j]<=t&&t<=hi[j]){
                active[t][length[t]++]=j;
                minPen[j]=min(minPen[j],double(pen[t][j]));
            }
        }
        vector<double> gaps;
        for(int i=0;i<n;i++){
            vector<float> temp;
            for(int j=0;j<n;j++){
                Link e=edge(i,j);
                float w=float(e.gain-rho*D*e.risk);
                if(i==j||lo[i]+1>hi[j]||lo[j]>hi[i]+1||(rev?succs[i][j]:preds[i][j])||(rev?(preds[i]&succs[j]).any():(succs[i]&preds[j]).any()))w=-1.e9;
                arcValue[i][j]=w;
                if(w>-1.e8){
                    int t=min(hi[i],max(lo[i],max(lo[j]-1,min(hi[j]-1,(feeRank[i]+feeRank[j])/2))));
                    temp.push_back(w-.25*(pen[t][i]+pen[t+1][j]-minPen[i]-minPen[j]));
                }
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
    // In a feasible interval matching over [t,n), removing an eligible job
    // assigned to t preserves feasibility iff it ends no later than the first
    // saturated deadline. Intervals strictly to the right are unaffected.
    inline int gate(const Mask&m,int t)const{
        int passed=0;
        for(int j=0;j<n;j++){
            int x=bydue[j];
            if(m.has(x)&&hi[x]==t+passed++)return hi[x];
        }
        return n-1;
    }
    void seed(){
        for(int scheme=0;scheme<5;scheme++){
            Mask m;for(int i=0;i<n;i++)m.set(i);
            Seq p; p.reserve(n);double s=0;
            for(int t=0;t<n;t++){
                int z=gate(m,t),pick=-1;
                double best=1.e100;
                for(int x=0;x<length[t];x++){
                    int j=active[t][x]; if(!m.has(j)||hi[j]>z)continue;
                    bool ok=true;for(int v:(rev?post[j]:pre[j]))if(m.has(v)){ok=false;break;}if(!ok)continue;
                    double merit=feeRank[j];
                    if(scheme==1)merit=(pen[t][j]-pen[t+1][j]);
                    if(scheme==2)merit=feeRank[j]-n*.1/(hi[j]+1-t);
                    if(scheme==3)merit=pen[t][j]-minPen[j]+.1*(feeRank[j]-t)-2*(pen[t+1][j]-pen[t][j]);
                    if(scheme==4)merit=feeRank[j]+.25*hi[j];
                    if(merit<best)best=merit,pick=j;
                }
                if(pick<0)return;
                m.reset(pick);p.push_back(pick);s+=mass[pick];
            }
            offer(move(p));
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
                double z=-eta*(pen[t][j]-minPen[j])/tau;
                expt[t][j]=exp(max(-180.,z));
            }
        }
    }
    static inline void addScaled(double* __restrict__ a,const double* __restrict__ b,double v,int count){
        for(int i=0;i<count;i++)a[i]+=v*b[i];
    }
    bool fb(bool finish,double pressure){
        if(sec()>cutoff)return false;
        objective=-accumulate(price,price+n,0.)/tau;
        for(int i=0;i<n;i++)zPrice[i]=exp(clamp(price[i]/tau,-130.,130.));
        for(int t=0;t<n;t++){
            auto f=fo[t];double z=0;
            if(t){
                fill_n(f,n,0.);
                for(int r=0;r<length[t-1];r++){
                    int i=active[t-1][r];
                    if(fo[t-1][i]>1.e-18)addScaled(f,arcK[i],fo[t-1][i],n);
                }
            }else fill_n(f,n,1.);
            for(int r=0;r<length[t];r++){
                int i=active[t][r];double x=f[i]*expt[t][i]*zPrice[i];
                f[i]=x;z=max(z,x);
            }
            if(z<1.e-250)return false;objective+=log(z);
            z=1./z;
            for(int r=0;r<length[t];r++)f[active[t][r]]*=z;
        }
        if(sec()>cutoff)return false;
        double finalMass=0;for(int h=0;h<length[n-1];h++)finalMass+=fo[n-1][active[n-1][h]];objective+=log(finalMass);fill_n(occ,n,0.);
        expBill=0;
        if(finish)fill_n(late[n],n,0.);
        alignas(64) double massleft[M]{};
        for(int t=n-1;t>=0;t--){
            auto b=ba[t];double z=0;
            if(t+1<n){
                fill_n(b,n,0.);
                for(int r=0;r<length[t+1];r++){
                    int j=active[t+1][r];
                    double q=ba[t+1][j]*expt[t+1][j]*zPrice[j];
                    if(q>1.e-18)addScaled(b,arcT[j],q,n);
                }
            }else fill_n(b,n,1.);
            double total=0;
            for(int r=0;r<length[t];r++){
                int i=active[t][r];z=max(z,b[i]);total+=fo[t][i]*b[i];
            }
            if(z<1.e-240||total<1.e-240)return false;
            z=1./z;
            if(finish)fill_n(u[t],n,-1.e20f);
            for(int r=0;r<length[t];r++){
                int i=active[t][r];
                double prob=fo[t][i]*b[i]/total;
                occ[i]+=prob;
                expBill+=prob*pen[t][i];
                b[i]*=z;
                if(finish){
                    u[t][i]=price[i]+eta*minPen[i]+tau*log(max(b[i],1.e-66));
                    massleft[i]+=prob;
                }
            }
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
    alignas(64) double overlap[M][M];double normalize=1.;
    // Balance one-edge occupancy projected over overlapping positions.
    // A balanced static orientation supplies both endpoint prices for the
    // dual of the whole path. This remains a guiding relaxation.
    void pairPrior(){
        if(!normalize||n<3)return;
        for(int i=0;i<n;i++)fill_n(overlap[i],n,0.);
        for(int t=0;t+1<n;t++){
            for(int r=0;r<length[t];r++){
                int j=active[t][r];double a=expt[t][j];
                if(a>1.e-15)addScaled(overlap[j],expt[t+1],a,n);
            }
        }
        double row[M]{},col[M]{},tot[M],logn=log(double(n));
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            double z=exp((price[i]+price[j])/tau);
            overlap[i][j]*=arcK[i][j]*z;
        }
        // Dummy endpoints account for the possibly very different quality
        // of beginning/ending a task instead of connecting it to another.
        for(int i=0;i<n;i++){
            double z=exp(price[i]/tau);
            overlap[i][n]=expt[n-1][i]*z;
            overlap[n][i]=expt[0][i]*z;
        }
        overlap[n][n]=0;
        for(int r=0;r<14;r++){
           fill_n(tot,n+1,0.);
           for(int i=0;i<=n;i++){
               auto f=overlap[i];double s=0;
               for(int j=0;j<=n;j++)s+=f[j];
               s=1./max(1.e-130,s);row[i]+=log(s);
               for(int j=0;j<=n;j++)tot[j]+=f[j]*=s;
           }
           for(int j=0;j<=n;j++){tot[j]=1./max(1.e-130,tot[j]);col[j]+=log(tot[j]);}
           for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)overlap[i][j]*=tot[j];
        }
        for(int i=0;i<n;i++)price[i]+=normalize*tau*(row[i]+col[i]);
        double mean=accumulate(price,price+n,0.)/n;
        for(int i=0;i<n;i++)price[i]=clamp(price[i]-mean,-110*tau,110*tau);
    }

    // Convex dual: log Z(y)-sum y. The derivatives are job occupancies minus
    // one. A diagonal secant preconditioner accelerates rare assignments.
    double objective=0;
    bool solveField(double beta,double temp,double q,int iterations,double last){
        eta=beta;tau=tauBase*temp;cutoff=last;addPrice();
        matrix();
        for(int i=0;i<n;i++){
            double z=0;for(int t=lo[i];t<=hi[i];t++)z+=expt[t][i];
            price[i]=-tau*log(max(1.e-12,z));
        }
        pairPrior();
        constexpr int K=7;
        struct Pair {double s[M],y[M],r,alpha;};
        Pair h[K];int hist=0;
        double prevObj=1.e50,best=1.e60,chosen[M]{},lastX[M]{},lastG[M]{},step[M]{};
        double dot=0,gn=0,diag[M],x[M],g[M],direction[M],length=1.;
        auto inner=[](const double*a,const double*b){
            double v=0;for(int i=0;i<n;i++)v+=a[i]*b[i];return v;
        };
        for(int k=0;k<iterations;k++){
            if(!fb(false,q))return false;
            if(objective<best){best=objective;copy(price,price+n,chosen);}
            for(int i=0;i<n;i++){
                x[i]=price[i]/tau;g[i]=occ[i]-1.;
                double v=max(1.e-16,occ[i]);
                diag[i]=fabs(g[i])<.001?1.:clamp(log(v)/g[i],.005,24.);
            }
            if(k&&objective>prevObj+1.e-4*length*dot+1.e-7){
                length*=clamp(-.5*dot*length/max(1.e-14,objective-prevObj-length*dot),.08,.50);
                for(int i=0;i<n;i++)price[i]=(lastX[i]+length*step[i])*tau;
                continue;
            }
            if(k){
                auto&z=h[hist%K];double a=0;
                for(int i=0;i<n;i++){
                    z.s[i]=x[i]-lastX[i];z.y[i]=g[i]-lastG[i];a+=z.s[i]*z.y[i];
                }
                if(a>1.e-12){z.r=1./a;hist++;}else hist=0;
            }
            if(fit<.0002)break;
            int low=max(0,hist-K);
            copy(g,g+n,direction);
            for(int l=hist-1;l>=low;l--){
                auto&o=h[l%K];o.alpha=inner(o.s,direction)*o.r;
                for(int i=0;i<n;i++)direction[i]-=o.alpha*o.y[i];
            }
            double scale=.5;
            if(hist){
                auto&o=h[(hist-1)%K];double z=0;
                for(int i=0;i<n;i++)z+=diag[i]*o.y[i]*o.y[i];
                scale=clamp(1./(z*o.r),.10,1.35);
            }
            for(int i=0;i<n;i++)direction[i]*=diag[i]*scale;
            for(int l=low;l<hist;l++){
                auto&o=h[l%K];double s=o.alpha-inner(o.y,direction)*o.r;
                for(int i=0;i<n;i++)direction[i]+=s*o.s[i];
            }
            double mean=accumulate(direction,direction+n,0.)/n;
            for(int i=0;i<n;i++){
                lastX[i]=x[i];lastG[i]=g[i];
                step[i]=clamp(x[i]+mean-direction[i],-115.,115.)-x[i];
                price[i]=(x[i]+step[i])*tau;
            }
            dot=inner(g,step);prevObj=objective;length=1.;
        }
        copy(chosen,chosen+n,price);
        return fb(true,q);
    }

};
}

namespace slots {
constexpr int WMAX=5200;
struct Wave: Model {
    // Opportunities in the residual row/column relaxation. Keep a step
    // profile of the best few compatible contacts for each endpoint.
    struct List {
       int sz,id[6];float regret[7];
       float loss(const Mask&m)const{
          for(int i=0;i<sz;i++)if(m.has(id[i]))return regret[i];
          return regret[sz];
       }
       float drop(const Mask&m,int unavailable)const{
          int r=0;
          while(r<sz&&id[r]!=unavailable&&!m.has(id[r]))r++;
          if(r>=sz||id[r]!=unavailable)return 0;
          int s=r+1;
          while(s<sz&&!m.has(id[s]))s++;
          return regret[s]-regret[r];
       }
    } rout[M],rin[M];
    float opp[M][M];
    vector<int> whoOut[M],whoIn[M];
    int degree=3;
    double strength=.25,contact=1.;
    void buildCliff(){
        if(!strength)return;
        for(int i=0;i<n;i++){whoOut[i].clear();whoIn[i].clear();}
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            float g=arcValue[i][j];
            if(g<=0){opp[i][j]=0;continue;}
            int l=max(lo[i],lo[j]-1),r=min(hi[i],hi[j]-1);
            auto tariff=[&](int x){return pen[x][i]+pen[x+1][j];};
            while(l<r){
                int mid=(l+r)>>1;
                if(tariff(mid)<tariff(mid+1))r=mid;else l=mid+1;
            }
            double d=tariff(l)-minPen[i]-minPen[j];
            opp[i][j]=max(0.,g-eta*contact*.5*d);
        }
        for(int i=0;i<n;i++)for(int dir=0;dir<2;dir++){
            pair<float,int> order[M];
            int q=min(n-1,degree);
            for(int k=0;k<n;k++)order[k]={dir?opp[k][i]:opp[i][k],k};
            partial_sort(order,order+q+1,order+n,greater<pair<float,int>>());
            List& ll=dir?rin[i]:rout[i];ll.sz=0;
            for(int k=0;k<q;k++){
                if(order[k].first<1)break;
                int j=order[k].second;
                ll.id[k]=due[j];ll.regret[k]=order[0].first-order[k].first;ll.sz++;
                (dir?whoIn[j]:whoOut[j]).push_back(i);
            }
            ll.regret[ll.sz]=order[0].first-order[ll.sz].first;
        }
    }
    struct Obligation{float out=0,in=0;};
    Obligation prefix(int last,const Mask&m,Obligation h){
       if(last==n||!strength)return h;
       h.out-=rout[last].loss(m);
       for(int j:whoIn[last])if(m.has(due[j]))h.in+=rin[j].drop(m,due[last]);
       return h;
    }
    Obligation nextCharge(int j,const Mask&m,Obligation h){
       if(!strength)return h;
       h.in-=rin[j].loss(m);
       for(int i:whoOut[j])if(m.has(due[i]))h.out+=rout[i].drop(m,due[j]);
       return h;
    }

    Mask need[M];
    int loByte[M],hiByte[M];
    double money,wallet;
    float deploy[M];
    I64 owed,mandatory;
    vector<I64> table;
    inline bool absent(int j,const Mask&m)const{
       for(int k=0;k<(n+63)/64;k++)if(m.x[k]&need[j].x[k])return false;
       return true;
    }
    void obligations(){
       mandatory=0;
       int C=(n+7)/8;
       if(table.empty())table.resize(size_t(n)*C*256);
       auto delta=[&](int u,int v){
          bool forced=rev?preds[u].test(v):succs[u].test(v);
          I64 w=max<I64>(0,-flip(a[u],a[v]));
          if(forced){mandatory+=w;return I64(0);}
          return w;
       };
       for(int j=0;j<n;j++){
          need[j]={};for(int v:(rev?post[j]:pre[j]))need[j].set(due[v]);
          loByte[j]=n+1;hiByte[j]=-1;
          for(int b=0;b<C;b++){
             auto v=&table[(size_t(j)*C+b)*256];v[0]=0;
             for(int k=0;k<8;k++){
                I64 z=8*b+k<n?delta(j,bydue[8*b+k]):0;
                if(z){loByte[j]=min(loByte[j],b);hiByte[j]=b;}
                for(int i=0;i<(1<<k);i++)v[(1<<k)+i]=v[i]+z;
             }
          }
       }
       owed=capB-smith-mandatory;
       money=max(1.,D*owed*invB);wallet=max(1.,D*(capB-smith)*invB);
    }
    inline I64 spend(int j,const Mask&m,int first)const{
       auto h=(const unsigned char*)m.x;
       auto v=table.data()+size_t(j)*((n+7)/8)*256;
       I64 s=0;
       for(int z=max(first,loByte[j]);z<=hiByte[j];z++)s+=v[(z<<8)+h[z]];
       return s;
    }
    double barrier=1.,shape=1.;
    inline float pressureCost(I64 paid,int t)const{
       double u=(t+1.)/n;
       double distance=double(paid)/max<I64>(1,owed)-u;
       double rem=1.032-u;
       double above=max(0.,distance);
       return float(money*eta*barrier*(.37*distance*distance/((.4+u)*rem)+.25*above*above/rem));
    }

    // The projected path measure provides calibrated probabilities of
    // choosing each next job, conditional on the last job and slot.
    // Shift the accumulated exposure by its deviation from the Smith
    // coordinate, propagate the shift through the whole suffix.
    static constexpr int G=16;
    struct alignas(64) Grid {float w[G];};
    float discount=.84f,mix=.5f,step=1.f,cap=9.f;
    float lossMix=0.f,anchor=0.f,absorb=0.f;
    vector<Grid> V;
    inline float interpolate(const Grid&g,float delta) const {
        float h=min(float(G-1),max(0.f,G/2+delta/step));
        int b=min(int(h),G-2);
        return g.w[b]+(h-b)*(g.w[b+1]-g.w[b]);
    }
    inline float bonus(int t,int j,float exposure)const {
        auto&g=V[t*n+j];
        float offset=float(exposure+mass[j]-start[t+1]);
        return mix*float(tau)*(interpolate(g,offset)-anchor*g.w[G/2]);
    }
    bool forecast(double stop){
        if(!mix)return true;
        V.resize(n*n);
        for(int r=0;r<length[n-1];r++)V[(n-1)*n+active[n-1][r]]={};
        alignas(64) Grid projected[M];double base[M];
        for(int t=n-2;t>=0;t--){
           if(!(t&15)&&sec()>stop)return false;
           for(int r=0;r<length[t+1];r++){
              int j=active[t+1][r];
              base[j]=ba[t+1][j]*expt[t+1][j]*zPrice[j];
              auto &f=V[(t+1)*n+j],&q=projected[j];
              float center=float(start[t+1]),bound=max(0.f,float(n-mass[j]));
              float move=float(start[t+1]+mass[j]-start[t+2]);
              for(int x=0;x<G;x++){
                 float delta=(x-G/2)*step;
                 float chargeDiff=pen[t+1][j]-charge(j,clamp(center+delta,0.f,bound));
                 float logWeight=discount*interpolate(f,delta+move)+float(eta/tau)*chargeDiff;
                 q.w[x]=expf(clamp(logWeight,-cap,cap));
              }
           }
           // Absolute scales cancel. Normalize before converting to float.
           for(int k=0;k<length[t];k++){
              int i=active[t][k];double mx=0,weights[M];
              for(int r=0;r<length[t+1];r++){
                 int j=active[t+1][r];double v=base[j]*arcK[i][j];
                 weights[r]=v;mx=max(mx,v);
              }
              auto&g=V[t*n+i];
              if(mx<1e-200){g={};continue;}
              double threshold=mx*2.e-5;
              float z=0;Grid total{};
              for(int r=0;r<length[t+1];r++)if(weights[r]>threshold){
                 int j=active[t+1][r];float v=float(weights[r]/mx);
                 z+=v;
                 auto&q=projected[j];
                 for(int x=0;x<G;x++)total.w[x]+=v*q.w[x];
              }
              float iz=1.f/z;
              for(int x=0;x<G;x++)g.w[x]=logf(max(1.e-12f,total.w[x]*iz));
           }
        }
        return true;
    }

    struct Route {
        double lossDone=0;
        I64 paid=0;
        Obligation h;
        Mask rem;
        U hash;
        int last,trace;
        float s;
        double score;
    };
    struct Step {
        int prev,j;
    };
    struct Proposal {
        int parent,j;
        float rank,cond;Obligation h;I64 paid;
        bool operator<(const Proposal&o)const{return rank>o.rank;}
    };
    struct Pick {
        int j;float factor;
        bool operator<(const Pick&o)const{return factor>o.factor;}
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
    float jitter=0;
    float pressure(const Mask &m)const{
        auto p=(const unsigned char*)m.x;
        float z=0;
        for(int x=0;x<(n+7)/8;x++)z+=penalty[x][p[x]];
        return z;
    }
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
            if(t>=feeRank[i]&&hi[i]>t){
                float delta=min(0.f,float(-eta*.97*pen[t+1][i])-future[i]);
                future[i]+=(1.f-absorb)*delta;
            }
            target[i]=u[t][i]-future[i]-eta*pen[t][i];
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
            d.opt[x]={j,arcWeight(i,j)+target[j]};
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
        int first=0;while(first*64<n&&!x.rem.x[first])++first;
        first*=8;
        float score=x.score+pressure(x.rem);
        auto& d=row[x.last];if(d.tag!=serial)beginRow(x.last,t);
        int z=pc.size();float v0=rowCondition(l,x.last,x.rem); auto h0=prefix(x.last,x.rem,x.h);
        auto push=[&](Pick o){
            int j=o.j;if(hi[j]>h||!x.rem.has(due[j])||!absent(j,x.rem))return;
            I64 paid=x.paid+spend(j,x.rem,first);
            if(paid>owed)return;
            float chargeAt=truePrice(x.last,j,x.s);
            float cost=score+o.factor+eta*(pen[t][j]-chargeAt);
            if(mix)cost+=bonus(t,j,x.s);
            if(lossMix){
               // Minimum remaining Smith loss conditional on the current cut.
               // Without precedence its value equals what has been paid in
               // pair inversions less all charges already attributed to slots.
               cost-=lossMix*eta*((paid+mandatory)*D*invB-x.lossDone-chargeAt);
            }
            if(prediction&&t+1<n)cost+=continuation(x.rem,j);
            if(jitter)cost+=jitter*(roll()-.5);
            float cc=v0+colCondition(l,x.last,j,x.rem);auto charge=nextCharge(j,x.rem,h0);cost-=strength*(charge.out+charge.in);pc.push_back({l,j,cost+float(tau)*influence*cc-pressureCost(paid,t),cc,charge,paid});
        };
        for(int i=0;i<d.sz;i++)push(d.opt[i]);
        int priority=0;
        for(int k=0;k<=min(n-1,t+5)&&priority<2;k++){
           int j=byratio[k];
           if(!x.rem.has(due[j])||lo[j]>t||!absent(j,x.rem))continue;
           ++priority;
           push({j,arcWeight(x.last,j)+target[j]});
        }
        if(int(pc.size())==z&&d.sz<length[t]){
            Pick q={-1,-1.e38f};
            for(int i=d.sz;i<length[t];i++){
                auto r=d.opt[i];
                if(r.factor>q.factor&&hi[r.j]<=h&&x.rem.has(due[r.j])&&absent(r.j,x.rem)&&spend(r.j,x.rem,first)+x.paid<=owed)q=r;
            }
            if(q.j>=0)push(q);
        }
    }
    // A new reduced decision diagram from all projected subset layers.
    // Its arcs are every compatible one-item difference, regardless of
    // which pass first reached the endpoints. A label belongs to an arc,
    // because the incoming job determines the next reward.
    struct Pool {
       struct Node {int a,b; I64 tok;};
       struct Transition {int from,last;I64 cost;};
       struct Label {double score;int back;};
       U salt[M],all=0;
       vector<U> nodes[M];
       bool selected[M][M]{};
       vector<Node> shape;
       vector<Transition> arcs;
       vector<Label> labels;
       static constexpr int H=65536;
       int bins[H],tags[H]{},epoch=0;
       size_t received=0;
       void setup(){
          for(int i=0;i<n;i++){salt[i]=(U(rng())<<32)|rng();all^=salt[i];}
          nodes[0].push_back(0);nodes[n].push_back(all);
       }
       struct Anchor {
          bitset<Max> m;U h;
       };
       vector<Anchor> anchors[M];
       int stride=5,stake=8;
       int checkpoints[M],rows=0;
       void reset(){rows=0;checkpoints[0]=0;}
       void feed(int t,int count){checkpoints[rows=t]=count;}
       // Distributive lattice of predecessor-closed sets. Merge the
       // complete trajectories in pairs, generating the two prefix
       // families A_i & B_j and A_i | B_j. No previous order is read.
       vector<Seq> traces;
       void harvest(bool rev,const vector<Step>&bk){
          if(rows!=n||checkpoints[n-1]>=checkpoints[n]||traces.size()>=12)return;
          int j=checkpoints[n-1];Seq p(n);
          for(int k=n-1;k>=0;k--){
             if(j<0)return;
             p[rev?n-1-k:k]=bk[j].j;j=bk[j].prev;
          }
          if(eval(p).bill<INF)traces.push_back(std::move(p));
       }
       void lattice(double end){
          int v=traces.size();if(v<2)return;
          size_t old=0;for(int i=0;i<=n;i++)old+=nodes[i].size();
          vector<bitset<Max>> before(n+1),can(n+1);
          for(int t=1;t<=n;t++)for(int i=0;i<n;i++){
             if(Lo[i]<t)can[t].set(i);
             if(Hi[i]<t)before[t].set(i);
          }
          int generated=0;
          for(int a=v-1;a>0;a--)for(int b=a-1;b>=0;b--){
            for(int lag=-11;lag<=11;lag++){
               if(sec()>end||generated>=260000)return;
               bitset<Max> A,B,meet,join;
               U hm=0,hj=0;int im=0,ij=0;
               auto advance=[&](int x,bitset<Max>&own,const bitset<Max>&other){
                  own.set(x);
                  bool both=other[x];auto &current=both?meet:join;
                  U &h=both?hm:hj;int &t=both?im:ij;
                  current.set(x);h^=salt[x];++t;
                  if((before[t]&~current).any()||(current&~can[t]).any())return;
                  selected[t-1][x]=true;
                  if(t!=n){nodes[t].push_back(h);++generated;}
               };
               for(int i=min(0,-lag);i<n+max(0,-lag);i++){
                   if(i>=0&&i<n)advance(traces[a][i],A,B);
                   if(i+lag>=0&&i+lag<n)advance(traces[b][i+lag],B,A);
               }
            }
          }
          fprintf(stderr,"lattice paths%d raw%d old%zu\n",v,generated,old);
       }
       void retain(bool rev,const vector<Step>&bk){
          harvest(rev,bk);
          if(rows==0)return;
          vector<int> life(bk.size()),ord;
          for(int t=rows;t>=1;t--){
             int a=checkpoints[t-1],b=checkpoints[t];
             for(int i=a;i<b;i++){
                life[i]=max(life[i],t);
                if(bk[i].prev>=0)life[bk[i].prev]=max(life[bk[i].prev],life[i]);
             }
             int level=rev?n-t:t;
             if(level==0||level==n||level%stride)continue;
             ord.resize(b-a);iota(ord.begin(),ord.end(),a);
             int picks=min(int(ord.size()),stake*6);
             partial_sort(ord.begin(),ord.begin()+picks,ord.end(),[&](int x,int y){
                return life[x]!=life[y]?life[x]>life[y]:x<y;
             });
             int m=0;
             for(int p=0;p<picks&&m<stake;p++){
                Anchor cut{};
                for(int j=ord[p];j>=0;j=bk[j].prev){int x=bk[j].j;cut.h^=salt[x];cut.m.set(x);}
                if(rev){cut.h^=all;cut.m.flip();for(int j=n;j<Max;j++)cut.m.reset(j);}
                bool present=false;
                for(auto &v:anchors[level])if(cut.h==v.h){present=true;break;}
                if(!present){anchors[level].push_back(cut);++m;received++;}
             }
          }
       }
       bool fillProjection(double end){
          Anchor cap{};cap.h=all;for(int i=0;i<n;i++)cap.m.set(i);
          anchors[0].push_back({});anchors[n].push_back(cap);
          long long filled=0;
          for(int k=0;k<n;k+=stride){
             int d=min(n-k,stride),count=0;
             if(k)for(auto&a:anchors[k])nodes[k].push_back(a.h);
             int r=0,rc=0;
             for(auto&a:anchors[k])for(auto&b:anchors[k+d]){
                if((a.m&~b.m).any())continue;
                auto R=a.m^b.m;++rc;
                int id[10],need[10],t=0;
                for(int e=R._Find_first();e<n;e=R._Find_next(e))id[t++]=e;
                if(t!=d)continue;
                for(int i=0;i<d;i++){
                   int z=0;
                   for(int j=0;j<d;j++)if(preds[id[i]][id[j]])z|=1<<j;
                   need[i]=z;
                   for(int u=k;u<k+d;u++)selected[u][id[i]]=true;
                }
                const int P=1<<d;
                U subset[1024];bool feasible[1024];subset[0]=a.h;feasible[0]=true;
                for(int s=1;s<P-1;s++){
                   int i=__builtin_ctz(s);subset[s]=subset[s&(s-1)]^salt[id[i]];
                   bool ok=true;
                   for(int z=s;z;z&=z-1)if(need[__builtin_ctz(z)]&~s){ok=false;break;}
                   if(ok){nodes[k+__builtin_popcount(s)].push_back(subset[s]);++count;}
                }
                if(count>=40000){
                   for(int j=k+1;j<k+d;j++){
                      auto &v=nodes[j];sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());
                   }
                   count=0;
                }
             }
             if(!rc)return false;
             for(int j=k+1;j<k+d;j++){
                auto &v=nodes[j];sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());filled+=v.size();
             }
             if(filled>990000||sec()>end)return false;
          }
          lattice(end-.035);
          return true;
       }
       inline static int bucket(U a){return int((a*0x9e3779b97f4a7c15ull)>>48);}
       size_t conflicts=0;
       bool assemble(double end,int zone){
          vector<bitset<Max>> lower(1),upper;
          for(int t=1;t<n;t++){
             auto&v=nodes[t];sort(v.begin(),v.end());v.erase(unique(v.begin(),v.end()),v.end());
             if(v.size()>H/3)return false;
          }
          size_t m=0;for(int t=0;t<=n;t++)m+=nodes[t].size();
          if(m>1300000)return false;
          shape.reserve(m+1);arcs.reserve(min<size_t>(m*4,1800000));
          shape.push_back({0,1,0});arcs.push_back({-1,n,0});
          int from=0;
          for(int t=0;t<n;t++){
             auto &a=nodes[t], &b=nodes[t+1];++epoch;
             upper.assign(b.size(),{});int ri=0;
             for(int u=0;u<int(a.size());u++)if(shape[from+u].b>shape[from+u].a){
                 int p=bucket(a[u]);while(tags[p]==epoch)p=(p+1)&(H-1);
                 tags[p]=epoch;bins[p]=u;
             }
             int eligible[M],e=0;
             for(int i=0;i<n;i++)if(Lo[i]<=t&&t<=Hi[i]&&selected[t][i])eligible[e++]=i;
             for(U k:b){
                Node z{int(arcs.size()),0,0};
                for(int r=0;r<e;r++){
                   int i=eligible[r];U w=k^salt[i];int h=bucket(w);
                   while(tags[h]==epoch&&a[bins[h]]!=w)h=(h+1)&(H-1);
                   if(tags[h]!=epoch)continue;
                   int u=from+bins[h];
                   auto next=lower[bins[h]];
                   if(next[i]||(preds[i]&~next).any()){++conflicts;continue;}
                   next.set(i);
                   if(z.a<int(arcs.size())&&upper[ri]!=next){++conflicts;continue;}
                   upper[ri]=next;
                   z.tok=shape[u].tok+job[i].tok;
                   if(arcs.size()>=1800000)return false;
                   arcs.push_back({u,i,shape[u].tok*job[i].fee});
                }
                z.b=arcs.size();shape.push_back(z);++ri;
             }
             lower.swap(upper);from+=a.size();
             if(sec()>end)return false;
          }
          labels.resize(arcs.size());
          return shape.back().b>shape.back().a;
       }
       int passes=0;
       double path(double D,double mu,double until){
          double scale=D*mu*invB,rs=D*rho;
          labels[0]={0.,-1};
          for(int h=1;h<int(arcs.size());h++){
             auto e=arcs[h];auto u=shape[e.from];int id=-1;double best=-1.e90;
             for(int v=u.a;v<u.b;v++){
                auto w=arc[arcs[v].last][e.last];
                double s=labels[v].score+w.gain-rs*w.risk;
                if(s>best)best=s,id=v;
             }
             labels[h]={best-scale*e.cost,id};
             if((h&16383)==0&&sec()>until)return -1;
          }
          auto &b=shape.back();int best=b.a;
          for(int k=b.a+1;k<b.b;k++)if(labels[k].score>labels[best].score)best=k;
          Seq out(n);
          for(int t=n-1;t>=0;t--){
             if(best<=0)return -1;
             out[t]=arcs[best].last;best=labels[best].back;
          }
          auto a=eval(out);++passes;
          if(a.bill==INF)return -1;
          if(a.beats(bestSol))keep(out);
          lastCost=a.bill*invB;lastRaw=a.arcs.gain-rs*a.arcs.risk;
          return lastCost;
       }
       double bestPrice=0,upper=1.e80,lastRaw=0.,lastCost=0.,lastDual=0.;
       vector<double> continuation;
       // Integer reduced-cost filtering. H and the witness can change
       // between calls. Earlier filters discard only paths bounded by a
       // monotonically improving witness.
       using J=__int128_t;
       static constexpr I64 neg=-(1LL<<60),scale=1000000000000LL;
       double capScore=1.e100;
       I64 reward[M][M];
       int verificationPasses=0;
       static I64 divfee(I64 a,I64 fee,I64 B,bool up=false){
          return I64((J(a)*fee+(up?B-1:0))/B);
       }
       bool certified(double p,double end){
          if(!valid()||sec()+.003>end)return false;
          auto witness=bestSol;I64 H=Q+witness.arcs.gain;
          if(H<1000||capB<=0)return false;
          I64 mult=llround(clamp(p,1.,512.)*1.e6)*1000000;
          I64 fixed=divfee(mult,fixedBill,capB);
          I64 L=divfee(scale,witness.arcs.gain,H)-2000000LL*witness.arcs.risk-divfee(scale,witness.bill,capB,true)-(mult-scale)+fixed;
          for(int i=0;i<=n;i++)for(int j=0;j<n;j++){
             auto c=arc[i][j];
             reward[i][j]=divfee(scale,c.gain,H,true)-2000000LL*c.risk;
          }
          const int m=arcs.size();
          vector<I64> f(m,neg),b(m,neg);f[0]=0;
          for(int i=1;i<m;i++){
             if((i&16383)==0&&sec()>end)return false;
             auto e=arcs[i];auto u=shape[e.from];
             if(e.cost>capB)continue;
             I64 v=neg;
             for(int j=u.a;j<u.b;j++)if(f[j]>neg/2)v=max(v,f[j]+reward[arcs[j].last][e.last]);
             if(v>neg/2)f[i]=v-divfee(mult,e.cost,capB);
          }
          I64 best=neg;
          for(int i=shape.back().a;i<shape.back().b;i++){b[i]=0;best=max(best,f[i]);}
          double witnessScore=100.*exp(witness.util())/(Q+100000.*(n-1));
          ++verificationPasses;
          double logGap=double(max<I64>(0,best-L))/scale;
          capScore=min(capScore,logGap>500.?100.:witnessScore*exp(logGap));
          for(int i=m-1;i>0;i--){
             if((i&16383)==0&&sec()>end)return false;
             if(f[i]<=neg/2||b[i]<=neg/2||f[i]+b[i]<=L)continue;
             auto e=arcs[i];auto u=shape[e.from];I64 v=b[i]-divfee(mult,e.cost,capB);
             for(int j=u.a;j<u.b;j++)b[j]=max(b[j],v+reward[arcs[j].last][e.last]);
          }
          int to=0;
          for(auto&v:shape){
             int start=v.a;v.a=to;
             for(int i=start;i<v.b;i++)if(!i||(f[i]>neg/2&&b[i]>neg/2&&f[i]+b[i]>L))arcs[to++]=arcs[i];
             v.b=to;
          }
          arcs.resize(to);labels.resize(to);
          return shape.back().b>shape.back().a;
       }

       double target(double D,double mu)const{
          return D*(bestSol.util()-log(D)+1.-(mu-1.)+mu*fixedBill*invB)-Q;
       }
       bool trim(double D,double mu,double end){
          if(!valid()||sec()>.0+end-.01)return false;
          double scale=D*mu*invB,rs=D*rho,low=target(D,mu);
          continuation.assign(arcs.size(),-1.e70);
          for(int i=shape.back().a;i<shape.back().b;i++)continuation[i]=0.;
          for(int i=int(arcs.size())-1;i>0;i--){
             if((i&32767)==0&&sec()>end)return false;
             if(labels[i].score+continuation[i]+1.e-3<low)continue;
             auto&e=arcs[i];auto&u=shape[e.from];
             double d=continuation[i]-scale*e.cost;
             for(int j=u.a;j<u.b;j++){
                auto w=arc[arcs[j].last][e.last];
                continuation[j]=max(continuation[j],d+w.gain-rs*w.risk);
             }
          }
          // Preserve the vertex indices and incoming-arc intervals in place.
          int to=0;
          for(auto &g:shape){
             int i=g.a;g.a=to;
             for(;i<g.b;i++)if(i==0||labels[i].score+continuation[i]+1.e-3>=low){
                arcs[to]=arcs[i];continuation[to]=continuation[i];to++;
             }
             g.b=to;
          }
          arcs.resize(to);labels.resize(to);continuation.resize(to);
          return shape.back().a<shape.back().b;
       }
       // Solve supported slopes first. Keep an integer bill and both original
       // edge totals for every candidate retained by a budget sweep.
       struct Point {I64 bill;int gain,risk,prev,node;};
       struct Band {int a,b;};
       int visits=0;
       void envelope(double D,double mu,double end,int maxFront){
          if(arcs.size()>570000||sec()+.004>end||!valid())return;
          double low=target(D,mu),scale=mu*D*invB,rs=D*rho;
          vector<Band> index(arcs.size());vector<Point> main;
          main.reserve(min<size_t>(2000000,arcs.size()*12));main.push_back({0,0,0,-1,0});
          index[0]={0,1};vector<Point> front;
          size_t cap=1500000;
          for(int i=1;i<int(arcs.size());i++){
             if((i&1023)==0&&sec()>=end)return;
             auto &e=arcs[i];auto &u=shape[e.from];front.clear();
             for(int j=u.a;j<u.b;j++){
                auto edge=arc[arcs[j].last][e.last];
                for(int r=index[j].a;r<index[j].b;r++){
                   auto &p=main[r];Point d{p.bill+e.cost,p.gain+edge.gain,p.risk+edge.risk,r,i};
                   if(d.bill+fixedBill>capB)continue;
                   if(d.gain-rs*d.risk-d.bill*scale+continuation[i]+1.e-3<low)continue;
                   front.push_back(d);
                }
             }
             if(front.empty())continue;
             sort(front.begin(),front.end(),[rs](auto&a,auto&b){return a.bill!=b.bill?a.bill<b.bill:a.gain-rs*a.risk>b.gain-rs*b.risk;});
             int z=0;double peak=-1.e70;
             for(auto&e:front){
                double q=e.gain-rs*e.risk;
                if(q>peak){peak=q;front[z++]=e;}
             }
             if(main.size()+min(z,maxFront)>=cap)return;
             int start=main.size();
             for(int j=0;j<min(z,maxFront);j++){
                int h=z<=maxFront?j:int((z-1.)*j/(maxFront-1)+.5);
                main.push_back(front[h]);
             }
             index[i]={start,int(main.size())};visits++;
          }
          auto &sink=shape.back();Seq v(n);
          for(int i=sink.a;i<sink.b;i++)for(int j=index[i].a;j<index[i].b;j++){
             auto&e=main[j];Sol z{e.bill+fixedBill,{e.gain,e.risk}};
             if(z.beats(bestSol)){
                int k=j;
                for(int t=n-1;t>=0;t--){v[t]=arcs[main[k].node].last;k=main[k].prev;}
                keep(v);
             }
          }
       }
       // Exact filtering on an induced graph. Bound the possible suffix gain
       // interval before comparing labels with different risks and gains.
       // No assumption on the marginal value of gain is needed.
       struct End {
          int lo=INT_MAX,hi=-1;I64 cheap=INF,top=neg;
       };
       long long scanned=0,compared=0;int maxwide=0,remainingEnds=0;
       bool dominates(const Point&a,const Point&z,const End&d)const{
          if(a.bill>z.bill)return false;
          I64 x=Q+a.gain+(a.gain>=z.gain?d.hi:d.lo);
          if(x<=0)return false;
          return J(500000)*capB*(a.gain-z.gain)>=J(x)*(J(500000)*(a.bill-z.bill)+J(capB)*(a.risk-z.risk));
       }
       bool fullSearch(double p,double end){
          if(!valid()||sec()+.006>end||arcs.size()>210000)return false;
          if(shape.back().a>=shape.back().b)return true;
          auto witness=bestSol;I64 H=Q+witness.arcs.gain;
          if(H<1000||capB<=0)return false;
          I64 mul=llround(clamp(p,1.,512.)*1e6)*1000000;
          I64 L=divfee(scale,witness.arcs.gain,H)-2000000LL*witness.arcs.risk-divfee(scale,witness.bill,capB,true)-(mul-scale)+divfee(mul,fixedBill,capB);
          auto const m=int(arcs.size());
          vector<End> tail(m);
          for(int i=shape.back().a;i<shape.back().b;i++)tail[i]={0,0,0,0};
          for(int i=m-1;i>0;i--){
             if((i&4095)==0&&sec()>end)return false;
             auto e=arcs[i];auto u=shape[e.from];auto q=tail[i];
             if(q.hi<0||e.cost>capB||q.cheap>capB-e.cost)continue;
             I64 shift=q.top-divfee(mul,e.cost,capB);
             for(int j=u.a;j<u.b;j++){
                auto w=arc[arcs[j].last][e.last];auto&v=tail[j];
                v.lo=min(v.lo,q.lo+w.gain);v.hi=max(v.hi,q.hi+w.gain);
                v.cheap=min(v.cheap,q.cheap+e.cost);
                v.top=max(v.top,shift+divfee(scale,w.gain,H,true)-2000000LL*w.risk);
             }
          }
          vector<Band> spans(m);vector<Point> labels;
          const int maxPts=1350000;
          labels.reserve(maxPts);labels.push_back({0,0,0,-1,0});spans[0]={0,1};
          vector<Point> propose;
          auto sink=shape.back();
          for(int i=1;i<m;i++){
             if((i&1023)==0&&sec()>end)return false;
             auto d=tail[i];if(d.hi<0)continue;
             auto e=arcs[i];auto u=shape[e.from];propose.clear();
             for(int j=u.a;j<u.b;j++){
                auto w=arc[arcs[j].last][e.last];
                for(int k=spans[j].a;k<spans[j].b;k++){
                   auto v=labels[k];++scanned;
                   if((scanned&8191)==0&&sec()>end)return false;
                   if(J(v.bill)+e.cost+d.cheap+fixedBill>capB)continue;
                   Point z{v.bill+e.cost,v.gain+w.gain,v.risk+w.risk,k,i};
                   if(divfee(scale,z.gain,H,true)-2000000LL*z.risk-divfee(mul,z.bill,capB)+d.top<=L)continue;
                   if(propose.size()>32000)return false;
                   propose.push_back(z);
                }
             }
             if(propose.empty())continue;
             sort(propose.begin(),propose.end(),[](auto&a,auto&b){return a.bill!=b.bill?a.bill<b.bill:a.gain>b.gain;});
             int first=labels.size();
             for(auto &x:propose){
                bool valid=true;
                for(int j=int(labels.size())-1;j>=first;j--){
                   if((++compared&16383)==0&&sec()>end)return false;
                   if(dominates(labels[j],x,d)){valid=false;break;}
                }
                if(!valid)continue;
                if(labels.size()>=maxPts)return false;
                labels.push_back(x);
             }
             spans[i]={first,int(labels.size())};maxwide=max(maxwide,int(labels.size())-first);
             if(i>=sink.a)for(int j=spans[i].a;j<spans[i].b;j++){
                ++remainingEnds;auto &pt=labels[j];Sol z{pt.bill+fixedBill,{pt.gain,pt.risk}};
                if(z.beats(bestSol)){
                   Seq path(n);int k=j;
                   for(int t=n-1;t>=0;t--){path[t]=arcs[labels[k].node].last;k=labels[k].prev;}
                   keep(path);
                }
             }
          }
          return true;
       }

       void optimize(double end,double D,double eta){
          double t=sec();if(sec()+.05>end||!fillProjection(end-.05)||!assemble(end-.03,1)){
            fprintf(stderr,"limited sent%zu nodes%zu arcs%zu sec%.3f\n",received,shape.size(),arcs.size(),sec());return;}
          double l=1,h=2.*eta+.1,p=max(1.,eta);
          double pre=exp(bestSol.util())*100./(Q+100000.*(n-1));
          double t1=sec();int before=arcs.size();
          double cl=-1,ch=-1,vl=0.,vh=0.,last=-1.;
          for(int k=0;k<15&&sec()+.007<end;k++){
             double v=path(D,p,end);if(v<0)break;
             last=p;
             if(flat)break;
             if(v>1.){
                l=p;cl=lastCost;vl=lastRaw;
                if(l>=h-1.e-8)h=l*1.8;
             }else{h=p;ch=lastCost;vh=lastRaw;}
             if((k==0||k==3||k==8||k==12)&&sec()+.015<end){
                if(!certified(p,end))break;
                if(arcs.size()<3)break;
             }
             if(cl>=0&&ch>=0){
                if(cl<=ch||h-l<1.e-6)break;
                p=(vl-vh)/((cl-ch)*D);
                if(p<l+1.e-7||p>h-1.e-7)p=.5*(l+h);
             }else p=ch<0?h:max(1.,.62*h);
             if(abs(last-p)<1.e-7)break;
          }
          double middle=exp(bestSol.util())*100./(Q+100000.*(n-1));
          bool complete=false;
          if(last>0&&!flat&&sec()+.007<end){
             if(shape.back().a<shape.back().b)certified(last,end-.005);
             complete=fullSearch(last,end-.001);
          }
          fprintf(stderr,"exact %d checks%lld cmp%lld width%d leaves%d mis%zu\n",int(complete),scanned,compared,maxwide,remainingEnds,conflicts);
          fprintf(stderr,"integer %d cap %.10f score %.10f gap %.10f\n",verificationPasses,capScore,exp(bestSol.util())*100./(Q+100000.*(n-1)),capScore-exp(bestSol.util())*100./(Q+100000.*(n-1)));
          fprintf(stderr,"Pool %zu nodes%zu arcs%d keep%zu passes%d labels%d phase%.3f solve%.3f pre%.8f mid%.8f post%.8f\n",received,shape.size(),before,arcs.size(),passes,visits,t1-t,sec()-t1,pre,middle,exp(bestSol.util())*100./(Q+100000.*(n-1)));
       }
    } pool;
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
            copyFlow(v.parent,q.last,j,v.cond);auto z=q;z.h=v.h;z.paid=v.paid;
            z.rem.reset(due[j]);
            z.hash^=salt[j];
            z.score+=arcWeight(q.last,j)+price[j]+eta*minPen[j]-eta*truePrice(q.last,j,q.s);
            z.lossDone+=charge(j,q.s);z.s+=mass[j];z.last=j;z.trace=int(bk.size());bk.push_back({q.trace,j});
            a1.push_back(z);
        }
        a0.swap(a1);r0.swap(r1);
    }
    // Pairwise marginal flow integrated over all compatible consecutive slots.
    // For the residual assignment, keep the tail as an uncommitted row and
    // terminal as an uncommitted column. Each edge fixes a row and a column.
    // Entropic projection of the integrated time flow on assignment marginals.
    // tau_pair / tau_slot = 1/cooling. The two temperatures address different
    // constraints: exposure at a position versus a committed adjacency.
    double cooling=1.;int sweeps=0;
    void rebalance(){
       if(cooling==1.&&!sweeps)return;
       if(cooling!=1.)for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
          auto &p=pairmass[i][j];p=p<1.e-13?0.f:powf(p,float(cooling));
       }
       alignas(64) float sum[M];
       for(int t=0;t<sweeps;t++){
          fill_n(sum,n+1,0.f);
          for(int i=0;i<=n;i++){
             float z=0;
             for(int j=0;j<=n;j++)z+=pairmass[i][j];
             float iz=1.f/max(z,1.e-20f);
             for(int j=0;j<=n;j++){
                float w=pairmass[i][j]*iz;pairmass[i][j]=w;sum[j]+=w;
             }
          }
          for(int j=0;j<=n;j++)sum[j]=1.f/max(1.e-20f,sum[j]);
          for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)pairmass[i][j]*=sum[j];
       }
    }

    struct Arc {int x;float w;};
    struct Remain {
        alignas(64) float out[M],in[M];float value;
    };
    vector<Remain> r0,r1;
    Remain startFlow;
    alignas(64) float pairmass[M][M],pairT[M][M];
    vector<Arc> outflow[M],inflow[M];
    float influence=.6,minimum=.004,eps=.015,logTab[10001];
    bool flowReady=false;
    void prepareFlow(){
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
              int i=active[t][r];if(fo[t][i]<1.e-11)continue;
              double x=0;
              for(int j=0;j<n;j++)x+=arcK[i][j]*tail[j];
              norm+=x*fo[t][i];
           }
           if(norm<1.e-150)continue;
           for(int r=0;r<length[t];r++){
              int i=active[t][r];if(fo[t][i]<1.e-11)continue;
              double f=fo[t][i]/norm;
              for(int j=0;j<n;j++)pairmass[i][j]+=float(f*arcK[i][j]*tail[j]);
           }
       }
       rebalance();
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
    inline float rowCondition(int pos,int tail,const Mask &m)const{
       auto&v=r0[pos];
       float ans=v.value-remaining(1-v.out[tail]/startFlow.out[tail]);
       for(auto&e:outflow[tail])if(e.x==n||m.has(due[e.x]))ans+=remaining(e.w/v.in[e.x]);
       return ans;
    }
    inline float colCondition(int pos,int tail,int j,const Mask &m)const{
       auto&v=r0[pos];
       float ans=-remaining(1-(v.in[j]-pairmass[tail][j])/startFlow.in[j]);
       for(auto&e:inflow[j])if(e.x!=n&&m.has(due[e.x]))ans+=remaining(e.w/v.out[e.x]);
       return ans;
    }
    void copyFlow(int pos,int tail,int j,float value){
       auto&v=r0[pos];r1.emplace_back();
       auto&u=r1.back();u.value=value;
       for(int i=0;i<=n;i++){
           u.out[i]=v.out[i]-pairT[j][i];u.in[i]=v.in[i]-pairmass[tail][i];
       }
    }

    // Fixed point for the tangent log coefficient on high reward/risk
    // covariance inputs. Separately priced waves always start from time zero.
    double tangent=0,sensitivity=1,Dlo=0,Dhi=0,previousD=0,previousF=0;
    bool calibrate(){
        double x=0,y=0,x2=0,xy=0,z=0;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
            auto l=edge(i,j);
            x+=l.gain;y+=l.risk;
            x2+=double(l.gain)*l.gain;xy+=double(l.gain)*l.risk;++z;
        }
        if(z<=0||(xy-x*y/z)*rho*D<.38*max(1.,x2-x*x/z))return false;
        Dlo=Q;Dhi=Q+(n-1)*100000.;
        double L=Dlo,H=Dhi;
        const double theta=max(600.,.77*tauBase);
        double grade[M];
        for(int it=0;it<12;it++){
            double d=.5*(L+H);
            double g=0,cov=0;
            for(int i=0;i<n;i++){
                double best=-1.e10;
                for(int j=0;j<n;j++){
                    auto e=edge(i,j);double w=e.gain-rho*d*e.risk;
                    int t=max(lo[i],min(hi[i],max(lo[j]-1,min(hi[j]-1,(feeRank[i]+feeRank[j])/2))));
                    if(i==j||lo[i]+1>hi[j]||lo[j]>hi[i]+1)w=-1.e10;
                    else w-=.31*(pen[t][i]+pen[t+1][j]-minPen[i]-minPen[j])*d/D;
                    grade[j]=w;best=max(best,w);
                }
                if(best<-1.e9)continue;
                double z=0,u=0,v=0,uv=0;
                for(int j=0;j<n;j++){
                    if(grade[j]<best-17*theta)continue;
                    double f=exp((grade[j]-best)/theta);
                    auto e=edge(i,j);z+=f;u+=f*e.gain;v+=f*e.risk;uv+=f*e.gain*e.risk;
                }
                g+=u/z;cov+=uv/z-u/z*v/z;
            }
            if(Q+g*(n-1)/n>d)L=d;else H=d;
            sensitivity=1+max(0.,rho*cov/theta);
        }
        tangent=.5*(L+H);
        return true;
    }
    void observed(double realized){
        if(!tangent||!realized)return;
        double f=realized-D;
        if(previousD&&fabs(D-previousD)>1.e4){
            double slope=-(f-previousF)/(D-previousD);
            if(slope>.5&&slope<100.)sensitivity=.7*slope+.3*sensitivity;
        }
        if(f<0)Dhi=D;else Dlo=D;
        previousD=D;previousF=f;
        tangent=clamp(D+.93*f/max(1.,sensitivity),Dlo+.025*(Dhi-Dlo),Dhi-.025*(Dhi-Dlo));
        tangent=clamp(tangent,min(D,realized),max(D,realized));
    }

    struct Conditional {
       int id[4];
       float loss[16];
    };
    Conditional cond[M];
    float prediction=.75;
    void nextFields(int t){
        if(t+1==n)return;
        alignas(64) double arrival[M]{};
        for(int r=0;r<length[t+1];r++){
           int k=active[t+1][r];arrival[k]=ba[t+1][k]*expt[t+1][k]*zPrice[k];
        }
        for(int k=0;k<length[t];k++){
           int j=active[t][k];
           auto&c=cond[j];
           int ids[4]{};double best[4]{},sum=0;
           for(auto e:outflow[j]){
              int y=e.x;if(y==n)continue;
              double q=arcK[j][y]*arrival[y];sum+=q;
              if(q<=best[3])continue;
              int i=3;
              while(i&&q>best[i-1])best[i]=best[i-1],ids[i]=ids[i-1],--i;
              best[i]=q;ids[i]=due[y];
           }
           for(int i=0;i<4;i++)c.id[i]=ids[i];
           double a[16]{};c.loss[0]=0;
           for(int i=1;i<16;i++){
              a[i]=best[__builtin_ctz(i)]+a[i&(i-1)];
              c.loss[i]=float(prediction*tau*remaining(a[i]/(.04*sum+sum+1.e-60)));
           }
        }
    }
    float continuation(const Mask&m,int j)const{
        auto&c=cond[j];
        int h=int(m.has(c.id[0]))+2*int(m.has(c.id[1]))+4*int(m.has(c.id[2]))+8*int(m.has(c.id[3]));
        return c.loss[h^15];
    }

    double realized=0;int stage=0;I64 nearest=INF;double peak=0,peakCost=0;int validEnds=0;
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
            if(pts(d)>peak){peak=pts(d);realized=Q+d.arcs.gain;peakCost=d.bill*invB;}
            if(d.beats(bestSol))keep(p);
        }
        return true;
    }
    bool run(int width,int k,double stop,double mix=0.){
        stage=0;
        for(int i=0;i<n;i++)due[bydue[i]]=i;
        obligations();if(!forecast(stop))return false;beam=min(WMAX,width);kth=k;jitter=mix*tau;
        buildCliff();prepareFlow();Route origin{};origin.trace=-1;origin.last=n;for(int j=0;j<n;j++)origin.rem.set(j);
        a0.clear();a0.push_back(origin);a0.reserve(beam+2);a1.reserve(beam+2);
        bk.clear();bk.reserve(n*beam+1);pc.reserve(beam*kth+32);chosen.reserve(3*beam+4);
        for(int t=0;t<n;t++){
            if(sec()>stop)return false;
            makeLayer(t);if(prediction)nextFields(t);
            pc.clear();
            for(int p=0;p<int(a0.size());p++)generate(t,p);
            if(pc.empty())return false;
            filter();extend();stage=t+1;pool.feed(t+1,bk.size());
        }
        return finish();
    }
};
}

using namespace slots;
int main(int argc,char**argv){
 double deadline=argc>2?atof(argv[2]):4.12;state=argc>3?strtoull(argv[3],nullptr,10):4176523;
 int mode=argc>5?atoi(argv[5]):1206;
 limit=deadline;
 AstraTextReader read;
 if(!read.load()||!read.finish())return 2;
 auto m=make_unique<Wave>();
 m->pairTable();m->init(false);m->seed();
 m->init(true);m->seed();
 m->pool.setup();
 m->pool.stride=argc>6?atoi(argv[6]):6;
 m->pool.stake=argc>7?atoi(argv[7]):4;
 m->fieldShare=argc>8?atof(argv[8]):0;
 m->chargeShare=argc>9?atof(argv[9]):.0;
 m->mix=0;
 m->discount=argc>9?atof(argv[9]):.84;
 m->anchor=argc>10?atof(argv[10]):0.;
 m->lossMix=argc>11?atof(argv[11]):0.;
 m->absorb=argc>12?atof(argv[12]):0.;
 m->step=argc>13?atof(argv[13]):1.;
 double eta=(mode/100)%100;if(eta<1)eta=7.;
 double penalty=(mode%100);if(penalty==0)penalty=10.;
 m->barrier=.1*penalty;
 m->strength=0;m->minimum=.003;m->cooling=1.6;m->sweeps=6;
 m->eps=.01;m->prediction=.65;m->influence=.58;
 bool relaxed=flat||m->smith*invB<.9;
 if(relaxed)eta=1.,m->barrier=0;
 double absolute=deadline;
 deadline-=relaxed?.25:.448;
 fprintf(stderr,"start %.5f pts %.6f smith %.6f bill %.6f tau %.2f\n",sec(),m->pts(bestSol),m->smith*invB,bestSol.bill*invB,m->tauBase);
 double cycle=0,prev=0,lastWidth=0;
 for(int trial=0;trial<20&&sec()<deadline-.040;trial++){
   double s=sec();
   if(trial&&cycle*.44>deadline-s-.030)break;
   if(argc>10&&trial%4<2)m->fieldShare=atof(argv[10]);
   else m->fieldShare=argc>8?atof(argv[8]):0;
   m->init(trial%2);
   copy_n(m->pool.salt,n,m->salt);
   double theta=trial%3==0?.78:trial%3==1?.64:1.;
   int width=min(970,240+trial*165),k=20,iterations=14;
   if(!m->solveField(eta,theta,.62,iterations,deadline-.028)){eta*=.7;continue;}
   double a=sec();
   if(trial&&prev>.0){
      int suggested=int(lastWidth*min(2.5,(deadline-a-.032)/prev*.72));
      width=max(70,min(width,suggested));
   }
   m->pool.reset();
   bool ok=m->run(width,k,deadline-.022);
   m->pool.retain(m->rev,m->bk);
   double remain=max(1.e-12,1.-m->smith*invB);
   double overflow=(m->peakCost-m->smith*invB)/remain;
   double desired=(m->expBill/m->D)/remain;
   fprintf(stderr,"p%d w%d t%.4f seq%d prep%.3f wave%.3f tau%.0f fit%.3f eta%.2f pressure%.2f exp%.3f peak%.6f b%.6f ratio%.5f best%.7f\n",trial,width,sec(),m->stage,a-s,sec()-a,m->tau,m->fit,eta,m->barrier,desired,m->peak,m->peakCost,overflow,m->pts(bestSol));
   prev=sec()-a;cycle=sec()-s;lastWidth=width;
   double factor=ok?pow(clamp(overflow,0.25,1.)*1.038,1.5):1.16;
   if(ok&&overflow>.9995)factor=1.11;
   if(!relaxed)eta=clamp(eta*factor,1.,110.);
 }
 m->table.clear();m->table.shrink_to_fit();m->V.clear();m->V.shrink_to_fit();
 m->pool.optimize(absolute-.014,valid()?Q+bestSol.arcs.gain:m->D,eta);
 return writeBest()?0:1;
}

#else
#error "Select ASTRA_PART from 1 through 4"
#endif
