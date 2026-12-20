#include "cutrank.hpp"
#include <bits/stdc++.h>
// Standalone full-window branch. Expects a single instance on standard input.
// Uses the project reader, the slot dual, and in-run weighted arc marginals.
// Every beam pass begins from an empty set. There is no warm path input.
using namespace std;
namespace routing {
using I64 = long long;
using Seq = vector<int>;
constexpr int Max=501;
constexpr double rho=2.e-6;
constexpr I64 INF=1LL<<61;
using Clock=chrono::steady_clock;
inline auto start=Clock::now();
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
    // Uses a globally nested cut for all tasks. No prefix path input.
    void orderCut(double stop){
       int B=max(2,int(ceil(cbrt(double(n)))));
       linecut::Model energy(n,B);
       const double S=1000000.;
       vector<int> count(B);
       vector<double> probability(n*n),bucket(n*B);
       for(int t=0;t<n;t++){
          int b=t*B/n;count[b]++;
          double tot=0;for(int x=0;x<n;x++)tot+=fo[t][x]*ba[t][x];
          for(int x=0;x<n;x++){
             double p=fo[t][x]*ba[t][x]/max(tot,1.e-100);
             probability[t*n+x]=p;bucket[x*B+b]+=p;
          }
       }
       for(int x=0;x<n;x++){
          for(int b=0;b<B;b++)energy.data[x*B+b]=llround(-S*log(max(1.e-20,bucket[x*B+b])));
          for(int y=0;y<n;y++)if(pairmass[x][y]>0)
              energy.link.push_back({x,y,llround(S*pairmass[x][y])});
       }
       vector<I64> price(B),bestPrice;
       vector<int> q,best;
       I64 gap=0,peak=-(1LL<<60);
       int steps=0;
       for(int iter=0;iter<4;iter++){
          if(sec()>=stop)break;
          I64 dual=energy.solve(price,q);steps++;
          vector<int> usage(B);
          for(int b:q)usage[b]++;
          for(int b=0;b<B;b++)dual-=price[b]*count[b];
          if(dual>peak){
             peak=dual;best=q;bestPrice=price;gap=0;
             for(int b=0;b<B;b++)gap+=abs(usage[b]-count[b]);
          }
          for(int b=0;b<B;b++)price[b]+=llround(S*(usage[b]-count[b])/sqrt(double(iter+1))/count[b]);
       }
       if(best.empty())return;
       vector<double> delta(n*B);
       for(int x=0;x<n;x++)for(int b=0;b<B;b++)delta[x*B+b]=bestPrice[b]/S;
       auto loss=[](int x,int y){return max({0,x-y,y-x-1});};
       for(auto [x,y,w]:energy.link)for(int b=0;b<B;b++){
          delta[x*B+b]+=w/S*loss(b,best[y]);
          delta[y*B+b]+=w/S*loss(best[x],b);
       }
       vector<double> shift(n);
       for(int x=0;x<n;x++){
          double total=0;
          for(int t=n-1;t>=0;t--){
              double p=probability[t*n+x]*exp(-delta[x*B+t*B/n]);
              total+=p;shift[x]+=t*p;probability[t*n+x]=total;
          }
          if(total<1.e-40){shift[x]=feeRank[x];continue;}
          shift[x]/=total;
          for(int t=0;t<n;t++)late[t][x]=.65*tau*log(clamp(probability[t*n+x]/total,1.e-7,1.));
       }
       vector<int> seq(n);iota(seq.begin(),seq.end(),0);
       auto token=[&](int x){return a[x].tok;};
       auto value=[&](int y,int x,long long z){
          auto e=y==n?Link{}:edge(y,x);
          return e.gain-D*(rho*e.risk+z*a[x].fee*invB);
       };
       for(int mode=0;mode<2;mode++){
          if(sec()+.06>=stop)break;
          sort(seq.begin(),seq.end(),[&](int x,int y){
             if(!mode&&best[x]!=best[y])return best[x]<best[y];
             return shift[x]<shift[y];
          });
          auto out=linecut::rearrange<8>(seq,token,value).second;offer(out);
#ifdef TRACE
          cerr<<setprecision(13)<<"linecut mode="<<mode<<" steps="<<steps<<" delta="<<gap<<" links="<<energy.link.size()<<" score="<<pts(bestSol)<<" elapsed="<<sec()<<"\n";
#endif
       }
    }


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
    // Bidirectional elimination. Both endpoints share ONE residual matching.
    bool peel(int width,int k,double stop){
        stage=0;
        for(int i=0;i<n;i++)due[bydue[i]]=i;
        beam=min(WMAX,width);kth=k;prepareFlow();
        struct Right {int node;float at;};
        vector<Right> rb{{n,float(n)}},rb2;
        int L=0,R=n-1,pos[M];
        double prob[M]{};
        float reverseMsg[M]={},leftMsg[M]={};
        Route root{};root.trace=-1;root.last=n;for(int i=0;i<n;i++){root.rem.set(i);prob[i]=occ[i];}
        a0.clear();a0.push_back(root);a0.reserve(beam+2);a1.reserve(beam+2);
        bk.clear();bk.reserve(n*beam+1);pc.reserve(beam*kth+32);chosen.reserve(3*beam+4);
        // Repeatedly resolve one outside slot. A band schedule keeps labels comparable.
        for(int t=0;t<n;t++){
            if(sec()>stop)return false;
            bool back=t>=n/2;
            int rank=pos[t]=back?R--:L++; ++serial;++tuid;
            double z=0;
            for(int j=0;j<n;j++)z+=fo[rank][j]*ba[rank][j];
            for(int j=0;j<n;j++){
                prob[j]-=fo[rank][j]*ba[rank][j]/z;
                future[j]=float(.65*tau*log(clamp(prob[j]/max(1.e-20,occ[j]),1.e-7,1.)));
                if(back)reverseMsg[j]=float(tau*log(max(1.e-80,fo[rank][j]/max(1.e-120,expt[rank][j]*zPrice[j]))));
                else leftMsg[j]=float(tau*log(max(ba[rank][j],1.e-80)));
                target[j]=price[j]+eta*(minPen[j]-pen[rank][j])+(back?reverseMsg[j]:leftMsg[j])-future[j];
            }
            for(int x=0;x<(n+7)/8;x++){
                auto f=penalty[x];f[0]=0;
                for(int j=1;j<256;j++){
                    int i=8*x+__builtin_ctz(j);
                    f[j]=f[j&(j-1)]+(i<n?future[bydue[i]]:0);
                }
            }
            pc.clear();
            for(int p=0;p<int(a0.size());p++){
                auto& x=a0[p];int a=x.last,b=rb[p].node,h=back?b:a;
                auto&d=row[h];
                auto grade=[&](int j){return target[j]+(h==n?0.f:back?arcValue[j][h]:arcValue[h][j]);};
                if(d.tag!=serial){
                   d.tag=serial;
                   for(int j=0;j<n;j++)d.opt[j]={j,grade(j)};
                   d.sz=min(kth,n);if(d.sz<n)nth_element(d.opt,d.opt+d.sz,d.opt+n);
                }
                auto& flow=r0[p];
                float raw=x.score+pressure(x.rem)+(back?leftMsg[a]:reverseMsg[b]);
                int prior=pc.size();
                auto add=[&](int j){
                   if(!x.rem.has(due[j]))return;
                   int i1=back?j:a,i2=back?b:j;
                   float cond=flow.value-remaining(1-flow.out[i1]/startFlow.out[i1])-remaining(1-flow.in[i2]/startFlow.in[i2]);
                   for(auto y:outflow[i1])if(y.x!=i2&&(y.x==b||(y.x!=n&&x.rem.has(due[y.x]))))cond+=remaining(y.w/flow.in[y.x]);
                   for(auto y:inflow[i2])if(y.x!=i1&&(y.x==a||(y.x!=n&&x.rem.has(due[y.x]))))cond+=remaining(y.w/flow.out[y.x]);
                   float s=max(0.f,min(float(n),back?rb[p].at-float(mass[j]):x.s));
                   float g=grade(j)+eta*(pen[rank][j]-charge(j,s));
                   float f=raw+g+tau*influence*cond;
                   U hash=x.hash^(salt[j]*0xD1342543DE82EF95ULL);
                   hash^=back?(a==n?0:salt[a]*77):(b==n?0:salt[b]*77);
                   unsigned slot=hash>>48;
                   while(label[slot]==tuid&&key[slot]!=hash)slot=(slot+1)&(HSIZE-1);
                   if(label[slot]!=tuid){
                     label[slot]=tuid;key[slot]=hash;index[slot]=pc.size();
                     pc.push_back({p,j,f,cond,g});
                   }else if(pc[index[slot]].rank<f)pc[index[slot]]={p,j,f,cond,g};
                };
                int visible=0;for(int r=0;r<d.sz;r++)if(x.rem.has(due[d.opt[r].j])){add(d.opt[r].j);visible++;}
                if(!visible||n-t<=8){
                   for(int r=0;r<(n+63)/64;r++){
                     U m=x.rem.x[r];while(m)add(bydue[r*64+pop(m)]);
                   }
                }
            }
            if(pc.empty())return false;
            if(int(pc.size())>beam){nth_element(pc.begin(),pc.begin()+beam,pc.end());pc.resize(beam);}
            a1.clear();r1.clear();rb2.clear();
            for(auto c:pc){
                auto y=a0[c.parent];auto e=rb[c.parent];int j=c.j;
                copyFlow(c.parent,back?j:y.last,back?e.node:j,c.cond);
                y.rem.reset(due[j]);y.hash^=salt[j];
                y.score+=c.raw-(back?reverseMsg[j]:leftMsg[j])+future[j];
                if(back){e.node=j;e.at-=mass[j];}
                else {y.last=j;y.s+=mass[j];}
                bk.push_back({y.trace,j});y.trace=int(bk.size())-1;
                a1.push_back(y);rb2.push_back(e);
            }
            a0.swap(a1);r0.swap(r1);rb.swap(rb2);stage=t+1;
        }
        // Transform the growth order back to chronological slot order.
        vector<Step> tape;tape.reserve(n*a0.size());
        int seq[M];for(auto&x:a0){
            int at=x.trace;
            for(int i=n-1;i>=0;i--){seq[pos[i]]=bk[at].j;at=bk[at].prev;}
            for(int i=0;i<n;i++){tape.push_back({at,seq[i]});at=int(tape.size())-1;}
            x.trace=at;
        }
        bk.swap(tape);
        return finish();
    }
    bool run(int width,int k,double stop,double mix=0.){
        stage=0;
        for(int i=0;i<n;i++)due[bydue[i]]=i;
        beam=min(WMAX,width);kth=k;jitter=mix*tau;
        prepareFlow();
        orderCut(stop);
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
int entry(int argc,char**argv){
 if(argc>1&&string(argv[1])!="auto")return 2;
 double deadline=argc>2?atof(argv[2]):4.12;deadline-=.061;state=argc>3?strtoull(argv[3],nullptr,10):4176523;
 if(!state)state=4176523;
 limit=deadline;
 if(!freeRun)return 2;
 auto m=make_unique<Wave>();
 m->init(false);m->seed();if(n==1)return writeBest()?0:1;if(m->calibrate())m->init(false,m->tangent);
 double eta=1.;
 int successes=0;
 double cycle=0,prev=0,lastWidth=0;

#ifdef TRACE
   fprintf(stderr,"start %.5f pts %.6f smith %.6f bill %.6f tau %.2f\n",sec(),m->pts(bestSol),m->smith*invB,bestSol.bill*invB,m->tauBase);
#endif
 for(int trial=0;trial<1&&sec()<deadline-.040;trial++){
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



int main(int argc,char**argv){
 routing::AstraTextReader input;
 if(!input.load()||!input.finish())return 2;
 char label[]="auto", time[]="4.05",seed[]="15076213";
 char* v[]={argv[0],label,argc>1?argv[1]:time,argc>2?argv[2]:seed};
 int code=entry(4,v);
 if(!code)for(int j:ans)cout<<j+1<<' ';
 cout<<'\n';
 cerr<<setprecision(13)<<100.*exp(bestSol.util())/max(1.,Q+100000.*(n-1))<<' '<<sec()<<'\n';
 return code;
}
