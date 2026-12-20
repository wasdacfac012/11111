#pragma GCC push_options
#pragma GCC optimize ("O3")
namespace tight_engine {
inline bool limited=false;
namespace routing {using namespace ::kernel;}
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
            ::tight_engine::limited=true;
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
int solve(double deadline,uint64_t seed){
 constexpr int mode=1206;limit=deadline;
 
 auto m=make_unique<Wave>();
 m->pairTable();m->init(false);m->seed();
 m->init(true);m->seed();
 m->pool.setup();
 m->pool.stride=6;
 m->pool.stake=4;
 m->fieldShare=0;
 m->chargeShare=.0;
 m->mix=0;
 m->discount=.84;
 m->anchor=0.;
 m->lossMix=0.;
 m->absorb=0.;
 m->step=1.;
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
   m->fieldShare=0;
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
   if(::control::pace.completed())break;
 }
 m->table.clear();m->table.shrink_to_fit();m->V.clear();m->V.shrink_to_fit();
 m->pool.optimize(absolute-.014,valid()?Q+bestSol.arcs.gain:m->D,eta);
 return writeBest()?0:1;
}


}
#pragma GCC pop_options
