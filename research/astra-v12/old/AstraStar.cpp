// AstraStar. Integer upper bound and safe time-slot / adjacency diagnostics.
// g++ -O3 -std=c++17 AstraStar.cpp -o star
// ./star [--witness] [--mix 0] [--mu 1] [--steps 0] [--jump 1] < instance
// --self-test runs an exhaustive small-graph check.
// Inputs: feasible instances only. --mix 0..100, --mu 1..80.
// Each --steps round adds one pricing and one extra sweep.
// --jump 0 chooses about 0.36*n, 1 uses an unscaled price update.
// --witness reads a verified candidate at the end of the instance.
// This is a research bound, not a contest submission. Results go to stderr.
// Reuses this project's reader and outward rounding from AstraArcTree.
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
using I = __int128_t;
using U = __uint128_t;
using Set = bitset<Max>;
constexpr int N = Max;
constexpr I BigInf = I(1)<<121;
constexpr I64 S = 500000;
constexpr I64 Scale = 10000000000LL;
constexpr I64 Perfect = 100*Scale;

void ensure(bool b,const char* reason){
    if(!b)throw runtime_error(reason);
}
string show(I64 x){
    string tail=to_string(x%Scale);
    return to_string(x/Scale)+"."+string(10-tail.size(),'0')+tail;
}
I up(I a,I b){return (a+b-1)/b;} // nonnegative a, strictly positive b

// Tiny unsigned arbitrary-precision helper for the unusual case where two
// real objective values are extremely close. Limbs are base 2^32.
// Only small scalar products, sums, comparisons and divisions are needed.
struct Nat{
    vector<uint32_t> d;
    explicit Nat(U x=0){while(x){d.push_back(uint32_t(x));x>>=32;}}
    void shift(size_t bits){
        if(!d.empty())d.insert(d.begin(),bits/32,0);
    }
    void add(const Nat &r){
        uint64_t carry=0;d.resize(max(d.size(),r.d.size()));
        for(size_t i=0;i<d.size();i++){
            uint64_t v=uint64_t(d[i])+carry+(i<r.d.size()?r.d[i]:0u);
            d[i]=uint32_t(v);carry=v>>32;
        }
        if(carry)d.push_back(uint32_t(carry));
    }
    void mul(uint64_t x){
        if(!x){d.clear();return;}
        U carry=0;
        for(auto &a:d){U v=U(a)*x+carry;a=uint32_t(v);carry=v>>32;}
        while(carry){d.push_back(uint32_t(carry));carry>>=32;}
    }
    void divSmall(uint64_t x){
        U rem=0;
        for(size_t k=d.size();k>0;--k){
            U v=(rem<<32)+d[k-1];d[k-1]=uint32_t(v/x);rem=v%x;
        }
        while(!d.empty()&&!d.back())d.pop_back();
    }
    int cmp(const Nat&r)const{
        if(d.size()!=r.d.size())return d.size()<r.d.size()?-1:1;
        for(size_t k=d.size();k>0;--k)if(d[k-1]!=r.d[k-1])return d[k-1]<r.d[k-1]?-1:1;
        return 0;
    }
};
// 0<=a/b<=1/3. Return floor-rounded terms of 2 atanh(a/b), scaled by
// 2^bits. Each odd power loses < 9/8 units (contraction factor <=1/9).
// The series remainder after bits/2 terms is <1 further unit.
Nat logLower(uint64_t a,uint64_t b,size_t bits){
    Nat term(a),ans;term.shift(bits);term.divSmall(b);
    for(size_t j=0;j<bits/2;j++){
        Nat t=term;t.divSmall(2*j+1);ans.add(t);
        term.mul(a*a);term.divSmall(b*b);
    }
    ans.mul(2);return ans;
}
// Sign of log(x/y)-num/(500000 B), where both x and y are positive.
// The comparison terminates: exp(nonzero rational) cannot equal a rational.
// One elementary proof for a/b>0 uses the positive integral from 0 to a/b
// of exp(t)*t^m*(a-bt)^m/m!. Integration by parts gives an element of
// Z+exp(a/b) Z tending to zero, impossible for a rational exponential.
int compareLog(I64 x,I64 y,I num){
    if(x==y)return num<0?1:num>0?-1:0;
    if(x<y)return -compareLog(y,x,-num);
    if(num<=0)return 1;
    int k=0;while(2*y<=x){y*=2;++k;}
    for(size_t bits=96;;bits*=2){
        Nat z=logLower(x-y,x+y,bits);
        if(k){Nat two=logLower(1,3,bits);two.mul(k);z.add(two);}
        Nat hi=z;
        hi.add(Nat(U(k+1)*(5*(bits/2)+1)));
        Nat rhs{U(num)};rhs.shift(bits);
        z.mul(S);z.mul(capB);hi.mul(S);hi.mul(capB);
        if(z.cmp(rhs)>0)return 1;
        if(hi.cmp(rhs)<0)return -1;
        if(bits>1048576)throw runtime_error("precision capacity exhausted, no certificate");
    }
}
int compareSol(const Sol&a,const Sol&b){
    if(a.bill>capB||b.bill>capB)return int(a.bill<=capB)-int(b.bill<=capB);
    I64 x=Q+a.arcs.gain,y=Q+b.arcs.gain;
    if(!x||!y)return int(x>0)-int(y>0);
    I delta=I(a.arcs.risk-b.arcs.risk)*capB+I(S)*(a.bill-b.bill);
    return compareLog(x,y,delta);
}

// Rigorous score endpoints. Compute 100*z/normal * exp(a/b) at
// 10^(-10) resolution. z>0, normal<=99,900,000. The final upper endpoint
// may be capped at 100, since the *original feasible* objective is <=100.
// No floating-point rounding mode is assumed.
struct Interval{I64 lo=0,hi=Perfect;};
Interval exponential(I64 z,I64 normal,I a,I b){
    ensure(z>0&&z<=normal&&b>0,"bad exponent input");
    if(a<=-64*b)return {0,1};  // 100*10^10*exp(-64)<1
    if(a>=32*b)return {0,Perfect};
    constexpr I P=I(1)<<59;
    // Get floor(P*|a|/(128*b)) by long division. Avoid a wide product.
    bool neg=a<0;I rem=neg?-a:a,den=128*b;
    I y=0;
    for(int t=0;t<59;t++){rem*=2;y*=2;if(rem>=den){rem-=den;++y;}}
    I yh=y+(rem!=0),low=P,high=P,tl=P,th=P;
    for(int k=1;k<=24;k++){
        tl=tl*y/(P*k);th=up(th*yh,P*k);
        if(neg&&(k&1)){low-=th;high-=tl;}
        else{low+=tl;high+=th;}
    }
    // |tail| <= 2*(1/2)^25/25! < 1/P.
    --low;++high;
    ensure(low>0&&high<2*P,"bad Taylor enclosure");
    int shift=0;
    for(int i=0;i<7;i++){
        low=low*low/P;high=up(high*high,P);
        shift*=2;
        while(high>2*P){low/=2;high=up(high,2);++shift;}
        if(shift>=32)return {0,Perfect};
    }
    I bottom=P*normal;
    I numLo=(low*z)<<shift,numHi=(high*z)<<shift;
    // Even in the upper bound case bottom*Perfect<5.8e37, within int128.
    I64 l=numLo>=bottom?Perfect:I64(numLo*Perfect/bottom);
    I64 h=numHi>=bottom?Perfect:I64(up(numHi*Perfect,bottom));
    return {l,h};
}
Interval actual(const Sol&a){
    if(a.bill>capB)return {0,0};
    I64 x=Q+a.arcs.gain,m=Q+100000LL*(n-1);
    if(!m){x=m=1;}
    if(!x)return {0,0};
    return exponential(x,m,-I(a.arcs.risk)*capB-I(S)*a.bill,I(S)*capB);
}

// Forced pair directions and the common-prefix relaxation.
// M = fixed charge plus the cheapest legal direction of each pair.
// Each residual charge is counted once at both endpoints, then once
// on either side of each endpoint in a tour augmented with the dummy.
// Thus sum_e floor_e <= 4*(true bill-M). The minima below are exact
// integer minima on a relaxation of the possible sets preceding i.
struct Window {short lo,hi,pref;I64 floor;};
struct Order {
    Window cell[N][N]{};
    I64 lower=0,residual[N][N]{},offset[N]{};
    Set must[N],after[N];
    void fixed(){
        lower=fixedBill;
        for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(x!=y&&(preds[y][x]||Hi[x]<=Lo[y]))
            after[x].set(y);
        for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(after[y][x])after[y]|=after[x];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
            const I64 a=job[i].tok*job[j].fee,b=job[j].tok*job[i].fee;
            I64 d=after[i][j]?a:after[j][i]?b:min(a,b);
            if(i<j)lower+=d;
            if(after[i][j])must[j].set(i);
            residual[i][j]=after[j][i]?0:a-d;
            offset[i]+=residual[i][j];
        }
    }
    // Positions are 0-based. A real arc i -> j has exactly t tasks before i.
    // P_i + P_j credits each endpoint's pair charges. Every pair is counted
    // four times over the augmented tour including dummy endpoints.
    bool quote(int i,int j){
        auto &w=cell[i][j];w.lo=1;w.hi=0;
        if(i==j)return false;
        if(i==n){
            if(Lo[j]||must[j].any())return false;
            w={-1,-1,-1,offset[j]};return true;
        }
        if(j==n){
            if(Hi[i]!=n-1||after[i].any())return false;
            I64 z=0;for(int k=0;k<n;k++)z+=residual[k][i];
            w={short(n-1),short(n-1),short(n-1),z};return true;
        }
        int l=max(Lo[i],Lo[j]-1),h=min(Hi[i],Hi[j]-1);
        if(l>h||after[j][i])return false;
        Set pre=must[i]|must[j],post=after[i]|after[j];pre.reset(i);post.reset(j);
        if((pre&post).any())return false;
        l=max(l,int(pre.count()));h=min(h,n-2-int(post.count()));
        if(l>h)return false;
        I64 z=0;
        int t=(l+h)/2;
        if(!flat){
            z=offset[i]+offset[j]+residual[i][j]-residual[j][i];
            I64 free[N];int m=0,neg=0;
            for(int k=0;k<n;k++)if(k!=i&&k!=j){
                I64 d=residual[k][i]+residual[k][j]-residual[i][k]-residual[j][k];
                if(pre[k])z+=d;
                else if(!post[k])free[m++]=d,neg+=d<0;
            }
            t=clamp(neg+int(pre.count()),l,h);
            int q=t-int(pre.count());
            if(q>0&&q<m)nth_element(free,free+q,free+m);
            for(int u=0;u<q;u++)z+=free[u];
        }
        w={short(l),short(h),short(t),z};return true;
    }
};

// Tangent score unit. All upper limits have outward rounding.
constexpr I64 Z=100000000000LL;
constexpr I64 NONE=-(1LL<<58);
struct Runners {
    I64 a=NONE,b=NONE;
    int via=-1;
    inline void put(I64 x,int j){
        if(x>a){
            if(j!=via)b=a;
            a=x;via=j;
        }else if(j!=via&&x>b)b=x;
    }
    inline I64 excluding(int j)const{return j==via?b:a;}
};
struct Step {
    // best incoming choice per membership class of the next job.
    // Only a single class can contain the prohibited return.
    I64 left=NONE,right=NONE,altL=NONE,altR=NONE;
    int preL=-1,preR=-1;
    inline I64 value(bool early,int j,I64 delta)const{
        if(!early)return preR==j?altR:right;
        I64 a=preL==j?altL:left;
        return a<=NONE?NONE:a+delta;
    }
};
struct Profile{
    Set early;
    I64 amount,high,low;
    // high = largest flexible early cost difference
    // low = smallest flexible late difference
    bool ok=false;
};
struct Engine {
    Order order;
    I64 extra[N][N]{}, delta[N][N]{}, salary[N]{};
    I64 gain[N][N]{},adjust[N][N]{}, trans[N][N]{};
    I64 dual[N]{},H=0,constant=0,target=NONE;
    Set allowed[N];
    vector<int> active[N];
    Profile pr[N][N];
    Step fw[N][N],bw[N][N];
    I64 marginal[N][N],slots[N][N];
    I64 bestm[N][N],bests[N][N];
    I64 last,lowest=INF;
    Seq witness;
    Sol base;
    int rank=0,sweep=0;
    double started=0;
    bool anchored=false;
    int mix=0,mu=1;I64 carry=0;int rawAllowed=0,directDrop=0;
    int nArcs=0,nSlots=0,nReal=0,nReach=0;
    void init(){
        base=eval(witness);
        anchored=(base.bill<=capB&&Q+base.arcs.gain>=n);
        H=anchored?Q+base.arcs.gain:Q+85000LL*(n-1);
        H=max<I64>(H,1);
        order.fixed();
        ensure(order.lower<=capB,"lower bound exceeds budget");
        for(int i=0;i<n;i++)ensure(!order.after[i][i],"infeasible precedence");
        carry=I(mu-1)*Z*(capB-order.lower)/capB+int(mu!=1);
        if(anchored){
            target=I(Z)*base.arcs.gain/H-(Z/S)*base.arcs.risk-up(I(Z)*(base.bill-order.lower),capB);
        }
        for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
            if(i<n&&j<n){
                // Truncating nonnegative residuals is a relaxation.
                extra[i][j]=I(mu)*(100-mix)*Z*min(order.residual[i][j],capB)/(200*I(capB));
            }
            bestm[i][j]=bests[i][j]=INF;
            if(i<n&&j<n&&i!=j&&max(Lo[i],Lo[j]-1)<=min(Hi[i],Hi[j]-1)&&!order.after[j][i])++nReal;
            if(!order.quote(i,j))continue;
            auto &q=order.cell[i][j];
            if(q.floor>4*(capB-order.lower))continue;
            if(i<n&&j<n)++rawAllowed;
            // Both endpoints share one whole prefix. Their combined
            // residual counts exactly one pair twice, namely i -> j.
            I64 pair=(i<n&&j<n)?order.residual[i][j]:0;
            if(q.floor-pair>capB-order.lower){if(i<n&&j<n)++directDrop;continue;}
            allowed[i].set(j);
            if(i<n&&j<n)++nArcs;
            I64 v=up(I(Z)*arc[i][j].gain,H)-(Z/S)*arc[i][j].risk;
            adjust[i][j]=v-I(mu)*mix*Z*q.floor/(400*I(capB));
            // This independently computed assignment is used only to
            // initialize prices. Any integer prices preserve the bound.
            gain[i][j]=v-I(mu)*Z*q.floor/(4*I(capB));
        }
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)delta[i][j]=extra[j][i]-extra[i][j];
        prepareRanks();
    }
    void prepareRanks(){
        for(int i=0;i<n;i++){
            I64 startCost=0;
            vector<int> sorted;
            for(int j=0;j<n;j++)if(j!=i){sorted.push_back(j);startCost+=extra[i][j];}
            sort(sorted.begin(),sorted.end(),[&](int a,int b){return delta[i][a]<delta[i][b];});
            // Inserting a job at t makes any different job with deadline t
            // necessarily earlier, and release time t necessarily later.
            Set before=order.must[i],after=order.after[i];
            for(int j=0;j<n;j++)if(j!=i&&Lo[j]>=Lo[i])after.set(j);
            for(int t=Lo[i];t<=Hi[i];t++){
                auto &p=pr[t][i];
                if(t==Lo[i]){
                    for(int j=0;j<n;j++)if(j!=i&&Hi[j]<t)before.set(j);
                }
                for(int j=0;j<n;j++)if(j!=i){
                    if(Hi[j]==t)before.set(j);
                    if(Lo[j]+1==t&&!order.after[i][j])after.reset(j);
                }
                if((before&after).any()||int(before.count())>t||int(after.count())>n-1-t)continue;
                p.early=before;
                Set fixed=before|after;
                int m=t-int(before.count());
                for(int k=before._Find_first();k<n;k=before._Find_next(k))p.amount+=delta[i][k];
                p.amount+=startCost;
                p.high=NONE;p.low=-NONE;
                for(auto j:sorted)if(!fixed[j]){
                    if(!m){p.low=delta[i][j];break;}
                    --m;p.high=delta[i][j];p.amount+=p.high;p.early.set(j);
                }
                ensure(m==0&&p.amount>=0,"invalid rank minimum");
                // One star alone must fit in the remaining budget.
                if(I(p.amount)*200*capB>I(mu)*(100-mix)*Z*(capB-order.lower))continue;
                p.ok=true;active[t].push_back(i);++nSlots;
            }
        }
        for(int t=0;t<n;t++)ensure(!active[t].empty(),"empty slot");
    }
    I64 assign(){
        int m=n+1;
        int link[N+1],from[N+1];fill_n(link,m+1,-1);
        I64 row[N+1]{},col[N+1]{};
        for(int i=0;i<m;i++){
            int j=m;link[m]=i;
            I64 v[N];bool seen[N+1]{};fill_n(v,m,INF);
            do{
                int a=link[j],k=-1;I64 d=INF;seen[j]=true;
                for(int b=0;b<m;b++)if(!seen[b]){
                    if(allowed[a][b]){
                        I64 z=-gain[a][b]-row[a]-col[b];
                        if(z<v[b]){v[b]=z;from[b]=j;}
                    }
                    if(v[b]<d){d=v[b];k=b;}
                }
                ensure(k>=0,"no perfect assignment");
                for(int b=0;b<=m;b++){
                    if(seen[b]){row[link[b]]+=d;col[b]-=d;}
                    else if(b<m&&v[b]<INF)v[b]-=d;
                }
                j=k;
            }while(link[j]>=0);
            while(j!=m){int k=from[j];link[j]=link[k];j=k;}
        }
        I64 sum=0;
        for(int i=0;i<=n;i++){
            dual[i]=-row[i]-col[i];sum+=dual[i];
            for(int j=0;j<=n;j++)if(allowed[i][j])ensure(-row[i]-col[j]>=gain[i][j],"infeasible dual");
        }
        for(int i=0;i<n;i++)salary[i]=clamp<I64>(dual[i],-10000000000000LL,10000000000000LL);
        return sum+carry;
    }
    // F_t(p,i) has not yet paid the star at i. The best profile L pays
    // the lowest allowed t differences. Demoting s from L costs low-d_s.
    // Promoting p costs d_p-high. Swapping both costs d_p-d_s.
    // Store two origins for each class to prevent p=i_next.
    template<bool reverse>
    void fold(int t,int i,Step &out){
        auto &p=pr[t][i];
        I64 high=reverse?-p.low:p.high;
        I64 low=reverse?-p.high:p.low;
        I64 fixed=p.amount+salary[i];
        int prev=t+(reverse?1:-1);
        Runners A,B;
        if(prev<0||prev>=n){
            if(reverse?allowed[i][n]:allowed[n][i])
                A.put(reverse?adjust[i][n]:adjust[n][i],n);
        }else{
            const Step *d=reverse?bw[prev]:fw[prev];
            const Profile *v=pr[prev];
            for(int j:active[prev]){
                if(reverse?!allowed[i][j]:!allowed[j][i])continue;
                bool entry=v[j].early[i]^reverse;
                I64 h=d[j].value(entry,i,reverse?-delta[j][i]:delta[j][i]);
                if(h<=NONE)continue;
                h+=reverse?adjust[i][j]:adjust[j][i];
                if(p.early[j]^reverse)A.put(h,j);
                else B.put(h-(reverse?-delta[i][j]:delta[i][j]),j);
            }
        }
        // A successor outside L has either an ordinary predecessor or a
        // promoted one. A successor in L is demoted (or swapped).
        I64 a=A.a,b=B.a;
        I64 br=(b==NONE||high==NONE)?NONE:b+high;
        I64 al=(a==NONE||low==-NONE)?NONE:a-low;
        auto set=[&](I64 &best,I64 &next,int &id,I64 m,I64 q,I64 r,int j){
            if(max(m,q)==NONE){best=next=NONE;id=-1;return;}
            best=max(m,q)-fixed;
            id=m>q?j:-1;
            next=max(q,r)==NONE?NONE:max(q,r)-fixed;
        };
        set(out.right,out.altR,out.preR,br,a,(B.b==NONE||high==NONE)?NONE:B.b+high,B.via);
        set(out.left,out.altL,out.preL,al,b,(A.b==NONE||low==-NONE)?NONE:A.b-low,A.via);
    }
    template<bool rev> void pass(){
        for(int q=0;q<n;q++){
            int t=rev?n-1-q:q;
            for(int i:active[t])fold<rev>(t,i,rev?bw[t][i]:fw[t][i]);
        }
    }
    void evaluate(){
        ++sweep;
        constant=accumulate(salary,salary+n,I64(0))+carry;
        pass<false>();pass<true>();
        last=NONE;
        for(int i=0;i<=n;i++){
            fill_n(marginal[i],n+1,NONE);
            fill_n(slots[i],n+1,NONE);
        }
        for(int i:active[n-1])if(allowed[i][n]&&fw[n-1][i].right>NONE){
            last=max(last,fw[n-1][i].right+adjust[i][n]+constant);
            marginal[i][n]=slots[n-1][i]=fw[n-1][i].right+adjust[i][n]+constant;
        }
        ensure(last!=NONE,"no relaxed path");
        I64 inverse=NONE;
        for(int i:active[0])if(allowed[n][i]&&bw[0][i].right>NONE){
            marginal[n][i]=bw[0][i].right+adjust[n][i]+constant;
            inverse=max(inverse,marginal[n][i]);
        }
        ensure(inverse==last,"forward/backward optimum mismatch");
        for(int t=0;t+1<n;t++){
            auto &v=pr[t];auto &u=pr[t+1];
            for(int i:active[t]){
                const Step &p=fw[t][i];
                I64 slot=NONE;
                for(int j:active[t+1])if(allowed[i][j]){
                    I64 x=p.value(v[i].early[j],j,delta[i][j]);
                    if(x==NONE)continue;
                    I64 y=bw[t+1][j].value(!u[j].early[i],i,-delta[j][i]);
                    if(y==NONE)continue;
                    I64 val=x+y+adjust[i][j]+constant;
                    slot=max(slot,val);
                    marginal[i][j]=max(marginal[i][j],val);
                }
                slots[t][i]=slot;
            }
        }
        for(int t=0;t<n;t++){
            ensure(*max_element(slots[t],slots[t]+n)==last,"slot split mismatch");
            for(int i=0;i<n;i++)bests[t][i]=min(bests[t][i],slots[t][i]);
        }
        for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)bestm[i][j]=min(bestm[i][j],marginal[i][j]);
        lowest=min(lowest,last);
    }
    // A feasible assignment with the largest possible minimum edge weight.
    // Augment one row at a time by a widest alternating path. Saturated
    // reverse edges have infinite width. Maintain the minimum chosen width.
    I64 bottleneck(I64 (*w)[N],int m){
        vector<int> row(m,-1),col(m,-1),parent(m,-1);
        vector<I64> value(m);
        I64 limit=INF;
        for(int root=0;root<m;root++){
            fill(value.begin(),value.end(),NONE);
            Set done;
            int r=root;I64 level=limit;
            for(;;){
                int pick=-1;I64 best=NONE;
                for(int j=0;j<m;j++)if(!done[j]){
                    I64 v=min(level,w[r][j]);
                    if(v>value[j]){value[j]=v;parent[j]=r;}
                    if(value[j]>best||(value[j]==best&&col[j]<0)){pick=j;best=value[j];}
                }
                ensure(best>NONE&&pick>=0,"no bottleneck matching");
                done.set(pick);level=best;
                if(col[pick]<0){
                    while(pick>=0){
                        int a=parent[pick];col[pick]=a;swap(row[a],pick);
                    }
                    limit=level;break;
                }
                r=col[pick];
            }
        }
        // Conditional bottleneck for (i,row[j]) is the largest threshold
        // supporting i -> j and a return path j -> i, capped by limit.
        vector<I64> d(m*m);
        for(int i=0;i<m;i++)for(int j=0;j<m;j++)d[i*m+j]=(i==j?limit:min(limit,w[i][row[j]]));
        for(int k=0;k<m;k++)for(int i=0;i<m;i++){
            I64 x=d[i*m+k];if(x<=NONE||i==k)continue;
            I64 *u=d.data()+i*m,*v=d.data()+k*m;
            for(int j=0;j<m;j++)u[j]=max(u[j],min(x,v[j]));
        }
        for(int i=0;i<m;i++)for(int j=0;j<m;j++)w[i][row[j]]=min(w[i][row[j]],d[j*m+i]);
        return limit;
    }
    I64 beforeMatch=INF,matchSlot=INF,matchArc=INF;
    void finish(I64 ap){
        beforeMatch=lowest;
        matchSlot=bottleneck(bests,n);matchArc=bottleneck(bestm,n+1);
        lowest=min({lowest,ap,matchSlot,matchArc});
        // Every event is bounded by every unconditional certificate.
        for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
           if(i<n&&j<n)bests[i][j]=min(bests[i][j],lowest);
           bestm[i][j]=min(bestm[i][j],lowest);
        }
    }
    // Uniform mixture of all choices of the splitting layer. For a step
    // a=(p,i) -> b=(i,s), n*fee = U + T(b) - T(a) - n*reward,
    // where T(a)=(n-t)*F(a)-t*B(a). Total fee = U - walk reward.
    // Caller must evaluate() once before each price() and must do it
    // again before reading any updated marginals.
    I64 price(){
        const I big=I(1)<<110;
        struct MinPair {
            I x=I(1)<<110,y=I(1)<<110;
            int src=-1;
            // Each neighbor is submitted just once.
            void add(I value,int j){
                if(value<x){y=x;x=value;src=j;}
                else if(value<y)y=value;
            }
            I get(int j)const{return j==src?y:x;}
        };
        vector<I64> table(n*n,INF);
        const I U=I(last)-constant;
        for(int t=0;t<n;t++)for(int i:active[t]){
            const Profile &v=pr[t][i];
            MinPair early,late;
            if(t==0){
                if(allowed[n][i])early.add(-I(n)*adjust[n][i],n);
            }else for(int j:active[t-1])if(allowed[j][i]){
                I64 x=fw[t-1][j].value(pr[t-1][j].early[i],i,delta[j][i]);
                I64 y=bw[t][i].value(!v.early[j],j,-delta[i][j]);
                if(x<=NONE||y<=NONE)continue;
                I a=I(t)*y-I(n-t)*(I(x)+adjust[j][i]);
                if(v.early[j])early.add(a,j);
                else late.add(a+I(n)*delta[i][j],j);
            }
            I best=big;
            auto use=[&](int j,I b,bool demote){
                I a=big;
                if(demote){
                    b-=I(n)*delta[i][j];
                    a=late.get(j);
                    if(v.low!=-NONE)a=min(a,early.get(j)+I(n)*v.low);
                }else{
                    a=early.get(j);
                    if(v.high!=NONE)a=min(a,late.get(j)-I(n)*v.high);
                }
                best=min(best,a+b);
            };
            if(t==n-1){
                if(allowed[i][n])use(n,-I(n)*adjust[i][n],false);
            }else for(int j:active[t+1])if(allowed[i][j]){
                I64 x=fw[t][i].value(v.early[j],j,delta[i][j]);
                I64 y=bw[t+1][j].value(!pr[t+1][j].early[i],i,-delta[j][i]);
                if(x<=NONE||y<=NONE)continue;
                use(j,I(n-1-t)*x-I(t+1)*(I(y)+adjust[i][j]),v.early[j]);
            }
            if(best>=big/2)continue;
            I fee=U+best+I(n)*(I(v.amount)+salary[i]);
            ensure(fee>=0,"negative step fee");
            // Round down before assigning. Clipping is also a relaxation.
            table[i*n+t]=I64(min<I>(fee/n,(-NONE)/(8*n)));
        }
        // Minimize total fees using a primal-dual assignment.
        int link[N+1]{},from[N+1]{};
        I row[N+1]{},col[N+1]{};
        for(int i=1;i<=n;i++){
            link[0]=i;int j=0;
            bool seen[N+1]{};
            I slack[N+1];fill_n(slack,n+1,big);
            do{
                seen[j]=true;
                int a=link[j],k=-1;
                I d=big;
                for(int b=1;b<=n;b++)if(!seen[b]){
                    I64 z=table[(a-1)*n+b-1];
                    if(z<INF){
                        I e=I(z)-row[a]-col[b];
                        if(e<slack[b]){slack[b]=e;from[b]=j;}
                    }
                    if(slack[b]<d){d=slack[b];k=b;}
                }
                ensure(k>0,"price assignment infeasible");
                for(int b=0;b<=n;b++){
                    if(seen[b]){row[link[b]]+=d;col[b]-=d;}
                    else if(slack[b]<big)slack[b]-=d;
                }
                j=k;
            }while(link[j]);
            while(j){int k=from[j];link[j]=link[k];j=k;}
        }
        I charge=0,lo=big,hi=-big;
        I newPay[N];
        for(int i=0;i<n;i++){
            for(int j=0;j<n;j++)if(table[i*n+j]<INF)
                ensure(row[i+1]+col[j+1]<=table[i*n+j],"price dual violation");
            charge+=row[i+1]+col[i+1];
            newPay[i]=I(salary[i])-row[i+1];
            lo=min(lo,newPay[i]);hi=max(hi,newPay[i]);
        }
        ensure(charge>=0&&charge<=-NONE/8,"price charge overflow");
        // All walks have exactly n visits. A common shift is free.
        I shift=(hi+lo)/2;
        if(max(hi-shift,shift-lo)>I(-NONE)/(4*n))return last;
        for(int i=0;i<n;i++)salary[i]=I64(newPay[i]-shift);
        I bound=I(last)-charge;
        ensure(bound>NONE&&bound<INF,"price bound out of range");
        return I64(bound);
    }

    void reprice(int factor){
        I64 old[N];copy_n(salary,n,old);
        I64 bound=price();
        lowest=min(bound,lowest);
        if(factor!=1){
            if(!factor)factor=max(1,(36*n+50)/100);
            I lo=I(1)<<108,hi=-lo,next[N];
            for(int i=0;i<n;i++){
                next[i]=I(old[i])+I(factor)*(I(salary[i])-old[i]);
                lo=min(lo,next[i]);hi=max(hi,next[i]);
            }
            I shift=(lo+hi)/2;
            if(max(hi-shift,shift-lo)<=(-NONE)/(4*n))
                for(int i=0;i<n;i++)salary[i]=I64(next[i]-shift);
        }
        evaluate();
        if(factor==1)ensure(last<=bound,"price update increased the bound");
    }
    Interval estimate(I64 w)const{
        // The exact scaled tangent of any feasible solution is also at
        // most Z*100000*(n-1)/H and at least -2Z. This keeps exponent
        // products within 128 bits even for a very weak relaxation.
        w=min<I64>(w,up(I(Z)*100000*(n-1),H));
        ensure(w>=-2*Z,"infeasible or out-of-range bound");
        return exponential(H,Q+100000LL*(n-1),I(capB)*(I(Z)*(Q-H)+I(H)*w)-I(H)*Z*order.lower,I(Z)*capB*H);
    }
    void report(I64 ap){
        int cut=0,keep=0,forcedSlots=0,removedSlots=0,reached=0;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(allowed[i][j]){
            ++keep;
            reached+=bestm[i][j]>NONE;
            cut+=bestm[i][j]<=target;
        }
        for(int i=0;i<n;i++){
            int viable=0;
            for(int t=0;t<n;t++)if(pr[t][i].ok){
                removedSlots+=bests[t][i]<=target;
                viable+=bests[t][i]>target;
            }
            forcedSlots+=viable==1;
        }
        auto lim=estimate(lowest);
        if(anchored)ensure(lim.hi>=actual(base).lo,"upper under incumbent");
        cerr<<"n="<<n<<" before="<<rawAllowed<<" budget="<<directDrop<<" arcs="<<keep<<" priced="<<cut<<" structural="<<(keep-reached)
            <<" slots="<<nSlots<<" rejected="<<removedSlots<<" forced="<<forcedSlots
            <<" anchored="<<anchored<<" rounds="<<sweep<<" AP="<<show(estimate(ap).hi)
            <<" raw="<<show(estimate(beforeMatch).hi)<<" hallT="<<show(estimate(matchSlot).hi)<<" hallE="<<show(estimate(matchArc).hi)<<" upper="<<show(lim.hi)<<" lower="<<show(actual(base).lo)
            <<" mu="<<mu<<" sec="<<fixed<<setprecision(5)<<sec()<<"\n";
    }
};
// Test the pricing and every reported marginal against exhaustive orders.
void selfTest(){
    mt19937 rng(1301563);I64 scanned=0,valid=0,cut=0,tested=0,triples=0;
    capB=1000000000000000LL;
    for(int trial=0;trial<120;trial++){
        n=2+trial%7;Q=fixedBill=0;flat=true;
        for(int i=0;i<=n;i++){
            pre[i].clear();post[i].clear();preds[i].reset();succs[i].reset();
            for(int j=0;j<=n;j++)arc[i][j]={};
        }
        for(int i=0;i<n;i++){
            Q+=int(rng()%100001);
            Lo[i]=trial%3?int(rng()%(1+i)):0;
            Hi[i]=trial%3?int(i+rng()%(n-i)):n-1;
            job[i]={I64(trial%10?rng()%50001:0),I64(1+rng()%10000)};
            fixedBill+=job[i].tok*317+job[i].fee*133;
            flat&=flip(job[i],job[0])==0;
            for(int j=0;j<n;j++)if(i!=j)arc[i][j]={int(rng()%100001),int(rng()%1001)};
            for(int j=0;j<i;j++)if(trial%4&&rng()%6==0){
                pre[i].push_back(j);post[j].push_back(i);
                preds[i]|=preds[j];preds[i].set(j);
            }
        }
        for(int i=n-1;i>=0;i--)for(int j:post[i]){
            succs[i]|=succs[j];succs[i].set(j);
        }
        Seq p(n);iota(p.begin(),p.end(),0);
        Sol ref=eval(p);capB=ref.bill+(trial%2?ref.bill/3:0);
        auto e=make_unique<Engine>();e->witness=p;e->mu=1+trial%24;e->mix=trial%3==0?0:trial%3==1?38:100;
        e->init();I64 ap=e->assign();e->evaluate();
        if(trial%3==1){for(int i=0;i<n;i++)e->salary[i]=int(rng()%100000001)-50000000;e->evaluate();}
        for(int k=0;k<3;k++){
            e->reprice(k==0?1:k==1?0:20);
        }
        e->finish(ap);I64 upper=e->estimate(e->lowest).hi;
        do{
            ++scanned;
            Sol z=eval(p);if(z.bill>capB)continue;
            ++valid;
            I64 val=I(Z)*z.arcs.gain/e->H-(Z/S)*z.arcs.risk-up(I(Z)*(z.bill-e->order.lower),capB);
            bool improves=compareSol(z,ref)>0;
            ensure(e->lowest>=val&&ap>=val,"bound below feasible linear value");
            ensure(upper>=actual(z).lo,"score ceiling violation");
            int q=n;
            for(int t=0;t<n;t++){
                int j=p[t];
                ensure(e->allowed[q][j]&&e->bestm[q][j]>=val&&e->bests[t][j]>=val,"missed a true path");
                if(improves)ensure(e->target<e->bestm[q][j]&&e->target<e->bests[t][j],"cut an improvement");
                q=j;++triples;
            }
            ensure(e->allowed[q][n]&&e->bestm[q][n]>=val,"end failure");
        }while(next_permutation(p.begin(),p.end()));
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(e->allowed[i][j]){
            ++tested;cut+=e->bestm[i][j]<=e->target;
        }
    }
    cerr<<"checked=120 orders="<<scanned<<" feasible="<<valid<<" events="<<triples
        <<" candidates="<<tested<<" rejected="<<cut<<'\n';
}
int program(int argc,char**argv){
    bool witness=false;int mix=0,mu=1,steps=0,jump=1;
    for(int k=1;k<argc;k++){
        string opt=argv[k];
        if(opt=="--witness")witness=true;
        else if(opt=="--mix"&&k+1<argc)mix=stoi(argv[++k]);
        else if(opt=="--mu"&&k+1<argc)mu=stoi(argv[++k]);
        else if(opt=="--jump"&&k+1<argc)jump=stoi(argv[++k]);
        else if(opt=="--steps"&&k+1<argc)steps=stoi(argv[++k]);
        else if(opt=="--self-test"){selfTest();return 0;}
        else return 2;
    }
    ensure(0<=mix&&mix<=100,"mix out of range");
    AstraTextReader r;
    ensure(r.load(),"expected feasible instance");
    auto e=make_unique<Engine>();e->mix=mix;ensure(mu>=1&&mu<=80,"mu");e->mu=mu;
    if(witness){
        e->witness.resize(n);
        for(int&i:e->witness){ensure(r.number(i,1,n,false,true),"bad witness");--i;}
        ensure(eval(e->witness).bill<=capB,"invalid witness");
    }
    ensure(r.finish(),"unexpected input");
    if(n==1){
        auto x=eval(Seq{0});ensure(x.bill<=capB,"budget infeasible");
        cerr<<"n=1 upper="<<show(actual(x).hi)<<" lower="<<show(actual(x).lo)<<"\n";return 0;
    }
    e->init();
    I64 ap=e->assign();e->evaluate();
    ensure(jump>=0&&jump<=500,"jump");
    ensure(steps>=0&&steps<=100,"steps");
    for(int k=0;k<steps;k++){
        e->reprice(jump);
    }
    e->finish(ap);e->report(ap);
    return 0;
}
} // namespace
int main(int argc,char **argv){
    try{return routing::program(argc,argv);}
    catch(const exception& e){cerr<<"error: "<<e.what()<<'\n';return 3;}
}
