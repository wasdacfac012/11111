// Astra V15a. Trial with conditional passage probabilities on structurally narrow windows.
// V14 independent fused Tide + mixed branches; not formal frozen Tide.
// Astra V14b single-thread, no files or external witness needed.
// Generated V14 single-process standalone research prototype.
// Not formal frozen portfolio; see warm_single_README.md.
#include <bits/stdc++.h>
#include <sys/resource.h>
#if defined(__GLIBC__)
#include <malloc.h>
#endif
using namespace std;

namespace astra17compat {
template<class To,class From>
inline To bit_cast(const From& x) noexcept {
 static_assert(sizeof(To)==sizeof(From),"bit cast width");
 static_assert(std::is_trivially_copyable<To>::value&&std::is_trivially_copyable<From>::value,"bit cast trivial");
 To y; std::memcpy(&y,&x,sizeof(To)); return y;
}
template<class U> inline int countr_zero(U x) noexcept {
 static_assert(std::is_unsigned<U>::value,"unsigned bit count");
 static_assert(sizeof(U)<=sizeof(unsigned long long),"bit count width");
 if(!x)return std::numeric_limits<U>::digits;
 if constexpr(sizeof(U)<=sizeof(unsigned))return __builtin_ctz(static_cast<unsigned>(x));
 else return __builtin_ctzll(static_cast<unsigned long long>(x));
}
}
// AstraJoint. A stand-alone upper-bound calculator, no solution generation.
// Input is the instance, optionally followed by a 1-based permutation
// when the first argument is '-'. Without arguments, no witness is used.
// Build with -std=c++17 -O3. See RESULTS.md for diagnostics and assumptions.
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


namespace routing {
using Z=__int128_t;using L=long long;using VD=vector<double>;using VL=vector<L>;
constexpr L T=10000000000LL, M=1000000,inf=1LL<<58;
constexpr double Scale=10000000.; // 1 unit is 1e-3 log points
L downward(Z n,L b){Z v=n/b-(n%b<0);if(v<=-inf||v>=inf)throw overflow_error("coefficient");return L(v);}
L upward(Z n,L b){return -downward(-n,b);}
struct Cost{
 int X[Max],Y[Max],P[Max],O[Max],anchor[Max];
 L A[Max],area[Max],C;
 int alpha,beta;
 L mu;int H,k,step,tot;
 vector<int> which;
 vector<L> coef;
 int locate(int s)const{int q=which[s>>8];while(q+1<n&&X[q+1]<=s)++q;return q;}
 L dZ(int s,L&den)const{
   int q=locate(s),z=s-X[q];den=X[q+1]-X[q];return 2LL*Y[q]*den+(2LL*z+1)*(Y[q+1]-Y[q]);
 }
 L Z0(int s,bool ceil)const{
   int q=locate(s),z=s-X[q],h=X[q+1]-X[q],p=Y[q+1]-Y[q];return area[q]+2LL*Y[q]*z+(1LL*p*z*z+(ceil?h-1:0))/h;
 }
 L charge(L m)const{return downward(Z(T/M)*mu*m,4*capB);}
 L credit(int i,int r)const{return upward(Z(T/M)*mu*coef[i]*r,capB);}
 L arcBenefit(int i,int j)const{return upward(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk;}
 void build(int a,int b,L mul,int h,int nb){
   alpha=a;beta=b;mu=mul;H=h;k=nb;
   vector<int> id(n);iota(id.begin(),id.end(),0);coef.resize(n);
   for(int i:id){P[i]=job[i].fee+b;O[i]=job[i].tok+a;assert(P[i]>0&&O[i]>0);coef[i]=a*job[i].fee-b*job[i].tok;}
   P[n]=O[n]=anchor[n]=0;A[n]=0;
   sort(id.begin(),id.end(),[&](int i,int j){return 1LL*O[i]*P[j]<1LL*O[j]*P[i];});
   X[0]=Y[0]=0;area[0]=0;C=fixedBill-1LL*a*b*n*(n-1)/2;
   for(int j=0;j<n;j++){
      int i=id[j];anchor[i]=X[j];X[j+1]=X[j]+O[i];Y[j+1]=Y[j]+P[i];
      area[j+1]=area[j]+L(O[i])*(Y[j]+Y[j+1]);
      A[i]=area[j+1]-area[j]-2LL*P[i]*X[j];
      C+=1LL*P[i]*X[j]-job[i].tok*b*(n-1);
   }
   tot=X[n];step=tot/k+1;
   int idx=0;
   for(int s=0;s<=tot;s+=256){while(idx+1<n&&X[idx+1]<=s)idx++;which.push_back(idx);}
 }
 int bin(int s)const{return s/step;}
} c;
struct Edge{
 int i,j,lo,hi,d,m,b;L a,g,top;
 L val(int s) const{return a+L(s)*b+c.Z0(s,0)-c.Z0(s+d,1);}
 bool positive(int s) const{
    L x,y;L u=c.dZ(s,x),v=c.dZ(s+d,y);
    return (Z(b)*x+u)*y>=Z(v)*x;
 }
 void price(int u=0,int v=0){
    d=c.O[i]+c.O[j];a=c.A[i]+c.A[j]+2LL*c.O[i]*c.P[j]-1LL*u*c.anchor[i]+1LL*v*(c.anchor[j]-c.O[i]);
    b=2*(c.P[i]+c.P[j])+u-v;
    int l=lo,r=hi;
    while(l<r){int t=(l+r)/2;if(positive(t))r=t;else l=t+1;}
    m=l;g=c.arcBenefit(i,j);top=g-c.charge(val(m));
 }
 template<class Callback>void modes(Callback cb)const{
    for(int s=lo;s<=hi;){
       int k=c.bin(s),h=c.bin(s+c.O[i]);
       int e=min(hi,min((k+1)*c.step-1,(h+1)*c.step-1-c.O[i]));
       int x=clamp(m,s,e);
       cb(i*c.k+k,j*c.k+h,g-c.charge(val(x)),x);
       s=e+1;
    }
 }
};
struct Bound{
 int lo[Max][Max],hi[Max][Max];bitset<Max> prec[Max],succ[Max];
 vector<Edge> edge; int key[Max][Max];
 vector<vector<int>> row,col;
 void build(){
   row.resize(n+1);col.resize(n+1);
   vector<int> order(n);iota(order.begin(),order.end(),0);sort(order.begin(),order.end(),[](int x,int y){return c.O[x]<c.O[y];});
   for(int i=0;i<n;i++){
      prec[i]=preds[i];for(int j=0;j<n;j++)if(i!=j&&Hi[j]<=Lo[i])prec[i].set(j);
   }
   for(int x=0;x<n;x++)for(int i=0;i<n;i++)if(prec[i][x])prec[i]|=prec[x];
   for(int i=0;i<n;i++){if(prec[i][i])throw logic_error("inconsistent windows");for(int j=0;j<n;j++)if(prec[i][j])succ[j][i]=1;}
   // Rank t of job i fixes the number of earlier jobs. Mandatory predecessors
   // and successors include tasks forced by deadlines or release ranks.
   for(int i=0;i<n;i++){
     Lo[i]=max(Lo[i],int(prec[i].count()));Hi[i]=min(Hi[i],n-1-int(succ[i].count()));
     for(int r=Lo[i];r<=Hi[i];++r){
        int fix=0,num=0,total=0,freeCost[Max];bool bad=false;
        for(int j:order)if(i!=j){
           bool l=prec[i][j]||Hi[j]<=r, h=succ[i][j]||Lo[j]>=r;
           if(l&&h){bad=true;break;}
           if(l)fix+=c.O[j],num++;
           else if(!h)freeCost[total++]=c.O[j];
        }
        if(bad||num>r||r>num+total){lo[i][r]=1;hi[i][r]=0;continue;}
        int left=fix,right=fix;
        for(int p=0;p<r-num;p++){left+=freeCost[p];right+=freeCost[total-1-p];}
        lo[i][r]=left;hi[i][r]=right;
     }
   }
   memset(key,-1,sizeof(key));edge.reserve(n*n+n);
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j){
     int left=INT_MAX,right=-1;
     if(i==n){if(!Lo[j]&&prec[j].none())left=right=0;}
     else if(j==n){if(Hi[i]==n-1&&succ[i].none())left=right=c.tot-c.O[i];}
     else{
        if(prec[i][j]||(succ[i]&prec[j]).any())continue;
        for(int r=max(Lo[i],Lo[j]-1);r<=min(Hi[i],Hi[j]-1);r++){
          int l=max(lo[i][r],lo[j][r+1]-c.O[i]),h=min(hi[i][r],hi[j][r+1]-c.O[i]);
          if(l<=h){left=min(left,l);right=max(right,h);}
        }
     }
     if(left>right)continue;
     int z=edge.size();key[i][j]=z;row[i].push_back(z);col[j].push_back(z);
     Edge e{};e.i=i;e.j=j;e.lo=left;e.hi=right;e.price();edge.push_back(e);
   }
 }
} graph;
struct Match{
 // Max-weight perfect assignment and exact forced-edge penalty matrix.
 int n;vector<VL>w,d;VL u,v;vector<int> owner,mate;L score;
 Match(int m):n(m),w(m,VL(m,-inf)){}
 void solve(){
    // Max cost magnitude at most 4e13, reduced costs nonnegative.
    // An alternating path telescopes to at most 2*n*max + dual span.
    for(auto &row:w)for(auto z:row)if(z!=-inf && abs(z)>40000000000000LL)
        throw overflow_error("assignment range");
    u.assign(n+1,0);v.assign(n+1,0);owner.assign(n+1,-1);mate.resize(n);
    vector<int> from(n);vector<L> value(n);
    for(int i=0;i<n;++i){
       int j=n;owner[j]=i;fill(value.begin(),value.end(),inf);bitset<Max+1>seen;
       do{
          int a=owner[j],b=-1;L dd=inf;seen.set(j);
          for(int h=0;h<n;h++)if(!seen[h]){
             if(w[a][h]!=-inf){
                L z=-w[a][h]-u[a]-v[h];
                if(z<value[h])value[h]=z,from[h]=j;
             }
             if(value[h]<dd)dd=value[h],b=h;
          }
          if(b<0)throw logic_error("no perfect matching");
          for(int h=0;h<=n;h++){
             if(seen[h])u[owner[h]]+=dd,v[h]-=dd;
             else if(h<n&&value[h]<inf)value[h]-=dd;
          }
          j=b;
       }while(owner[j]!=-1);
       while(j!=n){int h=from[j];owner[j]=owner[h];j=h;}
    }
    score=0;
    for(int j=0;j<n;j++){
       int i=owner[j];mate[i]=j;score+=w[i][j];
       if(w[i][j]==-inf||u[i]+v[j]+w[i][j]!=0)throw logic_error("dual mismatch");
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)assert(w[i][j]==-inf||-w[i][j]>=u[i]+v[j]);
 }
 void apsp(){
    d.assign(n,VL(n,inf));
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(w[i][j]!=-inf)d[i][owner[j]]=-w[i][j]-u[i]-v[j];
    for(int k=0;k<n;k++)for(int i=0;i<n;i++)if(d[i][k]<inf){
       L b=d[i][k];auto a=d[i].data(),z=d[k].data();
       for(int j=0;j<n;j++)a[j]=min(a[j],b+z[j]);
    }
 }
 L penalty(int i,int j)const{
   if(w[i][j]==-inf)return inf;
   return -w[i][j]-u[i]-v[j]+d[owner[j]][i];
 }
};
struct Smooth{
 int nk,dim,q0,z0,r0; double tau;
 vector<pair<int,int>> precedence;
 VD slope,shift,moment;
 struct Term{int a,b,z;float value;};
 vector<vector<Term>> f;
 vector<vector<pair<int,int>>> good;
 vector<VD> credits;
 vector<double>tmp;
 VD x;
 double dot(const VD&a,const VD&b){return inner_product(a.begin(),a.end(),b.begin(),0.0);}
 inline double exponential(double v){if(v< -23.)return 0;return exp(v);}
 void build(int width,const Match& base){
   nk=(n+1)*c.k;z0=2*nk;q0=z0+n+1;r0=q0+n;
   for(int i=0;i<n;i++)for(int j:post[i])if(Hi[i]>=Lo[j])precedence.push_back({i,j});
   dim=r0+int(precedence.size());
   x.assign(dim,0);for(int r=r0;r<dim;r++)x[r]=0.17;f.resize(n+1);good.resize(n);credits.resize(n);
   for(int j=0;j<=n;j++)x[z0+j]=base.v[j]/Scale;
   for(int i=0;i<n;i++){
      for(int t=0;t<n;t++){
         bool ok=Lo[i]<=t&&t<=Hi[i]&&graph.lo[i][t]<=graph.hi[i][t];
         good[i].emplace_back(ok?c.bin(graph.lo[i][t]):1,ok?c.bin(graph.hi[i][t]):0);
         credits[i].push_back(c.credit(i,t)/Scale);
      }
   }
   augment(width,base);
 }
 vector<char>flag;
 void augment(int width,const Match& dual){
   flag.resize(graph.edge.size());
   auto add=[&](const vector<int>&indices,int k){
     if(k<=0)return;
     auto a=indices;auto score=[&](int r){auto&e=graph.edge[r];return dual.w[e.i][e.j]+dual.u[e.i]+dual.v[e.j];};
     if(int(a.size())>k){nth_element(a.begin(),a.begin()+k,a.end(),[&](int r,int s){return score(r)>score(s);});a.resize(k);}
     for(int t:a)if(!flag[t]){
        flag[t]=1;auto&e=graph.edge[t];
        e.modes([&](int i,int j,L val,int){f[e.i].push_back({i,nk+j,z0+e.j,float(val/Scale)});});
     }
   };
   if(width>0)for(int i=0;i<=n;i++){
      add(graph.row[i],i==n?n:width);
      add(graph.col[i],i==n?n:width/2+1);
   }
 }
 double objective(const VD&z,VD&g){
    double y=0;g.assign(dim,0);
    for(int i=0;i<=n;i++){y-=z[z0+i];g[z0+i]=-1;}
    for(int t=0;t<n;t++){y+=z[q0+t];g[q0+t]=1;}
    double itau=1./tau;
    for(int i=0;i<=n;i++){
       double ma=-1e300;int m=f[i].size();tmp.resize(m);
       for(int t=0;t<m;++t){
          auto&r=f[i][t];double val=r.value+z[r.a]+z[r.b]+z[r.z];tmp[t]=val;ma=max(ma,val);
       }
       double tot=0;for(auto&a:tmp){a=exponential((a-ma)*itau);tot+=a;}
       y+=ma+tau*log(tot);double w=1./tot;
       for(int t=0;t<m;t++)if(tmp[t]>0){
           auto&r=f[i][t];double v=tmp[t]*w;g[r.a]+=v;g[r.b]+=v;g[r.z]+=v;
       }
    }
    slope.assign(n,0);shift.assign(n,0);moment.assign(n,0);
    for(int r=r0;r<dim;r++){
       auto [i,j]=precedence[r-r0];
       double lambda=z[r]*z[r]/n;
       slope[i]-=lambda;slope[j]+=lambda;shift[i]-=lambda;
    }
    double ex[Max+1],sum[Max+1],gdiff[Max+1];
    for(int i=0;i<n;i++){
       int offset=i*c.k;
       // Avoid unstable prefix cancellation for wide price variation.
       double ma=-1e300;tmp.resize(n);
       for(int k=0;k<c.k;k++){ex[k]=-z[offset+k]-z[nk+offset+k];gdiff[k]=0;}
       for(int t=Lo[i];t<=Hi[i];t++){
          auto [a,b]=good[i][t];tmp[t]=credits[i][t]-z[q0+t]+slope[i]*t+shift[i];
          if(a<=b)ma=max(ma,tmp[t]);
       }
       double eb=*max_element(ex,ex+c.k);
       double tot=0;
       for(int k=0;k<c.k;k++)sum[k]=exp(max(-600.,(ex[k]-eb)*itau));
       for(int t=Lo[i];t<=Hi[i];t++){
          auto [a,b]=good[i][t];if(a>b)continue;
          const double w=exp(max(-600.,(tmp[t]-ma)*itau)); double r=0.;
          for(int k=a;k<=b;k++){r+=sum[k];gdiff[k]+=w;}
          tmp[t]=w*r;tot+=w*r;
       }
       if(tot>1e-220){
         ma+=eb;for(int k=0;k<c.k;k++)gdiff[k]*=sum[k];
       }else{
         tot=0;ma=-1e300;fill_n(gdiff,c.k,0.);
         for(int t=Lo[i];t<=Hi[i];t++){
           auto [a,b]=good[i][t];tmp[t]=credits[i][t]-z[q0+t]+slope[i]*t+shift[i];
           if(a<=b)ma=max(ma,tmp[t]+*max_element(ex+a,ex+b+1));
         }
         for(int t=Lo[i];t<=Hi[i];t++){
           auto [a,b]=good[i][t];if(a>b)continue;
           double r=0;
           for(int k=a;k<=b;k++){double v=exponential((tmp[t]+ex[k]-ma)*itau);r+=v;gdiff[k]+=v;}
           tmp[t]=r;tot+=r;
         }
       }
       y+=ma+tau*log(tot);double w=1./tot;
       for(int t=Lo[i];t<=Hi[i];t++)if(good[i][t].first<=good[i][t].second)g[q0+t]-=tmp[t]*w,moment[i]+=tmp[t]*w*t;
       for(int k=0;k<c.k;k++)g[offset+k]-=gdiff[k]*w,g[nk+offset+k]-=gdiff[k]*w;
    }
    for(int j=0;j<c.k;j++)g[n*c.k+j]=g[nk+n*c.k+j]=0;
    for(int r=r0;r<dim;r++){
       auto [i,j]=precedence[r-r0];
       g[r]=2*z[r]/n*(moment[j]-moment[i]-1);
    }
    return y;
 }
 void lbfgs(int iterations,double temp,double endTime){
    tau=temp;
    struct Hess{VD s,y;double a,r;};deque<Hess>cache;
    VD g,ng,d,xx(dim);double val=objective(x,g);double h0=tau;
    int completed=0;
    for(int k=0;k<iterations&&sec()<endTime;k++){
       d=g;
       for(auto it=cache.rbegin();it!=cache.rend();it++){
          auto&t=*it;t.a=t.r*dot(t.s,d);for(int l=0;l<dim;l++)d[l]-=t.a*t.y[l];
       }
       for(double&v:d)v*=h0;
       for(auto&t:cache){
          double a=t.a-t.r*dot(t.y,d);for(int l=0;l<dim;l++)d[l]+=a*t.s[l];
       }
       double descent=dot(g,d);if(descent<1.e-12)break;
       double step=1,next=0;
       while(step>1.e-8){
          for(int l=0;l<dim;l++)xx[l]=x[l]-step*d[l];
          next=objective(xx,ng);
          if(next<=val-1e-4*step*descent)break;
          step*=.5;
       }
       if(step<=1.e-8)break;
       Hess h;h.s.resize(dim);h.y.resize(dim);
       for(int l=0;l<dim;l++)h.s[l]=xx[l]-x[l],h.y[l]=ng[l]-g[l];
       double prod=dot(h.s,h.y);
       if(prod>1.e-12){
          h.r=1/prod;h0=min(1.0,prod/dot(h.y,h.y));cache.push_back(move(h));if(cache.size()>8)cache.pop_front();
       }
       x.swap(xx);g.swap(ng);val=next;completed++;
    }
    cerr<<"smooth "<<temp<<" "<<completed<<" loss="<<val<<" elapsed="<<sec()<<'\n';
 }
} opt;
struct Check{
 Match slot,arcs;L top=0;
 int k;VL cost;
 int rankcuts=0,direct=0,forced=0,allrank=0;
 L gap;
 Check():slot(n),arcs(n+1),k(c.k),cost((n+1)*k*2){}
 void verify(const VD&x,L threshold,bool measure){
   if(!x.empty())for(int t=0;t<int(cost.size());t++){
      if(!isfinite(x[t])||abs(x[t])>1e4)throw overflow_error("price");
      cost[t]=llround(x[t]*Scale);
   }
   VL sl(n),sh(n);
   if(!x.empty())for(int r=opt.r0;r<opt.dim;r++){
      if(!isfinite(x[r])||abs(x[r])>100.)throw overflow_error("precedence");
      auto [i,j]=opt.precedence[r-opt.r0];
      L lambda=llround(x[r]*x[r]*Scale/n);
      sl[i]-=lambda;sl[j]+=lambda;sh[i]-=lambda;
   }
   int offset=k*(n+1);
   for(int h=0;h<k;h++)assert(cost[k*n+h]==0&&cost[offset+k*n+h]==0);
   for(int i=0;i<n;i++)for(int t=Lo[i];t<=Hi[i];t++){
      int l=graph.lo[i][t],h=graph.hi[i][t];if(l>h)continue;
      L val=c.credit(i,t)+sl[i]*t+sh[i];for(int u=i*k+c.bin(l);u<=i*k+c.bin(h);u++)slot.w[i][t]=max(slot.w[i][t],val-cost[u]-cost[offset+u]);
      allrank++;
   }
   for(auto&e:graph.edge){
      L v=-inf;
      if(x.empty())v=e.top;
      else e.modes([&](int i,int j,L gain,int){v=max(v,gain+cost[i]+cost[offset+j]);});
      arcs.w[e.i][e.j]=v;
   }
   arcs.solve();slot.solve();top=arcs.score+slot.score;gap=top-threshold;
   if(measure){
      arcs.apsp();slot.apsp();
      for(int i=0;i<n;i++)for(int t=Lo[i];t<=Hi[i];t++)rankcuts+=slot.w[i][t]!=-inf&&slot.penalty(i,t)>=gap;
      for(auto&e:graph.edge){
         int i=e.i,j=e.j;L loss=arcs.penalty(i,j);
         if(loss>=gap){direct++;forced++;continue;}
         L rp=inf;
         if(i==n)rp=slot.penalty(j,0);
         else if(j==n)rp=slot.penalty(i,n-1);
         else for(int t=max(Lo[i],Lo[j]-1);t<=min(Hi[i],Hi[j]-1);t++){
            L a=slot.penalty(i,t),b=slot.penalty(j,t+1);
            // Both forced individual moves also imply both reduced costs.
            if(a>=gap-loss||b>=gap-loss)continue;
            L z= -slot.w[i][t]-slot.u[i]-slot.v[t]-slot.w[j][t+1]-slot.u[j]-slot.v[t+1];
            rp=min(rp,max({a,b,z}));
            if(rp<gap-loss)break;
         }
         if(rp>=gap-loss)forced++;
      }
   }
 }

 void dump(L threshold,L constant)const{
    cout<<"bounds "<<threshold<<" "<<constant<<" "<<top<<" "<<gap<<'\n';
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(arcs.w[i][j]!=-inf)
       cout<<"e "<<i<<" "<<j<<" "<<arcs.w[i][j]<<" "<<arcs.penalty(i,j)<<'\n';
    for(int i=0;i<n;i++)for(int t=0;t<n;t++)if(slot.w[i][t]!=-inf)
       cout<<"s "<<i<<" "<<t<<" "<<slot.w[i][t]<<" "<<slot.penalty(i,t)<<'\n';
 }
};
namespace exact {
using I=__int128_t;
constexpr I64 Scale=T;
constexpr I64 Perfect = 100*Scale;

void ensure(bool b,const char* reason){
    if(!b)throw runtime_error(reason);
}
string show(I64 x){
    string tail=to_string(x%Scale);
    return to_string(x/Scale)+"."+string(10-tail.size(),'0')+tail;
}
I up(I a,I b){return (a+b-1)/b;} // nonnegative a, strictly positive b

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

I64 ub(L H,L val){
    return exponential(H,Q+100000LL*(n-1),I(T)*(Q-H)+I(H)*val,I(T)*H).hi;
}
}

}

#ifndef ASTRA_PARETO_ENVELOPE_HPP
#define ASTRA_PARETO_ENVELOPE_HPP
#include <cstdint>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <limits>
#include <utility>

// Independent exact pruning primitives. Score scale cancels because a label
// denotes the same already-visited set and last vertex as its competitors.
// Costs include any fixed bill in all labels, in the original integer units.
namespace astra_pareto {
using I = __int128_t;
using L = std::int64_t;
constexpr L P = L(1) << 56;
constexpr L risk_scale = 500000;
struct ExpInterval { L lo, hi; };
inline I ceil_div_pos(I a, I b) { return a/b + (a%b != 0); }

// Certified interval for P*exp(-(C/B + R/500000)).
// For feasible prefix C<=B, 0<=R<=499000, exponent in [-2,0].
// Refuse invalid ranges rather than applying unjustified pruning.
inline ExpInterval exp_interval(L cost, L risk, L budget) {
    if (budget <= 0 || budget > 1000000000000000LL ||
        cost < 0 || cost > budget || risk < 0 || risk > risk_scale)
        throw std::invalid_argument("prefix exponent out of proved range");
    I num=I(cost)*risk_scale + I(budget)*risk;
    I den=I(budget)*risk_scale*4;
    // 2^56 * num <= 2^56*10^21 < 2^127.
    I yl=I(P)*num/den;
    I yh=ceil_div_pos(I(P)*num,den);
    I lo=P, hi=P, tl=P, th=P;
    for (int k=1;k<=24;++k) {
        tl=tl*yl/(I(P)*k);
        th=ceil_div_pos(th*yh,I(P)*k);
        if (k&1) { lo-=th; hi-=tl; }
        else { lo+=tl; hi+=th; }
    }
    // Remaining Taylor absolute error < P*(1/2)^25/25! < 1.
    --lo; ++hi;
    for (int t=0;t<2;++t) {
        lo=lo*lo/P;
        hi=ceil_div_pos(hi*hi,P);
    }
    return {L(lo),L(std::min<I>(hi,P))};
}

struct Label {
    L x, cost, risk;
    ExpInterval slope;
    Label(L x,L cost,L risk,L budget): x(x),cost(cost),risk(risk),slope(exp_interval(cost,risk,budget)) {
        if (x<0 || x>100000000) throw std::invalid_argument("gain range");
    }
    I j(L b) const { return I(cost)*risk_scale + I(b)*risk; }
};
struct Suffix {
    L min_gain=0, max_gain=0;
    L min_cost=0, max_cost=0;
};
inline bool compatible(const Label& v,const Label& cand,const Suffix& s,L budget) {
    // v remains budget-feasible for every suffix that is feasible for cand.
    return v.cost <= cand.cost || I(v.cost)+s.max_cost <= budget;
}
inline bool exact_same(const Label& a,const Label& b) {
    return a.x==b.x && a.cost==b.cost && a.risk==b.risk;
}
inline bool old_pareto(const Label& a,const Label& b,L budget) {
    // A stronger version of separate risk+cost ordering, already safe.
    return a.cost<=b.cost && a.x>=b.x && a.j(budget)<=b.j(budget);
}
inline I lower_diff(const Label& a,const Label& b,L g) {
    return I(a.slope.lo)*(I(a.x)+g) - I(b.slope.hi)*(I(b.x)+g);
}
inline bool pairwise(const Label& a,const Label& b,const Suffix& s,L budget) {
    if (!compatible(a,b,s,budget)) return false;
    if (a.x>=b.x && a.j(budget)<=b.j(budget)) return true;
    return lower_diff(a,b,s.min_gain)>=0 && lower_diff(a,b,s.max_gain)>=0;
}

// Certifies complete coverage of integer suffix-gain range by the union of
// domains where some other label's lower affine line beats cand's upper line.
// Each such domain is a prefix, suffix, empty, or full interval: at most two
// extrema are needed. O(k) time and O(1) workspace; skip optionally excludes
// a current candidate when testing whether an existing label can be deleted.
inline bool envelope(const Label& cand,const std::vector<Label>& others,
                     const Suffix& s,L budget,int skip=-1) {
    if (I(cand.cost)+s.min_cost>budget) return true;
    if (s.min_gain<0 || s.max_gain<s.min_gain)
        throw std::invalid_argument("gain interval");
    L covered_lo=s.min_gain-1, covered_hi=s.max_gain+1;
    for (int h=0;h<(int)others.size();++h) {
        if (h==skip) continue;
        const auto& a=others[h];
        if (!compatible(a,cand,s,budget)) continue;
        if (a.x>=cand.x && a.j(budget)<=cand.j(budget)) return true;
        I dl=lower_diff(a,cand,s.min_gain), dr=lower_diff(a,cand,s.max_gain);
        if (dl>=0 && dr>=0) return true;
        if (dl<0 && dr<0) continue;
        I slope=I(a.slope.lo)-cand.slope.hi;
        if (dl>=0) {
            // slope<0, last integer where dl+slope*(g-lo)>=0.
            covered_lo=std::max(covered_lo,s.min_gain+L(dl/(-slope)));
        } else {
            // slope>0, first integer where difference becomes nonnegative.
            covered_hi=std::min(covered_hi,s.min_gain+L(ceil_div_pos(-dl,slope)));
        }
        if (covered_lo+1>=covered_hi) return true;
    }
    return false;
}

// A safe conditional cost bound based on all independently cheapest pair
// orientations. Entries pair_min[i][j] symmetric; pair_max symmetric.
// The caller should encode transitive precedence and provably forced order.
struct PrefixBill {
    int n;
    std::vector<L> out, price;
    std::vector<std::vector<L>> mn,mx;
    std::vector<L> delta, max_delta;
    std::vector<unsigned char> live;
    L lower,upper;
    PrefixBill(std::vector<L> outputs,std::vector<L> prices,L fixed,
               const std::vector<std::vector<unsigned char>>& forced_before)
        :n((int)outputs.size()),out(std::move(outputs)),price(std::move(prices)),
         mn(n,std::vector<L>(n)),mx(n,std::vector<L>(n)),delta(n),max_delta(n),
         live(n,1),lower(fixed),upper(fixed) {
        for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){
            L a=out[i]*price[j],b=out[j]*price[i];
            if(forced_before[i][j])mn[i][j]=mx[i][j]=a;
            else if(forced_before[j][i])mn[i][j]=mx[i][j]=b;
            else mn[i][j]=std::min(a,b),mx[i][j]=std::max(a,b);
            mn[j][i]=mn[i][j];mx[j][i]=mx[i][j];
            lower+=mn[i][j];upper+=mx[i][j];
        }
        for(int i=0;i<n;++i)for(int j=0;j<n;++j)if(i!=j){
            delta[i]+=out[i]*price[j]-mn[i][j];
            max_delta[i]+=out[i]*price[j]-mx[i][j];
        }
    }
    // Only call for topologically/window-legal next tasks; delta is then >=0.
    L lower_if(int j) const { return lower+delta[j]; }
    L upper_if(int j) const { return upper+max_delta[j]; }
    void take(int j){
        if(j<0||j>=n||!live[j])throw std::invalid_argument("prefix choice");
        lower+=delta[j];upper+=max_delta[j];live[j]=0;
        for(int k=0;k<n;++k)if(live[k]){
            delta[k]-=out[k]*price[j]-mn[k][j];
            max_delta[k]-=out[k]*price[j]-mx[k][j];
        }
    }
};
}
#endif

namespace astra_chain {
using namespace routing;
using AP=astra_pareto::Label;using SF=astra_pareto::Suffix;
using I=astra_pareto::I;
constexpr int KMAX=16;
constexpr L CI=1LL<<60,UNKNOWN=-1;
using ID=uint64_t;
using Progress=array<uint16_t,KMAX>;
int k=0,mode=2;
string resourceVariant="full";
double stopAt=3.65,oracleStop=0,scalarStop=0;
ID product=0;
vector<Seq> ch;
array<ID,KMAX> stride{};
array<int,KMAX> len{};
int rankOf[Max],chainOf[Max];
int req[Max][KMAX]{};
vector<vector<L>> op,pp,gMin,gMax,rMin,inside;
struct Cross{
   int a,b,width;
   vector<L> lo,hi;
};
vector<Cross> cross;
I bestLo=0,bestHi=0,otherHi=-1,rootHi=0;
bool have=false,interrupted=false,memory=false,unsupported=false,oracleInterrupted=false,scalarInterrupted=false,radixOK=true;
long double bestApprox=-1;
Seq best;
Sol bestSol;
uint64_t budgetStates=0,scalarStates=0,expandedStates=0,expandedLabels=0,addedLabels=0,
  paretoCuts=0,affineCuts=0,unionCuts=0,upperCuts=0,budgetCuts=0,completePaths=0;
size_t live=0,peakLive=0,peakStates=0;
vector<L> denseMemo;
unordered_map<ID,L> sparseMemo;
bool dense=false;
inline I J(L c,L r){return I(c)*500000+I(capB)*r;}
inline pair<I,I> interval(L x,L c,L r){auto e=astra_pareto::exp_interval(c,r,capB);return {I(x)*e.lo,I(x)*e.hi};}
inline long double value(L x,L c,L r){return x*expl(-(long double)c/capB-(long double)r/500000.);}
void offer(const Seq&p){
 auto a=eval(p);if(a.bill>capB)return;
 L x=Q+a.arcs.gain,c=a.bill,r=a.arcs.risk;
 auto v=interval(x,c,r);long double z=value(x,c,r);
 if(have&&x==Q+bestSol.arcs.gain&&J(c,r)==J(bestSol.bill,bestSol.arcs.risk))return;
 if(!have||v.first>bestHi||(v.second>=bestLo&&z>bestApprox)){
    if(have)otherHi=max(otherHi,bestHi);
    have=true;best=p;bestSol=a;bestLo=v.first;bestHi=v.second;bestApprox=z;
 }else otherHi=max(otherHi,v.second);
}
void warm(){
 // Always valid EDF/Hall candidates; scoring only chooses among safe
 // structural continuations, never discards a path on a heuristic proof.
 for(int scheme=0;scheme<7&&sec()<stopAt-.05;++scheme){
   Seq p;bitset<Max> active;for(int j=0;j<n;++j)active.set(j);
   int last=n;L os=0;int cnt[Max]={};
   for(int j=0;j<n;++j)++cnt[Hi[j]];
   for(int t=0;t<n;++t){
      int crit=n-1,sum=0;
      for(int h=t;h<n;++h){sum+=cnt[h];if(sum>=h-t+1){crit=h;break;}}
      int pick=-1;long double v=-1e100L;
      for(int j=0;j<n;++j)if(active[j]&&Lo[j]<=t&&Hi[j]<=crit&&!(preds[j]&active).any()){
         long double ratio=(long double)job[j].tok/job[j].fee;
         long double reward=(long double)arc[last][j].gain/max(1,Q+85000*(n-1))-(long double)arc[last][j].risk/500000.;
         long double z;
         if(scheme==0)z=-ratio;
         else if(scheme==1)z=-Hi[j];
         else if(scheme==2)z=reward;
         else if(scheme==3)z=reward-1.0L*os*job[j].fee/capB;
         else if(scheme==4)z=reward-4.0L*os*job[j].fee/capB;
         else if(scheme==5)z=reward-.005L*ratio/n;
         else z=reward-.02L*ratio/n;
         if(pick<0||z>v){pick=j;v=z;}
      }
      if(pick<0)break;
      p.push_back(pick);active.reset(pick);--cnt[Hi[pick]];os+=job[pick].tok;last=pick;
   }
   offer(p);
 }
}
void cover(){
 int match[Max];fill_n(match,n,-1);
 for(int i=0;i<n;++i){
    bitset<Max> seen;
    auto aug=[&](auto&& self,int u)->bool{
       for(size_t j=succs[u]._Find_first();j<(size_t)n;j=succs[u]._Find_next(j))if(!seen[j]){
          seen.set(j);
          if(match[j]<0||self(self,match[j])){match[j]=u;return true;}
       }
       return false;
    };
    aug(aug,i);
 }
 int next[Max];fill_n(next,n,-1);
 for(int j=0;j<n;++j)if(match[j]>=0)next[match[j]]=j;
 for(int j=0;j<n;++j)if(match[j]<0){
    Seq a;
    for(int u=j;u>=0;u=next[u])a.push_back(u);
    ch.push_back(move(a));
 }
 k=ch.size();
 if(k>KMAX){unsupported=true;return;}
 product=1;
 for(int a=0;a<k;++a){
    len[a]=ch[a].size();stride[a]=radixOK?product:0;
    if(radixOK){
       if(product>numeric_limits<ID>::max()/ID(len[a]+1)/(k+1)){radixOK=false;product=0;}
       else product*=len[a]+1;
    }
    for(int t=0;t<len[a];++t){int u=ch[a][t];chainOf[u]=a;rankOf[u]=t;}
 }
 for(int u=0;u<n;++u)for(size_t v=preds[u]._Find_first();v<(size_t)n;v=preds[u]._Find_next(v))
    req[u][chainOf[v]]=max(req[u][chainOf[v]],rankOf[v]+1);
}
void tables(){
 vector<L> minG(n,100000),maxG(n,0),minR(n,1000);
 for(int j=0;j<n;++j){
    bool found=false;
    for(int i=0;i<n;++i)if(i!=j&&!preds[i][j]&&!(succs[i]&preds[j]).any()){
       minG[j]=min<L>(minG[j],arc[i][j].gain);maxG[j]=max<L>(maxG[j],arc[i][j].gain);minR[j]=min<L>(minR[j],arc[i][j].risk);found=true;
    }
    if(!found)minG[j]=minR[j]=0;
 }
 op.resize(k);pp.resize(k);gMin.resize(k);gMax.resize(k);rMin.resize(k);inside.resize(k);
 for(int a=0;a<k;++a){
    int m=len[a];op[a].assign(m+1,0);pp[a]=op[a];gMin[a]=op[a];gMax[a]=op[a];rMin[a]=op[a];inside[a]=op[a];
    for(int t=0;t<m;++t){
       int j=ch[a][t];op[a][t+1]=op[a][t]+job[j].tok;pp[a][t+1]=pp[a][t]+job[j].fee;
       gMin[a][t+1]=gMin[a][t]+minG[j];gMax[a][t+1]=gMax[a][t]+maxG[j];rMin[a][t+1]=rMin[a][t]+minR[j];
    }
    for(int t=m-1;t>=0;--t)inside[a][t]=inside[a][t+1]+job[ch[a][t]].tok*(pp[a][m]-pp[a][t+1]);
 }
 for(int a=0;a<k;++a)for(int b=a+1;b<k;++b){
    Cross c{a,b,len[b]+1,{},{}};
    int z=(len[a]+1)*c.width;c.lo.assign(z,0);c.hi=c.lo;
    for(int t=len[a]-1;t>=0;--t)for(int u=len[b]-1;u>=0;--u){
       int i=ch[a][t],j=ch[b][u];L x=job[i].tok*job[j].fee,y=job[j].tok*job[i].fee,m,M;
       if(preds[j][i]||Hi[i]<=Lo[j])m=M=x;
       else if(preds[i][j]||Hi[j]<=Lo[i])m=M=y;
       else m=min(x,y),M=max(x,y);
       int h=t*c.width+u;
       c.lo[h]=m+c.lo[h+1]+c.lo[h+c.width]-c.lo[h+c.width+1];
       c.hi[h]=M+c.hi[h+1]+c.hi[h+c.width]-c.hi[h+c.width+1];
    }
    cross.push_back(move(c));
 }
}
inline Progress decode(ID id){
 Progress q{};
 for(int a=k-1;a>=0;--a){q[a]=id/stride[a];id%=stride[a];}
 return q;
}
inline int depth(const Progress&q){int t=0;for(int a=0;a<k;++a)t+=q[a];return t;}
inline L output(const Progress&q){L o=0;for(int a=0;a<k;++a)o+=op[a][q[a]];return o;}
inline int ready(const Progress&q,int t,int a){
 if(q[a]>=len[a])return -1;
 int j=ch[a][q[a]];
 if(t<Lo[j]||t>Hi[j])return -1;
 for(int b=0;b<k;++b)if(q[b]<req[j][b])return -1;
 return j;
}
L getMemo(ID id){
 if(dense)return denseMemo[id];
 auto it=sparseMemo.find(id);return it==sparseMemo.end()?UNKNOWN:it->second;
}
void setMemo(ID id,L v){if(dense)denseMemo[id]=v;else sparseMemo.emplace(id,v);}
L mincost(ID id,Progress&q,int t,L o){
 if(id==product-1)return 0;
 L v=getMemo(id);if(v!=UNKNOWN)return v;
 if((++budgetStates&1023)==0&&(sec()>oracleStop||(!dense&&sparseMemo.size()>450000))){oracleInterrupted=true;return UNKNOWN;}
 if(oracleInterrupted)return UNKNOWN;
 L ans=CI;
 for(int a=0;a<k;++a){int j=ready(q,t,a);if(j<0)continue;
    ++q[a];L b=mincost(id+stride[a],q,t+1,o+job[j].tok);--q[a];
    if(b==UNKNOWN)return UNKNOWN;
    if(b<CI)ans=min(ans,o*job[j].fee+b);
 }
 setMemo(id,ans);return ans;
}
void budgetOracle(){
 dense=product<=5000000;
 if(dense)denseMemo.assign(product,UNKNOWN);else sparseMemo.reserve(100000);
 setMemo(product-1,0);
 oracleStop=min(stopAt*.27,sec()+.60);
 Progress q{};
 L b=mincost(0,q,0,0);
 if(b<0||b>=CI||b+fixedBill>capB)return;
 Seq p;ID id=0;L o=0;
 for(int t=0;t<n;++t){
    bool found=false;
    for(int a=0;a<k;++a){int j=ready(q,t,a);if(j<0)continue;
       L z=getMemo(id+stride[a]);
       if(z>=0&&getMemo(id)==o*job[j].fee+z){p.push_back(j);++q[a];id+=stride[a];o+=job[j].tok;found=true;break;}
    }
    if(!found)return;
 }
 offer(p);
}
struct Bound{SF s;L rmin=0;bool feasible=true;};
Bound bounds(ID id,const Progress&q){
 Bound b;L o=0,p=0;
 for(int a=0;a<k;++a){
    o+=op[a][q[a]];p+=pp[a][len[a]]-pp[a][q[a]];
    b.s.min_cost+=inside[a][q[a]];b.s.max_cost+=inside[a][q[a]];
    b.s.min_gain+=gMin[a][len[a]]-gMin[a][q[a]];
    b.s.max_gain+=gMax[a][len[a]]-gMax[a][q[a]];
    b.rmin+=rMin[a][len[a]]-rMin[a][q[a]];
 }
 if(id==0){b.s.min_gain=0;b.rmin=0;}
 b.s.min_cost+=o*p;b.s.max_cost+=o*p;
 for(auto& c:cross){
    int h=q[c.a]*c.width+q[c.b];b.s.min_cost+=c.lo[h];b.s.max_cost+=c.hi[h];
 }
 L v=getMemo(id);
 if(v>=CI)b.feasible=false;
 else if(v>=0)b.s.min_cost=v;
 if(b.s.min_cost>b.s.max_cost)b.feasible=false;
 return b;
}
I ub(L x,L c,L r,const Bound&b){
 if(!b.feasible||I(c)+b.s.min_cost>capB)return -1;
 return interval(x+b.s.max_gain,c+b.s.min_cost,r+b.rmin).second;
}
void scalarSeed(long double eta){
 // Full scalar DP on a modest progress product, used solely to get a
 // high-quality feasible incumbent before the nonlinear exact search.
 if(product*(k+1)>1800000||sec()>stopAt-.2)return;
 ID size=product*(k+1);
 vector<long double> memo(size,1.e100L);
 vector<int8_t> nxt(size,-1);
 scalarStop=min(stopAt*.54,sec()+.42);scalarInterrupted=false;
 L H=have?Q+bestSol.arcs.gain:Q+85000LL*(n-1);H=max<L>(1,H);
 Progress q{};
 auto f=[&](auto&& self,ID id,int last,int t,L o)->long double{
    if(t==n)return 0;
    ID key=id*(k+1)+last;auto& m=memo[key];if(m<1.e90L)return m;
    if((++scalarStates&1023)==0&&sec()>scalarStop){scalarInterrupted=true;return -1.e100L;}
    if(scalarInterrupted)return -1.e100L;
    long double ans=-1.e100L;int pick=-1;
    int prev=last==k?n:ch[last][q[last]-1];
    for(int a=0;a<k;++a){int j=ready(q,t,a);if(j<0)continue;
       ++q[a];long double z=self(self,id+stride[a],a,t+1,o+job[j].tok);--q[a];
       if(scalarInterrupted)return -1.e100L;
       if(z<-1.e90L)continue;
       z+=(long double)arc[prev][j].gain/H-(long double)arc[prev][j].risk/500000.-eta*o*job[j].fee/capB;
       if(z>ans){ans=z;pick=a;}
    }
    nxt[key]=pick;return m=ans;
 };
 ID id=0;int last=k;L o=0;
 long double top=f(f,id,last,0,0);
 if(top<-1.e90L||scalarInterrupted)return;
 Seq p;
 for(int t=0;t<n;++t){
    int a=nxt[id*(k+1)+last];if(a<0)return;
    int j=ch[a][q[a]++];p.push_back(j);id+=stride[a];last=a;o+=job[j].tok;
 }
 offer(p);
}
struct Trace{uint32_t parent;uint16_t task;};
vector<Trace> trace{{0,0}};
Seq recover(uint32_t id,int final){
 Seq p{final};for(;id;id=trace[id].parent)p.push_back(trace[id].task);
 reverse(p.begin(),p.end());return p;
}
struct Stored{AP a;uint32_t trace;I upper;};
struct State{Bound b;vector<Stored> z;};
using Layer=unordered_map<ID,State>;
bool covered(const AP& a,const vector<Stored>& z,const SF& s,int skip=-1){
 vector<AP> b;b.reserve(z.size());for(int i=0;i<(int)z.size();++i)if(i!=skip)b.push_back(z[i].a);
 return astra_pareto::envelope(a,b,s,capB);
}
constexpr size_t labelCap=380000,stateCap=140000,traceCap=2500000;
void insert(Layer& next,ID id,const Progress&q,int last,L X,L C,L R,uint32_t parent,int j,size_t other){
 if(C>capB){++budgetCuts;return;}
 if(id==product-1){++completePaths;auto p=recover(parent,j);auto v=eval(p);if(v.bill!=C||Q+v.arcs.gain!=X||v.arcs.risk!=R)throw logic_error("complete chain trace/model mismatch");offer(p);return;}
 L cv=getMemo(id);if(cv>=CI||(cv>=0&&I(C)+cv>capB)){++budgetCuts;return;}
 ID key=id*(k+1)+last;
 auto it=next.find(key);
 if(it==next.end()){
    if(next.size()+other>=stateCap){interrupted=memory=true;return;}
    auto b=bounds(id,q);if(!b.feasible||I(C)+b.s.min_cost>capB){++budgetCuts;return;}
    it=next.emplace(key,State{b,{}}).first;peakStates=max(peakStates,next.size()+other);
 }
 auto &s=it->second;auto &z=s.z;
 if(I(C)+s.b.s.min_cost>capB){++budgetCuts;return;}
 // Cheap sufficient tangent prune, then exact exponential upper.
 L XU=X+s.b.s.max_gain,CU=C+s.b.s.min_cost,RU=R+s.b.rmin;
 if(have&&Q+bestSol.arcs.gain>0){
    L H=Q+bestSol.arcs.gain;
    if(I(XU-H)*I(capB)*500000 <= (J(CU,RU)-J(bestSol.bill,bestSol.arcs.risk))*H){++upperCuts;return;}
 }
 I up=ub(X,C,R,s.b);
 if(have&&up<=bestLo){++upperCuts;return;}
 I jj=J(C,R);
 for(auto& a:z)if(a.a.cost<=C&&a.a.x>=X&&a.a.j(capB)<=jj){++paretoCuts;return;}
 AP a(X,C,R,capB);
 if(mode>=1){
    for(auto& x:z)if(astra_pareto::pairwise(x.a,a,s.b.s,capB)){++affineCuts;return;}
 }
 if(mode>=2&&z.size()>=2&&covered(a,z,s.b.s)){++unionCuts;return;}
 auto end=remove_if(z.begin(),z.end(),[&](const Stored& x){
    if(astra_pareto::old_pareto(a,x.a,capB)){++paretoCuts;return true;}
    if(mode>=1&&astra_pareto::pairwise(a,x.a,s.b.s,capB)){++affineCuts;return true;}
    return false;
 });
 live-=z.end()-end;z.erase(end,z.end());
 if(live>=labelCap||trace.size()>=traceCap){interrupted=memory=true;return;}
 trace.push_back({parent,uint16_t(j)});z.push_back({a,uint32_t(trace.size()-1),up});
 ++live;++addedLabels;peakLive=max(peakLive,live);
 if(mode>=2&&z.size()>=3)for(int h=0;h<(int)z.size()-1;){
    if(covered(z[h].a,z,s.b.s,h)){z.erase(z.begin()+h);--live;++unionCuts;}
    else ++h;
 }
}
void layered(){
 Layer cur,next;Progress q{};
 for(int a=0;a<k&&!interrupted;++a){
    int j=ready(q,0,a);if(j<0)continue;
    ++q[a];insert(cur,stride[a],q,a,Q,fixedBill,0,0,j,0);--q[a];
 }
 for(int t=1;t<n&&!interrupted&&!cur.empty();++t){
    next.clear();
    if(sec()>stopAt){interrupted=true;break;}
    for(auto& kv:cur){
       if(interrupted)break;
       ID id=kv.first/(k+1);int last=kv.first%(k+1);q=decode(id);L o=output(q);int old=ch[last][q[last]-1];
       ++expandedStates;array<int,KMAX> js{};
       for(int a=0;a<k;++a)js[a]=ready(q,t,a);
       for(auto& l:kv.second.z){
          if((++expandedLabels&63)==0&&sec()>stopAt){interrupted=true;break;}
          if(have&&l.upper<=bestLo){++upperCuts;continue;}
          for(int a=0;a<k&&!interrupted;++a){
             int j=js[a];if(j<0)continue;
             ++q[a];insert(next,id+stride[a],q,a,l.a.x+arc[old][j].gain,l.a.cost+o*job[j].fee,
                           l.a.risk+arc[old][j].risk,l.trace,j,cur.size());--q[a];
          }
       }
    }
    if(interrupted)break;
    for(auto& kv:cur)live-=kv.second.z.size();
    cur.clear();cur.swap(next);
 }
 // All children not yet materialized are still bounded by a live parent.
 // If initial fan-out was capped, retain the original root upper instead.
 if(interrupted&&expandedStates){
    I f=0;
    for(auto& kv:cur)for(auto& l:kv.second.z)f=max(f,l.upper);
    for(auto& kv:next)for(auto& l:kv.second.z)f=max(f,l.upper);
    rootHi=min(rootHi,max({f,bestHi,otherHi}));
 }
}

// V13: build the complete sparse legal progress DAG before label expansion.
// Product of chain lengths is NOT an appropriate gate for sparse windows.
struct ProgressHash{
    size_t operator()(const Progress& q) const noexcept{
        // Ordinary collision-resolving state hash, not an input fingerprint.
        uint64_t z=1469598103934665603ULL;
        for(int a=0;a<k;++a){z^=q[a];z*=1099511628211ULL;}
        return size_t(z);
    }
};
struct RNode{
    Progress q{};L output=0,mp=CI,cmin=CI,cmax=-1;
    int t=0;array<int,KMAX> child{};uint32_t lastMask=0,off=0;
    RNode(){child.fill(-1);}
};
struct RCut{
    L mu=0;vector<L> suffix;
};
struct SparseResource{
    vector<RNode> v;
    unordered_map<Progress,int,ProgressHash> locate;
    vector<int> gmin,gmax,rmin;
    vector<RCut> cuts;
    L H=1;
    size_t totalStates=0,edgeCount=0,trimmedEdges=0,deadNodes=0;
    bool built=false,feasible=false;
    uint64_t cutTrials=0,cutStates=0,cutRejects=0,resourceRejects=0;
    int fullNode=-1;
    size_t size()const{return v.size();}
    inline int state(int node,int last)const{
        return v[node].off+__builtin_popcount(v[node].lastMask&((1u<<last)-1u));
    }
    inline int previous(int node,int last)const{
        return last==k?n:ch[last][v[node].q[last]-1];
    }
    bool build(double deadline){
        v.reserve(40000);locate.reserve(40000);
        RNode root;root.mp=0;v.push_back(root);locate.emplace(root.q,0);
        for(size_t h=0;h<v.size();++h){
            if((h&255)==0&&(sec()>deadline||v.size()>180000))return false;
            auto q=v[h].q;int t=v[h].t;L o=v[h].output,mp=v[h].mp;
            if(t==n){fullNode=h;continue;}
            for(int a=0;a<k;++a){
                int j=ready(q,t,a);if(j<0)continue;
                ++q[a];auto it=locate.find(q);int z;
                if(it==locate.end()){
                    z=v.size();locate.emplace(q,z);
                    RNode nn;nn.q=q;nn.t=t+1;nn.output=o+job[j].tok;v.push_back(nn);
                }else z=it->second;
                --q[a];
                v[h].child[a]=z;++edgeCount;
                v[z].mp=min(v[z].mp,mp+o*job[j].fee);
            }
        }
        built=true;
        // q lookup is no longer needed after the complete graph has been built.
        unordered_map<Progress,int,ProgressHash>().swap(locate);
        if(fullNode<0)return true; // exact structural infeasibility.
        v[fullNode].cmin=v[fullNode].cmax=0;
        for(int h=(int)v.size()-1;h>=0;--h)if(h!=fullNode){
            auto& w=v[h];
            for(int a=0;a<k;++a)if(w.child[a]>=0){
                auto& z=v[w.child[a]];if(z.cmin>=CI)continue;
                L c=w.output*job[ch[a][w.q[a]]].fee;
                w.cmin=min(w.cmin,c+z.cmin);w.cmax=max(w.cmax,c+z.cmax);
            }
        }
        if(v[0].cmin>=CI||I(fixedBill)+v[0].cmin>capB)return true;
        feasible=true;v[0].lastMask=1u<<k;
        // A retained edge belongs to at least one budget-feasible route:
        // minimum-cost prefix to its source and min-cost suffix from its
        // destination concatenate, irrespective of the last task.
        for(size_t h=0;h<v.size();++h){
            auto& w=v[h];
            for(int a=0;a<k;++a)if(w.child[a]>=0){
                auto& z=v[w.child[a]];L c=w.output*job[ch[a][w.q[a]]].fee;
                if(z.cmin>=CI||I(fixedBill)+w.mp+c+z.cmin>capB){
                    w.child[a]=-1;++trimmedEdges;
                }else z.lastMask|=1u<<a;
            }
        }
        // Exact cmin/cmax on the retained graph. cmin of any budget-
        // compatible node is unaltered; cmax can be tightened.
        for(int h=(int)v.size()-1;h>=0;--h)if(h!=fullNode){
            auto& w=v[h];w.cmin=CI;w.cmax=-1;
            for(int a=0;a<k;++a)if(w.child[a]>=0){
                auto&z=v[w.child[a]];
                L c=w.output*job[ch[a][w.q[a]]].fee;
                if(z.cmin<CI){w.cmin=min(w.cmin,c+z.cmin);w.cmax=max(w.cmax,c+z.cmax);}
            }
        }
        for(auto& w:v){
            w.off=totalStates;
            totalStates+=__builtin_popcount(w.lastMask);
            if(!w.lastMask)++deadNodes;
        }
        if(totalStates>600000)return false;
        gmin.assign(totalStates,INT_MAX);gmax.assign(totalStates,-1);rmin.assign(totalStates,INT_MAX);
        for(int h=(int)v.size()-1;h>=0;--h){
            auto&w=v[h];
            for(uint32_t m=w.lastMask;m;m&=m-1){
                int last=__builtin_ctz(m),at=state(h,last);
                if(h==fullNode){gmin[at]=gmax[at]=rmin[at]=0;continue;}
                int i=previous(h,last);
                for(int a=0;a<k;++a)if(w.child[a]>=0){
                    int j=ch[a][w.q[a]],dst=state(w.child[a],a);
                    if(gmax[dst]<0)continue;
                    gmin[at]=min(gmin[at],arc[i][j].gain+gmin[dst]);
                    gmax[at]=max(gmax[at],arc[i][j].gain+gmax[dst]);
                    rmin[at]=min(rmin[at],arc[i][j].risk+rmin[dst]);
                }
            }
        }
        // A structural/budget feasible root yields a complete min-bill trace.
        Seq p;int h=0;
        while(h!=fullNode){
            auto&w=v[h];bool ok=false;
            for(int a=0;a<k;++a)if(w.child[a]>=0){
                int j=ch[a][w.q[a]],z=w.child[a];
                if(w.cmin==w.output*job[j].fee+v[z].cmin){p.push_back(j);h=z;ok=true;break;}
            }
            if(!ok)throw logic_error("sparse min bill trace");
        }
        offer(p);
        if(!have)throw logic_error("sparse budget graph lost its witness");
        return true;
    }
    bool makeCut(L mu,double deadline,L& routeBill){
        size_t cutCap=max<size_t>(1,min<size_t>(14,(24ULL<<20)/max<size_t>(1,totalStates*sizeof(L))));
        if(sec()>deadline||cuts.size()>=cutCap)return false;
        ++cutTrials;
        RCut cut;cut.mu=mu;cut.suffix.assign(totalStates,-inf);
        vector<int8_t> pick(totalStates,-1);
        for(int h=(int)v.size()-1;h>=0;--h){
            if((h&127)==0&&sec()>deadline)return false; // do not use partial tables
            auto&w=v[h];
            // Same cost increment for all last states at this progress vertex.
            L charge[KMAX]{};
            for(int a=0;a<k;++a)if(w.child[a]>=0){
                int j=ch[a][w.q[a]];
                charge[a]=downward(Z(T/M)*mu*w.output*job[j].fee,capB);
            }
            for(uint32_t m=w.lastMask;m;m&=m-1){
                int last=__builtin_ctz(m),at=state(h,last);++cutStates;
                if(h==fullNode){cut.suffix[at]=0;continue;}
                int i=previous(h,last);L best=-inf;int b=-1;
                for(int a=0;a<k;++a)if(w.child[a]>=0){
                    int j=ch[a][w.q[a]],dst=state(w.child[a],a);
                    if(cut.suffix[dst]==-inf)continue;
                    L val=upward(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk-charge[a]+cut.suffix[dst];
                    if(val>best){best=val;b=a;}
                }
                cut.suffix[at]=best;pick[at]=b;
            }
        }
        Seq p;int h=0,last=k;
        while(h!=fullNode){
            int a=pick[state(h,last)];if(a<0)return false;
            p.push_back(ch[a][v[h].q[a]]);h=v[h].child[a];last=a;
        }
        auto ev=eval(p);if(ev.bill>=INF)throw logic_error("scalar sparse trace invalid");
        routeBill=ev.bill;offer(p);
        cuts.push_back(move(cut));return true;
    }
    void trainOnce(L anchor,double deadline){
        H=max<L>(1,anchor);cuts.clear();
        L cost=0;L lo=M,hi=M;
        if(!makeCut(M,deadline,cost))return;
        if(cost>capB){
            // Monotone multiplier bracket. Exact upper bounds remain valid
            // even if integer upward rounding changes which tied path wins.
            lo=M;
            for(hi=2*M;hi<=512*M;hi*=2){
                if(!makeCut(hi,deadline,cost))return;
                if(cost<=capB)break;lo=hi;
            }
            if(hi<=512*M&&cost<=capB){
                for(int it=0;it<5;++it){
                    L mid=(lo+hi)/2;
                    if(mid==lo||mid==hi||!makeCut(mid,deadline,cost))break;
                    if(cost<=capB)hi=mid;else lo=mid;
                }
            }
        }else{
            // Low multipliers exploit guaranteed future minimum cost;
            // high ones price labels that have already spent more.
            for(L mu:{0LL,M/2,2*M,4*M})if(!makeCut(mu,deadline,cost))break;
        }
    }
    void train(double deadline){
        if(sec()>=deadline||resourceVariant=="resource")return;
        if(resourceVariant=="single"){
            H=max<L>(1,Q+bestSol.arcs.gain);L cost=0;
            if(makeCut(M,deadline,cost)){
                L anchor=max<L>(1,Q+bestSol.arcs.gain);
                if(anchor!=H&&sec()<deadline-.02){
                    auto saved=move(cuts);L oldH=H;cuts.clear();H=anchor;
                    if(!makeCut(M,deadline,cost)){cuts=move(saved);H=oldH;}
                }
            }
            return;
        }
        L anchor=Q+bestSol.arcs.gain;
        double first=min(deadline,sec()+max(.015,(deadline-sec())*.45));
        trainOnce(anchor,first);
        if(cuts.empty())return;
        L next=Q+bestSol.arcs.gain;
        if(next!=H&&sec()<deadline-.025){
            // Keep first valid prices if a second table cannot finish.
            auto saved=move(cuts);L oldH=H;
            trainOnce(next,deadline);
            if(cuts.empty()){cuts=move(saved);H=oldH;}
        }
    }
    // Bound T[(X_final-H)/H-R/B_r-C/B] for this prefix. The suffix
    // scalar DP prices cost with eta=mu/M. Correct it using exact cmin,
    // cmax and the prefix's remaining hard budget, not root slack.
    L tangent(int node,int at,L X,L C,L R)const{
        if(cuts.empty())return inf;
        auto&w=v[node];
        L fixed=upward(Z(T)*(X-H),H)-T/500000*R-downward(Z(T)*C,capB);
        L ans=inf;
        for(auto& cut:cuts){
            L cb=cut.mu>=M?min<L>(capB-C,w.cmax):w.cmin;
            L val=fixed+cut.suffix[at]+upward(Z(T/M)*(cut.mu-M)*cb,capB);
            ans=min(ans,val);
        }
        return ans;
    }
    L threshold()const{
        if(!have)return -inf;
        L x=Q+bestSol.arcs.gain;
        if(x<=0)return -inf;
        // log(x/H) >= 1-H/x for all positive x. Thus this rounded
        // value is a *lower* endpoint of the incumbent log score ratio.
        return downward(Z(T)*(x-H),x)-upward(Z(T)*bestSol.bill,capB)-T/500000*bestSol.arcs.risk;
    }
    I simpleUB(int node,int at,L X,L C,L R)const{
        auto&w=v[node];
        if(w.cmin>=CI||I(C)+w.cmin>capB||gmax[at]<0)return -1;
        return interval(X+gmax[at],C+w.cmin,R+rmin[at]).second;
    }
    I nonlinearUB(int node,int at,L X,L C,L R,L tv)const{
        I plain=simpleUB(node,at,X,C,R);
        if(plain<0||tv==inf)return plain;
        L lo=X+gmin[at],hi=X+gmax[at],x=clamp(H,lo,hi);
        if(x<=0)return 0;
        // Max of x*exp(-x/H) on the allowed quality interval is at
        // clamp(H,lo,hi). Reuse original V11 directed exponent routine.
        L den=Q+100000LL*(n-1);
        L scoreUpper=exact::exponential(x,den,Z(T)*(H-x)+Z(H)*tv,Z(T)*H).hi;
        I uu=astra_pareto::ceil_div_pos(I(scoreUpper)*astra_pareto::P*den,I(100)*T);
        return min(plain,uu);
    }
    void search(){
        int root=state(0,k);
        rootHi=nonlinearUB(0,root,Q,fixedBill,0,tangent(0,root,Q,fixedBill,0));
        vector<vector<Stored>> lab(totalStates);
        constexpr size_t capLabels=240000,capTrace=1500000;
        // First insert root; its trace is the sentinel. No fake task.
        AP startLabel(Q,fixedBill,0,capB);lab[root].push_back({startLabel,0,rootHi});live=1;addedLabels=1;
        L currentThreshold=threshold();L lastBestX=Q+bestSol.arcs.gain,lastBestC=bestSol.bill,lastBestR=bestSol.arcs.risk;
        auto add=[&](int node,int last,L X,L C,L R,uint32_t parent,int j){
            if(C>capB||I(C)+v[node].cmin>capB){++budgetCuts;return;}
            if(node==fullNode){
               ++completePaths;auto p=recover(parent,j);auto z=eval(p);
               if(z.bill!=C||Q+z.arcs.gain!=X||z.arcs.risk!=R)throw logic_error("sparse trace mismatch");
               offer(p);L xx=Q+bestSol.arcs.gain;
               if(xx!=lastBestX||bestSol.bill!=lastBestC||bestSol.arcs.risk!=lastBestR){
                   currentThreshold=threshold();lastBestX=xx;lastBestC=bestSol.bill;lastBestR=bestSol.arcs.risk;
               }
               return;
            }
            int at=state(node,last);auto&w=v[node];if(gmax[at]<0){++resourceRejects;return;}
            L tv=tangent(node,at,X,C,R);
            if(tv<=currentThreshold){++cutRejects;return;}
            auto& z=lab[at];I jj=J(C,R);
            for(auto& a:z)if(a.a.cost<=C&&a.a.x>=X&&a.a.j(capB)<=jj){++paretoCuts;return;}
            AP a(X,C,R,capB);SF s{gmin[at],gmax[at],w.cmin,w.cmax};
            if(mode>=1)for(auto& l:z)if(astra_pareto::pairwise(l.a,a,s,capB)){++affineCuts;return;}
            if(mode>=2&&z.size()>=2&&covered(a,z,s)){++unionCuts;return;}
            I up=nonlinearUB(node,at,X,C,R,tv);
            if(up<=bestLo){++upperCuts;return;}
            auto e=remove_if(z.begin(),z.end(),[&](const Stored& l){
                if(astra_pareto::old_pareto(a,l.a,capB)){++paretoCuts;return true;}
                if(mode>=1&&astra_pareto::pairwise(a,l.a,s,capB)){++affineCuts;return true;}
                return false;
            });
            live-=z.end()-e;z.erase(e,z.end());
            if(live>=capLabels||trace.size()>=capTrace){interrupted=memory=true;return;}
            trace.push_back({parent,uint16_t(j)});z.push_back({a,uint32_t(trace.size()-1),up});++live;++addedLabels;peakLive=max(peakLive,live);
            // Active capacity is not a mathematical RSS guarantee; retain
            // conservative memory caps and the external 256 MiB limit.
            if(mode>=2&&z.size()>=3)for(int h=0;h<(int)z.size()-1;){
                if(covered(z[h].a,z,s,h)){z.erase(z.begin()+h);--live;++unionCuts;}
                else ++h;
            }
        };
        for(size_t h=0;h<v.size()&&!interrupted;++h){
            if((h&127)==0&&sec()>stopAt){interrupted=true;break;}
            auto&w=v[h];
            for(uint32_t m=w.lastMask;m&&!interrupted;m&=m-1){
                int last=__builtin_ctz(m),at=state(h,last);auto& z=lab[at];
                if(z.empty())continue;
                ++expandedStates;
                int i=previous(h,last);
                for(auto& l:z){
                    if((++expandedLabels&63)==0&&sec()>stopAt){interrupted=true;break;}
                    if(l.upper<=bestLo){++upperCuts;continue;}
                    for(int a=0;a<k&&!interrupted;++a)if(w.child[a]>=0){
                        int j=ch[a][w.q[a]];
                        add(w.child[a],a,l.a.x+arc[i][j].gain,l.a.cost+w.output*job[j].fee,l.a.risk+arc[i][j].risk,l.trace,j);
                    }
                }
                // Never remove a partially expanded state on interruption;
                // its upper covers any branch not yet inserted.
                if(!interrupted){live-=z.size();vector<Stored>().swap(z);}
            }
        }
        if(interrupted){
            I frontier=0;
            for(auto& z:lab)for(auto& l:z)frontier=max(frontier,l.upper);
            rootHi=min(rootHi,max({frontier,bestHi,otherHi}));
        }
    }
};
SparseResource resourceGraph;
bool sparseUsed=false;
string show(I x){bool neg=x<0;if(neg)x=-x;string s;do{s.push_back(char('0'+x%10));x/=10;}while(x);if(neg)s.push_back('-');reverse(s.begin(),s.end());return s;}
long double pts(I x){return 100.L*(long double)x/astra_pareto::P/(Q+100000LL*(n-1));}

}

namespace astra_rolling {
using namespace routing;
using L=long long; using Z=__int128_t;
constexpr L T=10000000000LL,M=1000000,NEG=-(1LL<<62);
constexpr int K=4;
double deadline=3.95;
L bestBill=INF,bestX=0,bestR=0;
long double bestVal=-1;
Seq best;
int k=0,len[K],stride[K],grid;
vector<Seq> chains;
int own[Max],rankof[Max];
int need[K][Max][K]{},rev[K][K][Max]{};
int low[Max][K]{},high[Max][K]{};
int pl[Max],pu[Max];
L pref[K][Max]{},gr[Max][Max];
L totalReq=0;
using A=array<L,K>;
using P=array<int,K>;
struct Row{uint32_t first,off;uint16_t count;};
vector<Row> rows[Max];
size_t offsets[Max+1]{};
vector<A> dp;
vector<uint16_t> stamp;
vector<unsigned char> traces;
struct Snapshot{int depth;vector<A> vals;};
vector<Snapshot> snapshots;
vector<int> boundaries;
uint64_t visits=0,passes=0,recovers=0;
size_t traceCap=48000000,checkpointBytes=0,peakBlock=0;
L ub=T*100, lastAnchor=0,lastMu=0,lastScalar=NEG,lastScalarBill=INF, cheapBill=INF;
bool geometry=false,timed=false,unsupported=false,clipped=false;
L ceilZ(Z a,L b){Z x=a/b;if(a%b>0)++x;return (L)x;}
L floorZ(Z a,L b){Z x=a/b;if(a%b<0)--x;return (L)x;}
long double value(const Sol&s){return 100.L*(Q+L(s.arcs.gain))/(Q+100000LL*(n-1))*expl(-(long double)s.bill/capB-(long double)s.arcs.risk/500000);}
bool offer(const Seq&p){
 auto e=eval(p);if(e.bill>capB||e.bill>=INF)return false;
 long double val=value(e);
 if(best.empty()||val>bestVal){best=p;bestVal=val;bestBill=e.bill;bestX=Q+e.arcs.gain;bestR=e.arcs.risk;return true;}return false;
}
// Inherited mathematical Hall/EDF warm construction, no table/data lookup.
void warm(){
 for(int mode=0;mode<7&&sec()<deadline-.01;++mode){
  Seq p;bitset<Max> rem;for(int j=0;j<n;++j)rem.set(j);
  int cnt[Max]={},last=n;L o=0;for(int j=0;j<n;++j)++cnt[Hi[j]];
  for(int t=0;t<n;++t){
   int crit=n-1,sum=0;for(int h=t;h<n;++h){sum+=cnt[h];if(sum>=h-t+1){crit=h;break;}}
   int pick=-1;double z=-1e100;
   for(int j=0;j<n;++j)if(rem[j]&&Lo[j]<=t&&Hi[j]<=crit&&!(preds[j]&rem).any()){
    double ratio=double(job[j].tok)/job[j].fee;
    double reward=double(arc[last][j].gain)/max(1LL,Q+85000LL*(n-1))-arc[last][j].risk/500000.;
    double w=mode==0?-ratio:mode==1?-Hi[j]:mode==2?reward:mode==3?reward-o*job[j].fee*invB:mode==4?reward-4*o*job[j].fee*invB:mode==5?reward-.005*ratio/n:reward-.02*ratio/n;
    if(w>z){z=w;pick=j;}
   }
   if(pick<0)break;
   p.push_back(pick);rem.reset(pick);--cnt[Hi[pick]];o+=job[pick].tok;last=pick;
  }
  offer(p);
 }
}
void cover(){
 int mt[Max];fill_n(mt,n,-1);
 for(int i=0;i<n;++i){
  bitset<Max> seen;
  auto aug=[&](auto&&self,int u)->bool{
   for(size_t j=succs[u]._Find_first();j<(size_t)n;j=succs[u]._Find_next(j))if(!seen[j]){
    seen.set(j);if(mt[j]<0||self(self,mt[j])){mt[j]=u;return true;}
   }return false;
  };aug(aug,i);
 }
 int nx[Max];fill_n(nx,n,-1);for(int j=0;j<n;++j)if(mt[j]>=0)nx[mt[j]]=j;
 for(int j=0;j<n;++j)if(mt[j]<0){Seq c;for(int u=j;u>=0;u=nx[u])c.push_back(u);chains.push_back(move(c));}
 stable_sort(chains.begin(),chains.end(),[](const Seq&a,const Seq&b){return a.size()<b.size();});k=chains.size();
 if(k<2||k>K)return;
 grid=1;
 for(int a=k-2;a>=0;--a){stride[a]=grid;grid*=(chains[a].size()+1);}
 for(int a=0;a<k;++a){
  len[a]=chains[a].size();
  for(int x=0;x<len[a];++x){int u=chains[a][x];own[u]=a;rankof[u]=x;pref[a][x+1]=pref[a][x]+job[u].tok;}
 }
 for(int a=0;a<k;++a)for(int x=1;x<=len[a];++x){
  copy_n(need[a][x-1],k,need[a][x]);int u=chains[a][x-1];
  for(size_t v=preds[u]._Find_first();v<(size_t)n;v=preds[u]._Find_next(v))need[a][x][own[v]]=max(need[a][x][own[v]],rankof[v]+1);
 }
 // rev[a][b][y] is largest progress of chain a possible if b has y tasks.
 for(int a=0;a<k;++a)for(int b=0;b<k;++b){int x=0;for(int y=0;y<=len[b];++y){while(x<len[a]&&need[a][x+1][b]<=y)++x;rev[a][b][y]=x;}}
 for(int t=0;t<=n;++t)for(int a=0;a<k;++a){
  while(low[t][a]<len[a]&&Hi[chains[a][low[t][a]]]<t)++low[t][a];
  while(high[t][a]<len[a]&&Lo[chains[a][high[t][a]]]<t)++high[t][a];
 }
 int a=k-2,b=k-1;
 for(int s=0;s<=len[a]+len[b];++s){pl[s]=n+1;pu[s]=-1;for(int x=max(0,s-len[b]);x<=min(len[a],s);++x){
  int y=s-x;if(x>=need[b][y][a]&&y>=need[a][x][b]){pl[s]=min(pl[s],x);pu[s]=max(pu[s],x);}
 }}
}
bool makeGeometry(){
 if(k<2||k>K||grid>2300000)return false;
 P q{};
 for(int t=0;t<=n;++t){
  int sl[K+1]{},sh[K+1]{};for(int a=k-1;a>=0;--a){sl[a]=sl[a+1]+low[t][a];sh[a]=sh[a+1]+high[t][a];}
  uint32_t local=0;
  auto gen=[&](auto&&self,int a,int rem,int idx)->void{
   if(a<0||a>2)return;
   if(a==k-2){
    int b=k-1;if(rem<0||rem>len[a]+len[b])return;
    int l=max({low[t][a],rem-high[t][b],pl[rem]});
    int u=min({high[t][a],rem-low[t][b],pu[rem]});
    for(int c=0;c<a;++c){
     l=max({l,need[c][q[c]][a],rem-rev[b][c][q[c]]});
     u=min({u,rev[a][c][q[c]],rem-need[c][q[c]][b]});
    }
    if(l<=u){rows[t].push_back({uint32_t(idx+l),local,uint16_t(u-l+1)});local+=u-l+1;}return;
   }
   int l=max(low[t][a],rem-sh[a+1]),u=min(high[t][a],rem-sl[a+1]);
   for(int c=0;c<a;++c){l=max(l,need[c][q[c]][a]);u=min(u,rev[a][c][q[c]]);}
   for(int x=l;x<=u;++x){q[a]=x;self(self,a+1,rem-x,idx+x*stride[a]);}
  };
  gen(gen,0,t,0);offsets[t+1]=offsets[t]+local;totalReq+=rows[t].size();
  if(sec()>deadline-.03||totalReq>4000000)return false;
 }
 // Allocate traces one byte per progress cell; checkpoints when cap reached.
 boundaries={0};
 size_t cur=0;
 for(int t=1;t<=n;++t){
  size_t c=offsets[t+1]-offsets[t];
  if(c>traceCap)return false;
  if(cur+c>traceCap){boundaries.push_back(t-1);cur=0;}
  cur+=c;peakBlock=max(peakBlock,cur);
 }
 boundaries.push_back(n);checkpointBytes=0;
 for(size_t b=1;b+1<boundaries.size();++b){int t=boundaries[b];checkpointBytes+=(offsets[t+1]-offsets[t])*sizeof(A);}
 if(checkpointBytes>(56ULL<<20)||peakBlock+checkpointBytes+size_t(grid)*(sizeof(A)+sizeof(uint16_t))+totalReq*sizeof(Row)>(192ULL<<20))return false;
 dp.resize(grid);stamp.resize(grid);traces.resize(peakBlock);
 return true;
}
inline P decode(int idx,int t){
 P q{};int s=0;for(int a=0;a<k-1;++a){q[a]=idx/stride[a];idx%=stride[a];s+=q[a];}q[k-1]=t-s;return q;
}
inline size_t position(int idx,int t){
 auto&r=rows[t];auto it=upper_bound(r.begin(),r.end(),idx,[](int x,const Row&z){return x<int(z.first);});
 if(it==r.begin())throw logic_error("trace row");--it;if(idx>=int(it->first+it->count))throw logic_error("trace interval");return offsets[t]+it->off+idx-it->first;
}
void reset(){fill(stamp.begin(),stamp.end(),0);dp[0].fill(NEG);dp[0][0]=0;stamp[0]=1;}
Snapshot capture(int t){
 Snapshot s{t,{}};s.vals.reserve(offsets[t+1]-offsets[t]);
 for(auto&r:rows[t])for(int i=0;i<r.count;++i)s.vals.push_back(dp[r.first+i]);return s;
}
void restore(int t){
 if(t==0){reset();return;}
 fill(stamp.begin(),stamp.end(),0);
 const Snapshot* s=nullptr;for(auto&x:snapshots)if(x.depth==t)s=&x;
 if(!s)throw logic_error("checkpoint missing");
 size_t j=0;for(auto&r:rows[t])for(int i=0;i<r.count;++i){int idx=r.first+i;dp[idx]=s->vals[j++];stamp[idx]=t+1;}
}
Z coefficient;
L chargeClipBill=INF;
bool mincostMode=false;
inline L charge(L bill){
 if(mincostMode)return bill;
 if(bill>chargeClipBill){clipped=true;return 1LL<<52;}
 Z x=coefficient*bill>>48;
 if(x>(1LL<<52)){clipped=true;return 1LL<<52;}return (L)x;
}
bool span(int from,int to,bool store,size_t base){
 constexpr L neg=NEG;
 for(int t=from+1;t<=to;++t){
  if(sec()>deadline-.006)return false;
  // Descending packed index is a topological overwrite order for a layer:
  // predecessor index <= current; a same-index omitted-chain predecessor is
  // read before overwriting. Stamp filters all obsolete rows.
  size_t rowCounter=0;
  for(auto it=rows[t].rbegin();it!=rows[t].rend();++it){
   const Row&r=*it;
   if((++rowCounter&63)==0&&sec()>deadline-.006)return false;
   P q=decode(r.first+r.count-1,t);
   L oFixed=0;for(int a=0;a<k-2;++a)oFixed+=pref[a][q[a]];
   for(int x=r.count-1;x>=0;--x,--q[k-2],++q[k-1]){
    int idx=r.first+x;
    int last[K];L o=oFixed+pref[k-2][q[k-2]]+pref[k-1][q[k-1]];
    for(int a=0;a<k;++a)last[a]=q[a]?chains[a][q[a]-1]:n;
    A val;val.fill(neg);unsigned char tr=0;
    for(int a=0;a<k;++a)if(q[a]){
     int prev=idx-(a==k-1?0:stride[a]);
     if(stamp[prev]!=t)continue;
     int j=last[a],old=q[a]>=2?chains[a][q[a]-2]:n;
     L b=neg;int pc=0;
     if(t==1)b=0;
     else {
      for(int c=0;c<k;++c)if(dp[prev][c]!=neg){
       L z=dp[prev][c]+gr[c==a?old:last[c]][j];
       if(z>b){b=z;pc=c;}
      }
     }
     if(b==neg)continue;
     val[a]=b-charge((o-job[j].tok)*job[j].fee);tr|=(pc<<(a*2));
    }
    dp[idx]=val;stamp[idx]=t+1;
    if(store)traces[offsets[t]+r.off+x-base]=tr;
    ++visits;
   }
  }
 }
 return true;
}
L scalarPathValue(const Seq&p){
 L o=0,v=0;int old=n;
 for(int j:p){v+=gr[old][j]-charge(o*job[j].fee);o+=job[j].tok;old=j;}
 return v;
}
void bound(L H,L mu,L f){
 if(H<=0||fixedBill>capB)return;
 Z a= Z(f)+ceilZ(Z(T)*(Q-H),H)-floorZ(Z(T)*fixedBill,capB);
 if(mu>=M)a+=ceilZ(Z(T/M)*(mu-M)*(capB-fixedBill),capB);
 else if(cheapBill<INF)a+=ceilZ(Z(T/M)*(mu-M)*(cheapBill-fixedBill),capB);
 // x*exp(-x/H) reaches maximum at x=H. Directed exponent from V11.
 if(a>0)return; // trivial 100 safe, don't evaluate positive huge exponent
 auto ans=exact::exponential(H,Q+100000LL*(n-1),a,T);
 ub=min(ub,ans.hi);
}
bool solve(L H,L mu,Seq& p,bool mincost=false){
 if(sec()>deadline-.01)return false;
 mincostMode=mincost;
 coefficient=((Z(T/M)*mu)<<48)/capB;
 chargeClipBill=coefficient?L(min<Z>(INF,(Z(1LL<<52)<<48)/coefficient)):INF;
 for(int i=0;i<=n;++i)for(int j=0;j<n;++j)
   gr[i][j]=mincost?0:ceilZ(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk;
 snapshots.clear();reset();++passes;
 bool one=boundaries.size()==2;
 for(int z=1;z<(int)boundaries.size();++z){
  int from=boundaries[z-1],to=boundaries[z];if(!span(from,to,one,offsets[from+1])){timed=true;return false;}
  if(z+1<(int)boundaries.size())snapshots.push_back(capture(to));
 }
 L f=NEG;int last=-1,idx=grid-1;
 for(int a=0;a<k;++a)if(dp[idx][a]>f){f=dp[idx][a];last=a;}
 if(last<0)return false;
 if(!mincost){lastAnchor=H;lastMu=mu;lastScalar=f;bound(H,mu,f);}
 p.assign(n,-1);P q{};for(int a=0;a<k;++a)q[a]=len[a];
 for(int z=int(boundaries.size())-1;z>=1;--z){
  int from=boundaries[z-1],to=boundaries[z];size_t base=offsets[from+1];
  if(!one){restore(from);if(!span(from,to,true,base)){timed=true;p.clear();return false;}++recovers;}
  for(int t=to;t>from;--t){
   if(last<0||q[last]<=0)throw logic_error("bad predecessor");
   int pc=(traces[position(idx,t)-base]>>(last*2))&3;
   p[t-1]=chains[last][--q[last]];
   if(last!=k-1)idx-=stride[last];last=pc;
  }
 }
 auto ev=eval(p);
 if(ev.bill>=INF||scalarPathValue(p)!=f)throw logic_error("rolling exact trace/eval mismatch");
 lastScalarBill=ev.bill;
 if(mincost){cheapBill=ev.bill;if(ev.bill-fixedBill!=-f)throw logic_error("mincost mismatch");}
 offer(p);return true;
}

}

#include <bits/stdc++.h>
using namespace std;
#pragma GCC optimize("O3")
namespace warm_v10r{using C=double;using Xb=long long;using S=vector<int>;using Zi=chrono::steady_clock;constexpr int K=501;constexpr Xb Xh=(1LL<<61);
constexpr C Xm=2e-6;auto YL=Zi::now();C bA=4.30;C yy(){return chrono::duration<C>(Zi::now()-YL).count();}uint64_t cM=20261208;unsigned Zj(){
cM ^=cM>>12;cM ^=cM<<25;cM ^=cM>>27;return(cM*2685821657736338717ULL)>>32;
}int yu(int count){return(uint64_t(Zj())*count)>>32;}C cu(){return(Zj()+0.5)/4294967296.;}struct QS{char zM[65536];size_t bL=0,size=0;int O(){if(bL==size){
size=fread(zM,1,sizeof zM,stdin);bL=0;if(!size)return -1;
}return zM[bL++];
}Xb bJ(bool Yd=false){int c=O();while(c>=0&&c<=' ')c=O();Xb Xa=0;while(c>='0'&&c<='9'){Xa=10*Xa+c-'0';c=O();
}if(!Yd)return Xa;Xa*=1000;if(c=='.'){int Ye=100;for(c=O();c>='0'&&c<='9';c=O(),Ye/=10)
Xa+=Ye*(c-'0');
}return Xa;
}
}bq;struct ac{int bj=0,ct=0;ac operator+(ac b)const{return{bj+b.bj,ct+b.ct};}ac operator-(ac b)const{return{bj-b.bj,ct-b.ct};}
};struct ad{Xb xI=0,zh=0;ad operator+(ad b)const{return{xI+b.xI,zh+b.zh};}ad operator-(ad b)const{return{xI-b.xI,zh-b.zh};}
};Xb bf(ad a,ad b){return b.xI*a.zh-a.xI*b.zh;}int n,Q,Lo[K],Hi[K];Xb aB,bd;C br;ad zu[K];ac zF[K][K];int yb[K][K];S ye[K],cd[K],cY;
bitset<K>cf[K],cP[K];bool bh=true,be=true;struct zB{Xb aw=Xh;ac aj;C df()const{return log(max(1e-100,C(Q+aj.bj)))- aw*br - aj.ct*Xm;
}bool Yf(const zB& bO)const{if(aw==Xh)return false;if(aw>aB||bO.aw>aB)return aw<bO.aw;return df()>bO.df()+1e-13;
}
};zB au,aE;S zE,al;bool readProblem(){n=bq.bJ();if(n<1||n>=K)return false;Xb YM=bq.bJ();aB=bq.bJ();br=1./aB;for(int i=0;i<n;++i){Q+=bq.bJ(true);
zu[i]={bq.bJ(),bq.bJ()};bd+=YM*zu[i].zh+bq.bJ()*zu[i].xI;if(bf(zu[i],zu[0]))be=false;
}for(int i=0;i<n;++i)for(int j=0;j<n;++j)zF[i][j].bj=bq.bJ(true);for(int i=0;i<n;++i)for(int j=0;j<n;++j){auto& e=zF[i][j];e.ct=bq.bJ(true);yb[i][j]=(e.bj<<13)+e.ct;}
int m=bq.bJ();bh=(m==0);while(m--){int u=bq.bJ()-1,v=bq.bJ()-1;cd[u].push_back(v);ye[v].push_back(u);
}S yU(n);for(int u=0;u<n;++u){Lo[u]=bq.bJ()-1;Hi[u]=bq.bJ()-1;bh &=Lo[u]==0&&Hi[u]==n-1;yU[u]=ye[u].size();if(!yU[u])cY.push_back(u);
}for(int i=0;i<n;++i){if(i>=int(cY.size()))return false;int u=cY[i];Lo[u]=max(Lo[u],int(cf[u].count()));for(int v:cd[u]){cf[v]|=cf[u];cf[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);if(!--yU[v])cY.push_back(v);
}
}for(int i=n-1;i>=0;--i){int v=cY[i];Hi[v]=min(Hi[v],n-1-int(cP[v].count()));for(int u:ye[v]){cP[u]|=cP[v];cP[u].set(v);Hi[u]=min(Hi[u],Hi[v]-1);
}if(Hi[v]<Lo[v])return false;
}return true;
}zB aZ(const S& W){if(int(W.size())!=n)return{};zB Xa{bd,{}};Xb Zk=0;bitset<K>cE;int bw=n;for(int k=0;k<n;++k){int u=W[k];
if(u<0||u>=n||cE[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:ye[u])if(!cE[v])return{};
cE.set(u);Xa.aw+=Zk*zu[u].zh;Zk+=zu[u].xI;Xa.aj=Xa.aj+zF[bw][u];
bw=u;
}return Xa;
}void bs(const S& W){zB v=aZ(W);if(v.aw<aE.aw){aE=v;al=W;
}if(v.Yf(au)){au=v;zE=W;
}
}bool smallProblem(){if(n>20)return false;const int Xv=(1<<n)-1;S yP(n),ah(n),ai(Xv+1);vector<Xb>cS(Xv+1,Xh);for(int u=0;u<n;++u){
for(int v:ye[u])yP[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i)ah[i]|=1<<u;
}for(int bE=1;bE<=Xv;++bE)
ai[bE]=ai[bE&(bE-1)]+zu[__builtin_ctz(bE)].xI;
cS[Xv]=0;for(int bE=Xv-1;bE>=0;--bE){for(int s=ah[__builtin_popcount(bE)]&~bE;s;s&=s-1){int u=__builtin_ctz(s);
if(!(yP[u]&~bE))
cS[bE]=min(cS[bE],cS[bE|(1<<u)]+ai[bE]*zu[u].zh);
}
}S bN;int bE=0;for(int k=0;k<n;++k){for(int s=ah[k]&~bE;s;s&=s-1){int u=__builtin_ctz(s),O=bE|(1<<u);if(!(yP[u]&~bE)&&cS[bE]==cS[O]+ai[bE]*zu[u].zh){
bN.push_back(u);bE=O;break;
}
}
}bs(bN);if(n>11)return false;bN.clear();bool aV=true;int Yg=0;auto XU=[&](auto&& Zl,int de,zB YN,int yf)->void{if((++Yg&4095)==0&&yy()>bA*.55)aV=false;
if(!aV)return;
if(de==Xv){if(YN.Yf(au))bs(bN);return;
}for(int s=ah[bN.size()]&~de;s;s&=s-1){int u=__builtin_ctz(s),O=de|(1<<u);Xb aw=YN.aw+ai[de]*zu[u].zh;if(yP[u]&~de||aw+cS[O]>aB)continue;bN.push_back(u);
Zl(Zl,O,{aw,YN.aj+zF[yf][u]},u);bN.pop_back();if(!aV)break;
}
};XU(XU,0,{bd,{}},n);return aV;
}S cz(const S& XV,bool am,C Yh){S zc(n),Xf(n),xC(n),yU(n),Xo(n);for(int k=0;k<n;++k){int u=XV[k];Xo[u]=am?n-1-k:k;Xf[u]=am?n-1-Hi[u]:Lo[u];
zc[u]=am?n-1-Lo[u]:Hi[u];++xC[zc[u]];yU[u]=(am?cd[u]:ye[u]).size();
}for(int i=0,cZ=0;i<n;++i){cZ+=xC[i];xC[i]=i+1-cZ;
}S cq;int bw=n;C yQ=max(1.,Q+80000.*(n-1));for(int i=0;i<n;++i){int ay=i;while(ay<n&&xC[ay]>0)++ay;int cb=-1;C aq=-1e100;for(int u=0;u<n;++u){
if(yU[u]||Xf[u]>i||zc[u]>ay)continue;
ac aW=am?zF[u][bw]:zF[bw][u];C Yi=-C(Xo[u])/n;if(Yh>0)
Yi+=Yh*(n*(aW.bj/yQ-Xm*aW.ct)+.04*cu());
if(Yi>aq){aq=Yi;cb=u;}
}if(cb<0)return{};yU[cb]=-1;for(int v:(am?ye[cb]:cd[cb]))--yU[v];for(int j=i+1;j<zc[cb];++j)--xC[j];cq.push_back(cb);bw=cb;
}if(am)reverse(cq.begin(),cq.end());return cq;
}S cover(bool am=false){S bT(n,-1),yT(n,-1);auto zG=[&](auto&& Zm,int u,int cL)->bool{for(int v:(am?ye[u]:cd[u]))if(yT[v]!=cL){yT[v]=cL;
if(bT[v]<0||Zm(Zm,bT[v],cL)){bT[v]=u;return true;
}
}return false;
};for(int u:cY)zG(zG,u,u);return bT;
}S zY(S bT,bool am,bool& XG){vector<ad>size(zu,zu+n);vector<S>ax(n);for(int i=0;i<n;++i)ax[i]={i};S cx;XG=true;for(int zy=n;zy;--zy){int u=-1;
bool YO=false;for(int v=0;v<n;++v)if(!ax[v].empty()){Xb aU=u<0?0:bf(size[u],size[v]);if(u<0||(am?aU>0:aU<0)){u=v;YO=false;
}else if(!aU)YO=true;
}if(YO)XG=false;auto& XW=bT[u]<0?cx:ax[bT[u]];XW.insert(XW.end(),ax[u].begin(),ax[u].end());ax[u].clear();if(bT[u]>=0)size[bT[u]]=size[bT[u]]+size[u];
for(int& p:bT)if(p==u)p=bT[u];
}if(am)reverse(cx.begin(),cx.end());return cx;
}void zt(const S& a,const S& b,C aO,int yv){if(a.empty()||b.empty()||yy()>=aO)return;const S*bB[2]={&a,&b};int cG[K],di[K],yP[K]={};
int count[2]={int(a.size()),int(b.size())};Xb xI[2][K]={};for(int s=0;s<2;++s)for(int j=0;j<count[s];++j){int u=(*bB[s])[j];cG[u]=s;di[u]=j;
xI[s][j+1]=xI[s][j]+zu[u].xI;
}for(int u=0;u<n;++u)for(int p:ye[u]){if(cG[u]!=cG[p])yP[u]=max(yP[u],di[p]+1);else if(di[p]>=di[u])return;
}const int YP=count[1]+1,cZ=(count[0]+1)*YP;struct YQ{Xb ba;int u,to;};struct Qf{Xb Xp=Xh;YQ move[2];int yU=0;
};vector<Qf>bl(cZ);bl.back().Xp=0;for(int i=count[0];i>=0;--i){for(int j=count[1];j>=0;--j){const int yd=i+j,at=i*YP+j;auto& cM=bl[at];for(int s=0;s<2;++s){
int zp=s?j:i;if(zp==count[s])continue;int u=(*bB[s])[zp],to=at+(s?1:YP);if(yd<Lo[u]||yd>Hi[u]||yP[u]>yd-zp||bl[to].Xp==Xh)continue;
Xb aJ=zu[u].zh*(xI[0][i]+xI[1][j])+bl[to].Xp;cM.Xp=min(cM.Xp,aJ);cM.move[cM.yU++]={aJ,u,to};
}for(int k=0;k<cM.yU;++k)cM.move[k].ba-=cM.Xp;
}
}if(bl[0].Xp==Xh)return;Xb Zn=aB-bd-bl[0].Xp;S W;for(int at=0;at!=cZ-1;){const auto& aC=bl[at];const YQ& move=aC.move[aC.move[0].ba!=0];
W.push_back(move.u);at=move.to;
}bs(W);if(Zn<0)return;vector<array<C,2>>Xa(cZ);C dh=1,Xp=1,bo=0;for(int it=0;it<yv&&yy()<aO;++it){C yQ=max(1,Q+au.aj.bj);
auto aW=[&](int u,int v){return zF[u][v].bj/yQ-zF[u][v].ct*Xm;};for(int at=cZ-2;at>=0;--at){const auto& aC=bl[at];for(int k=0;k<aC.yU;++k){const YQ& x=aC.move[k];
const auto& aF=bl[x.to];C XL=aF.yU ? -1e100:0.;for(int h=0;h<aF.yU;++h)
XL=max(XL,aW(x.u,aF.move[h].u)+Xa[x.to][h]);
Xa[at][k]=XL-dh*x.ba*br;
}
}int bw=n;Xb yY=Zn;W.clear();bool zX=false;for(int at=0;at!=cZ-1;){auto& aC=bl[at];int k=0;if(aC.yU==2){
k=Xa[at][1]+aW(bw,aC.move[1].u)>Xa[at][0]+aW(bw,aC.move[0].u);if(aC.move[k].ba>yY){zX=true;k^=1;
}
}auto x=aC.move[k];yY-=x.ba;bw=x.u;W.push_back(bw);at=x.to;
}bs(W);if(zX)Xp=dh;else if(dh>1)bo=dh;else if(Q+au.aj.bj==yQ)break;else continue;dh=bo?sqrt(Xp*bo):Xp*6;if(bo&&bo<1.00001*Xp)break;
}
}bool weave(S cw,const S& O){int a[3][K],l[3]={},id[K],at[K],bH[K][3]={};Xb Xg[3][K]={};for(int j=0;j<3;j++){a[j][0]=n;for(int u=cw[j];u>=0;u=O[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;Xg[j][h]=Xg[j][h-1]+zu[u].xI;
}
}for(int u=0;u<n;u++)for(int v:ye[u])
bH[u][id[v]]=max(bH[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];vector<array<unsigned char,3>>Yj(N);vector<array<C,3>>dp(M);
C yQ=max(1,Q+70000*(n-1)),zh=1;for(int bU=0;bU<9&&yy()<bA*.55;bU++){int x[3];for(int z=1;z<N;z++){if(!(z&32767)&&yy()>bA*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];int k=x[0]+x[1]+x[2]-1;Xb t=Xg[0][x[0]]+Xg[1][x[1]]+Xg[2][x[2]];for(int i=0;i<3;i++){C &aq=dp[z%M][i];aq=-1e90;
int u=a[i][x[i]];if(u==n||k<Lo[u]||k>Hi[u])continue;if(bH[u][0]>x[0]||bH[u][1]>x[1]||bH[u][2]>x[2])continue;auto &p=dp[(z-s[i])%M];for(int j=0;j<3;j++){
ac e=zF[a[j][x[j]-(i==j)]][u];C d=(!k?0:p[j])+e.bj/yQ-e.ct*Xm;if(d>aq){aq=d;Yj[z][i]=j;}
}aq-=(t-zu[u].xI)*zu[u].zh*br*zh;
}
}auto &v=dp[(N-1)%M];int i=max_element(v.begin(),v.end())-v.begin();if(v[i]<-1e80)return false;S q(n);for(int z=N-1,k=n;z;){q[--k]=a[i][x[i]--];
int j=Yj[z][i];z-=s[i];i=j;
}zB r=aZ(q);bs(q);if(r.aw>aB){zh*=10;continue;}if(zh>1)return false;if(yQ==Q+r.aj.bj)return true;yQ=max(1,Q+r.aj.bj);
}return false;
}C yN[2][K],Xr=1;bool pr;template<class F>void auctions(F c,C XR,int yv,C bw){C XX[2][K]={};for(int h=0;h<yv&&yy()<bw;h++){int a=h&1;
for(int i=0;i<n;i++){C aq[10]={};for(int j=0;j<n;j++)if(i!=j){C q=(a?c(j,i):c(i,j))-XX[1-a][j];if(q<=aq[9])continue;int k=9;while(k&&q>aq[k-1])aq[k]=aq[k-1],k--;
aq[k]=q;
}C v=aq[9];for(int k=8;k>=0;k--)v+=(aq[k]-v)*XR;XX[a][i]+=(v-XX[a][i])*.76;
}
}memcpy(yN,XX,sizeof XX);
}void braid(S cw,const S& O,int dj,C zh,C aX,bool ys,C yZ,int Zo){int m=cw.size();if(m<2||m>96||yy()>=aX)return;int nx[K],id[K],zc[K],yS[K],yp[K]={};S bB[96];
ad XI[K];for(int i=0;i<m;i++){auto& l=bB[i];for(int u=cw[i];u>=0;u=O[u])l.push_back(u);if(ys)reverse(l.begin(),l.end());int bw=n;
for(int j=int(l.size())-1;j>=0;--j){int u=l[j];nx[u]=bw;id[u]=i;zc[u]=ys?n-1-Lo[u]:Hi[u];yS[u]=ys?n-1-Hi[u]:Lo[u];ad a=zu[u];if(ys)swap(a.zh,a.xI);
XI[u]=XI[bw]+a;yp[u]=yp[bw]+1;bw=u;
}
}static Xb D[K][K],ba[K][K];static C yB[K][K];C yQ=max(1,Q+max(au.aj.bj,60000*(n-1)));Xb ao=bd;for(int i=0;i<m;i++)for(int u:bB[i]){
ao+=(XI[u].xI-XI[nx[u]].xI)*XI[nx[u]].zh;
}for(int i=0;i<m;i++)for(int j=0;j<i;j++){for(int a=int(bB[i].size())-1;a>=0;a--)for(int b=int(bB[j].size())-1;b>=0;b--){int u=bB[i][a],v=bB[j][b];
auto first=[&](int x,int y){if((ys?cP[x]:cf[x])[y]||yS[x]>=zc[y])return Xh;return D[nx[x]][y]+(XI[x].xI-XI[nx[x]].xI)*XI[y].zh;
};Xb x=first(u,v),y=first(v,u),z=min(x,y);D[u][v]=D[v][u]=z;ba[u][v]=x-z;ba[v][u]=y-z;
}ao+=D[bB[i][0]][bB[j][0]];
}for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){ac e=ys?zF[v][u]:zF[u][v];yB[u][v]=e.bj/yQ-e.ct*Xm;
}if(m>=5&&m<=25){auctions([&](int i,int j){return(ys?cf[j][i]:cf[i][j])||yS[i]+1>zc[j]||yS[j]>zc[i]+1?0.:yB[i][j];},.175,6,aX);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)yB[i][j]-=0.46*(yN[0][i]+yN[1][j]);
}static C A[K][K],Z[K][K],P[K][K];bool Yk=m>=5&&m<=25;if(Yk){C T=ys?.031:.023;
auto Xg=[&](C x,C y){C g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};auto Xs=[&](int x,int y){return ba[x][y]*br*n*zh;};auto XR=[&](int p,int q){
if((ys?cP[p]:cf[p])[q]||yS[p]+1>zc[q]||yS[q]>zc[p]+1)return -1e7;
C c=Xs(p,q)+Xs(q,nx[p]);return n*yB[p][q]-c-(ys?0.13+.005:0.13)-.11*min(c,.25);
};for(int r=0;;r++){
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(bB[i].size())-1;a>=0;a--)for(int b=int(bB[j].size())-1;b>=0;b--){int u=bB[i][a],v=bB[j][b],x=nx[u],y=nx[v];C b1=Xs(u,v),b2=Xs(v,u);
C f=Xg(A[x][v]-b1,A[u][y]-b2);C g=Xg(Xg(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+Xg(XR(u,v),XR(v,u)));A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=(.46*(g-Z[x][v])+.16*(f-A[x][v]))/n;P[v][u]=(.46*(g-Z[u][y])+.16*(f-A[u][y]))/n;
}
if(r>=(Zo?0:1))break;
static C H[K][K];memset(H,0,sizeof H);C U[K]={},V[K]={};
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
H[bB[i][0]][bB[j][0]]=1;
for(int u:bB[i])for(int v:bB[j]){
int x=nx[u],y=nx[v];auto f=[&](C a){C d=(a-Z[u][v])/T;return d< -20?0.:H[u][v]*exp(d);};
H[x][v]+=f(Z[x][v]-Xs(u,v));H[u][y]+=f(Z[u][y]-Xs(v,u));
C p=f(Z[x][y]+XR(u,v)),q=f(Z[x][y]+XR(v,u));U[u]+=p;V[v]+=p;U[v]+=q;V[u]+=q;H[x][y]+=p+q;
}
}
for(int i=0;i<n;i++)if(int j=nx[i];j<n){C w=1/(1+exp((0.13-n*yB[i][j])/T));U[i]+=w;V[j]+=w;}
for(auto p:{U,V})for(int i=0;i<n;i++)p[i]=1*T*clamp(log((p[i]+.1)/2.2),-2.,2.)/n;
for(int i=0;i<n;i++)for(int j=0;j<n;j++)yB[i][j]-=U[i]+V[j];
}
}C Yl=br*zh;struct XD{C xL;int yf,bw;Xb aJ;};const XD Zp{-1e90,-1,n,0};auto runBeam=[&]<int L>(){struct Ym{uint64_t Xi;XD Xd,Xn;int minD;unsigned short bm[L];Xb Xw[L>25?1:L];C zk[L>25?1:L];
};struct Qg{Xb d,c;C v,p;};static Qg tr[K][K];
if constexpr(L==25)for(int u=0;u<n;u++)for(int v=0;v<n;v++)P[u][v]+=Yl*min(ba[u][v],aB+1);
if constexpr(L==25)for(int u=0;u<n;u++){
int x=nx[u];for(int v=0;v<n;v++)
tr[u][v]={min(ba[v][x],aB+1)-min(ba[v][u],aB+1),min(ba[x][v],aB+1),P[v][x]-P[v][u],P[x][v]};
}
auto Qh=[&](Ym&t,Ym&p,int j,int Xj){
auto Xt=tr[Xj];Xb Xg=0;C val=0;
for(int i=0;i<m;i++){int v=p.bm[i];t.bm[i]=v;
if constexpr(L==25){auto &e=Xt[v];t.Xw[i]=p.Xw[i]+e.d;t.zk[i]=p.zk[i]+e.v;Xg+=e.c;val+=e.p;}}
t.bm[j]=nx[Xj];t.minD=min(p.minD,zc[nx[Xj]]);if(p.minD==zc[Xj]){t.minD=n;for(int i=0;i<m;i++)t.minD=min(t.minD,zc[t.bm[i]]);}if constexpr(L==25)t.Xw[j]=Xg,t.zk[j]=val;
};
struct Yn{uint64_t Xi;XD Xd,Xn;int XE,i;C bF;};int YR[K]={};vector<unsigned>XY;XY.reserve(2*dj*n);
Ym first{};first.Xn=Zp;first.Xd={0,-1,n,ao};for(int i=0;i<m;i++)first.bm[i]=bB[i][0];zc[n]=n;first.minD=n;for(int i=0;i<m;i++)first.minD=min(first.minD,zc[first.bm[i]]);if constexpr(L==25)for(int j=0;j<m;j++)for(int i=0;i<m;i++){int u=first.bm[j],v=first.bm[i];first.Xw[j]+=min(ba[u][v],aB+1);first.zk[j]+=P[u][v];}vector<Ym>bx(1,first),bi;
int size=1;while(size<(m+2)*dj)size*=2;vector<unsigned>xD(size,~0u);vector<Yn>Xk;Xk.reserve(m*dj);
uint64_t Yo[K],cD=67438199;for(int i=0;i<n;i++){cD^=cD<<13;cD^=cD>>7;cD^=cD<<17;Yo[i]=cD;}int YM=dj;C Zq=yy(),YS=-1e50,cost=0;int processed=0;C av[K];
S Zr[K];for(int u=0;u<n;u++){av[u]=log(yp[u])*yZ/n;
for(int v=0;v<=n;v++)yB[v][u]+=av[u];
for(int v:(ys?cd[u]:ye[u]))if(id[u]!=id[v])Zr[u].push_back(v);}
int Xx[K]={};uint64_t YT=0;bool XM=Zo&&au.aw<=aB&&Yk;
if(XM)for(int k=0;k<n;k++)Xx[zE[ys?n-1-k:k]]=k;
C Zs=0;
for(int k=0;k<n;k++){C now=yy();if(now>aX)return;
if(k>=8&&(k&7)==0){
C dt=(now-Zq)/processed;
cost=k<=16?dt:.37*dt+.63*cost;
if(k>=40&&cost>0){
C goal=(aX-now)*0.93/(cost*(n-k));
dj=clamp(int(min(goal,1.11*dj)),16,YM);
}
Zq=now;processed=0;
}
processed+=bx.size();
if(XM)YT^=Yo[zE[ys?n-1-k:k]];
Xk.clear();for(int s=0;s<int(bx.size());s++){const auto& p=bx[s];auto a=p.bm;
int bg=-1;if(p.minD<=k)for(int i=0;i<m;i++)if(a[i]!=n&&zc[a[i]]<=k){if(bg!=-1||zc[a[i]]<k){bg=-2;break;}bg=i;
}if(bg==-2)continue;for(int i=bg<0?0:bg;i<(bg<0?m:bg+1);i++){int u=a[i];if(u==n||yS[u]>k||(XM&&abs(Xx[u]-k)>64))continue;bool ok=true;
if constexpr(L!=25)for(int v:Zr[u])if(yp[a[id[v]]]>=yp[v]){ok=false;break;}
if(!ok)continue;
Xb c=0;C YU=0;if constexpr(L==25)c=p.Xw[i],YU=p.zk[i];
else{for(int j=0;j<m;j++)c+=min(ba[u][a[j]],aB+1);YU=c*Yl;}
C x=p.Xd.aJ+c<=aB?p.Xd.xL+yB[p.Xd.bw][u]:-1e90;C y=p.Xn.aJ+c<=aB?p.Xn.xL+yB[p.Xn.bw][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.Xd:p.Xn;XD e{max(x,y)-YU,q.yf,u,q.aJ+c};
if(XM)e.xL-=(.016/n)*(Xx[u]-k);
if(k>12&&k<n-12&&e.xL<YS&&(!XM||(p.Xi^Yo[u])!=YT))continue;
uint64_t Xi=p.Xi^Yo[u];int h=Xi&(size-1);
while((xD[h]>>23)==unsigned(k)&&Xk[xD[h]&8388607].Xi!=Xi)h=(h+1)&(size-1);
if((xD[h]>>23)!=unsigned(k)){xD[h]=(unsigned(k)<<23)|Xk.size();Xk.push_back({Xi,e,Zp,s,i,e.xL});
}else{auto& b=Xk[xD[h]&8388607];if(e.xL>b.Xd.xL){b.Xn=b.Xd;b.Xd=e;b.XE=s;b.i=i;b.bF=e.xL;}else if(e.xL>b.Xn.xL)b.Xn=e;
}
}
}if(Xk.empty())return;if(XM)for(auto& e:Xk)if(e.Xi==YT){Zs=e.Xd.xL;e.bF+=10;break;}
if(int(Xk.size())>dj){
if(L==25&&k<n-1)for(auto& b:Xk){
auto&p=bx[b.XE];int u=b.Xd.bw;C h=-1e90,h2=-1e90;
for(int j=0;j<m;j++){int v=j==b.i?nx[u]:p.bm[j];if(v!=n){
C d=yB[u][v]-p.zk[j];h2=max(h2,min(h,d));h=max(h,d);
}}
b.bF+=.45*h+.12*max(h2,h-.24/n);}
nth_element(Xk.begin(),Xk.begin()+dj,Xk.end(),[](auto&a,auto&b){return a.bF>b.bF;});
C Zt=Xk[dj].bF;
YS=XM?min(Zt-.06/n,Zs-.75/n):Zt-(Yk?.008:.15)/n;Xk.resize(dj);
}else YS=-1e50;
YR[k+1]=XY.size();bi.resize(Xk.size());for(int j=0;j<int(Xk.size());j++){auto& b=Xk[j];auto& t=bi[j];t.Xi=b.Xi;auto &p=bx[b.XE];Qh(t,p,b.i,p.bm[b.i]);
t.Xd=b.Xd;t.Xn=b.Xn;for(auto e:{&t.Xd,&t.Xn})if(e->xL>-1e80){XY.push_back((unsigned(k?e->yf-YR[k]:0)<<9)|e->bw);e->yf=XY.size()-1;
}
}bx.swap(bi);
}for(auto e:{bx[0].Xd,bx[0].Xn})if(e.xL>-1e80){S W;for(int k=n,v=e.yf;k>0;--k){unsigned Zu=XY[v];W.push_back(Zu&511);v=YR[k-1]+int(Zu>>9);}if(!ys)reverse(W.begin(),W.end());bs(W);
}
};
if(Yk)runBeam.template operator()<25>();else runBeam.template operator()<96>();}
bool zs(){S yV=cY;stable_sort(yV.begin(),yV.end(),[](int x,int y){return Hi[x]<Hi[y];});bs(cz(yV,false,0));bs(cY);if(n==1||equal(Lo,Lo+n,Hi))return au.aw<=aB;
if(smallProblem())return true;
S bT=cover();S O(n,-1),cw;for(int u=0;u<n;++u){if(bT[u]<0)cw.push_back(u);else O[bT[u]]=u;
}if(cw.size()==1)return au.aw<=aB;if(cw.size()==3&&weave(cw,O))return true;int cH=0;for(int u=0;u<n;u++)cH+=Hi[u]-Lo[u];
if(cw.size()>=4&&int(cw.size())<=min(96,max(24,n/6))&&cH>60*n){int m=cw.size();int dj=min({11600,183000/m,3400000/(m*m)});for(int z=0;z<2&&yy()<min(4.2,bA-.02)-.09;z++){
C Yp=z?min(4.20,bA-.02):min(3.92,bA-.02);
braid(cw,O,z?min(dj,470):dj,z?1.:1.07,Yp,z,z?.04:.025,z);
}
}if(cw.size()==2){S bB[2];for(int s=0;s<2;++s)
for(int u=cw[s];u>=0;u=O[u])bB[s].push_back(u);
zt(bB[0],bB[1],min(bA*.65,yy()+.25),22);
}if(be)return false;S Xo(n);for(int k=0;k<n;++k)Xo[cY[k]]=k;for(int bG=0;bG<14&&yy()<bA*.25;++bG){bool back=bG%2;S Yq(n,-1);if(bG==0)Yq=bT;
else if(bG==1)Yq=cover(true);else for(int u=0;u<n;++u){const auto& bM=back?cd[u]:ye[u];for(int p:bM){int& Xj=Yq[u];
if(Xj<0||(back?Xo[p]<Xo[Xj]:Xo[p]>Xo[Xj]))Xj=p;
}
}bool XG=false;S W=zY(Yq,back,XG);for(int i=0;i<n;++i)Xo[W[i]]=i;zB v=aZ(W);bs(W);if(v.aw==aB&&XG)return true;if(v.aw>aB){bs(cz(W,back,0));
bs(cz(W,!back,0));
}if(au.aw<=aB&&bG>=2)break;
}stable_sort(yV.begin(),yV.end(),[](int x,int y){return bf(zu[x],zu[y])>0;});bs(cz(yV,false,0));bs(cz(yV,true,0));return false;
}bool za=false;S yI(C yQ,C zh,C Zv,C aX,const vector<S>& cc={}){const bool cn=!cc.empty();int m=cn?int(cc.size()):n+1;auto Zw=[&](const S& O){
S W;W.reserve(n);for(int u=O[m-1];u!=m-1;u=O[u]){if(!cn)W.push_back(u);else W.insert(W.end(),cc[u].begin(),cc[u].end());
}return W;
};vector<C>Qi(m*m);auto aJ=[&](int u,int v)->C&{return Qi[u*m+v];};for(int u=0;u<m;++u)for(int v=0;v<m;++v){if(u==v){aJ(u,v)=1e10;continue;}if(cn){
ac e=zF[cc[u].back()][cc[v].front()];aJ(u,v)=Xm*e.ct-e.bj/yQ;continue;
}C w=Xm*zF[u][v].ct-zF[u][v].bj/yQ;if(u<n&&v<n){if(cf[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v])w+=5.;w+=zh*max(0LL,-bf(zu[u],zu[v]))*br;
}aJ(u,v)=w+Zv*cu()/n;
}S bQ(m,-1),O(m,-1),yf(m);vector<C>ce(m),XA(m);vector<char>aV(m);vector<char>Yr(m),zi(m*m);auto zG=[&](int Zx,C aM=1e70)->bool{
fill(XA.begin(),XA.end(),1e80);fill(aV.begin(),aV.end(),0);int u=Zx,cT=-1;C bz=0;while(u!=-1){C ao=u==Zx?0:bz-aJ(u,O[u])+ce[O[u]];
int v=-1;for(int j=0;j<m;++j)if(!aV[j]&&!Yr[j]){C d=ao+aJ(u,j)-ce[j];if(!zi[u*m+j]&&d<XA[j]){XA[j]=d;yf[j]=u;
}if(v<0||XA[j]<XA[v]||(XA[j]==XA[v]&&bQ[j]<0))v=j;
}if(v<0||XA[v]>1e60||XA[v]>aM+1e-12)return false;bz=XA[v];aV[v]=1;cT=v;u=bQ[v];
}for(int j=0;j<m;++j)if(aV[j])ce[j]+=XA[j]-bz;while(cT>=0){u=yf[cT];bQ[cT]=u;swap(O[u],cT);
}return true;
};for(int Xt=0;Xt<m;++Xt){if((Xt&15)==0&&yy()>=aX)return{};if(!zG(Xt))return{};
}if(be&&zh==0&&Zv==0&&yQ==Q+au.aj.bj){C Zy=0;if(cn)for(auto& W:cc)for(int i=1;i<int(W.size());++i){ac e=zF[W[i-1]][W[i]];Zy+=Xm*e.ct-e.bj/yQ;
}int Zz=0;bool zU=true;C zx=-1e100;auto ZA=[&](auto&& XU,int aS)->void{if(yy()>=aX||aS>40||++Zz>40000){zU=false;return;}C Xg=Zy;
for(int i=0;i<m;++i)Xg+=aJ(i,O[i]);
C YV=log(yQ)-1.+Q/yQ-Xg-aE.aw*br;if(YV<=au.df()+1e-12)return;S XZ;bitset<K>cE;
for(int i=0;i<m;++i)if(!cE[i]){int size=0;S zP;for(int u=i;!cE[u];u=O[u]){cE.set(u);++size;if(!Yr[O[u]])zP.push_back(u);
}if(size==m){zx=max(zx,YV);bs(Zw(O));return;
}if(zP.empty())return;if(XZ.empty()||zP.size()<XZ.size())XZ=move(zP);
}auto Qj=O,Qk=bQ;auto Ql=ce;int Yd=0;for(int u:XZ){if(yy()>=aX||Zz>40000){zU=false;break;}int v=O[u];O[u]=bQ[v]=-1;zi[u*m+v]=1;
C aM=aJ(u,v)-ce[v]+YV-au.df();if(zG(u,aM))XU(XU,aS+1);zi[u*m+v]=0;O=Qj;bQ=Qk;ce=Ql;Yr[v]=1;++Yd;
}for(int k=0;k<Yd;++k)Yr[O[XZ[k]]]=0;
};ZA(ZA,0);if(zU&&!cn&&zx<=au.df()+1e-11)
za=true;
}struct ZB{C bD;int a,b,c,d;bool operator<(const ZB& x)const{return bD>x.bD;}
};S bu(m,-1);int zV=0;for(int i=0;i<m;++i)if(bu[i]<0){for(int j=i;bu[j]<0;j=O[j])bu[j]=zV;++zV;
}priority_queue<ZB>Ys;auto bK=[&](int u,int v){if(bu[u]==bu[v])return;int x=O[u],y=O[v];Ys.push({aJ(u,y)+aJ(v,x)-aJ(u,x)-aJ(v,y),u,v,x,y});
};if(zV>1)
for(int u=0;u<m;++u)for(int v=0;v<u;++v)bK(u,v);
while(zV>1){if(yy()>=aX||Ys.empty())return{};auto[bD,u,v,x,y]=Ys.top();Ys.pop();
if(bu[u]==bu[v]||O[u]!=x||O[v]!=y)continue;
int Xj=bu[v];for(int& id:bu)if(id==Xj)id=bu[u];swap(O[u],O[v]);--zV;for(int i=0;i<m;++i){bK(u,i);bK(v,i);}
}return Zw(O);
}void yr(C aX){if(n<12)return;vector<C>Xo(n);S aN(n-1);iota(aN.begin(),aN.end(),1);for(int ZC=0;yy()<aX;++ZC){C yQ=max(1,Q+au.aj.bj);
int size=min(n-1,25+yu(min(n,120)));int aD=yu(n),Yt=zE[aD];auto aW=[&](int u,int v){return n*(zF[u][v].bj/yQ-Xm*zF[u][v].ct);};for(int i=1;i<n;++i){
int u=zE[i-1],v=zE[i];C z=cu();switch(ZC%4){case 0: z+=3.*aW(u,v);break;case 1: z-=2.*max({aW(u,Yt),aW(Yt,u),aW(v,Yt),aW(Yt,v)});break;
case 2: z+=aW(u,v)+(abs(i-aD)<=size/3?-.85:0.);break;default: break;
}Xo[i]=z;
}if(size<n-1)
nth_element(aN.begin(),aN.begin()+size,aN.end(),[&](int a,int b){return Xo[a]<Xo[b];});
bitset<K>cI;for(int i=0;i<size;++i)cI.set(aN[i]);vector<S>Yu(1);
for(int i=0;i<n;++i){if(cI[i])Yu.emplace_back();Yu.back().push_back(zE[i]);
}Yu.push_back({n});bs(yI(yQ,0.,0.,min(aX,yy()+.014),Yu));
}
}struct af{Xb xI,cQ;int begin,end;
};struct ab{int u,to;Xb ba;C Xa;
};C yG=1;C xK=numeric_limits<C>::infinity();bool YW(){return au.aw<=aB&&xK<=au.df()+1e-11;
}void xE(vector<af>& Xc,vector<ab>& aj,C aX,bool cr=false,bool YX=false){auto YY=[&](const S& bN,Xb=Xh){if(cr)bs(S(bN.rbegin(),bN.rend()));else bs(bN);
};int end=Xc.size()-1;Xc[end].cQ=0;for(int i=end-1;i>=0;--i){af& bI=Xc[i];int bs=bI.begin;for(int j=bI.begin;j<bI.end;++j){ab x=aj[j];
if(Xc[x.to].cQ==Xh)continue;
x.ba+=Xc[x.to].cQ;bI.cQ=min(bI.cQ,x.ba);aj[bs++]=x;
}bI.end=bs;for(int j=bI.begin;j<bI.end;++j)aj[j].ba-=bI.cQ;
}if(Xc[0].cQ>=Xh)return;const Xb zN=aB-bd-Xc[0].cQ;S W;W.reserve(n);for(int i=0;i!=end;){int e=Xc[i].begin;while(aj[e].ba)++e;W.push_back(aj[e].u);
i=aj[e].to;
}YY(W,aB-zN);if(zN<0)return;vector<Xb>X0(Xc.size(),Xh);X0[0]=0;int de=0;for(int i=0;i<end;++i){auto& bI=Xc[i];int begin=bI.begin;bI.begin=de;
if(X0[i]<=zN)for(int j=begin;j<bI.end;++j){ab x=aj[j];Xb aJ=X0[i]+x.ba;if(aJ>zN)continue;X0[x.to]=min(X0[x.to],aJ);aj[de++]=x;
}bI.end=de;
}aj.resize(de);C bv=yG,lo=1,hi=0;C ZD=0,ZE=0;Xb yF=-1,zn=-1;C yQ=max(1,Q+au.aj.bj);auto cs=[&](int u,int v){if(cr)swap(u,v);
return zF[u][v].bj/yQ-Xm*zF[u][v].ct;
};C zw=1;for(int bU=0;bU<17&&yy()<aX;++bU){for(int i=end-1;i>=0;--i){if((i&4095)==0&&yy()>=aX)return;const auto& bI=Xc[i];for(int j=bI.begin;j<bI.end;++j){
ab& x=aj[j];const auto& XW=Xc[x.to];C aq=x.to==end?0.:-1e80;for(int p=XW.begin;p<XW.end;++p)
aq=max(aq,aj[p].Xa+cs(x.u,aj[p].u));
x.Xa=aq-bv*br*x.ba;
}
}zw=bv;int yg=n;Xb aR=0;C bj=0;for(int i=0;i!=end;){const af& bI=Xc[i];int aG=bI.begin;C aq=-1e80;for(int p=bI.begin;p<bI.end;++p){
C d=aj[p].Xa+cs(yg,aj[p].u);if(d>aq){aq=d;aG=p;}
}const auto& x=aj[aG];aR+=x.ba;bj+=cs(yg,x.u);yg=x.u;i=x.to;
}Xb zy=zN;W.clear();int bw=n;for(int i=0;i!=end;){const af& bI=Xc[i];int aG=-1;C aq=-1e80;for(int p=bI.begin;p<bI.end;++p){C d=aj[p].Xa+cs(bw,aj[p].u);
if(d>aq&&aj[p].ba<=zy){aq=d;aG=p;
}
}auto& x=aj[aG];W.push_back(x.u);zy-=x.ba;bw=x.u;i=x.to;
}YY(W,aB-zy);if(YX){C ay=log(yQ)-1.+Q/yQ+bj
+br*(C(zN)-aB-bv*aR+(bv-1)*zN);xK=min(xK,ay);if(YW())return;if(aR<=zN&&(bv==1||aR==zN)&&
yQ!=max(1,Q+au.aj.bj)&&bU<4){yQ=max(1,Q+au.aj.bj);bv=lo=1;hi=0;yF=zn=-1;continue;
}
}if(aR>zN){lo=bv;ZD=bj;yF=aR;
}else{hi=bv;ZE=bj;zn=aR;if(bv==1||aR==zN)break;
}if(!hi)bv=lo*8;else if(yF<0)bv=max(1.,hi/4);else{bv=(ZD-ZE)*aB/(yF-zn);if(hi<=lo*1.000001||bv<=lo*(1.+1e-9)||bv>=hi*(1.-1e-9))break;
}
}bv=yG=zw;if(bv<=1||yy()>=aX||zN==0||yQ<=1)return;const C bL=log(yQ)-1.+Q/yQ-(aB-zN)*br;C cT=au.df()-bL;struct ZF{C cs;Xb ZG;int O;};
S first(aj.size(),-1);vector<ZF>Yv;Yv.reserve(65536);W.clear();int Yg=0;bool cO=false;
auto ZH=[&](auto&& go,int bI,int yf,Xb YZ,C cA)->void{if((++Yg&2047)==0&&(yy()>=aX||Yg>=350000)){cO=true;return;
}if(bI==end){if(cA>cT+1e-12){YY(W);cT=au.df()-bL;
}return;
}pair<C,int>zT[64];int count=0;for(int p=Xc[bI].begin;p<Xc[bI].end;++p){const ab& x=aj[p];if(x.ba>YZ)continue;C Xa=cs(yf,x.u)+x.Xa;
if(cA+Xa+(bv-1)*YZ*br<=cT+1e-12)continue;
if(count==64)break;
int j=count++;while(j&&zT[j-1].first<Xa){zT[j]=zT[j-1];--j;
}zT[j]={Xa,p};
}for(int k=0;k<count&&!cO;++k){int p=zT[k].second;const ab& x=aj[p];Xb XS=YZ-x.ba;C dd=cA+cs(yf,x.u)-x.ba*br;bool ZI=false;int*yB=&first[p],cE=0;
while(*yB>=0&&cE++<32){ZF& z=Yv[*yB];if(z.ZG>=XS&&z.cs>=dd){ZI=true;break;}if(z.ZG<=XS&&z.cs<=dd)*yB=z.O;else yB=&z.O;
}if(ZI)continue;Yv.push_back({dd,XS,first[p]});first[p]=int(Yv.size())-1;W.push_back(x.u);go(go,x.to,x.u,XS,dd);W.pop_back();
}
};ZH(ZH,0,n,zN,0.);
}void Qm(C aX){using ZJ=bitset<K>;if(bh&&n>16)return;int Y0=0;for(int k=0;k<n;++k){int dj=0;for(int u=0;u<n;++u)dj+=Lo[u]<=k&&Hi[u]>=k;
Y0=max(Y0,dj);
}if(Y0>32&&n>20){S bT=cover();if(count(bT.begin(),bT.end(),-1)>4)return;
}struct Y1{ZJ de;uint64_t Xi;};uint64_t ZK[K];uint64_t cD=913187;for(int u=0;u<n;++u){cD^=cD<<13;cD^=cD>>7;cD^=cD<<17;ZK[u]=cD;
}vector<Y1>bx(1),bi;vector<af>Xc(1,{0,Xh,0,0});vector<ab>aj;S Y2(65536,-1),cL(65536,-1);int ao=0;for(int k=0;k<n;++k){S yY;int zc=0;
for(int u=0;u<n;++u)if(Lo[u]<=k&&Hi[u]>=k){yY.push_back(u);if(Hi[u]==k)++zc;
}sort(yY.begin(),yY.end(),[](int a,int b){return Hi[a]<Hi[b];});bi.clear();int Qn=Xc.size();for(const auto& p:bx){
if((ao&255)==0&&(yy()>aX||aj.size()>680000||Xc.size()>240000))return;
Xc[ao].begin=int(aj.size());int zj=-1;for(int j=0;j<zc;++j)if(!p.de[yY[j]]){
if(zj>=0){zj=-2;break;}zj=yY[j];
}int Qo=0;if(zj!=-2)for(int u:yY){if(zj>=0&&Hi[u]>k)break;if(p.de[u]||(cf[u]&~p.de).any())continue;if(++Qo>30)return;ZJ Xw=p.de;Xw.set(u);
uint64_t Xi=p.Xi^ZK[u];int h=Xi&65535;while(cL[h]==k&&bi[Y2[h]].de!=Xw)h=(h+1)&65535;if(cL[h]!=k){if(bi.size()>=25000)return;cL[h]=k;
Y2[h]=int(bi.size());bi.push_back({Xw,Xi});Xc.push_back({Xc[ao].xI+zu[u].xI,Xh,0,0});
}aj.push_back({u,Qn+Y2[h],Xc[ao].xI*zu[u].zh,0});
}Xc[ao].end=int(aj.size());++ao;
}if(bi.empty())return;bx.swap(bi);
}if(yy()<aX&&bx.size()==1)xE(Xc,aj,aX,false,true);
}struct ae{int YL,Qp,Qq,end;
};struct ag{S J;short yd[K]{};struct Y1{int xI,zh;ad operator-(Y1 b)const{return{xI-b.xI,zh-b.zh};}
}cg[K]{};ag()=default;zB Xa;C yR=0;Xb zN;explicit ag(S bN):J(move(bN)),Xa(aZ(J)),zN(aB){ym(0,n);
}void ym(int l,int r){for(int k=l;k<r;++k){int u=J[k];yd[u]=k;cg[k+1]={cg[k].xI+int(zu[u].xI),cg[k].zh+int(zu[u].zh)};
}
}int at(int i)const{return i>=0&&i<n?J[i]:n;}bool ZL(ae m)const{if(bh)return true;auto[a,b,c,d]=m;if(b==c){if(b-a<=d-b){for(int i=a;i<b;i++){int u=J[i];
if(i+d-b>Hi[u])return false;
for(int v:cd[u])if(unsigned(yd[v]-b)<unsigned(d-b))return false;
}for(int i=b;i<d;i++)if(i-b+a<Lo[J[i]])return false;
}else{for(int i=b;i<d;i++){int u=J[i];if(i-b+a<Lo[u])return false;for(int v:ye[u])if(unsigned(yd[v]-a)<unsigned(b-a))return false;
}for(int i=a;i<b;i++)if(i+d-b>Hi[J[i]])return false;
}return true;
}for(int i=a;i<b;++i){int u=J[i];if(i+d-b>Hi[u])return false;for(int v:cd[u])if(yd[v]>=b&&yd[v]<d)return false;
}for(int i=c;i<d;++i){int u=J[i];if(i-(c-a)<Lo[u])return false;for(int v:ye[u])if(yd[v]>=b&&yd[v]<c)return false;
}int xB=(d-c)-(b-a);if(xB>0){for(int k=b;k<c;++k)if(k+xB>Hi[J[k]])return false;
}else if(xB<0){for(int k=b;k<c;++k)if(k+xB<Lo[J[k]])return false;
}return true;
}C X1(ae m,C yX,zB& da,bool Qr=false,C zb=0,C xG=0)const{auto[a,b,c,d]=m;if(a<0||d>n||a>=b||b>c||c>=d)return yX;
if(!bh&&(a+d-b>Hi[J[a]]||a<Lo[J[c]]))return yX;
Xb aQ=0;if(!be){aQ=bf(cg[b]-cg[a],cg[d]-cg[b]);if(b!=c)aQ+=bf(cg[c]-cg[b],cg[d]-cg[c]);
}Xb aw=Xa.aw+aQ;if(aw>zN)return yX;int bm=at(a-1),cS=at(d),x=J[a],y=J[b-1],u=J[c],v=J[d-1];Xb z=Xb(yb[bm][u])+yb[y][cS]-yb[bm][x]-yb[v][cS];
if(b==c)z+=yb[v][x]-yb[y][u];else{int f=J[b],l=J[c-1];z+=Xb(yb[v][f])+yb[l][x]-yb[y][f]-yb[l][u];
}ac aU{int((z+4096)>>13),int((z+4096)&8191)-4096};C zR=aQ*br+Xm*aU.ct;if(aw>aB||Xa.aw>aB)
zR+=yR*br*(max(0LL,aw-aB)-max(0LL,Xa.aw-aB));
int ao=Q+Xa.aj.bj;C bk=0;
if(aU.bj&&ao>0&&ao+aU.bj>0){C r=C(aU.bj)/ao;
if(zb){int exp=int(astra17compat::bit_cast<uint64_t>(zb)>>52)-1023;
if(r-zR<=xG*(.694*exp))return -1e50;
yX=xG*log(zb);}
if(r-zR<=yX)return zb?-1e50:yX;
bk=log1p(r);
}else{if(zb)yX=xG*log(zb);if(aU.bj)bk=aU.bj>0?250.:-250.;}
C zZ=bk-zR;if(zZ<=yX||(!Qr&&!ZL(m)))return zb?-1e50:yX;da={aw,Xa.aj+aU};return zZ;
}void zr(const ag& XE,ae m,zB da){auto[a,b,c,d]=m;J.resize(n);const int*y=XE.J.data();int*x=J.data();memcpy(x,y,a*sizeof(*x));memcpy(x+a,y+c,(d-c)*sizeof(*x));
if(c>b)memcpy(x+a+d-c,y+b,(c-b)*sizeof(*x));
memcpy(x+a+d-b,y+a,(b-a)*sizeof(*x));memcpy(x+d,y+d,(n-d)*sizeof(*x));memcpy(yd,XE.yd,n*sizeof(*yd));
if(be){for(int k=a;k<d;k++)yd[x[k]]=k;}else{memcpy(cg,XE.cg,(a+1)*sizeof(*cg));memcpy(cg+d+1,XE.cg+d+1,(n-d)*sizeof(*cg));ym(a,d);}Xa=da;zN=XE.zN;yR=XE.yR;if(Xa.Yf(au)||Xa.aw<aE.aw)bs(J);
}void X2(ae m,zB da){auto[a,b,c,d]=m;auto begin=J.begin();if(b==c){int Xy[K],*x=J.data()+a;int l=b-a,h=d-b;if(l<=h){
memcpy(Xy,x,l*sizeof(int));memmove(x,x+l,h*sizeof(int));memcpy(x+h,Xy,l*sizeof(int));
}else{memcpy(Xy,x+l,h*sizeof(int));memmove(x+h,x,l*sizeof(int));memcpy(x,Xy,h*sizeof(int));
}
}else if(b-a==d-c)swap_ranges(begin+a,begin+b,begin+c);else{rotate(begin+a,begin+c,begin+d);rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}ym(a,d);Xa=da;if(Xa.Yf(au)||Xa.aw<aE.aw)bs(J);
}void aT(C aX,int Qs){zN=max(aB,Xa.aw);yR=Xa.aw>aB?1e9:0;S zD(n);iota(zD.begin(),zD.end(),0);const int yA[]={1,2,3,1,4,6,8,2};
for(int bU=0;bU<Qs&&yy()<aX;++bU){int zz=yA[bU%8];for(int k=n-1;k>0;--k)swap(zD[k],zD[yu(k+1)]);for(int i:zD){int end=i+zz;if(end>n)continue;
if((i&15)==0&&yy()>=aX)return;
C yX=1e-13;zB da;ae aq{};auto zW=[&](ae m){zB dd;C d=X1(m,yX,dd);if(d>yX){yX=d;aq=m;da=dd;
}
};int lo=Lo[J[i]],hi=Hi[J[end-1]]-zz+1;for(int j=i-1;j>=lo;--j){if(Hi[J[j]]<j+zz)break;zW({j,i,i,end});
}for(int j=i+1;j<=hi;++j){if(Lo[J[j+zz-1]]>j-1)break;zW({i,end,end,j+zz});
}if(zz<=3){for(int j=end+1;j<=hi;++j)
if(Lo[J[j]]<=i)zW({i,end,j,j+zz});
}if(aq.end){X2(aq,da);zN=max(aB,Xa.aw);
}
}
}
}
};S bP[K],XB[K];static float XJ[K][K];ad ZM[K];void yj(){int cH=0;for(int i=0;i<n;i++)cH+=Hi[i]-Lo[i];pr=cH>=70*n&&n>50&&yy()<1.14;if(pr&&!be&&aB>=aE.aw&&aB-aE.aw<=aB/82)
Xr=clamp(.047*aB/(aB-aE.aw+.001*aB),1.,32.);
C yQ=max(1.,Q+88000.*(n-1));if(au.aw<=aB)yQ=max(yQ*.8,C(Q+au.aj.bj));S s=cY;
sort(s.begin(),s.end(),[](int i,int j){return bf(zu[i],zu[j])>0;});int Xu[K];ad XN[K];for(int i=0;i<n;i++){Xu[s[i]]=i;ZM[s[i]]=XN[i];XN[i+1]=XN[i]+zu[s[i]];}
static float yV[K][K];for(int i=0;i<n;i++)for(int j=0;j<n;j++){C z=Xm*zF[i][j].ct-zF[i][j].bj/yQ;if(!be){
ad p=zu[i]+zu[j];int a=min(Xu[i],Xu[j]),b=max(Xu[i],Xu[j]);int l=a+1,h=b;while(l<h){int k=(l+h)/2;if(bf(zu[s[k]],p)>0)l=k+1;else h=k;
}Xb d=bf(zu[s[a]],XN[l]-XN[a+1])+bf(XN[b]-XN[l],zu[s[b]]);if(Xu[i]>Xu[j])d+=bf(zu[j],zu[i]);XJ[i][j]=d*br*.98*Xr;z+=XJ[i][j];
}yV[i][j]=z;
}if(pr){auctions([&](int i,int j){return cf[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(cP[i]&cf[j]).any()?0.:-C(yV[i][j]);},be?.425:.64,15,yy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)yV[i][j]+=.82*(yN[0][i]+yN[1][j]);
}for(int u=0;u<n;++u)for(bool zI:{false,true}){vector<pair<C,int>>cm;for(int v=0;v<n;++v)if(u!=v){int i=zI?v:u,j=zI?u:v;
if(cf[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(cP[i]&cf[j]).any())continue;
cm.emplace_back(yV[i][j],v);
}int count=min(be?23:18,int(cm.size()));partial_sort(cm.begin(),cm.begin()+count,cm.end());auto& Xz=zI?XB[u]:bP[u];Xz.clear();
for(int k=0;k<count;k++)Xz.push_back(cm[k].second);
}
}ae propose(const ag& W){int i=yu(n),j=0;unsigned bt=yu(16);if(bt<8){int u=W.J[i];bool ys=bt&1;const auto& Yw=ys?XB[u]:bP[u];if(Yw.empty())return{};
int Xo=min(yu(Yw.size()),yu(Yw.size()));j=W.yd[Yw[Xo]];if(ys)swap(i,j);if(j==i+1)return{};int zz=1;if(bt>=2)zz+=yu(bt>=6?min(33,n):7);if(yu(2)){
if(j>i)return{i+1,j,j,min(n,j+zz)};
return{j,min(i,j+zz),min(i,j+zz),i+1};
}if(j>i)return{max(0,i+1-zz),i+1,i+1,j};int cI=max(j+1,i+1-zz);return{j,cI,cI,i+1};
}if(bt>=13)j=yu(n);else{int ck=min(n,bt<11?13:49);j=i+yu(2*ck+1)-ck;if(j<0||j>=n)return{};
}if(i==j)return{};if(i>j)swap(i,j);int cH=j+1-i;if(bt==8||bt==11||bt==13)return{i,i+1,j,j+1};if(bt==9||bt==12||bt==14){int zy=1+yu(min(cH/2,8));
int yt=yu(2)?zy:1+yu(min(cH-zy,8));return{i,i+zy,j+1-yt,j+1};
}int zz=1+yu(min(cH-1,12));int k=yu(2)?i+zz:j+1-zz;return{i,k,k,j+1};
}void heatMove(ag& r,C cU){int i=yu(n);int zz=1;if(yu(3))zz+=yu(min(n-i,yu(3)?4:14));int e=i+zz;const S& J=r.J;int lo=0,hi=n-zz;for(int j=i;j<e;++j){int u=J[j];
lo=max(lo,Lo[u]-(j-i));hi=min(hi,Hi[u]-(j-i));for(int p:ye[u])if(r.yd[p]<i)lo=max(lo,r.yd[p]+1);for(int s:cd[u])if(r.yd[s]>=e)hi=min(hi,r.yd[s]-zz);
}if(lo==i&&hi==i)return;const int x=J[i],y=J[e-1];const C Qt=1./max(1,Q+r.Xa.aj.bj);auto aW=[&](int a,int b){int e=yb[a][b];return(e>>13)*Qt-(e&8191)*Xm;
};auto insert=[&](int a,int b){return aW(a,x)+aW(y,b)-aW(a,b);
};ad XH=r.cg[e]-r.cg[i];C cC[K];Xb xF=r.zN-r.Xa.aw;cC[i]=insert(r.at(i-1),r.at(e));C aq=cC[i];for(int j=i-1;j>=lo;--j){int u=J[j];
if(Hi[u]<j+zz){lo=j+1;break;}Xb aJ=bf(r.cg[i]-r.cg[j],XH);cC[j]=aJ<=xF?insert(r.at(j-1),u)-aJ*br:-1e80;aq=max(aq,cC[j]);
}for(int j=i+1;j<=hi;++j){int u=J[j+zz-1];if(Lo[u]>j-1){hi=j-1;break;}Xb aJ=bf(XH,r.cg[j+zz]-r.cg[e]);cC[j]=aJ<=xF?insert(u,r.at(j+zz))-aJ*br:-1e80;
aq=max(aq,cC[j]);
}if(lo==hi)return;C Xg=0;for(int j=lo;j<=hi;++j){if(cC[j]+9*cU>aq)Xg+=exp((cC[j]-aq)/cU);cC[j]=Xg;
}int j=lower_bound(cC+lo,cC+hi+1,cu()*Xg)-cC;if(j==i||j>hi)return;ae m=j<i?ae{j,i,i,e}:ae{i,e,e,j+zz};zB da;if(r.X1(m,-1e50,da,true)>-1e50)r.X2(m,da);
}void aI(S a,S b,bool am,C aX){if(a==b||yy()>=aX)return;if(am){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}int ia[K],ib[K];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}struct Qu{int x,y;};vector<Qu>bx(1,{0,0}),O;vector<af>Xc;vector<ab>aj;Xc.reserve(12*n);aj.reserve(20*n);
Xc.push_back({0,Xh,0,0});int zp[K]={},at=0;for(int k=0;k<n;++k){if((k&15)==0&&yy()>=aX)return;int bL=Xc.size();O.clear();for(auto ZN:bx){
int x=ZN.x,y=ZN.y;Xc[at].begin=int(aj.size());auto X3=[&](int u){int yd=am?n-1-k:k;if(yd<Lo[u]||yd>Hi[u])return;int i=x,j=y;
while(i<n&&(a[i]==u||ib[a[i]]<y))++i;
while(j<n&&(b[j]==u||ia[b[j]]<x))++j;
ad cN=zu[u];if(am)swap(cN.xI,cN.zh);if(zp[i]<bL){zp[i]=int(Xc.size());
Xc.push_back({Xc[at].xI+cN.xI,Xh,0,0});O.push_back({i,j});
}aj.push_back({u,zp[i],Xc[at].xI*cN.zh,0});
};X3(a[x]);if(a[x]!=b[y])X3(b[y]);Xc[at++].end=int(aj.size());
}if(O.empty())return;bx.swap(O);
}xE(Xc,aj,aX,am);
}void bridge(ag& r,C cU){int k=yu(n),u=r.J[k];bool am=yu(2);const auto& Yx=am?XB[u]:bP[u];if(Yx.empty())return;
int v=Yx[min(yu(Yx.size()),yu(Yx.size()))],j=r.yd[v];if(am)swap(k,j);if(j==k+1)return;ae aq{};zB cb;C bA=cU*log(cu());auto bK=[&](ae m){zB xL;
C d=r.X1(m,bA,xL);if(d>bA){bA=d;aq=m;cb=xL;}
};if(k<j){int i=k+1;int ZO=min(j-i,Hi[r.J[i]]-i);if(Lo[r.J[j]]<=i&&ZO>=1){int a=min(8,j-i),b=min({8,n-j,ZO});for(int s=1;s<=b;++s){
if(Lo[r.J[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){if(j+s-t>Hi[r.J[i]])continue;bK({i,i+t,j,j+s});
}
}
}for(int h=1;h<=min(11,i);++h)bK({i-h,i,i,j});
}else{for(int h=1;h<=min(14,(k-j+2)/2);++h){bK({j,j+h,j+h,k+1});if(k+1-j!=2*h)bK({j,k+1-h,k+1-h,k+1});
}
}if(aq.end)r.X2(aq,cb);
}void anneal(ag& cx,C aX,int ca){C begin=yy();if(aX<=begin)return;bool cX=!be&&aE.aw>=aB-aB/200;C bn=(ca%3==0?.15:ca%3==1?.075:.24)/n;if(be&&bh)bn*=.48;
if(!be&&bh&&!ca)bn=.094/n;
if(!cX&&!be&&ca)bn=(ca%3==1?.054:ca%3==2?.082:.117)/n;
C ZP=.15;S zS=cx.J;cx.zN=cX&&ca%3!=0?aB+aB/500:aB;for(;;){
C t=(yy()-begin)/(aX-begin);if(t>=1.)break;C cU=bn*exp((cX||be?-4.35:ca?-1.55:-2.15)*t);if(t>ZP&&!bh&&!cX){S au=zE;aI(au,cx.J,ca&1,min(aX,yy()+.006));
aI(zS,cx.J,!(ca&1),min(aX,yy()+.006));zS=cx.J;ZP+=.16;
}cx.yR=5+200*t*t*t;if(t>.83&&cx.Xa.aw>aB)cx=ag(zE);if(t>.83)cx.zN=aB;if(!cX&&!be){for(int k=0;k<100;++k)bridge(cx,cU*.87);int yJ=bh?10:52;
for(int k=0;k<yJ;++k)heatMove(cx,cU*.92);
}for(int cN=0,cZ=cX||be?1024:448;cN<cZ;++cN){ae move=propose(cx);if(!move.end)continue;zB da;if(cx.X1(move,-1e50,da,false,cu(),cU)>-1e50)cx.X2(move,da);
}
}
}S zl(S Xx,int ck,int dj,bool cr,C zh,
C av,C aX,bool optimize=false,C yE=0){using aa=uint64_t;if(yy()>=aX||int(Xx.size())!=n)return{};if(cr)reverse(Xx.begin(),Xx.end());int Xu[K],Xf[K],zc[K];
for(int i=0;i<n;++i){int u=Xx[i];Xu[u]=i;Xf[u]=max(i-ck,cr?n-1-Hi[u]:Lo[u]);zc[u]=min(i+ck,cr?n-1-Lo[u]:Hi[u]);
}C yQ=max(1,Q+au.aj.bj);auto ZQ=[&](int u,int v){const ac& e=cr?zF[v][u]:zF[u][v];return n*(e.bj/yQ-Xm*e.ct);
};C mp[K],sl[K];ad Xv;
if(yE){for(int i=0;i<n;++i)Xv=Xv+zu[i];
for(int i=0;i<n;++i){sl[i]=(cr?-br:br)*bf(zu[i],Xv);
mp[i]=clamp(.5*(Xf[i]+zc[i])-1350*sl[i],C(Xf[i]),C(zc[i]));
mp[i]+=0.42*(Xu[i]-mp[i]);
}}
auto Xs=[&](int u,int v){if(!yE||u==n||v==n)return 0.;
C t=clamp((mp[u]+mp[v]-1)*.5,C(max(Xf[u],Xf[v]-1)),C(min(zc[u],zc[v]-1)));
C a=t-mp[u],b=t+1-mp[v];
return 0.00052*(a*a+b*b)+0.32*(sl[u]*a+sl[v]*b);
};C Xt[K]={},X4[K]={};for(int cN=0;cN<4&&av>0;++cN){for(int a=0;a<=n;++a){C first=-1e10,second=-1e10;int zy=a==n?0:max(0,Xu[a]-2*ck-1);
int yt=a==n?n:min(n,Xu[a]+2*ck+2);for(int j=zy;j<=yt;++j){int b=j==yt?n:Xx[j];if(a==b)continue;int u=(cN&1)?b:a,v=(cN&1)?a:b;if(u==n){if(Xf[v])continue;}
else if(v==n){if(zc[u]<n-1)continue;}else if(Xf[u]+1>zc[v]||zc[u]+1<Xf[v]||
(cr?cf[v][u]:cf[u][v]))continue;
C z=ZQ(u,v)-Xs(u,v)-((cN&1)?Xt[u]:X4[v]);if(z>first){second=first;first=z;}else if(z>second)second=z;
}if(first>-1e9)(cN&1?X4[a]:Xt[a])=second<-1e9?first:(first+second)*.5;
}
}vector<C>cn((n+1)*(n+1));for(int u=0;u<=n;++u)for(int v=0;v<=n;++v)
cn[u*(n+1)+v]=ZQ(u,v)-av*(Xt[u]+X4[v]);
struct Qv{int u,ci;};struct XD{C cA;int u,ci;};struct Yy{aa bE;XD aq,bO;C bF=0;};vector<Qv>zo;
zo.reserve(2*dj*n);vector<Yy>yW,O;const XD empty{-1e80,n,-1};yW.push_back({(aa(1)<<ck)-1,{0,n,-1},empty});int size=1;while(size<dj*(4*ck+8))size*=2;
S Yz(size,-1),cL(size,-1);vector<aa>YA(size);O.reserve(dj*(ck+2));vector<af>Xc;vector<ab>aj;struct Qw{int Yj,u,aF;};vector<Qw>Xz;
S yz;int zK=0;if(optimize){Xc.reserve(n*dj+1);Xc.push_back({0,Xh,0,0});aj.reserve(min(650000,n*dj*4));Xz.reserve(dj*(ck+2));yz.resize(dj*(ck+2)+1);
}const C Yl=(cr?-1.:1.)*n*zh*br;for(int k=0;k<n;++k){if((k&3)==0&&yy()>=aX)return{};int zy=k-ck,yt=min(n-1,k+ck);aa bH[64]={},aO[64]={},ZR=0,ZS=0;
aa YX=(aa(1)<<(yt-zy+1))-1;for(int j=max(zy,0);j<=yt;++j){int u=Xx[j],p=j-zy;if(Xf[u]<=k+1)ZS|=aa(1)<<p;if(Xf[u]<=k)ZR|=aa(1)<<p;aO[max(0,zc[u]-k)]|=aa(1)<<p;
for(int a:(cr?cd[u]:ye[u]))
if(Xu[a]>=zy)bH[p]|=aa(1)<<(Xu[a]-zy);
}int ZT[64],ZU=0;for(int d=0;d<ck;d++){if(aO[d])ZT[ZU++]=d;if(d)aO[d]|=aO[d-1];
}O.clear();Xz.clear();pair<C,int>Xn[64][67];if(yE)for(int i=max(0,zy);i<=yt;i++){int u=Xx[i],m=0;auto a=Xn[i-zy];a[m++]={-.48,63};a[m++]={-.48,63};C XO=-1.;
for(int j=max(max(0,zy),i-2*ck-1);j<=min(n,i+2*ck+1);j++){int v=j==n?n:Xx[j];if(v==n?zc[u]<n-1:u==v||Xf[u]+1>zc[v]||zc[u]+1<Xf[v]||
(cr?cf[v][u]:cf[u][v]))continue;
C q=cn[u*(n+1)+v]-Xs(u,v);if(j>yt)XO=max(XO,q);else a[m++]={q,j-zy};
}a[m++]={XO,63};sort(a,a+m,greater<>());
}for(const Yy& g:yW){aa yq=YX&~g.bE;C local=-1e60;aa ah=yq&ZR;if(!(g.bE&1))ah&=1;for(int ev=0;ev<ZU&&ah;++ev){int d=ZT[ev];aa yc=yq&aO[d];
if(__builtin_popcountll(yc)>=d+1){ah&=yc;break;}
}if(!ah)continue;C bY[64]={},XL=0;if(yE){aa Qx=yq&ZS;C Y3[64]={};for(aa x=yq;x;x&=x-1){int i=astra17compat::countr_zero(x);auto t=Xn[i];while(g.bE>>t->second&1)++t;auto[Xa,j]=*t++;XL+=Xa;
auto b=t-1;if(j!=63){while(g.bE>>t->second&1)++t;
C XK=Xa-t->first;C ZV=0.49*min(XK,Y3[j]);XL-=ZV;
bY[j]+=XK-ZV;Y3[j]=max(Y3[j],XK);}if((ah>>i&1)&&k<n-1){aa XS=yq^(aa(1)<<i);while(b->second!=63){int h=b->second;
if((Qx>>h&1)&&!(bH[h]&XS))break;
++b;
}bY[i]+=0.57*(Xa-b->first);
}
}}const C*a=&cn[g.aq.u*(n+1)];const C*b=&cn[g.bO.u*(n+1)];ad X5;while(ah){int p=__builtin_ctzll(yq);int u=Xx[zy+p];aa YB=aa(1)<<p;yq^=YB;if(ah&YB){ah^=YB;
if(!(bH[p]&~g.bE)){C s=g.aq.cA+a[u],t=g.bO.cA+b[u];C Xa=max(s,t)-Yl*bf(X5,zu[u])-(yE?0.004*(Xu[u]-k):0.);if(k==n-1)Xa+=cn[u*(n+1)+n];XD end{Xa,u,s>=t?g.aq.ci:g.bO.ci};
aa aF=(g.bE|YB)>>1;C merit=Xa+yE*(XL-bY[p]);
if(yE&&aF!=(aa(1)<<ck)-1){if(merit<local-0.14){X5=X5+zu[u];continue;}local=max(local,merit);}
int h=int((aF*11995408973635179863ULL)>>(64-__builtin_ctz(size)));while(cL[h]==k&&YA[h]!=aF)h=(h+1)&(size-1);if(cL[h]!=k){cL[h]=k;YA[h]=aF;
Yz[h]=int(O.size());O.push_back({aF,end,empty,merit});
}else{auto& e=O[Yz[h]];e.bF=max(e.bF,merit);if(end.cA>e.aq.cA)swap(end,e.aq);
if(yE&&k+1<n&&aF==(aa(1)<<ck)-1){
int r=Xx[k+1];
auto join=[&](XD t){return t.cA+cn[t.u*(n+1)+r];};
if(join(end)>join(e.bO))e.bO=end;
}else if(end.cA>e.bO.cA)e.bO=end;
}if(optimize)Xz.push_back({zK+int(&g-yW.data()),u,Yz[h]});
}
}X5=X5+zu[u];
}
}if(O.empty())return{};int Qy=O.size();if(int(O.size())>dj){nth_element(O.begin(),O.begin()+dj,O.end(),
[](const Yy& a,const Yy& b){return a.bF>b.bF;});if(optimize||yE){aa yo=(aa(1)<<ck)-1;int X6=int((yo*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while(cL[X6]==k&&YA[X6]!=yo)X6=(X6+1)&(size-1);
if(cL[X6]==k)for(int i=dj;i<int(O.size());++i)if(O[i].bE==yo){swap(O[i],O[dj-1]);break;
}
}O.resize(dj);
}if(optimize){int bL=Xc.size();Xc.resize(bL+O.size(),{0,Xh,0,0});fill_n(yz.begin(),Qy,-1);for(int i=0;i<int(O.size());++i){aa Xi=O[i].bE;
int h=int((Xi*11995408973635179863ULL)>>(64-__builtin_ctz(size)));while(cL[h]==k&&YA[h]!=Xi)h=(h+1)&(size-1);if(cL[h]!=k)return{};yz[Yz[h]]=bL+i;
}int it=0;for(int j=zK;j<bL;++j){af& bI=Xc[j];bI.begin=aj.size();for(;it<int(Xz.size())&&Xz[it].Yj==j;++it){const auto& x=Xz[it];int to=yz[x.aF];
if(to<0)continue;
int u=x.u;ad cN=zu[u];if(cr)swap(cN.xI,cN.zh);Xc[to].xI=bI.xI+cN.xI;aj.push_back({u,to,bI.xI*cN.zh,0});
}bI.end=aj.size();
}zK=bL;if(aj.size()>850000)return{};
}for(auto& g:O){auto ZW=[&](XD& e){zo.push_back({e.u,e.ci});e.ci=int(zo.size())-1;
};ZW(g.aq);if(g.bO.cA>-1e75)ZW(g.bO);
}yW.swap(O);
}S W;for(int i=yW[0].aq.ci;i>=0;i=zo[i].ci)W.push_back(zo[i].u);if(!cr)reverse(W.begin(),W.end());bs(W);if(optimize&&yy()<aX)xE(Xc,aj,aX,cr);return W;
}void zJ(S ao,int w,C aX){if(yy()>=aX||ao.empty())return;vector<af>Xc;vector<ab>aj;Xc.reserve(65536);aj.reserve(230000);Xc.push_back({0,Xh,0,0});
S Y4(1,(1<<w)-1),O;S Y5(1<<(2*w),-1);int di[K],yP[K];for(int k=0;k<n;++k)di[ao[k]]=k;int Qz=0;for(int k=0;k<n;++k){
if((k&7)==0&&yy()>=aX)return;
int zy=k-w,yt=min(k+w,n-1);for(int j=max(0,zy);j<=yt;++j){int u=ao[j];int bE=0;for(int p:ye[u])if(di[p]>=zy)bE|=1<<(di[p]-zy);
yP[j-zy]=bE;
}int QA=Xc.size();O.clear();unsigned ah=0;for(int i=max(0,zy);i<=yt;++i){int u=ao[i];if(Lo[u]<=k&&k<=Hi[u])ah|=1u<<(i-zy);
}for(int bE:Y4){int id=Qz++;Xc[id].begin=aj.size();Xb xI=Xc[id].xI;unsigned bM=(bE&1)?ah&~bE:ah&1;for(;bM;bM&=bM-1){int j=__builtin_ctz(bM);
if(yP[j]&~bE)continue;
int u=ao[zy+j],aF=(bE|(1<<j))>>1;if(w>5&&__builtin_popcount(unsigned(aF)>>w)>(w==7?2:1))continue;if(Y5[aF]<QA){Y5[aF]=Xc.size();
Xc.push_back({xI+zu[u].xI,Xh,0,0});O.push_back(aF);
}aj.push_back({u,Y5[aF],xI*zu[u].zh,0});
}Xc[id].end=aj.size();
}Y4.swap(O);if(aj.size()>800000||Y4.empty())return;
}xE(Xc,aj,aX);
}void remix(const S& W,C aX,int yv){S bB[2];int QB=1+yu(6),cG=0;for(int u:W){if(!yu(QB))cG^=1;bB[cG].push_back(u);
}zt(bB[0],bB[1],aX,yv);
}void rescue(C aX){for(int k=0;k<90&&yy()<aX&&au.aw>aB;++k){bool back=k%2,XG;auto& Xc=back?ye:cd;for(int u:cY){auto& aj=Xc[u];
for(int i=int(aj.size())-1;i>0;--i)swap(aj[i],aj[yu(i+1)]);
}S W=zY(cover(back),back,XG);bs(W);if(au.aw>aB)bs(cz(W,back,0));
}for(int it=0;au.aw>aB&&yy()<aX;++it){if(!al.empty()){ag X7(al);X7.aT(min(aX,yy()+.08),12);if(au.aw>aB)zJ(al,4,aX);if(au.aw>aB&&yy()<aX)
zl(al,14+it%3*5,160,it%2,1e11,0.,min(aX,yy()+.25),true);
if(au.aw<=aB)return;
for(int t=0;t<4&&yy()<aX;++t)remix(al,aX,0);
}if(au.aw<=aB)return;S bT(n,-1);bool back=it%2,XG;for(int u:cY){auto& bM=back?cd[u]:ye[u];if(!bM.empty())bT[u]=bM[yu(bM.size())];
}S W=zY(bT,back,XG);bs(W);for(int Y6=0;Y6<2;++Y6){S da=cz(W,Y6,0);bs(da);if(au.aw<=aB)return;if(!da.empty()&&yy()<aX){ag QC(da);
QC.aT(min(aX,yy()+.04),8);
}
}
}
}S bundles(const S& yo,C QD,bool QE){struct QF{S W;int Xf,zc;C aD;bitset<K>in,yf,O;
};vector<QF>ax(n);int bQ[K],yC[K];for(int k=0;k<n;++k){int u=yo[k];bQ[u]=u;yC[u]=k;auto& b=ax[u];b.W={u};b.Xf=Lo[u];b.zc=Hi[u];
b.yf=cf[u];b.O=cP[u];b.in.set(u);b.aD=k;
}auto yh=[&](int u,int v){return n*(zF[u][v].bj/max(1.,Q+88000.*(n-1))-zF[u][v].ct*Xm);
};vector<tuple<C,int,int>>YC;for(int u=0;u<n;++u){const auto& XC=bP[u];for(int v:XC){const auto& in=XB[v];if(in.empty())continue;C cA=yh(u,v);
C Xt=XC[0]==v&&XC.size()>1?yh(u,XC[1]):yh(u,XC[0]);C X4=in[0]==u&&in.size()>1?yh(in[1],v):yh(in[0],v);C aU=cA-.5*(Xt+X4);C dh=aU+.27*cA+QD*(cu()-.5);
dh-=.12*abs(yC[u]-yC[v])/n;if(dh>.034)YC.emplace_back(-dh,u,v);
}
}sort(YC.begin(),YC.end());for(auto[Yi,u,v]:YC){int a=bQ[u],b=bQ[v];if(a==b)continue;auto& x=ax[a];auto& y=ax[b];int zz=x.W.size(),sz=zz+y.W.size();
if(sz>30||x.W.back()!=u||y.W.front()!=v||(x.yf&y.in).any())continue;
auto Xv=x.in|y.in;auto ye=(x.yf|y.yf)&~Xv;auto cd=(x.O|y.O)&~Xv;if((ye&cd).any())continue;
int lo=max({x.Xf,y.Xf-zz,int(ye.count())});int hi=min({x.zc,y.zc-zz,n-sz-int(cd.count())});if(lo>hi)continue;for(int z:y.W)bQ[z]=a;
x.W.insert(x.W.end(),y.W.begin(),y.W.end());x.Xf=lo;x.zc=hi;x.in=Xv;x.yf=ye;x.O=cd;x.aD+=y.aD;y.W.clear();
}vector<pair<C,int>>YD;for(int a=0;a<n;++a){auto& b=ax[a];if(b.W.empty())continue;C k=b.aD/b.W.size();C Ye=.75*k+.25*(b.Xf+b.zc+b.W.size()-1)*.5;
YD.emplace_back(Ye,a);
}sort(YD.begin(),YD.end());S XV;for(auto[t,a]:YD){auto& W=ax[a].W;XV.insert(XV.end(),W.begin(),W.end());
}return cz(XV,QE,0);
}void chase(C cO,C bn){if(n<6||yy()>=cO)return;C begin=yy();int db=0;struct QG{float c;int yH;float zm;};static QG zq[K][K];static int cL=0;
const C tx[]={(be?500.0:380.0),0.8,(be?0.4:0.42),(be?0.16:0.8),(be?0.026:0.16),(be?0.08:0.012),(be?0.06:0.03),(be?0.0:0.01),(be?0.52:0.52),0.64,-0.03,0.68};C YE=1./max(1,Q+au.aj.bj);C XC[K]={},in[K]={};auto w=[&](int u,int v){ac z=zF[u][v];return z.bj*YE-z.ct*Xm;
};for(int i=0;i<n;i++){if(!bP[i].empty())XC[i]=w(i,bP[i][0]);if(!XB[i].empty())in[i]=w(XB[i][0],i);
}if(pr)for(int i=0;i<n;i++){XC[i]=.095*XC[i]+1.81*yN[0][i];in[i]=.095*in[i]+1.81*yN[1][i];
}auto bD=[&](int u,int v){return C(zq[u][v].zm);};int cH=0;for(int i=0;i<n;i++)cH+=Hi[i]-Lo[i];bool ZX=cH<n*100&&(!be||cH<60*n);
int yl=0;for(int i=0;i<n;i++)yl+=ye[i].empty();bool yw=!be&&!bh&&yl*7>=n;C yQ=(Xr>1?0.126:bn)/n;int cE[K]={},Y7=0;S yW=zE;C yf=au.df();
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){C t=w(i,j);zq[i][j]={float(t),0,float(i==n||j==n?0.:.5*(XC[i]+in[j])-t+(bh?0.6*XJ[i][j]:Xr>1?0.47*min(.6/n,double(XJ[i][j])):0.))};
}static float yO[K][K];vector<pair<int,int>>xJ;auto cZ=[&](const S& a){C p=0;for(int j=1;j<n;j++)p+=yO[a[j-1]][a[j]];return p;
};auto ZY=[&](){for(auto[u,v]:xJ){yO[u][v]=0;zq[u][v].c=w(u,v);}xJ.clear();
};auto QH=[&](int k){int u=yW[k-1],v=yW[k];if(!yO[u][v])xJ.push_back({u,v});yO[u][v]+=(be?.068:bh?.045:.064)/n;zq[u][v].c=w(u,v)-yO[u][v];
};C QI=(be?.044:bh?.027:.039)/n,X8[4]={1,1,1,1};int ZZ=be?1140:bh?525:340,QJ=be?11:bh?8:21;int cK=0,ai=6;ag cv(zE),r;C bR=0;while(yy()<cO){C XT=0;Xb Y8=aB;if(Xr>1){yf=cv.Xa.df()-bR;
C t=(yy()-begin)/(cO-begin);
XT=(Xr-1)*br*clamp(6.2*(1-t)-.54,0.,1.)*clamp(.65-1500*(aB-cv.Xa.aw)*br,.28,.65);
}if((be||bh)&&db%int(tx[0])==int(tx[0])-1){
C f[2][K]={};int l[K],h[K];for(int i=0;i<n;i++){
l[i]=Lo[i];h[i]=Hi[i];
for(int j:ye[i])l[i]=max(l[i],cv.yd[j]+1);
for(int j:cd[i])h[i]=min(h[i],cv.yd[j]-1);
}
for(int i=0;i<n;i++)for(int rev=0;rev<2;rev++){
auto& v=rev?XB[i]:bP[i];pair<C,int> Xy[K];int Xe=0;
for(int j:v){int x=rev?j:i,y=rev?i:j,a=cv.yd[x]+1,b=cv.yd[y];
C val=tx[1]*(rev?yN[0][j]:yN[1][j])-zq[x][y].c;
val-=tx[2]*bD(rev?x:cv.at(b-1),rev?cv.at(a):y);
if(be){
int XF=max({0,l[x]+1-b,b-h[x]-1}),g2=max({0,l[y]-a,a-h[y]});
val+=(tx[3]*(XF&&g2)+tx[4]*(XF>0||g2>0)+tx[5]*abs(a-b)/n)/n;
}else{
ad t=cv.cg[b]-cv.cg[a];
val+=tx[3]*XJ[x][y]+br*(tx[4]*min(bf(t,zu[y]),bf(zu[x],t))+tx[5]*max(bf(t,zu[y]),bf(zu[x],t)));
}
val+=(tx[6]*(cu()-.5)+tx[7]*(a==b))/n;
Xy[Xe++]={val,j};
}sort(Xy,Xy+Xe);for(int k=0;k<Xe;k++)v[k]=Xy[k].second;
if(Xe>=3){
f[rev][i]=min(.17/n,max(-.17/n,
-((1-tx[9])*Xy[0].first+tx[9]*.5*(Xy[1].first+Xy[2].first))-(rev?yN[1][i]:yN[0][i])-tx[10]/n));
}
}
for(int i=0;i<n;i++)for(int j=0;j<n;j++)
zq[i][j].zm=.5*(XC[i]+in[j])-w(i,j)+(bh?tx[11]*XJ[i][j]:0.)+tx[8]*(f[0][i]+f[1][j]);
}
C bS=bR,yM=0;S az;C bC=-1e90;C as=au.df();++db;++cL;int op=0;C QK=cu()*accumulate(X8,X8+4,0.);while(op<3&&(QK-=X8[op])>0)op++;int aS=4+yu(ai);
C Z0=db%5==0?.25:db%5==1?.76:.56;C Z1=(db%3==0?.28:.43)/n;bool aH=yu(2);C xG=yQ*(.3+cu())*(1.25-.82*(yy()-begin)/(cO-begin));bool Yh=db%6==0;
auto XK=[&](int k){if(k<0||k>=n)return 0.;int u=cv.J[k];return br*bf(ZM[u]-ad{cv.cg[k].xI,cv.cg[k].zh},zu[u]);};
auto Y9=[&](int k){int u=cv.at(k-1),v=cv.at(k);return bD(u,v)+(bh?0.27*(XK(k-1)+XK(k))-0.35*XJ[u][v]:Xr>1?0.19*Xr*(XK(k-1)+XK(k))-0.27*XJ[u][v]:0.);};
if(Xr>1?cu()<0.66:(bh||be)&&yu(10)<(bh?6:2))op=1;
int Xl=yu(n+1);if(op==0&&Xl){auto& Xz=bP[cv.at(Xl-1)];if(!Xz.empty())Xl=cv.yd[Xz[yu(min(7,int(Xz.size())))]];
}if(op==3){int l=min(n-1,aS);Xl=yu(n+1-l);if(yu(2))Xl+=l;
}for(int z=op==1?(bh?4+yu(28):2+yu((Xr>1?26:14))):0;z>0;--z){int k=1+yu(n-1);if(Y9(k)>Y9(Xl))Xl=k;
}bool Z2=Xr>1||((yw||!ZX)&&yu(be?24:10));if(Z2){struct Yn{ag r;int yc;C yR;
};struct QL{ae m;zB v;int O,QM,u,vv;C cA,Xs;
};static Yn Z3[2][9];Yn*bx=Z3[0],*yi=Z3[1];int zC=1;bx[0].yc=Xl;bx[0].yR=bR;C zv=(bh?0.89:be?.88:.82)+.17*cu();int zL=bh&&!be?5+yu(5):be?2+yu(3):3+yu(5);for(int z=0;z<min(aS,bh||be?21:17)&&yy()<cO;z++){
QL Xd[10];int Xe=0;C yX=yf-(be?.30:.24)/n;C zO=au.df();for(int j=0;j<zC;j++){auto& bI=bx[j];auto& p=z?bI.r:cv;int k=bI.yc;zq[p.at(k-1)][p.at(k)].yH=cL;
C ao=p.Xa.df()-bI.yR;auto zf=[&](auto X9){constexpr int bG=decltype(X9)::value;auto zH=[&](int a,int b,int d,int u,int v,Xb aQ,C xL){if(xL+.3*xG<=yX)return;
xL+=.3*xG*cu();if(xL<=yX)return;int yd=Xe;for(int r=0;r<Xe;r++)if(Xd[r].u==u&&Xd[r].vv==v){yd=r;break;}if(yd<Xe&&xL<=Xd[yd].cA)return;
int l=p.at(a-1),x=p.J[a],m=p.J[b-1],y=p.J[b],h=p.J[d-1],t=p.at(d);ae mv{a,b,b,d};zB YF;if(!bh&&!p.ZL(mv))return;
YF={p.Xa.aw+aQ,p.Xa.aj+zF[l][y]+zF[m][t]+zF[h][x]-zF[l][x]-zF[m][y]-zF[h][t]};if(YF.aw<=aB&&YF.df()>zO+1e-13)xL=1e10;
C QN=bI.yR+yO[l][y]+yO[m][t]+yO[h][x]-yO[l][x]-yO[m][y]-yO[h][t];if(yd==Xe)Xe=min(Xe+1,zL);while(yd&&Xd[yd-1].cA<xL){Xd[yd]=Xd[yd-1];yd--;}
Xd[yd]={mv,YF,u==l?a:u==m?d:a+d-b,j,u,v,xL,QN};if(Xe==zL)yX=Xd[Xe-1].cA;
};auto push=[&](int a,int b,int d)__attribute__((always_inline)){if(a<0||d>n||a>=b||b>=d)return;if constexpr(bG!=1)if(a+d-b>Hi[p.J[a]]||Lo[p.J[b]]>a)return;
Xb aQ=bG==0?0:bf(p.cg[b]-p.cg[a],p.cg[d]-p.cg[b]);if(bG&&p.Xa.aw+aQ>Y8)return;
int l=p.at(a-1),x=p.J[a],m=p.J[b-1],y=p.J[b],h=p.J[d-1],t=p.at(d);auto& YG=zq[l][y];auto& YH=zq[m][t];auto& Za=zq[h][x];
C g=k==a?YH.zm:k==d?YG.zm:Za.zm;
C YI=db%4?max(max(YG.zm,YH.zm),Za.zm):g;
C q=ao+YG.c+YH.c+Za.c-zq[l][x].c-zq[m][y].c-zq[h][t].c-aQ*br;
C xL=q+zv*YI-XT*(p.Xa.aw+aQ-cv.Xa.aw);
if(xL+.3*xG<=yX)return;
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(YI>g){if(YG.zm==YI)u=l,v=y;else if(YH.zm==YI)u=m,v=t;else u=h,v=x;}
if(zq[u][v].yH!=cL)zH(a,b,d,u,v,aQ,xL);
};if constexpr(bG<2){int a[50],b[50],A=0,B=0;bitset<K>F,G;F.set(k);G.set(k);auto Xw=[&](int i,bool zy){if(i<0||i>n)return;if(zy&&!F[i])a[A++]=i,F.set(i);
if(!zy&&!G[i])b[B++]=i,G.set(i);
};int h=bh?(z?2:5):be?(z?3:6):Xr>1?(z?2:5):(z?4:7);for(int s=-h;s<=h;s++)Xw(k+s,true),Xw(k+s,false);int l=A,r=B;if(k)for(int v:bP[p.J[k-1]]){Xw(p.yd[v],true);if(A-l>=(bG==0?(z?9:16):z?6:12))break;
}if(k<n)for(int v:XB[p.J[k]]){Xw(1+p.yd[v],false);if(B-r>=(bG==0?(z?9:16):z?6:12))break;
}const bool XP=bG==0||db%4!=0;struct YJ{int i,l,r;float Xj,bi;int Zb;C XF;ad Z4;
};int bw=p.at(k-1),bm=p.at(k);float Xj=zq[bw][bm].c;auto XH=[&](int i,bool zy){int l=p.at(i-1),r=p.at(i);
auto& Zc=zy?zq[bw][r]:zq[l][bm];return YJ{i,l,r,zq[l][r].c,Zc.c,Zc.yH,Zc.zm,bG?p.cg[i]-p.cg[k]:ad{}};
};auto xH=[&]<int Zd=0>(const YJ& L,const YJ& R)__attribute__((always_inline)){int i=L.i,jj=R.i;int a,b,d;if constexpr(Zd==1){a=i;b=jj;d=k;}else if constexpr(Zd==2){a=jj;b=k;d=i;}
else if constexpr(Zd==3){a=k;b=i;d=jj;}else if(k<i&&i<jj)a=k,b=i,d=jj;else if(i<jj&&jj<k)a=i,b=jj,d=k;
else if(jj<k&&k<i)a=jj,b=k,d=i;else return;
if constexpr(bG==0)if(a+d-b>Hi[p.J[a]]||Lo[p.J[b]]>a)return;
if(XP&&(L.Zb==cL||R.Zb==cL))return;
auto& e=zq[L.l][R.r];if(e.yH==cL)return;Xb aQ=0;
if constexpr(bG==1){aQ=bf(L.Z4,R.Z4);if(p.Xa.aw+aQ>Y8)return;
}C q=ao+L.bi+e.c+R.bi-Xj-L.Xj-R.Xj-aQ*br;
C XF=XP?max(L.XF,R.XF):e.zm;
C xL=q+zv*max(C(e.zm),XF);if constexpr(bG)if(XT)xL-=XT*(p.Xa.aw+aQ-cv.Xa.aw);
if(xL+.3*xG<=yX)[[likely]]return;
int u=L.l,v=R.r;if(XF>e.zm){if(L.XF>R.XF)u=bw,v=L.r;else u=R.l,v=bm;}
zH(a,b,d,u,v,aQ,xL);
};YJ zy[50],yt[50];for(int y=0;y<B;y++)yt[y]=XH(b[y],false);int first=min(k,h);
for(int x=0;x<A;x++){int i=a[x];zy[x]=XH(i,true);if(XP&&zy[x].Zb==cL)continue;
if(i<k){for(int y=max(0,i-k+first+1);y<first;y++)xH.template operator()<1>(zy[x],yt[y]);for(int y=r;y<B;y++)xH(zy[x],yt[y]);}
else{for(int y=0;y<first;y++)xH.template operator()<2>(zy[x],yt[y]);for(int y=min(r,first+i-k);y<r;y++)xH.template operator()<3>(zy[x],yt[y]);for(int y=r;y<B;y++)xH(zy[x],yt[y]);}
}if((bG==0&&(!z||db%2==0))||db%3==0){for(int x=0;x<(bG?A:l);x++){int w=bG?(z?5:9):(z?9:16);for(int v:bP[zy[x].l]){int i=p.yd[v];if(!G[i])xH(zy[x],XH(i,false));if(!--w)break;
}
}for(int y=0;y<(bG?B:r);y++){int w=bG?(z?5:9):(z?9:16);for(int v:XB[yt[y].r]){int i=p.yd[v]+1;if(!F[i])xH(XH(i,true),yt[y]);if(!--w)break;
}
}
}for(int x=l;x<A;x++)for(int t=1;t<=h+1;t++){int v=a[x]+t;if(v<=n&&!G[v])xH(zy[x],XH(v,false));
}for(int y=r;y<B;y++)for(int t=1;t<=h+1;t++){int u=b[y]-t;if(u>=0&&!F[u])xH(XH(u,true),yt[y]);
}
}else{int L=z?7:10;if(k){int XQ=yw?(z?6:10):(z?10:14);for(int u:bP[p.J[k-1]]){int i=p.yd[u];if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--XQ)break;
}
}if(k<n){int XQ=yw?(z?6:10):(z?10:14);for(int u:XB[p.J[k]]){int i=p.yd[u]+1;if(i<k)for(int w=1;w<=L;w++){push(i-w,i,k);if(w<4)push(i,k,k+w);}if(!--XQ)break;
}
}int r=yw?(z?6:12):(z?13:23);for(int i=1;i<=r;i++)for(int w=1;w<=3;w++){push(k,k+i,k+i+w);push(k-i-w,k-i,k);if(w<=2)push(k-i,k,k+w);
}
}
};if((yw&&db%(Xr>1?81:13)==0)||(be&&!bh&&!(db%5))){int yk=be?(z?3:5):z?(z<3?5:4):8;auto ze=[&](int a,int b,int c,int d){int l=p.at(a-1),x=p.J[a],m=p.J[b-1],f=p.J[b],w=p.J[c-1],y=p.J[c],r=p.J[d-1],t=p.at(d);
int sh=(d-c)-(b-a);if(sh<0&&(Lo[f]>b+sh||Lo[w]>c-1+sh))return;if(sh>0&&(Hi[f]<b+sh||Hi[w]<c-1+sh))return;
Xb aQ=be?0:bf(p.cg[b]-p.cg[a],p.cg[d]-p.cg[b])+bf(p.cg[c]-p.cg[b],p.cg[d]-p.cg[c]);if(p.Xa.aw+aQ>Y8)return;
C xL=ao+zq[l][y].c+zq[w][x].c+zq[m][t].c+zq[r][f].c-zq[l][x].c-zq[m][f].c-zq[w][y].c-zq[r][t].c-aQ*br-XT*(p.Xa.aw+aQ-cv.Xa.aw);C g=max(max(bD(l,y),bD(w,x)),max(bD(m,t),bD(r,f)));
xL+=zv*g;if(xL+xG*.27<=yX)return;
int O=a,u=l,v=y;if(g>bD(l,y)){if(g==bD(w,x))u=w,v=x,O=c+sh;else if(g==bD(m,t))u=m,v=t,O=d;else u=r,v=f,O=b+sh;}
if(zq[u][v].yH==cL)return;
xL+=xG*.27*cu();if(xL<=yX)return;int yd=Xe;
for(int q=0;q<Xe;q++)if(Xd[q].u==u&&Xd[q].vv==v){yd=q;break;}
if(yd<Xe&&Xd[yd].cA>=xL)return;
ae mv{a,b,c,d};if(sh>0){
for(int i=b;i<c;i++)if(i+sh>Hi[p.J[i]])return;
}else if(sh<0){for(int i=b;i<c;i++)if(i+sh<Lo[p.J[i]])return;
}zB zg{p.Xa.aw+aQ,p.Xa.aj+zF[l][y]+zF[w][x]+zF[m][t]+zF[r][f]-zF[l][x]-zF[m][f]-zF[w][y]-zF[r][t]};if(zg.aw<=aB&&zg.df()>zO+1e-13)xL=1e10;
C Xs=bI.yR+yO[l][y]+yO[w][x]+yO[m][t]+yO[r][f]-yO[l][x]-yO[m][f]-yO[w][y]-yO[r][t];if(yd==Xe)Xe=min(Xe+1,zL);while(yd&&Xd[yd-1].cA<xL){Xd[yd]=Xd[yd-1];yd--;}
Xd[yd]={mv,zg,O,j,u,v,xL,Xs};if(Xe==zL)yX=Xd[Xe-1].cA;
};bitset<K>cE;struct QO{int yt[8],zy[8],Yp[8];};QO Z5[2];for(int ys=0;ys<2;ys++){auto& e=Z5[ys];int o=ys?n-k:k,H=min(yk,n-o);int bH=0,xC=n,XO=n;
unsigned yK=0;for(int i=0;i<H;i++){int u=p.J[ys?n-1-o-i:o+i];int Xp=ys?n-1-Hi[u]:Lo[u],hi=ys?n-1-Lo[u]:Hi[u];bH=max(bH,Xp-i);for(int v:ys?cd[u]:ye[u]){
int h=ys?n-1-p.yd[v]:p.yd[v];if(h<o)bH=max(bH,h+1);
}e.yt[i]=bH;xC=min(xC,hi-o-i);e.zy[i]=i+1+xC;for(int v:ys?ye[u]:cd[u]){int h=ys?n-1-p.yd[v]:p.yd[v];if(h<=o+i)continue;if(h<o+H)yK|=1u<<(h-o);else XO=min(XO,h);
}yK&=~(1u<<i);e.Yp[i]=yK?o+astra17compat::countr_zero(yK):XO;
}
}auto X3=[&](int x,int y,bool reverse){if(reverse){int Xy=x;x=n-y;y=n-Xy;}int D=y-x,Ze=min(yk,n-y),Zf=min(yk,D-1);if(!Ze||!Zf)return;
auto at=[&](int i){return p.J[reverse?n-1-i:i];};auto zp=[&](int u){return reverse?n-1-p.yd[u]:p.yd[u];};auto Z6=[&](int u){return reverse?n-1-Lo[u]:Hi[u];};
auto zd=[&](int u){return reverse?n-1-Hi[u]:Lo[u];};if(zd(at(y))>x||Z6(at(x))<y+1-Zf)return;int count=0;auto& e=Z5[reverse];if(y==(reverse?n-k:k)){
while(count<Ze&&x>=e.yt[count])++count;
}else for(int t=y;t<y+Ze;t++){int u=at(t);if(zd(u)>t-D)break;bool Z7=true;for(int v:reverse?cd[u]:ye[u])if(unsigned(zp(v)-x)<unsigned(D)){Z7=false;break;}
if(!Z7)break;
count++;
}if(!count)return;int Zg=x,xC=n;for(int zz=1;zz<=Zf;zz++){int yD;if(x==(reverse?n-k:k)){if(y>e.Yp[zz-1])continue;yD=min(count,e.zy[zz-1]-D);
}else{int u=at(x+zz-1);xC=min(xC,Z6(u)-(x+zz-1));for(int v:reverse?ye[u]:cd[u])if(zp(v)<y)Zg=max(Zg,zp(v)+1);if(Zg>x+zz)continue;yD=min(count,zz+xC-D);
}if(yD<1)continue;unsigned bits=(1u<<yD)-1;if(z)bits&=1u|(7u<<max(0,zz-2));while(bits){int r=1+astra17compat::countr_zero(bits);bits&=bits-1;if(reverse)ze(n-y-r,n-y,n-x-zz,n-x);
else ze(x,x+zz,y,y+r);
}
}
};auto cb=[&](int i){if(abs(i-k)<2||cE[i])return;cE[i]=true;int x=min(i,k),y=max(i,k);X3(x,y,false);X3(x,y,true);
};if(k){int m=z?7:14;for(int v:bP[p.J[k-1]]){cb(p.yd[v]);if(!--m)break;}}if(k<n){int m=z?7:14;for(int v:XB[p.J[k]]){cb(1+p.yd[v]);if(!--m)break;}}
for(int t=2;t<=(z?3:7);t++){if(k>=t)cb(k-t);if(k+t<=n)cb(k+t);
}
}if(be)zf(integral_constant<int,0>{});else if(bh||(yw&&db%(Xr>1?57:10)))zf(integral_constant<int,1>{});else zf(integral_constant<int,2>{});
}if(!Xe)break;zC=Xe;for(int j=0;j<Xe;j++){auto& p=Xd[j];auto& X9=yi[j];X9.yc=p.O;X9.yR=p.Xs;auto& Xt=X9.r;Xt.zr(z?bx[p.QM].r:cv,p.m,p.v);
C cA=p.v.df()-p.Xs-XT*(p.v.aw-cv.Xa.aw);if(cA>max(bC,yf-(be?.22:.16)/n)){bC=cA;az=Xt.J;yM=p.Xs;}
}if(au.df()>as+1e-12)break;swap(bx,yi);
}
}else{r=cv;r.zN=aB;r.yR=3;for(int t=0;t<aS&&yy()<cO;t++){ae aq{};zB da;C bo=-1e9,aM=-(t?.62:.48)/n;int O=-1;C ci=-1e9,bO=-1e9,cV=-1e9;
zB Z8;int Z9=0;ae Qa{};C av=.019/n;auto bK=[&](ae m){auto[a,b,c,d]=m;int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(zq[l][u].yH==cL||zq[y][q].yH==cL)return;
C aU=zq[l][u].c+zq[y][q].c-zq[l][x].c-zq[z][q].c;if(b==c)aU+=zq[z][x].c-zq[y][u].c;
else aU+=zq[z][r.J[b]].c+zq[r.J[c-1]][x].c-zq[y][r.J[b]].c-zq[r.J[c-1]][u].c;
ad X=r.cg[b]-r.cg[a],Y=r.cg[c]-r.cg[b],Z=r.cg[d]-r.cg[c];Xb dc=bf(X,Y+Z)+bf(Y,Z);
Xb aw=r.Xa.aw+dc;if(aw>r.zN)return;C bj=aU-br*(dc+3*(max(0LL,aw-aB)-max(0LL,r.Xa.aw-aB)));if(bj<=aM)return;C XP=-1e8;int Qb=-1;
auto Ya=[&](int i,int j,int k){C xL=bD(i,j);if(xL>XP){XP=xL;Qb=k;}};Ya(l,u,a);Ya(y,q,d);if(b==c){if(zq[z][x].yH==cL)return;Ya(z,x,a+d-c);
}else{if(zq[z][r.J[b]].yH==cL||zq[r.J[c-1]][x].yH==cL)return;Ya(z,r.J[b],a+d-c);Ya(r.J[c-1],x,a+d-b);
}C yV=bj+min(Z1,XP)*Z0+xG*cu();zB v;if(yV+av<bo||yV<=cV||r.X1(m,-1e50,v)<=-1e50)return;if(yV>ci){cV=bO;bO=ci;ci=yV;Qa=m;Z8=v;Z9=Qb;
}else if(yV>bO){cV=bO;bO=yV;}else cV=yV;
};const int H=aH?2:yu(3)?4:9;auto yx=[&](int i){if(i==Xl||cE[i]==Y7)return;cE[i]=Y7;ci=bO=cV=-1e9;int a=min(Xl,i),b=max(Xl,i);
const int bm=r.at(a-1),cS=r.at(b);int x=r.J[a],y=r.J[b-1];if(b<n&&a>=Lo[cS]){int hi=min({n-b,H,Hi[x]-a});for(int k=1;k<=hi;k++){if(Lo[r.J[b+k-1]]>a+k-1)break;
bK({a,b,b,b+k});
}
}if(a&&b-1<=Hi[bm]){int hi=min({a,H,a-Lo[x]});for(int k=1;k<=hi;k++){if(Hi[r.J[a-k]]<b-k)break;bK({a-k,a,a,b});
}
}if(b-a>1){int hi=min(b-a-1,H);for(int k=1;k<=hi;k++){if(b-k>Hi[x]||Lo[r.J[a+k]]>a)continue;bK({a,a+k,a+k,b});
}hi=min(hi,b-a-1-hi);for(int k=1;k<=hi;k++){if(a+k-1<Lo[y]||Hi[r.J[b-k-1]]<b-1)continue;bK({a,b-k,b-k,b});
}
}if(b<n&&Lo[cS]<=a&&Hi[x]>=b){bK({a,a+1,b,b+1});if(b-a>2&&b+1<n){bK({a,a+2,b,b+2});if(!aH){bK({a,a+1,b,b+2});bK({a,a+2,b,b+1});}if(Yh&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){bK({a,a+1,b,b+i});bK({a,a+2,b,b+i});if(b-a>i){bK({a,a+i,b,b+1});bK({a,a+i,b,b+i});}
}
}
}
}if(ci>-1e8){C bF=ci+min(av,.23*(ci-bO+(aH?0:ci-cV)));if(bF>bo){bo=bF;aq=Qa;da=Z8;O=Z9;aM=max(aM,bo-av-Z1*Z0-xG);
}
}
};++Y7;int Qc=ZX?17:aH?7:yu(4)?21:65;for(int i=max(0,Xl-Qc);i<=min(n,Xl+Qc);i++)yx(i);
if(Xl){int XQ=aH?9:23;for(int v:bP[r.J[Xl-1]]){yx(r.yd[v]);if(!--XQ)break;}}if(Xl<n){int XQ=aH?9:23;for(int v:XB[r.J[Xl]]){yx(r.yd[v]+1);if(!--XQ)break;}}
if(!aq.end)break;
for(int k:{aq.YL,aq.Qp,aq.Qq,aq.end})zq[r.at(k-1)][r.at(k)].yH=cL;
auto[a,b,c,d]=aq;
auto yR=[&](int k){return yO[r.at(k-1)][r.at(k)];};bS-=yR(a)+yR(b)+yR(d)+(b==c?0:yR(c));r.X2(aq,da);bS+=yR(a)+yR(a+d-c)+yR(d)+(b==c?0:yR(a+d-b));
if(au.df()>as+1e-12){break;}if(t>=1&&r.Xa.aw<=aB&&r.Xa.df()-bS>bC&&r.Xa.df()-bS>yf-.175/n){bC=r.Xa.df()-bS;yM=bS;az=r.J;
}if(r.Xa.df()<as-1./n)break;Xl=O;
}
}if(!bh&&db%(Xr>1?53:87)==0)aI(zE,Z2?cv.J:r.J,yu(2),cO);bool Zh=au.df()>as+1e-12;if(Zh){cK=0;ai=max(6,ai-2);}else if(++cK%84==0)ai=min(19,ai+3);
X8[op]=.98*X8[op]+.02*(Zh?12:bC>yf?2:.28);if(Zh||cK>=ZZ){if(cK>=ZZ||xJ.size()>30)ZY();cK=0;yW=zE;cv=ag(zE);bR=cZ(zE);yf=au.df()-bR;
}else if(bC+yM>as-(be?1.28:.86)/n&&bC>yf+QI*log(cu())){yW=move(az);yf=bC;bR=yM;cv=ag(yW);
}if(cK&&cK%QJ==0){for(int z=0;z<1+ai/7;z++){int k=1;C aq=-1e9;for(int x=0;x<25;x++){int j=1+yu(n-1),u=yW[j-1],v=yW[j];C s=(.04/n+Y9(j))/(1+30*n*yO[u][v]);
if(s>aq){aq=s;k=j;}
}QH(k);
}bR=cZ(yW);yf=cv.Xa.df()-bR;
}
}ZY();
}void search(){if(zs()){za=true;return;}const C YK=bA-.015;C aY=min(YK,max(yy()+.75,bA*.35));if(!bh)Qm(min(YK*.2,yy()+.11));if(YW())return;
int Yb=0;for(int u=0;u<n;u++)Yb+=Hi[u]-Lo[u];if(Yb<=n*75&&!bh)aY=YK-.24;if((Yb>=n*95&&bh)||(Yb>=n*60&&be&&!bh))
aY=min(aY,yy()+(be?.14:.39));
if(!be&&!bh&&aE.aw>=aB-aB/200&&Yb>60*n)aY=min(YK,0.42);
if(au.aw>aB)rescue(YK);
if(au.aw>aB||yy()>=aY)return;
yj();if(bh){bs(yI(max(1.,Q+91000.*(n-1)),0.,0.,aY*.28));if(be){
for(int t=0;t<3&&!za&&yy()<aY*.30;++t){int YE=max(1,Q+au.aj.bj);bs(yI(YE,0.,0.,min(aY*.30,yy()+.29)));if(Q+au.aj.bj==YE)break;
}
}
}if(za)return;ag QP(zE);QP.aT(min(aY,yy()+.14),16);if(be&&bh)yr(min(aY,yy()+.65));int cH=0;for(int u=0;u<n;++u)cH+=Hi[u]-Lo[u];bool bC=!bh&&cH<75*n;S ya=al;
if(!bh&&aE.aw<aB-aB/200){for(int cN=0;cN<4&&yy()<aY*.13;++cN){S W=bundles(cN<2?al:zE,.02+cN*.019,cN%2);if(aZ(W).aw>aB)continue;ag cD(W);bs(W);
cD.aT(min(aY,yy()+.023),5);aI(zE,cD.J,cN%2,min(aY,yy()+.012));
}
}C Qd=au.df();int cK=0;for(int ca=0;yy()<aY;++ca){if(au.df()>Qd+1e-8){Qd=au.df();cK=0;}else++cK;if(cK>=5&&yy()>.94&&(n<=68||cH<=9*n))break;
bool cX=!be&&aE.aw>=aB-aB/200;if(bC&&!cX&&yy()<aY){int w=ca%3==0?18:ca%3==1?24:13;int zL=min(ca%3==0?1420:950,408000/n);S QQ=zE;S cD=zl(zE,w,zL,ca%2,1.,.92,
min(aY,yy()+1.12),false,ca%3==1?.50:.75);if(aZ(cD).aw<=aB){ag Qe(cD);Qe.aT(min(aY,yy()+.03),5);aI(QQ,Qe.J,ca%2,min(aY,yy()+.012));
}
}if(!bh&&yy()<aY){int w=cX?5:(ca%3==0?4:ca%3==1?7:9);zJ(zE,w,min(aY,yy()+(cX?.25:.12)));
}if(cX&&!bh&&yy()<aY){int ck=ca%3==0?14:ca%3==1?21:10;int dj=min(520,106000/n);zl(ca%3==0?al:zE,ck,dj,ca%2,
max(1.,yG*(ca%2?.90:1.04)),ca%3==0?.0:.35,
min(aY,yy()+.49),true);
}if(ca&&!bh){C aX=min(aY,yy()+.035);for(int k=0;k<3&&yy()<aX;++k)remix(zE,aX,cX?10:2);
}if(be&&bh&&ca)yr(min(aY,yy()+.15));S Xj=zE;S W=zE;if(ca%4==2&&(cX||bh||ca>4)){S bO=(!cX&&!bh)?
bundles(al,.1,yu(2)):cz(al,yu(2),.6+cu()*2.);zB v=aZ(bO);if(v.aw<=aB){bs(bO);W=move(bO);
}else if(cX)W=al;
}if(ca&&bh&&ca%3==1){S bO=yI(max(1,Q+au.aj.bj),be?0.:5.,.02*cu(),min(aY,yy()+.12));if(aZ(bO).aw<=aB){bs(bO);W=move(bO);
}
}ag X7(move(W));C Yc=clamp(.05+n*.0018,.15,1.0);if(!be&&!cX)Yc*=.62;if(cX)Yc*=.83;if(cX&&!bh)Yc*=.45;if(bC&&!cX)Yc*=.18;C reserve=bh?0.:.10;
anneal(X7,min(aY-reserve,yy()+Yc),ca);if(!bh&&yy()<aY){C aX=min(aY,yy()+.050);aI(zE,X7.J,ca&1,aX);aI(zE,ya,!(ca&1),aX);aI(zE,Xj,ca&1,aX);ya=X7.J;
}if(yy()>=aY-reserve-.001&&reserve>0){zJ(zE,4,aY);break;
}ag QR(zE);QR.aT(min(aY,yy()+.06),8);
}
}

}

// Single-process research driver: main uses the original exact parser once.
// V10 state loaded by explicit typed copy; no process spawning or temp files.

namespace astra_chain {
// Exact integral support functions, rational logarithm lower certificates.
auto &rg=resourceGraph;
using ZZ=__int128_t;
struct Plane {L h; vector<ZZ> u; ZZ cutoff;};
vector<Plane> bank;
uint64_t calls=0,cut=0,leaf=0,floors=0,passes=0;
Seq path;
ZZ floorRatio(ZZ x,ZZ d){return x/d-(x%d<0);}
ZZ threshold(L H){
 const ZZ x=Q+bestSol.arcs.gain;
 const ZZ s=x+H,delta=x-H;
 if(x==0)return -(ZZ(1)<<124);
 const ZZ num=delta>=0?2*delta:2*delta*s,den=delta>=0?s:s*s-delta*delta;
 const ZZ u=ZZ(H)*500000*capB;
 return (ZZ(H-Q)*500000*capB-ZZ(H)*capB*bestSol.arcs.risk-ZZ(500000)*H*(bestSol.bill-fixedBill))
      + (u/den)*num+floorRatio((u%den)*num,den);
}
ZZ edgeW(L H,L g,L r,L c){
 return (ZZ(500000)*g-ZZ(H)*r)*capB - ZZ(500000)*H*c;
}
void refresh(){for(auto &p:bank)p.cutoff=threshold(p.h);}
L price(L H){
 Plane plane{H,vector<ZZ>(rg.totalStates),0};vector<signed char> pick(rg.totalStates,-1);
 for(int h=(int)rg.size()-1;h>=0;--h){
    if(!(h&255)&&sec()>stopAt)return -1;
    auto &w=rg.v[h];if(h==rg.fullNode)continue;
    for(unsigned m=w.lastMask;m;m&=m-1){
      int l=__builtin_ctz(m),at=rg.state(h,l),i=rg.previous(h,l);
      ZZ z=-(ZZ(1)<<124);
      for(int a=0;a<k;++a)if(w.child[a]>=0){
        int j=ch[a][w.q[a]];
        auto e=arc[i][j];ZZ v=edgeW(H,e.gain,e.risk,w.output*job[j].fee)+plane.u[rg.state(w.child[a],a)];
        if(v>z){z=v;pick[at]=a;}
      }
      if(pick[at]<0)throw logic_error("unreachable terminal");
      plane.u[at]=z;
    }
 }
 Seq p;
 for(int h=0,l=k;h!=rg.fullNode;){
   int a=pick[rg.state(h,l)];p.push_back(ch[a][rg.v[h].q[a]]);h=rg.v[h].child[a];l=a;
 }
 auto v=eval(p);if(v.bill>=INF||edgeW(H,v.arcs.gain,v.arcs.risk,v.bill-fixedBill)!=plane.u[0])throw logic_error("bad trace");
 offer(p);++passes;bank.push_back(move(plane));refresh();
 sort(bank.begin(),bank.end(),[](auto&a,auto&b){return (long double)(a.u[0]-a.cutoff)/a.h<(long double)(b.u[0]-b.cutoff)/b.h;});
 size_t limit=min<size_t>(12,(32ULL<<20)/(sizeof(ZZ)*rg.totalStates));
 if(bank.size()>limit)bank.pop_back();
 return Q+v.arcs.gain;
}
bool visit(int h,int l,L g,L r,L c){
 if(!(++calls&16383)&&sec()>stopAt)return false;
 auto &w=rg.v[h];if(c+w.cmin+fixedBill>capB){++floors;return true;}
 int at=rg.state(h,l);
 for(auto &p:bank)if(edgeW(p.h,g,r,c)+p.u[at]<=p.cutoff){++cut;return true;}
 if(h==rg.fullNode){++leaf;ZZ old=bestLo;offer(path);if(old!=bestLo)refresh();return true;}
 int i=rg.previous(h,l);
 pair<ZZ,int> tries[KMAX];int m=0;
 auto &p=bank[0];
 for(int a=0;a<k;++a)if(w.child[a]>=0){
   int j=ch[a][w.q[a]];auto e=arc[i][j];ZZ v=edgeW(p.h,e.gain,e.risk,w.output*job[j].fee)+p.u[rg.state(w.child[a],a)];
   tries[m++]={-v,a};
 }
 sort(tries,tries+m);
 for(int f=0;f<m;f++){
   int a=tries[f].second,j=ch[a][w.q[a]];auto e=arc[i][j];path.push_back(j);
   if(!visit(w.child[a],a,g+e.gain,r+e.risk,c+w.output*job[j].fee))return false;
   path.pop_back();
 }
 return true;
}

bool price_stage(double end){
 stopAt=end;
 L lo=1,hi=Q+100000LL*(n-1),h=max(1,Q+bestSol.arcs.gain);
 while(lo<=hi&&sec()<stopAt){
   L x=price(h);if(x<0)break;
   if(bank[0].u[0]<=bank[0].cutoff||x==h)break;
   if(x>h)lo=h+1;else hi=h-1;
   h=(lo+hi)/2;
 }
 bool complete=!bank.empty()&&sec()<stopAt&&visit(0,k,0,0,0);
 cerr<<"Tangent passes="<<passes<<" calls="<<calls<<" leaves="<<leaf<<" complete="<<complete<<"\n";
 vector<Plane>().swap(bank);path.clear();
 return complete&&have&&otherHi<=bestLo;
}
}
#if defined(__x86_64__) && defined(__GNUC__)
#include <immintrin.h>
#endif
#pragma GCC push_options
#pragma GCC optimize ("O3","fast-math")
namespace fused_part1 {
// Constructive flat-cost solver for precedence constraints and position windows.
// Standalone C++17. Input and exact validator derive from the project core.
// The forward/backward field and residual-flow layer specialize the project
// slots model. No input fingerprint, stored ordering, or local route editing.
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
int entry(int argc,char**argv){
 double deadline=argc>2?clamp(atof(argv[2]),.01,4.12):4.12;
 state=argc>3?strtoull(argv[3],nullptr,10):4176523;
 if(!state)state=4176523;
 limit=deadline;
 if(!flat)return 2;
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


vector<int> invoke(double budget,uint64_t seed) {
 using namespace routing;
 start=Clock::now();
 n=::routing::n;Q=::routing::Q;edges=::routing::edges;
 capB=::routing::capB;fixedBill=::routing::fixedBill;invB=::routing::invB;
 flat=::routing::flat;freeRun=::routing::freeRun;topo=::routing::topo;
 for(int i=0;i<n;i++){
   Lo[i]=::routing::Lo[i];Hi[i]=::routing::Hi[i];
   job[i]={::routing::job[i].tok,::routing::job[i].fee};
   pre[i]=::routing::pre[i];post[i]=::routing::post[i];
   preds[i]=::routing::preds[i];succs[i]=::routing::succs[i];
   for(int j=0;j<n;j++)arc[i][j]={::routing::arc[i][j].gain,::routing::arc[i][j].risk};
 }
 string t=to_string(budget),s=to_string(seed);
 char exe[]="fused",a[]="auto",b[]="2.35";char* argv[]={exe,a,t.data(),s.data(),b,nullptr};
 int ret=entry(5,argv);
 return ret==0&&valid()?ans:vector<int>{};
}

}
#pragma GCC pop_options

#pragma GCC push_options
#pragma GCC optimize ("O3","fp-contract=fast")
#if defined(__x86_64__) && defined(__GNUC__)
#pragma GCC target("prefer-vector-width=512")
#endif
namespace fused_part2 {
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


vector<int> invoke(double budget,uint64_t seed) {
 using namespace routing;
 start=Clock::now();
 n=::routing::n;Q=::routing::Q;edges=::routing::edges;
 capB=::routing::capB;fixedBill=::routing::fixedBill;invB=::routing::invB;
 flat=::routing::flat;freeRun=::routing::freeRun;topo=::routing::topo;
 for(int i=0;i<n;i++){
   Lo[i]=::routing::Lo[i];Hi[i]=::routing::Hi[i];
   job[i]={::routing::job[i].tok,::routing::job[i].fee};
   pre[i]=::routing::pre[i];post[i]=::routing::post[i];
   preds[i]=::routing::preds[i];succs[i]=::routing::succs[i];
   for(int j=0;j<n;j++)arc[i][j]={::routing::arc[i][j].gain,::routing::arc[i][j].risk};
 }
 string t=to_string(budget),s=to_string(seed);
 char exe[]="fused",a[]="auto",b[]="2.35";char* argv[]={exe,a,t.data(),s.data(),b,nullptr};
 int ret=entry(5,argv);
 return ret==0&&valid()?ans:vector<int>{};
}

}
#pragma GCC pop_options

#pragma GCC push_options
#pragma GCC optimize ("O3")
namespace fused_part3 {
// Standalone multi-chain experimental solver. Reads one original instance from stdin.
// Build with g++ -O3 -std=c++17 AstraLattice.cpp -o lattice
// Command: ./lattice auto 4.03 5723951 2.35 < original.in
#ifndef FINAL_BUILD
#define FINAL_BUILD 1
#endif
// Section solver.cpp
// Section input.hpp
// Shared parser, original score and output validator from our V7 framework.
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
inline vector<Seq> envelopeParents;
inline bool envelopeRecording=true;
inline void keep(const Seq&p){
 Sol a=eval(p);
 if(envelopeRecording&&a.bill<=capB&&envelopeParents.size()<96&&
    find(envelopeParents.begin(),envelopeParents.end(),p)==envelopeParents.end())
   envelopeParents.push_back(p);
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

// Exact scalar optimization over the common-order poset of two full routes.
// The lexicographic index of a decreasing subsequence is a topological rank.
namespace consensus {
using namespace routing;
constexpr int N=Max+1;
constexpr int LIM=1600000;
struct Envelope{
  int y[N],task[N],jump[N][N],inside[N][N],a[N],size[N],labels[N];
  I64 mass[N][N];
  uint64_t upto[N][8]{};
  vector<int> children[N];
  int ideals=0,amount=0;
  double H,mu,end;
  vector<int> off;
  vector<unsigned> code;
  vector<double> val;
  int built=0,filled=0;
  bool prepare(const Seq&p,const Seq&q){
    int inv[N];for(int i=0;i<n;i++)inv[q[i]]=i+1;
    y[n+1]=0;task[0]=n;
    for(int i=1;i<=n;i++)task[i]=p[i-1],y[i]=inv[p[i-1]];
    for(int i=1;i<=n+1;i++){
      children[i].clear();
      size[i]=1;labels[i]=0;
      for(int j=1;j<i;j++)if(y[j]>y[i]){
        children[i].push_back(j);jump[i][j]=size[i];
        size[i]+=size[j]; labels[i]+=labels[j]+size[j];
        if(labels[i]>=LIM)return false;
      }
    }
    ideals=size[n+1];amount=1+labels[n+1];return true;
  }
  int erase(int id,int j){
    int upper=a[j-1],x=a[j],lower=a[j+1];
    id-=jump[upper][x]+(lower?jump[x][lower]:0);
    // The uncovered maximal points are the NE skyline of the rectangle
    // (lower,x) times (y[upper],y[x]). Rank them from right to left.
    for(int w=(x-1)>>6;w>=lower>>6;w--){
       uint64_t m=upto[y[x]-1][w]&~upto[y[upper]][w];
       if(w==(x-1)>>6)m&=(~0ULL)>>(63-((x-1)&63));
       if(w==lower>>6)m&=(~1ULL)<<(lower&63);
       while(m){
         int i=64*w+63-__builtin_clzll(m);
         id+=jump[upper][i];upper=i;
         m&=~upto[y[i]][w];
       }
    }
    return id+(lower?jump[upper][lower]:0);
  }
  bool visit(int d,int t,I64 tok){
    int id=built++;
    off[id]=filled;
    if((id&2047)==0&&sec()>=end)return false;
    if(d==0){val[0]=0;code[0]=n;filled=1;}
    else{
      a[d+1]=0;
      for(int j=1;j<=d;j++){
         int x=task[a[j]],loc=filled++;
         double best=-1.e99;int from=0;
         if(t-1>=Lo[x]&&t-1<=Hi[x]){
           int parent=erase(id,j);
           for(int l=off[parent];l<off[parent+1];l++){
             int prev=code[l]&511;
             auto e=arc[prev][x];double u=val[l]+e.gain-H*e.risk/500000.;
             if(u>best){best=u;from=l;}
           }
         }
         val[loc]=best-H*mu*invB*((tok-job[x].tok)*job[x].fee);
         code[loc]=unsigned(x)|(unsigned(from)<<9);
      }
    }
    int x=a[d];
    for(int i:children[x]){
       a[d+1]=i;
       if(!visit(d+1,t+inside[i][y[i]]-inside[i][y[x]],tok+mass[i][y[i]]-mass[i][y[x]]))return false;
    }
    return true;
  }
  Seq solve(const Seq&p,const Seq&q,double h,double eta,double deadline){
    if(!prepare(p,q))return {};
    H=h;mu=eta;end=deadline;
    memset(upto,0,sizeof(upto));
    for(int i=1;i<=n;i++)for(int j=1;j<=n;j++){
      bool in=y[i]<=j;
      inside[i][j]=inside[i-1][j]+in;
      mass[i][j]=mass[i-1][j]+(in?job[task[i]].tok:0);
      if(in)upto[j][i>>6]|=1ULL<<(i&63);
    }
    val.resize(amount);code.resize(amount);off.resize(ideals+1);a[0]=n+1;built=filled=0;
    if(!visit(0,0,0))return {};
    assert(ideals==built&&filled==amount);
    int r=max_element(val.begin()+off[ideals-1],val.end())-val.begin();
    if(val[r]<-1.e90)return {};
    Seq out(n);for(int i=n-1;i>=0;i--){out[i]=code[r]&511;r=code[r]>>9;}
    return out;
  }
};
}


namespace consensus {
static void finishEnvelope(double until){
  using namespace routing;
  envelopeRecording=false;
  vector<Seq> pool;
  pool.swap(envelopeParents);
  if(!valid()||pool.size()<2||sec()+.004>=until)return;
  vector<pair<double,int>> order;
  for(int i=0;i<int(pool.size());i++)order.push_back({-eval(pool[i]).util(),i});
  sort(order.begin(),order.end());
  auto g=make_unique<Envelope>();
  // Hard capacities limit address space and avoid double allocation on growth.
  g->val.reserve(LIM); g->code.reserve(LIM); g->off.reserve(LIM+1);
  for(auto [key,i]:order){
    if(sec()+.003>=until)break;
    if(pool[i]==ans)continue;
    auto out=g->solve(ans,pool[i],max(1,Q+bestSol.arcs.gain),1.,until);
    if(!out.empty())keep(out);
  }
}
}

#ifndef CHECK_BUILD
int entry(int argc,char**argv){
   using namespace routing;using namespace routing::transport;
   double end=argc>2?atof(argv[2]):4.12;
   if(!(end>0&&end<=4.12))end=4.12;
   
   Options o;
   configure(o,argc,argv);
   try{search(o,end);}catch(const bad_alloc&){}
   if(!valid())rescue();
   // All search ledger, forest and dual heaps have already been released.
   // Reuse only the incumbent budget's remaining time.
   try{consensus::finishEnvelope(end-.003);}catch(const bad_alloc&){}
   if(o.trace)fprintf(stderr,"record %.7f %.10f\n",sec(),points(bestSol));
   return writeBest()?0:1;
}
#endif


vector<int> invoke(double budget,uint64_t seed) {
 using namespace routing;
 start=Clock::now();
 n=::routing::n;Q=::routing::Q;edges=::routing::edges;
 capB=::routing::capB;fixedBill=::routing::fixedBill;invB=::routing::invB;
 flat=::routing::flat;freeRun=::routing::freeRun;topo=::routing::topo;
 for(int i=0;i<n;i++){
   Lo[i]=::routing::Lo[i];Hi[i]=::routing::Hi[i];
   job[i]={::routing::job[i].tok,::routing::job[i].fee};
   pre[i]=::routing::pre[i];post[i]=::routing::post[i];
   preds[i]=::routing::preds[i];succs[i]=::routing::succs[i];
   for(int j=0;j<n;j++)arc[i][j]={::routing::arc[i][j].gain,::routing::arc[i][j].risk};
 }
 string t=to_string(budget),s=to_string(seed);
 char exe[]="fused",a[]="auto",b[]="2.35";char* argv[]={exe,a,t.data(),s.data(),b,nullptr};
 int ret=entry(5,argv);
 return ret==0&&valid()?ans:vector<int>{};
}

}
#undef FINAL_BUILD
#pragma GCC pop_options

#pragma GCC push_options
#pragma GCC optimize ("O3")
namespace fused_part4 {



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
int entry(int argc,char**argv){
 double deadline=argc>2?atof(argv[2]):4.12;state=argc>3?strtoull(argv[3],nullptr,10):4176523;
 int mode=argc>5?atoi(argv[5]):1206;
 limit=deadline;
 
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

vector<int> invoke(double budget,uint64_t seed) {
 using namespace routing;
 start=Clock::now();
 n=::routing::n;Q=::routing::Q;edges=::routing::edges;
 capB=::routing::capB;fixedBill=::routing::fixedBill;invB=::routing::invB;
 flat=::routing::flat;freeRun=::routing::freeRun;topo=::routing::topo;
 for(int i=0;i<n;i++){
   Lo[i]=::routing::Lo[i];Hi[i]=::routing::Hi[i];
   job[i]={::routing::job[i].tok,::routing::job[i].fee};
   pre[i]=::routing::pre[i];post[i]=::routing::post[i];
   preds[i]=::routing::preds[i];succs[i]=::routing::succs[i];
   for(int j=0;j<n;j++)arc[i][j]={::routing::arc[i][j].gain,::routing::arc[i][j].risk};
 }
 string t=to_string(budget),s=to_string(seed);
 char exe[]="fused",a[]="auto",b[]="2.35";char* argv[]={exe,a,t.data(),s.data(),b,nullptr};
 int ret=entry(5,argv);
 return ret==0&&valid()?ans:vector<int>{};
}

}
#pragma GCC pop_options

namespace fused_dispatch {
// Same structural classifier formula as phase12/baseline_classify.cpp.
// Exact original source parser has already propagated windows/closures.
int selected=-1;
int classify() {
 using namespace routing;
 if(n<=18)return 0;
 if(flat)return 1;
 if(freeRun)return 2;
 long long volume=0,smith=fixedBill;int active=0;
 int delta[Max+1]{};
 for(int i=0;i<n;i++){
   volume+=Hi[i]-Lo[i]+1;++delta[Lo[i]];--delta[Hi[i]+1];
   for(int j=0;j<i;j++)smith+=min(job[i].tok*job[j].fee,job[j].tok*job[i].fee);
 }
 for(int i=0,s=0;i<n;i++)active=max(active,s+=delta[i]);
 vector<int> prev(n,-1),next(n,-1),mark(n);
 auto aug=[&](auto&& self,int u,int k)->bool{
   if(mark[u]==k)return false;mark[u]=k;
   for(int v:post[u])if(prev[v]==-1){prev[v]=u;return true;}
   for(int v:post[u])if(self(self,prev[v],k)){prev[v]=u;return true;}
   return false;
 };
 for(int k=0;k<n;k++)aug(aug,topo[k],k+1);
 for(int u=0;u<n;u++)if(prev[u]>=0)next[prev[u]]=u;
 int chains=0,longest=0;
 for(int u:topo)if(prev[u]<0){int len=0;++chains;for(int v=u;v>=0;v=next[v])++len;longest=max(longest,len);}
 double span=double(volume)/(double(n)*n),ratio=double(smith)/capB;
 if(edges&&n>=100&&span>.28&&chains>=2&&chains<=16&&longest<=121&&ratio<.976)return 3;
 if(edges&&ratio>=.996&&active>64)return 4;
 return 0;
}
const char* name(int b){const char* x[]={"v10repo","flat","free","lattice","tight"};return b>=0&&b<=4?x[b]:"none";}
vector<int> run(double budget,uint64_t seed){
 switch(selected){
   case 1:return fused_part1::invoke(budget,seed);
   case 2:return fused_part2::invoke(budget,seed);
   case 3:return fused_part3::invoke(budget,seed);
   case 4:return fused_part4::invoke(budget,seed);
   default:return {};
 }
}
}

namespace horizon {
using namespace routing;
using U=uint64_t;
constexpr int W=64;
U bit(int i){return U(1)<<i;}
int fst(U b){return __builtin_ctzll(b);}
#define EACH(it,x,s) for(U it=(s),x=0; it && ((x=fst(it)),true); it&=it-1)
struct State{ U m; double v; int last,idx; };
struct Move{ U m; float val; int id; };
const double Scale=1e9;
const float BIG=1e8f;
float red[Max][Max];
double cost[Max][Max],rho[Max][Max];
struct Layer{
 int id[W],k;U mask,fresh,due,pred[W];
 U disabled[W];
 double charge[W][8][256],external[W];
 float incoming[W],delta[W],offset[W];
 void setup(int t,int *pos){
   EACH(it,b,mask){
     int i=id[b];U f=0;
     EACH(tt,c,mask)if(preds[i][id[c]])f|=bit(c);
     pred[b]=f;
     external[b]=0;
     for(int j=0;j<n;j++)if(Lo[j]>t)external[b]+=rho[i][j];
     for(int z=0;z<k;z++){
       auto q=charge[b][z]; q[0]=0;
       for(int d=1;d<256;d++){int c=z*8+fst(d);q[d]=q[d&(d-1)]+((mask&bit(c))?rho[i][id[c]]:0);}
     }
   }
 }
 inline double extra(int b,U x){
   auto &C=charge[b];double s=external[b];for(int z=0;z<k;z++,x>>=8)s+=C[z][(unsigned char)x];return s;
 }
}ly;
int pos[Max];U alive[Max],newbit[Max],due[Max];int slot[Max][W];
int colcount=0;
bool init(){
  U used=0;
  for(int t=0;t<n;t++){
    for(int i=0;i<n;i++)if(Lo[i]==t){
     if(used==~U(0))return false;
     pos[i]=fst(~used);used|=bit(pos[i]);colcount=max(colcount,pos[i]+1);
     newbit[t]|=bit(pos[i]);due[Hi[i]]|=bit(pos[i]);
    }
    alive[t]=used;
    for(int i=0;i<n;i++)if(Lo[i]<=t&&Hi[i]>=t)slot[t][pos[i]]=i;
    used&=~due[t];
  }
  return true;
}
void prepare(double H,double mu){
 Match ap(n+1);
 for(int i=0;i<n;i++){
   if(!Lo[i])ap.w[n][i]=0;
   if(Hi[i]==n-1)ap.w[i][n]=0;
   for(int j=0;j<n;j++)if(i!=j){
     if(!preds[i][j]&&Hi[j]>Lo[i]&&Lo[j]<=Hi[i]+1&&!(preds[j]&succs[i]).any()){
      auto z=arc[i][j];ap.w[i][j]=llround(Scale*(z.gain/H-z.risk/500000.));
     }
     rho[i][j]=preds[j][i]||Hi[i]<=Lo[j]?0:Scale*mu*invB*double(max(0LL,-flip(job[i],job[j])));
   }
 }
 ap.solve();
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)red[i][j]=cost[i][j]=ap.w[i][j]==-inf?BIG:-ap.w[i][j]-ap.u[i]-ap.v[j];
}
// Future visit probabilities conditional on crossing each state; no external paths.
namespace posterior {
using namespace routing;
struct Lyr{vector<int> idx; vector<double> kernel;double forward[64],back[64];};
Lyr layer[Max];
double theta[Max],u[Max],v[Max],e[Max][Max],beta[Max][Max];
float price[Max][W][W],base[Max][W],lookup[W][8][256];
double temp;
int variant=0;
double derivative(const vector<double>& x,vector<double> &g){
 double loss=0;
 for(int i=0;i<n;i++){u[i]=exp(clamp(-x[i]/temp,-80.,80.));loss+=x[i];}
 g.assign(n,1.);
 for(int t=0;t<n;t++){
  auto &s=layer[t];int l=s.idx.size();
  auto z=s.forward;fill_n(z,l,0.);
  if(!t){for(int j=0;j<l;j++)z[j]=e[n][s.idx[j]];}
  else{
   auto &a=layer[t-1];auto mat=s.kernel.data();
   for(int i=0;i<(int)a.idx.size();i++){
    double prev=a.forward[i];
    for(int j=0;j<l;j++)z[j]+=prev*mat[j];
    mat+=l;
   }
  }
  double sum=0;
  for(int j=0;j<l;j++)sum+=(z[j]*=u[s.idx[j]]);
  if(!(sum>1.e-200&&sum<1e200))return 1e60;
  loss+=temp*log(sum);
  for(int j=0;j<l;j++)z[j]/=sum;
 }
 double tmp[W];
 for(int t=n-1;t>=0;t--){
  auto &a=layer[t];auto y=a.back;int m=a.idx.size();
  if(t==n-1){for(int i=0;i<m;i++)y[i]=e[a.idx[i]][n];}
  else {
   auto &s=layer[t+1];auto p=s.kernel.data();int l=s.idx.size();
   for(int j=0;j<l;j++)tmp[j]=u[s.idx[j]]*s.back[j];
   for(int i=0;i<m;i++){double r=0;for(int j=0;j<l;j++)r+=tmp[j]*p[j];y[i]=r;p+=l;}
  }
  double sum=0;for(int i=0;i<m;i++)sum+=a.forward[i]*y[i];
  if(!(sum>1.e-200&&sum<1.e200))return 1.e60;
  if(t==n-1)loss+=temp*log(sum);
  for(int i=0;i<m;i++){y[i]/=sum;g[a.idx[i]]-=a.forward[i]*y[i];}
 }
 return loss;
}
void learn(double tau,int its){
 temp=tau;
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)e[i][j]=cost[i][j]>=BIG?0:exp(max(-120.,-cost[i][j]/temp));
 for(int t=0;t<n;t++){
  auto &s=layer[t];s.idx.clear();s.kernel.clear();
  EACH(it,b,alive[t])s.idx.push_back(slot[t][b]);
  if(t)for(int i:layer[t-1].idx)for(int j:s.idx)s.kernel.push_back(e[i][j]);
 }
 using Vec=vector<double>;
 Vec x(n),g,g1,p,z(n);
 struct Pair{Vec s,y;double a,b;};deque<Pair> mem;
 auto dot=[](const Vec&a,const Vec&b){return inner_product(a.begin(),a.end(),b.begin(),0.);};
 double loss=derivative(x,g),scale=temp;
 for(int it=0;it<its&&loss<1e50;it++){
   p=g;
   for(auto q=mem.rbegin();q!=mem.rend();++q){
    q->a=q->b*dot(q->s,p);for(int i=0;i<n;i++)p[i]-=q->a*q->y[i];
   }
   for(double&v:p)v*=scale;
   for(auto&q:mem){
     double a=q.a-q.b*dot(q.y,p);for(int i=0;i<n;i++)p[i]+=a*q.s[i];
   }
   double step=1,descent=dot(p,g),nv=0;
   if(descent<1e-6)break;
   while(step>1.e-7){
    for(int i=0;i<n;i++)z[i]=clamp(x[i]-p[i]*step,-60*temp,60*temp);
    nv=derivative(z,g1);
    if(nv<=loss-1e-5*descent*step)break;
    step*=.5;
   }
   if(step<=1.e-7)break;
   Pair q{Vec(n),Vec(n),0,0};
   for(int i=0;i<n;i++){q.s[i]=z[i]-x[i];q.y[i]=g1[i]-g[i];}
   double sy=dot(q.y,q.s);
   if(sy>1.e-12){
    q.b=1./sy;scale=sy/dot(q.y,q.y);
    mem.push_back(move(q));if(mem.size()>12)mem.pop_front();
   }
   swap(x,z);swap(g,g1);loss=nv;
 }
 if(derivative(x,g)>1.e50)throw runtime_error("conditioning");
 static float A[2][W][Max];
 memset(A,0,sizeof A);
 for(int t=n-1;t>=0;t--){
  auto&s=layer[t];auto a=A[t%2],b=A[1-t%2];
  for(int h=0;h<(int)s.idx.size();h++){
   int j=s.idx[h],r=pos[j];fill_n(a[r],n,0.f);
   if(t+1<n){
    auto&d=layer[t+1];double sum=0;
    for(int l=0;l<(int)d.idx.size();l++){int i=d.idx[l];sum+=e[j][i]*u[i]*d.back[l];}
    for(int l=0;l<(int)d.idx.size();l++){
     int i=d.idx[l];float prob=e[j][i]*u[i]*d.back[l]/max(1.e-80,sum);
     if(prob<1.e-10)continue;
     float *y=b[pos[i]];
     for(int k=0;k<n;k++)a[r][k]+=prob*y[k];
     a[r][i]+=prob*(variant==1?1:1-y[i]);
    }
   }
   base[t][r]=-temp*log(max(s.back[h],1.e-12));
   for(int i:s.idx){
    double q=clamp(double(a[r][i]),1.e-6,1.);
    double term=-x[i];
    if(variant!=2)term-=temp*log(q);
    price[t][r][pos[i]]=i==j?0:term;
   }
  }
 }
}
void start(int t){
 EACH(it,b,alive[t]){
  for(int a=0;a<ly.k;a++){
   auto r=lookup[b][a];r[0]=0;
   for(int v=1;v<256;v++)r[v]=r[v&(v-1)]+price[t][b][a*8+fst(v)];
  }
 }
}
inline double evalSuffix(int t,int b,U x){
 double u=base[t][b];for(int a=0;a<ly.k;a++,x>>=8)u+=lookup[b][a][(unsigned char)x];
 return u;
}
}

double score(Sol s){return s.bill<=capB?100.*(Q+s.arcs.gain)/(Q+100000LL*(n-1))*exp(-s.bill*invB-s.arcs.risk/500000.):0.;}
Seq best;
double high=-1;
void take(Seq p){Sol s=eval(p);if(s.bill<=capB&&score(s)>high){high=score(s);best=p;}}
struct Entry{int stamp=-1,uid;};
uint64_t mix(U x){x^=x>>29;x*=0xdaba0b6eb09322e3ULL;return x^(x>>31);}
long long expansions,ns;
bool run(int maxwidth,double h,double mu,double /* legacyWeight */,double end){
 prepare(h,mu);posterior::learn(Scale/n*posterior::temp,90);
 int hs=1;while(hs<maxwidth*3)hs*=2;
 if(hs>8388608)return false;
 vector<Entry>map(hs);vector<int>link(maxwidth);vector<int>uniq(maxwidth);vector<Move>next;next.reserve(maxwidth*4);vector<uint32_t>ptr;int offset[Max];ptr.reserve(n*maxwidth);
 vector<State>states{{0,0,n,-1}};
 double first=sec();
 for(int t=0;t<n;t++){
  if(sec()>end)return false;
  ly.mask=alive[t];ly.fresh=newbit[t];ly.due=due[t];ly.k=(colcount+7)/8;
  memcpy(ly.id,slot[t],sizeof ly.id);ly.setup(t,pos);posterior::start(t);next.clear();
  EACH(ia,bb,ly.mask)for(int h=0;h<ly.k;h++)for(int j=0;j<256;j++)posterior::lookup[bb][h][j]+=ly.charge[bb][h][j];
  int ng=0;
  for(int i=0;i<(int)states.size();i++){
    U x=states[i].m;
    int z=mix(x)&(hs-1);while(map[z].stamp==t&&states[map[z].uid].m!=x)z=(z+1)&(hs-1);
    if(map[z].stamp!=t)uniq[ng++]=z,link[i]=-1;else link[i]=map[z].uid;
    map[z]={t,i};
  }
  int upto=maxwidth;
  if(t>=10&&sec()-first>.02){
    double rate=expansions/(sec()-first);
    upto=max(80,min(maxwidth,int((end-sec())*rate*.85/(n-t))));
    upto=min(maxwidth,upto);
  }
  float cut=1e34f;
  for(int g=0;g<ng;g++){
   int i=map[uniq[g]].uid;U x=states[i].m|ly.fresh;U force=x&ly.due;if(force&(force-1))continue;
   U available=force?force:x;
   EACH(it,b,available){
     if(ly.pred[b]&x)continue;
     int j=ly.id[b],winner=i;U na=x^bit(b);
     double val=states[i].v+cost[states[i].last][j];
     for(int a=link[i];a>=0;a=link[a]){
       double nv=states[a].v+cost[states[a].last][j];
       if(nv<val)val=nv,winner=a;
     }
     double y=posterior::base[t][b]+ly.external[b];auto m=posterior::lookup[b];
     for(int h=0;h<ly.k;h++)y+=m[h][(unsigned char)(x>>(8*h))];
     float w=val+y;
     if(w<cut)next.push_back({na,w,int(winner*64+b)});
   }
   if(next.size()>size_t(3*upto)){
     nth_element(next.begin(),next.begin()+upto,next.end(),[](auto&a,auto&b){return a.val<b.val;});
     cut=next[upto].val;next.resize(upto);
   }
  }
  ns+=ng;
  expansions+=states.size();
  if(next.empty())return false;
  if((int)next.size()>upto){
   nth_element(next.begin(),next.begin()+upto,next.end(),[](auto &a,auto &b){return a.val<b.val;});
   next.resize(upto);
  }
  offset[t]=ptr.size();vector<State> other;other.reserve(next.size());
  for(auto &a:next){
   int i=a.id>>6,b=a.id&63;int j=ly.id[b];State&s=states[i];
   double v=s.v+cost[s.last][j]+ly.extra(b,a.m);
   ptr.push_back(((s.idx+1u)<<9)|j);
   other.push_back({a.m,v,j,int(other.size())});
  }
  states.swap(other);
 }
 for(auto &s:states){
  int i=s.idx;Seq path(n);for(int j=n-1;j>=0;j--){auto v=ptr[offset[j]+i];path[j]=v&511;i=int(v>>9)-1;}
  take(path);
 }
 return true;
}
}

#undef EACH
namespace horizon {
bool applies(){
 if(n<=64||!init())return false;
 __int128 worst=fixedBill;
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
  I64 d=job[i].tok*job[j].fee,u=job[j].tok*job[i].fee;
  worst+=preds[j][i]||Hi[i]<=Lo[j]?d:preds[i][j]||Hi[j]<=Lo[i]?u:max(d,u);
 }
 return worst<=capB;
}
void candidate(double limit){
 int width=40000;
 posterior::variant=0;posterior::temp=.085;
 try{
   run(600,max(1.,Q+65000.*(n-1)),1,0,min(.66,limit*.22));
   if(best.empty())return;
   double H=max(1,Q+eval(best).arcs.gain);
   posterior::temp=.085;
   if(sec()+.40<limit)run(width,H,1,0,limit);
 }catch(const exception& e){cerr<<"horizon "<<e.what()<<"\n";}
}
}

// Free-window variant, needs the Astra routing namespace. C++17.
namespace gap16 {
using namespace routing;
struct Gap {
 static constexpr int M=Max+1;
 struct Route{
   int p[M]; // 0 dummy, 1..n jobs
   int e; // broken after p[e]
   bitset<M> lock; // keep these newly assigned outgoing arcs
   Sol val; // one arc missing
   double sc;
   int next(int i)const{return p[(i==n)?0:i+1];}
 };
 struct Step{
   int parent,l,r; Sol v; double key; int a,b;
   bool operator<(const Step& z) const{return key>z.key;}
 };
 double w[M][M],u[M],v[M],H;
 int seen[M][M]={},stamp=0;
 Load sum[M]; Seq best; Sol ans;
 double saved=0;
 long long checks=0,states=0,changes=0;
 int depth=0;
 double eta;
 std::mt19937_64 rnd;
 double val(Sol z)const{
   return log(max(1e-200, double(Q+z.arcs.gain))) - z.arcs.risk/500000. - z.bill*invB;
 }
 void balance(){
   H=max(1,Q+ans.arcs.gain);
   for(int i=0;i<=n;i++){
     u[i]=v[i]=0;
     for(int j=0;j<=n;j++)w[i][j]=i==j?-1e15:arc[i][j].gain-H*arc[i][j].risk/500000.;
   }
   double y[M];
   for(int k=0;k<20;k++){
     fill_n(y,n+1,-1e15);
     for(int i=0;i<=n;i++){
       double m=-1e15;
       for(int j=0;j<=n;j++)m=max(m,w[i][j]-v[j]);
       u[i]=.5*(u[i]+m);
       for(int j=0;j<=n;j++)y[j]=max(y[j],w[i][j]-u[i]);
     }
     for(int j=0;j<=n;j++)v[j]=.5*(v[j]+y[j]);
   }
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)w[i][j]-=u[i]+v[j];
 }
 void apply(const Route& x,const Step& t,Route& y)const{
   int e=x.e,l=t.l,r=t.r; // removes jobs after cuts l to r
   memcpy(y.p,x.p,(n+1)*sizeof(int));
   if(l>e){
     y.e=r; memcpy(y.p+e+1,x.p+l+1,(r-l)*sizeof(int));
     memcpy(y.p+e+r-l+1,x.p+e+1,(l-e)*sizeof(int));
   }else{
     y.e=l; memcpy(y.p+l+1,x.p+r+1,(e-r)*sizeof(int));
     memcpy(y.p+l+1+(e-r),x.p+l+1,(r-l)*sizeof(int));
   }
   y.val=t.v; y.lock=x.lock; y.lock[x.p[e]]=1;y.lock[x.p[r]]=1;
   y.sc=t.key;
 }
 void expand(const Route& x,int id,int k,vector<Step>& all,int d,double noise){
   ++states;
   int e=x.e,a=x.p[e],b=x.next(e);
   pair<double,int> A[M],B[M]; int m=0;
   sum[0]={};
   for(int c=0;c<=n;c++){
     int h=x.p[c],j=x.next(c);
     if(c) sum[c]=sum[c-1]+job[h];
     if(c==e||x.lock[h])continue;
     double cut=w[h][j];
     A[m]={cut-w[a][j],c};B[m]={cut-w[h][b],c};m++;
   }
   if(m>k){
     nth_element(A,A+k,A+m);nth_element(B,B+k,B+m);
     m=k;
   }
   for(int i=0;i<m;i++){
     int l=A[i].second; int h=x.p[l],j=x.next(l);
     auto dl=arc[a][j]-arc[h][j];
     int rlo=l+1,rhi=l<e?e:n+1;
     for(int o=0;o<m;o++){
       int r=B[o].second;
       if(r<rlo||r>=rhi)continue;
       ++checks;
       int t=x.p[r],z=x.next(r);
       Load block=sum[r]-sum[l];
       I64 diff= l<e?flip(block,sum[e]-sum[r]):flip(sum[l]-sum[e],block);
       auto D=dl+arc[t][b]-arc[t][z];
       Sol y{x.val.bill+diff,x.val.arcs+D};
       auto cl=y.arcs+arc[h][z];
       Sol fin{y.bill,cl};
       double close=cl.gain-ans.arcs.gain-H*((cl.risk-ans.arcs.risk)/500000.+(fin.bill-ans.bill)*invB);
       if(close>0&&fin.bill<=capB&&val(fin)>saved+1e-14){
         Route test;apply(x,{id,l,r,y,0,h,z},test);
         best.assign(test.p+1,test.p+1+n);ans=fin;saved=val(ans);depth=d;changes++;
         Sol check=eval(best);assert(check.bill==ans.bill&&check.arcs.gain==ans.arcs.gain&&check.arcs.risk==ans.arcs.risk);
       }
       double challenge=y.arcs.gain-ans.arcs.gain-H*((y.arcs.risk-ans.arcs.risk)/500000.+eta*(y.bill-ans.bill)*invB)+u[h]+v[z];
       if(challenge>=-30000.)all.push_back({id,l,r,y,challenge+noise*(double(rnd()>>11)*0x1p-53-.5),h,z});
     }
   }
 }
 void run(int width,int k,int D,double noise,double deadline){
   balance();eta=ans.bill>capB*.998?12.:1.;
   Route root{};root.p[0]=n;copy(best.begin(),best.end(),root.p+1);
   vector<Route> wave(n+1),next;vector<Step> neighbors; 
   for(int e=0;e<=n;e++){
     wave[e]=root; auto& x=wave[e]; x.e=e; x.val={ans.bill,ans.arcs-arc[x.p[e]][x.next(e)]};
   }
   for(int d=1;d<=D&&!wave.empty();d++){
     neighbors.clear();
     for(int i=0;i<(int)wave.size();i++){
       if((i&31)==0&&sec()>deadline)return;
       expand(wave[i],i,k,neighbors,d,noise);
     }
     int count=min<int>(neighbors.size(),4*width);
     if(count<(int)neighbors.size())nth_element(neighbors.begin(),neighbors.begin()+count,neighbors.end());
     sort(neighbors.begin(),neighbors.begin()+count);
     next.clear();++stamp;
     for(int i=0;i<count&&int(next.size())<width;i++){
       auto& t=neighbors[i];if(seen[t.a][t.b]==stamp)continue;
       seen[t.a][t.b]=stamp;next.emplace_back();apply(wave[t.parent],t,next.back());
     }
     wave.swap(next);
   }
 }
 Seq improve(Seq p,double deadline,unsigned long long seed){
   best=p;ans=eval(p);if(!freeRun||ans.bill>capB||n<4||Q+ans.arcs.gain<=0)return best;
   saved=val(ans);rnd.seed(seed);int trial=0;
   while(sec()<deadline-.004&&trial<3){
     double noise=trial?(1000.+(rnd()%12000)):0;
     run(320,trial?14+rnd()%24:20,min(22,n/2),noise,deadline-.003);
     trial++;
   }
   return best;
 }
};
}

// Discrete path with one open bond. For each adjacent block transposition
// that crosses the gap, any of the three new boundaries can be the next gap.
namespace relay16 {
using namespace routing;
constexpr int M=Max+1;
struct Path {
 int a[M],e;bitset<M> lock;
 Sol full;
};
struct Move{
 double key;int parent,l,m,r,pos,edge;
 Sol v;
 bool operator<(const Move& b)const{return key>b.key;}
};
struct Relay{
 double w[M][M],u[M],v[M],base,H,price;
 Seq best;
 Sol ans;
 mt19937 rng;
 Load pref[M];
 int idx[M],fw[M],bw[M];
 int stamp=0,seen[M][M]{};
 long long moves=0,proposals=0,changes=0;
 int depth=0;
 double val(Sol s){return log(max(1,Q+s.arcs.gain))-s.arcs.risk/500000.-s.bill*invB;}
 double evalArc(int a,int b){return arc[a][b].gain-H*arc[a][b].risk/500000.;}
 void init(){
   H=max(1,Q+ans.arcs.gain);price=H*invB;
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
     bool ok=i==n?j!=n&&Lo[j]==0:j==n?Hi[i]==n-1:
       i!=j&&Lo[i]+1<=Hi[j]&&Hi[i]+1>=Lo[j]&&!preds[i][j]&&(preds[j]&succs[i]).none();
     w[i][j]=ok?evalArc(i,j):-1.e10;
   }
   for(int rep=0;rep<16;rep++){
     double y[M];fill_n(y,n+1,-1e12);
     for(int i=0;i<=n;i++){
       double z=-1e12;
       for(int j=0;j<=n;j++)z=max(z,w[i][j]-v[j]);
       u[i]=.5*(u[i]+z);
       for(int j=0;j<=n;j++)y[j]=max(y[j],w[i][j]-u[i]);
     }
     for(int j=0;j<=n;j++)v[j]=.5*(v[j]+y[j]);
   }
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)w[i][j]-=u[i]+v[j];
 }
 void apply(const Path &x,const Move&t,Path& y){
   y=x;
   int l=t.l,m=t.m,r=t.r;
   copy(x.a+m+1,x.a+r+1,y.a+l+1);
   copy(x.a+l+1,x.a+m+1,y.a+l+r-m+1);
   y.full=t.v;y.e=t.pos;
   for(int h:{l,l+r-m,r})if(h!=y.e)y.lock[y.a[h]]=1;
 }
 template<bool audit> void expand(const Path& x,int id,int d,double noise,vector<Move>& out){
    int e=x.e;auto a=x.a;
    for(int i=1;i<=n;i++){
       int j=a[i];idx[j]=i;fw[i]=Hi[j]+1-i;bw[i]=i-Lo[j]-1;
       pref[i]=pref[i-1]+job[j];
    }
    int crossRight[M],crossLeft[M];fill_n(crossRight,n+1,n+1);fill_n(crossLeft,n+1,0);
    for(int j=0;j<n;j++)for(int h:post[j]){
       if(idx[j]>e)crossRight[idx[h]]=min(crossRight[idx[h]],idx[j]);
       if(idx[h]<=e)crossLeft[idx[j]]=max(crossLeft[idx[j]],idx[h]);

    }
    auto emit=[&](int l,int m,int r){
       if(x.lock[a[l]]||x.lock[a[m]]||x.lock[a[r]])return;
       int A=a[l],B=a[l+1],C=a[m],D=a[m+1],E=a[r],F=a[r+1];
       auto v=x.full;
       v.arcs=v.arcs-arc[A][B]-arc[C][D]-arc[E][F]+arc[A][D]+arc[E][B]+arc[C][F];
       if(!flat)v.bill+=flip(pref[m]-pref[l],pref[r]-pref[m]);
       ++moves;
       double diff=v.arcs.gain-ans.arcs.gain-H*(v.arcs.risk-ans.arcs.risk)/500000.-price*(v.bill-ans.bill);
       if(audit||(diff>0&&v.bill<=capB&&val(v)>base+1e-14)){
          Path y;apply(x,{0,id,l,m,r,l,0,v},y);
          Seq p(y.a+1,y.a+1+n);Sol z=eval(p);
          if(z.bill!=v.bill||z.arcs.gain!=v.arcs.gain||z.arcs.risk!=v.arcs.risk)throw logic_error("illegal shift");
          if(v.bill<=capB&&val(v)>base+1e-14){base=val(v);ans=v;best=move(p);depth=d;changes++;}
       }
       double q=diff-price*max(0LL,v.bill-capB)*15;
       double b[3]={w[A][D],w[E][B],w[C][F]};
       int gap[3]={l,l+r-m,r};
       // Defer the worst new boundary. The other two stay fixed down this branch.
       int h=min_element(b,b+3)-b;
       if(q-b[h] < -45000)return;
       int edge=h==0?A*M+D:h==1?E*M+B:C*M+F;
       double z=q-b[h]+noise*(rng()*0x1p-32-.5);
       out.push_back({z,id,l,m,r,gap[h],edge,v});++proposals;
    };
    int limit=n;
    for(int m=e+1;m<n;m++){
       limit=min(limit,fw[m]);
       if(!limit)break;
       for(int r=m+1;r<=n&&r<=m+limit;r++){
           if(bw[r]<m-e||crossRight[r]<=m)break;
           emit(e,m,r);
       }
    }
    limit=n;
    for(int m=e-1;m>0;m--){
       limit=min(limit,bw[m+1]);if(!limit)break;
       for(int l=m-1;l>=0&&l>=m-limit;l--){
          if(fw[l+1]<e-m||crossLeft[l+1]>m)break;
          emit(l,m,e);
       }
    }
 }
 Seq run(Seq p,double deadline,unsigned seed,int width=256,int D=24){
    ans=eval(p);best=p;base=val(ans);rng.seed(seed);
    if(n<3||ans.bill>capB||Q+ans.arcs.gain<=0)return p;
    init();
    for(int round=0;round<10&&sec()<deadline-.003;round++){
      Path start{};start.a[0]=start.a[n+1]=n;start.full=ans;copy(best.begin(),best.end(),start.a+1);
      vector<Path> wave(n+1,start),next;for(int i=0;i<=n;i++)wave[i].e=i;
      vector<Move> opts;
      for(int d=1;d<=D&&!wave.empty();d++){
         opts.clear();
         for(int i=0;i<int(wave.size());i++){
            if((i%8==0)&&sec()>deadline-.003)return best;
            expand<false>(wave[i],i,d,round?5000+2500*round:0,opts);
            if(opts.size()>100000){nth_element(opts.begin(),opts.begin()+width*6,opts.end());opts.resize(width*6);}
         }
         int k=min(int(opts.size()),width*6);
         if(k<int(opts.size()))nth_element(opts.begin(),opts.begin()+k,opts.end());
         sort(opts.begin(),opts.begin()+k);
         next.clear();stamp++;
         for(int i=0;i<k&&int(next.size())<width;i++){
            auto&t=opts[i];int &s=seen[t.edge/M][t.edge%M];if(s==stamp)continue;s=stamp;
            next.emplace_back();apply(wave[t.parent],t,next.back());
         }
         wave.swap(next);
      }
    }
    return best;
 }
};
}


// Build a restricted ideal DAG from minimum possible cost of reversing
// each Smith pair. No fixed rank-distance cut is used.
namespace weighted {
using namespace routing;
using Mask=bitset<Max>;
struct Stop{};
struct Node{
    Mask used,ready;
    uint64_t hash=0;
    I64 tokens=0;
    int from=0,to=0,parent=-1;
};
struct Edge{I64 cost;int to,job;};
struct Value{
    double score=-1e90;
    I64 bill=0;
    int arg=-1;
};
struct Model{
    I64 forced[Max][Max]{};
    I64 smithLower=0,chosen=0;
    uint64_t salt[Max];
    Seq base,answer;
    Mask earlier[Max],freeWith[Max],past[Max];
    Seq effects[Max];
    Mask near[Max];
    double end,best=-1e90,H=1.,wRisk,price=0;
    vector<Node> nodes;
    vector<Edge> edges;
    vector<Value> value;
    long long count=0,estimate=0,steps=0,passes=0,feasible=0,turns=0;
    int bound;
    void check(){if(sec()>end)throw Stop();}
    void prices(){
        Seq order=topo;
        stable_sort(order.begin(),order.end(),[](int x,int y){return flip(job[x],job[y])>0;});
        I64 tok=0;
        smithLower=fixedBill;
        for(int i:order)smithLower+=tok*job[i].fee,tok+=job[i].tok;
        for(int t=0;t<n;t++)for(int z=t+1;z<n;z++){
            int i=order[t],j=order[z];
            I64 s=flip(job[i],job[j]);
            for(int k=t+1;k<z;++k)s+=min(flip(job[i],job[order[k]]),flip(job[order[k]],job[j]));
            forced[i][j]=forced[j][i]=s;
        }
    }
    void enumerate(Mask rem,int size){
        for(int x=rem._Find_first();x<n;x=rem._Find_next(x)){
            ++count;estimate+=size;
            if(estimate>bound)return;
            enumerate(rem&freeWith[x],size+1);
            if(estimate>bound)return;
        }
    }
    bool ordering(I64 maxDelta){
        check();Mask all;
        for(int i=0;i<n;i++){
            int x=base[i];
            earlier[x]=preds[x];
            for(int j=i-1;j>=0;--j){
                int y=base[j];
                if(forced[x][y]>maxDelta||Hi[y]<=Lo[x]||earlier[x][y]){
                    earlier[x]|=earlier[y];
                    earlier[x].set(y);
                }
            }
            all.set(x);
        }
        for(int i=0;i<n;i++){
            freeWith[i].reset();
            for(int j=i+1;j<n;j++)if(!earlier[i][j]&&!earlier[j][i])freeWith[i].set(j);
        }
        estimate=count=0;
        enumerate(all,1);
        return estimate<=bound;
    }
    void normalize(){
        // A local cost unit is the reversal cost to the ceil(log2 n)-th
        // closest task. Each pair is rescaled using both units.
        I64 scale[Max];
        for(int i=0;i<n;i++){
            auto v=vector<I64>(forced[i],forced[i]+n);
            sort(v.begin(),v.end());
            scale[i]=max(1LL,v[min(n-1,int(ceil(log2(max(2,n)))))]);
        }
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            double d=forced[i][j]*1.e6/sqrt(double(scale[i])*scale[j]);
            forced[i][j]=forced[j][i]=llround(min(1.e17,d));
        }
    }
    void prepare(int lim){
        bound=lim;
        vector<I64> scale{-1};
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)scale.push_back(forced[i][j]);
        sort(scale.begin(),scale.end());
        scale.erase(unique(scale.begin(),scale.end()),scale.end());
        int low=0,high=int(scale.size());
        while(low+1<high){
            int mid=(low+high)/2;
            if(ordering(scale[mid]))low=mid;else high=mid;
        }
        chosen=scale[low];
        if(!ordering(chosen))throw Stop();
    }
    void graph(){
        mt19937_64 rng(831135);
        for(int i=0;i<n;i++)salt[i]=rng();
        for(int i=0;i<n;i++)effects[i].clear(),past[i].reset();
        Node first;
        for(int i=0;i<n;i++){
            int x=base[i];Mask covered;
            if(earlier[x].none())first.ready.set(x);
            for(int j=i-1;j>=0;j--){
                int y=base[j];
                if(earlier[x][y]&&!covered[y]){
                    effects[y].push_back(x);covered|=earlier[y];
                }
            }
            for(int j=Hi[i];j<n;j++)past[j].set(i);
        }
        vector<Node>().swap(nodes);nodes.reserve(count+1);
        vector<Edge>().swap(edges);edges.reserve(estimate+1);
        nodes.push_back(first);edges.push_back({0,0,n});
        unordered_map<uint64_t,int> table;
        table.reserve(count+1);
        for(int i=0;i<int(nodes.size());++i){
            if((i&1023)==0)check();
            Node& v=nodes[i];
            int depth=v.used.count();
            v.from=edges.size();
            for(int x=v.ready._Find_first();x<n;x=v.ready._Find_next(x)){
                if(Lo[x]>depth||Hi[x]<depth)continue;
                Mask used=v.used;used.set(x);
                if((past[depth]&~used).any())continue;
                uint64_t h=v.hash^salt[x];
                auto pos=table.try_emplace(h,-1).first;
                int dest=pos->second;
                while(dest>=0&&nodes[dest].used!=used)dest=nodes[dest].parent;
                if(dest<0){
                    Node z;
                    z.parent=pos->second;dest=pos->second=nodes.size();
                    z.used=used;z.hash=h;z.tokens=v.tokens+job[x].tok;
                    z.ready=v.ready;z.ready.reset(x);
                    for(int y:effects[x])if((earlier[y]&~used).none())z.ready.set(y);
                    if(int(nodes.size())>count)throw logic_error("antichain count");
                    nodes.push_back(z);
                }
                edges.push_back({v.tokens*job[x].fee,dest,x});
            }
            v.to=edges.size();
        }
        if(int(edges.size())>estimate+1)throw logic_error("incoming count");
        value.resize(edges.size());
        for(auto e:edges)turns+=nodes[e.to].to-nodes[e.to].from;
    }
    double score(const Sol& s)const{
        return log(max(1.,double(Q+s.arcs.gain)))-s.arcs.risk/500000.-s.bill*invB;
    }
    void accept(const Seq& p){
        auto s=eval(p);if(s.bill>capB)return;
        ++feasible;
        if(score(s)>best)best=score(s),answer=p;
    }
    I64 pricePath(double mu){
        check();++passes;
        double w=H*invB*mu;
        for(int i=int(edges.size())-1;i>=0;i--){
            int x=edges[i].job;
            auto& v=nodes[edges[i].to];
            Value z;
            if(v.from==v.to){
                if(int(v.used.count())==n)z.score=0;
            }else{
                for(int j=v.from;j<v.to;j++){
                    Link add=arc[x][edges[j].job];
                    double val=value[j].score+add.gain-wRisk*add.risk;
                    if(val>z.score)z={val,value[j].bill,j};
                }
            }
            z.bill+=edges[i].cost;
            z.score-=w*edges[i].cost;
            value[i]=z;
        }
        steps+=turns;
        auto s=value[0];
        if(s.score<-1e80)throw Stop();
        if(s.bill+fixedBill<=capB){
            Seq p;
            for(int i=s.arg;i>=0;i=value[i].arg)p.push_back(edges[i].job);
            auto real=eval(p);
            if(real.bill!=s.bill+fixedBill||int(p.size())!=n)throw runtime_error("bill or route mismatch");
            accept(p);
        }
        return s.bill+fixedBill;
    }
    void adapt(){
        wRisk=H/500000.;
        double low=1,high=1;
        if(pricePath(low)>capB){
            high=2;
            while(pricePath(high)>capB&&high<65536)low=high,high*=2;
            for(int round=0;round<13;round++){
                double mid=(low+high)*.5;
                if(pricePath(mid)>capB)low=mid;
                else high=mid;
            }
        }
        price=high;pricePath(high);
    }
    void bundle(){
        wRisk=H/500000.;
        auto s=eval(answer);
        double unit=H*invB;
        I64 a=s.bill,b=pricePath(1);
        price=1;
        if(b<=capB)return;
        double X=s.arcs.gain-wRisk*s.arcs.risk;
        double Y=value[0].score+(b-fixedBill)*unit;
        for(int k=0;k<15&&a<b;k++){
            double u=max(unit,(Y-X)/(b-a));
            double mu=u/unit;
            I64 c=pricePath(mu);
            price=mu;
            double Z=value[0].score+(c-fixedBill)*u;
            if(Z-X-u*(c-a)<1e-5)break;
            if(c<=capB)a=c,X=Z;
            else b=c,Y=Z;
        }
    }
    void solve(const Seq& parent,double limit,int capacity,bool local=false){
        end=limit;base=parent;
        if(int(parent.size())!=n)throw logic_error("bad parent");
        accept(parent);if(answer.empty())throw logic_error("invalid parent");
        try{
            prices();if(local)normalize();prepare(capacity);graph();
            H=max(1,Q+eval(base).arcs.gain);
            bundle();
        }catch(Stop&){}
    }
};
}


// Unordered binary partition chart on intervals of a legal route.
// The directed link, precedence, window and cross-bill changes are exact.
// Filtering by the scalar merit function is heuristic.
namespace restore {
using namespace routing;
struct Label{
    I64 bill;
    Link delta;
    int left,right;
    short first,last,lo,hi;
};
struct Proposal{
    Label x;
    double merit;
    bool operator<(const Proposal& y)const{return merit>y.merit;}
};
struct Range{int start=0,count=0;};
struct Expired{};
struct Chart{
    mt19937_64 rng;
    int loc[Max],cross[Max][Max];
    Load sums[Max];
    Range cell[Max][Max];
    Seq p,next;
    Sol current;
    double q0,wBill,wRisk,timeLimit,record,incident;
    int mode,width;
    long long expansions=0,composed=0,alternative=0,saved=0,charts=0,changes=0;
    long long maxKept=0;
    vector<Label> bank;
    vector<Proposal> offers;
    explicit Chart(uint64_t seed):rng(seed){}
    void updateParent(const Seq& base){
        p=base;next=base;
        current=eval(base);
        if(current.bill>capB)throw runtime_error("bad parent");
        q0=Q+current.arcs.gain;
        wRisk=q0/500000.;
        sums[0]={};
        for(int a=0;a<n;++a)loc[p[a]]=a,sums[a+1]=sums[a]+job[p[a]];
        // cross[k][r] = latest rank below k pointing into [k,r).
        // It suffices to account for direct edges across a contiguous cut.
        for(int k=1;k<n;k++){
            int latest=-1;
            for(int t=k;t<n;t++){
                for(int u:pre[p[t]])if(loc[u]<k)latest=max(latest,loc[u]);
                cross[k][t+1]=latest;
            }
        }
    }
    int leaf(int a,int b)const{return -1-a*Max-b;}
    void restoreOne(int id){
        if(id>=0){
            const auto& y=bank[id];
            restoreOne(y.left);restoreOne(y.right);
        }else{
            int a=(-1-id)/Max,b=(-1-id)%Max;
            next.insert(next.end(),p.begin()+a,p.begin()+b);
        }
    }
    void restoreBoth(const Label& x,int a,int b){
        next.assign(p.begin(),p.begin()+a);
        restoreOne(x.left);restoreOne(x.right);
        next.insert(next.end(),p.begin()+b,p.end());
    }
// Internal methods of Chart. Replacements [a,b) must leave one unchanged task
// before the next replacement, which makes all cross-boundary deltas additive.
struct Move {
    Label x;
    Link change;
    int a,b,to;
    double value;
};
struct Line {
    double value;
    I64 bill;
    Link delta;
};
struct Path {
    Line data;
    int parent,id;
};
vector<Move> moves;
vector<int> out[Max];
Line suffix[Max];
int choice[Max];
I64 minimum[Max];
int lowerGain[Max],upperGain[Max];
bool collect=false;
long long combinations=0,totalMoves=0,packingGain=0,packedActions=0;
void append(const Label& x,int a,int b,Link border){
    if(moves.size()>=250000||p[a]==x.first||p[b-1]==x.last)return;
    Link change=x.delta+border;
    if(x.bill>=0&&change.gain<=0&&change.risk>=0)return;
    moves.push_back({x,change,a,b,min(n,b+1),change.gain-wRisk*change.risk-q0*x.bill*invB});
}
double logscore(const Line& u){
    return log1p(u.delta.gain/q0)-u.delta.risk/500000.-u.bill*invB;
}
void materialize(Seq ids,const Line& u){
    if(current.bill+u.bill>capB||logscore(u)<=record+1e-14)return;
    record=logscore(u);++packingGain;
    next.clear();int t=0;
    for(int id:ids){
        auto& m=moves[id];
        next.insert(next.end(),p.begin()+t,p.begin()+m.a);
        restoreOne(m.x.left);restoreOne(m.x.right);
        t=m.b;
    }
    next.insert(next.end(),p.begin()+t,p.end());
    packedActions+=ids.size();
}
double lag(double mu,const Line& u){return u.value-mu*u.bill;}
I64 optimize(double mu){
    suffix[n]={};
    for(int i=n-1;i>=0;--i){
        auto& best=suffix[i];
        best=suffix[i+1];choice[i]=-1;
        for(int j:out[i]){
            const auto& m=moves[j];const auto& z=suffix[m.to];
            Line v{m.value+z.value,m.x.bill+z.bill,m.change+z.delta};
            if(lag(mu,v)>lag(mu,best))best=v,choice[i]=j;
        }
    }
    if(suffix[0].bill+current.bill<=capB&&logscore(suffix[0])>record){
        Seq ids;
        for(int i=0;i<n;){
            int j=choice[i];
            if(j<0){++i;continue;}
            ids.push_back(j);i=moves[j].to;
        }
        materialize(ids,suffix[0]);
    }
    return suffix[0].bill;
}
double packingPrice=0;
void pack(){
    if(moves.empty()||q0<=0)return;
    for(int i=0;i<n;++i)out[i].clear();
    sort(moves.begin(),moves.end(),[](const Move& i,const Move& j){
        return tie(i.a,i.b,i.change.gain,i.change.risk,i.x.bill)
             < tie(j.a,j.b,j.change.gain,j.change.risk,j.x.bill);
    });
    moves.erase(unique(moves.begin(),moves.end(),[](const Move& i,const Move& j){
        return tie(i.a,i.b,i.change.gain,i.change.risk,i.x.bill)
            == tie(j.a,j.b,j.change.gain,j.change.risk,j.x.bill);
    }),moves.end());
    totalMoves+=moves.size();
    for(int i=0;i<int(moves.size());++i)out[moves[i].a].push_back(i);
    I64 allowance=capB-current.bill;
    double l=0,h=q0*invB;
    if(optimize(0)>allowance){
        while(optimize(h)>allowance){
            l=h;h*=2;
            if(sec()>timeLimit)throw Expired();
        }
        for(int rep=0;rep<18;++rep){
            if(optimize((l+h)*.5)>allowance)l=(l+h)*.5;else h=(l+h)*.5;
            if(sec()>timeLimit)throw Expired();
        }
    }else h=0;
    optimize(h);packingPrice=h;
    // Exact suffix minimum bill; the gain interval is conservative.
    minimum[n]=lowerGain[n]=upperGain[n]=0;
    for(int i=n-1;i>=0;--i){
        minimum[i]=minimum[i+1];lowerGain[i]=lowerGain[i+1];upperGain[i]=upperGain[i+1];
        for(int j:out[i]){
            const auto& m=moves[j];
            minimum[i]=min(minimum[i],minimum[m.to]+m.x.bill);
            lowerGain[i]=min(lowerGain[i],lowerGain[m.to]+m.change.gain);
            upperGain[i]=max(upperGain[i],upperGain[m.to]+m.change.gain);
        }
    }
    vector<Path> accepted;
    vector<vector<Path>> pool(n+1);
    pool[0].push_back({{},-1,-1});
    int queued=1;
    for(int i=0;i<=n;++i){
        if(queued>350000||sec()>timeLimit)throw Expired();
        auto& row=pool[i];
        sort(row.begin(),row.end(),[](const Path& a,const Path& b){
            if(a.data.bill!=b.data.bill)return a.data.bill<b.data.bill;
            return a.data.value>b.data.value;
        });
        queued-=row.size();
        // For any suffix gain, log score differences of two labels are
        // monotone in that gain. Compare at both endpoints.
        map<double,double> alive;
        vector<Path> kept;
        for(const auto& x:row){
            auto v=x.data;
            double reg=v.delta.risk/500000.+v.bill*invB;
            double lo=log(max(1e-9,q0+v.delta.gain+lowerGain[i]))-reg;
            double hi=log(max(1e-9,q0+v.delta.gain+upperGain[i]))-reg;
            auto at=alive.lower_bound(lo);
            if(at!=alive.end()&&at->second>=hi)continue;
            while(at!=alive.begin()&&prev(at)->second<=hi)alive.erase(prev(at));
            alive[lo]=hi;
            kept.push_back(x);
        }
        vector<Path>().swap(row);
        if(i==n){
            for(auto& x:kept)if(logscore(x.data)>record+1e-14){
                Seq ids;
                for(Path z=x;z.parent>=0;z=accepted[z.parent])if(z.id>=0)ids.push_back(z.id);
                reverse(ids.begin(),ids.end());
                materialize(ids,x.data);
            }
            break;
        }
        if(kept.size()>192){
            auto cmp=[&](const Path& x,const Path& y){return lag(h,x.data)>lag(h,y.data);};
            nth_element(kept.begin(),kept.begin()+192,kept.end(),cmp);
            kept.resize(192);
        }
        for(const auto& x:kept){
            int parent=accepted.size();accepted.push_back(x);
            auto add=[&](int to,int id,Line v){
                if(v.bill+minimum[to]>allowance)return;
                if(lag(h,v)+lag(h,suffix[to])+h*allowance+1e-6<q0*record)return;
                pool[to].push_back({v,parent,id});++queued;
            };
            add(i+1,-1,x.data);
            for(int id:out[i]){
                ++combinations;
                const auto& m=moves[id];
                add(m.to,id,{x.data.value+m.value,x.data.bill+m.x.bill,x.data.delta+m.change});
            }
            if(queued>350000)throw Expired();
        }
    }
}

    void submit(const Label& x,int a,int b){
        int left=a?p[a-1]:n,right=b<n?p[b]:n;
        Link border=arc[left][x.first]+arc[x.last][right]-arc[left][p[a]]-arc[p[b-1]][right];
        double merit=x.delta.gain-wRisk*x.delta.risk-wBill*x.bill;
        // Every proposed interval is also a complete candidate when put
        // back into the parent at the same rank.
        if(collect&&x.lo<=a&&a<=x.hi)append(x,a,b,border);
        if(q0>0&&x.lo<=a&&a<=x.hi&&current.bill+x.bill<=capB){
            Link z=x.delta+border;
            double relative=z.gain/max(1.,q0),extra=z.risk/500000.+x.bill*invB;
            if(relative-extra>record){
                double gain=log1p(relative)-extra;
                if(gain>record+1e-14){
                    record=gain;
                    restoreBoth(x,a,b);
                    ++saved;
                }
            }
        }
        merit+=incident*(border.gain-wRisk*border.risk);
        offers.push_back({x,merit});
    }
    void pairLabels(Range A,Range B,int lenA,int a,int b,int k,I64 added){
        Link old=arc[p[k-1]][p[k]];
        for(int i=A.start;i<A.start+A.count;++i){
            const Label& x=bank[i];
            for(int j=B.start;j<B.start+B.count;++j){
                const Label& y=bank[j];
                ++expansions;
                int lo=max(int(x.lo),y.lo-lenA),hi=min(int(x.hi),y.hi-lenA);
                if(lo>hi)continue;
                ++composed;
                submit({x.bill+y.bill+added,x.delta+y.delta+arc[x.last][y.first]-old,
                        i,j,x.first,y.last,short(lo),short(hi)},a,b);
            }
        }
    }
    Range visit(int a,int b){
        auto& q=cell[a][b];
        if(q.count)return q;
        if((++alternative&255)==0&&sec()>timeLimit)throw Expired();
        int len=b-a,split[Max],m=0;
        auto add=[&](int k){
            if(k<=a||k>=b)return;
            for(int i=0;i<m;++i)if(k==split[i])return;
            split[m++]=k;
        };
        if(len<=5||mode==4||mode==5){
            for(int k=a+1;k<b;k++)add(k);
        }else{
            if(mode==2||mode==3)add(a+1),add(b-1);
            int pad=len/5;
            if(mode==0||mode==3){
                int pos=a+1+int(rng()%(len-1));
                add(pos);
            }else{
                for(int rep=0;rep<(mode==1?3:1);++rep)
                    add(a+pad+1+rng()%(len-2*pad-1));
            }
        }
        for(int z=0;z<m;z++)visit(a,split[z]),visit(split[z],b);
        offers.clear();
        for(int z=0;z<m;++z){
            int k=split[z];
            auto A=cell[a][k],B=cell[k][b];
            pairLabels(A,B,k-a,a,b,k,0);
            if(cross[k][b]<a){
                Load u=sums[k]-sums[a],v=sums[b]-sums[k];
                I64 diff=v.tok*u.fee-u.tok*v.fee;
                pairLabels(B,A,b-k,a,b,k,diff);
            }
        }
        // The unchanged fragment is retained even if its scalar value is poor.
        int lo=0,hi=n-len;
        for(int j=a;j<b;++j){
            lo=max(lo,Lo[p[j]]-j+a);
            hi=min(hi,Hi[p[j]]-j+a);
        }
        q=Range{int(bank.size()),1};
        bank.push_back({0,{},leaf(a,b),leaf(b,b),short(p[a]),short(p[b-1]),short(lo),short(hi)});
        for(int start=0;start<int(offers.size())&&q.count<width;){
            int end=min<int>(offers.size(),start+2*width);
            if(end<int(offers.size()))nth_element(offers.begin()+start,offers.begin()+end,offers.end());
            sort(offers.begin()+start,offers.begin()+end);
            for(int j=start;j<end&&q.count<width;++j){
                auto& x=offers[j].x;
                bool seen=false;
                for(int i=q.start;i<q.start+q.count;++i){
                    auto& y=bank[i];
                    if(x.first!=y.first||x.last!=y.last)continue;
                    if(x.bill==y.bill&&x.delta.gain==y.delta.gain&&x.delta.risk==y.delta.risk&&x.lo==y.lo&&x.hi==y.hi){seen=true;break;}
                    if(mode!=4&&x.lo>=y.lo&&x.hi<=y.hi&&x.bill>=y.bill&&x.delta.gain<=y.delta.gain&&x.delta.risk>=y.delta.risk){seen=true;break;}
                }
                if(!seen)bank.push_back(x),++q.count;
            }
            start=end;
        }
        maxKept=max(maxKept,(long long)bank.size());
        return q;
    }
    void run(const Seq& input,double until,int forced=-1){
        timeLimit=until;
        updateParent(input);
        bank.reserve(min<int>(n*(n+1)*6+2000,1800000));
        for(long long iter=0;sec()<until;iter++){
            double rate=1.;
            if(current.bill*invB>.999){
                static double x[]={6.,26.,130.,1.};
                rate=x[iter%4];
            }
            if(forced==4)rate=1;
            wBill=q0*rate*invB;
            incident=iter%3==1?.7:iter%3==2?.1:.35;
            record=0;
            mode=forced>=0?forced:int(iter%4);
            width=mode==4?100000:mode==0?12:mode==1?10:6;
            collect=mode==5; 
            if(collect){
                width=8;
                if(iter&&packingPrice>0)wBill=q0*invB+packingPrice;
            }
            moves.clear();
            for(auto& row:cell)fill_n(row,Max,Range{});
            bank.clear();++charts;
            bool timeout=false;
            try{
                if(collect){
                    int span=8+int(iter%3)*2;
                    for(int a=0;a<n;a++)visit(a,min(n,a+span));
                    pack();
                }else visit(0,n);
            }catch(Expired&){timeout=true;}
            if(record>0){
                auto v=eval(next);
                if(v.bill>capB)throw logic_error("invalid chart recovery");
                double actual=log((Q+v.arcs.gain)/max(q0,1.))-(v.arcs.risk-current.arcs.risk)/500000.-(v.bill-current.bill)*invB;
                if(abs(actual-record)>1e-9)throw logic_error("chart score mismatch");
                ++changes;Seq x=next;updateParent(x);
            }
            if(timeout||mode==4)break;
        }
    }
};
}


namespace weight_trial {
using namespace routing;
Seq solve(double deadline,uint64_t seed,bool& active) {
    Seq s=topo;
    stable_sort(s.begin(),s.end(),[](int i,int j){return flip(job[i],job[j])>0;});
    if(eval(s).bill>capB)return {};
    {
        auto model=make_unique<weighted::Model>();
        model->solve(s,min(deadline-.35,sec()+1.65),720000,false);
        cerr<<"weighted entry "<<model->estimate<<" "<<model->price<<" "<<model->passes<<" "<<sec()<<"\n";
        active=model->price>1.00001;
        if(!active)return {};
        s=model->answer;
    }
    if(sec()+.4<deadline-.42){
        auto model=make_unique<weighted::Model>();
        model->solve(s,deadline-.42,730000,true);
        cerr<<"weighted local "<<model->estimate<<" "<<model->price<<" "<<model->passes<<" "<<sec()<<"\n";
        s=model->answer;
    }
    if(sec()+.03<deadline){
        auto chart=make_unique<restore::Chart>(seed);
        chart->run(s,deadline,5);
        s=chart->p;
        cerr<<"weighted packed "<<chart->changes<<" "<<chart->totalMoves<<" "<<chart->packedActions<<" "<<sec()<<"\n";
    }
    return s;
}
}

namespace warm_single {
using S=vector<int>;
using Z=astra_pareto::I;
struct Candidate{S p; routing::Sol v;Z lo=-1,hi=-1;};
Candidate champion;
bool take(const S&p,bool proof=false){
 auto v=routing::eval(p);
 if(v.bill>routing::capB)return false;
 auto e=astra_pareto::exp_interval(v.bill,v.arcs.risk,routing::capB);
 long long x=routing::Q+v.arcs.gain;
 Candidate w{p,v,Z(x)*e.lo,Z(x)*e.hi};
 if(champion.lo<0||w.lo>champion.hi||(proof&&w.hi>=champion.lo)){champion=move(w);return true;}
 return false;
}
bool sparse_pass(double goal,bool warmOnly=false){
 using namespace astra_chain;
 stopAt=goal;mode=1;resourceVariant="full";
 interrupted=memory=false;rootHi=0;otherHi=-1;live=0;
 vector<Trace>{{0,0}}.swap(trace);
 resourceGraph=SparseResource{};
 if(champion.lo>=0)offer(champion.p);
 if(!warmOnly)warm();
 bool graph=!unsupported&&resourceGraph.build(min(goal-.025,sec()+max(.015,(goal-sec())*.65)));
 sparseUsed=graph;
 bool proof=false;
 if(graph&&resourceGraph.feasible){
  if(!warmOnly)proof=price_stage(sec()+max(0.,(goal-sec())*.72));
  stopAt=goal;
  if(!proof){
  resourceGraph.train(min(goal-.018,sec()+max(.015,(goal-sec())*.35)));
  if(sec()<goal)resourceGraph.search();
  else interrupted=true;
  proof=!interrupted&&have&&otherHi<=bestLo;
  }
 }
 if(have){
   Sol v=eval(best);
   if(v.bill<=capB){
     auto e=interval(Q+v.arcs.gain,v.bill,v.arcs.risk);
     if(proof&&champion.lo>=0&&e.second<champion.lo)proof=false;
     take(best,proof);
   }else proof=false;
 }
 if(proof)cerr<<"single exact validated progress="<<resourceGraph.size()<<" states="<<resourceGraph.totalStates<<"\n";
 // Release all graph and trace heap before possible mature V10 stage.
 resourceGraph=SparseResource{};
 vector<Trace>{{0,0}}.swap(trace);
 return proof;
}
void mature(double budget,uint64_t seed){
 if(fused_dispatch::selected>0){
   auto p=fused_dispatch::run(budget,seed);
   if(!p.empty())take(p);
   return;
 }

 using namespace warm_v10r;
 n=routing::n;Q=routing::Q;aB=routing::capB;bd=routing::fixedBill;br=1./aB;
 be=routing::flat;bh=routing::freeRun;cY=routing::topo;
 for(int i=0;i<n;++i){
  Lo[i]=routing::Lo[i];Hi[i]=routing::Hi[i];zu[i]={routing::job[i].tok,routing::job[i].fee};
  ye[i]=routing::pre[i];cd[i]=routing::post[i];cf[i]=routing::preds[i];cP[i]=routing::succs[i];
  for(int j=0;j<n;++j){
   zF[i][j]={routing::arc[i][j].gain,routing::arc[i][j].risk};
   yb[i][j]=(zF[i][j].bj<<13)+zF[i][j].ct;
  }
 }
 if(champion.lo>=0)bs(champion.p);
 YL=Zi::now();bA=budget;cM=seed?seed:15076213;
 search();
 if(!za&&!YW()&&au.aw<=aB&&yy()<bA-.035)chase(bA-.028,be?.188:bh?.081:.089);
 if(!zE.empty())take(zE);
}
void rolling(double goal){
 using namespace astra_rolling;
 constexpr auto M=astra_rolling::M;
 deadline=goal;
 if(champion.lo>=0)offer(champion.p);
 warm();cover();
 if(k==1)offer(chains[0]);
 else if(k>=2&&k<=K&&makeGeometry()){
  geometry=true;Seq p;L H=max<L>(1,best.empty()?Q+85000LL*(n-1):bestX);
  if(solve(H,M,p)){
   if(lastScalarBill>capB||best.empty()){
    L lo=M,hi=2*M;
    if(best.empty())solve(1,0,p,true);
    bool haveHi=false;
    for(;hi<=512*M&&sec()<deadline-.03;lo=hi,hi*=2){
     if(!solve(H,hi,p))break;
     if(lastScalarBill<=capB){haveHi=true;break;}
    }
    if(haveHi)for(int i=0;i<7&&sec()<deadline-.03;++i){
     L mid=(lo+hi)/2;if(mid==lo||mid==hi||!solve(H,mid,p))break;
     if(lastScalarBill<=capB)hi=mid;else lo=mid;
    }
   }else for(int i=0;i<4&&sec()<deadline-.03;++i){
    L a=max<L>(1,bestX);if(a==H)break;H=a;long double before=bestVal;
    if(!solve(H,M,p)||bestVal<=before)break;
   }
  }
 }
 if(!best.empty())take(best);
}
int solve(int argc,char**argv){
 routing::AstraTextReader input;
 if(!input.load()||!input.finish())return 2;
 if(routing::n==1&&routing::Q==0)routing::Q=1;
 double limit=argc>1?min(4.05,atof(argv[1])):4.05;
 uint64_t seed=argc>2?strtoull(argv[2],nullptr,10):15076213;
 fused_dispatch::selected=fused_dispatch::classify();
 cerr<<"fused branch="<<fused_dispatch::name(fused_dispatch::selected)<<"\n";
 astra_chain::cover();
 int width=astra_chain::k;bool proof=false,sparse=false;
 if(width<=16&&routing::sec()<.3){
  // Record graph readiness even after sparse_pass releases its heap.
  double t=min(.52,limit*.25);
  proof=sparse_pass(t);
  sparse=astra_chain::sparseUsed;
 }
 string mode=proof?"exact":"mature";
 if(!proof&&width>16&&limit>=1.4&&horizon::applies()){
    horizon::candidate(limit-.13);
    if(!horizon::best.empty()&&take(horizon::best))mode="survival";
 }

 if(!proof&&mode!="survival"&&fused_dispatch::selected==4&&limit-routing::sec()>2.5){
   bool active=false;
   try{
     auto s=weight_trial::solve(limit-.09,seed,active);
     if(active&&!s.empty()&&take(s))mode="weighted";
   }catch(const bad_alloc&){}
#if defined(__GLIBC__)
   malloc_trim(0);
#endif
 }
 if(!proof&&mode!="survival"&&mode!="weighted"){

  double reserve=0;
  if(champion.lo>=0&&sparse)reserve=.72;
  else if(champion.lo>=0&&width>=2&&width<=4)reserve=.94;
  double rest=limit-routing::sec()-reserve-.08;
  if(rest>.12)mature(rest,seed);
#if defined(__GLIBC__)
  malloc_trim(0);
#endif
  double after=limit-routing::sec()-.035;
  if(after>.12&&sparse){
   proof=sparse_pass(limit-.04,true);mode=proof?"exact":"sparse-warm";
  }else if(after>.12&&width>=2&&width<=4){
   rolling(limit-.04);mode="rolling-warm";
  }
 }
 if(!proof && champion.lo>=0 && routing::sec()+.02<limit-.008){
   try{
     if(routing::freeRun&&!routing::flat)
       take(make_unique<gap16::Gap>()->improve(champion.p,limit-.008,seed));
     else if(routing::flat && routing::n>18)
       take(make_unique<relay16::Relay>()->run(champion.p,limit-.008,seed));
   }catch(const bad_alloc&){}
 }
 // Only original feasible complete route may leave the program.
 if(champion.lo<0)return 3;
 for(int i=0;i<routing::n;++i)cout<<champion.p[i]+1<<(i+1==routing::n?'\n':' ');
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 long long den=routing::Q+100000LL*(routing::n-1);
 long double raw=100.L*(routing::Q+champion.v.arcs.gain)/den*expl(-(long double)champion.v.bill/routing::capB-(long double)champion.v.arcs.risk/500000.);
 cerr<<setprecision(14)<<"{\"proof\":\""<<(proof?"GLOBAL_OPTIMUM":"INCUMBENT")<<"\",\"global_exact\":"<<(proof?"true":"false")
   <<",\"width\":"<<width<<",\"mode\":\""<<mode<<"\",\"score\":"<<raw<<",\"wall\":"<<routing::sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<"}\n";
 return 0;
}
}
int main(int argc,char**argv){try{return warm_single::solve(argc,argv);}catch(const exception&e){cerr<<e.what()<<"\n";return 4;}}
