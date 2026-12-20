// Astra Beacon experimental: gated Tide proofs with a pinned F15 in-process warm solver.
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
#define kA double
#define kB return
namespace beacon_f15 {
using astra17compat::countr_zero;using I64=long long;using Seq=vector<int>;using xa=chrono::steady_clock;constexpr int Max=501;constexpr I64 INF=(1LL<<61);
constexpr kA rho=2e-6;auto yF=xa::now();kA bA=4.30;kA sec(){kB chrono::duration<kA>(xa::now()-yF).count();}
uint64_t cM=20261208;unsigned rng(){cM ^=cM>>12;cM ^=cM<<25;cM ^=cM>>27;kB(cM*2685821657736338717ULL)>>32;
}int rnd(int count){kB(uint64_t(rng())*count)>>32;}kA cu(){kB(rng()+0.5)/4294967296.;}struct xf{char buffer[65536];
size_t bL=0,size=0;int next(){if(bL==size){size=fread(buffer,1,sizeof buffer,stdin);bL=0;if(!size)kB -1;}kB buffer[bL++];
}I64 bJ(bool fixed=false){int c=next();while(c>=0&&c<=' ')c=next();I64 value=0;while(c>='0'&&c<='9'){value=10*value+c-'0';c=next();
}if(!fixed)kB value;value*=1000;if(c=='.'){int place=100;for(c=next();c>='0'&&c<='9';c=next(),place/=10)
value+=place*(c-'0');}kB value;}}bq;struct ac{int bj=0,ct=0;ac operator+(ac b)const{kB{bj+b.bj,ct+b.ct};}
ac operator-(ac b)const{kB{bj-b.bj,ct-b.ct};}};struct ad{I64 tok=0,fee=0;ad operator+(ad b)const{kB{tok+b.tok,fee+b.fee};}
ad operator-(ad b)const{kB{tok-b.tok,fee-b.fee};}};I64 bf(ad a,ad b){kB b.tok*a.fee-a.tok*b.fee;}int n,Q,Lo[Max],Hi[Max];I64 aB,bd;
kA br;ad job[Max];ac arc[Max][Max];int zV[Max][Max];Seq pre[Max],cd[Max],cY;
bitset<Max>cf[Max],cP[Max];bool bh=true,be=true;struct Sol{I64 aw=INF;ac aj;
kA df()const{kB log(max(1e-100,kA(Q+aj.bj)))- aw*br - aj.ct*rho;
}bool beats(const Sol& bO)const{if(aw==INF)kB false;if(aw>aB||bO.aw>aB)kB aw<bO.aw;kB df()>bO.df()+1e-13;}
};Sol au,aE;Seq ans,al;bool yp(){n=bq.bJ();if(n<1||n>=Max)kB false;
I64 xQ=bq.bJ();aB=bq.bJ();br=1./aB;for(int i=0;i<n;++i){Q+=bq.bJ(true);job[i]={bq.bJ(),bq.bJ()};bd+=xQ*job[i].fee+bq.bJ()*job[i].tok;
if(bf(job[i],job[0]))be=false;}for(int i=0;i<n;++i)for(int j=0;j<n;++j)arc[i][j].bj=bq.bJ(true);
for(int i=0;i<n;++i)for(int j=0;j<n;++j){auto& e=arc[i][j];e.ct=bq.bJ(true);zV[i][j]=(e.bj<<13)+e.ct;}
int m=bq.bJ();bh=(m==0);while(m--){int u=bq.bJ()-1,v=bq.bJ()-1;cd[u].push_back(v);pre[v].push_back(u);
}vector<int>zP(n);for(int u=0;u<n;++u){Lo[u]=bq.bJ()-1;Hi[u]=bq.bJ()-1;
bh &=Lo[u]==0&&Hi[u]==n-1;zP[u]=pre[u].size();if(!zP[u])cY.push_back(u);}for(int i=0;i<n;++i){if(i>=int(cY.size()))kB false;int u=cY[i];
Lo[u]=max(Lo[u],int(cf[u].count()));for(int v:cd[u]){cf[v]|=cf[u];cf[v].set(u);Lo[v]=max(Lo[v],Lo[u]+1);if(!--zP[v])cY.push_back(v);}
}for(int i=n-1;i>=0;--i){int v=cY[i];Hi[v]=min(Hi[v],n-1-int(cP[v].count()));
for(int u:pre[v]){cP[u]|=cP[v];cP[u].set(v);Hi[u]=min(Hi[u],Hi[v]-1);}if(Hi[v]<Lo[v])kB false;}kB true;
}Sol aZ(const Seq& bW){if(int(bW.size())!=n)kB{};Sol value{bd,{}};I64 context=0;bitset<Max>cE;int bw=n;for(int k=0;k<n;++k){int u=bW[k];
if(u<0||u>=n||cE[u]||Lo[u]>k||Hi[u]<k)kB{};for(int v:pre[u])if(!cE[v])kB{};
cE.set(u);value.aw+=context*job[u].fee;context+=job[u].tok;value.aj=value.aj+arc[bw][u];bw=u;}kB value;
}void bs(const Seq& bW){Sol v=aZ(bW);if(v.aw<aE.aw){aE=v;al=bW;}if(v.beats(au)){au=v;ans=bW;}
}bool yB(){if(n>20)kB false;const int all=(1<<n)-1;vector<int>zK(n),ah(n),ai(all+1);vector<I64>cS(all+1,INF);for(int u=0;u<n;++u){
for(int v:pre[u])zK[u]|=1<<v;for(int i=Lo[u];i<=Hi[u];++i)ah[i]|=1<<u;}for(int bE=1;bE<=all;++bE)
ai[bE]=ai[bE&(bE-1)]+job[__builtin_ctz(bE)].tok;cS[all]=0;for(int bE=all-1;bE>=0;--bE){
for(int s=ah[__builtin_popcount(bE)]&~bE;s;s&=s-1){int u=__builtin_ctz(s);if(!(zK[u]&~bE))
cS[bE]=min(cS[bE],cS[bE|(1<<u)]+ai[bE]*job[u].fee);}}Seq bN;int bE=0;for(int k=0;k<n;++k){for(int s=ah[k]&~bE;s;s&=s-1){
int u=__builtin_ctz(s),next=bE|(1<<u);if(!(zK[u]&~bE)&&cS[bE]==cS[next]+ai[bE]*job[u].fee){bN.push_back(u);bE=next;break;}}
}bs(bN);if(n>11)kB false;bN.clear();bool aV=true;int calls=0;auto dfs=[&](auto&& visit,int de,Sol cur,int prev)->void{
if((++calls&4095)==0&&sec()>bA*.55)aV=false;if(!aV)kB;if(de==all){if(cur.beats(au))bs(bN);kB;
}for(int s=ah[bN.size()]&~de;s;s&=s-1){int u=__builtin_ctz(s),next=de|(1<<u);
I64 aw=cur.aw+ai[de]*job[u].fee;if(zK[u]&~de||aw+cS[next]>aB)continue;bN.push_back(u);
visit(visit,next,{aw,cur.aj+arc[prev][u]},u);bN.pop_back();if(!aV)break;}};dfs(dfs,0,{bd,{}},n);kB aV;
}Seq cz(const Seq& hint,bool am,kA xH){vector<int>due(n),rel(n),slack(n),zP(n),rank(n);for(int k=0;k<n;++k){int u=hint[k];
rank[u]=am?n-1-k:k;rel[u]=am?n-1-Hi[u]:Lo[u];due[u]=am?n-1-Lo[u]:Hi[u];++slack[due[u]];zP[u]=(am?cd[u]:pre[u]).size();
}for(int i=0,cZ=0;i<n;++i){cZ+=slack[i];slack[i]=i+1-cZ;}Seq cq;int bw=n;kA zL=max(1.,Q+80000.*(n-1));for(int i=0;i<n;++i){int ay=i;
while(ay<n&&slack[ay]>0)++ay;int cb=-1;kA aq=-1e100;for(int u=0;u<n;++u){if(zP[u]||rel[u]>i||due[u]>ay)continue;
ac aW=am?arc[u][bw]:arc[bw][u];kA bid=-kA(rank[u])/n;if(xH>0)
bid+=xH*(n*(aW.bj/zL-rho*aW.ct)+.04*cu());if(bid>aq){aq=bid;cb=u;}}if(cb<0)kB{};zP[cb]=-1;for(int v:(am?pre[cb]:cd[cb]))--zP[v];
for(int j=i+1;j<due[cb];++j)--slack[j];cq.push_back(cb);bw=cb;}if(am)reverse(cq.begin(),cq.end());kB cq;
}Seq xx(bool am=false){Seq bT(n,-1),zO(n,-1);auto augment=[&](auto&& self,int u,int cL)->bool{for(int v:(am?pre[u]:cd[u]))if(zO[v]!=cL){
zO[v]=cL;if(bT[v]<0||self(self,bT[v],cL)){bT[v]=u;kB true;}}kB false;};for(int u:cY)augment(augment,u,u);kB bT;
}Seq xv(Seq bT,bool am,bool& unique){vector<ad>size(job,job+n);vector<Seq>ax(n);for(int i=0;i<n;++i)ax[i]={i};
Seq cx;unique=true;for(int left=n;left;--left){int u=-1;
bool tie=false;for(int v=0;v<n;++v)if(!ax[v].empty()){I64 aU=u<0?0:bf(size[u],size[v]);if(u<0||(am?aU>0:aU<0)){u=v;tie=false;
}else if(!aU)tie=true;}if(tie)unique=false;auto& dest=bT[u]<0?cx:ax[bT[u]];dest.insert(dest.end(),ax[u].begin(),ax[u].end());ax[u].clear();
if(bT[u]>=0)size[bT[u]]=size[bT[u]]+size[u];for(int& p:bT)if(p==u)p=bT[u];}if(am)reverse(cx.begin(),cx.end());kB cx;
}void xR(const Seq& a,const Seq& b,kA aO,int rounds){if(a.empty()||b.empty()||sec()>=aO)kB;const Seq*bB[2]={&a,&b};
int cG[Max],di[Max],zK[Max]={};int count[2]={int(a.size()),int(b.size())};
I64 tok[2][Max]={};for(int s=0;s<2;++s)for(int j=0;j<count[s];++j){int u=(*bB[s])[j];cG[u]=s;di[u]=j;tok[s][j+1]=tok[s][j]+job[u].tok;
}for(int u=0;u<n;++u)for(int p:pre[u]){if(cG[u]!=cG[p])zK[u]=max(zK[u],di[p]+1);else if(di[p]>=di[u])kB;
}const int stride=count[1]+1,cZ=(count[0]+1)*stride;struct Step{I64 ba;int u,to;};struct Cell{I64 low=INF;Step move[2];int zP=0;
};vector<Cell>bl(cZ);bl.back().low=0;for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){const int pos=i+j,at=i*stride+j;auto& cM=bl[at];
for(int s=0;s<2;++s){int index=s?j:i;if(index==count[s])continue;int u=(*bB[s])[index],to=at+(s?1:stride);
if(pos<Lo[u]||pos>Hi[u]||zK[u]>pos-index||bl[to].low==INF)continue;I64 aJ=job[u].fee*(tok[0][i]+tok[1][j])+bl[to].low;cM.low=min(cM.low,aJ);
cM.move[cM.zP++]={aJ,u,to};}for(int k=0;k<cM.zP;++k)cM.move[k].ba-=cM.low;}
}if(bl[0].low==INF)kB;I64 allowance=aB-bd-bl[0].low;Seq bW;for(int at=0;at!=cZ-1;){
const auto& aC=bl[at];const Step& move=aC.move[aC.move[0].ba!=0];bW.push_back(move.u);at=move.to;
}bs(bW);if(allowance<0)kB;vector<array<kA,2>>value(cZ);kA dh=1,low=1,bo=0;
for(int it=0;it<rounds&&sec()<aO;++it){kA zL=max(1,Q+au.aj.bj);auto aW=[&](int u,int v){kB arc[u][v].bj/zL-arc[u][v].ct*rho;};
for(int at=cZ-2;at>=0;--at){const auto& aC=bl[at];for(int k=0;k<aC.zP;++k){
const Step& x=aC.move[k];const auto& aF=bl[x.to];kA future=aF.zP ? -1e100:0.;for(int h=0;h<aF.zP;++h)
future=max(future,aW(x.u,aF.move[h].u)+value[x.to][h]);value[at][k]=future-dh*x.ba*br;}
}int bw=n;I64 zT=allowance;bW.clear();bool constrained=false;for(int at=0;at!=cZ-1;){auto& aC=bl[at];int k=0;if(aC.zP==2){
k=value[at][1]+aW(bw,aC.move[1].u)>value[at][0]+aW(bw,aC.move[0].u);if(aC.move[k].ba>zT){constrained=true;k^=1;}
}auto x=aC.move[k];zT-=x.ba;bw=x.u;bW.push_back(bw);at=x.to;
}bs(bW);if(constrained)low=dh;else if(dh>1)bo=dh;else if(Q+au.aj.bj==zL)break;else continue;
dh=bo?sqrt(low*bo):low*6;if(bo&&bo<1.00001*low)break;}
}bool weave(Seq cw,const Seq& next){int a[3][Max],l[3]={},id[Max],at[Max],bH[Max][3]={};
I64 sum[3][Max]={};for(int j=0;j<3;j++){a[j][0]=n;for(int u=cw[j];u>=0;u=next[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;sum[j][h]=sum[j][h-1]+job[u].tok;}}for(int u=0;u<n;u++)for(int v:pre[u])
bH[u][id[v]]=max(bH[u][id[v]],at[v]);int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>>from(N);vector<array<kA,3>>dp(M);
kA zL=max(1,Q+70000*(n-1)),fee=1;for(int bU=0;bU<9&&sec()<bA*.55;bU++){int x[3];
for(int z=1;z<N;z++){if(!(z&32767)&&sec()>bA*.65)kB false;x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];int k=x[0]+x[1]+x[2]-1;
I64 t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];for(int i=0;i<3;i++){
kA &aq=dp[z%M][i];aq=-1e90;int u=a[i][x[i]];if(u==n||k<Lo[u]||k>Hi[u])continue;if(bH[u][0]>x[0]||bH[u][1]>x[1]||bH[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];for(int j=0;j<3;j++){ac e=arc[a[j][x[j]-(i==j)]][u];kA d=(!k?0:p[j])+e.bj/zL-e.ct*rho;if(d>aq){aq=d;from[z][i]=j;}
}aq-=(t-job[u].tok)*job[u].fee*br*fee;}}auto &v=dp[(N-1)%M];int i=max_element(v.begin(),v.end())-v.begin();if(v[i]<-1e80)kB false;
Seq q(n);for(int z=N-1,k=n;z;){q[--k]=a[i][x[i]--];int j=from[z][i];z-=s[i];i=j;
}Sol r=aZ(q);bs(q);if(r.aw>aB){fee*=10;continue;}if(fee>1)kB false;if(zL==Q+r.aj.bj)kB true;zL=max(1,Q+r.aj.bj);}kB false;
}kA zI[2][Max],yo=1;bool pr;template<class F>void xm(F c,kA xt,int rounds,kA bw){
kA rows[2][Max]={};for(int h=0;h<rounds&&sec()<bw;h++){int a=h&1;for(int i=0;i<n;i++){
kA aq[10]={};for(int j=0;j<n;j++)if(i!=j){kA q=(a?c(j,i):c(i,j))-rows[1-a][j];if(q<=aq[9])continue;
int k=9;while(k&&q>aq[k-1])aq[k]=aq[k-1],k--;aq[k]=q;}kA v=aq[9];for(int k=8;k>=0;k--)v+=(aq[k]-v)*xt;rows[a][i]+=(v-rows[a][i])*.76;}
}memcpy(zI,rows,sizeof rows);}void braid(Seq cw,const Seq& next,int dj,kA fee,kA aX,bool rev,kA zU){
int m=cw.size();if(m<2||m>32||sec()>=aX)kB;int nx[Max],id[Max],due[Max],zN[Max],zY[Max]={};Seq bB[96];ad suf[Max];for(int i=0;i<m;i++){
auto& l=bB[i];for(int u=cw[i];u>=0;u=next[u])l.push_back(u);if(rev)reverse(l.begin(),l.end());int bw=n;for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=bw;id[u]=i;due[u]=rev?n-1-Lo[u]:Hi[u];zN[u]=rev?n-1-Hi[u]:Lo[u];
ad a=job[u];if(rev)swap(a.fee,a.tok);suf[u]=suf[bw]+a;zY[u]=zY[bw]+1;bw=u;}}static I64 D[Max][Max],ba[Max][Max];static kA link[Max][Max];
kA zL=max(1,Q+max(au.aj.bj,int(60000)*(n-1)));I64 ao=bd;for(int i=0;i<m;i++)for(int u:bB[i]){
ao+=(suf[u].tok-suf[nx[u]].tok)*suf[nx[u]].fee;}for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(bB[i].size())-1;a>=0;a--)for(int b=int(bB[j].size())-1;b>=0;b--){int u=bB[i][a],v=bB[j][b];auto first=[&](int x,int y){
if((rev?cP[x]:cf[x])[y]||zN[x]>=due[y])kB INF;kB D[nx[x]][y]+(suf[x].tok-suf[nx[x]].tok)*suf[y].fee;
};I64 x=first(u,v),y=first(v,u),z=min(x,y);D[u][v]=D[v][u]=z;ba[u][v]=x-z;ba[v][u]=y-z;}ao+=D[bB[i][0]][bB[j][0]];
}for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){ac e=rev?arc[v][u]:arc[u][v];link[u][v]=e.bj/zL-e.ct*rho;}
static kA extra[Max][Max],forced[Max][Max];bool many=m>=20;kA w=many?.27:.5,leak=many?.33:.15;
for(int i=0;i<m;i++)for(int j=0;j<i;j++){for(int u:bB[i])for(int v:bB[j])extra[u][v]=1e50;extra[bB[i][0]][bB[j][0]]=0.;
for(int u:bB[i])for(int v:bB[j]){int x=nx[u],y=nx[v];kA p=extra[u][v];
extra[x][v]=min(extra[x][v],p+ba[u][v]);extra[u][y]=min(extra[u][y],p+ba[v][u]);forced[u][v]=w*br*m*(p+ba[u][v]+ba[v][x]);
forced[v][u]=w*br*m*(p+ba[v][u]+ba[u][y]);}}for(int i=0;i<m;i++)for(int u:bB[i])for(int v:bB[i])forced[u][v]=v==nx[u]?0:1;
if(m>=5&&m<=25){xm([&](int i,int j){
kB(rev?cf[j][i]:cf[i][j])||zN[i]+1>due[j]||zN[j]>due[i]+1?0.:link[i][j]-forced[i][j];},.175,6,aX);kA decay=many?.52:.46;
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=decay*(zI[0][i]+zI[1][j]);
}static kA A[Max][Max],Z[Max][Max],P[Max][Max];bool efit=m>=5&&m<=25;if(efit){
kA T=many?.029:rev?.031:.023,yA=many?.115:rev?.12:.13,mul=many?.65:.46;
auto sum=[&](kA x,kA y){kA g=abs(x-y)/T;kB max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){kB ba[x][y]*br*n*fee;};auto xt=[&](int p,int q){
if((rev?cP[p]:cf[p])[q]||zN[p]+1>due[q]||zN[q]>due[p]+1)kB -1e7;
kA c=tax(p,q)+tax(q,nx[p]);kB n*(link[p][q]-leak*forced[p][q])-c-yA-.11*min(c,.25);};for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(bB[i].size())-1;a>=0;a--)for(int b=int(bB[j].size())-1;b>=0;b--){
int u=bB[i][a],v=bB[j][b],x=nx[u],y=nx[v];kA b1=tax(u,v),b2=tax(v,u);kA f=sum(A[x][v]-b1,A[u][y]-b2);
kA g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(xt(u,v),xt(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;P[u][v]=mul*(g-f-Z[x][v]+A[x][v])/n;P[v][u]=mul*(g-f-Z[u][y]+A[u][y])/n;}
}struct End{kA val;int prev,bw;};const End nil{-1e90,-1,n};struct xh{unsigned short bm[32];uint64_t key;End top,alt;};
struct xb{uint64_t key;End top,alt;int src,i;kA bF;};struct xg{int prev,u;};
vector<xg>hist;hist.reserve(2*dj*n);xh first{};first.alt=nil;first.top={0,-1,n};for(int i=0;i<m;i++)first.bm[i]=bB[i][0];
vector<xh>bx(1,first),bi;int size=1;while(size<max(8*dj,2*m*dj))size*=2;struct Slot{uint64_t key;int cL,index;};
vector<Slot>slots(size,{0,-1,0});vector<xb>buf;buf.reserve(m*dj);uint64_t hashval[Max],cD=67438199;
for(int i=0;i<n;i++){cD^=cD<<13;cD^=cD>>7;cD^=cD<<17;hashval[i]=cD;}kA unit=fee*br;
static float xw[Max][Max];for(int i=0;i<n;i++)for(int j=0;j<=n;j++)xw[i][j]=ba[i][j]*unit+(efit?P[i][j]:0);
kA damp=.04/n;kA pad=.034/n;int z=6;kA cut;kA av[Max];for(int u=0;u<n;u++)av[u]=log(zY[u])*zU/n;for(int k=0;k<n;k++){
if(sec()>aX)kB;buf.clear();cut=-1e80;for(int s=0;s<int(bx.size());s++){const auto& p=bx[s];auto a=p.bm;
if(s==dj/z&&s>32&&int(buf.size())>s*3){static kA vals[20000];for(int i=0;i<int(buf.size());i++)vals[i]=buf[i].bF;
nth_element(vals,vals+2*s,vals+buf.size(),greater<kA>());cut=vals[2*s]-pad;}int bg=-1;for(int i=0;i<m;i++)if(a[i]!=n&&due[a[i]]<=k){
if(bg!=-1||due[a[i]]<k){bg=-2;break;}bg=i;}if(bg==-2)continue;for(int i=bg<0?0:bg;i<(bg<0?m:bg+1);i++){
int u=a[i];if(u==n||zN[u]>k)continue;bool ok=true;for(int v:(rev?cd[u]:pre[u]))if(zY[a[id[v]]]>=zY[v]){ok=false;break;}if(!ok)continue;
kA x=p.top.val+link[p.top.bw][u],y=p.alt.val+link[p.alt.bw][u];kA val=max(x,y)+av[u];if(val<cut-damp)continue;
float xN=0;for(int j=0;j<m;j++)xN+=xw[u][a[j]];val-=xN;if(val<cut)continue;const auto &q=x>=y?p.top:p.alt;End e{val,q.prev,u};
uint64_t key=p.key^hashval[u];int h=key&(size-1);while(slots[h].cL==k&&slots[h].key!=key)h=(h+1)&(size-1);if(slots[h].cL!=k){
slots[h]={key,k,int(buf.size())};buf.push_back({key,e,nil,s,i,e.val});
}else{auto& b=buf[slots[h].index];if(e.val>b.top.val){b.alt=b.top;b.top=e;b.bF=e.val;}else if(e.val>b.alt.val)b.alt=e;}}
}if(buf.empty())kB;if(int(buf.size())>dj){nth_element(buf.begin(),buf.begin()+dj,buf.end(),[](auto&a,auto&b){kB a.bF>b.bF;});
buf.resize(dj);}bi.resize(buf.size());for(int j=0;j<int(buf.size());j++){auto& b=buf[j];auto& t=bi[j];
t=bx[b.src];t.key=b.key;t.bm[b.i]=nx[t.bm[b.i]];t.top=b.top;t.alt=b.alt;for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->prev,e->bw});e->prev=hist.size()-1;}}bx.swap(bi);}for(auto e:{bx[0].top,bx[0].alt})if(e.val>-1e80){Seq bW;
for(int k=e.prev;k>=0;k=hist[k].prev)bW.push_back(hist[k].u);if(!rev)reverse(bW.begin(),bW.end());bs(bW);}
}bool zF(){Seq zQ=cY;stable_sort(zQ.begin(),zQ.end(),[](int x,int y){kB Hi[x]<Hi[y];});
bs(cz(zQ,false,0));bs(cY);if(n==1||equal(Lo,Lo+n,Hi))kB au.aw<=aB;if(yB())kB true;Seq bT=xx();Seq next(n,-1),cw;for(int u=0;u<n;++u){
if(bT[u]<0)cw.push_back(u);else next[bT[u]]=u;}if(cw.size()==1)kB au.aw<=aB;if(cw.size()==3&&weave(cw,next))kB true;int cH=0;
for(int u=0;u<n;u++)cH+=Hi[u]-Lo[u];if(cw.size()>=4&&int(cw.size())<=min(32,max(24,n/6))&&cH>60*n){int m=cw.size();
int dj=m>=20?1850:3000;for(int z=0;z<3&&sec()<min(2.85,bA-.25);z++){braid(cw,next,z?dj:int(dj*.55),z==2?1.1:1.,min(3.15,bA-.045),z==1,z==1?.15:z==2?.09:.045);}
}if(cw.size()==2){Seq bB[2];for(int s=0;s<2;++s)
for(int u=cw[s];u>=0;u=next[u])bB[s].push_back(u);xR(bB[0],bB[1],min(bA*.65,sec()+.25),22);
}if(be)kB false;Seq rank(n);for(int k=0;k<n;++k)rank[cY[k]]=k;
for(int bG=0;bG<14&&sec()<bA*.25;++bG){bool back=bG%2;Seq forest(n,-1);if(bG==0)forest=bT;
else if(bG==1)forest=xx(true);else for(int u=0;u<n;++u){const auto& bM=back?cd[u]:pre[u];
for(int p:bM){int& old=forest[u];if(old<0||(back?rank[p]<rank[old]:rank[p]>rank[old]))old=p;}
}bool unique=false;Seq bW=xv(forest,back,unique);for(int i=0;i<n;++i)rank[bW[i]]=i;
Sol v=aZ(bW);bs(bW);if(v.aw==aB&&unique)kB true;if(v.aw>aB){bs(cz(bW,back,0));bs(cz(bW,!back,0));}if(au.aw<=aB&&bG>=2)break;
}stable_sort(zQ.begin(),zQ.end(),[](int x,int y){kB bf(job[x],job[y])>0;});bs(cz(zQ,false,0));bs(cz(zQ,true,0));kB false;
}bool xB=false;Seq yb(kA zL,kA fee,kA yi,kA aX,const vector<Seq>& cc={}){
const bool cn=!cc.empty();int m=cn?int(cc.size()):n+1;auto expand=[&](const Seq& next){
Seq bW;bW.reserve(n);for(int u=next[m-1];u!=m-1;u=next[u]){if(!cn)bW.push_back(u);else bW.insert(bW.end(),cc[u].begin(),cc[u].end());
}kB bW;};vector<kA>costs(m*m);auto aJ=[&](int u,int v)->kA&{kB costs[u*m+v];};
for(int u=0;u<m;++u)for(int v=0;v<m;++v){if(u==v){aJ(u,v)=1e10;continue;}if(cn){
ac e=arc[cc[u].back()][cc[v].front()];aJ(u,v)=rho*e.ct-e.bj/zL;continue;}kA w=rho*arc[u][v].ct-arc[u][v].bj/zL;if(u<n&&v<n){
if(cf[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v])w+=5.;w+=fee*max(0LL,-bf(job[u],job[v]))*br;}aJ(u,v)=w+yi*cu()/n;
}vector<int>bQ(m,-1),next(m,-1),prev(m);vector<kA>ce(m),distance(m);vector<char>aV(m);
vector<char>locked(m),forbidden(m*m);auto augment=[&](int startRow,kA aM=1e70)->bool{
fill(distance.begin(),distance.end(),1e80);fill(aV.begin(),aV.end(),0);int u=startRow,cT=-1;
kA bz=0;while(u!=-1){kA ao=u==startRow?0:bz-aJ(u,next[u])+ce[next[u]];int v=-1;
for(int j=0;j<m;++j)if(!aV[j]&&!locked[j]){kA d=ao+aJ(u,j)-ce[j];if(!forbidden[u*m+j]&&d<distance[j]){distance[j]=d;prev[j]=u;
}if(v<0||distance[j]<distance[v]||(distance[j]==distance[v]&&bQ[j]<0))v=j;
}if(v<0||distance[v]>1e60||distance[v]>aM+1e-12)kB false;bz=distance[v];aV[v]=1;cT=v;u=bQ[v];
}for(int j=0;j<m;++j)if(aV[j])ce[j]+=distance[j]-bz;while(cT>=0){u=prev[cT];bQ[cT]=u;swap(next[u],cT);}kB true;
};for(int row=0;row<m;++row){if((row&15)==0&&sec()>=aX)kB{};if(!augment(row))kB{};
}if(be&&fee==0&&yi==0&&zL==Q+au.aj.bj){kA internal=0;if(cn)for(auto& bW:cc)for(int i=1;i<int(bW.size());++i){ac e=arc[bW[i-1]][bW[i]];
internal+=rho*e.ct-e.bj/zL;}int explored=0;bool complete=true;kA leafBound=-1e100;auto solve=[&](auto&& dfs,int aS)->void{
if(sec()>=aX||aS>40||++explored>40000){complete=false;kB;}kA sum=internal;for(int i=0;i<m;++i)sum+=aJ(i,next[i]);
kA upper=log(zL)-1.+Q/zL-sum-aE.aw*br;if(upper<=au.df()+1e-12)kB;vector<int>xy;bitset<Max>cE;
for(int i=0;i<m;++i)if(!cE[i]){int size=0;vector<int>change;for(int u=i;!cE[u];u=next[u]){
cE.set(u);++size;if(!locked[next[u]])change.push_back(u);}if(size==m){leafBound=max(leafBound,upper);bs(expand(next));kB;
}if(change.empty())kB;if(xy.empty()||change.size()<xy.size())xy=move(change);
}auto oldNext=next,oldOwner=bQ;auto oldPotential=ce;int fixed=0;for(int u:xy){
if(sec()>=aX||explored>40000){complete=false;break;}int v=next[u];next[u]=bQ[v]=-1;
forbidden[u*m+v]=1;kA aM=aJ(u,v)-ce[v]+upper-au.df();if(augment(u,aM))dfs(dfs,aS+1);
forbidden[u*m+v]=0;next=oldNext;bQ=oldOwner;ce=oldPotential;locked[v]=1;++fixed;}for(int k=0;k<fixed;++k)locked[next[xy[k]]]=0;
};solve(solve,0);if(complete&&!cn&&leafBound<=au.df()+1e-11)
xB=true;}struct Join{kA bD;int a,b,c,d;bool operator<(const Join& x)const{kB bD>x.bD;}
};vector<int>bu(m,-1);int components=0;for(int i=0;i<m;++i)if(bu[i]<0){for(int j=i;bu[j]<0;j=next[j])bu[j]=components;++components;
}priority_queue<Join>heap;auto bK=[&](int u,int v){if(bu[u]==bu[v])kB;
int x=next[u],y=next[v];heap.push({aJ(u,y)+aJ(v,x)-aJ(u,x)-aJ(v,y),u,v,x,y});};if(components>1)
for(int u=0;u<m;++u)for(int v=0;v<u;++v)bK(u,v);while(components>1){if(sec()>=aX||heap.empty())kB{};
auto[bD,u,v,x,y]=heap.top();heap.pop();if(bu[u]==bu[v]||next[u]!=x||next[v]!=y)continue;int old=bu[v];for(int& id:bu)if(id==old)id=bu[u];
swap(next[u],next[v]);--components;for(int i=0;i<m;++i){bK(u,i);bK(v,i);}}kB expand(next);
}void yu(kA aX){if(n<12)kB;vector<kA>rank(n);Seq aN(n-1);
iota(aN.begin(),aN.end(),1);for(int iter=0;sec()<aX;++iter){kA zL=max(1,Q+au.aj.bj);
int size=min(n-1,25+rnd(min(n,120)));int aD=rnd(n),pivot=ans[aD];
auto aW=[&](int u,int v){kB n*(arc[u][v].bj/zL-rho*arc[u][v].ct);};for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];kA z=cu();switch(iter%4){case 0: z+=3.*aW(u,v);break;
case 1: z-=2.*max({aW(u,pivot),aW(pivot,u),aW(v,pivot),aW(pivot,v)});break;
case 2: z+=aW(u,v)+(abs(i-aD)<=size/3?-.85:0.);break;default: break;}rank[i]=z;}if(size<n-1)
nth_element(aN.begin(),aN.begin()+size,aN.end(),[&](int a,int b){kB rank[a]<rank[b];});
bitset<Max>cI;for(int i=0;i<size;++i)cI.set(aN[i]);vector<Seq>piece(1);for(int i=0;i<n;++i){if(cI[i])piece.emplace_back();
piece.back().push_back(ans[i]);}piece.push_back({n});bs(yb(zL,0.,0.,min(aX,sec()+.014),piece));}}struct af{I64 tok,cQ;int begin,end;
};struct ab{int u,to;I64 ba;kA value;};kA xZ=1;kA yK=numeric_limits<kA>::infinity();bool yz(){
kB au.aw<=aB&&yK<=au.df()+1e-11;}void yD(vector<af>& net,vector<ab>& aj,kA aX,bool cr=false,bool full=false){
auto yH=[&](const Seq& bN,I64=INF){if(cr)bs(Seq(bN.rbegin(),bN.rend()));else bs(bN);
};int end=net.size()-1;net[end].cQ=0;for(int i=end-1;i>=0;--i){af& bI=net[i];
int bs=bI.begin;for(int j=bI.begin;j<bI.end;++j){ab x=aj[j];if(net[x.to].cQ==INF)continue;
x.ba+=net[x.to].cQ;bI.cQ=min(bI.cQ,x.ba);aj[bs++]=x;}bI.end=bs;for(int j=bI.begin;j<bI.end;++j)aj[j].ba-=bI.cQ;
}if(net[0].cQ>=INF)kB;const I64 cap=aB-bd-net[0].cQ;Seq bW;bW.reserve(n);
for(int i=0;i!=end;){int e=net[i].begin;while(aj[e].ba)++e;bW.push_back(aj[e].u);i=aj[e].to;
}yH(bW,aB-cap);if(cap<0)kB;vector<I64>yE(net.size(),INF);yE[0]=0;int de=0;
for(int i=0;i<end;++i){auto& bI=net[i];int begin=bI.begin;bI.begin=de;
if(yE[i]<=cap)for(int j=begin;j<bI.end;++j){ab x=aj[j];I64 aJ=yE[i]+x.ba;if(aJ>cap)continue;yE[x.to]=min(yE[x.to],aJ);aj[de++]=x;}bI.end=de;
}aj.resize(de);kA bv=xZ,lo=1,hi=0;kA lowGain=0,highGain=0;
I64 lowCost=-1,highCost=-1;kA zL=max(1,Q+au.aj.bj);auto cs=[&](int u,int v){if(cr)swap(u,v);kB arc[u][v].bj/zL-rho*arc[u][v].ct;
};kA lambdaUsed=1;for(int bU=0;bU<17&&sec()<aX;++bU){for(int i=end-1;i>=0;--i){if((i&4095)==0&&sec()>=aX)kB;
const auto& bI=net[i];for(int j=bI.begin;j<bI.end;++j){ab& x=aj[j];const auto& dest=net[x.to];kA aq=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
aq=max(aq,aj[p].value+cs(x.u,aj[p].u));x.value=aq-bv*br*x.ba;}
}lambdaUsed=bv;int zX=n;I64 aR=0;kA bj=0;for(int i=0;i!=end;){const af& bI=net[i];
int aG=bI.begin;kA aq=-1e80;for(int p=bI.begin;p<bI.end;++p){kA d=aj[p].value+cs(zX,aj[p].u);if(d>aq){aq=d;aG=p;}
}const auto& x=aj[aG];aR+=x.ba;bj+=cs(zX,x.u);zX=x.u;i=x.to;
}I64 left=cap;bW.clear();int bw=n;for(int i=0;i!=end;){const af& bI=net[i];int aG=-1;
kA aq=-1e80;for(int p=bI.begin;p<bI.end;++p){kA d=aj[p].value+cs(bw,aj[p].u);if(d>aq&&aj[p].ba<=left){aq=d;aG=p;}
}auto& x=aj[aG];bW.push_back(x.u);left-=x.ba;bw=x.u;i=x.to;}yH(bW,aB-left);if(full){kA ay=log(zL)-1.+Q/zL+bj
+br*(kA(cap)-aB-bv*aR+(bv-1)*cap);yK=min(yK,ay);if(yz())kB;if(aR<=cap&&(bv==1||aR==cap)&&
zL!=max(1,Q+au.aj.bj)&&bU<4){zL=max(1,Q+au.aj.bj);bv=lo=1;hi=0;lowCost=highCost=-1;continue;}}if(aR>cap){lo=bv;lowGain=bj;lowCost=aR;
}else{hi=bv;highGain=bj;highCost=aR;if(bv==1||aR==cap)break;}if(!hi)bv=lo*8;else if(lowCost<0)bv=max(1.,hi/4);else{
bv=(lowGain-highGain)*aB/(lowCost-highCost);if(hi<=lo*1.000001||bv<=lo*(1.+1e-9)||bv>=hi*(1.-1e-9))break;}
}bv=xZ=lambdaUsed;if(bv<=1||sec()>=aX||cap==0||zL<=1)kB;const kA bL=log(zL)-1.+Q/zL-(aB-cap)*br;kA cT=au.df()-bL;
struct xc{kA cs;I64 money;int next;};vector<int>first(aj.size(),-1);vector<xc>xV;xV.reserve(65536);bW.clear();int calls=0;bool cO=false;
auto explore=[&](auto&& go,int bI,int prev,I64 cash,kA cA)->void{if((++calls&2047)==0&&(sec()>=aX||calls>=350000)){cO=true;kB;
}if(bI==end){if(cA>cT+1e-12){yH(bW);cT=au.df()-bL;}kB;
}pair<kA,int>choices[64];int count=0;for(int p=net[bI].begin;p<net[bI].end;++p){
const ab& x=aj[p];if(x.ba>cash)continue;kA value=cs(prev,x.u)+x.value;if(cA+value+(bv-1)*cash*br<=cT+1e-12)continue;if(count==64)break;
int j=count++;while(j&&choices[j-1].first<value){choices[j]=choices[j-1];--j;}choices[j]={value,p};
}for(int k=0;k<count&&!cO;++k){int p=choices[k].second;const ab& x=aj[p];I64 rest=cash-x.ba;
kA dd=cA+cs(prev,x.u)-x.ba*br;bool dominated=false;int*link=&first[p],cE=0;while(*link>=0&&cE++<32){xc& z=xV[*link];
if(z.money>=rest&&z.cs>=dd){dominated=true;break;}if(z.money<=rest&&z.cs<=dd)*link=z.next;else link=&z.next;
}if(dominated)continue;xV.push_back({dd,rest,first[p]});first[p]=int(xV.size())-1;bW.push_back(x.u);go(go,x.to,x.u,rest,dd);bW.pop_back();}
};explore(explore,0,n,cap,0.);}void xE(kA aX){using Set=bitset<Max>;if(bh&&n>16)kB;int peak=0;
for(int k=0;k<n;++k){int dj=0;for(int u=0;u<n;++u)dj+=Lo[u]<=k&&Hi[u]>=k;peak=max(peak,dj);
}if(peak>32&&n>20){Seq bT=xx();if(count(bT.begin(),bT.end(),-1)>4)kB;
}struct xe{Set de;uint64_t key;};uint64_t hashes[Max];uint64_t cD=913187;for(int u=0;u<n;++u){cD^=cD<<13;cD^=cD>>7;cD^=cD<<17;hashes[u]=cD;
}vector<xe>bx(1),bi;vector<af>net(1,{0,INF,0,0});vector<ab>aj;
vector<int>table(65536,-1),cL(65536,-1);int ao=0;for(int k=0;k<n;++k){Seq zT;int due=0;
for(int u=0;u<n;++u)if(Lo[u]<=k&&Hi[u]>=k){zT.push_back(u);if(Hi[u]==k)++due;
}sort(zT.begin(),zT.end(),[](int a,int b){kB Hi[a]<Hi[b];});bi.clear();int startNext=net.size();for(const auto& p:bx){
if((ao&255)==0&&(sec()>aX||aj.size()>680000||net.size()>240000))kB;
net[ao].begin=int(aj.size());int forced=-1;for(int j=0;j<due;++j)if(!p.de[zT[j]]){if(forced>=0){forced=-2;break;}forced=zT[j];
}int branches=0;if(forced!=-2)for(int u:zT){if(forced>=0&&Hi[u]>k)break;if(p.de[u]||(cf[u]&~p.de).any())continue;if(++branches>30)kB;
Set add=p.de;add.set(u);uint64_t key=p.key^hashes[u];int h=key&65535;while(cL[h]==k&&bi[table[h]].de!=add)h=(h+1)&65535;
if(cL[h]!=k){if(bi.size()>=25000)kB;cL[h]=k;table[h]=int(bi.size());bi.push_back({add,key});
net.push_back({net[ao].tok+job[u].tok,INF,0,0});}aj.push_back({u,startNext+table[h],net[ao].tok*job[u].fee,0});
}net[ao].end=int(aj.size());++ao;}if(bi.empty())kB;bx.swap(bi);}if(sec()<aX&&bx.size()==1)yD(net,aj,aX,false,true);
}struct ae{int yF,xW,yv,end;};struct ag{Seq seq;short pos[Max]{};struct xe{int tok,fee;ad operator-(xe b)const{kB{tok-b.tok,fee-b.fee};}
}cg[Max]{};ag()=default;Sol value;kA zM=0;I64 cap;explicit ag(Seq bN):seq(move(bN)),value(aZ(seq)),cap(aB){yr(0,n);
}void yr(int l,int r){for(int k=l;k<r;++k){int u=seq[k];pos[u]=k;cg[k+1]={cg[k].tok+int(job[u].tok),cg[k].fee+int(job[u].fee)};}
}int at(int i)const{kB i>=0&&i<n?seq[i]:n;}bool xX(ae m)const{if(bh)kB true;
auto[a,b,c,d]=m;if(b==c){if(b-a<=d-b){for(int i=a;i<b;i++){int u=seq[i];if(i+d-b>Hi[u])kB false;
for(int v:cd[u])if(unsigned(pos[v]-b)<unsigned(d-b))kB false;}for(int i=b;i<d;i++)if(i-b+a<Lo[seq[i]])kB false;
}else{for(int i=b;i<d;i++){int u=seq[i];if(i-b+a<Lo[u])kB false;for(int v:pre[u])if(unsigned(pos[v]-a)<unsigned(b-a))kB false;
}for(int i=a;i<b;i++)if(i+d-b>Hi[seq[i]])kB false;}kB true;}for(int i=a;i<b;++i){int u=seq[i];if(i+d-b>Hi[u])kB false;
for(int v:cd[u])if(pos[v]>=b&&pos[v]<d)kB false;}for(int i=c;i<d;++i){int u=seq[i];if(i-(c-a)<Lo[u])kB false;
for(int v:pre[u])if(pos[v]>=b&&pos[v]<c)kB false;}int yA=(d-c)-(b-a);if(yA>0){for(int k=b;k<c;++k)if(k+yA>Hi[seq[k]])kB false;
}else if(yA<0){for(int k=b;k<c;++k)if(k+yA<Lo[seq[k]])kB false;}kB true;
}kA test(ae m,kA zS,Sol& da,bool xU=false,kA draw=0,kA zc=0)const{auto[a,b,c,d]=m;if(a<0||d>n||a>=b||b>c||c>=d)kB zS;
if(!bh&&(a+d-b>Hi[seq[a]]||a<Lo[seq[c]]))kB zS;I64 aQ=0;if(!be){aQ=bf(cg[b]-cg[a],cg[d]-cg[b]);if(b!=c)aQ+=bf(cg[c]-cg[b],cg[d]-cg[c]);
}I64 aw=value.aw+aQ;if(aw>cap)kB zS;int bm=at(a-1),cS=at(d),x=seq[a],y=seq[b-1],u=seq[c],v=seq[d-1];
I64 z=I64(zV[bm][u])+zV[y][cS]-zV[bm][x]-zV[v][cS];if(b==c)z+=zV[v][x]-zV[y][u];else{
int f=seq[b],l=seq[c-1];z+=I64(zV[v][f])+zV[l][x]-zV[y][f]-zV[l][u];
}ac aU{int((z+4096)>>13),int((z+4096)&8191)-4096};kA charge=aQ*br+rho*aU.ct;if(aw>aB||value.aw>aB)
charge+=zM*br*(max(0LL,aw-aB)-max(0LL,value.aw-aB));if(draw)zS=zc*log(draw);
int ao=Q+value.aj.bj;kA bk=0;if(aU.bj){if(ao>0&&ao+aU.bj>0){kA r=kA(aU.bj)/ao;if(r-charge<=zS)kB draw?-1e50:zS;bk=log1p(r);
}else bk=aU.bj>0?250.:-250.;}kA deltaScore=bk-charge;if(deltaScore<=zS||(!xU&&!xX(m)))kB draw?-1e50:zS;da={aw,value.aj+aU};
kB deltaScore;}void xP(const ag& src,ae m,Sol da){auto[a,b,c,d]=m;seq.resize(n);
const int*y=src.seq.data();int*x=seq.data();memcpy(x,y,a*sizeof(*x));
memcpy(x+a,y+c,(d-c)*sizeof(*x));if(c>b)memcpy(x+a+d-c,y+b,(c-b)*sizeof(*x));
memcpy(x+a+d-b,y+a,(b-a)*sizeof(*x));memcpy(x+d,y+d,(n-d)*sizeof(*x));memcpy(pos,src.pos,n*sizeof(*pos));memcpy(cg,src.cg,(a+1)*sizeof(*cg));
memcpy(cg+d+1,src.cg+d+1,(n-d)*sizeof(*cg));yr(a,d);value=da;cap=src.cap;zM=src.zM;if(value.beats(au)||value.aw<aE.aw)bs(seq);
}void apply(ae m,Sol da){auto[a,b,c,d]=m;auto begin=seq.begin();if(b==c){int tmp[Max],*x=seq.data()+a;int l=b-a,h=d-b;if(l<=h){
memcpy(tmp,x,l*sizeof(int));memmove(x,x+l,h*sizeof(int));memcpy(x+h,tmp,l*sizeof(int));}else{
memcpy(tmp,x+l,h*sizeof(int));memmove(x+h,x,l*sizeof(int));memcpy(x,tmp,h*sizeof(int));}
}else if(b-a==d-c)swap_ranges(begin+a,begin+b,begin+c);else{rotate(begin+a,begin+c,begin+d);rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}yr(a,d);value=da;if(value.beats(au)||value.aw<aE.aw)bs(seq);
}void aT(kA aX,int sweeps){cap=max(aB,value.aw);zM=value.aw>aB?1e9:0;Seq xk(n);
iota(xk.begin(),xk.end(),0);const int zG[]={1,2,3,1,4,6,8,2};for(int bU=0;bU<sweeps&&sec()<aX;++bU){int len=zG[bU%8];
for(int k=n-1;k>0;--k)swap(xk[k],xk[rnd(k+1)]);for(int i:xk){int end=i+len;if(end>n)continue;if((i&15)==0&&sec()>=aX)kB;
kA zS=1e-13;Sol da;ae aq{};auto consider=[&](ae m){Sol dd;kA d=test(m,zS,dd);if(d>zS){zS=d;aq=m;da=dd;}
};int lo=Lo[seq[i]],hi=Hi[seq[end-1]]-len+1;for(int j=i-1;j>=lo;--j){if(Hi[seq[j]]<j+len)break;consider({j,i,i,end});
}for(int j=i+1;j<=hi;++j){if(Lo[seq[j+len-1]]>j-1)break;consider({i,end,end,j+len});}if(len<=3){for(int j=end+1;j<=hi;++j)
if(Lo[seq[j]]<=i)consider({i,end,j,j+len});}if(aq.end){apply(aq,da);cap=max(aB,value.aw);}}}}
};vector<int>bP[Max],inE[Max];void ym(){int cH=0;for(int i=0;i<n;i++)cH+=Hi[i]-Lo[i];
pr=cH>=70*n&&n>50&&sec()<1.14;if(pr&&!be&&aB>=aE.aw&&aB-aE.aw<=aB/82)
yo=clamp(.047*aB/(aB-aE.aw+.001*aB),1.,32.);kA zL=max(1.,Q+88000.*(n-1));if(au.aw<=aB)zL=max(zL*.8,kA(Q+au.aj.bj));Seq s=cY;
sort(s.begin(),s.end(),[](int i,int j){kB bf(job[i],job[j])>0;});int loc[Max];
ad cum[Max];for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+job[s[i]];}static float zQ[Max][Max];for(int i=0;i<n;i++)for(int j=0;j<n;j++){
kA z=rho*arc[i][j].ct-arc[i][j].bj/zL;if(!be){ad p=job[i]+job[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);int l=a+1,h=b;while(l<h){
int k=(l+h)/2;if(bf(job[s[k]],p)>0)l=k+1;else h=k;}I64 d=bf(job[s[a]],cum[l]-cum[a+1])+bf(cum[b]-cum[l],job[s[b]]);
if(loc[i]>loc[j])d+=bf(job[j],job[i]);z+=d*br*.95*yo;}zQ[i][j]=z;}if(pr){xm([&](int i,int j){
kB cf[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(cP[i]&cf[j]).any()?0.:-kA(zQ[i][j]);},be?.34:.64,15,sec()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)zQ[i][j]+=.82*(zI[0][i]+zI[1][j]);
}for(int u=0;u<n;++u)for(bool backward:{false,true}){vector<pair<kA,int>>cm;
for(int v=0;v<n;++v)if(u!=v){int i=backward?v:u,j=backward?u:v;if(cf[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(cP[i]&cf[j]).any())continue;
cm.emplace_back(zQ[i][j],v);}int count=min(18,int(cm.size()));partial_sort(cm.begin(),cm.begin()+count,cm.end());
auto& list=backward?inE[u]:bP[u];list.clear();for(int k=0;k<count;k++)list.push_back(cm[k].second);}
}ae yk(const ag& bW){int i=rnd(n),j=0;unsigned bt=rnd(16);if(bt<8){int u=bW.seq[i];
bool rev=bt&1;const auto& wanted=rev?inE[u]:bP[u];if(wanted.empty())kB{};
int rank=min(rnd(wanted.size()),rnd(wanted.size()));j=bW.pos[wanted[rank]];if(rev)swap(i,j);if(j==i+1)kB{};
int len=1;if(bt>=2)len+=rnd(bt>=6?min(33,n):7);if(rnd(2)){if(j>i)kB{i+1,j,j,min(n,j+len)};kB{j,min(i,j+len),min(i,j+len),i+1};
}if(j>i)kB{max(0,i+1-len),i+1,i+1,j};int cI=max(j+1,i+1-len);kB{j,cI,cI,i+1};
}if(bt>=13)j=rnd(n);else{int ck=min(n,bt<11?13:49);j=i+rnd(2*ck+1)-ck;if(j<0||j>=n)kB{};}if(i==j)kB{};if(i>j)swap(i,j);int cH=j+1-i;
if(bt==8||bt==11||bt==13)kB{i,i+1,j,j+1};if(bt==9||bt==12||bt==14){
int left=1+rnd(min(cH/2,8));int right=rnd(2)?left:1+rnd(min(cH-left,8));kB{i,i+left,j+1-right,j+1};
}int len=1+rnd(min(cH-1,12));int k=rnd(2)?i+len:j+1-len;kB{i,k,k,j+1};}void xL(ag& r,kA cU){int i=rnd(n);int len=1;
if(rnd(3))len+=rnd(min(n-i,rnd(3)?4:14));int e=i+len;const Seq& seq=r.seq;int lo=0,hi=n-len;
for(int j=i;j<e;++j){int u=seq[j];lo=max(lo,Lo[u]-(j-i));hi=min(hi,Hi[u]-(j-i));for(int p:pre[u])if(r.pos[p]<i)lo=max(lo,r.pos[p]+1);
for(int s:cd[u])if(r.pos[s]>=e)hi=min(hi,r.pos[s]-len);}if(lo==i&&hi==i)kB;const int x=seq[i],y=seq[e-1];
const kA slope=1./max(1,Q+r.value.aj.bj);auto aW=[&](int a,int b){int e=zV[a][b];kB(e>>13)*slope-(e&8191)*rho;
};auto insert=[&](int a,int b){kB aW(a,x)+aW(y,b)-aW(a,b);};ad xY=r.cg[e]-r.cg[i];kA cC[Max];I64 zb=r.cap-r.value.aw;
cC[i]=insert(r.at(i-1),r.at(e));kA aq=cC[i];for(int j=i-1;j>=lo;--j){int u=seq[j];
if(Hi[u]<j+len){lo=j+1;break;}I64 aJ=bf(r.cg[i]-r.cg[j],xY);cC[j]=aJ<=zb?insert(r.at(j-1),u)-aJ*br:-1e80;aq=max(aq,cC[j]);
}for(int j=i+1;j<=hi;++j){int u=seq[j+len-1];if(Lo[u]>j-1){hi=j-1;break;}
I64 aJ=bf(xY,r.cg[j+len]-r.cg[e]);cC[j]=aJ<=zb?insert(u,r.at(j+len))-aJ*br:-1e80;aq=max(aq,cC[j]);
}if(lo==hi)kB;kA sum=0;for(int j=lo;j<=hi;++j){if(cC[j]+9*cU>aq)sum+=exp((cC[j]-aq)/cU);cC[j]=sum;
}int j=lower_bound(cC+lo,cC+hi+1,cu()*sum)-cC;if(j==i||j>hi)kB;
ae m=j<i?ae{j,i,i,e}:ae{i,e,e,j+len};Sol da;if(r.test(m,-1e50,da,true)>-1e50)r.apply(m,da);
}void aI(Seq a,Seq b,bool am,kA aX){if(a==b||sec()>=aX)kB;
if(am){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}int ia[Max],ib[Max];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}struct Pair{int x,y;};
vector<Pair>bx(1,{0,0}),next;vector<af>net;vector<ab>aj;net.reserve(12*n);aj.reserve(20*n);
net.push_back({0,INF,0,0});int index[Max]={},at=0;for(int k=0;k<n;++k){if((k&15)==0&&sec()>=aX)kB;
int bL=net.size();next.clear();for(auto entry:bx){int x=entry.x,y=entry.y;net[at].begin=int(aj.size());auto extend=[&](int u){
int pos=am?n-1-k:k;if(pos<Lo[u]||pos>Hi[u])kB;int i=x,j=y;while(i<n&&(a[i]==u||ib[a[i]]<y))++i;while(j<n&&(b[j]==u||ia[b[j]]<x))++j;
ad cN=job[u];if(am)swap(cN.tok,cN.fee);if(index[i]<bL){index[i]=int(net.size());
net.push_back({net[at].tok+cN.tok,INF,0,0});next.push_back({i,j});}aj.push_back({u,index[i],net[at].tok*cN.fee,0});
};extend(a[x]);if(a[x]!=b[y])extend(b[y]);net[at++].end=int(aj.size());}if(next.empty())kB;bx.swap(next);}yD(net,aj,aX,am);
}void xp(ag& r,kA cU){int k=rnd(n),u=r.seq[k];bool am=rnd(2);const auto& adj=am?inE[u]:bP[u];if(adj.empty())kB;
int v=adj[min(rnd(adj.size()),rnd(adj.size()))],j=r.pos[v];if(am)swap(k,j);if(j==k+1)kB;
ae aq{};Sol cb;kA bA=cU*log(cu());auto bK=[&](ae m){Sol val;kA d=r.test(m,bA,val);if(d>bA){bA=d;aq=m;cb=val;}
};if(k<j){int i=k+1;int maxLeft=min(j-i,Hi[r.seq[i]]-i);if(Lo[r.seq[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});for(int s=1;s<=b;++s){if(Lo[r.seq[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){if(j+s-t>Hi[r.seq[i]])continue;bK({i,i+t,j,j+s});}}}for(int h=1;h<=min(11,i);++h)bK({i-h,i,i,j});
}else{for(int h=1;h<=min(14,(k-j+2)/2);++h){bK({j,j+h,j+h,k+1});if(k+1-j!=2*h)bK({j,k+1-h,k+1-h,k+1});}}if(aq.end)r.apply(aq,cb);
}void xl(ag& cx,kA aX,int ca){kA begin=sec();if(aX<=begin)kB;
bool cX=!be&&aE.aw>=aB-aB/200;kA bn=(ca%3==0?.15:ca%3==1?.075:.24)/n;if(be&&bh)bn*=.48;if(!be&&bh&&!ca)bn=.094/n;
if(!cX&&!be&&ca)bn=(ca%3==1?.054:ca%3==2?.082:.117)/n;kA yg=.15;Seq zD=cx.seq;cx.cap=cX&&ca%3!=0?aB+aB/500:aB;for(;;){
kA t=(sec()-begin)/(aX-begin);if(t>=1.)break;kA cU=bn*exp((cX||be?-4.35:ca?-1.55:-2.15)*t);if(t>yg&&!bh&&!cX){Seq au=ans;
aI(au,cx.seq,ca&1,min(aX,sec()+.006));aI(zD,cx.seq,!(ca&1),min(aX,sec()+.006));zD=cx.seq;yg+=.16;
}cx.zM=5+200*t*t*t;if(t>.83&&cx.value.aw>aB)cx=ag(ans);if(t>.83)cx.cap=aB;if(!cX&&!be){for(int k=0;k<100;++k)xp(cx,cU*.87);int ye=bh?10:52;
for(int k=0;k<ye;++k)xL(cx,cU*.92);}for(int cN=0,cZ=cX||be?1024:448;cN<cZ;++cN){ae move=yk(cx);if(!move.end)continue;
Sol da;if(cx.test(move,-1e50,da,false,cu(),cU)>-1e50)cx.apply(move,da);}}}Seq xI(Seq ref,int ck,int dj,bool cr,kA fee,
kA av,kA aX,bool optimize=false){using aa=uint64_t;if(sec()>=aX||int(ref.size())!=n)kB{};if(cr)reverse(ref.begin(),ref.end());
int loc[Max],rel[Max],due[Max];for(int i=0;i<n;++i){int u=ref[i];loc[u]=i;
rel[u]=max(i-ck,cr?n-1-Hi[u]:Lo[u]);due[u]=min(i+ck,cr?n-1-Lo[u]:Hi[u]);
}kA zL=max(1,Q+au.aj.bj);auto worth=[&](int u,int v){const ac& e=cr?arc[v][u]:arc[u][v];kB n*(e.bj/zL-rho*e.ct);
};kA row[Max]={},col[Max]={};for(int cN=0;cN<(optimize?4:8)&&av>0;++cN){for(int a=0;a<=n;++a){
kA first=-1e10,second=-1e10;int left=a==n?0:max(0,loc[a]-2*ck-1);
int right=a==n?n:min(n,loc[a]+2*ck+2);for(int j=left;j<=right;++j){int b=j==right?n:ref[j];if(a==b)continue;
int u=(cN&1)?b:a,v=(cN&1)?a:b;if(u==n){if(rel[v])continue;}else if(v==n){if(due[u]<n-1)continue;}else if(rel[u]+1>due[v]||due[u]+1<rel[v]||
(cr?cf[v][u]:cf[u][v]))continue;kA z=worth(u,v)-((cN&1)?row[u]:col[v]);if(z>first){second=first;first=z;}else if(z>second)second=z;
}if(first>-1e9)(cN&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;}
}vector<kA>cn((n+1)*(n+1));for(int u=0;u<=n;++u)for(int v=0;v<=n;++v)
cn[u*(n+1)+v]=worth(u,v)-av*(row[u]+col[v]);struct xi{int u,ci;};struct End{kA cA;int u,ci;};struct Group{aa bE;End aq,bO;};vector<xi>xM;
xM.reserve(2*dj*n);vector<Group>zR,next;const End empty{-1e80,n,-1};
zR.push_back({(aa(1)<<ck)-1,{0,n,-1},empty});int size=1;while(size<dj*(4*ck+8))size*=2;
vector<int>slot(size,-1),cL(size,-1);vector<aa>keys(size);next.reserve(dj*(ck+2));
vector<af>net;vector<ab>aj;struct Proposal{int from,u,aF;};vector<Proposal>list;
vector<int>za;int baseLayer=0;if(optimize){net.reserve(n*dj+1);net.push_back({0,INF,0,0});
aj.reserve(min(650000,n*dj*4));list.reserve(dj*(ck+2));za.resize(dj*(ck+2)+1);}const kA unit=(cr?-1.:1.)*n*fee*br;for(int k=0;k<n;++k){
if((k&3)==0&&sec()>=aX)kB{};int left=k-ck,right=min(n-1,k+ck);aa bH[64]={},aO[64]={},released=0;aa full=(aa(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){int u=ref[j],p=j-left;if(rel[u]<=k)released|=aa(1)<<p;
aO[max(0,due[u]-k)]|=aa(1)<<p;for(int a:(cr?cd[u]:pre[u]))
if(loc[a]>=left)bH[p]|=aa(1)<<(loc[a]-left);}int dueAt[64],events=0;for(int d=0;d<ck;d++){if(aO[d])dueAt[events++]=d;if(d)aO[d]|=aO[d-1];}
kA gate=-1e80;next.clear();list.clear();for(const Group& g:zR){if(!optimize && &g-zR.data()==dj/8 && int(next.size())>dj/3){
static kA sample[20000];for(int i=0;i<int(next.size());i++)sample[i]=next[i].aq.cA;
int h=dj/5;nth_element(sample,sample+h,sample+next.size(),greater<kA>());gate=sample[h]-.05;}aa remaining=full&~g.bE;
aa ah=remaining&released;if(!(g.bE&1))ah&=1;for(int ev=0;ev<events&&ah;++ev){
int d=dueAt[ev];aa zW=remaining&aO[d];if(__builtin_popcountll(zW)>=d+1){ah&=zW;break;}
}if(!ah)continue;const kA*a=&cn[g.aq.u*(n+1)];const kA*b=&cn[g.bO.u*(n+1)];
ad crossed;while(ah){int p=__builtin_ctzll(remaining);int u=ref[left+p];aa bit=aa(1)<<p;
remaining^=bit;if(ah&bit){ah^=bit;if(!(bH[p]&~g.bE)){kA s=g.aq.cA+a[u],t=g.bO.cA+b[u];
kA value=max(s,t)-unit*bf(crossed,job[u]);if(k==n-1)value+=cn[u*(n+1)+n];
if(value<gate&&((g.bE|bit)>>1)!=((aa(1)<<ck)-1)){crossed=crossed+job[u];continue;}End end{value,u,s>=t?g.aq.ci:g.bO.ci};aa aF=(g.bE|bit)>>1;
int h=int((aF*11995408973635179863ULL)>>(64-__builtin_ctz(size)));while(cL[h]==k&&keys[h]!=aF)h=(h+1)&(size-1);
if(cL[h]!=k){cL[h]=k;keys[h]=aF;slot[h]=int(next.size());next.push_back({aF,end,empty});
}else{auto& e=next[slot[h]];if(end.cA>e.aq.cA){e.bO=e.aq;e.aq=end;}else if(end.cA>e.bO.cA)e.bO=end;
}if(optimize)list.push_back({baseLayer+int(&g-zR.data()),u,slot[h]});}}crossed=crossed+job[u];}
}if(next.empty())kB{};int generated=next.size();if(int(next.size())>dj){nth_element(next.begin(),next.begin()+dj,next.end(),
[](const Group& a,const Group& b){kB a.aq.cA>b.aq.cA;});{aa ys=(aa(1)<<ck)-1;
int hash=int((ys*11995408973635179863ULL)>>(64-__builtin_ctz(size)));while(cL[hash]==k&&keys[hash]!=ys)hash=(hash+1)&(size-1);
if(cL[hash]==k)for(int i=dj;i<int(next.size());++i)if(next[i].bE==ys){swap(next[i],next[dj-1]);break;}}next.resize(dj);
}if(optimize){int bL=net.size();net.resize(bL+next.size(),{0,INF,0,0});
fill_n(za.begin(),generated,-1);for(int i=0;i<int(next.size());++i){aa key=next[i].bE;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));while(cL[h]==k&&keys[h]!=key)h=(h+1)&(size-1);if(cL[h]!=k)kB{};
za[slot[h]]=bL+i;}int it=0;for(int j=baseLayer;j<bL;++j){af& bI=net[j];bI.begin=aj.size();
for(;it<int(list.size())&&list[it].from==j;++it){const auto& x=list[it];int to=za[x.aF];if(to<0)continue;
int u=x.u;ad cN=job[u];if(cr)swap(cN.tok,cN.fee);net[to].tok=bI.tok+cN.tok;aj.push_back({u,to,bI.tok*cN.fee,0});}bI.end=aj.size();
}baseLayer=bL;if(aj.size()>850000)kB{};}for(auto& g:next){auto save=[&](End& e){xM.push_back({e.u,e.ci});e.ci=int(xM.size())-1;
};save(g.aq);if(g.bO.cA>-1e75)save(g.bO);}zR.swap(next);}Seq bW;for(int i=zR[0].aq.ci;i>=0;i=xM[i].ci)bW.push_back(xM[i].u);
if(!cr)reverse(bW.begin(),bW.end());bs(bW);if(optimize&&sec()<aX)yD(net,aj,aX,cr);kB bW;
}void xo(Seq ao,int w,kA aX){if(sec()>=aX||ao.empty())kB;vector<af>net;
vector<ab>aj;net.reserve(65536);aj.reserve(230000);net.push_back({0,INF,0,0});
vector<int>masks(1,(1<<w)-1),next;vector<int>lookup(1<<(2*w),-1);int di[Max],zK[Max];for(int k=0;k<n;++k)di[ao[k]]=k;
int startLayer=0;for(int k=0;k<n;++k){if((k&7)==0&&sec()>=aX)kB;int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){int u=ao[j];int bE=0;for(int p:pre[u])if(di[p]>=left)bE|=1<<(di[p]-left);zK[j-left]=bE;
}int nextLayer=net.size();next.clear();unsigned ah=0;for(int i=max(0,left);i<=right;++i){int u=ao[i];if(Lo[u]<=k&&k<=Hi[u])ah|=1u<<(i-left);
}for(int bE:masks){int id=startLayer++;net[id].begin=aj.size();I64 tok=net[id].tok;
unsigned bM=(bE&1)?ah&~bE:ah&1;for(;bM;bM&=bM-1){int j=__builtin_ctz(bM);if(zK[j]&~bE)continue;int u=ao[left+j],aF=(bE|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(aF)>>w)>(w==7?2:1))continue;if(lookup[aF]<nextLayer){
lookup[aF]=net.size();net.push_back({tok+job[u].tok,INF,0,0});next.push_back(aF);}aj.push_back({u,lookup[aF],tok*job[u].fee,0});
}net[id].end=aj.size();}masks.swap(next);if(aj.size()>800000||masks.empty())kB;}yD(net,aj,aX);
}void yt(const Seq& bW,kA aX,int rounds){Seq bB[2];int run=1+rnd(6),cG=0;for(int u:bW){if(!rnd(run))cG^=1;bB[cG].push_back(u);
}xR(bB[0],bB[1],aX,rounds);}void rescue(kA aX){for(int k=0;k<90&&sec()<aX&&au.aw>aB;++k){bool back=k%2,unique;
auto& net=back?pre:cd;for(int u:cY){auto& aj=net[u];for(int i=int(aj.size())-1;i>0;--i)swap(aj[i],aj[rnd(i+1)]);
}Seq bW=xv(xx(back),back,unique);bs(bW);if(au.aw>aB)bs(cz(bW,back,0));}for(int it=0;au.aw>aB&&sec()<aX;++it){if(!al.empty()){ag work(al);
work.aT(min(aX,sec()+.08),12);if(au.aw>aB)xo(al,4,aX);if(au.aw>aB&&sec()<aX)
xI(al,14+it%3*5,160,it%2,1e11,0.,min(aX,sec()+.25),true);if(au.aw<=aB)kB;for(int t=0;t<4&&sec()<aX;++t)yt(al,aX,0);
}if(au.aw<=aB)kB;Seq bT(n,-1);bool back=it%2,unique;for(int u:cY){auto& bM=back?cd[u]:pre[u];if(!bM.empty())bT[u]=bM[rnd(bM.size())];
}Seq bW=xv(bT,back,unique);bs(bW);for(int dir=0;dir<2;++dir){Seq da=cz(bW,dir,0);
bs(da);if(au.aw<=aB)kB;if(!da.empty()&&sec()<aX){ag repair(da);repair.aT(min(aX,sec()+.04),8);}}}
}Seq xq(const Seq& ys,kA xT,bool xS){struct Block{Seq bW;int rel,due;kA aD;bitset<Max>in,prev,next;
};vector<Block>ax(n);int bQ[Max],location[Max];for(int k=0;k<n;++k){int u=ys[k];
bQ[u]=u;location[u]=k;auto& b=ax[u];b.bW={u};b.rel=Lo[u];b.due=Hi[u];b.prev=cf[u];b.next=cP[u];b.in.set(u);b.aD=k;
}auto profit=[&](int u,int v){kB n*(arc[u][v].bj/max(1.,Q+88000.*(n-1))-arc[u][v].ct*rho);
};vector<tuple<kA,int,int>>bids;for(int u=0;u<n;++u){const auto& out=bP[u];
for(int v:out){const auto& in=inE[v];if(in.empty())continue;kA cA=profit(u,v);
kA row=out[0]==v&&out.size()>1?profit(u,out[1]):profit(u,out[0]);
kA col=in[0]==u&&in.size()>1?profit(in[1],v):profit(in[0],v);kA aU=cA-.5*(row+col);
kA dh=aU+.27*cA+xT*(cu()-.5);dh-=.12*abs(location[u]-location[v])/n;if(dh>.034)bids.emplace_back(-dh,u,v);}
}sort(bids.begin(),bids.end());for(auto[bid,u,v]:bids){int a=bQ[u],b=bQ[v];if(a==b)continue;
auto& x=ax[a];auto& y=ax[b];int len=x.bW.size(),sz=len+y.bW.size();if(sz>30||x.bW.back()!=u||y.bW.front()!=v||(x.prev&y.in).any())continue;
auto all=x.in|y.in;auto pre=(x.prev|y.prev)&~all;auto cd=(x.next|y.next)&~all;if((pre&cd).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});int hi=min({x.due,y.due-len,n-sz-int(cd.count())});if(lo>hi)continue;for(int z:y.bW)bQ[z]=a;
x.bW.insert(x.bW.end(),y.bW.begin(),y.bW.end());x.rel=lo;x.due=hi;x.in=all;x.prev=pre;x.next=cd;x.aD+=y.aD;y.bW.clear();
}vector<pair<kA,int>>sorted;for(int a=0;a<n;++a){auto& b=ax[a];if(b.bW.empty())continue;
kA k=b.aD/b.bW.size();kA place=.75*k+.25*(b.rel+b.due+b.bW.size()-1)*.5;sorted.emplace_back(place,a);
}sort(sorted.begin(),sorted.end());Seq hint;for(auto[t,a]:sorted){auto& bW=ax[a].bW;hint.insert(hint.end(),bW.begin(),bW.end());
}kB cz(hint,xS,0);}void chase(kA cO,kA bn){if(n<6||sec()>=cO)kB;kA begin=sec();int db=0;
struct xj{float c;int ya;kA gap;};static xj xO[Max][Max];static int cL=0;
kA denom=1./max(1,Q+au.aj.bj);kA out[Max]={},in[Max]={};auto w=[&](int u,int v){ac z=arc[u][v];kB z.bj*denom-z.ct*rho;
};for(int i=0;i<n;i++){if(!bP[i].empty())out[i]=w(i,bP[i][0]);if(!inE[i].empty())in[i]=w(inE[i][0],i);
}if(pr)for(int i=0;i<n;i++){out[i]=.095*out[i]+1.81*zI[0][i];in[i]=.095*in[i]+1.81*zI[1][i];}auto bD=[&](int u,int v){kB xO[u][v].gap;};
int cH=0;for(int i=0;i<n;i++)cH+=Hi[i]-Lo[i];bool yf=cH<n*100;int yq=0;for(int i=0;i<n;i++)yq+=pre[i].empty();bool zZ=!be&&!bh&&yq*7>=n;
kA zL=bn/n;int cE[Max]={},yJ=0;Seq zR=ans;kA prev=au.df();for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){kA t=w(i,j);
xO[i][j]={float(t),0,i==n||j==n?0.:.5*(out[i]+in[j])-t};}static float zJ[Max][Max];vector<pair<int,int>>touched;auto cZ=[&](const Seq& a){
kA p=0;for(int j=1;j<n;j++)p+=zJ[a[j-1]][a[j]];kB p;
};auto reset=[&](){for(auto[u,v]:touched){zJ[u][v]=0;xO[u][v].c=w(u,v);}touched.clear();
};auto bump=[&](int k){int u=zR[k-1],v=zR[k];if(!zJ[u][v])touched.push_back({u,v});zJ[u][v]+=.064/n;xO[u][v].c=w(u,v)-zJ[u][v];
};kA xC=.029/n,wgt[4]={1,1,1,1};int cK=0,ai=6;ag cv(ans),r;kA bR=0;while(sec()<cO){kA rent=0;if(yo>1){prev=cv.value.df()-bR;
rent=(yo-1)*br*clamp(6.2*(cO-sec())/(cO-begin)-.54,0.,1.);}kA bS=bR,yh=0;Seq az;kA bC=-1e90;kA as=au.df();++db;++cL;int op=0;
kA ticket=cu()*accumulate(wgt,wgt+4,0.);while(op<3&&(ticket-=wgt[op])>0)op++;int aS=4+rnd(ai);kA credit=db%5==0?.25:db%5==1?.76:.56;
kA floorGap=(db%3==0?.28:.43)/n;bool aH=rnd(2);kA zc=zL*(.3+cu())*(1.25-.82*(sec()-begin)/(cO-begin));bool xH=db%6==0;
int cut=rnd(n+1);if(op==0&&cut){auto& list=bP[cv.at(cut-1)];if(!list.empty())cut=cv.pos[list[rnd(min(7,int(list.size())))]];
}if(op==3){int l=min(n-1,aS);cut=rnd(n+1-l);if(rnd(2))cut+=l;}for(int z=op==1?2+rnd(14):0;z>0;--z){int k=1+rnd(n-1);
if(bD(cv.at(k-1),cv.at(k))>bD(cv.at(cut-1),cv.at(cut)))cut=k;}bool beam=yo>1||((zZ||!yf)&&rnd(8));if(beam){struct xb{ag r;int zW;kA zM;
};struct xd{ae m;Sol v;int next,who,u,vv;kA cA,tax;};static xb pool[2][7];xb*bx=pool[0],*queue=pool[1];int zA=1;bx[0].zW=cut;bx[0].zM=bR;
kA keepOpen=.81+.14*cu();int zB=4+rnd(4);for(int z=0;z<min(aS,17)&&sec()<cO;z++){
xd top[10];int num=0;kA zS=prev-.24/n;kA zC=au.df();for(int j=0;j<zA;j++){
auto& bI=bx[j];auto& p=z?bI.r:cv;int k=bI.zW;xO[p.at(k-1)][p.at(k)].ya=cL;kA ao=p.value.df()-bI.zM;auto xD=[&](auto item){
constexpr int bG=decltype(item)::value;auto xn=[&](int a,int b,int d,int u,int v,I64 aQ,kA val){if(val+.3*zc<=zS)kB;
val+=.3*zc*cu();if(val<=zS)kB;int pos=num;for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){pos=r;break;}
if(pos<num&&val<=top[pos].cA)kB;int l=p.at(a-1),x=p.seq[a],m=p.seq[b-1],y=p.seq[b],h=p.seq[d-1],t=p.at(d);
ae mv{a,b,b,d};Sol tsol;if(bG!=1&&!p.xX(mv))kB;
tsol={p.value.aw+aQ,p.value.aj+arc[l][y]+arc[m][t]+arc[h][x]-arc[l][x]-arc[m][y]-arc[h][t]};if(tsol.df()>zC+1e-13)val=1e10;
kA pen=bI.zM+zJ[l][y]+zJ[m][t]+zJ[h][x]-zJ[l][x]-zJ[m][y]-zJ[h][t];if(pos==num)num=min(num+1,zB);
while(pos&&top[pos-1].cA<val){top[pos]=top[pos-1];pos--;}top[pos]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};if(num==zB)zS=top[num-1].cA;
};auto push=[&](int a,int b,int d)__attribute__((always_inline)){if(a<0||d>n||a>=b||b>=d)kB;
if constexpr(bG!=1)if(a+d-b>Hi[p.seq[a]]||Lo[p.seq[b]]>a)kB;int l=p.at(a-1),x=p.seq[a],m=p.seq[b-1],y=p.seq[b],h=p.seq[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;if(xO[u][v].ya==cL)kB;
I64 aQ=bG==0?0:bf(p.cg[b]-p.cg[a],p.cg[d]-p.cg[b]);if(bG&&p.value.aw+aQ>aB)kB;
kA q=ao+xO[l][y].c+xO[m][t].c+xO[h][x].c-xO[l][x].c-xO[m][y].c-xO[h][t].c-aQ*br;
kA val=q+keepOpen*bD(u,v)-rent*(p.value.aw+aQ-cv.value.aw);xn(a,b,d,u,v,aQ,val);
};if constexpr(bG<2){int a[50],b[50],A=0,B=0;bitset<Max>F,G;F.set(k);G.set(k);
auto add=[&](int i,bool left){if(i<0||i>n)kB;if(left&&!F[i])a[A++]=i,F.set(i);if(!left&&!G[i])b[B++]=i,G.set(i);
};int h=z?4:7;for(int s=-h;s<=h;s++)add(k+s,true),add(k+s,false);int l=A,r=B;
if(k)for(int v:bP[p.seq[k-1]]){add(p.pos[v],true);if(A-l>=(z?10:15))break;
}if(k<n)for(int v:inE[p.seq[k]]){add(1+p.pos[v],false);if(B-r>=(z?10:15))break;}struct Side{int i,l,r;float old,bi;ad off;
};int bw=p.at(k-1),bm=p.at(k);float old=xO[bw][bm].c;auto xY=[&](int i,bool left){int l=p.at(i-1),r=p.at(i);
kB Side{i,l,r,xO[l][r].c,left?xO[bw][r].c:xO[l][bm].c,p.cg[i]-p.cg[k]};
};auto testPair=[&](const Side& L,const Side& R)__attribute__((always_inline)){
int i=L.i,jj=R.i;int a,b,d;if(k<i&&i<jj)a=k,b=i,d=jj;else if(i<jj&&jj<k)a=i,b=jj,d=k;else if(jj<k&&k<i)a=jj,b=k,d=i;else kB;
if constexpr(bG==0)if(a+d-b>Hi[p.seq[a]]||Lo[p.seq[b]]>a)kB;auto& e=xO[L.l][R.r];if(e.ya==cL)kB;
I64 aQ=0;if constexpr(bG==1){aQ=bf(L.off,R.off);if(p.value.aw+aQ>aB)kB;}kA q;if(a==k)q=ao+L.bi+e.c+R.bi-old-L.old-R.old;
else if(d==k)q=ao+e.c+R.bi+L.bi-L.old-R.old-old;else q=ao+R.bi+L.bi+e.c-R.old-old-L.old;
q-=aQ*br;kA val=q+keepOpen*e.gap-rent*(p.value.aw+aQ-cv.value.aw);if(val+.3*zc>zS)xn(a,b,d,L.l,R.r,aQ,val);
};Side left[50],right[50];for(int y=0;y<B;y++)right[y]=xY(b[y],false);
for(int x=0;x<A;x++){left[x]=xY(a[x],true);for(int y=0;y<B;y++)testPair(left[x],right[y]);
}for(int x=l;x<A;x++)for(int t=1;t<=h+1;t++){int v=a[x]+t;if(v<=n&&!G[v])testPair(left[x],xY(v,false));
}for(int y=r;y<B;y++)for(int t=1;t<=h+1;t++){int u=b[y]-t;if(u>=0&&!F[u])testPair(xY(u,true),right[y]);}
}else{int L=z?7:10;if(k){int cnt=zZ?(z?6:10):(z?10:14);for(int u:bP[p.seq[k-1]]){
int i=p.pos[u];if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}if(!--cnt)break;}
}if(k<n){int cnt=zZ?(z?6:10):(z?10:14);for(int u:inE[p.seq[k]]){int i=p.pos[u]+1;
if(i<k)for(int w=1;w<=L;w++){push(i-w,i,k);if(w<4)push(i,k,k+w);}if(!--cnt)break;}
}int r=zZ?(z?6:12):(z?13:23);for(int i=1;i<=r;i++)for(int w=1;w<=3;w++){push(k,k+i,k+i+w);push(k-i-w,k-i,k);if(w<=2)push(k-i,k,k+w);}}
};if(zZ&&db%9){int reach=z?(z<3?5:4):8;auto zE=[&](int a,int b,int c,int d){
int l=p.at(a-1),x=p.seq[a],m=p.seq[b-1],f=p.seq[b],w=p.seq[c-1],y=p.seq[c],r=p.seq[d-1],t=p.at(d);
int sh=(d-c)-(b-a);if(sh<0&&(Lo[f]>b+sh||Lo[w]>c-1+sh))kB;if(sh>0&&(Hi[f]<b+sh||Hi[w]<c-1+sh))kB;
I64 aQ=bf(p.cg[b]-p.cg[a],p.cg[d]-p.cg[b])+bf(p.cg[c]-p.cg[b],p.cg[d]-p.cg[c]);if(p.value.aw+aQ>aB)kB;
kA val=ao+xO[l][y].c+xO[w][x].c+xO[m][t].c+xO[r][f].c-xO[l][x].c-xO[m][f].c-xO[w][y].c-xO[r][t].c-aQ*br-rent*(p.value.aw+aQ-cv.value.aw);
int next=a,u=l,v=y;kA g=bD(l,y);auto update=[&](int i,int j,int index){kA h=bD(i,j);if(h>g)u=i,v=j,next=index,g=h;
};update(w,x,c+sh);update(m,t,d);update(r,f,b+sh);val+=keepOpen*g;if(val+zc*.27<=zS||xO[u][v].ya==cL)kB;
val+=zc*.27*cu();if(val<=zS)kB;int pos=num;for(int q=0;q<num;q++)if(top[q].u==u&&top[q].vv==v){pos=q;break;}
if(pos<num&&top[pos].cA>=val)kB;ae mv{a,b,c,d};if(sh>0){for(int i=b;i<c;i++)if(i+sh>Hi[p.seq[i]])kB;
}else if(sh<0){for(int i=b;i<c;i++)if(i+sh<Lo[p.seq[i]])kB;}
Sol exact{p.value.aw+aQ,p.value.aj+arc[l][y]+arc[w][x]+arc[m][t]+arc[r][f]-arc[l][x]-arc[m][f]-arc[w][y]-arc[r][t]};
if(exact.df()>zC+1e-13)val=1e10;kA tax=bI.zM+zJ[l][y]+zJ[w][x]+zJ[m][t]+zJ[r][f]-zJ[l][x]-zJ[m][f]-zJ[w][y]-zJ[r][t];
if(pos==num)num=min(num+1,zB);while(pos&&top[pos-1].cA<val){top[pos]=top[pos-1];pos--;}
top[pos]={mv,exact,next,j,u,v,val,tax};if(num==zB)zS=top[num-1].cA;};bitset<Max>cE;struct CutMemo{int right[8],left[8],until[8];
};CutMemo mem[2];for(int rev=0;rev<2;rev++){auto& e=mem[rev];int o=rev?n-k:k,H=min(reach,n-o);int bH=0,slack=n,far=n;unsigned nearMask=0;
for(int i=0;i<H;i++){int u=p.seq[rev?n-1-o-i:o+i];int low=rev?n-1-Hi[u]:Lo[u],hi=rev?n-1-Lo[u]:Hi[u];bH=max(bH,low-i);
for(int v:rev?cd[u]:pre[u]){int h=rev?n-1-p.pos[v]:p.pos[v];if(h<o)bH=max(bH,h+1);
}e.right[i]=bH;slack=min(slack,hi-o-i);e.left[i]=i+1+slack;for(int v:rev?pre[u]:cd[u]){
int h=rev?n-1-p.pos[v]:p.pos[v];if(h<=o+i)continue;if(h<o+H)nearMask|=1u<<(h-o);else far=min(far,h);
}nearMask&=~(1u<<i);e.until[i]=nearMask?o+countr_zero(nearMask):far;}
}auto extend=[&](int x,int y,bool reverse){if(reverse){int tmp=x;x=n-y;y=n-tmp;}
int D=y-x,yd=min(reach,n-y),yc=min(reach,D-1);if(!yd||!yc)kB;auto at=[&](int i){kB p.seq[reverse?n-1-i:i];};
auto index=[&](int u){kB reverse?n-1-p.pos[u]:p.pos[u];};auto late=[&](int u){kB reverse?n-1-Lo[u]:Hi[u];};
auto early=[&](int u){kB reverse?n-1-Hi[u]:Lo[u];};if(early(at(y))>x||late(at(x))<y+1-yc)kB;int count=0;auto& e=mem[reverse];
if(y==(reverse?n-k:k)){while(count<yd&&x>=e.right[count])++count;
}else for(int t=y;t<y+yd;t++){int u=at(t);if(early(u)>t-D)break;bool good=true;
for(int v:reverse?cd[u]:pre[u])if(unsigned(index(v)-x)<unsigned(D)){good=false;break;}if(!good)break;count++;
}if(!count)kB;int must=x,slack=n;for(int len=1;len<=yc;len++){int zH;
if(x==(reverse?n-k:k)){if(y>e.until[len-1])continue;zH=min(count,e.left[len-1]-D);}else{int u=at(x+len-1);slack=min(slack,late(u)-(x+len-1));
for(int v:reverse?pre[u]:cd[u])if(index(v)<y)must=max(must,index(v)+1);if(must>x+len)continue;zH=min(count,len+slack-D);
}if(zH<1)continue;unsigned bits=(1u<<zH)-1;if(z)bits&=1u|(7u<<max(0,len-2));while(bits){
int r=1+countr_zero(bits);bits&=bits-1;if(reverse)zE(n-y-r,n-y,n-x-len,n-x);else zE(x,x+len,y,y+r);}}
};auto cb=[&](int i){if(abs(i-k)<2||cE[i])kB;cE[i]=true;int x=min(i,k),y=max(i,k);extend(x,y,false);extend(x,y,true);
};if(k){int m=z?7:14;for(int v:bP[p.seq[k-1]]){cb(p.pos[v]);if(!--m)break;}}
if(k<n){int m=z?7:14;for(int v:inE[p.seq[k]]){cb(1+p.pos[v]);if(!--m)break;}}for(int t=2;t<=(z?3:7);t++){if(k>=t)cb(k-t);if(k+t<=n)cb(k+t);}
}if(be)xD(integral_constant<int,0>{});else if(bh)xD(integral_constant<int,1>{});else xD(integral_constant<int,2>{});
}if(!num)break;zA=num;for(int j=0;j<num;j++){auto& p=top[j];auto& item=queue[j];item.zW=p.next;item.zM=p.tax;
auto& row=item.r;row.xP(z?bx[p.who].r:cv,p.m,p.v);kA cA=p.v.df()-p.tax-rent*(p.v.aw-cv.value.aw);
if(cA>max(bC,prev-.16/n)){bC=cA;az=row.seq;yh=p.tax;}}if(au.df()>as+1e-12)break;swap(bx,queue);}
}else{r=cv;r.cap=aB+aB/800;r.zM=3;for(int t=0;t<aS&&sec()<cO;t++){ae aq{};Sol da;
kA bo=-1e9,aM=-(t?.62:.48)/n;int next=-1;kA ci=-1e9,bO=-1e9,cV=-1e9;
Sol ins;int send=0;ae xu{};kA av=.019/n;auto bK=[&](ae m){auto[a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);if(xO[l][u].ya==cL||xO[y][q].ya==cL)kB;
kA aU=xO[l][u].c+xO[y][q].c-xO[l][x].c-xO[z][q].c;if(b==c)aU+=xO[z][x].c-xO[y][u].c;
else aU+=xO[z][r.seq[b]].c+xO[r.seq[c-1]][x].c-xO[y][r.seq[b]].c-xO[r.seq[c-1]][u].c;
ad X=r.cg[b]-r.cg[a],Y=r.cg[c]-r.cg[b],Z=r.cg[d]-r.cg[c];I64 dc=bf(X,Y+Z)+bf(Y,Z);I64 aw=r.value.aw+dc;if(aw>r.cap)kB;
kA bj=aU-br*(dc+3*(max(0LL,aw-aB)-max(0LL,r.value.aw-aB)));if(bj<=aM)kB;kA yL=-1e8;int xr=-1;
auto check=[&](int i,int j,int k){kA val=bD(i,j);if(val>yL){yL=val;xr=k;}};
check(l,u,a);check(y,q,d);if(b==c){if(xO[z][x].ya==cL)kB;check(z,x,a+d-c);
}else{if(xO[z][r.seq[b]].ya==cL||xO[r.seq[c-1]][x].ya==cL)kB;check(z,r.seq[b],a+d-c);check(r.seq[c-1],x,a+d-b);
}kA zQ=bj+min(floorGap,yL)*credit+zc*cu();Sol v;if(zQ+av<bo||zQ<=cV||r.test(m,-1e50,v)<=-1e50)kB;if(zQ>ci){
cV=bO;bO=ci;ci=zQ;xu=m;ins=v;send=xr;}else if(zQ>bO){cV=bO;bO=zQ;}else cV=zQ;
};const int H=aH?2:rnd(3)?4:9;auto scan=[&](int i){if(i==cut||cE[i]==yJ)kB;
cE[i]=yJ;ci=bO=cV=-1e9;int a=min(cut,i),b=max(cut,i);const int bm=r.at(a-1),cS=r.at(b);
int x=r.seq[a],y=r.seq[b-1];if(b<n&&a>=Lo[cS]){int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){if(Lo[r.seq[b+k-1]]>a+k-1)break;bK({a,b,b,b+k});}}if(a&&b-1<=Hi[bm]){int hi=min({a,H,a-Lo[x]});for(int k=1;k<=hi;k++){
if(Hi[r.seq[a-k]]<b-k)break;bK({a-k,a,a,b});}}if(b-a>1){int hi=min(b-a-1,H);for(int k=1;k<=hi;k++){if(b-k>Hi[x]||Lo[r.seq[a+k]]>a)continue;
bK({a,a+k,a+k,b});}hi=min(hi,b-a-1-hi);for(int k=1;k<=hi;k++){if(a+k-1<Lo[y]||Hi[r.seq[b-k-1]]<b-1)continue;bK({a,b-k,b-k,b});}
}if(b<n&&Lo[cS]<=a&&Hi[x]>=b){bK({a,a+1,b,b+1});if(b-a>2&&b+1<n){bK({a,a+2,b,b+2});
if(!aH){bK({a,a+1,b,b+2});bK({a,a+2,b,b+1});}if(xH&&b+3<=n&&b-a>3){for(int i=3;i<=min(5,n-b);i++){bK({a,a+1,b,b+i});bK({a,a+2,b,b+i});
if(b-a>i){bK({a,a+i,b,b+1});bK({a,a+i,b,b+i});}}}}}if(ci>-1e8){kA bF=ci+min(av,.23*(ci-bO+(aH?0:ci-cV)));if(bF>bo){
bo=bF;aq=xu;da=ins;next=send;aM=max(aM,bo-av-floorGap*credit-zc);}}};++yJ;int rad=yf?17:aH?7:rnd(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);if(cut){int cnt=aH?9:23;for(int v:bP[r.seq[cut-1]]){scan(r.pos[v]);if(!--cnt)break;}}
if(cut<n){int cnt=aH?9:23;for(int v:inE[r.seq[cut]]){scan(r.pos[v]+1);if(!--cnt)break;}}if(!aq.end)break;
for(int k:{aq.yF,aq.xW,aq.yv,aq.end})xO[r.at(k-1)][r.at(k)].ya=cL;auto[a,b,c,d]=aq;auto zM=[&](int k){kB zJ[r.at(k-1)][r.at(k)];};
bS-=zM(a)+zM(b)+zM(d)+(b==c?0:zM(c));r.apply(aq,da);bS+=zM(a)+zM(a+d-c)+zM(d)+(b==c?0:zM(a+d-b));if(au.df()>as+1e-12){break;}
if(t>=1&&r.value.aw<=aB&&r.value.df()-bS>bC&&r.value.df()-bS>prev-.175/n){bC=r.value.df()-bS;yh=bS;az=r.seq;
}if(r.value.df()<as-1./n)break;cut=next;}}if(!bh&&db%87==0)aI(ans,beam?cv.seq:r.seq,rnd(2),cO);bool win=au.df()>as+1e-12;
if(win){cK=0;ai=max(6,ai-2);}else if(++cK%84==0)ai=min(19,ai+3);wgt[op]=.98*wgt[op]+.02*(win?12:bC>prev?2:.28);if(win||cK>=340){
if(cK>=340||touched.size()>30)reset();cK=0;zR=ans;cv=ag(ans);bR=cZ(ans);prev=au.df()-bR;}else if(bC+yh>as-.86/n&&bC>prev+xC*log(cu())){
zR=move(az);prev=bC;bR=yh;cv=ag(zR);}if(cK&&cK%21==0){for(int z=0;z<1+ai/7;z++){int k=1;kA aq=-1e9;for(int x=0;x<25;x++){
int j=1+rnd(n-1),u=zR[j-1],v=zR[j];kA s=(.04/n+bD(u,v))/(1+30*n*zJ[u][v]);if(s>aq){aq=s;k=j;}}bump(k);}bR=cZ(zR);prev=cv.value.df()-bR;}
}reset();}void xG(kA xF){static float mat[Max][Max],gap[Max][Max],tax[Max][Max];float den=float(n)/max(1,Q+au.aj.bj);
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){mat[i][j]=arc[i][j].bj*den-arc[i][j].ct*rho*n;gap[i][j]=n*(zI[0][i]+zI[1][j])-mat[i][j];}
kA t=sec();if(t>=xF)kB;ag p(ans);int k=rnd(n+1),id=0;float yw=n*br;constexpr float T=.023,D=.98,yi=.074,yG=.017;
constexpr int cycles=3,h=3,N=14;int last=0;kA recent=au.df();static int ya[Max][Max];vector<pair<int,int>>mem;
for(int it=0;sec()<xF;++it){float f=(sec()-t)/(xF-t);float yI=T*(.4+.6*(1-f*cycles+int(f*cycles)));float xT=yi*yI/T;int yj=int(f*cycles);
if(au.df()>recent+1e-10){last=it;recent=au.df();}if(yj!=id||(it-last>=4100)){last=it;if(yj==id){for(auto[u,v]:mem)tax[u][v]*=.07f;}else{
id=yj;p=ag(ans);for(auto[u,v]:mem)tax[u][v]=0;mem.clear();}}if(it%12==0){for(int q=0;q<3;q++){int u=0,v=0;float worst=-1e20;
for(int j=0;j<24;j++){int i=rnd(n+1),a=p.at(i-1),b=p.at(i);float s=gap[a][b]-tax[a][b]*2;if(s>worst)worst=s,u=a,v=b;}
if(!tax[u][v])mem.emplace_back(u,v);tax[u][v]+=yG;}}auto yM=[&](int a,int b){kB mat[a][b]-tax[a][b];};
auto yL=[&](int a,int b){kB gap[a][b]+tax[a][b];};k=rnd(n+1);for(int j=0;j<5;j++){int i=rnd(n+1);
if(yL(p.at(i-1),p.at(i))>yL(p.at(k-1),p.at(k)))k=i;}ag q=p;float cur=0,top=-1e20;int keep=-1;int xA=6+rnd(22);
static ae xs[64];static Sol yC[64];for(int z=0;z<xA;z++){int a[80],b[80],A=0,B=0;bitset<Max>used[2];int l=q.at(k-1),r=q.at(k);ya[l][r]=it+1;
auto left=[&](int i){if(i!=k&&!used[0][i]){if(!bh&&((i>k&&Lo[q.at(i)]>k)||(i<k&&Hi[q.at(i)]<k-1)))kB;a[A++]=i;used[0].set(i);}};
auto right=[&](int i){if(i!=k&&!used[1][i]){if(!bh&&((i<k&&Hi[q.at(i-1)]<k-1)||(i>k&&Lo[q.at(i-1)]>k)))kB;b[B++]=i;used[1].set(i);}};
for(int j=max(0,k-h);j<=min(n,k+h);j++){left(j);right(j);}if(k){int c=0;for(int v:bP[l]){left(q.pos[v]);if(++c>=N)break;}}
if(k<n){int c=0;for(int u:inE[r]){right(1+q.pos[u]);if(++c>=N)break;}}float old=yM(l,r),mx=-1e20,xz=0;int next=-1;
struct Side{int i,u,m;float f;ad d;};auto read=[&](int i,bool a){int u=q.at(i-1),m=q.at(i);
kB Side{i,u,m,(a?yM(l,m):yM(u,r))-yM(u,m),q.cg[i]-q.cg[k]};};auto test=[&](Side X,Side Y)__attribute__((always_inline)){int i=X.i,j=Y.i;
int x,y,d;if(k<i&&i<j)x=k,y=i,d=j;else if(i<j&&j<k)x=i,y=j,d=k;else if(j<k&&k<i)x=j,y=k,d=i;else kB;int u=X.u,v=Y.m,m=X.m,o=Y.u;
if(!bh&&(x+d-y>Hi[q.seq[x]]||Lo[q.seq[y]]>x))kB;if(ya[u][v]==it+1)kB;I64 dc=be?0:bf(X.d,Y.d);if(q.value.aw+dc>aB)kB;
float xJ=X.f+Y.f+yM(u,v)-old-dc*yw;float yx=xJ+D*yL(u,v);if(yx+xT<=mx)kB;yx+=xT*cu();if(yx<=mx)kB;ae mv{x,y,y,d};if(!q.xX(mv))kB;
Sol s{q.value.aw+dc,q.value.aj+arc[l][m]+arc[o][r]+arc[u][v]-arc[l][r]-arc[u][m]-arc[o][v]};if(s.beats(au))yx=1e10;
mx=yx;xz=xJ;xs[z]=mv;yC[z]=s;next=k==x?d:k==d?x:x+d-y;};Side rightSide[64];for(int t=0;t<B;t++)rightSide[t]=read(b[t],false);
for(int t=0;t<A;t++){int i=a[t];auto X=read(i,true);for(int j=0;j<B;j++)test(X,rightSide[j]);
for(int j=i+1;j<=min(i+h,n);j++)if(!used[1][j])test(X,read(j,false));}
for(int t=0;t<B;t++)for(int i=max(0,b[t]-h);i<b[t];i++)if(!used[0][i])test(read(i,true),rightSide[t]);if(next<0)break;
k=next;cur+=xz;q.apply(xs[z],yC[z]);if(mx>1e9){keep=z;top=1e9;break;}if(cur>top)top=cur,keep=z;if(cur<-.96)break;}
if(keep>=0&&top>yI*log(cu())){for(int z=0;z<=keep;z++)p.apply(xs[z],yC[z]);}if(p.value.df()<au.df()-2.5/n)p=ag(ans);}}
void yy(){if(zF()){xB=true;kB;}const kA hard=bA-.015;kA aY=min(hard,max(sec()+.75,bA*.35));if(!bh)xE(min(hard*.2,sec()+.11));
if(yz())kB;int yl=0;for(int u=0;u<n;u++)yl+=Hi[u]-Lo[u];if(yl<=n*75&&!bh)aY=hard-.02;if(yl>=n*95&&(bh||be))aY=min(aY,sec()+.61);
if(au.aw>aB)rescue(hard);if(au.aw>aB||sec()>=aY)kB;ym();if(bh){bs(yb(max(1.,Q+91000.*(n-1)),0.,0.,aY*.28));if(be){
for(int t=0;t<3&&!xB&&sec()<aY*.30;++t){int denom=max(1,Q+au.aj.bj);bs(yb(denom,0.,0.,min(aY*.30,sec()+.29)));if(Q+au.aj.bj==denom)break;}}
}if(xB)kB;ag xK(ans);xK.aT(min(aY,sec()+.14),16);if(be&&bh)yu(min(aY,sec()+.65));int cH=0;for(int u=0;u<n;++u)cH+=Hi[u]-Lo[u];
bool bC=!bh&&cH<75*n;Seq otherParent=al;if(!bh&&aE.aw<aB-aB/200){
for(int cN=0;cN<4&&sec()<aY*.13;++cN){Seq bW=xq(cN<2?al:ans,.02+cN*.019,cN%2);if(aZ(bW).aw>aB)continue;
ag cD(bW);bs(bW);cD.aT(min(aY,sec()+.023),5);aI(ans,cD.seq,cN%2,min(aY,sec()+.012));}
}kA recent=au.df();int cK=0;for(int ca=0;sec()<aY&&(!(pr&&(bh||be))||!ca);++ca){if(au.df()>recent+1e-8){recent=au.df();cK=0;}else++cK;
if(cK>=5&&sec()>.94&&(n<=68||cH<=9*n))break;bool cX=!be&&aE.aw>=aB-aB/200;if(bC&&!cX&&sec()<aY){int w=13+ca%3*5;int zB=1700;
Seq cD=xI(ans,w,zB,ca%2,1.,1.04,
min(aY,sec()+.73),false);if(aZ(cD).aw<=aB){ag tune(cD);tune.aT(min(aY,sec()+.03),5);}
}if(!bh&&sec()<aY&&(!bC||!ca||cX)){int w=cX?5:(ca%3==0?4:ca%3==1?7:9);xo(ans,w,min(aY,sec()+(cX?.25:.12)));
}if(cX&&!bh&&sec()<aY){int ck=ca%3==0?14:ca%3==1?21:10;int dj=min(520,106000/n);xI(ca%3==0?al:ans,ck,dj,ca%2,
max(1.,xZ*(ca%2?.90:1.04)),ca%3==0?.0:.35,
min(aY,sec()+.49),true);}if(ca&&!bh){kA aX=min(aY,sec()+.035);for(int k=0;k<3&&sec()<aX;++k)yt(ans,aX,cX?10:2);
}if(be&&bh&&ca)yu(min(aY,sec()+.15));Seq old=ans;Seq bW=ans;if(ca%4==2&&(cX||bh||ca>4)){Seq bO=(!cX&&!bh)?
xq(al,.1,rnd(2)):cz(al,rnd(2),.6+cu()*2.);Sol v=aZ(bO);if(v.aw<=aB){bs(bO);bW=move(bO);}else if(cX)bW=al;
}if(ca&&bh&&ca%3==1){Seq bO=yb(max(1,Q+au.aj.bj),be?0.:5.,.02*cu(),min(aY,sec()+.12));if(aZ(bO).aw<=aB){bs(bO);bW=move(bO);}
}ag work(move(bW));kA slice=clamp(.05+n*.0018,.15,1.0);if(!be&&!cX)slice*=.62;if(cX)slice*=.83;if(cX&&!bh)slice*=.45;
if(bC&&!cX)slice*=.12;kA reserve=bh?0.:.10;xl(work,min(aY-reserve,sec()+slice),ca);if(!bh&&sec()<aY){kA aX=min(aY,sec()+.050);
aI(ans,work.seq,ca&1,aX);aI(ans,otherParent,!(ca&1),aX);aI(ans,old,ca&1,aX);otherParent=work.seq;
}if(sec()>=aY-reserve-.001&&reserve>0){xo(ans,4,aY);break;}ag polish(ans);polish.aT(min(aY,sec()+.06),8);}}
}
#undef kB
#undef kA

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
long double anchor_points=-1;
double mature_seconds=0;
int broad_certificate(){
 std::vector<int> chosen;
 for(int u:routing::topo){
   bool admissible=true;
   for(int v:chosen)if(routing::preds[u][v]||routing::succs[u][v]){admissible=false;break;}
   if(admissible){chosen.push_back(u);if(chosen.size()==5)return 5;}
 }
 return int(chosen.size());
}
void mature(double budget,uint64_t seed){
 using namespace beacon_f15;
 double start=routing::sec();
 n=routing::n;Q=routing::Q;aB=routing::capB;bd=routing::fixedBill;br=1./aB;
 be=routing::flat;bh=routing::freeRun;cY=routing::topo;
 for(int i=0;i<n;++i){
  Lo[i]=routing::Lo[i];Hi[i]=routing::Hi[i];job[i]={routing::job[i].tok,routing::job[i].fee};
  pre[i]=routing::pre[i];cd[i]=routing::post[i];cf[i]=routing::preds[i];cP[i]=routing::succs[i];
  for(int j=0;j<n;++j){
   arc[i][j]={routing::arc[i][j].gain,routing::arc[i][j].risk};
   zV[i][j]=(arc[i][j].bj<<13)+arc[i][j].ct;
  }
 }
 yF=xa::now();bA=std::max(.012,budget-(routing::sec()-start));cM=seed?seed:15076213;
 if(champion.lo>=0)bs(champion.p);
 yy();
 if(!xB&&!yz()&&au.aw<=aB&&sec()<bA-.03){
   if(pr&&yo<=1&&(be||bh||count_if(pre,pre+n,[](auto&v){return v.empty();})*3>=n)){
      chase(min(.92,bA-.016),.089);xG(min(4.24,bA-.060));chase(min(4.28,bA-.020),.089);
   }else chase(bA-.016,.089);
 }
 if(ans.empty())ans=cY;
 auto x=routing::eval(ans);
 if(x.bill<=routing::capB){
   long long den=routing::Q+100000LL*(routing::n-1);
   anchor_points=100.L*(den?(routing::Q+x.arcs.gain)/(long double)den:1.L)*
     expl(-(long double)x.bill/routing::capB-(long double)x.arcs.risk/500000.);
   take(ans);
 }
 mature_seconds=routing::sec()-start;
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
 double limit=argc>1?min(4.14,atof(argv[1])):4.14;
 uint64_t seed=argc>2?strtoull(argv[2],nullptr,10):15076213;
 bool sterile=argc>3&&string(argv[3])=="sterile";
 int width=-1, anti=broad_certificate();bool proof=false,sparse=false;
 if(!sterile&&anti<5){astra_chain::cover();width=astra_chain::k;}
 if(!sterile&&width>=1&&width<=4&&routing::sec()<.3){
  proof=sparse_pass(min(.52,limit*.25));
  sparse=astra_chain::sparseUsed;
 }
 string mode=proof?"exact":"mature";
 if(!proof){
  double reserve=0;
  if(!sterile&&champion.lo>=0&&sparse)reserve=.72;
  else if(!sterile&&champion.lo>=0&&width>=2&&width<=4)reserve=.94;
  double rest=limit-routing::sec()-reserve-.03;
  if(rest>.12)mature(rest,seed);
#if defined(__GLIBC__)
  if(reserve>0)malloc_trim(0);
#endif
  double after=limit-routing::sec()-.035;
  if(!sterile&&after>.12&&sparse){
   proof=sparse_pass(limit-.04,true);mode=proof?"exact":"sparse-warm";
  }else if(!sterile&&after>.12&&width>=2&&width<=4){
   rolling(limit-.04);mode="rolling-warm";
  }
 }
 // Only original feasible complete route may leave the program.
 if(champion.lo<0)return 3;
 for(int i=0;i<routing::n;++i)cout<<champion.p[i]+1<<(i+1==routing::n?'\n':' ');
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 long long den=routing::Q+100000LL*(routing::n-1);
 long double raw=100.L*(routing::Q+champion.v.arcs.gain)/den*expl(-(long double)champion.v.bill/routing::capB-(long double)champion.v.arcs.risk/500000.);
 cerr<<setprecision(14)<<"{\"proof\":\""<<(proof?"GLOBAL_OPTIMUM":"INCUMBENT")<<"\",\"global_exact\":"<<(proof?"true":"false")
   <<",\"f15_anchor\":"<<anchor_points<<",\"f15_seconds\":"<<mature_seconds<<",\"antichain_witness\":"<<anti<<",\"width\":"<<width<<",\"mode\":\""<<mode<<"\",\"score\":"<<raw<<",\"wall\":"<<routing::sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<"}\n";
 return 0;
}
}
int main(int argc,char**argv){try{return warm_single::solve(argc,argv);}catch(const exception&e){cerr<<e.what()<<"\n";return 4;}}
