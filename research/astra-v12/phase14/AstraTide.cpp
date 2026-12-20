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
 astra_chain::cover();
 int width=astra_chain::k;bool proof=false,sparse=false;
 if(width<=16&&routing::sec()<.3){
  // Record graph readiness even after sparse_pass releases its heap.
  double t=min(.52,limit*.25);
  proof=sparse_pass(t);
  sparse=astra_chain::sparseUsed;
 }
 string mode=proof?"exact":"mature";
 if(!proof){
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
