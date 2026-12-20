// Self-contained C++17 small exact/anytime solver (n<=22).
// Opt-in anytime variant of the rigorous subset/Pareto solver.
// Compile and invoke with the same CLI as AstraParetoExact.cpp.
#define ASTRA_ANYTIME_ROLLOUT
// BEGIN expanded local include: AstraParetoExact.cpp
// Astra V12 independent exact/anytime solver for n<=22.
// g++ -O3 -std=c++17 -march=native AstraParetoExact.cpp -o astra_pareto
// Usage ./astra_pareto [brute|pareto|affine|envelope] [internal_seconds=3.8]
//                     [max_live_labels=550000] [max_live_states=200000]
// The route is the only stdout output. JSON on stderr describes proof status.
// No external witness or saved path is read.
#define main astra_joint_old_main
// BEGIN expanded local include: ../old/AstraJoint.cpp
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
int main2(int argc,char**argv){
  using exact::ensure;
  AstraTextReader input;ensure(input.load(),"invalid instance");
  bool anchored=argc>1 && string(argv[1])!="none";
  Sol sol{0,{}};int H=Q+85000*(n-1);
  if(anchored){
    Seq witness(n);
    if(string(argv[1])=="-"){
      for(int&i:witness){ensure(input.number(i,1,n,false,true),"missing witness");--i;}
    }
    else {
      ifstream f(argv[1]);for(int&i:witness){ensure(bool(f>>i)&&i>=1&&i<=n,"invalid witness");--i;}
    }
    sol=eval(witness);ensure(sol.bill<=capB,"witness infeasible");H=Q+sol.arcs.gain;
    ensure(H>0,"zero witness quality");
  }
  ensure(input.finish(),"extra data");
  int width=argc>2?atoi(argv[2]):10;
  int nb=argc>3?atoi(argv[3]):(n>=380?24:n>=260?40:n>=170?64:112);
  int alpha=argc>4?atoi(argv[4]):0;
  int beta=argc>5?atoi(argv[5]):0;
  int its=argc>6?atoi(argv[6]):60;
  L mu=argc>7?atoll(argv[7]):M;
  double end=argc>8?atof(argv[8]):2.75;
  int tests=argc>9?atoi(argv[9]):0;
  ensure(n>=2&&nb>=1&&nb<Max&&mu>=M&&mu<=1000*M&&alpha>=0&&alpha<=100000&&beta>=0&&beta<=20000&&width>=0&&width<=64&&its>=0,"invalid parameters");
  for(int i=0;i<n;i++)if(!job[i].tok&&!alpha)alpha=1;
  c.build(alpha,beta,mu,H,nb);
  graph.build();
  L constant=(T/M)*(mu-M)-downward(Z(T/M)*mu*c.C,capB);
  L threshold=downward(Z(T)*sol.arcs.gain,H)-T/500000*sol.arcs.risk-upward(Z(T)*sol.bill,capB)-constant;
  if(!anchored)threshold=-inf;
  auto head=make_unique<Check>();head->verify({},threshold,false);
  cerr<<"plain="<<head->gap/Scale<<" time="<<sec()<<" slot="<<head->slot.score/Scale<<" arc="<<head->arcs.score/Scale<<'\n';
  opt.build(width,head->arcs);
  if(width>0){
      opt.lbfgs(its,.024,end);
      opt.lbfgs(its,.005,end);
      opt.lbfgs(its,.001,end);
      opt.lbfgs(its,.0002,end);
  }
  if(tests>1){mt19937 rng(tests);for(int i=0;i<n*c.k;i++)for(int t:{i,i+opt.nk})opt.x[t]=int(rng()%1000000-500000)*1e-6;}
  auto out=make_unique<Check>();out->verify(opt.x,threshold,anchored);
  if(out->top>head->top&&tests==0){
    out=make_unique<Check>();out->verify({},threshold,anchored);
  }
  I64 lo=anchored?exact::exponential(H,Q+100000LL*(n-1),-Z(sol.bill)*500000-Z(capB)*sol.arcs.risk,Z(capB)*500000).lo:0;
  I64 hi=exact::ub(H,out->top+constant),plain=exact::ub(H,head->top+constant);
  ensure(hi>=lo&&plain>=lo&&out->gap>=0&&head->gap>=0,"upper bound under witness");
  cout<<setprecision(14)<<n<<" "<<H<<" "<<Q<<" "<<capB<<" "<<sol.bill<<" "<<sol.arcs.risk<<" "<<sol.arcs.gain<<" "<<constant<<" "<<threshold<<" "<<head->top<<" "<<out->top<<" "<<graph.edge.size()<<" "<<out->direct<<" "<<out->forced<<" "<<out->allrank<<" "<<out->rankcuts<<" "<<exact::show(lo)<<" "<<exact::show(plain)<<" "<<exact::show(hi)<<" "<<sec()<<'\n';
  if(tests&&anchored)out->dump(threshold,constant);
  return 0;
}
}
int main(int argc,char**argv){
 try{return routing::main2(argc,argv);}
 catch(const exception&e){cerr<<"No certificate. "<<e.what()<<'\n';return 2;}
}

// END expanded local include: ../old/AstraJoint.cpp
#undef main
// BEGIN expanded local include: pareto_envelope.hpp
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

// END expanded local include: pareto_envelope.hpp
#include <sys/resource.h>
namespace pareto_solver {
using namespace routing;
using AP=astra_pareto::Label;
using SF=astra_pareto::Suffix;
using astra_pareto::I; using Mask=uint32_t;
constexpr int MAXN=22;
constexpr int64_t CI=1LL<<60;
constexpr int64_t UNKNOWN=-1;
using Route=array<uint8_t,MAXN>;
int mode=3; double stopAt=3.8,oracleStop=.5;
size_t maxLabels=550000,maxStates=200000;
Mask full;
Mask pm[MAXN],slot[MAXN],incoming[MAXN];
int64_t mn[MAXN][MAXN],mx[MAXN][MAXN];
vector<int> os;
vector<int64_t> memo;
uint64_t budgetStates=0,statesExpanded=0,labelsAdded=0,labelsExpanded=0,pairDeletes=0,
         affineDeletes=0,unionDeletes=0,upperDeletes=0,budgetDeletes=0,bruteComplete=0;
size_t liveLabels=0,peakLabels=0,peakStates=0;
bool oracleInterrupted=false,interrupted=false,memoryCapped=false;
#ifdef ASTRA_ANYTIME_ROLLOUT
uint64_t guidedNodes=0,guidedCompletions=0;
bool guidedStopped=false;
#endif
bool incumbent=false;
Route bestRoute{};
L bestX=0,bestC=0,bestR=0;
I bestLow=0,bestHigh=0,otherHigh=-1,rootHigh=0;
long double bestApprox=-1;
inline int pop(Mask m){return __builtin_popcount(m);}
inline int bit(Mask m){return __builtin_ctz(m);}
inline Mask candidates(Mask m){
  int t=pop(m);
  if(t==n)return 0;
  Mask a=slot[t]&~m,q=a;
  while(q){int j=bit(q);q&=q-1;if(pm[j]&~m)a&=~(1u<<j);}
  return a;
}
inline I exactJ(L C,L R){return I(C)*500000+I(capB)*R;}
inline pair<I,I> lineInterval(L X,L C,L R){
  auto a=astra_pareto::exp_interval(C,R,capB);
  return {I(X)*a.lo,I(X)*a.hi};
}
inline long double approx(L X,L C,L R){
  return (long double)X*expl(-(long double)C/capB-(long double)R/500000.);
}
void submit(const Route& p,L X,L C,L R){
   if(C>capB)return;
   auto [a,b]=lineInterval(X,C,R);
   long double z=approx(X,C,R);
   if(incumbent&&X==bestX&&exactJ(C,R)==exactJ(bestC,bestR))return;
   if(!incumbent||a>bestHigh||(b>=bestLow&&z>bestApprox)){
       if(incumbent)otherHigh=max(otherHigh,bestHigh);
       incumbent=true;bestLow=a;bestHigh=b;bestApprox=z;bestRoute=p;bestC=C;bestR=R;bestX=X;
   }else otherHigh=max(otherHigh,b);
}
void submitRoute(const Route& p){
    Seq seq(n);
    for(int i=0;i<n;++i)seq[i]=p[i];
    auto a=eval(seq);
    if(a.bill<=capB)submit(p,Q+a.arcs.gain,a.bill,a.arcs.risk);
}
// Exact budget-only suffix DP (independent of last). If interrupted, do not
// cache an unproven INF or finite result. Completed memo entries remain valid.
L minBill(Mask m){
 if(m==full)return 0;
 auto &old=memo[m];if(old!=UNKNOWN)return old;
 if((++budgetStates&2047)==0&&sec()>oracleStop){oracleInterrupted=true;return UNKNOWN;}
 if(oracleInterrupted)return UNKNOWN;
 L ans=CI;
 for(Mask q=candidates(m);q;q&=q-1){
    int j=bit(q);
    L b=minBill(m|1u<<j);
    if(b==UNKNOWN)return UNKNOWN;
    if(b<CI)ans=min(ans,L(os[m])*job[j].fee+b);
 }
 return old=ans;
}
void warm(){
 // A handful of deterministic legal-window greedy paths, scored normally.
 // Small exact solver need not spend much time on these.
 for(int scheme=0;scheme<5;++scheme){
   Route p{};Mask m=0;int last=n;
   for(int t=0;t<n;++t){
      Mask q=candidates(m);int pick=-1;long double val=-1e100L;
      int firstTight=n-1,cnt=0;
      for(int h=t;h<n;++h){
         for(int j=0;j<n;++j)if(!(m>>j&1)&&Hi[j]==h)++cnt;
         if(cnt>=h-t+1){firstTight=h;break;}
      }
      for(;q;q&=q-1){int j=bit(q);if(Hi[j]>firstTight)continue;
          long double smith=(long double)job[j].tok/job[j].fee;
          L damage=0;for(int k=0;k<n;++k)if(k!=j&&!(m>>k&1))damage+=job[j].tok*job[k].fee-mn[j][k];
          long double score=arc[last][j].gain/100000.L-arc[last][j].risk/1000.L*.07;
          long double s;
          if(scheme==0)s=-smith;
          else if(scheme==1)s=-damage;
          else if(scheme==2)s=score;
          else if(scheme==3)s=score-10.L*damage/capB;
          else s=score-100.L*damage/capB;
          if(pick<0||s>val){pick=j;val=s;}
      }
      if(pick<0)break;
      p[t]=pick;m|=1u<<pick;last=pick;
   }
   if(m==full)submitRoute(p);
 }
}
struct Bound { SF s; L riskLo=0; bool feasible=true; };
Bound stateBound(Mask m,int last){
 Bound b;
 Mask rem=full^m;
 L suffixFee=0;
 for(Mask q=rem;q;q&=q-1)suffixFee+=job[bit(q)].fee;
 b.s.min_cost=b.s.max_cost=L(os[m])*suffixFee;
 for(Mask q=rem;q;q&=q-1){
    int j=bit(q);L lo=100000,hi=0,rlo=1000;
    // all legal completion predecessors must be among remaining jobs or last.
    Mask pred=(rem&~(1u<<j))&incoming[j];
    if(last==n)lo=rlo=0; // virtual initial arc; no uniqueness penalty
    else if(incoming[j]>>last&1)lo=hi=arc[last][j].gain,rlo=arc[last][j].risk;
    if(pred==0&&last<n&&!(incoming[j]>>last&1)){b.feasible=false;return b;}
    for(;pred;pred&=pred-1){
       int i=bit(pred);
       lo=min(lo,L(arc[i][j].gain));hi=max(hi,L(arc[i][j].gain));rlo=min(rlo,L(arc[i][j].risk));
    }
    b.s.min_gain+=lo;b.s.max_gain+=hi;b.riskLo+=rlo;
    for(Mask p=q&(q-1);p;p&=p-1){
       int i=bit(p);b.s.min_cost+=mn[j][i];b.s.max_cost+=mx[j][i];
    }
 }
 if(mode&&memo[m]!=UNKNOWN){
    if(memo[m]>=CI)b.feasible=false;
    else b.s.min_cost=memo[m];
 }
 if(b.s.min_cost>b.s.max_cost)b.feasible=false;
 return b;
}
I labelUpper(const AP& a,const Bound& b){
    if(!b.feasible||I(a.cost)+b.s.min_cost>capB)return -1;
    return lineInterval(a.x+b.s.max_gain,a.cost+b.s.min_cost,a.risk+b.riskLo).second;
}
#ifdef ASTRA_ANYTIME_ROLLOUT
I rawUpper(L X,L C,L R,const Bound& b){
   if(!b.feasible||I(C)+b.s.min_cost>capB)return -1;
   return lineInterval(X+b.s.max_gain,C+b.s.min_cost,R+b.riskLo).second;
}
struct GChild{int j;L X,C,R;I ub;};
void guidedDFS(Mask m,int last,L X,L C,L R,Route& p,double deadline,I ub){
    if(guidedStopped)return;
    if((++guidedNodes&31)==0&&sec()>deadline){guidedStopped=true;return;}
    if(incumbent&&ub<=bestLow)return;
    if(m==full){++guidedCompletions;submit(p,X,C,R);return;}
    int t=pop(m);GChild ch[MAXN];int used=0;
    for(Mask q=candidates(m);q;q&=q-1){
       int j=bit(q);Mask nm=m|1u<<j;
       L x=X+arc[last][j].gain,c=C+L(os[m])*job[j].fee,r=R+arc[last][j].risk;
       if(c>capB)continue;
       auto b=stateBound(nm,j);
       I u=rawUpper(x,c,r,b);
       if(u<0||(incumbent&&u<=bestLow))continue;
       ch[used++]={j,x,c,r,u};
    }
    sort(ch,ch+used,[](auto&a,auto&b){return a.ub>b.ub;});
    for(int k=0;k<used&&!guidedStopped;++k){
       auto z=ch[k];p[t]=z.j;
       guidedDFS(m|1u<<z.j,z.j,z.X,z.C,z.R,p,deadline,z.ub);
    }
}
bool guidedPhase(double deadline){
    if(sec()>=deadline)return false;
    guidedStopped=false;Route p{};
    guidedDFS(0,n,Q,fixedBill,0,p,deadline,rootHigh);
    return !guidedStopped;
}
#endif
struct Stored{AP a;Route p;I ub;};
struct State{
    Bound b;
    vector<Stored> labels;
};
using Layer=unordered_map<uint64_t,State>;
bool unionCovers(const AP& a,const vector<Stored>&v,const SF& b,int skip=-1){
    vector<AP> tmp; tmp.reserve(v.size());
    for(int j=0;j<(int)v.size();++j)if(j!=skip)tmp.push_back(v[j].a);
    return astra_pareto::envelope(a,tmp,b,capB);
}
void insert(Layer& next,Mask m,int last,L X,L C,L R,const Route& p,size_t otherStates){
    if(C>capB){++budgetDeletes;return;}
    if(m==full){++bruteComplete;submit(p,X,C,R);return;}
    if(memo[m]!=UNKNOWN&& (memo[m]>=CI||I(C)+memo[m]>capB)){++budgetDeletes;return;}
    uint64_t key=(uint64_t(m)<<5)|last;
    auto it=next.find(key);
    if(it==next.end()){
       if(next.size()+otherStates>=maxStates){interrupted=memoryCapped=true;return;}
       auto b=stateBound(m,last);
       if(!b.feasible||I(C)+b.s.min_cost>capB){++budgetDeletes;return;}
       it=next.emplace(key,State{b,{}}).first;
       peakStates=max(peakStates,next.size()+otherStates);
    }
    auto& s=it->second;auto& z=s.labels;
    if(I(C)+s.b.s.min_cost>capB){++budgetDeletes;return;}
    AP a(X,C,R,capB);
    I ub=labelUpper(a,s.b);
    if(incumbent&&ub<=bestLow){++upperDeletes;return;}
    for(auto& l:z){
       if(astra_pareto::old_pareto(l.a,a,capB)){++pairDeletes;return;}
       if(mode>=2&&astra_pareto::pairwise(l.a,a,s.b.s,capB)){++affineDeletes;return;}
    }
    if(mode>=3&&z.size()>=2&&unionCovers(a,z,s.b.s)){++unionDeletes;return;}
    auto end=remove_if(z.begin(),z.end(),[&](const auto& l){
       if(astra_pareto::old_pareto(a,l.a,capB)){++pairDeletes;return true;}
       if(mode>=2&&astra_pareto::pairwise(a,l.a,s.b.s,capB)){++affineDeletes;return true;}
       return false;
    });
    liveLabels-=z.end()-end;z.erase(end,z.end());
    if(liveLabels>=maxLabels){interrupted=memoryCapped=true;return;}
    z.push_back({a,p,ub});++liveLabels;++labelsAdded;peakLabels=max(peakLabels,liveLabels);
    if(mode>=3&&z.size()>=3)for(int j=0;j<(int)z.size()-1;){
       if(unionCovers(z[j].a,z,s.b.s,j)){
          z.erase(z.begin()+j);--liveLabels;++unionDeletes;
       }else ++j;
    }
}
void layered(){
 Layer cur,next;Route p{};
 if(memo[0]!=UNKNOWN&&(memo[0]>=CI||I(fixedBill)+memo[0]>capB))return;
 for(Mask q=candidates(0);q&&!interrupted;q&=q-1){
    int j=bit(q);p[0]=j;
    insert(cur,1u<<j,j,Q,fixedBill,0,p,0);
 }
 uint64_t time_counter=0;
 for(int t=1;t<n&&!interrupted&&!cur.empty();++t){
    next.clear();
    for(auto& kv:cur){
       if(interrupted)break;
       ++statesExpanded;
       Mask m=kv.first>>5;int last=kv.first&31;
       Mask qs=candidates(m);
       for(auto& l:kv.second.labels){
          if((++time_counter&127)==0&&sec()>stopAt){interrupted=true;break;}
          ++labelsExpanded;
          if(incumbent&&l.ub<=bestLow){++upperDeletes;continue;}
          Route path=l.p;
          for(Mask q=qs;q;q&=q-1){
             int j=bit(q);path[t]=j;
             insert(next,m|(1u<<j),j,l.a.x+arc[last][j].gain,l.a.cost+L(os[m])*job[j].fee,
                    l.a.risk+arc[last][j].risk,path,cur.size());
             if(interrupted)break;
          }
          if(interrupted)break;
       }
    }
    if(interrupted)break;
    for(auto& kv:cur)liveLabels-=kv.second.labels.size();
    cur.clear();cur.swap(next);
    if(sec()>stopAt&&t+1<n&&!cur.empty()){interrupted=true;break;}
 }
 // If interrupted, any dropped candidate is represented by its still
 // present parent in cur. Root upper also remains rigorous if this is empty.
 if(interrupted){
    I frontier=0;
    for(auto& kv:cur)for(auto& l:kv.second.labels)frontier=max(frontier,l.ub);
    for(auto& kv:next)for(auto& l:kv.second.labels)frontier=max(frontier,l.ub);
    // Initial insertion could hit memory cap before all starts are covered.
    if(statesExpanded)rootHigh=min(rootHigh,max({frontier,bestHigh,otherHigh}));
 }
}
void brute(Mask m,int last,L X,L C,L R,Route &p){
 if(interrupted)return;
 if((++labelsExpanded&255)==0&&sec()>stopAt){interrupted=true;return;}
 if(m==full){++bruteComplete;submit(p,X,C,R);return;}
 int t=pop(m);
 for(Mask q=candidates(m);q;q&=q-1){
    int j=bit(q);L nc=C+L(os[m])*job[j].fee;
    if(nc>capB){++budgetDeletes;continue;}
    p[t]=j;brute(m|1u<<j,j,X+arc[last][j].gain,nc,R+arc[last][j].risk,p);
 }
}
string i128str(I z){
 bool neg=z<0;if(neg)z=-z;string s;do{s.push_back(char('0'+z%10));z/=10;}while(z);if(neg)s.push_back('-');reverse(s.begin(),s.end());return s;
}
long double scoreUnits(I z){
 L normal=Q+100000LL*(n-1);if(normal<=0)return 0;
 return 100.L*(long double)z/astra_pareto::P/normal;
}
int run(int argc,char**argv){
 AstraTextReader read;
 if(!read.load()||!read.finish()||n>MAXN){cerr<<"unsupported or invalid input (n<=22 required)\n";return 2;}
 if(n==1&&Q==0)Q=1; // scorer convention: zero denominator means quality factor one
 if(argc>1){
   string m=argv[1];if(m=="brute")mode=0;else if(m=="pareto")mode=1;else if(m=="affine")mode=2;else if(m=="envelope")mode=3;else return 2;
 }
 if(argc>2)stopAt=atof(argv[2]);if(argc>3)maxLabels=stoull(argv[3]);if(argc>4)maxStates=stoull(argv[4]);
 if(stopAt<=0||maxLabels<10||maxStates<10||maxLabels>650000||maxStates>240000)return 2;
 full=(1u<<n)-1;
 for(int i=0;i<n;++i){
    for(int j=0;j<n;++j){
      if(preds[i][j])pm[i]|=1u<<j;
      if(i!=j&&!preds[i][j]&&!(succs[i]&preds[j]).any())incoming[j]|=1u<<i;
      L a=job[i].tok*job[j].fee,b=job[j].tok*job[i].fee;
      if(preds[j][i]||Hi[i]<=Lo[j])mn[i][j]=mx[i][j]=a;
      else if(preds[i][j]||Hi[j]<=Lo[i])mn[i][j]=mx[i][j]=b;
      else mn[i][j]=min(a,b),mx[i][j]=max(a,b);
    }
    for(int t=Lo[i];t<=Hi[i];++t)slot[t]|=1u<<i;
 }
 os.assign(size_t(full)+1,0);
 for(Mask m=1;m<=full;++m){int j=bit(m);os[m]=os[m^(1u<<j)]+job[j].tok;}
 warm();
 if(mode){
   memo.assign(size_t(full)+1,UNKNOWN);memo[full]=0;
   oracleStop=min(stopAt*.32,sec()+.65);
   L exactBill=minBill(0);
   if(exactBill>=0&&exactBill<CI&&I(exactBill)+fixedBill<=capB){
      Route p{};Mask m=0;int t=0;
      while(m!=full){
         for(Mask q=candidates(m);q;q&=q-1){
            int j=bit(q);Mask nm=m|1u<<j;
            if(memo[nm]!=UNKNOWN&&memo[m]==L(os[m])*job[j].fee+memo[nm]){
               p[t++]=j;m=nm;break;
            }
         }
      }
      submitRoute(p);
   }
 }
 if(fixedBill<=capB){
    AP a(Q,fixedBill,0,capB);
    auto b=stateBound(0,n);rootHigh=labelUpper(a,b);
    if(mode){
#ifdef ASTRA_ANYTIME_ROLLOUT
       bool proved=false;
       if(n>=14&&sec()<stopAt-.18)proved=guidedPhase(min(stopAt,sec()+min(.55,stopAt*.15)));
       if(!proved){if(sec()<stopAt)layered();else interrupted=true;}
       // Memory capped layer frontier retains its rigorous certificate; use
       // remaining external budget on complete DFS branches, never pretend
       // the skipped layered states no longer exist.
       if(interrupted&&memoryCapped&&sec()<stopAt-.03&&guidedPhase(stopAt)){
           interrupted=false;memoryCapped=false;
       }
#else
       if(sec()<stopAt)layered();else interrupted=true;
#endif
    }else{Route p{};brute(0,n,Q,fixedBill,0,p);}
 }
 // Full state graph was explored/pruned; only interval ambiguity between
 // completed competitors can keep us from asserting which route is exact.
 bool complete=!interrupted;
 bool certified=complete&&incumbent&&otherHigh<=bestLow;
 I upper=complete?max(bestHigh,otherHigh):max({bestHigh,otherHigh,rootHigh});
 if(!incumbent&&complete)upper=0;
 string status=certified?"GLOBAL_OPTIMUM":complete?(incumbent?"COMPLETE_NUMERIC_INTERVAL":"INFEASIBLE_PROVED"):(memoryCapped?"MEMORY_FRONTIER_CAP":"TIME_FRONTIER_CAP");
 if(incumbent){
   Seq p(n);for(int i=0;i<n;++i)p[i]=bestRoute[i];
   auto ev=eval(p);
   if(ev.bill!=bestC||Q+ev.arcs.gain!=bestX||ev.arcs.risk!=bestR||ev.bill>capB){cerr<<"incumbent internal validation failed\n";return 5;}
   for(int j:p)cout<<j+1<<" ";cout<<"\n";
 }
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(17)
     <<"{\"proof\":\""<<status<<"\",\"complete\":"<<(complete?"true":"false")<<",\"global_exact\":"<<(certified?"true":"false")
     <<",\"incumbent\":"<<(incumbent?"true":"false")<<",\"score_lo\":"<<scoreUnits(bestLow)<<",\"global_upper\":"<<scoreUnits(upper)
     <<",\"raw_lo\":\""<<i128str(bestLow)<<"\",\"raw_upper\":\""<<i128str(upper)<<"\",\"raw_scale\":"<<astra_pareto::P<<",\"normalizer\":"<<Q+100000LL*(n-1)
     <<",\"score_approx\":"<<(incumbent?scoreUnits(I(bestApprox*astra_pareto::P)):0)<<",\"time\":"<<sec()<<",\"peak_kib\":"<<ru.ru_maxrss
     <<",\"budget_states\":"<<budgetStates<<",\"oracle_interrupted\":"<<(oracleInterrupted?"true":"false")
     <<",\"expanded_states\":"<<statesExpanded<<",\"expanded_labels\":"<<labelsExpanded<<",\"added_labels\":"<<labelsAdded
     <<",\"peak_labels\":"<<peakLabels<<",\"peak_states\":"<<peakStates<<",\"pair_deletes\":"<<pairDeletes
     <<",\"affine_deletes\":"<<affineDeletes<<",\"union_deletes\":"<<unionDeletes<<",\"upper_deletes\":"<<upperDeletes
     <<",\"budget_deletes\":"<<budgetDeletes<<",\"complete_paths\":"<<bruteComplete
#ifdef ASTRA_ANYTIME_ROLLOUT
     <<",\"guided_nodes\":"<<guidedNodes<<",\"guided_completions\":"<<guidedCompletions
#endif
     <<"}\n";
 return incumbent?0:3;
}
}
int main(int argc,char**argv){try{return pareto_solver::run(argc,argv);}catch(exception&e){cerr<<e.what()<<"\n";return 4;}}

// END expanded local include: AstraParetoExact.cpp
