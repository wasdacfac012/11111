// Single translation unit mechanically expanded from the frozen V13 source.
// No logic changes; this is a source packaging artifact, not the benchmark binary.
// V13 sparse complete chain progress DAG + budget-conditioned scalar suffix bounds.
// Only narrow chain widths can be practical; no beam pruning, and explicit
// time/memory/representation cap flags. Original V11 source not modified.
// Build: g++ -O3 -std=c++17 -march=native AstraChainExact.cpp -o chain_exact
// Usage: chain_resource [seconds=3.65] [pareto|affine|envelope] [full|resource|seed|single|witness]
// Optional witness is a development warm-start or a live same-run incumbent.
#define main astra_joint_old_main
// BEGIN EXPANDED old/AstraJoint.cpp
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

// END EXPANDED old/AstraJoint.cpp
#undef main
// BEGIN EXPANDED phase12/pareto_envelope.hpp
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

// END EXPANDED phase12/pareto_envelope.hpp
#include <sys/resource.h>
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
            if((h&255)==0&&(sec()>deadline||v.size()>240000))return false;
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
        if(totalStates>850000)return false;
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
        size_t cutCap=max<size_t>(1,min<size_t>(14,(32ULL<<20)/max<size_t>(1,totalStates*sizeof(L))));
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
        constexpr size_t capLabels=360000,capTrace=2200000;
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
int run(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 if(n==1&&Q==0)Q=1;
 if(argc>1)stopAt=atof(argv[1]);if(argc>2){string m=argv[2];if(m=="pareto")mode=0;else if(m=="affine")mode=1;else if(m=="envelope")mode=2;else return 2;}
 if(argc>3){string arg=argv[3];
       if(arg=="full"||arg=="resource"||arg=="seed"||arg=="single")resourceVariant=arg;
       else{ifstream f(arg);Seq p(n);for(int&i:p){if(!(f>>i)||i<1||i>n)return 2;--i;}offer(p);}
    }
 warm();cover();
 if(!unsupported){
    // Structurally sparse exact graph first. If it cannot be built in its
    // budget, use the previous safe progress representation (not a partial graph).
    bool sparseOK=resourceGraph.build(min(stopAt*.24,sec()+.65));
    if(sparseOK){
       sparseUsed=true;
       if(resourceGraph.feasible){
          resourceGraph.train(min(stopAt*.48,sec()+.75));
          if(resourceVariant=="seed")resourceGraph.cuts.clear();
          if(sec()<stopAt)resourceGraph.search();
          else{
             int at=resourceGraph.state(0,k);
             rootHi=resourceGraph.nonlinearUB(0,at,Q,fixedBill,0,resourceGraph.tangent(0,at,Q,fixedBill,0));
             interrupted=true;
          }
       }else rootHi=0;
    }else{
       resourceGraph=SparseResource{};
       if(radixOK){
          tables();budgetOracle();
          scalarSeed(1);if(!have)scalarSeed(8);
          Progress q{};rootHi=ub(Q,fixedBill,0,bounds(0,q));
          if(sec()<stopAt)layered();else interrupted=true;
       }else{
          // Sparse graph could not be completed and the old radix is not
          // representable. Return a genuine incumbent only; no exact claim.
          unsupported=true;rootHi=I(Q+100000LL*(n-1))*astra_pareto::P;
       }
    }
 }else{
    // Generic trivial upper, only for a representation refusal.
    rootHi=I(Q+100000LL*(n-1))*astra_pareto::P;
 }
 bool complete=!interrupted&&!unsupported,exact=complete&&have&&otherHi<=bestLo;
 if(have){for(int j:best)cout<<j+1<<" ";cout<<"\n";}
 I upper=complete?max(bestHi,otherHi):max({bestHi,otherHi,rootHi});
 if(!have&&complete)upper=0;
 string status=unsupported?"UNSUPPORTED_CHAIN_WIDTH":exact?"GLOBAL_OPTIMUM":complete?(have?"COMPLETE_NUMERIC_INTERVAL":"INFEASIBLE_PROVED"):(memory?"MEMORY_FRONTIER_CAP":"TIME_FRONTIER_CAP");
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(17)<<"{\"proof\":\""<<status<<"\",\"global_exact\":"<<(exact?"true":"false")<<",\"complete\":"<<(complete?"true":"false")
     <<",\"n\":"<<n<<",\"chains\":"<<k<<",\"product\":"<<product<<",\"radix_ok\":"<<(radixOK?"true":"false")<<",\"raw_lo\":\""<<show(bestLo)<<"\",\"raw_upper\":\""<<show(upper)
     <<"\",\"raw_scale\":"<<astra_pareto::P<<",\"normalizer\":"<<Q+100000LL*(n-1)<<",\"score_lo\":"<<pts(bestLo)<<",\"score_upper\":"<<pts(upper)
     <<",\"time\":"<<sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<",\"budget_states\":"<<budgetStates<<",\"oracle_interrupted\":"<<(oracleInterrupted?"true":"false")
     <<",\"scalar_states\":"<<scalarStates<<",\"expanded_states\":"<<expandedStates<<",\"expanded_labels\":"<<expandedLabels<<",\"added_labels\":"<<addedLabels
     <<",\"peak_labels\":"<<peakLive<<",\"peak_states\":"<<peakStates<<",\"traces\":"<<trace.size()<<",\"pareto_cuts\":"<<paretoCuts<<",\"affine_cuts\":"<<affineCuts
     <<",\"union_cuts\":"<<unionCuts<<",\"upper_cuts\":"<<upperCuts<<",\"budget_cuts\":"<<budgetCuts<<",\"complete_paths\":"<<completePaths
     <<",\"variant\":\""<<resourceVariant<<"\"" 
     <<",\"sparse_used\":"<<(sparseUsed?"true":"false")<<",\"progress_nodes\":"<<resourceGraph.size()<<",\"sparse_states\":"<<resourceGraph.totalStates
     <<",\"graph_edges\":"<<resourceGraph.edgeCount<<",\"trimmed_edges\":"<<resourceGraph.trimmedEdges<<",\"dead_nodes\":"<<resourceGraph.deadNodes
     <<",\"cut_trials\":"<<resourceGraph.cutTrials<<",\"cut_states\":"<<resourceGraph.cutStates<<",\"cut_count\":"<<resourceGraph.cuts.size()
     <<",\"cut_rejects\":"<<resourceGraph.cutRejects<<",\"resource_rejects\":"<<resourceGraph.resourceRejects<<"}\n";
 return have?0:3;
}
}
int main(int argc,char**argv){try{return astra_chain::run(argc,argv);}catch(exception&e){cerr<<e.what()<<"\n";return 4;}}
