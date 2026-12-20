// V14 Last-divergence primal and directed certificate. Standalone C++17.
#define main astra_joint_old_main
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

#undef main
#include <sys/resource.h>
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
size_t peakBlock=0;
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
 return true;
}
inline P decode(int idx,int t){
 P q{};int s=0;for(int a=0;a<k-1;++a){q[a]=idx/stride[a];idx%=stride[a];s+=q[a];}q[k-1]=t-s;return q;
}
inline size_t position(int idx,int t){
 auto&r=rows[t];auto it=upper_bound(r.begin(),r.end(),idx,[](int x,const Row&z){return x<int(z.first);});
 if(it==r.begin())throw logic_error("trace row");--it;if(idx>=int(it->first+it->count))throw logic_error("trace interval");return offsets[t]+it->off+idx-it->first;
}
// Exact integer scalar score for a tangent at the incumbent quality.
// Numerator m and denominator d of multiplier are small (1 <= d <= m <= 4096).
constexpr Z DEN=1024,MINUS=-(Z(1)<<124);
using Scores=array<Z,K>;
vector<Scores> scores;vector<uint16_t> stamps;vector<unsigned char> tr;
Z gain[Max][Max];Z factor;
Z residual[Max][K];bool seenClass[Max][K];
unsigned long long visits=0,classes=0,offered=0,legal=0,won=0;
int passes=0,done=0,unresolved=-1;
bool useTrace=false;
Z peakExcess=0;
string dec(Z x){if(x<0)return "-"+dec(-x);string s;do{s+=char('0'+x%10);x/=10;}while(x);reverse(s.begin(),s.end());return s;}
Seq recoverAlt(int depth,int idx,int last,const Seq& incumbent){
 Seq p=incumbent;P q=decode(idx,depth);
 for(int t=depth;t;--t){
    int a=(tr[position(idx,t)]>>(2*last))&3;
    if(q[last]<=0)throw logic_error("trace depth");
    p[t-1]=chains[last][--q[last]];if(last!=k-1)idx-=stride[last];last=a;
 }
 return p;
}
Z scalar(const Seq& p){
 auto e=eval(p);if(e.bill>=INF)throw logic_error("bad reconstruction");
 Z z=-factor*(e.bill-fixedBill);for(int i=1;i<n;++i)z+=gain[p[i-1]][p[i]];return z;
}
// Save all alternative classes at the reference layers. A class fixes a
// complete suffix AND a different endpoint of the visited prefix.
bool pass(const Seq&w,const Sol&e,L m){
 const L H=Q+e.arcs.gain;if(!H||m<DEN||m>4096)return false;
 ++passes;
 factor=Z(500000)*H*m;
 for(int i=0;i<=n;++i)for(int j=0;j<n;++j)
    gain[i][j]=(Z(500000)*arc[i][j].gain-Z(H)*arc[i][j].risk)*capB*DEN;
 // value of the incumbent (without fixed bill) under multiplier 1, minus
 // the greatest possible extra Lagrange credit of a feasible competitor.
 Z limit=(Z(500000)*e.arcs.gain-Z(H)*e.arcs.risk)*capB*DEN
      -Z(500000)*H*(DEN*(e.bill-fixedBill)+(m-DEN)*(capB-fixedBill));
 L outputs[Max]{};int indices[Max]{};Z tail[Max]{};
 for(int t=1;t<=n;++t){
    int j=w[t-1],a=own[j];outputs[t]=outputs[t-1]+job[j].tok;
    indices[t]=indices[t-1]+(a==k-1?0:stride[a]);
 }
 for(int t=n-1;t>0;--t){
    // tail[t] excludes the bridge into w[t] and includes its bill.
    tail[t]=tail[t+1]-factor*outputs[t]*job[w[t]].fee+(t+1<n?gain[w[t]][w[t+1]]:0);
 }
 fill(stamps.begin(),stamps.end(),0);stamps[0]=1;scores[0].fill(MINUS);scores[0][0]=0;
 Z nextResidual[Max][K]{};bool present[Max][K]{};
 for(int t=1;t<=n;++t){
  if(sec()>deadline)return false;
  for(auto it=rows[t].rbegin();it!=rows[t].rend();++it){
   const Row&r=*it;P q=decode(r.first+r.count-1,t);
   for(int h=r.count-1;h>=0;--h,--q[k-2],++q[k-1]){
    if(((++visits)&65535)==0&&sec()>deadline)return false;
    int idx=r.first+h;L output=0;int endpoint[K]{};
    for(int a=0;a<k;++a){output+=pref[a][q[a]];endpoint[a]=q[a]?chains[a][q[a]-1]:n;}
    Scores val;val.fill(MINUS);unsigned char ptr=0;
    for(int a=0;a<k;++a)if(q[a]){
      int prev=idx-(a==k-1?0:stride[a]);if(stamps[prev]!=t)continue;
      int j=endpoint[a],old=q[a]>=2?chains[a][q[a]-2]:n;
      Z b=MINUS;int pc=0;
      if(t==1)b=0;
      else for(int c=0;c<k;++c)if(scores[prev][c]!=MINUS){
        Z z=scores[prev][c]+gain[c==a?old:endpoint[c]][j];
        if(z>b){b=z;pc=c;}
      }
      if(b!=MINUS){val[a]=b-factor*(output-job[j].tok)*job[j].fee;ptr|=pc<<(2*a);}
    }
    scores[idx]=val;stamps[idx]=t+1;
    if(useTrace)tr[offsets[t]+r.off+h]=ptr;
    if(idx==indices[t]){
      for(int a=0;a<k;++a)if(val[a]!=MINUS&&a!=own[w[t-1]]){
        Z alt=val[a]+tail[t]+(t<n?gain[endpoint[a]][w[t]]:0);
        nextResidual[t][a]=alt-limit;present[t][a]=true;
        if(useTrace&&alt>limit){
           Seq p=recoverAlt(t,idx,a,w);if(scalar(p)!=alt)throw logic_error("class score");
           ++offered;if(eval(p).bill<=capB)++legal;if(offer(p))++won;
        }
      }
    }
   }
  }
  if(stamps[indices[t]]!=t+1||scores[indices[t]][own[w[t-1]]]==MINUS)throw logic_error("lost reference prefix");
 }
 ++done;classes=0;unresolved=0;peakExcess=MINUS;
 for(int t=1;t<=n;++t)for(int a=0;a<k;++a){
   if(done>1&&present[t][a]!=seenClass[t][a])throw logic_error("class invariant");
   if(!present[t][a])continue;
   ++classes;
   if(!seenClass[t][a]||nextResidual[t][a]<residual[t][a])residual[t][a]=nextResidual[t][a];
   seenClass[t][a]=true;
   unresolved+=residual[t][a]>0;peakExcess=max(peakExcess,residual[t][a]);
 }
 return true;
}
int lastRun(int argc,char**argv){
 if(argc<3)return 2;
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 if(n==1&&!Q)Q=1;
 deadline=stod(argv[1]);
 if(string(argv[2])=="-")warm();else{ifstream f(argv[2]);Seq w(n);for(int&i:w){if(!(f>>i)||i<1||i>n)return 2;--i;}string s;if(f>>s)return 2;offer(w);}
 if(best.empty())return 3;
 Seq w=best;auto e=eval(w);cover();bool exact=k==1;
 if(k>=2&&k<=K&&makeGeometry()){
   size_t bytes=size_t(grid)*(sizeof(Scores)+sizeof(uint16_t));
   for(auto&r:rows)bytes+=r.capacity()*sizeof(Row);
   if(bytes<(189ULL<<20)){
    scores.resize(grid);stamps.resize(grid);
    if(bytes+offsets[n+1]<(192ULL<<20)){useTrace=true;tr.resize(offsets[n+1]);}
    vector<L> prices={1024,2048,4096,1536,1280,1152,1088,1056,1040,1032,1028,1026,1025};
    if(argc>3){prices.clear();for(int i=3;i<argc;++i)prices.push_back(stoll(argv[i]));}
    for(L m:prices){
       if(!pass(w,e,m))break;
       if(unresolved==0){exact=true;break;}
       if(won||sec()>deadline-.03)break;
    }
   }
 }
 if(exact)best=w;
 for(int j:best)cout<<j+1<<" ";cout<<"\n";
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(18)<<"{\"chains\":"<<k<<",\"passes\":"<<passes<<",\"completed\":"<<done<<",\"visits\":"<<visits
 <<",\"classes\":"<<classes<<",\"unresolved\":"<<unresolved<<",\"excess\":\""<<dec(peakExcess)<<"\",\"offered\":"<<offered
 <<",\"legal\":"<<legal<<",\"won\":"<<won<<",\"trace\":"<<useTrace<<",\"initial\":"<<value(e)<<",\"result\":"<<value(eval(best))
 <<",\"exact_reference\":"<<exact<<",\"time\":"<<sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<"}\n";
 return 0;
}
}
int main(int argc,char**argv){try{return astra_rolling::lastRun(argc,argv);}catch(exception&e){cerr<<e.what()<<'\n';return 4;}}
