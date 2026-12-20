// Astra primal research prototype. C++17. Source-parser and two-assignment
// model from the user-provided AstraJoint.cpp; action/search code follows.
// Build: g++ -O3 -std=c++17 astra_primal.cpp -o astra_primal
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
inline double prepare_deadline=1e100;
struct PreparationTime {};
inline void prepareGuard(){if(sec()>=prepare_deadline)throw PreparationTime{};}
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
   for(int s=0;s<=tot;s+=256){if((s&65535)==0)prepareGuard();while(idx+1<n&&X[idx+1]<=s)idx++;which.push_back(idx);}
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
     prepareGuard(); Lo[i]=max(Lo[i],int(prec[i].count()));Hi[i]=min(Hi[i],n-1-int(succ[i].count()));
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
     if(j==0||j==1)prepareGuard();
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
       prepareGuard(); int j=n;owner[j]=i;fill(value.begin(),value.end(),inf);bitset<Max+1>seen;
       do{
          prepareGuard(); int a=owner[j],b=-1;L dd=inf;seen.set(j);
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
      prepareGuard(); add(graph.row[i],i==n?n:width);
      add(graph.col[i],i==n?n:width/2+1);
   }
 }
 double objective(const VD&z,VD&g){
    double y=0;g.assign(dim,0);
    for(int i=0;i<=n;i++){y-=z[z0+i];g[z0+i]=-1;}
    for(int t=0;t<n;t++){y+=z[q0+t];g[q0+t]=1;}
    double itau=1./tau;
    for(int i=0;i<=n;i++){
       if((i&15)==0)prepareGuard(); double ma=-1e300;int m=f[i].size();tmp.resize(m);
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
       if((i&15)==0)prepareGuard(); int offset=i*c.k;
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
   size_t no=0;
   for(auto&e:graph.edge){
      if((no++&255)==0)prepareGuard();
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

} // routing
namespace primal {
using namespace routing;
constexpr double MISS=-1e100;
struct Config {
 string guide="dual",witness; uint64_t seed=1; double deadline=4.08, train=0.9,prepare=0.;
 int trials=INT_MAX,maxk=12,exact=10,blocks=0,patches=0;bool verbose=false;
} cfg;
struct Result {
 Seq path; Sol sol;
 double score=MISS;
};
mt19937_64 rng;
double rand01(){return (rng()>>11)*0x1.0p-53;}
double fit(const Sol&s){
 if(s.bill>capB)return MISS;
 int h=Q+s.arcs.gain;
 if(!h)return -1e90;
 return log(double(h))-double(s.bill)*invB-double(s.arcs.risk)/500000.;
}
double points(const Result&s){
 return Q+100000LL*(n-1)==0?0:100.*exp(s.score)/(Q+100000LL*(n-1));
}
bool accept(Result& best,Seq path){
 Sol s=eval(path);double f=fit(s);
 if(f<=best.score||s.bill>capB)return false;
 best={move(path),s,f};return true;
}
bool timeup(){return sec()>=cfg.deadline-.009;}
bool exhaust(Result&best){
 bitset<Max> used;
 Seq seq; seq.reserve(n);
 uint64_t nodes=0;bool complete=true;
 function<void(int,int,I64,I64)> dfs=[&](int t,int prev,I64 tok,I64 bill){
   if((++nodes&2047)==0&&timeup()){complete=false;return;}
   if(t==n){accept(best,seq);return;}
   for(int u=0;u<n;u++)if(!used[u]&&Hi[u]<t)return;
   for(int u=0;u<n&&complete;u++)if(!used[u]&&Lo[u]<=t&&t<=Hi[u]&&(preds[u]&~used).none()){
      I64 cb=bill+tok*job[u].fee;if(cb>capB)continue;
      used.set(u);seq.push_back(u);
      dfs(t+1,u,tok+job[u].tok,cb);
      used.reset(u);seq.pop_back();
   }
 };
 dfs(0,n,0,fixedBill);
 if(cfg.verbose)cerr<<"tiny_nodes="<<nodes<<" completed="<<complete<<'\n';
 return complete;
}
struct Guides {
 vector<vector<pair<double,int>>> donor; // row's low-regret partner columns
 vector<int> mate,slot; vector<double> slotRegret;
 unique_ptr<Check> ap;
 bool have=false;
 void build(Result& best){
    donor.resize(n+1);mate.assign(n+1,-1);slot.assign(n,-1);slotRegret.assign(n,0);
    if(cfg.guide=="none"||sec()>cfg.deadline-.04||n<2)return;
    const double startPrep=sec();
    prepare_deadline=min(cfg.deadline-.025,
      cfg.prepare>0 ? startPrep+cfg.prepare : max(startPrep+.025,cfg.deadline*.41));
    int aux=0;for(int i=0;i<n;i++)aux|=job[i].tok==0;
    int h=best.path.empty()?Q+85000*(n-1):Q+best.sol.arcs.gain;
    if(h<=0)h=max(1,Q+85000*(n-1));
    const int bins=max(8,min(40,12000/(n+1)));
    L mu=M;if(!best.path.empty()&&capB-best.sol.bill<capB/2000)mu=4*M;
    c.build(aux,0,mu,h,bins);
    graph.build();
    auto original=make_unique<Check>();original->verify({},0,false);
    ap=move(original);
    if(cfg.guide=="dual"&&cfg.train>0&&sec()<min(cfg.train,cfg.deadline-.35)){
       try{
          opt.build(6,ap->arcs);
          const double end=min(cfg.train,cfg.deadline-.35);
          opt.lbfgs(32,.008,end);
          if(sec()<end)opt.lbfgs(24,.001,end);
          auto priced=make_unique<Check>();priced->verify(opt.x,0,false);
          if(priced->top<=ap->top)ap=move(priced);
       }catch(const PreparationTime&){if(cfg.verbose)cerr<<"priced preparation clipped; using initial matching\n";}
       catch(const exception&e){if(cfg.verbose)cerr<<"using unpriced matrix: "<<e.what()<<'\n';}
    }
    prepare_deadline=1e100;
    mate=ap->arcs.mate;
    slot=ap->slot.mate;
    for(int i=0;i<=n;i++) {
       auto&di=donor[i];
       for(int j=0;j<n;j++)if(ap->arcs.w[i][j]!=-inf) {
           L x=-ap->arcs.w[i][j]-ap->arcs.u[i]-ap->arcs.v[j];
           di.push_back({x/double(T),j});
       }
       auto lim=di.begin()+min<size_t>(12,di.size());
       partial_sort(di.begin(),lim,di.end()); di.erase(lim,di.end());
    }
    have=true;
    if(cfg.verbose)cerr<<"matching_built_s="<<sec()<<" root_arc="<<ap->arcs.score<<" root_slot="<<ap->slot.score<<'\n';
 }
 double arcRegret(int i,int j)const{
    if(!have||ap->arcs.w[i][j]==-inf)return 0.;
    return (-ap->arcs.w[i][j]-ap->arcs.u[i]-ap->arcs.v[j])/double(T);
 }
 double rankRegret(int i,int t)const{
    if(!have||cfg.guide!="dual"||ap->slot.w[i][t]==-inf)return 0.;
    return (-ap->slot.w[i][t]-ap->slot.u[i]-ap->slot.v[t])/double(T);
 }
} guide;

Seq construct(int style, int iteration, bool backwards, double costWeight,bool requireBudget=true){
 vector<int> remain(n);bitset<Max> used;
 Seq s; s.reserve(n);
 I64 tok=0,bill=fixedBill, slackUsed=0;
 int prev=n;
 vector<int> smithOrder(n);iota(smithOrder.begin(),smithOrder.end(),0);
 sort(smithOrder.begin(),smithOrder.end(),[](int i,int j){
    I64 a=job[i].tok*job[j].fee,b=job[j].tok*job[i].fee;
    return a==b?i<j:a<b;
 });
 I64 minBill=fixedBill, totalTok=0,totalFee=0;
 for(int i:smithOrder){minBill+=totalTok*job[i].fee;totalTok+=job[i].tok;totalFee+=job[i].fee;}
 if(requireBudget&&minBill>capB)return {};
 double h=max(1,Q+85000*(n-1));
 vector<double> noise(n);for(auto&x:noise)x=rand01();
 for(int i=0;i<n;i++)remain[i]=backwards?post[i].size():pre[i].size();
 for(int tt=0;tt<n;tt++){
   const int t=backwards?n-1-tt:tt;
   int best=-1,bestUrg=n+1;double bval=MISS;
   int earliest=n+1,deadline[Max]={0};
   I64 penalty[Max]={0},freeTok=0,freeFee=0;
   for(int q=0;q<n;q++){
     int i=smithOrder[backwards?n-1-q:q];
     if(used[i])continue;
     int dead=backwards?n-1-Lo[i]:Hi[i];
     if(dead<tt)return {};
     ++deadline[dead];earliest=min(earliest,dead);
     penalty[i]=backwards?freeTok*job[i].fee-freeFee*job[i].tok:freeFee*job[i].tok-freeTok*job[i].fee;
     freeTok+=job[i].tok;freeFee+=job[i].fee;
   }
   int firstTight=n-1,count=0;
   for(int h=tt;h<n;h++){
      count+=deadline[h];
      if(count>h-tt+1)return {};
      if(count==h-tt+1){firstTight=h;break;}
   }
   for(int i=0;i<n;i++)if(!used[i]&&!remain[i]&&Lo[i]<=t&&t<=Hi[i]){
     int dead=backwards?n-1-Lo[i]:Hi[i];
     if(dead>firstTight||(requireBudget&&penalty[i]>capB-minBill-slackUsed))continue;
     auto edge=backwards?arc[i][prev]:arc[prev][i];
     I64 added=tok*(backwards?job[i].tok:job[i].fee);
     if(requireBudget&&added>capB-bill)continue;
     double ratio=double(job[i].tok)/(job[i].fee+1e-40);
     double wb=edge.gain/h-edge.risk/500000.0;
     if(guide.have&&(style==3||style==5))wb-=guide.arcRegret(backwards?i:prev,backwards?prev:i);
     double smith=(backwards?1:-1)*ratio/50000.;
     double normalizedLoss=double(penalty[i])/max(1.,double(requireBudget?capB-minBill-slackUsed:capB)/(requireBudget?1.:n));
     double val=wb-costWeight*normalizedLoss*.04+noise[i]*.015;
     int urgency=0;
     switch(style){
       case 0: urgency=dead;val=smith+noise[i]*.001;break;
       case 1: urgency=dead;val=wb+noise[i]*.004;break;
       case 2: val=smith+noise[i]*.0001;break;
       case 3: val=wb + .006/(dead-tt+1) + .003*noise[i];break;
       case 4: val=smith + .25/(dead-tt+1) + noise[i]*.10;break;
       case 5: val+=.05/(dead-tt+1) + .02*noise[i];break;
       case 6: val=-100*normalizedLoss+.01*smith+.003/(dead-tt+1) + noise[i]*.0001;break;
       default: val=wb+.07/(dead-tt+1)-costWeight*.22*normalizedLoss+noise[i]*((iteration%20+1)/200.);break;
     }
     if(urgency<bestUrg||(urgency==bestUrg&&val>bval)){best=i;bestUrg=urgency;bval=val;}
   }
   if(best<0)return {};
   slackUsed+=penalty[best];
   bill+=tok*(backwards?job[best].tok:job[best].fee);
   tok+=backwards?job[best].fee:job[best].tok;
   used.set(best);s.push_back(best);prev=best;
   for(int u:(backwards?pre[best]:post[best]))remain[u]--;
 }
 #ifndef NDEBUG
 assert(bill==minBill+slackUsed);
 #endif
 if(backwards)reverse(s.begin(),s.end());
 return s;
}

void initialize(Result&best){
 double cutoff=min(.48,cfg.deadline*.25);
 for(int it=0;it<160&&(it<8||sec()<cutoff);it++){
   if(timeup())break;
   // Exact deterministic Smith order for fully unconstrained instances.
   if(it==0&&freeRun){
      Seq a(n);iota(a.begin(),a.end(),0);
      sort(a.begin(),a.end(),[](int i,int j){
         I64 x=job[i].tok*job[j].fee,y=job[j].tok*job[i].fee;
         return x==y?i<j:x<y;
      });
      accept(best,move(a));
   }
   auto s=construct(it%8,it,(it/8)%2,double(it%13)/2.);
   if(!s.empty())accept(best,move(s));
 }
}

struct Neighborhood {
 int k=0,all=0,len=1;
 Seq ranks,ids;
 array<int,16> required{},permit{},left{},right{}, endId{};
 I64 external[16][16]{}, fixed=0, blockTok[16]{},blockFee[16]{};
 Link uf[16][16]{}, frozen;
 vector<I64> tok;
 bool set(const Result&base,Seq positions,int width=1){
   ranks=move(positions);sort(ranks.begin(),ranks.end());
   ranks.erase(unique(ranks.begin(),ranks.end()),ranks.end());
   len=width;k=ranks.size();if(k<2||k>15)return false;
   all=(1<<k)-1;
   array<int,Max> index{}, pos{};
   bitset<Max> chosen;
   fill_n(index.begin(),n,-1);
   for(int t=0;t<n;t++)pos[base.path[t]]=t;
   fixed=fixedBill;frozen={};
   for(int a=0;a<k;a++){
      int p=ranks[a];if(p<0||p+len>n||(a&&ranks[a-1]+len>p))return false;
      ids.push_back(base.path[p]);endId[a]=base.path[p+len-1];
      for(int t=p;t<p+len;t++){
         int u=base.path[t];index[u]=a;chosen.set(u);
         fixed+=blockTok[a]*job[u].fee;
         blockTok[a]+=job[u].tok;blockFee[a]+=job[u].fee;
         if(t>p)frozen=frozen+arc[base.path[t-1]][u];
      }
   }
   vector<I64> tpre(n+1),fsp(n+1);
   for(int t=0;t<n;t++)tpre[t+1]=tpre[t]+(chosen[base.path[t]]?0:job[base.path[t]].tok);
   for(int t=n-1;t>=0;t--)fsp[t]=fsp[t+1]+(chosen[base.path[t]]?0:job[base.path[t]].fee);
   for(int t=0;t<n;t++)if(!chosen[base.path[t]]){
       int v=base.path[t];
       fixed+=tpre[t]*job[v].fee;
       if(t&&!chosen[base.path[t-1]])frozen=frozen+arc[base.path[t-1]][v];
   }
   for(int a=0;a<k;a++){
      int lower=0, upper=n-len;
      for(int t=ranks[a];t<ranks[a]+len;t++){
         int offset=t-ranks[a],u=base.path[t];
         lower=max(lower,Lo[u]-offset);upper=min(upper,Hi[u]-offset);
         for(int j=0;j<n;j++){
           if(preds[u][j]){
             if(chosen[j]&&index[j]!=a)required[a]|=1<<index[j];
             else if(!chosen[j])lower=max(lower,pos[j]+1-offset);
           }
           if(succs[u][j]&&!chosen[j])upper=min(upper,pos[j]-1-offset);
         }
      }
      for(int r=0;r<k;r++)if(lower<=ranks[r]&&ranks[r]<=upper)permit[r]|=1<<a;
   }
   for(int r=0;r<k;r++) {
     int p=ranks[r];
     left[r]=(r&&ranks[r-1]+len==p)?-1:p?base.path[p-1]:n;
     right[r]=(r+1<k&&ranks[r+1]==p+len)?-1:p+len<n?base.path[p+len]:n;
     for(int a=0;a<k;a++){
        external[r][a]=tpre[p]*blockFee[a]+blockTok[a]*fsp[p+len];
        uf[r][a]=(left[r]<0?Link():arc[left[r]][ids[a]])+(right[r]<0?Link():arc[endId[a]][right[r]]);
     }
   }
   tok.resize(all+1);for(int x=1;x<=all;x++){int a=__builtin_ctz(x);tok[x]=tok[x&(x-1)]+blockTok[a];}
   return true;
 }
 struct Label { double value=MISS;I64 bill=0;int gain=0,risk=0;short prior=-1; };
 vector<Label> dp;
 size_t attempts=0;
 bool run(Result&incumbent,const Result&base,double price,double slope=0.,bool repair=false){
   // Lossy scalar state selection; budget and scoring at every output exact.
   const double H=max(1.,double(Q+base.sol.arcs.gain)*(1+slope));
   const double cg=1./H,cr=1./500000.,cc=price*invB;
   dp.assign(size_t(all+1)*k,{});
   attempts=0;
   auto step=[&](int rem,int mask,int prev,const Label&s,int r) {
      while(rem){
        int a=__builtin_ctz(unsigned(rem));rem&=rem-1;
        if(required[a]&~mask)continue;
        int u=ids[a];
        I64 cb=s.bill+external[r][a]+tok[mask]*blockFee[a];
        if(cb>(repair?base.sol.bill:capB))continue;
        Link e=uf[r][a]; if(left[r]<0)e=e+arc[endId[prev]][u];
        int g=s.gain+e.gain,rs=s.risk+e.risk;
        double v=repair?-double(cb):cg*g-cr*rs-cc*cb;
        Label& dst=dp[(mask|(1<<a))*k+a];
        if(v>dst.value||(v==dst.value&&cb<dst.bill))dst={v,cb,g,rs,short(prev)};
      }
   };
   step(permit[0],0,-1,{0.,fixed,frozen.gain,frozen.risk,-1},0);
   for(int m=1;m<all;m++){
      if((m&511)==0&&timeup())return false;
      int r=__builtin_popcount(unsigned(m)), p=m,rem=permit[r]&~m;
      if(!rem)continue;
      while(p){
        int j=__builtin_ctz(unsigned(p));p&=p-1;
        const Label& s=dp[m*k+j];
        if(s.value!=MISS){++attempts;step(rem,m,j,s,r);}
      }
   }
   bool improved=false;
   for(int j=0;j<k;j++){
      const Label& v=dp[all*k+j];
      if(v.value==MISS||(repair ? v.bill>=incumbent.sol.bill : fit({v.bill,{v.gain,v.risk}})<=incumbent.score))continue;
      Seq p=base.path;
      for(int m=all,a=j,r=k-1;r>=0;r--){
         copy_n(base.path.begin()+ranks[a],len,p.begin()+ranks[r]);
         int next=dp[m*k+a].prior;m^=1<<a;a=next;
      }
      #ifndef NDEBUG
      auto s=eval(p);assert(s.bill==v.bill&&s.arcs.gain==v.gain&&s.arcs.risk==v.risk);
      #endif
      if(repair){
         incumbent={move(p),{v.bill,{v.gain,v.risk}},fit({v.bill,{v.gain,v.risk}})};
         improved=true;
      }else improved|=accept(incumbent,move(p));
   }
   return improved;
 }
};
Seq choose(const Result&base,int trial){
 const int maxk=min(cfg.maxk,n);
 const int k=min(maxk,trial%5==0?max(7,maxk-2):maxk);
 vector<int> pos(n);for(int t=0;t<n;t++)pos[base.path[t]]=t;
 vector<double> quality(n);
 const double H=max(1,Q+base.sol.arcs.gain);
 for(int t=0;t<n;t++){
    int u=t?base.path[t-1]:n,v=base.path[t];
    quality[t]=guide.arcRegret(u,v)+guide.rankRegret(v,t)
        +(t ? (.0012-arc[u][v].gain/H+arc[u][v].risk/500000.) : 0.);
 }
 vector<char> selected(n);
 Seq ranks;
 auto add=[&](int a){if(a>=0&&a<n&&!selected[a]&&(int)ranks.size()<k){selected[a]=1;ranks.push_back(a);return true;}return false;};
 auto nearby=[&](int t){
    if(trial%4==0){add(t-2);add(t+2);}
    else if(trial%4!=1){add(t + ((rng()&1)?1:-1));}
 };
 int a=rng()%n;
 for(int it=0;it<10;it++){
    int z=rng()%n;
    if(quality[z]+rand01()*.0012>quality[a]+rand01()*.0012)a=z;
 }
 add(a);
 const bool wrap=trial%8==7;
 if(!guide.have||wrap||trial%7==6){
    if(trial%2){for(int d=1;(int)ranks.size()<k;d++){add(a-d);add(a+d);}}
    else {
      nearby(a);
      for(int tries=0;tries<6*n&&(int)ranks.size()<k;tries++){
         int r=rng()%n;
         if(trial%4==2&&abs(r-a)>max(k,n/10))continue;
         if(trial%4==0&& (ranks.size()&1) && r>0)r=ranks.back()+1;
         add(r);
      }
    }
 }else{
    int prev=a?base.path[a-1]:n;
    for(int pulse=0;pulse<k/3+2&&(int)ranks.size()<k;pulse++){
      int t=pulse==0?a:ranks[rng()%ranks.size()];
      if(pulse>0&& (rng()&1) && t+1<n)t++;
      int i=t?base.path[t-1]:n, jbest=-1;
      if(pulse==0)i=prev;
      const vector<pair<double,int>>& row=guide.donor[i];
      double val=MISS;
      for(auto [rc,j]:row){
        int p=pos[j];
        if(p==t||p==t-1||selected[p]||Lo[j]>t||Hi[j]<t)continue;
        // Rank regret prioritizes arc-position agreement, but need not prune.
        int v=base.path[t];
        double v0=-rc-guide.rankRegret(j,t)-.4*guide.rankRegret(v,p);
        if(Lo[v]>p||Hi[v]<p)v0-=.001;
        if(guide.mate[i]==j)v0+=.0005;
        v0+=rand01()*.0011;
        if(v0>val){val=v0;jbest=j;}
      }
      if(jbest<0)continue;
      int p=pos[jbest];
      add(t);add(p);
      if(cfg.guide=="dual"&&trial%3==0 && guide.slot[jbest]!=p && guide.slot[jbest]!=t) {
          int d=guide.slot[jbest];if(d>=0&&abs(p-d)<max(2,n/5))add(d);
      }
      if(trial%3==1){add(t-1);add(p+1);}
      else if(trial%3==2){add(t+1);add(p-1);}
    }
    nearby(a);
 }
 for(int z=0;z<6*n&&(int)ranks.size()<k;z++){
    int q=trial%3==0 ? a+int(rng()%(2*max(3,n/10)+1))-max(3,n/10) : int(rng()%n);
    add(q);
 }
 for(int t=0;t<n&&(int)ranks.size()<k;t++)add(t);
 return ranks;
}

Seq chooseBlocks(const Result&base,int trial,int len){
 const int k=min({10,cfg.maxk,n/len}),limit=n-len+1;
 if(k<2)return {};
 Seq ranks;
 vector<int> pos(n);for(int t=0;t<n;t++)pos[base.path[t]]=t;
 auto allowed=[&](int t){
   if(t<0||t>=limit||(int)ranks.size()>=k)return false;
   for(int a:ranks)if(abs(t-a)<len)return false;
   return true;
 };
 auto add=[&](int t){if(!allowed(t))return false;ranks.push_back(t);return true;};
 auto regret=[&](int t){
    double q=0.;
    if(t){int u=base.path[t-1],v=base.path[t];q+=guide.arcRegret(u,v)+.001-arc[u][v].gain/double(max(1,Q+base.sol.arcs.gain));}
    if(t+len<n){int u=base.path[t+len-1],v=base.path[t+len];q+=guide.arcRegret(u,v)+.001-arc[u][v].gain/double(max(1,Q+base.sol.arcs.gain));}
    return q;
 };
 int a=rng()%limit;
 for(int j=0;j<8;j++){
    int q=rng()%limit;
    if(regret(q)>regret(a))a=q;
 }
 add(a);
 if(guide.have){
    for(int it=0;it<k*3&&(int)ranks.size()<k;it++){
      int t=ranks[rng()%ranks.size()],i=(it&1)?base.path[t+len-1]:t?base.path[t-1]:n;
      double val=MISS;int best=-1;
      for(auto [rc,j]:guide.donor[i]){
        int p=pos[j],q=(it&1)?t+len:t;
        if(q>=limit || !allowed(p) || abs(p-q)<len || Lo[j]>q || Hi[j]<q)continue;
        double v=-rc-guide.rankRegret(j,q)+rand01()*.001;
        if(v>val){val=v;best=p;}
      }
      add(best);
      if((it&1)&&allowed(t+len))add(t+len);
    }
 }
 else if(trial%2==0){for(int d=1;d<k&&(int)ranks.size()<k;d++){add(a-d*len);add(a+d*len);}}
 for(int j=0;j<3*n&&(int)ranks.size()<k;j++){
    int q=j<n/2 && trial%2 ? a+int(rng()%(2*max(n/9,len*k)+1))-max(n/9,len*k):int(rng()%limit);
    add(q);
 }
 return ranks;
}

void rescue(Result& best){
 Result cheap;
 for(int it=0;it<24&&!timeup();it++){
    auto s=construct((it%4==0)?0:(it%4==1)?2:(it%4==2)?6:7,it,(it/4)%2,double(it%10+1),false);
    if(s.empty())continue;
    auto a=eval(s);
    if(a.bill<cheap.sol.bill)cheap={move(s),a,fit(a)};
 }
 if(cheap.path.empty())return;
 if(cfg.verbose)cerr<<"budget_rescue_start="<<cheap.sol.bill<<" vs "<<capB<<'\n';
 int trials=0;const auto polish=max(sec()+.04,cfg.deadline*.94);
 for(int t=0;cheap.sol.bill>capB&&sec()<polish&&!timeup();t++){
    const Result base=cheap;
    Neighborhood nb;
    int width=t%3==0?2+t%5:1;
    Seq ranks=width>1?chooseBlocks(base,t,width):choose(base,t);
    if(!nb.set(base,move(ranks),width))continue;
    nb.run(cheap,base,0.,0.,true);++trials;
 }
 if(cfg.verbose)cerr<<"budget_rescue_final="<<cheap.sol.bill<<" trials="<<trials<<'\n';
 if(cheap.sol.bill<=capB)accept(best,move(cheap.path));
}

bool patchAssignment(Result& best,int generation,double end){
 // On fully unconstrained positions/dependencies, swapping the heads of one
 // edge in each of two distinct cycles joins the components. Budget is not
 // inferred from the assignment: all rotations are checked by integer cost.
 if(!freeRun||!guide.have||n<2||sec()>=end)return false;
 Seq next=guide.mate,component(n+1,-1);
 int number=0;
 for(int i=0;i<=n;i++)if(component[i]<0){
    for(int j=i;component[j]<0;j=next[j])component[j]=number;
    ++number;
 }
 auto& a=guide.ap->arcs.w;
 while(number>1){
    if(sec()>=end)return false;
    L lo=inf;int p=-1,q=-1;
    for(int i=0;i<=n;i++)for(int j=i+1;j<=n;j++){
      if(component[i]==component[j]||a[i][next[j]]==-inf||a[j][next[i]]==-inf)continue;
      L z=a[i][next[i]]+a[j][next[j]]-a[i][next[j]]-a[j][next[i]];
      if(generation){
         // Perturb only the merge decisions, never legality or scoring.
         uint64_t x=(i*10296337ULL+j*8173331933ULL+generation*631255807ULL + cfg.seed*989273ULL);
         x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;
         z+=L(x%5000001ULL)*(1+generation%5);
      }
      if(z<lo){lo=z;p=i;q=j;}
    }
    if(p<0)return false;
    int from=component[q],to=component[p];
    swap(next[p],next[q]);for(int& t:component)if(t==from)t=to;
    --number;
 }
 Seq route;
 for(int i=next[n];i!=n;i=next[i])route.push_back(i);
 if(int(route.size())!=n)return false;
 Sol full=eval(route);
 I64 ot=0,pt=0;
 for(int i=0;i<n;i++){ot+=job[i].tok;pt+=job[i].fee;}
 Link circle=full.arcs+arc[route.back()][route.front()];
 int bestRot=-1;double high=best.score;
 for(int t=0;t<n;t++){
   int head=route[t],tail=route[(t+n-1)%n];
   full.arcs=circle-arc[tail][head];
   const double score=fit(full);
   if(score>high){high=score;bestRot=t;}
   full.bill+=job[head].fee*ot-job[head].tok*pt;
 }
 if(bestRot<0)return false;
 rotate(route.begin(),route.begin()+bestRot,route.end());
 return accept(best,move(route));
}

int solve(int argc,char**argv){
  for(int i=1;i<argc;i++){
    string name=argv[i];
    auto val=[&](){if(i+1>=argc)throw logic_error("option needs value: "+name);return string(argv[++i]);};
    if(name=="--witness")cfg.witness=val();
    else if(name=="--seconds")cfg.deadline=stod(val());
    else if(name=="--train")cfg.train=stod(val());
    else if(name=="--prepare")cfg.prepare=stod(val());
    else if(name=="--seed")cfg.seed=stoull(val());
    else if(name=="--guide")cfg.guide=val();
    else if(name=="--trials")cfg.trials=stoi(val());
    else if(name=="--patches")cfg.patches=stoi(val());
    else if(name=="--blocks")cfg.blocks=stoi(val());
    else if(name=="--max-k")cfg.maxk=stoi(val());
    else if(name=="--exact")cfg.exact=stoi(val());
    else if(name=="--verbose")cfg.verbose=true;
    else throw logic_error("unknown option: "+name);
  }
  if(cfg.deadline<=0||cfg.train<0||cfg.prepare<0||cfg.trials<0||cfg.maxk<2||cfg.maxk>15||cfg.exact<0||cfg.exact>12||cfg.blocks<0||cfg.blocks>4||cfg.patches<0||cfg.patches>100
      ||(cfg.guide!="none"&&cfg.guide!="arc"&&cfg.guide!="dual"))throw logic_error("invalid configuration");
  rng.seed(cfg.seed);
  AstraTextReader input; if(!input.load()||!input.finish())throw logic_error("bad input");
  Result best;
  if(!cfg.witness.empty()){
    ifstream fp(cfg.witness);
    Seq a(n);for(int&i:a){if(!(fp>>i))throw logic_error("missing witness task");--i;}
    string extra;if(fp>>extra)throw logic_error("extra witness data");
    if(!accept(best,move(a)))throw logic_error("infeasible witness");
  }
  const bool anchored=!best.path.empty();
  if(!anchored)initialize(best);
  if(best.path.empty()&&n>cfg.exact&&!timeup())rescue(best);
  double initial=points(best);
  bool exact=false;
  if(n<=cfg.exact)exact=exhaust(best);
  int stages=0,wins=0,bstages=0,bwins=0,pcwins=0;
  size_t labels=0;
  if(!exact&&!timeup()&&n>=2&&cfg.trials){
    try{guide.build(best);}
    catch(const PreparationTime&){if(cfg.verbose)cerr<<"matching preparation clipped at "<<sec()<<"; using unguided neighborhoods\n";}
    catch(exception&e){if(cfg.verbose)cerr<<"pair unavailable: "<<e.what()<<'\n';}
    prepare_deadline=1e100;
    if(cfg.patches&&freeRun&&guide.have){
       const double end=min(sec()+.18,cfg.deadline-.04);
       for(int j=0;j<cfg.patches&&sec()<end;j++){
          pcwins+=patchAssignment(best,j,end);
       }
    }
    if(!anchored&&guide.have){
       double cap=min(cfg.deadline*.32,sec()+.15);
       for(int it=0;it<30&&sec()<cap;it++){
         auto a=construct((it&1)?3:5,it,(it/2)%2,4.*rand01());
         if(!a.empty())accept(best,move(a));
       }
    }
    for(int it=0;it<cfg.trials&&!timeup()&&!best.path.empty();it++){
      const Result base=best;
      Neighborhood nb;
      int width=1;
      if(cfg.blocks&&it%5<cfg.blocks)width=2+(it/5)%5;
      Seq ranks=width>1?chooseBlocks(base,it,width):choose(base,it);
      if(!nb.set(base,move(ranks),width))continue;
      static const double mult[]={1.,1.,1.,3.,1.5,.65,5.,1.,.25,12.};
      double w=mult[it%10],sl=it%9==7?.08:it%9==8?-.08:0.;
      if(nb.run(best,base,w,sl)){++wins;bwins+=width>1;}
      bstages+=width>1;
      labels+=nb.attempts;++stages;
    }
  }
  if(best.path.empty()){
     cerr<<"NO_FEASIBLE_WITNESS_FOUND\n";
     return 3;
  }
  if(eval(best.path).bill>capB)throw logic_error("internal witness failed validation");
  for(int t=0;t<n;t++)cout<<best.path[t]+1<<(t+1==n?'\n':' ');
  if(cfg.verbose)cerr<<setprecision(14)<<"n="<<n<<" anchored="<<anchored<<" guide="<<cfg.guide<<" initial="<<initial
      <<" score="<<points(best)<<" bill="<<best.sol.bill<<" trials="<<stages<<" wins="<<wins<<" labels="<<labels
      <<" patch_wins="<<pcwins<<" block_trials="<<bstages<<" block_wins="<<bwins<<" exact="<<exact<<" elapsed="<<sec()<<'\n';
  return 0;
}
} // namespace primal
int main(int argc,char** argv){
  try{return primal::solve(argc,argv);}
  catch(const exception&e){cerr<<e.what()<<'\n';return 2;}
}
