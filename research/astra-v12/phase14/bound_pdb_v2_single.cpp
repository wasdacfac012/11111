// Additive rank-preserving chain-pattern databases and implicit primal search.
// Independent development, no table answers. Run: bound_pdb seconds [warm_file|-] [audit|search]
#define main astra_joint_old_main
// BEGIN original parser/evaluator and unused historical bound code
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

// END original parser/evaluator and unused historical bound code
#undef main
using namespace routing;
namespace pdb {
using I=long long;
using Z=__int128_t;
constexpr int K=16;
constexpr I SCALE=5000000, NONE=-2147483648LL, CLAMP=-1000000000LL, INF64=(1LL<<60), BAD=-INF64;
using Qs=array<int,K>;
int k, groupMode=0, mu=1000;
vector<Seq> ch;
int len[K], cha[Max], ra[Max], req[Max][K], W[Max][Max];
vector<I> op[K], inside[K];
int lcnt[K][Max+1], hcnt[K][Max+1];
bool split=true,useMerge=true; bool radixOK=true; uint64_t stride[K];
int deadline_ms=3500;
double endt=3.60;
long long anchor=1;
Seq best;
Sol bestSol;
long double bestV=-1;
I floorFee(I c) {return (I)((Z)SCALE*mu*c/((Z)capB*1000));}
I upGain(I g) {return (I)(((Z)SCALE*g+anchor-1)/anchor);}
I scoreWeight(int a,int b){return upGain(arc[a][b].gain)-(SCALE/500000)*arc[a][b].risk;}
long double value(const Sol&s) {return (Q+(long double)s.arcs.gain)*expl(-(long double)s.bill/capB-(long double)s.arcs.risk/500000);}
void offer(const Seq&p) {
 auto s=eval(p);if(s.bill>capB)return;
 auto v=value(s);
 if(v>bestV){best=p;bestV=v;bestSol=s;}
}
void cover(){
 int match[Max];fill_n(match,n,-1);
 for(int i=0;i<n;i++){
   bitset<Max> seen;
   auto aug=[&](auto&& f,int u)->bool{
      for(size_t j=succs[u]._Find_first();j<(size_t)n;j=succs[u]._Find_next(j))if(!seen[j]){
        seen.set(j);if(match[j]<0||f(f,match[j])){match[j]=u;return true;}}
      return false;};
   aug(aug,i);
 }
 int next[Max];fill_n(next,n,-1);
 for(int j=0;j<n;j++)if(match[j]>=0)next[match[j]]=j;
 for(int j=0;j<n;j++)if(match[j]<0){Seq p;for(int u=j;u>=0;u=next[u])p.push_back(u);ch.push_back(move(p));}
 k=ch.size();if(k>K)return; uint64_t product=1;
 for(int a=0;a<k;a++){len[a]=ch[a].size();stride[a]=product;if(product>UINT64_MAX/(len[a]+1)/(k+1))radixOK=false;else product*=len[a]+1;for(int z=0;z<len[a];z++){int j=ch[a][z];cha[j]=a;ra[j]=z;}}
 for(int j=0;j<n;j++)for(size_t v=preds[j]._Find_first();v<(size_t)n;v=preds[j]._Find_next(v))req[j][cha[v]]=max(req[j][cha[v]],ra[v]+1);
 // Forced order by disjoint windows, including common boundary since ranks distinct.
 for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i!=j&&Hi[i]<=Lo[j])req[j][cha[i]]=max(req[j][cha[i]],ra[i]+1);
 for(int a=0;a<k;a++){
   op[a].assign(len[a]+1,0);inside[a]=op[a];
   for(int i=0;i<len[a];i++)op[a][i+1]=op[a][i]+job[ch[a][i]].tok;
   for(int i=len[a]-1;i>=0;i--)inside[a][i]=inside[a][i+1]+op[a][i]*job[ch[a][i]].fee;
   for(int t=0;t<=n;t++){
      for(int j:ch[a]){lcnt[a][t]+=(Hi[j]<t);hcnt[a][t]+=(Lo[j]<t);}
   }
 }
}
struct Cross{
 int a,b;vector<I>d;
 Cross(int aa,int bb):a(aa),b(bb),d((len[a]+1)*(len[b]+1),INF64) {
  auto ix=[&](int i,int j){return i*(len[b]+1)+j;};
  d[ix(len[a],len[b])]=0;
  for(int x=len[a];x>=0;x--)for(int y=len[b];y>=0;y--){
   I v=d[ix(x,y)];
   if(x<len[a]&&y>=req[ch[a][x]][b]&&d[ix(x+1,y)]<INF64)v=min(v,op[b][y]*job[ch[a][x]].fee+d[ix(x+1,y)]);
   if(y<len[b]&&x>=req[ch[b][y]][a]&&d[ix(x,y+1)]<INF64)v=min(v,op[a][x]*job[ch[b][y]].fee+d[ix(x,y+1)]);
   d[ix(x,y)]=v;
  }
 }
 I get(const Qs&q) const{return d[q[a]*(len[b]+1)+q[b]];}
};
vector<Cross> cross;
I costlb(const Qs&q){
 I v=0;for(int a=0;a<k;a++)v+=inside[a][q[a]];
 for(const auto&e:cross){I x=e.get(q);if(x>=INF64)return INF64;v+=x;}return v;
}
bool lexWin(int a,int b){return !preds[a][b]&&!(succs[a]&preds[b]).any();}
struct Pattern{
 int a,b,m,L1,L2,types, ext;
 vector<int> resmin,resmax;
 vector<int> w,wo;
 struct Row {int lo=1,hi=0;size_t off=0;};
 vector<Row> rows;vector<int32_t> V;
 long long cells=0;bool built=false;
 Pattern(int a_,int b_):a(a_),b(b_),m(n-len[a]-(b>=0?len[b]:0)),L1(len[a]),L2(b>=0?len[b]:0),types(b>=0?3:2),ext(types-1){
   resmin.assign(n+1,0);resmax=resmin;
   for(int z=0;z<k;z++)if(z!=a&&z!=b)for(int t=0;t<=n;t++){resmin[t]+=lcnt[z][t];resmax[t]+=hcnt[z][t];}
   rows.resize((L1+1)*(L2+1));size_t off=0;
   for(int x=0;x<=L1;x++)for(int y=0;y<=L2;y++){
     int u=x+y, l=0,h=m;
     if(x)l=max(l,Lo[ch[a][x-1]]+1-u);
     if(x<L1)h=min(h,Hi[ch[a][x]]-u);
     if(b>=0){
       if(y)l=max(l,Lo[ch[b][y-1]]+1-u);
       if(y<L2)h=min(h,Hi[ch[b][y]]-u);
       if(x&&y<req[ch[a][x-1]][b])continue;
       if(y&&x<req[ch[b][y-1]][a])continue;
     }
     while(l<=h&&(resmin[u+l]>l||resmax[u+l]<l))++l;
     while(l<=h&&(resmin[u+h]>h||resmax[u+h]<h))--h;
     if(l<=h){rows[idx(x,y)]={l,h,off};off+=(h-l+1)*types;}
   }
   cells=off;
 }
 int idx(int x,int y)const{return x*(L2+1)+y;}
 I get(int x,int y,int z,int l)const{
   auto&r=rows[idx(x,y)];if(z<r.lo||z>r.hi)return NONE;
   return V[r.off+(z-r.lo)*types+l];
 }
 I get(const Qs&q,int t,int last)const{
   int x=q[a],y=(b>=0?q[b]:0),l=(last==a?0:(b>=0&&last==b?1:ext));
   return get(x,y,t-x-y,l);
 }
 bool samegroup(int a_,int b_) const{return (a_==a&&b_==b)||(a_==b&&b_==a);}
 bool build(double deadline){
   // Arc from anonymous predecessor is the best compatible outside arc at the exact rank.
   w.assign((L1+L2)*(n+1),(int)NONE);wo=w;
   auto half=[](int q){return q>=0?(q+1)/2:q/2;};
   for(int v=0;v<L1+L2;v++){
      int j=v<L1?ch[a][v]:ch[b][v-L1];
      auto *f=w.data()+v*(n+1);
      f[0]=0;
      for(int i=0;i<n;i++)if(cha[i]!=a&&cha[i]!=b&&lexWin(i,j)){
        int vv=split?half(W[i][j]):W[i][j];for(int t=max(Lo[i]+1,Lo[j]);t<=min(Hi[i]+1,Hi[j]);t++)f[t]=max(f[t],vv);
      }
      if(split){
       auto *fout=wo.data()+v*(n+1);
       for(int i=0;i<n;i++)if(cha[i]!=a&&cha[i]!=b&&lexWin(j,i)){
        int vv=half(W[j][i]);for(int t=max(Lo[j]+1,Lo[i]);t<=min(Hi[j]+1,Hi[i]);t++)fout[t]=max(fout[t],vv);
       }
      }
   }
   V.assign(cells,(int32_t)NONE);
   long long visited=0;
   for(int x=L1;x>=0;x--)for(int y=L2;y>=0;y--){
     auto&r=rows[idx(x,y)];if(r.lo>r.hi)continue;
     int j=x<L1?ch[a][x]:-1, h=(b>=0&&y<L2)?ch[b][y]:-1;
     if(j>=0&&b>=0&&y<req[j][b])j=-1;
     if(h>=0&&x<req[h][a])h=-1;
     I o=op[a][x]+(b>=0?op[b][y]:0);
     I c1=j>=0?floorFee(o*job[j].fee):0,c2=h>=0?floorFee(o*job[h].fee):0;
     int prev1=x?ch[a][x-1]:-1, prev2=(b>=0&&y)?ch[b][y-1]:-1;
     auto *cur=V.data()+r.off;
     for(int z=r.hi;z>=r.lo;--z){
       if((++visited&32767)==0&&sec()>deadline)return false;
       int t=x+y+z;
       if(z<resmin[t]||z>resmax[t])continue;
       auto* f=cur+(z-r.lo)*types;
       if(t==n){for(int l=0;l<types;l++)f[l]=0;continue;}
       I vd=z<m?get(x,y,z+1,ext):NONE;
       I v1=j>=0&&Lo[j]<=t&&t<=Hi[j]?get(x+1,y,z,0):NONE;
       I v2=h>=0&&Lo[h]<=t&&t<=Hi[h]?get(x,y+1,z,1):NONE;
       auto mx=[&](I p,int r1,int r2){I v=p;if(v1!=NONE&&r1!=NONE)v=max(v,max(CLAMP,v1+r1-c1));if(v2!=NONE&&r2!=NONE)v=max(v,max(CLAMP,v2+r2-c2));return v==NONE?(int32_t)NONE:(int32_t)max(CLAMP,v);};
       I vd1=vd,vd2=vd;
       if(split&&vd!=NONE){
          if(prev1>=0){I u=wo[(x-1)*(n+1)+t];vd1=u==NONE?NONE:max(CLAMP,vd+u);}
          if(prev2>=0){I u=wo[(L1+y-1)*(n+1)+t];vd2=u==NONE?NONE:max(CLAMP,vd+u);}
       }
       if(prev1>=0&&Lo[prev1]<=t-1&&t-1<=Hi[prev1])f[0]=mx(vd1,j>=0?W[prev1][j]:(int)NONE,h>=0?W[prev1][h]:(int)NONE);
       if(prev2>=0&&Lo[prev2]<=t-1&&t-1<=Hi[prev2])f[1]=mx(vd2,j>=0?W[prev2][j]:(int)NONE,h>=0?W[prev2][h]:(int)NONE);
       if(z||t==0)f[ext]=mx(vd,j>=0?w[x*(n+1)+t]:(int)NONE,h>=0?w[(L1+y)*(n+1)+t]:(int)NONE);
     }
   }
   built=true;return true;
 }
};
vector<unique_ptr<Pattern>> patterns;
vector<int> single, pairId[K];
vector<vector<int>> partitions; // pattern ids
size_t cells=0;
I H(const Qs&q,int t,int last){
 I ans=INF64;
 for(const auto&p:partitions){
   I v=0;bool feasible=1;
   for(int id:p){I u=patterns[id]->get(q,t,last);if(u==NONE){feasible=0;break;}v+=u;}
   if(!feasible)return BAD;
   for(auto &e:cross){
     bool matched=false;for(int id:p)if(patterns[id]->samegroup(e.a,e.b)){matched=true;break;}
     if(!matched){I c=e.get(q);if(c>=INF64)return BAD;v-=floorFee(c);}
   }
   ans=min(ans,v);
 }
 return ans;
}
bool prep(double deadline,int mode){
 patterns.clear();partitions.clear();cells=0;
 for(int a=0;a<k;a++){
   auto p=make_unique<Pattern>(a,-1);
   if(cells+p->cells>45000000||!p->build(deadline))return false;
   cells+=p->cells;patterns.push_back(move(p));
 }
 vector<int> singles(k);iota(singles.begin(),singles.end(),0);partitions.push_back(singles);
 if(mode==0)return true;
 vector<pair<long long,pair<int,int>>> order;
 // Favor pair patterns of largest attainable overlap in rank; actual size used as second factor.
 for(int a=0;a<k;a++)for(int b=a+1;b<k;b++){
   long long w=0;for(int t=0;t<n;t++)w+=min(hcnt[a][t+1]-lcnt[a][t],hcnt[b][t+1]-lcnt[b][t]);
   order.push_back({w,{a,b}});
 }
 sort(order.rbegin(),order.rend());
 vector<vector<int>> pi(k,vector<int>(k,-1));
 for(auto [_,ab]:order){
   auto [a,b]=ab;
   if(sec()>deadline-.03)break;
   auto p=make_unique<Pattern>(a,b);
   if(cells+p->cells>45000000)continue;
   if(!p->build(deadline))break;
   int id=patterns.size();cells+=p->cells;patterns.push_back(move(p));pi[a][b]=pi[b][a]=id;
   vector<int> co;for(int z=0;z<k;z++)if(z!=a&&z!=b)co.push_back(z);co.push_back(id);partitions.push_back(move(co));
   for(int a1=0;a1<k;a1++)if(a1!=a&&a1!=b)for(int b1=a1+1;b1<k;b1++)if(b1!=a&&b1!=b&&pi[a1][b1]>=0){vector<int>pp;for(int z=0;z<k;z++)if(z!=a&&z!=b&&z!=a1&&z!=b1)pp.push_back(z);pp.push_back(id);pp.push_back(pi[a1][b1]);partitions.push_back(move(pp));}
   // Four-pattern combinatorics can overwhelm query. Limit fully built pair DB count.
   if(patterns.size()>=size_t(k+3)||mode==1)break;
 }
 return true;
}
struct State{Qs q{};uint64_t id=0;int t=0,last=-1;I o=0,c=0,g=0,r=0;};
bool advance(const State&s,int a,State&v){
 if(s.q[a]>=len[a])return false;int j=ch[a][s.q[a]];
 if(s.t<Lo[j]||s.t>Hi[j])return false;
 for(int b=0;b<k;b++)if(s.q[b]<req[j][b])return false;
 v=s;v.t++;v.q[a]++;if(radixOK)v.id+=stride[a];v.c+=v.o*job[j].fee;v.o+=job[j].tok;
 for(int b=0;b<k;b++)if(v.q[b]<lcnt[b][v.t])return false;
 int i=s.last<0?n:ch[s.last][s.q[s.last]-1];v.g+=arc[i][j].gain;v.r+=arc[i][j].risk;v.last=a;
 return true;
}
long long expansions=0,completed=0,pruneBudget=0,pruneD=0;
I priority(const State&s){
 I cmin=costlb(s.q);if(cmin>=INF64||cmin+s.c+fixedBill>capB){pruneBudget++;return BAD;}
 I h=H(s.q,s.t,s.last);
 if(h==BAD){pruneD++;return BAD;}
 I v=upGain(s.g)-(SCALE/500000)*s.r-floorFee(s.c)+h;
 return v;
}
}
namespace pdb {
void cheapGreedy(){
 for(int scheme=0;scheme<3&&sec()<endt-.05;scheme++){
  State s;Seq p;
  while(s.t<n){
    int sel=-1;State nx;long double bst=-1e100;
    for(int a=0;a<k;a++){State v;if(!advance(s,a,v))continue;I c=costlb(v.q);if(c>=INF64||fixedBill+v.c+c>capB)continue;
      long double z=-(long double)(v.c+c)/capB;
      if(scheme==1)z+=.005L*(v.g-s.g)/max<I>(1,anchor)-.005L*(v.r-s.r)/500000;
      if(scheme==2)z=-16.L*(v.c+c)/capB+((long double)v.g-s.g)/anchor-(v.r-s.r)/500000.L;
      if(sel<0||z>bst){sel=a;nx=v;bst=z;}
    }
    if(sel<0)break;
    s=nx;p.push_back(ch[sel][s.q[sel]-1]);
  }
  offer(p);
 }
}
struct Node{State s;int par=-1,task=-1;I pri=BAD;int same=-1;bool active=true;};
long long arena_peak=0,rollouts=0,mergeReject=0,mergeDominated=0,mergedStates=0;
bool scalar_ge(const State&a,const State&b){
 Z z=(Z)(a.g-b.g)*500000*1000*capB-(Z)(a.r-b.r)*anchor*1000*capB-(Z)(a.c-b.c)*mu*anchor*500000;
 return z>=0;
}
void search(double deadline){
 // Conservative budget for vectors, hash nodes, queue. Still measure actual RSS externally.
 size_t est=220ULL*1024*1024;est=est>cells*4?est-cells*4:0;
 size_t maxNodes=max<size_t>(10000,min<size_t>(1200000,est/(sizeof(Node)+64)));
 vector<Node> arena;arena.reserve(maxNodes);
 priority_queue<pair<I,int>> pq;
 unordered_map<uint64_t,int> trans;
 if(useMerge&&radixOK){trans.max_load_factor(.85);trans.reserve(maxNodes/2);}
 auto put=[&](const State&s,int par,int j,I p){
   int ni=arena.size(),head=-1;uint64_t key=s.id*(k+1)+(s.last+1);
   if(useMerge&&radixOK){
      auto it=trans.find(key);
      if(it!=trans.end()){
        head=it->second;
        for(int a=head;a>=0;a=arena[a].same){
          const State&u=arena[a].s;
          if(u.c<=s.c&&scalar_ge(u,s)){++mergeReject;return -1;}
        }
        // Every removed label has a representative with no more bill and >= exact scalar score.
        int cur=head, prev=-1;
        while(cur>=0){int next=arena[cur].same;
          if(s.c<=arena[cur].s.c&&scalar_ge(s,arena[cur].s)){
             ++mergeDominated;arena[cur].active=false;
             if(prev<0)head=next;else arena[prev].same=next;
          }else prev=cur;
          cur=next;
        }
        it->second=ni;
      }else trans.emplace(key,ni);
   }
   arena.push_back({s,par,j,p,head,true});return ni;
 };
 State root;I v=priority(root);if(v==BAD)return;
 int rr=put(root,-1,-1,v);pq.push({v,rr});
 while(!pq.empty()&&sec()<deadline&&arena.size()+n*k<maxNodes){
   auto [pr,ix]=pq.top();pq.pop();
   if(!arena[ix].active)continue;
   ++rollouts;
   State s=arena[ix].s;
   while(s.t<n&&sec()<deadline&&arena.size()+k<maxNodes){
     ++expansions;
     int bx=-1;I bv=BAD;
     vector<pair<I,int>> children;
     for(int a=0;a<k;a++){
       State c;if(!advance(s,a,c))continue;
       I pv=priority(c);if(pv==BAD)continue;
       int ni=put(c,ix,ch[a][c.q[a]-1],pv);if(ni<0)continue;
       if(bx<0||pv>bv){bx=ni;bv=pv;}
       children.push_back({pv,ni});
     }
     if(bx<0)break;
     for(auto p:children)if(p.second!=bx)pq.push(p);
     ix=bx;s=arena[ix].s;
   }
   if(s.t==n){
     ++completed;Seq p;for(int i=ix;arena[i].par>=0;i=arena[i].par)p.push_back(arena[i].task);
     reverse(p.begin(),p.end());offer(p);
   }
 }
 arena_peak=max<long long>(arena_peak,arena.size());mergedStates=trans.size();
}
long long auditRoutes=0,auditPrefixes=0;
bool auditOK=true;
void audit(){
 // Enumerate all structural feasible permutations, not merely budget feasible.
 // Test conditional PDB and pair-bill inequalities at every original prefix.
 if(n>10){cerr<<"audit n too large\n";return;}
 Seq p;vector<State> st{State{}};
 function<void(const State&)> dfs=[&](const State&s){
   if(s.t==n){
     auditRoutes++;offer(p);
     for(const State&v:st){
       auditPrefixes++;I cost=s.c-v.c,g=s.g-v.g,r=s.r-v.r;
       I cm=costlb(v.q),h=H(v.q,v.t,v.last);
       if(cm>cost||h==BAD){auditOK=false;cerr<<"FAIL cost/dead t="<<v.t<<'\n';return;}
       // H/SCALE >= G_s/anchor - R_s/500000 - mu*cost_s/(1000B).
       Z den=(Z)anchor*500000*1000*capB;
       Z num=(Z)g*500000*1000*capB-(Z)r*anchor*1000*capB-(Z)mu*cost*anchor*500000;
       if((Z)h*den<num*SCALE){auditOK=false;cerr<<"FAIL scalar t="<<v.t<<" h="<<h<<'\n';return;}
       // Compare *every* stored pattern partition separately too.
       for(const auto& pp:partitions){
          I u=0;for(int id:pp){I z=patterns[id]->get(v.q,v.t,v.last);if(z==NONE){auditOK=false;return;}u+=z;}
          for(auto&e:cross){bool matched=false;for(int id:pp)if(patterns[id]->samegroup(e.a,e.b))matched=true;if(!matched)u-=floorFee(e.get(v.q));}
          if((Z)u*den<num*SCALE){auditOK=false;cerr<<"FAIL partition t="<<v.t<<'\n';return;}
       }
     }
     return;
   }
   for(int a=0;a<k;a++){State v;if(advance(s,a,v)){p.push_back(ch[a][v.q[a]-1]);st.push_back(v);dfs(v);st.pop_back();p.pop_back();}}
 };
 State root;dfs(root);
}
}
int main(int argc,char**argv){
 using namespace pdb;
 if(argc>1)endt=stod(argv[1]);int mode=argc>3?stoi(argv[3]):2;
 string warm=argc>2?argv[2]:"-";string action=argc>4?argv[4]:"search";
 AstraTextReader in;if(!in.load()||!in.finish())return 2;
 if(warm!="-"){ifstream f(warm);Seq p;int j;while(f>>j)p.push_back(j-1);offer(p);}
 cover();
 if(k>K){if(best.empty())return 3;for(int j:best)cout<<j+1<<' ';cout<<'\n';cerr<<"{\"unsupported\":true,\"k\":"<<k<<"}\n";return 0;}
 for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)cross.emplace_back(a,b);
 anchor=max<I>(1,Q+40000LL*(n-1));
 cheapGreedy();
 if(bestV>=0)anchor=max<I>(1,Q+bestSol.arcs.gain);
 // Anchor floor protects the fixed-point pattern value representation. This is only a
 // chosen scalarization; any positive anchor gives a valid nonlinear tangent bound.
 anchor=max<I>(anchor,Q+40000LL*(n-1));anchor=max<I>(1,anchor);
 long double initial=bestV;
 int argmu=argc>5?stoi(argv[5]):1000;mu=argmu;split=argc<=6||stoi(argv[6])!=0;useMerge=argc<=7||stoi(argv[7])!=0;
 if(mu<0||mu>512000)return 2;
 for(int i=0;i<=n;i++)for(int j=0;j<n;j++)W[i][j]=scoreWeight(i,j);
 double pstart=sec();
 bool ok=prep(action=="audit"?endt-.01:min(endt-.05,pstart+(endt-pstart)*.48),mode);
 double psec=sec()-pstart;
 I hu=ok?H(Qs{},0,-1):BAD;
 if(action=="audit"){if(!ok)return 4;audit();}
 else if(ok)search(endt-.025);
 // True normalized score UB from chosen tangent (not a proof of primal optimum).
 long double ub=0;if(hu!=BAD&&Q+100000LL*(n-1)>0){
   I cl=costlb(Qs{});
   long double correction=mu>=1000?(mu/1000.L-1)*(capB-fixedBill)/capB:(mu/1000.L-1)*(long double)cl/capB;
   ub=100.L*anchor/max<I>(1,Q+100000LL*(n-1))*expl((long double)Q/anchor-1+(long double)hu/SCALE-(long double)fixedBill/capB+correction);
 }
 if(!best.empty()){for(int i=0;i<n;i++)cout<<best[i]+1<<(i+1==n?'\n':' ');}
 cerr<<setprecision(15)<<"{\"n\":"<<n<<",\"k\":"<<k<<",\"mu\":"<<mu<<",\"anchor\":"<<anchor<<",\"mode\":"<<mode<<",\"patterns\":"<<patterns.size()<<",\"partitions\":"<<partitions.size()<<",\"cells\":"<<cells<<",\"prepare_ok\":"<<(ok?"true":"false")<<",\"prepare_sec\":"<<psec<<",\"root_scalar_ub\":"<<hu<<",\"root_score_ub_approx\":"<<ub<<",\"initial_raw\":"<<initial<<",\"best_raw\":"<<bestV<<",\"expansion\":"<<expansions<<",\"rollouts\":"<<rollouts<<",\"completed\":"<<completed<<",\"arena_peak\":"<<arena_peak<<",\"split\":"<<split<<",\"useMerge\":"<<useMerge<<",\"merge_reject\":"<<mergeReject<<",\"merge_dominated\":"<<mergeDominated<<",\"merge_states\":"<<mergedStates<<",\"budget_reject\":"<<pruneBudget<<",\"projection_reject\":"<<pruneD<<",\"audit_ok\":"<<(auditOK?"true":"false")<<",\"audit_routes\":"<<auditRoutes<<",\"audit_prefixes\":"<<auditPrefixes<<",\"time\":"<<sec()<<"}\n";
 if(!auditOK)return 5;
 return best.empty()?3:0;
}
