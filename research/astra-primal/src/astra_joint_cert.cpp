// AstraJoint. A stand-alone upper-bound calculator, no solution generation.
// Input is the instance, optionally followed by a 1-based permutation
// when the first argument is '-'. Without arguments, no witness is used.
// Build with -std=c++17 -O3. See RESULTS.md for diagnostics and assumptions.
#include <bits/stdc++.h>
#include "exact_score_compare.hpp"
using namespace std;
namespace routing {
using I64 = long long;
using Seq = vector<int>;
constexpr int Max=501;
constexpr I64 INF=1LL<<61;
using Clock=chrono::steady_clock;
inline const auto start=Clock::now();
inline double phaseEnd=1e15;
inline double sec(){return chrono::duration<double>(Clock::now()-start).count();}
inline void checkPhase(){if(sec()>=phaseEnd)throw runtime_error("prefix stage preparation deadline");}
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
     if((i&7)==0)checkPhase();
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
     if((j&127)==0)checkPhase();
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
       if((i&7)==0)checkPhase();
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
       while(step>1.e-8&&sec()<endTime){
          for(int l=0;l<dim;l++)xx[l]=x[l]-step*d[l];
          next=objective(xx,ng);
          if(next<=val-1e-4*step*descent)break;
          step*=.5;
       }
       if(step<=1.e-8||sec()>=endTime)break;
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
   size_t ei=0;
   for(auto&e:graph.edge){
      if((ei++&1023)==0)checkPhase();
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
namespace prefix_primal {
using namespace routing;
struct Dist { VL d; vector<int> p; bool rev; };
struct State {
 const vector<VL>* w; const vector<VL>* wt;
 VL u,v; vector<int> owner,mate,active; L score;
 State(const Match &x,const vector<VL>* trans=nullptr):w(&x.w),wt(trans),u(x.u),v(x.v),owner(x.owner),mate(x.mate),active(x.n),score(x.score){iota(active.begin(),active.end(),0);}
 L rc(int i,int j) const {L z=(*w)[i][j];return z==-inf?inf:-z-u[i]-v[j];}
 Dist run(int root,bool rev,const bitset<Max>& target) const {
   Dist z{VL(mate.size(),inf),vector<int>(mate.size(),-1),rev};z.d[root]=0;
   vector<int> left=active;int needed=target.count();
   while(!left.empty()){
     int qi=0; for(int k=1;k<(int)left.size();++k)if(z.d[left[k]]<z.d[left[qi]])qi=k;
     int x=left[qi]; L d=z.d[x]; if(d==inf)break;
     if(target.test(x)&&!--needed){for(int q:left)if(q!=x)z.d[q]=max(z.d[q],d);break;}
     left[qi]=left.back();left.pop_back();
     if(rev){
        int y=mate[x];
        if(wt){
          const L *row=(*wt)[y].data();L base=d-v[y];
          for(int q:left){L a=row[q];if(a!=-inf){L b=base-a-u[q];if(b<z.d[q])z.d[q]=b,z.p[q]=x;}}
        }else for(int q:left){L a=rc(q,y);if(a!=inf&&d+a<z.d[q])z.d[q]=d+a,z.p[q]=x;}
     }else{
        const L *row=(*w)[x].data();L ux=u[x];
        for(int q:left){int j=mate[q];L a=row[j];if(a!=-inf){L b=d-a-ux-v[j];if(b<z.d[q])z.d[q]=b,z.p[q]=x;}}
     }
   }
   return z;
 }
 L loss(int a,int b,const Dist& d) const {
    L q=rc(a,b),r=d.d[d.rev?owner[b]:a];return q==inf||r==inf?inf:q+r;
 }
 State fixed(int a,int b,const Dist& d) const {
    State s=*this; int h=owner[b];L ell=loss(a,b,d), clip=d.d[d.rev?h:a];assert(ell<inf);
    for(int x:active){L p=min(clip,d.d[x]);if(d.rev)p=-p;s.u[x]-=p;s.v[mate[x]]+=p;}
    if(d.rev){
      for(int x=h;x!=a;){int y=d.p[x];assert(y>=0);s.mate[x]=mate[y];s.owner[mate[y]]=x;x=y;}
    }else{
      for(int y=a;y!=h;){int x=d.p[y];assert(x>=0);s.mate[x]=mate[y];s.owner[mate[y]]=x;y=x;}
    }
    s.mate[a]=s.owner[b]=-1;
    *find(s.active.begin(),s.active.end(),a)=s.active.back();s.active.pop_back();
    s.score-=ell+(*w)[a][b];
    return s;
 }
 void audit() const {
    L v0=0;
    for(int i:active){
       assert(owner[mate[i]]==i&&rc(i,mate[i])==0);
       v0+=(*w)[i][mate[i]];
       for(int x:active)assert(rc(i,mate[x])>=0);
    }
    assert(v0==score);
 }
};
struct Engine {
 const Check& check;
 VL slope,shift;
 L constant;
 vector<VL> debt;
 VL rootdebt;
 L rootbill;
 long long nodes=0, completes=0, budgetCuts=0, graphCuts=0, ubCuts=0, trials=0, maxNodes=0;
 int retry=0, width=0;
 bool exactWalk=false, audit=false, precisionUnresolved=false; double deadline=4.05;
 Seq best,path;
 long double bestlog=-numeric_limits<long double>::infinity();
 L scoreLower=0, cutoff=-inf;
 struct Next{int j;L cost, truew, bound;long double priority;};
 double costBias=.015, dueBias=.001;
 Engine(const Check&ck):check(ck),slope(n),shift(n),debt(n,VL(n)),rootdebt(n){
   if(!opt.x.empty())for(int r=opt.r0;r<opt.dim;r++){
       auto [i,j]=opt.precedence[r-opt.r0];
       L la=llround(opt.x[r]*opt.x[r]*Scale/n);
       slope[i]-=la;slope[j]+=la;shift[i]-=la;
   }
   constant=(T/M)*(c.mu-M)-downward(Z(T/M)*c.mu*c.C,capB);
   rootbill=fixedBill;
   for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
     L x=job[i].tok*job[j].fee,y=job[j].tok*job[i].fee;
     L m=graph.prec[j][i]?x:graph.prec[i][j]?y:min(x,y);
     rootbill+=m;
     debt[i][j]=x-m;debt[j][i]=y-m;
     rootdebt[i]+=debt[i][j];rootdebt[j]+=debt[j][i];
   }
 }
 L aval(const Edge&e,int s) const {
   int o=c.k*(n+1);
   return e.g-c.charge(e.val(s))+check.cost[e.i*c.k+c.bin(s)]+check.cost[o+e.j*c.k+c.bin(s+c.O[e.i])];
 }
 L dval(int i,int t,int s) const {
   int b=i*c.k+c.bin(s);
   return c.credit(i,t)+slope[i]*t+shift[i]-check.cost[b]-check.cost[b+c.k*(n+1)];
 }
 void add(const Seq&p){
   auto s=eval(p);if(s.bill>capB)return;
   ++completes; int x=Q+s.arcs.gain;
   long double merit=x>0?logl((long double)x)-(long double)s.bill/capB-(long double)s.arcs.risk/500000.L:-numeric_limits<long double>::infinity();
   bool replace=best.empty()||merit>bestlog;
   if(exactWalk&&!best.empty()){
      auto ref=eval(best);
      Z K=Z(500000)*capB;
      Z J=Z(s.bill)*500000+Z(capB)*s.arcs.risk;
      Z J0=Z(ref.bill)*500000+Z(capB)*ref.arcs.risk;
      int rel=astra_exact_compare::compare(x,J,Q+ref.arcs.gain,J0,K,[&](){return sec()>=deadline;});
      if(rel==2)precisionUnresolved=true;else replace=rel>0;
   }
   if(replace){
      best=p;bestlog=merit;
      if(x>0){
        scoreLower=exact::exponential(x,Q+100000LL*(n-1),-Z(s.bill)*500000-Z(capB)*s.arcs.risk,Z(capB)*500000).lo;
        if(scoreLower>0){
          long double v=(logl((long double)scoreLower*(Q+100000LL*(n-1))/(100.L*T*c.H))-(long double)(Q-c.H)/c.H)*T-constant;
          cutoff=(L)clamp(v-8,-(long double)inf/2,(long double)inf/2);
          if(enclosure(cutoff)>scoreLower)cutoff=-inf;
        }
      }
   }
 }
 L enclosure(L bound) const {
   return exact::ub(c.H,bound+constant);
 }
 void walk(const State&a,const State&d,const bitset<Max>&seen,const VL& dd,L lb,int i,int cumulative,L used){
    if(sec()>=deadline||(maxNodes&&nodes>=maxNodes))return;
    ++nodes;
    if(audit){a.audit();d.audit();}
    if(lb>capB){++budgetCuts;return;}
    if((int)path.size()==n){add(path);return;}
    if(exactWalk&&used+a.score+d.score<=cutoff){++ubCuts;return;}
    int t=path.size(),s=cumulative-c.O[i];
    vector<Next> candidates;
    vector<int> ready;
    bitset<Max> ta,td;
    for(int j:d.active){
       if(Hi[j]<t){++graphCuts;return;}
       if(t<Lo[j]||(graph.prec[j]&~seen).any())continue;
       L bill=lb+dd[j];if(bill>capB){++budgetCuts;continue;}
       int key=graph.key[i][j];if(key<0||a.rc(i,j)==inf||d.rc(j,t)==inf)continue;
       const Edge &e=graph.edge[key];
       if(s<e.lo||s>e.hi||cumulative<graph.lo[j][t]||cumulative>graph.hi[j][t]){
         ++graphCuts;continue;
       }
       ready.push_back(j);ta.set(a.owner[j]);td.set(j);
    }
    if(ready.empty())return;
    const auto da=a.run(i,true,ta);const auto ds=d.run(d.owner[t],false,td);
    for(int j:ready){
       L bill=lb+dd[j];const Edge &e=graph.edge[graph.key[i][j]];
       L la=a.loss(i,j,da),ld=d.loss(j,t,ds);
       if(la==inf||ld==inf){++graphCuts;continue;}
       L vj=min(aval(e,s),(*a.w)[i][j])+min(dval(j,t,cumulative),(*d.w)[j][t]);
       L b=used+vj+a.score-la-(*a.w)[i][j]+d.score-ld-(*d.w)[j][t];
       if(exactWalk&&b<=cutoff){++ubCuts;continue;}
       long double priority=(long double)b/T-(long double)costBias*dd[j]/capB+(long double)dueBias/(1+Hi[j]-t);
       candidates.push_back({j,bill,vj,b,priority});
    }
    sort(candidates.begin(),candidates.end(),[](const Next&a,const Next&b){return a.priority>b.priority||(a.priority==b.priority&&a.j<b.j);});
    for(int z=0;z<(int)candidates.size()&&(!width||z<width);++z){
       if(sec()>=deadline||(maxNodes&&nodes>=maxNodes))break;
       const auto q=candidates[z];int j=q.j;
       // A cut based on a better incumbent discovered by an earlier sibling.
       if(exactWalk&&q.bound<=cutoff){++ubCuts;continue;}
       VL rest=dd;for(int x:d.active)if(x!=j)rest[x]-=debt[x][j];
       auto mask=seen;mask.set(j);path.push_back(j);
       walk(a.fixed(i,j,da),d.fixed(j,t,ds),mask,rest,q.cost,j,cumulative+c.O[j],used+q.truew);
       path.pop_back();
       if(!exactWalk&&completes>=trials+retry)return;
    }
 }
};
int mainprefix(int argc,char**argv){
    string witness=argc>1?argv[1]:"none";
    double deadline=argc>2?atof(argv[2]):4.05;
    string mode=argc>3?argv[3]:"exactloss";
    int fit=argc>4?atoi(argv[4]):0;
    int take=argc>5?atoi(argv[5]):5;
    int eta=argc>6?atoi(argv[6]):1;
    bool audit=argc>7?atoi(argv[7]):0;
    AstraTextReader reader;if(!reader.load()||!reader.finish())return 2;
    Seq init;
    if(witness!="none"){
       ifstream f(witness);int x; while(f>>x)init.push_back(x-1);
       if(eval(init).bill>capB)return 3;
    }
    auto emit=[](const Seq&p){for(int k=0;k<(int)p.size();++k)cout<<p[k]+1<<(k+1==(int)p.size()?'\n':' ');};
    if(n==1){emit({0});return 0;}
    int h=Q+85000*(n-1);if(!init.empty()){auto s=eval(init);int q=Q+s.arcs.gain;if(q>0)h=q;}
    h=max(h,1);int al=0;for(int i=0;i<n;i++)if(!job[i].tok)al=1;
    try{
      phaseEnd=deadline-.012;
      c.build(al,0,M*clamp(eta,1,10),h,n<100?min(n,14):20);
      graph.build();
      auto root=make_unique<Check>();root->verify({},-inf,false);
      if(fit>0&&sec()<deadline*.46){
         opt.build(6,root->arcs);
         opt.lbfgs(fit,.008,deadline*.38);
         opt.lbfgs(fit,.001,deadline*.43);
         if(sec()<deadline*.63){
            auto current=make_unique<Check>();current->verify(opt.x,-inf,false);root.swap(current);
         }else opt.x.clear();
      }
      auto coeffGuard=[](const Match& m){
         L wmax=0;for(auto& row:m.w)for(L w:row)if(w!=-inf)wmax=max(wmax,llabs(w));
         auto a=minmax_element(m.u.begin(),m.u.begin()+m.n);
         auto b=minmax_element(m.v.begin(),m.v.begin()+m.n);
         if(Z(8)*m.n*wmax+(*a.second-*a.first)+(*b.second-*b.first)>=inf/2)
            throw overflow_error("inherited assignment span");
      };
      coeffGuard(root->arcs);coeffGuard(root->slot);
      Engine eng(*root);eng.deadline=deadline;eng.audit=audit;eng.exactWalk=mode=="bnb";eng.maxNodes=mode=="bnb"?0:max(256,15*n);eng.retry=max(1,take);
      if(!init.empty())eng.add(init);
      eng.trials=eng.completes;
      if(mode=="greedy"){eng.costBias=0;eng.dueBias=0;eng.width=1;}
      if(mode=="bnb"){eng.costBias=0;eng.dueBias=0;}
      vector<VL> trans(n+1,VL(n+1));
      for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)trans[j][i]=root->arcs.w[i][j];
      eng.walk(State(root->arcs,&trans),State(root->slot),{},eng.rootdebt,eng.rootbill,n,0,0);
      cerr<<"root_ub="<<exact::show(eng.enclosure(root->top))<<" nodes="<<eng.nodes<<" complete="<<eng.completes-eng.trials<<" budget_cuts="<<eng.budgetCuts<<" graph_cuts="<<eng.graphCuts<<" ub_cuts="<<eng.ubCuts<<" closed="<<(eng.exactWalk&&!eng.precisionUnresolved&&sec()<deadline)<<" precision_unresolved="<<eng.precisionUnresolved<<" seconds="<<sec()<<'\n';
      if(!eng.best.empty()){emit(eng.best);return 0;}
    }catch(const exception&e){cerr<<"prefix fallback: "<<e.what()<<'\n';}
    if(!init.empty()){emit(init);return 0;}
    return 4;
}
}
int main(int argc,char**argv){return prefix_primal::mainprefix(argc,argv);}
