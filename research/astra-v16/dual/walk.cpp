// Smith clock, nonbacktracking walk relaxation. Reader, Cost primitives
// and exact::exponential from the user's AstraJoint.cpp.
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
struct Walk{
 int K,step,H;
 int jump[Max],num[Max];
 vector<int> cand[Max];
 vector<L> pen;
 vector<double> pr,cd;
 L earn[Max][Max];
 double ew[Max][Max];
 vector<double> A,dt,BW,W;
 int id(int t,int i){return t*n+i;}
 void init(int unit,int width,int h){
   H=h;step=unit;K=c.tot/unit;
   if(*min_element(c.O,c.O+n)<step||K*n>4000000)throw logic_error("grid");
   pen.resize(n*(K+1));cd.resize(n*(K+1));
   for(int i=0;i<n;++i){
      jump[i]=c.O[i]/unit;num[i]=(c.O[i]%unit!=0);
      cand[i].clear();
      for(int j=0;j<n;++j)if(i!=j){
          earn[i][j]=c.arcBenefit(i,j);
          ew[i][j]=earn[i][j]/Scale;
          cand[i].push_back(j);
      }
      sort(cand[i].begin(),cand[i].end(),[&](int a,int b){return earn[i][a]>earn[i][b];});
      if((int)cand[i].size()>width)cand[i].resize(width);
      for(int t=0;t<=K;++t){
        int lo=t*step,hi=min(lo+step-1,c.tot-c.O[i]);
        if(lo>hi){pen[id(t,i)]=inf;cd[id(t,i)]=1e12;continue;}
        int x=clamp(c.anchor[i],lo,hi);
        L f=c.A[i]+2LL*c.P[i]*x+c.Z0(x,0)-c.Z0(x+c.O[i],1);
        pen[id(t,i)]=downward(Z(T)*f,2*capB);
        cd[id(t,i)]=pen[id(t,i)]/Scale;
      }
   }
 }
 struct State{L v[2];int j;};
 L verify(const VL&price,bool no2=true){
   int ring=3+*max_element(jump,jump+n);
   vector<State> st(n*ring);
   for(int t=K;t>=0;--t){
     auto cur=st.data()+n*(t%ring);
     for(int i=0;i<n;++i){
       auto& r=cur[i];r={{-inf,-inf},-1};
       if(pen[id(t,i)]>=inf)continue;
       int l=t+jump[i],u=l+num[i];
       auto first=st.data()+n*(l%ring),second=st.data()+n*(u%ring);
       if(l<=K&&u>=K)r.v[0]=0;
       if(l<K)for(int j=0;j<n;++j)if(i!=j){
          L a=first[j].v[no2&&first[j].j==i];
          if(u<K&&u!=l)a=max(a,second[j].v[no2&&second[j].j==i]);
          if(a==-inf)continue;
          a+=earn[i][j];
          if(a>r.v[0])r.v[1]=r.v[0],r.v[0]=a,r.j=j;
          else if(a>r.v[1])r.v[1]=a;
       }
       for(L&x:r.v)if(x!=-inf)x-=pen[id(t,i)]+price[i];
     }
   }
   L top=-inf;
   for(int i=0;i<n;++i)top=max(top,st[i].v[0]);
   return top+accumulate(price.begin(),price.end(),0LL)-downward(Z(T)*c.C,capB);
 }
 static inline double ex(double v){return v<=-27?0:exp(v);}
 vector<L> rank;
 int width=0;
 int idx[Max][Max];
 vector<double> suf,adj;
 struct P{double mask,flow;};
 vector<P> grid;
 void select(int k,string file){
   width=k;
   ifstream f(file);
   for(int i=0;i<n;++i){
     L tmp[Max];
     cand[i].clear();
     for(int j=0;j<n;++j){if(!(f>>tmp[j]))throw runtime_error("rank file");if(i!=j)cand[i].push_back(j);}
     sort(cand[i].begin(),cand[i].end(),[&](int a,int b){return tmp[a]<tmp[b];});
     cand[i].resize(k);fill_n(idx[i],n,-1);
     for(int x=0;x<k;++x)idx[i][cand[i][x]]=x;
   }
 }
 double smooth(VD&x,VD&g,double temp){
   double it=1./temp;
   const int sz=n*(K+1);
   if((long long)sz*width>8000000)throw logic_error("memory");
   A.assign(sz,-1e11);BW.assign(sz,0);
   grid.resize(sz*width);
   double val[Max],aux[Max];
   for(int t=K;t>=0;--t)for(int i=0;i<n;++i){
      int l=t+jump[i],u=l+num[i],p=id(t,i);
      if(l>K||cd[p]>1e10)continue;
      double hi=u>=K?0:-1e11;int first=-1;
      for(int a=0;a<width;++a){
         const int j=cand[i][a],q=idx[j][i],z=id(l,j);
         double v=A[z]+(q<0?0:grid[z*width+q].mask);
         double w=(u!=l&&u<K)?A[z+n]+(q<0?0:grid[(z+n)*width+q].mask):-1e11;
         if(l==K)v=-1e11;
         val[a]=v+ew[i][j];aux[a]=w+ew[i][j];
         double y=max(val[a],aux[a]);
         if(y>hi){hi=y;first=a;}
      }
      if(hi<-1e9)continue;
      double tiny=(u>=K)?ex(-hi*it):0;
      P*e=grid.data()+p*width;
      for(int a=0;a<width;++a){
        double y=ex((val[a]-hi)*it)+ex((aux[a]-hi)*it);
        e[a]={y,0};if(a!=first)tiny+=y;
      }
      double tot=tiny+(first<0?0:e[first].mask);
      double value=hi+temp*log(tot); A[p]=value-x[i]-cd[p];
      for(int a=0;a<width;++a){
          if(e[a].mask==0)continue;
          double outside=a==first?tiny:tot-e[a].mask;
          if(outside>0)e[a].mask=temp*log(outside/tot);
          else{
             double mx=u>=K?0:-1e11;
             for(int b=0;b<width;++b)if(b!=a)mx=max({mx,val[b],aux[b]});
             double sum=u>=K?ex(-mx*it):0;
             for(int b=0;b<width;++b)if(b!=a)sum+=ex((val[b]-mx)*it)+ex((aux[b]-mx)*it);
             e[a].mask=mx-value+temp*log(sum);
          }
      }
   }
   double ma=*max_element(A.begin(),A.begin()+n),sum=0;
   if(ma<-1e9)throw logic_error("training domain");
   for(int i=0;i<n;++i)sum+=BW[i]=ex((A[i]-ma)*it);
   for(int i=0;i<n;++i)BW[i]/=sum;
   g.assign(n,1.);
   for(int t=0;t<K;++t)for(int i=0;i<n;++i){
      int p=id(t,i),l=t+jump[i],u=l+num[i];
      double y=BW[p];if(y<1e-15)continue;
      g[i]-=y;
      if(l>=K)continue;
      P*e=grid.data()+p*width;
      double adjust=A[p]+x[i]+cd[p];
      int star=-1;double lost=0,bonus=0;
      for(int a=0;a<width;++a){
         if(e[a].mask<-.69*temp){
           if(star<0||e[a].mask<e[star].mask)star=a;
         }
      }
      for(int a=0;a<width;++a)if(e[a].flow){
          if(a==star)lost=e[a].flow;
          else bonus+=e[a].flow*expm1(-e[a].mask*it);
      }
      double r0=max(0.,y-lost+bonus);
      for(int a=0;a<width;++a){
         int j=cand[i][a],q=idx[j][i];
         double z=a==star?r0:r0-(e[a].flow?e[a].flow*exp(-e[a].mask*it):0);
         for(int r=l;r<=u&&r<K;++r){
            int b=id(r,j);
            double d=ew[i][j]+A[b]+(q<0?0:grid[b*width+q].mask)-adjust;
            double val=max(0.,z)*ex(d*it);
            if(a!=star&&lost)val+=lost*ex((d-e[star].mask)*it);
            BW[b]+=val;
            if(q>=0)grid[b*width+q].flow+=val;
         }
      }
   }
   return ma+temp*log(sum)+accumulate(x.begin(),x.end(),0.);
 }
 double dot(const VD&a,const VD&b){return inner_product(a.begin(),a.end(),b.begin(),0.);}
 // BFGS line search based on the supplied AstraJoint.cpp optimizer.
 void fit(VD&x,int count,double temp){
   struct Update{VD s,y;double rho,d;};deque<Update>mem;
   VD g,ng,d,xx(n);double f=smooth(x,g,temp),s0=temp;
   for(int k=0;k<count;++k){
      d=g;
      for(auto it=mem.rbegin();it!=mem.rend();++it){
        it->d=dot(it->s,d)*it->rho;
        for(int i=0;i<n;++i)d[i]-=it->d*it->y[i];
      }
      for(auto&v:d)v*=s0;
      for(auto&it:mem){
         double p=it.d-dot(it.y,d)*it.rho;
         for(int i=0;i<n;++i)d[i]+=p*it.s[i];
      }
      double drop=dot(d,g);if(drop<1e-12)break;
      double step=1,next=0;
      for(;step>1e-9;step*=.5){
        for(int i=0;i<n;++i)xx[i]=x[i]-step*d[i];
        next=smooth(xx,ng,temp);
        if(next<=f-1e-4*step*drop)break;
      }
      if(step<=1e-9)break;
      Update u;u.s.resize(n);u.y.resize(n);
      for(int i=0;i<n;++i)u.s[i]=xx[i]-x[i],u.y[i]=ng[i]-g[i];
      double v=dot(u.s,u.y);
      if(v>1e-12){
        s0=min(1.,v/dot(u.y,u.y));u.rho=1./v;
        mem.push_back(move(u));if(mem.size()>14)mem.pop_front();
      }
      f=next;g.swap(ng);x.swap(xx);
   }
 }
};
}
int main(int argc,char**argv){
 using namespace routing;
 AstraTextReader rd; if(!rd.load()||!rd.finish()||n<2||argc<2)return 2;
 Seq p(n);ifstream in(argv[1]);for(int&u:p){if(!(in>>u))return 3;--u;}
 Sol v=eval(p);if(v.bill>capB)return 4;
 int H=Q+v.arcs.gain;if(!H)return 5;
 int unit=argc>2?atoi(argv[2]):4000;
 int width=argc>3?atoi(argv[3]):15;
 int count=argc>4?atoi(argv[4]):80;
 L correction=0,prior=0;
 for(int i=0;i<n;++i){job[i].tok+=4*job[i].fee;correction+=4*prior*job[i].fee;prior+=job[i].fee;}
 c.build(0,0,M,H,1);c.C-=correction;
 auto w=make_unique<Walk>();w->init(unit,width,H);
 VD x(n,0);VL price(n),best;L b=inf;
 if(argc>5&&string(argv[5])!="-"){
    ifstream f(argv[5]);for(int i=0;i<n;++i){if(!(f>>price[i]))return 7;x[i]=price[i]/Scale;}
 }
 if(count)w->select(width,string(argv[5])+".cost");cout<<setprecision(12);
 for(double t:{.001,.00025,.0000625,.000015625,.000004,.000001}){
    if(count)w->fit(x,count,t);
    for(int i=0;i<n;++i)price[i]=llround(x[i]*Scale);
    L top=w->verify(price);
    if(top<b){b=top;best=price;}
    cout<<t<<" "<<w->K<<" "<<top<<" "<<exact::show(exact::ub(H,top))<<" "<<sec()<<endl;
    if(!count)break;
 }
 if(argc>6){ofstream f(argv[6]);for(auto a:best)f<<a<<"\n";}
 for(int t=unit/2;t>=100&&n*(c.tot/t+1)<4000000;t/=2){
    w->init(t,width,H);
    L top=w->verify(best);b=min(b,top);
    cout<<"refine "<<w->K<<" "<<top<<" "<<exact::show(exact::ub(H,top))<<" "<<sec()<<endl;
 }
}
