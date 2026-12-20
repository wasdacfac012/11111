// Offline exact-integer certificate. Outcome prices on actual prefix memberships.
// Works with user task parser, exact exponent enclosure and assignment routines.
#define main old_joint_main
#include "../../old/AstraJoint.cpp"
#undef main
#include <sys/resource.h>
namespace orient {
using namespace routing;
using Msk=bitset<Max>;
int H,dim;L mu=14*M,base,threshold;
L weight[Max][Max];
Msk must[Max],later[Max];
struct Pair{int i,k;L inv;};
vector<Pair>pairs;
int hh(int i,int t){return 2*n+1+i*n+t;}
int uu(int t){return n+1+t;}
int offset,extra;
struct Positioned {int i,j,l,r,off;};
vector<Positioned> relations;
double pa[Max][Max],pgrad[Max][Max],prefactor=.01;
L exactpa[Max][Max];
double chord=0.1,rankscale=1.;
struct EdgeOpt{int j;Msk before,free;double w;int l,r,L;};
vector<EdgeOpt> out[Max];
vector<int> bag[Max];
int nEdges=0;
void setup(){
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j&&(preds[i][j]||Hi[j]<=Lo[i]))must[i].set(j);
  for(int k=0;k<n;k++)for(int i=0;i<n;i++)if(must[i][k])must[i]|=must[k];
  auto low=[&](){
    L z=fixedBill;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
     L a=job[i].tok*job[j].fee,b=job[j].tok*job[i].fee;
     z+=must[i][j]?b:must[j][i]?a:min(a,b);
    }return z;
  };
  L smith=low();
  for(int it=0;it<n;it++){
    bool change=false;L slack=capB-smith;assert(slack>=0);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j&&!must[i][j]&&!must[j][i]){
      if(job[j].tok*job[i].fee-job[i].tok*job[j].fee>slack)must[j][i]=1,change=true;
    }
    if(!change)break;
    for(int k=0;k<n;k++)for(int i=0;i<n;i++)if(must[i][k])must[i]|=must[k];
    smith=low();
  }
  for(int i=0;i<n;i++){
    assert(!must[i][i]);
    for(int j=0;j<n;j++)if(must[i][j])later[j][i]=1;
  }
  base=(T/M)*(mu-M)-downward(Z(T/M)*mu*smith,capB);
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(!must[i][j]&&!must[j][i]){
    L a=job[i].tok*job[j].fee,b=job[j].tok*job[i].fee;
    L c=downward(Z(T/M)*mu*abs(a-b),capB);
    pairs.push_back({a<=b?i:j,a<=b?j:i,c});
  }
  for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j){
    int l=0,r=n-2;Msk before,after;
    if(i==n){if(Lo[j]||must[j].any())continue;after.set();after.reset(j);}
    else if(j==n){if(Hi[i]!=n-1||later[i].any())continue;before.set();before.reset(i);}
    else{
      if(must[i][j])continue;
      l=max(Lo[i],Lo[j]-1);r=min(Hi[i],Hi[j]-1);if(l>r)continue;
      before=must[i]|must[j];after=later[i]|later[j];before.reset(i);after.reset(j);
      for(int k=0;k<n;k++)if(k!=i&&k!=j){
         if(Hi[k]<l+2)before[k]=1;
         if(Lo[k]>=r)after[k]=1;
      }
      if((before&after).any()||int(before.count())>r||n-2-int(after.count())<l)continue;
    }
    Msk free=~(before|after);free.reset(i);free.reset(j);
    weight[i][j]=upward(Z(T)*arc[i][j].gain,H)-20000LL*arc[i][j].risk;
    if(i==n)l=r=-1;
    if(j==n)l=r=n-1;
    if(i!=n&&j!=n){
      l=max(l,int(before.count()));r=min(r,n-2-int(after.count()));
      if(l>r)continue;
    }
    out[i].push_back({j,before,free,weight[i][j]/Scale,l,r,i==n?-1:j==n?n-1:int(before.count())});
    ++nEdges;
  }
  offset=hh(n,0);extra=dim=offset+4*pairs.size();
  for(int i=0;i<n;i++)for(int j:post[i]){
    int l=Lo[j]+1,r=Hi[i]+1;
    if(l>r)continue;
    relations.push_back({i,j,l,r,dim-l});dim+=r-l+1;
  }
}
L A[Max][Max],B[Max][Max];
double a[Max][Max],b[Max][Max],da[Max][Max],db[Max][Max];
VD x;
double tau;
L final_integer(Match&m){
  L c=base;
  int z=offset;
  for(auto e:pairs){
    int i=e.i,k=e.k;
    double mean=(x[z]+x[z+1]+x[z+2]+x[z+3])/4;
    L h[4];L left=e.inv;
    for(int d=0;d<3;d++){
       if(!(abs(x[z+d]-mean)<1e4))throw overflow_error("price");
       h[d]=llround((x[z+d]-mean)*chord*Scale+.25*e.inv);left-=h[d];
    }
    h[3]=left;
    A[i][k]=h[0];B[i][k]=h[1];A[k][i]=-h[2];B[k][i]=-h[3];
    c-=h[2]+h[3];z+=4;
  }
  memset(exactpa,0,sizeof(exactpa));
  for(auto e:relations){
    L v=0;
    for(int t=0;t<n;t++){
       if(e.l<=t&&t<=e.r){
         double a=x[e.off+t];if(!(abs(a)<100))throw overflow_error("rel");
         v+=llround(prefactor*Scale*a*a);
       }
       exactpa[e.j][t]+=v;
       if(t>0)exactpa[e.i][t-1]-=v;
    }
  }
  vector<L>y(offset);
  for(int v=n+1;v<offset;v++){
    if(!(abs(x[v])<1000))throw overflow_error("rank price");
    y[v]=llround(rankscale*x[v]*Scale);
  }
  for(int t=0;t<n;t++)c-=y[uu(t)];
  for(int i=0;i<=n;i++)for(auto&e:out[i]){
    int j=e.j;
    L w=weight[i][j]-B[j][i],sig[Max];int cnt=0;
    for(int k=0;k<n;k++){
       L t=A[i][k]+B[j][k];
       if(e.before[k])w-=t;else if(e.free[k])sig[cnt++]=t;
    }
    sort(sig,sig+cnt);int s=e.L;L best=-inf;
    for(int t=e.l;t<=e.r;t++){
       assert(0<=t-e.L && t-e.L<=cnt);
       for(;s<t;s++)w-=sig[s-e.L];
       L val=w+(i<n?y[hh(i,t)]+y[uu(t)]+exactpa[i][t]:0)-(j<n?y[hh(j,t+1)]:0);
       best=max(best,val);
    }
    m.w[i][j]=best;
  }
  m.solve();return m.score+c;
}
void select(Match&m,int K){
 vector<tuple<L,int,int>> cols[Max];
 for(int i=0;i<=n;i++){
   vector<pair<L,int>> best;
   int z=0;
   for(auto&e:out[i]){
     int j=e.j;L r=-m.u[i]-m.v[j]-m.w[i][j];
     best.emplace_back(r,z);cols[j].emplace_back(r,i,z);
     if(i==n||j==n||r==0)bag[i].push_back(z);
     z++;
   }
   sort(best.begin(),best.end());
   for(int t=0;t<(int)best.size()&&t<K;t++)bag[i].push_back(best[t].second);
   x[i]=m.v[i]/Scale;
 }
 for(int j=0;j<=n;j++){
   auto &q=cols[j];sort(q.begin(),q.end());
   for(int t=0;t<(int)q.size()&&t<K;t++)bag[get<1>(q[t])].push_back(get<2>(q[t]));
 }
 int num=0;
 for(int i=0;i<=n;i++){
   auto &q=bag[i];sort(q.begin(),q.end());q.erase(unique(q.begin(),q.end()),q.end());num+=q.size();
 }
 cerr<<"active "<<num<<" ";
}
struct FreeVar{double v;int k;bool operator<(const FreeVar&y)const{return v<y.v;}};
struct Temper{double p,c;int t;};
// Smooth rank cost. For rank t choose x in [0,1]^m with sum x=t at
// minimum sum v[k]*x[k] - eps/2*sum x[k](1-x[k]).
// The solution is x[k]=clamp((lambda-v[k])/eps+1/2,0,1).
// Traverse sorted endpoints of the clipped linear functions.
double objective(const VD&p,VD&g){
 double val=0;g.assign(dim,0);
 memset(da,0,sizeof(da));memset(db,0,sizeof(db));
 int z=offset;
 for(auto e:pairs){
    int i=e.i,k=e.k;
    double off=(e.inv/Scale-chord*(p[z]+p[z+1]+p[z+2]+p[z+3]))/4;
    a[i][k]=chord*p[z]+off;b[i][k]=chord*p[z+1]+off;a[k][i]=-chord*p[z+2]-off;b[k][i]=-chord*p[z+3]-off;
    val+=a[k][i]+b[k][i];da[k][i]=db[k][i]=1;z+=4;
 }
 memset(pa,0,sizeof(pa));memset(pgrad,0,sizeof(pgrad));
 for(auto e:relations){
    double v=0;
    for(int t=0;t<n;t++){
       if(e.l<=t&&t<=e.r){double a=p[e.off+t];v+=prefactor*a*a;}
       pa[e.j][t]+=v;
       if(t>0)pa[e.i][t-1]-=v;
    }
 }
 double eps=tau/32.;
 for(int i=0;i<=n;i++){
    static float derivative[Max][Max];
    static double entry[Max][Max];
    double hi=-1e100,den=0,v[Max];int count=bag[i].size();assert(count);
    for(int u=0;u<count;u++){
      auto&e=out[i][bag[i][u]];int j=e.j;
      double base=e.w+p[j]-b[j][i];
      int m=0;FreeVar var[Max];
      for(int k=0;k<n;k++){
         double c=a[i][k]+b[j][k];
         if(e.free[k])var[m++]={c,k};
         else{derivative[u][k]=e.before[k];if(e.before[k])base-=c;}
      }
      sort(var,var+m);
      double bound=-1e99;
      int l=0,r=0;
      double s=0,ss=0,done=0;
      Temper w[Max];int cnt=0;
      for(int t=e.l;t<=e.r;t++){
         int c=t-e.L;double lambda=0;
         assert(0<=c&&c<=m);
         while(1){
             double next1=r<m?var[r].v-eps*.5:1e100;
             double next2=l<m?var[l].v+eps*.5:1e100;
             if(l==r&&l==c){lambda=l?var[l-1].v+eps*.5:next1;break;}
             if(r>l){
                lambda=(s+eps*(c-(r+l)*.5))/(r-l);
                if(lambda<=min(next1,next2))break;
             }
             if(next1<=next2){
                 assert(r<m);double d=var[r++].v;s+=d;ss+=d*d;
             }else{
                 assert(l<r);double d=var[l++].v;s-=d;ss-=d*d;done+=d;
                 if(l==r)s=ss=0;
             }
         }
         double cost=done;
         if(r>l){
           double h=lambda+eps*.5;
           cost+=lambda*(c-l)-.5/eps*((r-l)*h*h-2*h*s+ss);
         }
         double num=base-cost+(i<n?pa[i][t]:0.)+rankscale*((i<n?p[hh(i,t)]+p[uu(t)]:0.)-(j<n?p[hh(j,t+1)]:0.));
         w[cnt++]={num,lambda,t};bound=max(bound,num);
      }
      double den0=0;
      for(int u0=0;u0<cnt;u0++){double t=(w[u0].p-bound)/tau;den0+=w[u0].p=t<-24?0:exp(t);}
      for(int a=0;a<cnt;a++)entry[u][a]=(w[a].p/=den0);
      v[u]=bound+tau*log(den0);hi=max(hi,v[u]);
      // Sum x[k] over all ranks, using two moving cursors.
      int lo=0,hi2=0;double mass=1,slope=0,ls=0;
      for(int t=0;t<m;t++){
        double q=var[t].v;
        while(hi2<cnt&&w[hi2].c<=q+.5*eps){
           slope+=w[hi2].p;ls+=w[hi2].c*w[hi2].p;mass-=w[hi2].p;hi2++;
        }
        while(lo<hi2&&w[lo].c<=q-.5*eps){
           slope-=w[lo].p;ls-=w[lo].c*w[lo].p;lo++;
        }
        derivative[u][var[t].k]=clamp(mass+(.5-q/eps)*slope+ls/eps,0.,1.);
      }
    }
    for(int u=0;u<count;u++){double t=(v[u]-hi)/tau;den+=v[u]=t<-24?0:exp(t);}
    val+=hi+tau*log(den);
    for(int u=0;u<count;u++)if(v[u]){
      auto&e=out[i][bag[i][u]];
      double r=v[u]/den;int j=e.j;
      g[j]+=r;db[j][i]-=r;
      for(int k=0;k<n;k++){
         double y=r*derivative[u][k];da[i][k]-=y;db[j][k]-=y;
      }
      for(int t=e.l;t<=e.r;t++){
         double y=rankscale*r*entry[u][t-e.l];
         if(i<n){g[hh(i,t)]+=y;g[uu(t)]+=y;pgrad[i][t]+=r*entry[u][t-e.l];}
         if(j<n)g[hh(j,t+1)]-=y;
      }
    }
 }
 for(int i=0;i<=n;i++)val-=p[i],g[i]-=1;
 for(int t=0;t<n;t++)val-=p[uu(t)]*rankscale,g[uu(t)]-=rankscale;
 z=offset;
 for(auto e:relations){
    double h=0;
    for(int t=n-1;t>=e.l;t--){
       h+=pgrad[e.j][t]-pgrad[e.i][t-1];
       if(t<=e.r)g[e.off+t]=2*prefactor*p[e.off+t]*h;
    }
 }
 for(auto e:pairs){
    int i=e.i,k=e.k;
    double avg=(da[i][k]+db[i][k]-da[k][i]-db[k][i])/4;
    g[z++]=chord*(da[i][k]-avg);g[z++]=chord*(db[i][k]-avg);g[z++]=chord*(-da[k][i]-avg);g[z++]=chord*(-db[k][i]-avg);
 }
 return val;
}
L fit(int rounds,double end){
 VD g,ng,dir,nx(dim);L best=inf;
 Match m(n+1);best=final_integer(m);
 cerr<<"start "<<exact::show(exact::ub(H,best))<<" "<<sec()<<"\n";
 for(double u:{.002,.0006,.00015,.00004}){
   tau=u;
   select(m,4);
   struct Hist{VD d,h;double rho,alpha;};deque<Hist> mem;
   double old=objective(x,g),diag=tau*.1;
   for(int it=0;it<rounds&&sec()<end;it++){
     dir=g;
     auto dot=[](const VD&x,const VD&y){return inner_product(x.begin(),x.end(),y.begin(),0.);};
     for(auto z=mem.rbegin();z!=mem.rend();z++){
       z->alpha=z->rho*dot(z->d,dir);
       for(int t=0;t<dim;t++)dir[t]-=z->alpha*z->h[t];
     }
     for(auto &v:dir)v*=diag;
     for(auto &z:mem){
       double q=z.alpha-z.rho*dot(z.h,dir);
       for(int t=0;t<dim;t++)dir[t]+=z.d[t]*q;
     }
     double dp=dot(dir,g),step=1,nv=old;
     if(dp<1e-15)break;
     for(;step>1e-7;step*=.5){
       for(int t=0;t<dim;t++)nx[t]=x[t]-step*dir[t];
       nv=objective(nx,ng);
       if(nv<old-.0001*step*dp)break;
     }
     if(step<=1e-7)break;
     Hist h;h.d.resize(dim);h.h.resize(dim);
     for(int t=0;t<dim;t++){h.d[t]=nx[t]-x[t];h.h[t]=ng[t]-g[t];}
     double den=dot(h.d,h.h);
     if(den>1e-15){h.rho=1/den;diag=den/dot(h.h,h.h);mem.push_back(move(h));if(mem.size()>5)mem.pop_front();}
     x.swap(nx);g.swap(ng);old=nv;
   }
   L l=final_integer(m);best=min(best,l);cerr<<tau<<" "<<exact::show(exact::ub(H,l))<<" "<<sec()<<"\n";
   if(sec()>=end)break;
 }
 return best;
}
int run(int argc,char**av){
 AstraTextReader rd;if(!rd.load()||!rd.finish()||argc<2||n<2)return 2;
 Seq anchor(n);ifstream f(av[1]);for(int&i:anchor){if(!(f>>i))return 2;--i;}
 auto e=eval(anchor);if(e.bill>capB)return 2;
 H=Q+e.arcs.gain;if(H<10000)return 3;
 mu=argc>2?stoll(av[2]):14*M;
 int iters=argc>3?stoi(av[3]):60;
 double end=argc>4?stod(av[4]):3.4;
 if(mu<M||mu>100*M)return 2;
 setup();if(dim>760000)return 3;
 x.assign(dim,0);if(argc>5)chord=stod(av[5]);if(argc>6)rankscale=stod(av[6]);
 for(int i=extra;i<dim;i++)x[i]=.14;
 threshold=downward(Z(T)*e.arcs.gain,H)-T/500000*e.arcs.risk-upward(Z(T)*e.bill,capB);
 L best=fit(iters,end);assert(best>=threshold);
 rusage r{};getrusage(RUSAGE_SELF,&r);
 cout<<"{\"n\":"<<n<<",\"val\":"<<best<<",\"upper\":"<<exact::show(exact::ub(H,best))<<",\"sec\":"<<sec()<<",\"rss\":"<<r.ru_maxrss<<",\"pairs\":"<<pairs.size()<<",\"edges\":"<<nEdges<<",\"H\":"<<H<<",\"mu\":"<<mu<<"}\n";
 return 0;
}
}
int main(int argc,char**argv){try{return orient::run(argc,argv);}catch(exception&e){cerr<<e.what()<<"\n";return 4;}}
