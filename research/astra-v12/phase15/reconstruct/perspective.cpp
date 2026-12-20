// Offline exact-integer certificate. Outcome prices on actual prefix memberships.
// Works with user task parser, exact exponent enclosure and assignment routines.
#define main old_joint_main
#include "../../old/AstraJoint.cpp"
#undef main
#include <sys/resource.h>
namespace orient {
using namespace routing;
using Msk=bitset<Max>;
int H,dim,oldH,ea;
L C0;
double eta0,etaScale=5.,kScale=.05;
L mu=14*M,base,threshold;
L weight[Max][Max];
Msk must[Max],later[Max];
struct Pair{int i,k;L inv;L diff;};
vector<Pair>pairs;
struct EdgeOpt{int j;Msk before,free;double w;};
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
  C0=smith;base=(T/M)*(mu-M)-downward(Z(T/M)*mu*smith,capB);
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(!must[i][j]&&!must[j][i]){
    L a=job[i].tok*job[j].fee,b=job[j].tok*job[i].fee;
    L c=downward(Z(T/M)*mu*abs(a-b),capB);
    pairs.push_back({a<=b?i:j,a<=b?j:i,c,abs(a-b)});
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
    out[i].push_back({j,before,free,weight[i][j]/Scale});
    ++nEdges;
  }
  ea=n+1+4*pairs.size();dim=ea+2;oldH=H;eta0=double(mu)/M;
}
L A[Max][Max],B[Max][Max];
double a[Max][Max],b[Max][Max],da[Max][Max],db[Max][Max];
VD x;
double tau;
L final_integer(Match&m){
  mu=llround(clamp(eta0+x[ea]*etaScale,1.,100.)*M);
  H=min<L>(Q+100000LL*(n-1),llround(oldH/clamp(1.+x[ea+1]*kScale,.5,1.5)));
  base=(T/M)*(mu-M)-downward(Z(T/M)*mu*C0,capB);
  for(auto&pr:pairs)pr.inv=downward(Z(T/M)*mu*pr.diff,capB);
  L c=base;
  int z=n+1;
  for(auto e:pairs){
    int i=e.i,k=e.k;
    double mean=(x[z]+x[z+1]+x[z+2]+x[z+3])/4;
    L h[4];L left=e.inv;
    for(int d=0;d<3;d++){
       if(!(abs(x[z+d]-mean)<1e4))throw overflow_error("price");
       h[d]=llround((x[z+d]-mean)*(mu/(M*eta0))*Scale+.25*e.inv);left-=h[d];
    }
    h[3]=left;
    A[i][k]=h[0];B[i][k]=h[1];A[k][i]=-h[2];B[k][i]=-h[3];
    c-=h[2]+h[3];z+=4;
  }
  for(int i=0;i<=n;i++)for(auto&e:out[i]){
    int j=e.j;
    L w=upward(Z(T)*arc[i][j].gain,H)-20000LL*arc[i][j].risk-B[j][i];
    for(int k=0;k<n;k++){
       L t=A[i][k]+B[j][k];
       if(e.before[k]||(e.free[k]&&t<0))w-=t;
    }
    m.w[i][j]=w;
  }
  m.solve();return m.score+c;
}
void select(Match&m,int K){
 for(int i=0;i<=n;i++){
   vector<pair<L,int>> best;
   int z=0;
   for(auto&e:out[i]){
     int j=e.j;L r=-m.u[i]-m.v[j]-m.w[i][j];best.emplace_back(r,z++);
   }
   sort(best.begin(),best.end());
   for(int t=0;t<(int)best.size()&&(t<K||best[t].first<=0);t++){
      int x=best[t].second;
      if(find(bag[i].begin(),bag[i].end(),x)==bag[i].end())bag[i].push_back(x);
   }
   x[i]=m.v[i]/Scale;
 }
}
double objective(const VD&p,VD&g){
  const double k=1.+kScale*p[ea+1],eta=eta0+p[ea]*etaScale;
  g.assign(dim,0);
  if(k<.5||k>1.5||eta<1.||eta>100.)return 1.e100;
  double val=1000.*(k*double(Q)/oldH-log(k)+eta*(1.-double(C0)/capB));
  double deta=1000.*(1.-double(C0)/capB),dk=1000.*(double(Q)/oldH-1./k);
  memset(da,0,sizeof(da));memset(db,0,sizeof(db));
  int z=n+1;
  for(auto e:pairs){
    int i=e.i,k=e.k;
    double r=eta/eta0,off=(1000.*eta*e.diff/capB-r*(p[z]+p[z+1]+p[z+2]+p[z+3]))/4;
    a[i][k]=r*p[z]+off;b[i][k]=r*p[z+1]+off;a[k][i]=-r*p[z+2]-off;b[k][i]=-r*p[z+3]-off;
    val+=a[k][i]+b[k][i];da[k][i]=db[k][i]=1;z+=4;
  }
  double v[Max],t=2./tau;
  static float derivative[Max][Max];
  for(int i=0;i<=n;i++){
    double hi=-1e100,den=0;int count=bag[i].size();assert(count);
    for(int u=0;u<count;u++){
       auto &e=out[i][bag[i][u]];int j=e.j;double h=e.w+(k-1.)*(1000.*arc[i][j].gain/oldH)+p[j]-b[j][i];
       for(int k=0;k<n;k++){
         double l=a[i][k]+b[j][k],g0;
         if(e.free[k]){
            double w=clamp(.5-t*l,0.,1.);
            h+=w*(-l+.25*tau*(1-w));g0=w;
         }else{g0=e.before[k]?1.:0.;h-=l*g0;}
         derivative[u][k]=g0;
       }
       v[u]=h;hi=max(hi,h);
    }
    for(int u=0;u<count;u++){
       double l=(v[u]-hi)/tau;
       den+=v[u]=l< -30?0:exp(l);
    }
    val+=hi+tau*log(den);
    for(int u=0;u<count;u++)if(v[u]){
       double r=v[u]/den;int j=out[i][bag[i][u]].j;
       dk+=r*1000.*arc[i][j].gain/oldH;g[j]+=r;db[j][i]-=r;
       for(int k=0;k<n;k++){
          double y=r*derivative[u][k];
          da[i][k]-=y;db[j][k]-=y;
       }
    }
  }
  for(int i=0;i<=n;i++)val-=p[i],g[i]-=1;
  z=n+1;
  for(auto e:pairs){
    int i=e.i,k=e.k;
    double avg=(da[i][k]+db[i][k]-da[k][i]-db[k][i])/4;
    deta+=(a[i][k]*da[i][k]+b[i][k]*db[i][k]+a[k][i]*da[k][i]+b[k][i]*db[k][i])/eta;g[z++]=da[i][k]-avg;g[z++]=db[i][k]-avg;g[z++]=-da[k][i]-avg;g[z++]=-db[k][i]-avg;
  }
  for(int t=n+1;t<ea;t++)g[t]*=eta/eta0;g[ea]=etaScale*deta;g[ea+1]=kScale*dk;return val;
}
#include "lift.inc"
L fit(int rounds,double end){
 VD g,ng,dir,nx(dim);L best=inf;
 Match m(n+1);best=final_integer(m);VD bestx=x;L upper=exact::ub(H,best);
 cerr<<"start "<<exact::show(exact::ub(H,best))<<" "<<sec()<<"\n";
 for(double u:{.003,.0006,.00015,.00004}){
   tau=u;
   select(m,6);
   struct Hist{VD d,h;double rho,alpha;};deque<Hist> mem;
   double old=objective(x,g),diag=tau*.2;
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
     if(den>1e-15){h.rho=1/den;diag=den/dot(h.h,h.h);mem.push_back(move(h));if(mem.size()>8)mem.pop_front();}
     x.swap(nx);g.swap(ng);old=nv;
   }
   L l=final_integer(m);if(exact::ub(H,l)<upper){best=l;bestx=x;upper=exact::ub(H,l);}cerr<<"deriv "<<g[ea]/etaScale<<" eta "<<mu<<" H "<<H<<" "<<tau<<" "<<exact::show(exact::ub(H,l))<<" "<<sec()<<"\n";
   if(sec()>=end)break;
 }
 x=bestx;
 L plain=final_integer(m);assert(plain==best);
 for(L cutoff:{1000000LL,4000000LL}){
    L reduction=improve(m,cutoff);
    best=min(best,plain-reduction);
    cerr<<" new "<<exact::show(exact::ub(H,best))<<" "<<sec()<<"\n";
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
 if(argc>5)cert=av[5];setup();if(dim>520000)return 3;
 x.assign(dim,0);
 threshold=downward(Z(T)*e.arcs.gain,H)-T/500000*e.arcs.risk-upward(Z(T)*e.bill,capB);
 L best=fit(iters,end);
 threshold=downward(Z(T)*e.arcs.gain,H)-T/500000*e.arcs.risk-upward(Z(T)*e.bill,capB);
 assert(best>=threshold);
 rusage r{};getrusage(RUSAGE_SELF,&r);
 cout<<"{\"n\":"<<n<<",\"val\":"<<best<<",\"upper\":"<<exact::show(exact::ub(H,best))<<",\"sec\":"<<sec()<<",\"rss\":"<<r.ru_maxrss<<",\"pairs\":"<<pairs.size()<<",\"edges\":"<<nEdges<<",\"H\":"<<H<<",\"mu\":"<<mu<<"}\n";
 return 0;
}
}
int main(int argc,char**argv){try{return orient::run(argc,argv);}catch(exception&e){cerr<<e.what()<<"\n";return 4;}}
