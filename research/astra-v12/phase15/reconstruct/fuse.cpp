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
int K=44,step,off,sz,hidx;
L gm=M;
double chord=.025,ts=1.;
int TID(int i,int x){return hidx+i*(K+1)+min(K-1,x/step);}
struct Mode{int a,b;double u,v,x,w;};
struct EdgeOpt{int j;Msk before,free;double w;
  routing::Edge ce;
  int a,key;
};
vector<vector<Mode>> options;
double normalized[Max];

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
  base=(T/M)*(mu-M)-downward(Z(T/M)*(mu-gm)*smith,capB);
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(!must[i][j]&&!must[j][i]){
    L a=job[i].tok*job[j].fee,b=job[j].tok*job[i].fee;
    L c=downward(Z(T/M)*(mu-gm)*abs(a-b),capB);
    pairs.push_back({a<=b?i:j,a<=b?j:i,c});
  }

  off=n+1+4*pairs.size();hidx=off+(n+1)*(n+1);
  dim=hidx+(n+1)*(K+1);
  L sum=0,sum2=0;
  for(int i=0;i<n;i++){
     sum+=job[i].fee;sum2+=job[i].fee*job[i].fee;
     job[i].tok+=4*job[i].fee;
  }
  c.build(0,0,gm,H,K);step=c.step;
  base-=downward(Z(T/M)*gm*(c.C-2*(sum*sum-sum2)),capB);
  vector<int> order;
  for(int i=0;i<n;i++){
     job[i].tok-=4*job[i].fee;
     normalized[i]=double(c.O[i])/c.tot;
     order.push_back(i);
  }
  sort(order.begin(),order.end(),[](int i,int j){return c.O[i]<c.O[j];});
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
    int left=0,right=0;
    if(j==n)left=right=c.tot-c.O[i];
    else if(i!=n){
      int used=0,num=0,d[Max];
      for(int k:order){
        if(before[k])used+=c.O[k];
        else if(free[k])d[num++]=c.O[k];
      }
      left=right=used;
      int fixed=before.count();
      for(int t=0;t<l-fixed;t++)left+=d[t];
      for(int t=0;t<min(num,r-fixed);t++)right+=d[num-1-t];
      if(left>right)continue;
    }
    routing::Edge e{};e.i=i;e.j=j;e.lo=left;e.hi=right;e.price();
    out[i].push_back({j,before,free,weight[i][j]/Scale,e,off+i*(n+1)+j,-1});
    ++nEdges;
  }

}
L A[Max][Max],B[Max][Max];
double a[Max][Max],b[Max][Max],da[Max][Max],db[Max][Max];
VD x;
double tau;
L final_integer(Match&m){
  L cons=base;
  int z=n+1;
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
    cons-=h[2]+h[3];z+=4;
  }
  VL hp(dim);
  for(int z=hidx;z<hidx+n*(K+1);z++){
      if(!(abs(x[z])<1e4))throw overflow_error("price");
      hp[z]=llround(x[z]*Scale);
      if(abs(hp[z])>1000000000000LL)throw overflow_error("price");
  }
  auto at=[&](int i,int z){
    int t=TID(i,z);L a=z%step;
    return Z(hp[t])*(step-a)+Z(hp[t+1])*a;
  };
  for(int i=0;i<=n;i++)for(auto&e:out[i]){
    int j=e.j;
    if(!(fabs(x[e.a])<1e4))throw overflow_error("moment");
    L beta=llround(x[e.a]*ts*Scale*step/c.tot);
    Z price=Z(weight[i][j]-B[j][i])*step;
    for(int k=0;k<n;k++){
       Z t=Z(A[i][k]+B[j][k])*step+Z(beta)*c.O[k];
       if(e.before[k]||(e.free[k]&&t<0))price-=t;
    }
    const auto &ce=e.ce;
    auto pl=[&](int z)->Z{return Z(at(i,z))-at(j,z+c.O[i])+Z(beta)*z;};
    auto value=[&](int z){return upward(price+pl(z),step)-c.charge(ce.val(z));};
    L best=value(ce.m);
    for(int l=ce.lo;l<=ce.hi;){
       int u=TID(i,l),v=TID(j,l+c.O[i]);
       int r=min(ce.hi,min((l/step+1)*step-1,((l+c.O[i])/step+1)*step-c.O[i]-1));
       L slope=hp[u+1]-hp[u]-hp[v+1]+hp[v]+beta;
       L test=upward(price+pl(slope>=0?r:l),step)-c.charge(ce.val(clamp(ce.m,l,r)));
       if(test>best){
         if(slope==0)best=test;
         else{
           if(abs(slope)>4000000000000LL)throw overflow_error("slope");
           Z fac=Z(T/M)*gm*step,sg=Z(slope)*4*capB;
           int a=l,b=r;
           while(a<b){
              int t=(a+b)/2;L h,k;L v1=c.dZ(t,h),v2=c.dZ(t+ce.d,k);
              if(((Z(ce.b)*h+v1)*k-Z(v2)*h)*fac>=sg*h*k)b=t;else a=t+1;
           }
           best=max(best,value(a));
         }
       }
       l=r+1;
    }
    m.w[i][j]=best;
  }
  m.solve();return m.score+cons;
}
void activate(EdgeOpt&e){
    if(e.key>=0)return;
    e.key=options.size();options.emplace_back();auto&v=options.back();
    auto &w=e.ce;int i=w.i,j=w.j;
    auto add=[&](int z){
      int y=z+c.O[i];
      v.push_back({TID(i,z),TID(j,y),double(z%step)/step,double(y%step)/step,double(z)/c.tot,(w.g-c.charge(w.val(z)))/Scale});
    };
    add(w.lo);
    if(w.lo==w.hi)return;
    add(w.hi);add(w.m);
    for(int z=(w.lo/step+1)*step;z<w.hi;z+=step)add(z);
    for(int z=((w.lo+c.O[i])/step+1)*step-c.O[i];z<w.hi;z+=step)add(z);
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
   for(int t=0;t<(int)out[i].size();t++)if(i==n||out[i][t].j==n){
     if(find(bag[i].begin(),bag[i].end(),t)==bag[i].end())bag[i].push_back(t);
   }
   for(int t:bag[i])activate(out[i][t]);
   x[i]=m.v[i]/Scale;
 }
}
double objective(const VD&p,VD&g){
  double val=0;g.assign(dim,0);
  memset(da,0,sizeof(da));memset(db,0,sizeof(db));
  int z=n+1;
  for(auto e:pairs){
    int i=e.i,k=e.k;
    double off=(e.inv/Scale-chord*(p[z]+p[z+1]+p[z+2]+p[z+3]))/4;
    a[i][k]=chord*p[z]+off;b[i][k]=chord*p[z+1]+off;a[k][i]=-chord*p[z+2]-off;b[k][i]=-chord*p[z+3]-off;
    val+=a[k][i]+b[k][i];da[k][i]=db[k][i]=1;z+=4;
  }
  double v[Max],t=8./tau;static double modep[Max][Max],qgrad[Max];
  static float derivative[Max][Max];
  for(int i=0;i<=n;i++){
    double hi=-1e100,den=0;int count=bag[i].size();assert(count);
    for(int u=0;u<count;u++){
       auto &e=out[i][bag[i][u]];int j=e.j;double h=p[j]-b[j][i];
       auto&opts=options[e.key];double best=-1e100,den=0;
       int z0=0;double beta=ts*p[e.a];
       for(auto&w:opts){
         double num=w.w+p[w.a]+w.u*(p[w.a+1]-p[w.a])-p[w.b]-w.v*(p[w.b+1]-p[w.b])+beta*w.x;
         modep[u][z0++]=num;best=max(best,num);
       }
       for(int r=0;r<z0;r++){
         double y=(modep[u][r]-best)/tau;
         den+=modep[u][r]=y<-22?0:exp(y);
       }
       h+=best+tau*log(den);
       for(int r=0;r<z0;r++)modep[u][r]/=den;
       double dbeta=0;
       for(int k=0;k<n;k++){
         double l=a[i][k]+b[j][k]+beta*normalized[k],g0;
         if(e.free[k]){
            double w=clamp(.5-t*l,0.,1.);
            h+=w*(-l+.0625*tau*(1-w));g0=w;
         }else{g0=e.before[k]?1.:0.;h-=l*g0;}
         derivative[u][k]=g0;dbeta-=g0*normalized[k];
       }
       v[u]=h;hi=max(hi,h);qgrad[u]=dbeta;
    }
    for(int u=0;u<count;u++){
       double l=(v[u]-hi)/tau;
       den+=v[u]=l< -30?0:exp(l);
    }
    val+=hi+tau*log(den);
    for(int u=0;u<count;u++)if(v[u]){
       double r=v[u]/den;int j=out[i][bag[i][u]].j;
       g[j]+=r;db[j][i]-=r;
       auto&e=out[i][bag[i][u]];int z0=0;double dbeta=r*qgrad[u];
       for(auto&w:options[e.key]){
          double z=r*modep[u][z0++];if(!z)continue;
          dbeta+=z*w.x;
          if(i<n){g[w.a]+=z*(1.-w.u);g[w.a+1]+=z*w.u;}
          if(j<n){g[w.b]-=z*(1.-w.v);g[w.b+1]-=z*w.v;}
       }
       g[e.a]+=dbeta*ts;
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
    g[z++]=da[i][k]-avg;g[z++]=db[i][k]-avg;g[z++]=-da[k][i]-avg;g[z++]=-db[k][i]-avg;
  }
  for(int k=n+1;k<off;k++)g[k]*=chord;return val;
}
L fit(int rounds,double end){
 VD g,ng,dir,nx(dim);L best=inf;
 Match m(n+1);best=final_integer(m);
 cerr<<"start "<<exact::show(exact::ub(H,best))<<" "<<sec()<<"\n";
 for(double u:{.004,.001,.00025,.00006}){
   tau=u;
   select(m,5);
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
 K=argc>5?stoi(av[5]):40;
 if(K<1||K>220)return 2;
 gm=argc>6?stoll(av[6]):mu;
 if(gm<M||gm>mu)return 2;
 if(argc>7)chord=stod(av[7]);
 if(argc>8)ts=stod(av[8]);
 setup();if(dim>800000)return 3;
 x.assign(dim,0);
 threshold=downward(Z(T)*e.arcs.gain,H)-T/500000*e.arcs.risk-upward(Z(T)*e.bill,capB);
 L best=fit(iters,end);assert(best>=threshold);
 rusage r{};getrusage(RUSAGE_SELF,&r);
 cout<<"{\"n\":"<<n<<",\"val\":"<<best<<",\"upper\":"<<exact::show(exact::ub(H,best))<<",\"sec\":"<<sec()<<",\"rss\":"<<r.ru_maxrss<<",\"pairs\":"<<pairs.size()<<",\"edges\":"<<nEdges<<",\"H\":"<<H<<",\"mu\":"<<mu<<"}\n";
 return 0;
}
}
int main(int argc,char**argv){try{return orient::run(argc,argv);}catch(exception&e){cerr<<e.what()<<"\n";return 4;}}
