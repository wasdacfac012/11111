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
double eta0,etaScale=1.7,kScale=.05;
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
struct Triple{
 int i,j,k;
};
vector<Triple>tri;
int orient_sign[Max][Max];double correction[Max][Max],probability[Max][Max];
L triangleprice[Max][Max];
L tri_round(double q){if(!isfinite(q))throw overflow_error("tri");return llround(min(q*q,100.)*Scale);}
template<typename Fn> void each(Triple tr,Fn f){f(tr.i,tr.j);f(tr.j,tr.k);f(tr.k,tr.i);}
void separate(){
 vector<pair<double,Triple>> newcuts;
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(orient_sign[i][j]){
   for(int k=j+1;k<n;k++)if(orient_sign[i][k]&&orient_sign[j][k]){
      double a=probability[i][j]+probability[j][k]+probability[k][i]-1.;
      if(a<-.045)newcuts.push_back({a,{i,j,k}});
      else if(a>1.045)newcuts.push_back({1.-a,{i,k,j}});
   }
 }
 sort(newcuts.begin(),newcuts.end(),[](auto &x,auto&y){return x.first<y.first;});
 Msk marked[Max];
 for(auto &v:newcuts){
    auto t=v.second;
    if(marked[t.i][t.j]||marked[t.j][t.k]||marked[t.k][t.i])continue;
    each(t,[&](int i,int j){marked[i][j]=marked[j][i]=1;});
    tri.push_back(t);
 }
 dim+=tri.size();x.resize(dim,sqrt(2.e-5));
 cerr<<"cuts "<<newcuts.size()<<" kept "<<tri.size()<<"\n";
}

double tau;
L final_integer(Match&m){
  mu=llround(clamp(eta0+x[ea]*etaScale,1.,100.)*M);
  H=min<L>(Q+100000LL*(n-1),llround(oldH/clamp(1.+x[ea+1]*kScale,.5,1.5)));
  base=(T/M)*(mu-M)-downward(Z(T/M)*mu*C0,capB);
  for(auto&pr:pairs)pr.inv=downward(Z(T/M)*mu*pr.diff,capB);
  L c=base;
  memset(triangleprice,0,sizeof(triangleprice));
  int tid=ea+2;
  for(auto tr:tri){
    L v=tri_round(x[tid++]);
    c-=v;
    each(tr,[&](int i,int k){
       if(orient_sign[i][k]==1)triangleprice[i][k]-=v;
       else{assert(orient_sign[i][k]==-1);triangleprice[k][i]+=v;c+=v;}
    });
  }

  int z=n+1;
  for(auto e:pairs){
    int i=e.i,k=e.k;
    double mean=(x[z]+x[z+1]+x[z+2]+x[z+3])/4;
    L h[4];L whole=e.inv+triangleprice[i][k],left=whole;
    for(int d=0;d<3;d++){
       if(!(abs(x[z+d]-mean)<1e4))throw overflow_error("price");
       h[d]=llround((x[z+d]-mean)*Scale+.25*whole);left-=h[d];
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
  memset(correction,0,sizeof(correction));
  int id=ea+2;
  for(auto tr:tri){
    double v=p[id]*p[id];++id;val-=v;
    each(tr,[&](int i,int k){
      if(orient_sign[i][k]==1)correction[i][k]-=v;
      else{correction[k][i]+=v;val+=v;}
    });
  }
  int z=n+1;
  for(auto e:pairs){
    int i=e.i,k=e.k;
    double off= (1000.*eta*e.diff/capB+correction[i][k]-p[z]-p[z+1]-p[z+2]-p[z+3])/4;
    a[i][k]=p[z]+off;b[i][k]=p[z+1]+off;a[k][i]=-p[z+2]-off;b[k][i]=-p[z+3]-off;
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
    probability[i][k]=-avg;probability[k][i]=1.+avg;deta+=1000.*e.diff/capB*avg;g[z++]=da[i][k]-avg;g[z++]=db[i][k]-avg;g[z++]=-da[k][i]-avg;g[z++]=-db[k][i]-avg;
  }
  id=ea+2;
  for(auto tr:tri){
     double v=-1.;
     each(tr,[&](int i,int k){v+=probability[i][k];});
     g[id]=2.*p[id]*v;id++;
  }
  g[ea]=tau>.002?0.:etaScale*deta;g[ea+1]=kScale*dk;return val;
}
string cert;L bestDrop=-1;
struct DualTransition{int h,e;L c;};
struct Endpoint{int i,j,e;L r;};
using Edges=vector<Endpoint>;
// For an adjacent pair h->i and i->j, every other task k is on the
// same side of both. Sum their unavoidable regret from choosing one side.
L joint(const Endpoint& x0,const Endpoint& x1){
  int h=x0.i,i=x1.i,j=x1.j;
  if(h==j)return inf;
  if(i==n)return 0; // split across virtual end
  if(h!=n&&j!=n&&(must[h][j]||max({Lo[h],Lo[i]-1,Lo[j]-2})>min({Hi[h],Hi[i]-1,Hi[j]-2})))return inf;
  auto &e=out[h][x0.e];auto&f=out[i][x1.e];
  Msk yes=e.before|f.before,no=~(e.free|e.before)|~(f.free|f.before);
  yes.reset(h);no.reset(h);yes.reset(i);no.reset(i);yes.reset(j);no.reset(j);
  if((yes&no).any())return inf;
  L s=0;
  if(j!=n){
    if(e.before[j])return inf;
    if(e.free[j])s+=max(0LL,-(A[h][j]+B[i][j]));
  }
  if(h!=n){
    if(f.free[h])s+=max(0LL,A[i][h]+B[j][h]);
    else if(!f.before[h])return inf;
  }
  Msk both=e.free&f.free;
  for(int k=both._Find_first();k<n;k=both._Find_next(k)){
    L a=A[h][k]+B[i][k],b=A[i][k]+B[j][k];
    s+=min(0LL,a+b)-min(0LL,a)-min(0LL,b);
  }
  Msk one=(e.free&~f.free)|(f.free&~e.free);
  one.reset(h);one.reset(i);one.reset(j);
  for(int k=one._Find_first();k<n;k=one._Find_next(k)){
    L a=e.free[k]?A[h][k]+B[i][k]:A[i][k]+B[j][k];
    s+=yes[k]?max(0LL,a):max(0LL,-a);
  }
  assert(s>=0);return s;
}
L improve(Match&m,L cutoff){
  const L radius=cutoff/4,unseen=cutoff-2*radius;
  Edges low;
  vector<int> row[Max],col[Max];
  for(int i=0;i<=n;i++){
    int t=0;
    for(auto&e:out[i]){
      int j=e.j;L r=-m.w[i][j]-m.u[i]-m.v[j];assert(r>=0);
      if(r<cutoff){
        int k=low.size();low.push_back({i,j,t,r});row[i].push_back(k);col[j].push_back(k);
      }++t;
    }
  }
  vector<vector<DualTransition>> all(n+1);
  L transitions=0;
  for(int i=0;i<=n;i++){
     for(int h:col[i])for(int e:row[i]){
       L inc=low[h].r+low[e].r;
       if(inc>=cutoff)continue;
       inc+=joint(low[h],low[e]);
       if(inc<cutoff){
         if(++transitions>1800000)return 0;
         all[i].push_back({h,e,inc});
       }
     }
  }
  VL shift(low.size());
  auto eval=[&](){
    L s=0;
    for(int i=0;i<=n;i++){
      L a=unseen;
      for(auto t:all[i])a=min(a,t.c+shift[t.h]-shift[t.e]);
      s+=a;
    }
    return s;
  };
  L init=eval(),top=init;
  for(int it=0;it<20;it++){
    int changes=0;
    for(int z=0;z<(int)low.size();z++){
       int x=it%2?low.size()-1-z:z;
       L a=inf,b=inf,ca=unseen,cb=unseen;
       for(auto t:all[low[x].i]){
         L y=t.c+shift[t.h]-shift[t.e];
         if(t.e==x)a=min(a,y);else ca=min(ca,y);
       }
       for(auto t:all[low[x].j]){
         L y=t.c+shift[t.h]-shift[t.e];
         if(t.h==x)b=min(b,y);else cb=min(cb,y);
       }
       L update=clamp(shift[x]+(a-ca+cb-b)/2,-radius,radius);
       changes+=update!=shift[x];shift[x]=update;
    }
    L s=eval();assert(s>=top);top=s;
    if(!changes)break;
  }
  cerr<<"lift "<<cutoff<<" edges "<<low.size()<<" transitions "<<transitions<<" initial "<<init<<" final "<<top<<" "<<sec()<<"\n";
  if(!cert.empty()&&top/2>bestDrop){
      bestDrop=top/2;ofstream f(cert);if(!f)throw runtime_error("no certificate");
      f<<n<<" "<<H<<" "<<mu<<" "<<cutoff<<" "<<base<<" "<<m.score<<" "<<top<<" "<<pairs.size()<<" "<<low.size()<<"\n";
      for(auto z:pairs)f<<z.i<<" "<<z.k<<" "<<A[z.i][z.k]<<" "<<B[z.i][z.k]<<" "<<-A[z.k][z.i]<<" "<<-B[z.k][z.i]<<"\n";
      for(int i=0;i<=n;i++)f<<m.u[i]<<" "<<m.v[i]<<" "<<m.mate[i]<<"\n";
      for(size_t i=0;i<low.size();i++)f<<low[i].i<<" "<<low[i].j<<" "<<shift[i]<<"\n";
      f<<tri.size()<<"\n";
      int id=ea+2;
      for(auto t:tri)f<<t.i<<" "<<t.j<<" "<<t.k<<" "<<tri_round(x[id++])<<"\n";
   }
   return top/2;
}

L fit(int rounds,double end){
 VD g,ng,dir,nx(dim);L best=inf;
 Match m(n+1);best=final_integer(m);VD bestx=x;L upper=exact::ub(H,best);
 cerr<<"start "<<exact::show(exact::ub(H,best))<<" "<<sec()<<"\n";
 for(auto e:pairs)orient_sign[e.i][e.k]=1,orient_sign[e.k][e.i]=-1;
 int phase=0;
 for(double u:{.003,.0006,.00015,.00004,.000012}){
   ++phase;
   if(phase==4){separate();nx.resize(dim);bestx.resize(dim,0.);}

   tau=u;
   select(m,7);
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
   L l=final_integer(m);if(exact::ub(H,l)<upper){best=l;bestx=x;upper=exact::ub(H,l);}cerr<<"eta "<<mu<<" H "<<H<<" "<<tau<<" "<<exact::show(exact::ub(H,l))<<" "<<sec()<<"\n";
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
