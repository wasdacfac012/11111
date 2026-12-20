// Integer validation for chain-pair coboundary potentials on successive arcs.
#define main joint_main
#include "../../old/AstraJoint.cpp"
#undef main
#include "../../phase12/chain_pair_budget.hpp"
#include <sys/resource.h>
namespace grid15{
using namespace routing;
chainpair::Model C;
int K,H,dim;
L base,benefit[Max][Max]; int origin[Max][Max];
struct Slice{int x,lo,hi;};
Slice preA[Max][Max],postA[Max][Max];
struct Term{L cost;int p,l,r;};
vector<Term> terms;
struct E{int j; double w;bool use;};
vector<E> adj[Max];vector<int> active[Max];
using F=vector<float>;F x; constexpr double U=1.e7;
VL saved;
void prepare(){
 C.build();K=C.chains.size();if(K>24)throw length_error("cover");
 dim=n+1;
 for(auto&p:C.pairs){
    origin[p.a][p.b]=origin[p.b][p.a]=dim;
    dim+=(p.na+1)*(p.nb+1);
 }
 base=-downward(Z(T)*(fixedBill+C.initialRemaining),capB);
 for(int i=0;i<=n;i++)for(int b=0;b<K;b++){
    int sz=C.chains[b].size(),s=terms.size();
    if(i==n||C.lane[i]==b){
       int u=i==n?sz:C.offset[i]; int v=i==n?0:u+1;
       preA[i][b]={s,u,u};postA[i][b]={s,v,v};
       for(int k=0;k<=sz;k++)terms.push_back({0,-1,-1,-1});
       continue;
    }
    int a=C.lane[i],u=C.offset[i],na=C.chains[a].size();
    int lo=max(0,Lo[i]-u-(n-sz-na)),hi=min(sz,Hi[i]-u);
    for(int v=0;v<sz;v++){
       int j=C.chains[b][v];
       if(C.hardBefore(j,i))lo=max(lo,v+1);
       if(C.hardBefore(i,j))hi=min(hi,v);
    }
    assert(lo<=hi);
    preA[i][b]=postA[i][b]={s,lo,hi};
    for(int v=0;v<=sz;v++){
        if(v<lo||v>hi||C.cell(a,b,u+1,v)>=INF||C.cell(a,b,u,v)>=INF){
            terms.push_back({inf,-1,-1,-1});continue;
        }
        L z=job[i].tok*C.prices[b][v]+C.cell(a,b,u+1,v)-C.cell(a,b,u,v);assert(z>=0);
        int k=origin[a][b]+(a<b?u*(sz+1)+v:v*(na+1)+u);
        terms.push_back({downward(Z(T)*z,capB),dim++,(u==0&&v==0)?-1:k,(u+1==na&&v==sz)?-1:k+(a<b?sz+1:1)});
    }
 }
 x.assign(dim,0);
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j){
    if(i==n?(Lo[j]!=0):(j==n?Hi[i]!=n-1:(preds[i][j]||(succs[i]&preds[j]).any()||max(Lo[i],Lo[j]-1)>min(Hi[i],Hi[j]-1))))continue;
    bool ok=true;
    for(int b=0;b<K&&ok;b++){
       Slice f=postA[i][b],g=preA[j][b];
       ok=false;
       for(int s=max(f.lo,g.lo);s<=min(f.hi,g.hi);s++)if(terms[f.x+s].cost<inf&&terms[g.x+s].cost<inf){ok=true;break;}
    }
    if(!ok)continue;
    L z=benefit[i][j]=upward(Z(T)*arc[i][j].gain,H)-T/500000*arc[i][j].risk;
    adj[i].push_back({j,z/U,false});
 }
}
VL integer(const F& p){VL z;for(double y:p){if(!(abs(y)<1e3))throw overflow_error("price");z.push_back(llround(y*U));}return z;}
L validate(Match& m, const VL& p){
 VL src,dst;auto a=[&](int k){return k<0?0LL:p[k];};
 for(auto&t:terms){
   src.push_back(t.cost==inf?-inf:a(t.p)+a(t.l)-a(t.r)-t.cost);
   dst.push_back(t.cost==inf?-inf:-a(t.p));
 }
 for(int i=0;i<=n;i++)for(E e:adj[i]){
   int j=e.j;L z=benefit[i][j];
   for(int b=0;b<K;b++){
      Slice f=postA[i][b],g=preA[j][b];L hi=-inf;
      for(int v=max(f.lo,g.lo);v<=min(f.hi,g.hi);v++)hi=max(hi,src[f.x+v]+dst[g.x+v]);
      assert(hi>-inf/2);z+=hi;
   }
   m.w[i][j]=z;
 }
 m.solve();return base+m.score;
}
void seed(Match&m,int add){
 for(int i=0;i<=n;i++){
    if(active[i].empty())x[i]=m.v[i]/U;
    vector<pair<L,int>> rank;
    for(int u=0;u<int(adj[i].size());u++){
       auto e=adj[i][u];int j=e.j;
       if(!e.use)rank.emplace_back(-m.w[i][j]-m.u[i]-m.v[j],u);
    }
    sort(rank.begin(),rank.end());
    for(int u=0;u<(int)rank.size()&&(u<add||rank[u].first<=1000);u++){
       int h=rank[u].second;adj[i][h].use=true;active[i].push_back(h);
    }
 }
}
float tau,sub;
F src,dst,dsrc,ddst,buf;struct Seg{int i,j,n,p;float inv;};vector<Seg> seg;
double fun(const F&p,F&g){
 int q=terms.size();src.resize(q);dst.resize(q);dsrc.assign(q,0);ddst.assign(q,0);
 auto a=[&](int k){return k<0?0.f:p[k];};
 for(int i=0;i<q;i++){auto&t=terms[i];
   src[i]=t.cost==inf?-1e12f:a(t.p)+a(t.l)-a(t.r)-float(t.cost/U);
   dst[i]=t.cost==inf?-1e12f:-a(t.p);
 }
 g.assign(dim,0);double ans=0;
 for(int i=0;i<=n;i++){
   int cnt=active[i].size();buf.resize((n+K)*cnt);seg.resize(K*cnt);
   double vals[Max],hi=-1e80; int ptr=0;
   for(int u=0;u<cnt;u++){
      auto&e=adj[i][active[i][u]];int j=e.j;
      double z=e.w+p[j];
      for(int b=0;b<K;b++){
         Slice f=postA[i][b],h=preA[j][b];
         int lower=max(f.lo,h.lo),len=min(f.hi,h.hi)-lower+1;
         int s=f.x+lower,d=h.x+lower;
         float*arr=&buf[ptr]; float m=-1e10f;
         for(int v=0;v<len;v++){arr[v]=src[s+v]+dst[d+v];m=max(m,arr[v]);}
         float sum=0;
         if(len>1){
           for(int v=0;v<len;v++){float y=expf(max(-60.f,(arr[v]-m)/sub));arr[v]=y;sum+=y;}
           z+=m+sub*logf(sum);
         }else{z+=m;sum=arr[0]=1;}
         seg[u*K+b]={s,d,len,ptr,1/sum};ptr+=len;
      }
      vals[u]=z;hi=max(z,hi);
   }
   double tot=0;for(int u=0;u<cnt;u++)tot+=vals[u]=exp(max(-60.,(vals[u]-hi)/tau));
   ans+=hi+tau*log(tot)-p[i];g[i]-=1;
   for(int u=0;u<cnt;u++){
      float w=vals[u]/tot;int j=adj[i][active[i][u]].j;g[j]+=w;
      if(w<1.e-8f)continue;
      for(int b=0;b<K;b++){
         auto&t=seg[u*K+b];float h=w*t.inv;
         for(int v=0;v<t.n;v++){float y=h*buf[t.p+v];dsrc[t.i+v]+=y;ddst[t.j+v]+=y;}
      }
   }
 }
 for(int i=0;i<q;i++){auto&t=terms[i];if(t.p>=0){
    g[t.p]+=dsrc[i]-ddst[i];if(t.l>=0)g[t.l]+=dsrc[i];if(t.r>=0)g[t.r]-=dsrc[i];
 }}
 float reg=tau*0.4f;for(int i=0;i<dim;i++){ans+=reg*p[i]*p[i];g[i]+=2*reg*p[i];}return ans;
}
double dot(const F&a,const F&b){double s=0;for(int i=0;i<dim;i++)s+=double(a[i])*b[i];return s;}
L fit(int steps,double limit){
 Match m(n+1);saved=integer(x);L best=validate(m,saved);
 cerr<<"start "<<exact::show(exact::ub(H,best))<<" dim "<<dim<<" "<<sec()<<endl;
 F g,ng,nx(dim),dir;
 for(float t:{.036f,.014f,.005f,.0018f,.00055f,.00016f}){
    if(sec()>=limit)break;
    tau=t;sub=t/K*.5f;seed(m,t>.03?6:2);
    struct Memo{F d,h;float rho,alpha;};deque<Memo> hist;
    double val=fun(x,g);float diag=sub*.7;int k=0;
    for(;k<steps&&sec()<limit;k++){
       dir=g;
       for(auto it=hist.rbegin();it!=hist.rend();it++){
          it->alpha=dot(dir,it->d)*it->rho;
          for(int i=0;i<dim;i++)dir[i]-=it->alpha*it->h[i];
       }
       for(auto&v:dir)v*=diag;
       for(auto&e:hist){
          float d=e.alpha-dot(e.h,dir)*e.rho;
          for(int i=0;i<dim;i++)dir[i]+=d*e.d[i];
       }
       double dp=dot(g,dir),nv=0;float st=1;
       if(dp<1e-9)break;float mx=0;for(float a:dir)mx=max(mx,fabs(a));if(mx>.03f)st=.03f/mx;
       for(;st>=1e-6;st*=.5f){
          for(int i=0;i<dim;i++)nx[i]=x[i]-dir[i]*st;
          nv=fun(nx,ng);if(nv<val-1e-4*dp*st)break;
       }
       if(st<1e-6)break;if(k%20==0)cerr<<k<<' '<<nv<<' '<<mx<<' '<<sec()<<endl;
       Memo h;h.d.resize(dim);h.h.resize(dim);
       for(int i=0;i<dim;i++){h.d[i]=nx[i]-x[i];h.h[i]=ng[i]-g[i];}
       double den=dot(h.d,h.h);
       if(den>1e-13){h.rho=1/den;diag=den/dot(h.h,h.h);hist.push_back(move(h));if(hist.size()>6)hist.pop_front();}
       x.swap(nx);g.swap(ng);val=nv;
    }
    VL z=integer(x);L now=validate(m,z);if(now<best)best=now,saved=move(z);
    cerr<<tau<<" "<<k<<" loss "<<val<<" ub "<<exact::show(exact::ub(H,now))<<" best "<<exact::show(exact::ub(H,best))<<" "<<sec()<<endl;
 }
 return best;
}
int run(int ac,char**av){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 H=Q+65000*(n-1); Sol ref;
 if(ac>=2&&string(av[1])!="-"){
    ifstream f(av[1]);Seq a(n);for(auto&i:a){f>>i;--i;}ref=eval(a);if(ref.bill>capB)return 2;H=Q+ref.arcs.gain;
 }
 if(H<=0)return 3;prepare();L b=fit(ac>2?atoi(av[2]):50,ac>3?atof(av[3]):3.5);
 if(ref.bill<INF)assert(b>=downward(Z(T)*ref.arcs.gain,H)-T/500000*ref.arcs.risk-upward(Z(T)*ref.bill,capB));
 if(ac>4){ofstream o(av[4]);o<<n<<" "<<K<<" "<<H<<" "<<b<<" "<<dim<<"\n";for(auto t:saved)o<<t<<" ";o<<"\n";}
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cout<<n<<" "<<K<<" "<<H<<" "<<b<<" "<<exact::show(exact::ub(H,b))<<" "<<sec()<<" "<<ru.ru_maxrss<<endl;return 0;
}
}
#ifndef GRIDLIB
int main(int ac,char**av){return grid15::run(ac,av);}
#endif
