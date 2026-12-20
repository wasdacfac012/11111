// Directed successor exchanges, diagnostic warm-start version.
#define main astra_v11_bound_alias
#include "../../old/AstraJoint.cpp"
#undef main
#include "../../phase12/incremental_assignment.hpp"
namespace eject {
using namespace routing;
constexpr int N=502,K=24;
struct Edit{int l=0,c[K],h[K];Link d;double q=0;};
int pp[N][N],pos[N],lo[N][N],hi[N][N],u[N],v[N],pick[N][30],countp[N];
Load sw[N];
double score[N][N],dscore[N][N],fw[N][N],price[N],suff[N][K];
Link dl[N][N];
bool possible[N][N],used[N]; 
double H,deadline=2,eta=1;
Seq order,best;
Sol base,win;
long double gain=0;
long long cnt=0,good=0,feas=0,checked=0,clockops=0,cycles=0,allcand=0,pairs=0,found=0;
int maxlen,degree,stamp=0,seen[N],after[N],at[N],c[K],s[K],path[K],moved=0;
bool stop=false;
long double utility(Sol x){return 100.L*(Q+x.arcs.gain)/max(1,Q+100000*(n-1))*expl(-x.arcs.risk/500000.L-(long double)x.bill/capB);}
bool timeout(){if(((++clockops)&8191)==0)stop=(sec()>deadline);return stop;}
inline bool relation(int a,int b,int x,int y){
  return pp[b][y]-pp[a][y]-pp[b][x]+pp[a][x]>0;
}
void prep(){
  for(int t=0;t<n;t++){int i=order[t];sw[t+1]=sw[t]+job[i];pos[i]=t;}
  for(int t=0;t<=n;t++){u[t]=t?order[t-1]:n;v[t]=t==n?n:order[t];}
  H=max(1,Q+base.arcs.gain);
  for(int i=0;i<n;i++){
    int l=-n,r=n;
    for(int j=i;j<n;j++){
      int x=order[j];lo[i][j+1]=l=max(l,Lo[x]-j);hi[i][j+1]=r=min(r,Hi[x]-j);
      pp[i+1][j+1]=0;
    }
  }
  for(int i=0;i<n;i++){memset(pp[i+1],0,(n+1)*sizeof(int));for(int x:post[order[i]])pp[i+1][pos[x]+1]=1;}
  for(int i=1;i<=n;i++)for(int j=1;j<=n;j++)pp[i][j]+=pp[i][j-1]+pp[i-1][j]-pp[i-1][j-1];
}
inline bool check(const int*rows,const int*cols,int k,Link d,bool test=false){
  ++checked;
  if(flat&&!test&&d.gain-H*(d.risk/500000.+gain)<-1.e-7)return false;
  ++stamp;
  int l=0;
  for(int t=0;t<k;t++){
    int i=rows[t];if(seen[i]==stamp)return false;
    seen[i]=stamp;after[i]=cols[t];
    int j=l++;while(j&&s[j-1]>i){s[j]=s[j-1];--j;}s[j]=i;
  }
  for(int t=0;t<k;t++)at[s[t]]=t;
  int x=0,b=s[0];I64 delta=0;
  for(int r=0;r<k-1;r++){
    int j=at[after[s[x]]];if(j==k-1)return false;
    int a=s[j],z=s[j+1];
    if(!freeRun&&(lo[a][z]>b-a||hi[a][z]<b-a))return false;
    for(int t=0;t<r;t++)if(path[t]>j){
      int a1=s[path[t]],z1=s[path[t]+1];if(edges&&relation(a,z,a1,z1))return false;
      if(!flat)delta+=flip(sw[z]-sw[a],sw[z1]-sw[a1]);
    }
    b+=z-a;path[r]=j;x=j+1;
  }
  ++good;
  Sol w{base.bill+delta,base.arcs+d};
  if(w.bill>capB)return false;
  ++feas;
  if(test){
    Seq cand(order.begin(),order.begin()+s[0]);
    for(int t=0;t<k-1;t++)cand.insert(cand.end(),order.begin()+s[path[t]],order.begin()+s[path[t]+1]);
    cand.insert(cand.end(),order.begin()+s[k-1],order.end());
    Sol z=eval(cand);
    if(w.bill!=z.bill||w.arcs.gain!=z.arcs.gain||w.arcs.risk!=z.arcs.risk)abort();
    return true;
  }
  if(d.gain-H*(d.risk/500000.+double(delta)/capB+gain)<-1.e-7)return true;
  long double inc=log1pl((long double)d.gain/H)-d.risk/500000.L-(long double)delta/capB;
  if(inc>gain+1.e-16L){
    gain=inc;win=w;moved=k;
    best.assign(order.begin(),order.begin()+s[0]);
    for(int t=0;t<k-1;t++)best.insert(best.end(),order.begin()+s[path[t]],order.begin()+s[path[t]+1]);
    best.insert(best.end(),order.begin()+s[k-1],order.end());
    Sol z=eval(best);
    if(w.bill!=z.bill||w.arcs.gain!=z.arcs.gain||w.arcs.risk!=z.arcs.risk)abort();
  }
  return true;
}
bool allowed(int x,int y){
  if(x==y)return false;
  if(x==n)return Lo[y]==0;
  if(y==n)return Hi[x]==n-1;
  return Lo[x]+1<=Hi[y]&&Hi[x]+1>=Lo[y]&&!preds[x][y]&&!(succs[x]&preds[y]).any();
}
vector<Edit> parts;
void setup(int scale){
  prep();
  const double prox[]={100.,30.,7.,0.};double mu=prox[scale%4]*1000./(n*n);
  eta=base.bill>capB*.999?14:1;
  auto a=make_shared<astra_inc::Matrix>(n+1);
  const double neg=-1e15;
  for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
    int x=u[i],y=v[j];
    if(!(possible[i][j]=allowed(x,y))){score[i][j]=dscore[i][j]=neg;continue;}
    Link z=arc[x][y];dl[i][j]=z-arc[x][v[i]];
    double price0=z.gain-H*z.risk/500000.;
    double penalty=0;
    if(i!=j){
      if(x!=n&&y!=n){
        int l=max(Lo[x]+1,Lo[y]),r=min(Hi[x]+1,Hi[y]);
        int t=clamp((i+j)/2,l,r);
        Load f=sw[t]-sw[i],g=sw[t]-sw[j];
        I64 dc=f.tok*job[x].fee-job[x].tok*f.fee+g.tok*job[y].fee-job[y].tok*g.fee;
        penalty=.5*eta*H*dc/capB;
      }else{
        Load f=sw[j]-sw[i],a=x==n?job[y]:job[x];
        I64 dc=f.tok*a.fee-a.tok*f.fee;
        penalty=(x==n?-.5:.5)*eta*H*dc/capB;
      }
    }
    double z1=price0-penalty-mu*(i-j)*(i-j);
    score[i][j]=clamp(z1,-1.e9,1.e9);
    (*a)(i,j)=llround(score[i][j]*100.);
  }
  astra_inc::Assignment ap;if(!ap.solve(a))abort();
  for(int i=0;i<=n;i++) price[i]=ap.v[i]/100.;
  vector<int> ord;
  for(int i=0;i<=n;i++){
    ord.clear();
    for(int j=0;j<=n;j++)if(possible[i][j]&&i!=j){
      dscore[i][j]=score[i][j]-price[j]-score[i][i]+price[i];
      ord.push_back(j);
    }
    countp[i]=min(degree,(int)ord.size());
    partial_sort(ord.begin(),ord.begin()+countp[i],ord.end(),[&](int p,int q){return dscore[i][p]>dscore[i][q];});
    copy_n(ord.begin(),countp[i],pick[i]);
  }
  int matched=0;
  memset(used,0,sizeof used);
  for(int i=0;i<=n;i++)if(!used[i]&&ap.mate[i]!=i){
     int j=i,k=0;Link d;bool ok=true;
     do{
       int l=ap.mate[j];used[j]=true;
       if(k<K){c[k]=j;path[k]=l;d=d+dl[j][l];}else ok=false;
       j=l;++k;
     }while(j!=i);
     if(ok&&k%2){int cc[K];for(int r=0;r<k;r++)cc[r]=c[(r+1)%k];check(c,cc,k,d);}
     matched+=k;
  }
  memset(used,0,sizeof used);
}
int root;
int curh[K];double slack;
void dfs(int r,Link D,double f,int h){
  if(timeout())return;
  int z=c[r-1];++cnt;
  if(r==h){
    if(!possible[z][root])return;
    Link d=D+dl[z][root];double value=f+dscore[z][root];
    if(r&1){curh[r-1]=root;check(c,curh,r,d);}
    if(r<=6&&value>-9000&&parts.size()<150000){
      int m=0;for(int j=1;j<r;j++)if(c[j]<c[m])m=j;
      Edit e;e.l=r;e.q=value;e.d=d;
      for(int j=0;j<r;j++){e.c[j]=c[(m+j)%r];e.h[j]=c[(m+j+1)%r];}
      parts.push_back(e);++allcand;
    }
    return;
  }
  for(int j=0;j<countp[z];j++){
    int t=pick[z][j];if(used[t])continue;
    double ff=f+dscore[z][t];
    if(ff< -slack)break;
    used[t]=true;c[r]=t;curh[r-1]=t;
    dfs(r+1,D+dl[z][t],ff,h);
    used[t]=false;if(stop)return;
  }
}
void mix(int keep){
  sort(parts.begin(),parts.end(),[](const Edit&a,const Edit&b){if(a.q!=b.q)return a.q>b.q;if(a.l!=b.l)return a.l<b.l;return lexicographical_compare(a.c,a.c+a.l,b.c,b.c+b.l);});
  parts.erase(unique(parts.begin(),parts.end(),[](const Edit&a,const Edit&b){return a.l==b.l&&equal(a.c,a.c+a.l,b.c);}),parts.end());
  if((int)parts.size()>keep)parts.resize(keep);
  for(int i=0;i<(int)parts.size();i++)for(int j=i+1;j<(int)parts.size();j++){
    if(timeout())return;
    auto&a=parts[i];auto&b=parts[j];
    if(a.q+b.q<-4600)break;
    if((a.l+b.l)%2)continue;
    if(flat&&a.q+b.q<0)break;
    ++pairs;
    copy_n(a.c,a.l,c);copy_n(b.c,b.l,c+a.l);copy_n(a.h,a.l,curh);copy_n(b.h,b.l,curh+a.l);
    check(c,curh,a.l+b.l,a.d+b.d);
  }
}
void sweep(int h){
  vector<int> starts;
  for(int i=0;i<=n;i++)if(countp[i]>0)starts.push_back(i);
  sort(starts.begin(),starts.end(),[](int i,int j){return dscore[i][pick[i][0]]>dscore[j][pick[j][0]];});
  for(int i:starts){root=i;used[i]=true;c[0]=i;dfs(1,{},0,h);used[i]=false;if(stop)return;}
}
void solve(double until){
  deadline=until;
  int pass=0,scale=0;
  do{
    parts.clear();gain=0;best=order;win=base;
    degree=pass<3?6:4;slack=pass<3?5500:2600;
    setup(scale);if(sec()>deadline)break;
    for(int h=2;h<=5&&!stop;h++)sweep(h);
    if(!stop)mix(880);
    if(!stop&&gain==0){degree=min(4,degree);for(int i=0;i<=n;i++)countp[i]=min(degree,countp[i]);sweep(7);}
    if(gain>0){++found;order=best;base=win;cerr<<" step="<<moved<<":"<<(double)gain;}else ++scale;
    ++pass;
    if(scale>=4)break;
  }while(!stop&&sec()<deadline);
  cerr<<" passes="<<pass<<" improves="<<found<<" dfs="<<cnt<<" checked="<<checked<<" geo="<<good<<" feas="<<feas<<" pairs="<<pairs<<" candidates="<<allcand;
}
void test(){
  prep();
  if(n>8)abort();
  long long tests=0,ok=0;
  int y[N];iota(y,y+n+1,0);
  do{
    int k=0;Link d;
    int h[K];
    for(int i=0;i<=n;i++)if(y[i]!=i){c[k]=i;h[k]=y[i];d=d+arc[u[i]][v[y[i]]]-arc[u[i]][v[i]];k++;}
    if(k<2)continue;
    bool result=check(c,h,k,d,true);
    Seq z;int t=0;while(y[t]!=n&&z.size()<size_t(n)){z.push_back(v[y[t]]);t=y[t]+1;}
    bool actual=y[t]==n&&z.size()==size_t(n)&&eval(z).bill<=capB;
    if(result!=actual){cerr<<"Boolean mismatch";abort();}
    ++tests;ok+=result;
  }while(next_permutation(y,y+n+1));
  cerr<<" tests="<<tests<<" legal_nonid="<<ok;
}
}
int main(int argc,char**argv){
  using namespace eject;
  if(argc!=3)return 2;
  AstraTextReader in;if(!in.load()||!in.finish())return 2;
  order.resize(n);ifstream source(argv[1]);for(int&i:order){source>>i;--i;}
  base=eval(order);if(base.bill>capB)return 3;
  long double orig=utility(base);
  if(string(argv[2])=="test")test();else if(n>=3&&Q+base.arcs.gain>0)solve(atof(argv[2]));
  for(int i:order)cout<<i+1<<" ";cout<<"\n";
  cerr<<fixed<<setprecision(12)<<" initial="<<orig<<" final="<<utility(base)<<" change="<<(utility(base)-orig)<<" t="<<sec()<<"\n";
}
