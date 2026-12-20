#include "eject_base.hpp"
namespace hinge {
using namespace eject;using eject::c;
int low[K],high[K],idx[K],e[K],p[K];
double upper[K][N],val[N][N];
int len;
double offset;
long long tested=0,complete=0,homes=0;
int closeg(int a,int b){return dl[a][b].gain;}
void dfs2(int t,double z,Link ds){
  if(timeout())return;
  ++tested;
  int prev=e[t-1];
  if(t==len){
    if(!possible[e[0]][prev]||z+val[e[0]][prev]<offset)return;
    ds=ds+dl[e[0]][prev];
    for(int j=0;j<len;j++){c[len+j]=e[j];curh[len+j]=e[(j+len-1)%len];}
    ++complete;check(c,curh,2*len,ds);
    return;
  }
  for(int x=low[t];x<=high[t];x++)if(z+val[x][prev]+upper[t][x]>=offset){
    e[t]=x;dfs2(t+1,z+val[x][prev],ds+dl[x][prev]);if(stop)return;
  }
}
void solveHome(const Edit& r,bool right){
  ++homes;len=r.l;int st=0;
  int l[K],h[K];
  for(int i=0;i<len;i++){
    int a=r.c[i];
    if(right){
      l[i]=a+1;h[i]=n;
      for(int j=0;j<len;j++)if(a<r.c[j])h[i]=min(h[i],r.c[j]-1);
    }else{
      l[i]=0;h[i]=a-1;
      for(int j=0;j<len;j++)if(a>r.c[j])l[i]=max(l[i],r.c[j]+1);
    }
    if(l[i]>h[i])return;
    if(h[i]-l[i]<h[st]-l[st])st=i;
  }
  for(int i=0;i<len;i++){
    int j=(st+i)%len;c[i]=r.c[j];curh[i]=r.h[j];low[i]=l[j];high[i]=h[j];
  }
  // Relax only the opposite ends of the ring. Compute maximum suffix replacements.
  for(int t=len-1;t>=0;t--)for(int x=low[t];x<=high[t];x++){
    int q=(t+1)%len;
    double b=-1.e14;
    for(int y=low[q];y<=high[q];y++)b=max(b,val[y][x]+(q?upper[q][y]:0));
    upper[t][x]=b;
  }
  double start=0;
  for(int i=0;i<len;i++)start+=val[c[i]][curh[i]];
  for(int x=low[0];x<=high[0];++x)if(start+upper[0][x]>=offset){
    e[0]=x;dfs2(1,start,r.d);if(stop)return;
  }
}
void solve2(double until){
  deadline=until;
  int pass=0,scale=0;
  do{
    parts.clear();gain=0;best=order;win=base;
    degree=5;slack=3500;
    setup(scale);
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)val[i][j]=possible[i][j]?(flat?(dl[i][j].gain-H*dl[i][j].risk/500000.):dscore[i][j]):-1.e14;
    if(sec()>deadline)break;
    for(int h=2;h<=6&&!stop;h++)sweep(h);
    sort(parts.begin(),parts.end(),[](const Edit&a,const Edit&b){if(a.q!=b.q)return a.q>b.q;if(a.l!=b.l)return a.l<b.l;return lexicographical_compare(a.c,a.c+a.l,b.c,b.c+b.l);});
    parts.erase(unique(parts.begin(),parts.end(),[](const Edit&a,const Edit&b){return a.l==b.l&&equal(a.c,a.c+a.l,b.c);}),parts.end());
    offset=flat?-1.e-7:-2400.;
    for(auto&r:parts){
      if(r.q<offset*.5)break;
      if(stop)break;solveHome(r,true);if(!stop)solveHome(r,false);
      if(gain>0&&homes>1800)break;
    }
    if(gain>0){++found;order=best;base=win;cerr<<" move="<<moved<<":"<<(double)gain;}else ++scale;
    ++pass;if(scale>=4)break;
  }while(!stop&&sec()<deadline);
  cerr<<" passes="<<pass<<" improves="<<found<<" dfs="<<cnt<<" checked="<<checked<<" geo="<<good<<" feas="<<feas<<" candidates="<<allcand<<" homes="<<homes<<" tested="<<tested<<" complete="<<complete;
}
}
int main(int argc,char**argv){
  using namespace eject;
  if(argc!=3)return 2;
  AstraTextReader in;if(!in.load()||!in.finish())return 2;
  order.resize(n);ifstream source(argv[1]);for(int&i:order){source>>i;--i;}
  base=eval(order);if(base.bill>capB)return 3;
  long double orig=utility(base);
  if(string(argv[2])=="test")test();else if(n>=3&&Q+base.arcs.gain>0)hinge::solve2(atof(argv[2]));
  for(int i:order)cout<<i+1<<" ";cout<<"\n";
  cerr<<fixed<<setprecision(12)<<" initial="<<orig<<" final="<<utility(base)<<" change="<<(utility(base)-orig)<<" t="<<sec()<<"\n";
}
