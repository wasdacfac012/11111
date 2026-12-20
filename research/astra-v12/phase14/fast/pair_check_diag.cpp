// Lagrange degree prices on two-chain projections. Offline upper bound only.
#define main previous_bound_ignored
#include "../../old/AstraJoint.cpp"
#undef main
#include "../../phase12/chain_pair_budget.hpp"
#include <sys/resource.h>
namespace pairdual{
using namespace routing;
chainpair::Model cover;
int H,k;L p[Max],q[Max],w[Max][Max];int go[Max],gi[Max];
L charge(L c){return downward(Z(T)*min(c,capB),capB);}
struct Grid{
 int a,b,x,y,width;vector<L>A,B;vector<unsigned char> can;
 Grid(int i,int j):a(i),b(j){
   auto&u=cover.chains[a];auto&v=cover.chains[b];x=u.size();y=v.size();width=y+1;
   can.resize((x+1)*(y+1));A.resize(can.size());B.resize(can.size());
   VL p1(x+1),p2(y+1);for(int i=0;i<x;i++)p1[i+1]=p1[i]+job[u[i]].tok;
   for(int j=0;j<y;j++)p2[j+1]=p2[j]+job[v[j]].tok;
   vector<int> na(x),nb(y);
   for(int i=0;i<x;i++)for(int j=0;j<y;j++){
     if(cover.hardBefore(v[j],u[i]))na[i]=j+1;
     if(cover.hardBefore(u[i],v[j]))nb[j]=i+1;
   }
   for(int i=0;i<=x;i++)for(int j=0;j<=y;j++){
      int t=i+j-1,h=i*width+j,z=t+n-x-y;
      if(i&&na[i-1]<=j&&Lo[u[i-1]]<=z&&Hi[u[i-1]]>=t){can[h]|=1;A[h]=charge(p2[j]*job[u[i-1]].fee);}
      if(j&&nb[j-1]<=i&&Lo[v[j-1]]<=z&&Hi[v[j-1]]>=t){can[h]|=2;B[h]=charge(p1[i]*job[v[j-1]].fee);}
   }
 }
};
vector<Grid> grids;
L X[64000],Y[64000];unsigned char prevX[64000],prevY[64000];
L reduced(int i,int j){return max<L>(0,w[i][j]-p[i]-q[j]);}
void use(int i,int j){++go[i];++gi[j];}
L pairDP(Grid&g){
 auto&u=cover.chains[g.a];auto&v=cover.chains[g.b];
 X[0]=Y[0]=0;
 for(int i=0;i<=g.x;i++)for(int j=!i;j<=g.y;j++){
    int h=i*g.width+j;X[h]=Y[h]=-inf;
    if(g.can[h]&1){
       int f=h-g.width;L z=j?reduced(v[j-1],u[i-1]):0;
       bool cross=Y[f]>-inf&&Y[f]+z>X[f];
       if(cross||X[f]>-inf)X[h]=(cross?Y[f]+z:X[f])-g.A[h];
       prevX[h]=cross;
    }
    if(g.can[h]&2){
       int f=h-1;L z=i?reduced(u[i-1],v[j-1]):0;
       bool cross=X[f]>-inf&&X[f]+z>Y[f];
       if(cross||Y[f]>-inf)Y[h]=(cross?X[f]+z:Y[f])-g.B[h];
       prevY[h]=cross;
    }
 }
 int i=g.x,j=g.y,h=i*g.width+j;bool onX=X[h]>=Y[h];L res=max(X[h],Y[h]);
 if(res<=-inf)throw logic_error("projection");
 while(i||j){
    int h=i*g.width+j;
    if(onX){
       if(prevX[h]){if(j&&reduced(v[j-1],u[i-1]))use(v[j-1],u[i-1]);onX=false;}
       --i;
    }else{
       if(prevY[h]){if(i&&reduced(u[i-1],v[j-1]))use(u[i-1],v[j-1]);onX=true;}
       --j;
    }
 }
 return res;
}
L chargeBase;
L dual(){
 fill_n(go,n,0);fill_n(gi,n,0);
 L res=-chargeBase;int s=-1,t=-1;
 for(int i=0;i<n;i++){
    res+=p[i]+q[i];if(!Lo[i]&&(s==-1||q[i]<q[s]))s=i;
    if(Hi[i]==n-1&&(t==-1||p[i]<p[t]))t=i;
 }
 res-=q[s]+p[t];++gi[s];++go[t];
 for(auto&a:cover.chains)for(size_t i=1;i<a.size();i++){
  int u=a[i-1],v=a[i];L z=reduced(u,v);if(z){res+=z;use(u,v);}
 }
 for(auto &g:grids)res+=pairDP(g);
 return res;
}
int run(int ac,char**av){
 AstraTextReader input;if(!input.load()||!input.finish()||ac<2)return 2;
 ifstream f(av[1]);Seq path(n);for(int&i:path){if(!(f>>i)||i<1||i>n)return 2;--i;}
 auto e=eval(path);if(e.bill>capB)return 2;
 H=Q+e.arcs.gain;
 if(H<10000)return 3;
 cover.build();k=cover.chains.size();if(k>32)return 3;
    cerr<<"COVER";
    for(auto&a:cover.chains){cerr<<" "<<a.size();for(int i:a)cerr<<" "<<i;}
    cerr<<'\n'<<"WINDOW";
    for(int i=0;i<n;i++)cerr<<" "<<Lo[i]<<" "<<Hi[i];
    cerr<<'\n';
    
 L inside=fixedBill;
 for(int a=0;a<k;a++){
  inside+=cover.within[a][0];
  for(int b=a+1;b<k;b++)grids.emplace_back(a,b);
 }
 chargeBase=charge(inside);
 Match AP(n+1);
 for(int i=0;i<n;i++){
  if(!Lo[i])AP.w[n][i]=0;
  if(Hi[i]==n-1)AP.w[i][n]=0;
  for(int j=0;j<n;j++){
    w[i][j]=-inf;
    if(i==j||preds[i][j]||(succs[i]&preds[j]).any()||max(Lo[i]+1,Lo[j])>min(Hi[i]+1,Hi[j]))continue;
    w[i][j]=AP.w[i][j]=upward(Z(T)*arc[i][j].gain,H)-(T/500000)*arc[i][j].risk;
  }
 }
 AP.solve();
 for(int i=0;i<n;i++){p[i]=-AP.u[i];q[i]=-AP.v[i];}
 int steps=ac>2?stoi(av[2]):300;double limit=ac>3?stod(av[3]):2.65;
 L target=downward(Z(T)*e.arcs.gain,H)-T/500000*e.arcs.risk-upward(Z(T)*e.bill,capB);
 L upper=inf,first=0;double mp[Max]{},mq[Max]{},vp[Max]{},vq[Max]{};
 int done=0,at=-1;
 for(int it=0;it<steps&&(it==0||sec()<limit);++it){
   L z=dual();if(it==0)first=z;
    cerr<<"STEP "<<it<<" "<<z;
    if(it==0||it==1||it==17||it==199||it==399){
      for(int i=0;i<n;i++)cerr<<" "<<p[i];
      for(int i=0;i<n;i++)cerr<<" "<<q[i];
    }
    cerr<<'\n';
    
   if(z<target)throw logic_error("violated dual");
   if(z<upper)upper=z,at=it;
   ++done;
   double eta=double(T)*100000/H*.055/pow(1+it*.03,1.1);
   auto adjust=[&](L&x,double& m,double& v,int g){
      m=.84*m+.16*g;v=.96*v+.04*g*g;
      x=clamp(x+llround(eta*m/(sqrt(v)+.005)),-T*10,T*10);
   };
   for(int i=0;i<n;i++){
     adjust(p[i],mp[i],vp[i],go[i]-1);adjust(q[i],mq[i],vq[i],gi[i]-1);
   }
 }
 L independent=AP.score-charge(cover.initialRemaining+fixedBill);
 L best=min(upper,independent);
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(13)<<"{\"n\":"<<n<<",\"width\":"<<k<<",\"passes\":"<<done<<",\"at\":"<<at<<",\"H\":"<<H<<",\"target\":"<<target<<",\"ap_only\":"<<independent<<",\"first\":"<<first<<",\"dual\":"<<upper<<",\"ap_upper\":"<<exact::show(exact::ub(H,independent))<<",\"pair_upper\":"<<exact::show(exact::ub(H,upper))<<",\"best_upper\":"<<exact::show(exact::ub(H,best))<<",\"sec\":"<<sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<"}\n";return 0;
}
}
int main(int c,char**v){return pairdual::run(c,v);}
