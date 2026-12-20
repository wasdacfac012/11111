// Projection-price consensus through every third chain. Offline proof calculator.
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
L chargeBase;
}
namespace third {
using namespace pairdual;
static constexpr int K=16;
unsigned short lo[Max][K], hi[Max][K],mid[Max][K];
int len[K],lane[Max];
L P[Max][K],Qq[Max][K],G[Max][K],J[Max][K],wr[Max][Max];
struct Edge3{int i,j;unsigned short low[K],high[K];};
vector<Edge3> arcs;
struct Adam{
 double m=0,v=0;
 void take(L &x,double grad,double eta){
   m=.85*m+.15*grad;v=.97*v+.03*grad*grad;
   x=clamp(x+llround(eta*m/(sqrt(v)+.005)),-1000000000LL,1000000000LL);
 }
};
Adam gp[Max][K],gq[Max][K],pp[Max],qq[Max];
bool selected[Max][Max];
void pick(int i,int j){use(i,j);selected[i][j]=true;}
L anchor(int i,int b,int t){
 return (P[i][b]+Qq[i][b])*(t-mid[i][b]);
}
L gridPass(Grid&g){
 auto&u=cover.chains[g.a];auto&v=cover.chains[g.b];
 X[0]=Y[0]=0;
 for(int i=0;i<=g.x;i++)for(int j=!i;j<=g.y;j++){
    int h=i*g.width+j;X[h]=Y[h]=-inf;
    if(g.can[h]&1){
       int f=h-g.width;L z=j?wr[v[j-1]][u[i-1]]:0;
       bool cross=Y[f]>-inf&&Y[f]+z>X[f];
       if(cross||X[f]>-inf)X[h]=(cross?Y[f]+z:X[f])-g.A[h]+anchor(u[i-1],g.b,j);
       prevX[h]=cross;
    }
    if(g.can[h]&2){
       int f=h-1;L z=i?wr[u[i-1]][v[j-1]]:0;
       bool cross=X[f]>-inf&&X[f]+z>Y[f];
       if(cross||Y[f]>-inf)Y[h]=(cross?X[f]+z:Y[f])-g.B[h]+anchor(v[j-1],g.a,i);
       prevY[h]=cross;
    }
 }
 int i=g.x,j=g.y,h=i*g.width+j;bool onX=X[h]>=Y[h];L res=max(X[h],Y[h]);
 if(res<=-inf)throw logic_error("projection");
 while(i||j){
    int h=i*g.width+j;
    if(onX){
       int a=u[i-1],b=g.b;
       G[a][b]-=j-mid[a][b];J[a][b]-=j-mid[a][b];
       if(prevX[h]){if(j&&wr[v[j-1]][u[i-1]])pick(v[j-1],u[i-1]);onX=false;}
       --i;
    }else{
       int a=v[j-1],b=g.a;
       G[a][b]-=i-mid[a][b];J[a][b]-=i-mid[a][b];
       if(prevY[h]){if(i&&wr[u[i-1]][v[j-1]])pick(u[i-1],v[j-1]);onX=true;}
       --j;
    }
 }
 return res;
}
L bound(){
 memset(selected,0,sizeof(selected));memset(G,0,sizeof(G));memset(J,0,sizeof(J));
 fill_n(go,n,0);fill_n(gi,n,0);
 L res=-chargeBase;
 int s=-1,t=-1;L maxs=-inf,maxt=-inf;
 L u[Max],v[Max];
 for(int i=0;i<n;i++){
    u[i]=-p[i];v[i]=-q[i];
    L a=-q[i],d=-p[i];
    for(int b=0;b<k;b++){
      u[i]+=P[i][b]*mid[i][b];v[i]+=Qq[i][b]*mid[i][b];
      a+=Qq[i][b]*mid[i][b];d-=P[i][b]*(len[b]-mid[i][b]);
    }
    res+=p[i]+q[i];
    if(!Lo[i]&&maxs<a)maxs=a,s=i;
    if(Hi[i]==n-1&&maxt<d)maxt=d,t=i;
 }
 res+=maxs+maxt;++gi[s];++go[t];assert(s!=-1&&t!=-1);
 for(int b=0;b<k;b++){
   J[s][b]-=mid[s][b];G[t][b]+=len[b]-mid[t][b];
 }
 for(auto const&e:arcs){
   int i=e.i,j=e.j;
   L z=w[i][j]+u[i]+v[j]-Qq[j][lane[i]];
   for(int b=0;b<k;b++){
      L d=P[i][b]+Qq[j][b];
      z-=d*(d>=0?e.low[b]:e.high[b]);
   }
   wr[i][j]=max(0LL,z);
 }
 for(auto&a:cover.chains)for(size_t x=1;x<a.size();x++){
  int i=a[x-1],j=a[x];L z=wr[i][j];if(z){res+=z;pick(i,j);}
 }
 for(auto &g:grids)res+=gridPass(g);
 for(auto const&e:arcs){
   int i=e.i,j=e.j;
   if(!wr[i][j]||!go[i]||!gi[j])continue;
   // This test is refined by tracking actual selected events in selected[][] below.
   if(!selected[i][j]) continue;
   for(int b=0;b<k;b++){
      L d=P[i][b]+Qq[j][b];
      int z=(d>0?e.low[b]:d<0?e.high[b]:(e.low[b]+e.high[b])/2);
      G[i][b]+=z-mid[i][b];J[j][b]+=z+(b==lane[i])-mid[j][b];
   }
 }
 return res;
}
int run3(int argc,char**av){
 AstraTextReader input;if(!input.load()||!input.finish()||argc<2)return 2;
 ifstream f(av[1]);Seq path(n);for(int&i:path){if(!(f>>i)||i<1||i>n)return 2;--i;}
 auto e=eval(path);if(e.bill>capB)return 2;
 H=Q+e.arcs.gain;
 if(H<10000)return 3;
 cover.build();k=cover.chains.size();if(k>K)return 3;
 L inside=fixedBill;
 for(int a=0;a<k;a++){
  len[a]=cover.chains[a].size();
  inside+=cover.within[a][0];
  for(int b=a+1;b<k;b++)grids.emplace_back(a,b);
 }
 chargeBase=charge(inside);
 for(int i=0;i<n;i++){
   lane[i]=cover.lane[i];
   for(int b=0;b<k;b++){
     lo[i][b]=0;hi[i][b]=len[b];
     if(lane[i]==b)lo[i][b]=hi[i][b]=cover.offset[i];
     else for(int z=0;z<len[b];z++){
       int l=cover.chains[b][z];
       if(cover.hardBefore(l,i))lo[i][b]=z+1;
       if(cover.hardBefore(i,l))hi[i][b]=min<int>(hi[i][b],z);
     }
     assert(lo[i][b]<=hi[i][b]);mid[i][b]=(lo[i][b]+hi[i][b])/2;
   }
 }
 Match AP(n+1);
 for(int i=0;i<n;i++){
  if(!Lo[i])AP.w[n][i]=0;
  if(Hi[i]==n-1)AP.w[i][n]=0;
  for(int j=0;j<n;j++){
    w[i][j]=-inf;
    if(i==j||preds[i][j]||(succs[i]&preds[j]).any()||max(Lo[i]+1,Lo[j])>min(Hi[i]+1,Hi[j]))continue;
    Edge3 z{};z.i=i;z.j=j;bool ok=true;
    int lx=0,hx=0;
    for(int b=0;b<k;b++){
      int delta=lane[i]==b;
      int a=max<int>(lo[i][b],lo[j][b]-delta),d=min<int>(hi[i][b],hi[j][b]-delta);
      if(a>d){ok=false;break;}
      z.low[b]=a;z.high[b]=d;lx+=a;hx+=d;
    }
    if(!ok||max({Lo[i],Lo[j]-1,lx})>min({Hi[i],Hi[j]-1,hx}))continue;
    arcs.push_back(z);
    w[i][j]=AP.w[i][j]=upward(Z(T)*arc[i][j].gain,H)-(T/500000)*arc[i][j].risk;
  }
 }
 AP.solve();
 for(int i=0;i<n;i++){p[i]=-AP.u[i];q[i]=-AP.v[i];}
 int steps=argc>2?stoi(av[2]):500;double limit=argc>3?stod(av[3]):3.;
 L target=downward(Z(T)*e.arcs.gain,H)-T/500000*e.arcs.risk-upward(Z(T)*e.bill,capB);
 L best=inf;int done=0,at=-1;
 for(int it=0;it<steps&&(it==0||sec()<limit);++it){
   L z=bound();
   if(z<target)throw logic_error("invalid");
   if(z<best)best=z,at=it;
   ++done;
   if(it%100==0||it==steps-1)cerr<<it<<" "<<exact::show(exact::ub(H,z))<<" "<<exact::show(exact::ub(H,best))<<" "<<sec()<<"\n";
   double eta=double(T)*100000/H*.055/pow(1+it*.03,1.1);
   for(int i=0;i<n;i++){
     pp[i].take(p[i],go[i]-1,eta);qq[i].take(q[i],gi[i]-1,eta);
     if(it<30)continue;
     for(int b=0;b<k;b++)if(b!=lane[i]&&hi[i][b]!=lo[i][b]){
       double size=max(1,len[b]/2);
       double rate=eta/(size*max(k,1));
       gp[i][b].take(P[i][b],G[i][b]/size,rate);
       gq[i][b].take(Qq[i][b],J[i][b]/size,rate);
     }
   }
 }
 cout<<"{\"n\":"<<n<<",\"width\":"<<k<<",\"arcs\":"<<arcs.size()<<",\"passes\":"<<done<<",\"at\":"<<at<<",\"H\":"<<H<<",\"target\":"<<target<<",\"val\":"<<best<<",\"upper\":"<<exact::show(exact::ub(H,best))<<",\"sec\":"<<sec()<<"}\n";return 0;
}
}
int main(int c,char**v){return third::run3(c,v);}
