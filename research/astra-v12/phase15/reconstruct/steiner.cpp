// V15 Steiner chain triple partition. Pair scaffolding from phase14/fast/pair.cpp.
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
}
namespace steiner {
using namespace pairdual;
constexpr int K=15;
L R[Max][Max];
int occ[K],idx[K];
double chosenOut[Max],chosenIn[Max];
struct Node {int h;unsigned short a,b,c,can;};
struct V{L v[3];unsigned char prev[3];};
vector<V> val;
int mxnodes=0;
long long nodes,totalCells;
struct Factor{
 array<int,3> lane,size,stride;
 vector<Node> cells;
 vector<int> members[3];
 vector<L> tokens[3];
 int dims,full;
 Factor(array<int,3> set):lane(set){
  dims=0;full=1;
  for(int d=0;d<3;d++){
   members[d].push_back(n);
   int a=lane[d];stride[d]=full;
   tokens[d].push_back(0);
   if(a<k){
    ++occ[a];++dims;
    for(int i:cover.chains[a]){
     members[d].push_back(i);tokens[d].push_back(tokens[d].back()+job[i].tok);
    }
   }
   size[d]=members[d].size()-1;
   full*=size[d]+1;
  }
  if(full>2000000)throw length_error("factor size");
  mxnodes=max(mxnodes,full);
  totalCells+=full;
  int outside=n-size[0]-size[1]-size[2];
  int need[Max][3]{};
  for(int i=0;i<n;i++)for(int d=0;d<3;d++)for(int t=1;t<=size[d];t++){
    int j=members[d][t];
    if(i!=j&&cover.hardBefore(j,i))need[i][d]=t;
  }
  vector<char> reachable(full,0);reachable[0]=1;
  int h=0;
  for(int c=0;c<=size[2];c++)for(int b=0;b<=size[1];b++)for(int a=0;a<=size[0];a++,++h){
    if(!h)continue;int x[3]={a,b,c};int rank=a+b+c-1;
    unsigned short can=0;
    for(int d=0;d<3;d++)if(x[d]&&reachable[h-stride[d]]){
      int i=members[d][x[d]];
      if(a<need[i][0]||b<need[i][1]||c<need[i][2]||Hi[i]<rank||Lo[i]>rank+outside)continue;
      can|=1<<d;
    }
    if(can){
      reachable[h]=1;cells.push_back({h,(unsigned short)a,(unsigned short)b,(unsigned short)c,can});
      if(++nodes>5000000)throw length_error("table size");
    }
  }
  assert(reachable[full-1]&&h==full);
 }
 L run(){
   val[0]={{0,0,0},{0,0,0}};
   for(Node const&s:cells){
    const int x[3]={s.a,s.b,s.c};
    const int u[3]={members[0][s.a],members[1][s.b],members[2][s.c]};
    L o[3]={tokens[0][s.a],tokens[1][s.b],tokens[2][s.c]};
    L total=o[0]+o[1]+o[2];
    V&cur=val[s.h];cur.v[0]=cur.v[1]=cur.v[2]=-inf;
    for(int d=0;d<3;d++)if(s.can>>d&1){
      int t=u[d],last=members[d][x[d]-1];
      L add=charge((total-o[d])*job[t].fee);
      V&prev=val[s.h-stride[d]];
      L p0=prev.v[0]+R[d==0?last:u[0]][t],p1=prev.v[1]+R[d==1?last:u[1]][t],p2=prev.v[2]+R[d==2?last:u[2]][t];
      L z=max({p0,p1,p2});cur.v[d]=z-add;
      cur.prev[d]=p0==z?0:p1==z?1:2;
    }
   }
   int h=full-1,d=max_element(val[h].v,val[h].v+3)-val[h].v;
   L res=val[h].v[d];int x[3]={size[0],size[1],size[2]};
   while(h){
     int j=members[d][x[d]--],prev=val[h].prev[d];
     h-=stride[d];
     if(h){
       int i=members[prev][x[prev]];
       if(R[i][j]){
         double share=prev==d?1./occ[lane[d]]:1.;
         chosenOut[i]+=share;chosenIn[j]+=share;
       }
     }
     d=prev;
   }
   return res;
 }
};
vector<Factor> factors;
void cover3(unsigned seed){
 int m=k<=3?3:k<=7?7:k<=13?13:15;
 iota(idx,idx+m,0);if(seed){mt19937 rng(seed);shuffle(idx,idx+m,rng);}
 int check[K][K]{};
 auto add=[&](int i,int j,int a){
    array<int,3> group{idx[i],idx[j],idx[a]};sort(group.begin(),group.end());
    for(int e:group)for(int h:group)if(e<h&&h<k)++check[e][h];
    if(group[1]<k)factors.emplace_back(group);
 };
 if(m==13)for(int i=0;i<13;i++){add(i,(i+1)%13,(i+4)%13);add(i,(i+2)%13,(i+7)%13);}
 else for(int x=1;x<=m;x++)for(int y=x+1;y<=m;y++)if((x^y)>y)add(x-1,y-1,(x^y)-1);
 for(int i=0;i<k;i++)for(int j=i+1;j<k;j++)assert(check[i][j]==1);
 val.resize(mxnodes);
}
L sweep(){
 fill_n(chosenOut,n,0.);fill_n(chosenIn,n,0.);
 L z=-chargeBase;int s=-1,t=-1;
 for(int i=0;i<n;i++){
    z+=p[i]+q[i];if(!Lo[i]&&(s==-1||q[i]<q[s]))s=i;
    if(Hi[i]==n-1&&(t==-1||p[i]<p[t]))t=i;
    for(int j=0;j<n;j++){
      L a=reduced(i,j); int d=cover.lane[i]==cover.lane[j]?occ[cover.lane[i]]:1;
      R[i][j]=(a+d-1)/d;
    }
 }
 z-=q[s]+p[t];chosenOut[t]++;chosenIn[s]++;
 for(auto &f:factors)z+=f.run();
 return z;
}
struct A{
 double m=0,v=0;
 void take(L &x,double g,double eta){
   m=.84*m+.16*g;v=.96*v+.04*g*g;
   x=clamp(x+llround(eta*m/(sqrt(v)+.005)),-T*10,T*10);
 }
} ap[Max],aq[Max];
int work(int ac,char**av){
 AstraTextReader input;if(!input.load()||!input.finish()||ac<2)return 2;
 ifstream f(av[1]);Seq path(n);for(int&i:path){if(!(f>>i)||i<1||i>n)return 2;--i;}
 auto e=eval(path);if(e.bill>capB)return 2;
 H=Q+e.arcs.gain;if(H<10000)return 3;
 cover.build();k=cover.chains.size();if(k>K||k<2)return 3;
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
 int steps=ac>2?stoi(av[2]):100;double limit=ac>3?stod(av[3]):3.3;
 unsigned seed=ac>4?stoul(av[4]):0;
 int pre=ac>5?stoi(av[5]):300;
 L target=downward(Z(T)*e.arcs.gain,H)-T/500000*e.arcs.risk-upward(Z(T)*e.bill,capB);
 L upper=inf,bestpair=inf,pair0=inf;int done=0,at=-1;
 for(int it=0;it<pre;it++){
  L z=dual();bestpair=min(bestpair,z);
  double eta=double(T)*100000/H*.055/pow(1+it*.03,1.1);
  for(int i=0;i<n;i++){ap[i].take(p[i],go[i]-1,eta);aq[i].take(q[i],gi[i]-1,eta);}
 }
 pair0=dual();
 cover3(seed);
 L first=0;
 for(int it=0;it<steps&&(it==0||sec()<limit);++it){
   L z=sweep();if(it==0)first=z;
   if(z<target)throw logic_error("violated dual");
   if(z<upper)upper=z,at=it;
   ++done;
   if(it%30==0)cerr<<"iteration "<<it<<" "<<exact::show(exact::ub(H,z))<<" "<<sec()<<"\n";
   double eta=double(T)*100000/H*.055/pow(1+(it+min(80,pre))*.03,1.1);
   for(int i=0;i<n;i++){
      ap[i].take(p[i],chosenOut[i]-1,eta);aq[i].take(q[i],chosenIn[i]-1,eta);
   }
 }
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cout<<setprecision(13)<<"{\"n\":"<<n<<",\"width\":"<<k<<",\"passes\":"<<done<<",\"at\":"<<at<<",\"H\":"<<H<<",\"target\":"<<target<<",\"val\":"<<upper<<",\"pair0\":"<<exact::show(exact::ub(H,pair0))<<",\"first\":"<<exact::show(exact::ub(H,first))<<",\"upper\":"<<exact::show(exact::ub(H,upper))<<",\"cells\":"<<totalCells<<",\"nodes\":"<<nodes<<",\"factors\":"<<factors.size()<<",\"sec\":"<<sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<"}\n";return 0;
}
}
int main(int n,char**p){try{return steiner::work(n,p);}catch(length_error&e){cerr<<e.what()<<"\n";return 3;}}
