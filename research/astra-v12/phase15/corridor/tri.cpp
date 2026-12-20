// Joint triple projection, cross-arc and ordering-coupled fees.
// Initial degree prices and exact integer score enclosure from the project V14.
#include "pairkern.hpp"
namespace triangular {
using namespace pairdual;
constexpr int K=32;constexpr int MaxCell=1350000;
L cost[Max][Max+K],profit[Max][Max],pairVal[K][K];int req[Max][K],ib[K];
struct Fac{int a,b,c;L correction;};
vector<Fac> bonuses;L fixedPart,currentPair,bestPair,target,initial;long long states=0;int feasible=0,skipped=0,passes=0;
L estimate(){
 L sum=0;for(auto &g:grids){L z=pairDP(g);pairVal[g.a][g.b]=pairVal[g.b][g.a]=z;sum+=z;}
 return sum;
}
void init(const Sol&e){
 H=Q+e.arcs.gain;cover.build();k=cover.chains.size();if(k>K||H<10000)return;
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
 target=downward(Z(T)*e.arcs.gain,H)-T/500000*e.arcs.risk-upward(Z(T)*e.bill,capB);
 initial=AP.score-charge(cover.initialRemaining+fixedBill);
}
void train(int steps,double deadline){
 L bp[Max],bq[Max];double mp[Max]{},mq[Max]{},vp[Max]{},vq[Max]{};
 bestPair=inf;
 // Identical optimizer and initialization as V14 pair.cpp, restoring best prices.
 for(int it=0;it<steps&&(it==0||sec()<deadline);++it){
   L z=dual();if(z<target)throw logic_error("violated degree dual");
   if(z<bestPair){bestPair=z;copy_n(p,n,bp);copy_n(q,n,bq);}
   ++passes;
   double eta=double(T)*100000/H*.055/pow(1+it*.03,1.1);
   auto adjust=[&](L&x,double& m,double& v,int g){
      m=.84*m+.16*g;v=.96*v+.04*g*g;
      x=clamp(x+llround(eta*m/(sqrt(v)+.005)),-T*10,T*10);
   };
   for(int i=0;i<n;i++){
     adjust(p[i],mp[i],vp[i],go[i]-1);adjust(q[i],mq[i],vq[i],gi[i]-1);
   }
 }
 copy_n(bp,n,p);copy_n(bq,n,q);
 currentPair=dual();if(currentPair!=bestPair)throw logic_error("price restore");
 fixedPart=bestPair-estimate();
 int first=0;
 for(int a=0;a<k;a++){
   auto& C=cover.chains[a];ib[a]=first;first+=C.size()+1;
   for(int x=0;x<n;x++){
     L tokens=0;cost[x][ib[a]]=0;
     for(int j=0;j<int(C.size());j++){
       int v=C[j];tokens+=job[v].tok;
       cost[x][ib[a]+j+1]=charge(tokens*job[x].fee);
       if(cover.hardBefore(v,x))req[x][a]=j+1;
     }
   }
 }
 for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(cover.lane[x]!=cover.lane[y])profit[x][y]=reduced(x,y);
}
struct Node{L v[3];};
vector<Node> buffer;
L triple(int a,int b,int c){
 auto &A=cover.chains[a],&B=cover.chains[b],&C=cover.chains[c];
 int la=A.size(),lb=B.size(),lc=C.size(),da=(lb+1)*(lc+1),db=lc+1;
 int size=(la+1)*da,outside=n-la-lb-lc;
 states+=size;if(int(buffer.size())<size)buffer.resize(size);
 Node*F=buffer.data();F[0]={0,0,0};
 for(int i=0;i<=la;i++){
  int x=i?A[i-1]:n;
  for(int j=0;j<=lb;j++){
   int y=j?B[j-1]:n;
   for(int z=!(i+j);z<=lc;z++){
    int u=z?C[z-1]:n;
    int t=i+j+z-1;
    Node&f=F[i*da+j*db+z];f={-inf,-inf,-inf};
    if(i&&j>=req[x][b]&&z>=req[x][c]&&Hi[x]>=t&&Lo[x]<=t+outside){
      auto&s=(&f-da)->v;
      L v=max({s[0],s[1]+profit[y][x],s[2]+profit[u][x]});
      if(v>-inf/2)f.v[0]=v-cost[x][ib[b]+j]-cost[x][ib[c]+z];
    }
    if(j&&i>=req[y][a]&&z>=req[y][c]&&Hi[y]>=t&&Lo[y]<=t+outside){
      auto&s=(&f-db)->v;
      L v=max({s[0]+profit[x][y],s[1],s[2]+profit[u][y]});
      if(v>-inf/2)f.v[1]=v-cost[y][ib[a]+i]-cost[y][ib[c]+z];
    }
    if(z&&i>=req[u][a]&&j>=req[u][b]&&Hi[u]>=t&&Lo[u]<=t+outside){
      auto&s=(&f-1)->v;
      L v=max({s[0]+profit[x][u],s[1]+profit[y][u],s[2]});
      if(v>-inf/2)f.v[2]=v-cost[u][ib[a]+i]-cost[u][ib[b]+j];
    }
   }
  }
 }
 auto&last=F[size-1].v;L v=max({last[0],last[1],last[2]});
 if(v<=-inf/2)throw logic_error("triple infeasible");
 return v;
}
void enumerate(double deadline){
 for(int i=0;i<k;i++)for(int j=i+1;j<k;j++)for(int h=j+1;h<k;h++){
   if(sec()>deadline||(cover.chains[i].size()+1)*(cover.chains[j].size()+1)*(cover.chains[h].size()+1)>MaxCell){skipped++;continue;}
   L v=triple(i,j,h),cor=pairVal[i][j]+pairVal[i][h]+pairVal[j][h]-v;
   if(cor<0)throw logic_error("triple negative correction");
   if(cor>0)bonuses.push_back({i,j,h,cor});
   ++feasible;
 }
}
struct Packing {L value;vector<long long> weights;};
constexpr L scale=100000000LL;
Packing packGreedy(){
 sort(bonuses.begin(),bonuses.end(),[](const Fac&a,const Fac&b){return a.correction>b.correction;});
 int rem[K][K]={};vector<L> wt;L res=0;
 for(auto &f:bonuses){
   int &x=rem[f.a][f.b],&y=rem[f.b][f.c],&z=rem[f.a][f.c];
   if(x||y||z){wt.push_back(0);continue;}
   x=y=z=1;wt.push_back(scale);res+=f.correction;
 }
 return {res,wt};
}
// Packing has a feasible all-zero basis. A sparse-support tableau is only a
// proposal. The returned bound is recertified on the integer [0,scale] grid.
Packing packFraction(double deadline){
 int N=bonuses.size(),M=grids.size();
 if(!N||N>1100||M>265)return {0,{}};
 int d=N+1;vector<double>A(size_t(M+1)*d);vector<int>R(M),C(N);auto ix=[&](int i,int j)->double&{return A[i*d+j];};
 for(int i=0;i<M;i++){R[i]=N+i;ix(i,N)=1.0;}
 for(int j=0;j<N;j++){
    C[j]=j;auto&f=bonuses[j];ix(M,j)=-double(f.correction);
    ix(cover.index[f.a][f.b],j)=ix(cover.index[f.b][f.c],j)=ix(cover.index[f.a][f.c],j)=1;
 }
 for(int it=0;it<3000&&sec()<deadline;it++){
   int j=-1;for(int u=0;u<N;u++)if(ix(M,u)<-1e-7&&(j<0||ix(M,u)<ix(M,j)))j=u;
   if(j<0)break;
   int i=-1;for(int v=0;v<M;v++)if(ix(v,j)>1e-10&&(i<0||ix(v,N)/ix(v,j)<ix(i,N)/ix(i,j)))i=v;
   if(i<0)break;
   double factor=1./ix(i,j);
   for(int h=0;h<=N;h++)if(h!=j)ix(i,h)*=factor;
   ix(i,j)=factor;
   for(int v=0;v<=M;v++)if(v!=i&&abs(ix(v,j))>1e-14){
      double mul=ix(v,j);ix(v,j)=0;
      for(int h=0;h<=N;h++)ix(v,h)-=mul*ix(i,h);
   }
   swap(R[i],C[j]);
 }
 vector<L> rem(M,scale),wt(N);Z obj=0;
 for(int i=0;i<M;i++)if(R[i]<N&&isfinite(ix(i,N))){
   int u=R[i];auto&f=bonuses[u];L &x=rem[cover.index[f.a][f.b]],&y=rem[cover.index[f.a][f.c]],&z=rem[cover.index[f.b][f.c]];
   L take=min({L(floor(scale*clamp(ix(i,N),0.,1.))),x,y,z});x-=take;y-=take;z-=take;wt[u]=take;obj+=Z(take)*f.correction;
 }
 return {L(obj/scale),wt};
}
int mainTri(int argc,char**argv){
 if(argc<2)return 2;AstraTextReader input;if(!input.load()||!input.finish())return 2;
 ifstream src(argv[1]);Seq path;int u;while(src>>u)path.push_back(u-1);Sol sol=eval(path);if(sol.bill>capB)return 2;
 init(sol);if(H<10000||k>K)return 3;
 double limit=argc>3?atof(argv[3]):3.95;
 train(argc>2?max(1,atoi(argv[2])):400,limit*.65);
 double start=sec();enumerate(limit-.08);double after=sec();auto g=packGreedy();auto f=packFraction(limit-.03);
 L top=bestPair-max(g.value,f.value);if(top<target)throw logic_error("violated bound");
 if(argc>4){
   ofstream out(argv[4]);out<<k<<" "<<n<<" "<<H<<" "<<bestPair<<" "<<top<<"\n";
   for(int j=0;j<n;j++)out<<cover.lane[j]<<" "<<cover.offset[j]<<" "<<p[j]<<" "<<q[j]<<"\n";
   for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)out<<a<<" "<<b<<" "<<pairVal[a][b]<<"\n";
   for(size_t i=0;i<bonuses.size();i++){
     auto&b=bonuses[i];out<<b.a<<" "<<b.b<<" "<<b.c<<" "<<b.correction<<" "<<g.weights[i]<<" "<<(f.weights.empty()?0:f.weights[i])<<"\n";
   }
 }
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(14)<<"{\"n\":"<<n<<",\"width\":"<<k<<",\"passes\":"<<passes<<",\"H\":"<<H<<",\"target\":"<<target<<",\"targetPair\":"<<bestPair<<",\"targetTriple\":"<<top<<",\"greedy\":"<<g.value<<",\"frac\":"<<f.value<<",\"triples\":"<<feasible<<",\"skipped\":"<<skipped<<",\"bonuses\":"<<bonuses.size()<<",\"states\":"<<states<<",\"ap_upper\":"<<exact::show(exact::ub(H,initial))<<",\"pair_upper\":"<<exact::show(exact::ub(H,bestPair))<<",\"triple_upper\":"<<exact::show(exact::ub(H,top))<<",\"train\":"<<start<<",\"tripSec\":"<<(after-start)<<",\"sec\":"<<sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<"}\n";
 return 0;
}
}
#ifndef TRI_NO_MAIN
int main(int argc,char**argv){return triangular::mainTri(argc,argv);}
#endif
