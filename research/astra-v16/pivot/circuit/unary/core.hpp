#include "../../../src/io.hpp"
namespace bridge {
using namespace routing;
constexpr int N=Max+2,K=16;
using Row=array<double,N>;
static Row a[N],unary[N],price[N],chainV[N],acceptX[N],marg[N],node[N],bw[N],walk[N],travel[N];
static Seq ch[N];int k,from[N],nxt[N],owner[N],ix[N],need[N][K],len[K];
double cost[N][K][Max],H,T,den;
const double neg=-1.e80;
static inline double normX(double x){return log(max(x,1e-220));}
static inline double plusT(double x,double y){if(x<y)swap(x,y);return y<x-38*T?x:x+T*log1p(exp((y-x)/T));}
bool cover(){
 fill(from,from+n,-1);fill(nxt,nxt+n,n);
 int stamp[N]={};
 auto aug=[&](auto self,int x,int s)->bool{
   if(stamp[x]==s)return false;
   stamp[x]=s;
   for(int y:post[x])if(from[y]<0||self(self,from[y],s)){from[y]=x;return true;}
   return false;
 };
 for(int u:topo)aug(aug,u,u+1);
 for(int y:topo)if(from[y]>=0)nxt[from[y]]=y;
 k=0;
 for(int u:topo)if(from[u]<0){
   if(k==K)return false;
   for(int y=u;y<n;y=nxt[y]){ix[y]=ch[k].size();owner[y]=k;ch[k].push_back(y);}
   len[k]=ch[k].size();ch[k++].push_back(n);
 }
 return true;
}
void prepare(){
 H=Q+57000.*(n-1);den=H/(1000.*capB);
 Seq x(n);iota(x.begin(),x.end(),0);
 sort(x.begin(),x.end(),[&](int i,int j){I64 z=flip(job[i],job[j]);return z>0||(z==0&&i<j);});
 for(int u=0;u<n;u++){
   for(int y:pre[u])need[u][owner[y]]=max(need[u][owner[y]],ix[y]+1);
   int p=find(x.begin(),x.end(),u)-x.begin();
   for(int d:{-1,1}){
     vector<I64> v;
     for(int i=p+d;i>=0&&i<n;i+=d)v.push_back(abs(flip(job[u],job[x[i]])));
     sort(v.begin(),v.end());I64 acc=0;int t=p;
     for(auto z:v){acc+=z;t+=d;unary[t][u]=0.5*acc*den;}
   }
   for(int c=0;c<k;c++){
     double v=0;
     for(int j=0;j<len[c];j++)v+=max<I64>(0,-flip(job[u],job[ch[c][j]]));
     cost[u][c][0]=v*0.5*den;
     for(int j=0;j<len[c];j++){
       v+=flip(job[u],job[ch[c][j]]);
       cost[u][c][j+1]=v*0.5*den;
     }
   }
   for(int v=0;v<n;v++){
     travel[u][v]=(arc[u][v].gain-arc[u][v].risk*H/500000.)*.001;
     if(v==u||preds[u][v]||(succs[u]&preds[v]).any())travel[u][v]=neg;
   }
 }
}
double chain(){
 fill_n(chainV[n].begin(),n,neg);
 for(int t=n-1;t>=0;t--)for(int u=0;u<n;u++){
   double x=Lo[u]<=t&&t<=Hi[u]?chainV[t+1][nxt[u]]-price[t][u]-unary[t][u]:neg;
   chainV[t][u]=plusT(x,chainV[t+1][u]);
   acceptX[t][u]=(x<=neg/2?0:exp((x-chainV[t][u])/T));
 }
 Row prob={};for(int i=0;i<k;i++)prob[ch[i][0]]=1;
 for(int t=0;t<n;t++){
   Row tmp={};
   for(int u=0;u<n;u++){
     marg[t][u]=prob[u]*acceptX[t][u];
     tmp[u]+=prob[u]-marg[t][u];tmp[nxt[u]]+=marg[t][u];
   }
   prob=tmp;
 }
 double z=0;for(int i=0;i<k;i++)z+=chainV[0][ch[i][0]];return z;
}
}
