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
// Insert within namespace bridge after prepare, before chain.
// Mode 0: new convex position table, 1: exact discrete chain convolution.
namespace conditional {
using Progress=array<unsigned short,K>;
using Deltas=array<double,K>;
constexpr int R=Max+K;
static double surcharge[Max][R],group[R][R],flatClaim[Max],neutralV[N][N];
static I64 discrete[Max][Max];
static int offset[K],low[Max],high[Max];
struct Seg { I64 a; int m; };
static bool lessSeg(const Seg& x,const Seg& y){return x.a*y.m<y.a*x.m;}
bool build(bool exact=false){
    int w=0;
    for(int c=0;c<k;c++){offset[c]=w;w+=len[c]+1;}
    for(int u=0;u<n;u++){
       I64 start=0,fixed=0;
       int left=0,total=0;
       vector<Seg> all;
       I64 d[Max]={},z[Max];
       for(int c=0;c<k;c++){
          int lo=0,hi=len[c],o=offset[c];
          I64 x[Max],v=0;
          for(int j=0;j<len[c];j++){
             int a=ch[c][j];
             v+=max<I64>(0,-flip(job[u],job[a]));
             if(a==u)lo=max(lo,j),hi=min(hi,j);
             if(preds[u][a]||Hi[a]<Lo[u])lo=max(lo,j+1);
             if(succs[u][a]||Lo[a]>Hi[u])hi=min(hi,j);
          }
          if(lo>hi)return false;
          x[0]=v;
          for(int j=0;j<len[c];j++)x[j+1]=x[j]+flip(job[u],job[ch[c][j]]);
          start+=x[lo];left+=lo;
          I64 mi=*min_element(x+lo,x+hi+1),h=x[hi];
          fixed+=mi;
          for(int j=len[c];j>=0;j--){
             if(j>=lo&&j<hi)h=min(h,x[j]);
             surcharge[u][o+j]=double(h-mi)*(.5*den);
          }
          if(exact){
              int size=hi-lo;
              fill_n(z,total+size+1,INF);
              for(int j=0;j<=total;j++)for(int f=0;f<=size;f++)
                  z[j+f]=min(z[j+f],d[j]+x[lo+f]);
              total+=size;copy_n(z,total+1,d);
          }else{
              int b=all.size();
              for(int j=lo;j<hi;j++){
                 Seg slope{x[j+1]-x[j],1};
                 while(int(all.size())>b&&lessSeg(slope,all.back())){
                    slope.a+=all.back().a;slope.m+=all.back().m;all.pop_back();
                 }
                 all.push_back(slope);
              }
              total+=hi-lo;
          }
       }
       flatClaim[u]=fixed*(.5*den);low[u]=left;high[u]=left+total;
       if(left>Hi[u]||left+total<Lo[u])return false;
       if(exact){
           for(int j=0;j<=total;j++)discrete[left+j][u]=d[j];
       }else{
           sort(all.begin(),all.end(),lessSeg);
           int pos=left;discrete[pos][u]=start;
           for(auto item:all){
               // Floor each interior height exactly, including negative slopes.
               for(int j=1;j<=item.m;j++)discrete[++pos][u]=(start*item.m+item.a*j)/item.m;
               start+=item.a;
           }
           assert(pos==left+total);
       }
       // Keep the previous lower bound outside the new feasible rank interval.
       for(int t=left;t<=left+total;t++)unary[t][u]=discrete[t][u]*(.5*den);
    }
    for(int c=0;c<k;c++){
       int o=offset[c];
       fill_n(group[o+len[c]],w,0.);
       for(int j=len[c]-1;j>=0;j--)for(int y=0;y<w;y++)
          group[o+j][y]=group[o+j+1][y]+surcharge[ch[c][j]][y];
    }
    return true;
}
void reprice(){
    for(int t=0;t<=n;t++)neutralV[t][n]=0;
    fill_n(neutralV[n],n,neg);
    for(int t=n-1;t>=0;t--)for(int u=0;u<n;u++){
       double z=t>=Lo[u]&&t<=Hi[u]?neutralV[t+1][nxt[u]]-price[t][u]-flatClaim[u]:neg;
       neutralV[t][u]=plusT(z,neutralV[t+1][u]);
    }
}
// On entry, p is the OLD progress vector and z is a COPY of the parent's deltas.
// On exit, z belongs to the child after taking head u of chain h.
inline double advance(int t,const Progress&p,int h,int u,Deltas&z){
    int y=offset[h]+p[h];double take=0;
    for(int c=0;c<k;c++){
       int x=offset[c]+p[c];
       take+=surcharge[u][x];
       if(c!=h)z[c]+=group[x][y+1]-group[x][y];
    }
    z[h]-=take;
    double v=0;
    for(int c=0;c<k;c++){
       int a=ch[c][p[c]+(c==h)];
       if(a!=n)v+=min(chainV[t+1][a],neutralV[t+1][a]-z[c]);
    }
    return v;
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
double prices(bool update){
 for(int u=0;u<n;u++)for(int v=0;v<n;v++)a[u][v]=exp(travel[u][v]/T);
 double z=chain();
 for(int t=n-1;t>=0;t--){
   double s=0;
   for(int u=0;u<n;u++){
     bool on=t>=Lo[u]&&t<=Hi[u];
     double f=t+1==n;
     if(on&&t+1<n)for(int v=0;v<n;v++)f+=a[u][v]*bw[t+1][v];
     walk[t][u]=T*normX(f);
     node[t][u]=on?exp(price[t][u]/T):0;
     bw[t][u]=f*node[t][u];s+=bw[t][u];
   }
   if(!(s>0))return neg;
   z+=T*log(s);
   for(int u=0;u<n;u++)bw[t][u]/=s;
 }
 Row f;f.fill(1);double tv=0;
 for(int t=0;t<n;t++){
   Row g={};double s=0;
   for(int u=0;u<n;u++)s+=f[u]*bw[t][u];
   if(!(s>0))return neg;
   for(int u=0;u<n;u++)if(node[t][u]){
     double prob=f[u]*bw[t][u]/s,b=marg[t][u];tv+=abs(b-prob);
     if(update)price[t][u]+=T*.18*clamp(log((1.e-12+b)/(1.e-12+prob)),-4.,4.);
     double p=f[u]*node[t][u];
     if(p>0)for(int v=0;v<n;v++)g[v]+=p*a[u][v];
   }
   double mx=max(1.e-200,*max_element(g.begin(),g.begin()+n));
   for(int v=0;v<n;v++)f[v]=g[v]/mx;
 }
 cerr<<"T="<<T<<" relax="<<z<<" tv="<<tv/(2*n)<<" elapsed="<<sec()<<"\n";return z;
}
struct Label{conditional::Deltas z{};array<unsigned short,K> p; int last,id; double prefix,score;};
bool better(const Label& a,const Label& b){return a.score>b.score;}
struct Trace{int u,parent;};
Seq best;
double pts=0;
void check(Seq q){
 auto s=eval(q);if(s.bill>capB)return;
 double val=100.*(Q+s.arcs.gain)/(Q+100000.*(n-1))*exp(-s.bill*invB-s.arcs.risk/500000.);
 if(val>pts)pts=val,best=q;
}
void decode(int width,bool guide,double end){
 vector<Label> L(1),C; L[0].id=-1;L[0].last=n;
 vector<Trace> hist;hist.reserve(width*n);
 for(int t=0;t<n;t++){
   if(sec()>end)return;
   C.clear();
   for(const auto &s:L){
     int head[K],must=-1;
     for(int j=0;j<k;j++){
       int u=head[j]=ch[j][s.p[j]];
       if(u!=n&&chainV[t+1][u]<neg/2){must=must==-1?j:-2;}

     }
     if(must==-2)continue;
     for(int j=0;j<k;j++)if(must==-1||j==must){
       int u=head[j];if(u==n||t<Lo[u]||t>Hi[u])continue;
       bool ok=true;double tax=0;
       for(int c=0;c<k;c++){tax+=cost[u][c][s.p[c]];ok&=s.p[c]>=need[u][c];}
       if(!ok)continue;
       Label b=s;b.last=u;b.p[j]++;
       b.prefix+=travel[s.last][u]-tax;
       b.score=b.prefix;
       if(guide)b.score+=conditional::advance(t,s.p,j,u,b.z)+walk[t][u];
       C.push_back(b);
     }
   }
   if(C.empty())return;
   int p=min((int)C.size(),2*width);
   if(p<(int)C.size())nth_element(C.begin(),C.begin()+p,C.end(),better);
   sort(C.begin(),C.begin()+p,better);
   L.clear();unordered_set<uint64_t> seen;seen.reserve(width*2);
   for(int i=0;i<p;i++){
     Label b=C[i];uint64_t h=b.last;
     for(int j=0;j<k;j++)h=h*1000003+b.p[j];
     if(!seen.insert(h).second)continue;
     hist.push_back({b.last,b.id});b.id=hist.size()-1;
     L.push_back(b);if((int)L.size()==width)break;
   }
 }
 for(auto &s:L){
   Seq q(n);int id=s.id;
   for(int i=n-1;i>=0;--i){q[i]=hist[id].u;id=hist[id].parent;}
   check(q);
 }
}
int solve(int mode,int width){
 AstraTextReader input;
 if(!input.load()||!input.finish()||!cover())return 2;
 prepare(); if(!conditional::build(false))return 4;
 T=8;
 if(mode==2)for(int it=0;it<9&&sec()<1.52;it++)if(prices(true)==neg)return 3;
 if(mode==0)chain();else if(prices(false)==neg)return 3;
 conditional::reprice(); double t=sec();decode(width,mode,3.95);
 cerr<<setprecision(14)<<"mode="<<mode<<" n="<<n<<" k="<<k<<" score="<<pts<<" pre="<<t<<" total="<<sec()<<"\n";
 if(best.empty())return 1;
 for(int u:best)cout<<u+1<<" ";cout<<"\n";return 0;
}
}
int main(int argc,char**argv){return bridge::solve(argc>1?atoi(argv[1]):2,argc>2?clamp(atoi(argv[2]),1,5000):450);}
