// Directed cuts and an assignment lower bound on the scalar routing loss.
// Integer arithmetic for the ledger, double for assignment and search keys.
#include "../common.hpp"
using namespace routing;
using Bits=bitset<Max>;
constexpr L ScaleF=128;
struct ReachedStop{};
#ifdef GUARDED
inline double hardStop=1e20;
inline void elapsed(){if(sec()>hardStop)throw ReachedStop{};}
#else
inline void elapsed(){}
#endif
struct Flow{
 struct Edge{int v,back;L cap;};
 vector<Edge> g[Max+2];
 int level[Max+2],ptr[Max+2],q[Max+2];
 int add(int i,int j,L w){
    int a=g[i].size(),b=g[j].size();
    g[i].push_back({j,b,w});g[j].push_back({i,a,0});return a;
 }
 void clear(){for(int i=0;i<=n+1;++i)g[i].clear();}
 bool layer(){
    fill_n(level,n+2,-1);q[0]=n;level[n]=0;
    int size=1;
    for(int t=0;t<size;t++){
       int u=q[t];
       for(auto e:g[u])if(e.cap&&level[e.v]<0)level[e.v]=level[u]+1,q[size++]=e.v;
    }
    return level[n+1]>=0;
 }
 L push(int u,L m){
   if(u==n+1)return m;
   for(int&i=ptr[u];i<int(g[u].size());++i){
      Edge &e=g[u][i];if(!e.cap||level[e.v]!=level[u]+1)continue;
      L p=push(e.v,min(m,e.cap));if(!p)continue;
      e.cap-=p;g[e.v][e.back].cap+=p;return p;
   }
   return 0;
 }
 L solve(){L ans=0;while(layer()){
   fill_n(ptr,n+2,0);
   for(;;){L z=push(n,INF);if(!z)break;ans+=z;if(ans>=INF/8)return ans;}
 }return ans;}
} flow;
struct Transfer{int x,y;L amount;};
struct Model{
 L D[Max],Y[Max],E[Max],mandatory[Max];
 L minBill,base4,totalD,totalF,totalY;
 L charge[Max][Max],floorQ[Max][Max],inv[Max][Max];
 double cost[Max][Max],u[Max+2],v[Max+2],eta,H,alpha;
 Bits force[Max],late[Max],urgent[Max],later[Max];
 int density[Max];L mass[Max+1],weight[Max+1];
 vector<Transfer> prices;
 int legal=0,flows=0; int matched[Max];
 void isotone(const Seq& nodes){
   if(nodes.size()<=1)return;
   L d=0,f=0;
   for(int i:nodes)d+=D[i],f+=job[i].fee;
   flow.clear();
   L positives=0;
   Bits here;for(int i:nodes)here.set(i);
   struct Track{int i,j,e;};
   vector<Track>arcs;
   for(int i:nodes){
      L b=d*job[i].fee-f*D[i];
      if(b>0)positives+=b,flow.add(n,i,b);
      else if(b<0)flow.add(i,n+1,-b);
      for(int j:pre[i])if(here[j])arcs.push_back({i,j,flow.add(i,j,INF)});
   }
   L z=flow.solve();
   if(z==positives){
      for(auto [i,j,e]:arcs){
         L p=(INF-flow.g[i][e].cap)*ScaleF/d;
         if(p)prices.push_back({j,i,p}),Y[j]+=p,Y[i]-=p;
      }
      return;
   }
   Seq a,b;
   for(int i:nodes)(flow.level[i]>=0?a:b).push_back(i);
   assert(a.size()&&b.size());
   isotone(a);isotone(b);
 }
 void init(bool fit){
   totalD=totalF=totalY=0;
   minBill=fixedBill*ScaleF;
   L ord0=fixedBill;
   for(int i=0;i<n;i++){
     D[i]=job[i].tok+job[i].fee;
     Y[i]=job[i].fee*ScaleF;
     ord0+=(totalD-totalF)*job[i].fee;
     minBill-=totalF*Y[i];
     totalD+=D[i];totalF+=job[i].fee;
     force[i]=preds[i];force[i].set(i);
     late[i]=succs[i];late[i].set(i);
   }
   if(fit)isotone(topo);
   for(auto [x,y,p]:prices){
     Bits between=force[y]&late[x];between.reset(y);
     for(int j=between._Find_first();j<n;j=between._Find_next(j))mandatory[j]+=p;
   }
   L d=0,z=0; base4=4*ord0*ScaleF;
   for(int i=0;i<n;i++){
      totalY+=Y[i];E[i]=Y[i]-ScaleF*job[i].fee;
      minBill+=D[i]*mandatory[i];
      for(int j=0;j<i;j++){
         minBill+=min(D[i]*Y[j],D[j]*Y[i]);
         inv[i][j]=max(0LL,D[i]*Y[j]-D[j]*Y[i]);
         inv[j][i]=max(0LL,D[j]*Y[i]-D[i]*Y[j]);
      }
      base4-=d*Y[i]+z*D[i];d+=D[i];z+=E[i]-ScaleF*job[i].fee;
      base4-=d*Y[i]+z*D[i];
   }
   assert(totalY==ScaleF*totalF);
   for(int t=0;t<n;++t)for(int v=0;v<n;v++){
      if(Hi[v]<t+2)urgent[t].set(v);
      if(Lo[v]>=t)later[t].set(v);
   }
   iota(density,density+n,0);
   sort(density,density+n,[&](int a,int b){return D[b]*Y[a]>D[a]*Y[b];});
   for(int i=0;i<n;i++)mass[i+1]=mass[i]+D[density[i]],weight[i+1]=weight[i]+Y[density[i]];
   for(int i=0;i<=n;++i)for(int j=0;j<=n;++j)floorQ[i][j]=INF;
 }
 bool sides(int i,int j,Bits &a,Bits &b)const{
    if(i==j)return false;
    if(i==n){b.set();return !Lo[j]&&!preds[j].any();}
    if(j==n){a.set();return Hi[i]==n-1&&!succs[i].any();}
    if(preds[i][j])return false;
    int lo=max(Lo[i],Lo[j]-1),hi=min(Hi[i],Hi[j]-1);
    if(lo>hi)return false;
    a=preds[i]|preds[j];a.reset(i);
    b=succs[i]|succs[j];b.reset(j);
    if((a&b).any())return false;
    // A third task cannot occupy either endpoint of this arc.
    a|=urgent[lo];b|=later[hi];a.reset(i);a.reset(j);b.reset(i);b.reset(j);
    if((a&b).any()||int(a.count())>hi||int(b.count())>n-2-lo)return false;
    a.set(i);b.set(j);return true;
 }
 L lower(int i,int j,bool exact){
    Bits a,b;if(!sides(i,j,a,b))return INF;
    L y=Y[i]+Y[j],d=D[i]+D[j],ans=0;
    if(exact){
       ++flows;flow.clear();
       for(int k=0;k<n;k++){
          L c=D[k]*y+d*(E[k]-ScaleF*job[k].fee);
          if(c>0)flow.add(k,n+1,c);
          else if(c<0)flow.add(n,k,-c),ans+=c;
          if(a[k])flow.add(n,k,INF/8);
          if(b[k])flow.add(k,n+1,INF/8);
          for(int h:pre[k])flow.add(k,h,INF/8);
       }
       L m=flow.solve();
       if(m>=INF/8)return INF;
       return ans+m;
    }
#ifdef SWIFT
    int lo=0,hi=n;
    while(lo<hi){int mid=(lo+hi)/2,h=density[mid];
       if(y*D[h]<d*Y[h])lo=mid+1;else hi=mid;
    }
    ans=y*mass[lo]-d*weight[lo];
    for(int h=a._Find_first();h<n;h=a._Find_next(h))ans+=max(0LL,y*D[h]-d*Y[h]);
    for(int h=b._Find_first();h<n;h=b._Find_next(h))ans+=max(0LL,d*Y[h]-y*D[h]);
    return ans;
#endif
    L z[Max];
    for(int k=0;k<n;k++)z[k]=D[k]*y-d*Y[k];
    // Keep all transfer arcs with at least one fixed endpoint.
    for(auto [x,t,p]:prices){
       L m=2*d*p;
       if(a[x])ans+=m,z[t]-=m;
       else if(b[t])z[x]+=m;
    }
    for(int k=0;k<n;k++)if(a[k]||(!b[k]&&z[k]<0))ans+=z[k];
    return ans;
 }
 void assign(){
    const int sz=n+1;
    int p[Max+2]{},w[Max+2]{};
    double dist[Max+2];bool active[Max+2];
    fill_n(u,sz+1,0.);fill_n(v,sz+1,0.);
    for(int i=0;i<sz;++i){elapsed();
       p[sz]=i+1;int j=sz;fill_n(active,sz+1,false);fill_n(dist,sz,1.e100);
       for(;;){
           int t=p[j]-1,h=-1;active[j]=true;double mn=1.e90;
           for(int k=0;k<sz;k++)if(!active[k]){
              double a=cost[t][k]-u[t]-v[k];
              if(a<dist[k])dist[k]=a,w[k]=j;
              if(dist[k]<mn)mn=dist[k],h=k;
           }
           if(h<0||mn>1.e15)throw runtime_error("assignment infeasible");
           for(int k=0;k<=sz;k++)if(active[k])u[p[k]-1]+=mn,v[k]-=mn;else dist[k]-=mn;
           j=h;if(!p[j])break;
       }
       for(;;){int t=w[j];p[j]=p[t];j=t;if(j==sz)break;}
    }
    for(int j=0;j<sz;j++)matched[j]=p[j]-1;
 }
 void matrix(double tangent,double mult){
    H=tangent;eta=mult;alpha=eta*H/(4*ScaleF*capB);
    for(int i=0;i<=n;++i)for(int j=0;j<=n;++j){
        L c=floorQ[i][j];
        cost[i][j]=c==INF?1.e25:c*alpha+arc[i][j].risk*(H/500000.)-arc[i][j].gain;
    }
    assign();
 }
 void learn(double tangent,double mult,int exactK){
    for(int i=0;i<=n;++i)for(int j=0;j<=n;++j){
       if(!j)elapsed();L c=floorQ[i][j]=lower(i,j,false);
       if(c!=INF)legal++;
    }
    matrix(tangent,mult);
    if(!exactK||prices.empty())return;
    vector<pair<double,int>> row;
    for(int i=0;i<=n;i++){
       elapsed();row.clear();
       for(int j=0;j<=n;j++)if(floorQ[i][j]!=INF)row.emplace_back(cost[i][j]-u[i]-v[j],j);
       int k=min(int(row.size()),exactK);
       partial_sort(row.begin(),row.begin()+k,row.end());
       for(int t=0;t<k;t++){
         int j=row[t].second;
         L x=lower(i,j,true);
         assert(x>=floorQ[i][j]);
         floorQ[i][j]=x;
       }
    }
    matrix(tangent,mult);
 }
};
