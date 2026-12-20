// Assignment + multi-commodity ordered flow over every pair projection.
// Projected interleaving and full assignment max-marginals are equalised in integers.
#define main hist_entry
#include "../../old/AstraJoint.cpp"
#undef main
#include "../../phase12/chain_pair_budget.hpp"
#include <sys/resource.h>
namespace arcflow{
using namespace routing;
chainpair::Model C;
constexpr L Limit=1000000000LL;
struct Terms{VL p,q,c;};
vector<vector<Terms>> ts;
vector<vector<VL>> outP,inP;
int H,K,mult=1024;
L base=0;
L charge(L b){return downward(Z(T)*mult*min(b,capB),1024*capB);}
L add(L a,L b){return a<=-inf||b<=-inf?-inf:a+b;}
L score(int i,int b,int t){
 if(ts[i][b].c[t]==inf||outP[i][b][t]==inf)return -inf;
 return outP[i][b][t]+inP[i][b][t]-ts[i][b].c[t];
}
struct Path{
 int a,b,m,l,s;VL suffix,pref;
 Path(int A,int B):a(A),b(B),m(C.chains[A].size()),l(C.chains[B].size()),s(l+1),suffix((m+1)*s),pref(s){}
 L prepare(){
   auto&A=C.chains[a];auto&B=C.chains[b];
   for(int u=m;u>=0;--u)for(int v=l;v>=0;--v){
     int h=u*s+v;L z=(u==m&&v==l)?0:-inf;
     if(u<m)z=max(z,add(score(A[u],b,v),suffix[h+s]));
     if(v<l)z=max(z,add(score(B[v],a,u),suffix[h+1]));
     suffix[h]=z;
   }
   if(suffix[0]<=-inf)throw logic_error("unreachable projection");
   pref[0]=0;for(int v=1;v<=l;v++)pref[v]=add(pref[v-1],score(B[v-1],a,0));
   return suffix[0];
 }
 void values(int u,L* vals){
   int i=C.chains[a][u];
   for(int v=0;v<=l;v++)vals[v]=add(add(pref[v],score(i,b,v)),suffix[(u+1)*s+v]);
 }
 void advance(int u){
   auto&A=C.chains[a];auto&B=C.chains[b];
   for(int v=0;v<=l;v++){
     pref[v]=add(pref[v],score(A[u],b,v));
     if(v)pref[v]=max(pref[v],add(pref[v-1],score(B[v-1],a,u+1)));
   }
 }
};
L flowBound(){L z=base;for(int a=0;a<K;a++)for(int b=a+1;b<K;b++)z+=Path(a,b).prepare();return z;}
L raw[Max][Max];
L minsum(const VL&a,const VL&b){
 L best=inf;for(size_t i=0;i<a.size();i++)best=min(best,a[i]+b[i]);return best;
}
void build(Match&ap){
 C.build();K=C.chains.size();
 if(K>64)throw length_error("too many commodities");
 L inside=fixedBill;
 for(int a=0;a<K;a++)inside+=C.within[a][0];
 base=-charge(inside)+L(T)*(mult-1024)/1024;
 outP.resize(n+1);inP.resize(n+1);ts.resize(n+1);
 for(int i=0;i<=n;i++){
   outP[i].resize(K);inP[i].resize(K);ts[i].resize(K);
   for(int b=0;b<K;b++){
     auto&B=C.chains[b];int l=B.size();
     auto&p=outP[i][b];auto&q=inP[i][b];auto&c=ts[i][b].c;
     p.assign(l+1,inf);q.assign(l+1,inf);c.assign(l+1,inf);
     if(i==n){p[0]=q[l]=0;continue;}
     int a=C.lane[i],u=C.offset[i];
     if(a==b){p[u+1]=q[u]=0;continue;}
     int lo=0;for(int v=0;v<l;v++)if(C.hardBefore(B[v],i))lo=v+1;
     L sum=0;for(int v=0;v<=l;v++){
       if(v>=lo&&Lo[i]<=u+v+n-int(C.chains[a].size())-l&&Hi[i]>=u+v){
         p[v]=q[v]=0;c[v]=charge(sum*job[i].fee);
       }
       if(v<l)sum+=job[B[v]].tok;
     }
   }
 }
 for(int a=0;a<K;a++)for(int b=0;b<K;b++)if(a!=b){
   Path z(a,b);z.prepare();
   for(int u=0;u<z.m;u++){
    int i=C.chains[a][u];L vals[Max];z.values(u,vals);
    for(int v=0;v<=z.l;v++)if(vals[v]<=-inf)outP[i][b][v]=inP[i][b][v]=inf;
    z.advance(u);
   }
 }
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
   raw[i][j]=-inf;
   if(i==j)continue;
   if(i<n&&j<n&&(preds[i][j]||(succs[i]&preds[j]).any()||max(Lo[i]+1,Lo[j])>min(Hi[i]+1,Hi[j])))continue;
   if((i==n&&Lo[j])||(j==n&&Hi[i]!=n-1))continue;
   bool possible=true;
   for(int b=0;b<K;b++)if(minsum(outP[i][b],inP[j][b])>=inf/2){possible=false;break;}
   if(!possible)continue;
   raw[i][j]=ap.w[i][j]=i==n||j==n?0:upward(Z(T)*arc[i][j].gain,H)-(T/500000)*arc[i][j].risk;
 }
 ap.solve();
}
struct Row{
 Match &ap;int m;vector<VL> wt;
 L d[Max],loss[Max],original[Max];int next[Max];
 Row(Match&a):ap(a),m(n+1),wt(m,VL(m)){for(int i=0;i<m;i++)for(int j=0;j<m;j++)wt[j][i]=ap.w[i][j];}
 void start(int row){
   fill_n(d,m,inf);d[row]=0;bool seen[Max]={};auto&u=ap.u;auto&v=ap.v;
   for(int step=0;step<m;step++){
      int a=-1;L z=inf;
      for(int i=0;i<m;i++)if(!seen[i]&&d[i]<z)a=i,z=d[i];
      if(a<0)break;
      seen[a]=true;int j=ap.mate[a];L h=z-v[j];auto&r=wt[j];
      for(int i=0;i<m;i++)if(!seen[i]&&r[i]!=-inf){
         L c=h-u[i]-r[i];if(c<d[i])d[i]=c,next[i]=a;
      }
   }
   for(int j=0;j<m;j++){
     original[j]=ap.w[row][j];
     loss[j]=original[j]==-inf||d[ap.owner[j]]>=inf?inf:d[ap.owner[j]]-original[j]-u[row]-v[j];
   }
 }
 void finish(int i){
   L best=inf;int j=-1;L clip=0;
   for(int h=0;h<m;h++){
     wt[h][i]=ap.w[i][h];
     if(d[h]<inf)clip=max(clip,d[h]);
     if(loss[h]<best)j=h,best=loss[h];
   }
   if(j<0)throw logic_error("row empty");
   for(int h=0;h<m;h++)if(original[h]!=-inf&&d[ap.owner[h]]>=inf)
     clip=max(clip,best+ap.u[i]+ap.v[h]+ap.w[i][h]);
   for(int a=0;a<m;a++){
     L r=min(clip,d[a]);ap.u[a]+=r;ap.v[ap.mate[a]]-=r;
   }
   ap.u[i]+=best;ap.score-=best;
   int a=ap.owner[j];
   while(a!=i){
     int h=next[a],c=ap.mate[h];ap.mate[a]=c;ap.owner[c]=a;a=h;
   }
   ap.mate[i]=j;ap.owner[j]=i;
 }
};
void reverse(Match&ap){
 for(int i=0;i<=n;i++)for(int j=0;j<i;j++)swap(ap.w[i][j],ap.w[j][i]);
 swap(ap.u,ap.v);
 for(int j=0;j<=n;j++)swap(ap.mate[j],ap.owner[j]);
}
void check(Match&ap){
 L z=0;for(int i=0;i<=n;i++){
   int j=ap.mate[i];z+=ap.w[i][j];
   if(ap.owner[j]!=i||ap.w[i][j]+ap.u[i]+ap.v[j])throw logic_error("mate");
   for(int h=0;h<=n;h++)if(ap.w[i][h]!=-inf&&ap.w[i][h]+ap.u[i]+ap.v[h]>0)throw logic_error("price");
 }
 if(z!=ap.score)throw logic_error("score");
}
L sweep(Match&ap,bool rev,int pass){
 if(rev)reverse(ap);
 Row row(ap); auto &P=rev?inP:outP;auto &Q=rev?outP:inP;
 for(int a=0;a<K;a++){
   vector<Path> tables;
   for(int t=0;t<K;t++){
     int b=(a+t+pass)%K;if(a==b)continue;
     tables.emplace_back(a,b);tables.back().prepare();
   }
   for(int u=0;u<(int)C.chains[a].size();u++){
     int i=C.chains[a][u];row.start(i);
     for(auto&z:tables){
       int b=z.b;L F[Max],G[Max],d[Max];auto &p=P[i][b];
       fill_n(G,z.s,-inf);z.values(u,F);
       L Fmax=*max_element(F,F+z.s),U=inf;
       for(int j=0;j<=n;j++)if(row.loss[j]<inf){
          U=min(U,row.loss[j]);auto &q=Q[j][b];d[j]=minsum(p,q);
          L h=d[j]-row.loss[j];for(int v=0;v<z.s;v++)G[v]=max(G[v],h-p[v]-q[v]);
       }
       if(Fmax<=-inf||U>=inf)throw logic_error("missing marginal");
       for(int v=0;v<z.s;v++)if(p[v]!=inf){
          if(F[v]<=-inf)throw logic_error("degenerate");
          L h=G[v]<-inf/2?-Limit:((G[v]+U)-(F[v]-Fmax))/2;
          p[v]=clamp<L>(p[v]+h,-Limit,Limit);
       }
       for(int j=0;j<=n;j++)if(ap.w[i][j]!=-inf){
         if(row.loss[j]<inf){
           L change=d[j]-minsum(p,Q[j][b]);
           ap.w[i][j]+=change;row.loss[j]-=change;
         }else{
           // Inaccessible assignments never regain feasibility under fixed support.
           L t=rev?raw[j][i]:raw[i][j];
           for(int h=0;h<K;h++)t-=minsum(P[i][h],Q[j][h]);
           ap.w[i][j]=t;
         }
       }
       z.advance(u);
     }
     row.finish(i);
   }
 }
 if(rev)reverse(ap);check(ap);
 return ap.score+flowBound();
}
void save(Match&ap,string s,int top){
 ap.apsp();ofstream f(s+".csv");f<<"from,to,loss,price,chosen\n";
 for(int i=0;i<=n;i++){
    vector<pair<L,int>> rank;
    for(int j=0;j<=n;j++)if(ap.w[i][j]!=-inf&&ap.penalty(i,j)<inf)rank.emplace_back(ap.penalty(i,j),j);
    sort(rank.begin(),rank.end());if(top>0&&int(rank.size())>top)rank.resize(top);
    for(auto [loss,j]:rank)f<<i+1<<","<<j+1<<","<<loss<<","<<raw[i][j]-ap.w[i][j]<<","<<(ap.mate[i]==j)<<"\n";
 }
 ofstream g(s+".flow");g<<n<<" "<<K<<" "<<H<<" "<<mult<<" "<<base<<" "<<ap.score<<" "<<flowBound()<<"\n";
 for(auto&lane:C.chains){g<<lane.size();for(int i:lane)g<<" "<<i;g<<"\n";}
 for(int i=0;i<=n;i++){
    g<<Lo[i]<<" "<<Hi[i]<<"\n";
    for(int b=0;b<K;b++){for(L x:outP[i][b])g<<x<<" ";for(L x:inP[i][b])g<<x<<" ";g<<"\n";}
 }
}
int run(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish()||argc<2)return 2;
 H=Q+65000*(n-1);Sol e;bool anchored=string(argv[1])!="-";
 if(anchored){
   ifstream in(argv[1]);Seq path(n);for(auto&i:path){if(!(in>>i)||i<1||i>n)return 2;--i;}
   e=eval(path);if(e.bill>capB)return 2;H=Q+e.arcs.gain;
 }
 if(H<10000)return 3;
 if(argc>2)mult=stoi(argv[2]);if(mult<1024||mult>4096)return 3;
 Match ap(n+1);build(ap);L old=ap.score+flowBound(),ub=old;
 int passes=argc>3?stoi(argv[3]):2;double deadline=argc>4?stod(argv[4]):3.5;
 int t=0;
 for(;t<passes&&sec()<deadline;t++){
    L now=sweep(ap,t%2,t/2);
    if(now>ub)throw logic_error("rising dual");
    ub=now;cerr<<t<<" "<<now<<" "<<exact::show(exact::ub(H,now))<<" "<<sec()<<"\n";
 }
 if(anchored&&ub<downward(Z(T)*e.arcs.gain,H)-T/500000*e.arcs.risk-upward(Z(T)*e.bill,capB))throw logic_error("violated dual");
 if(argc>5&&string(argv[5])!="-")save(ap,argv[5],argc>6?stoi(argv[6]):24);
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cout<<"{\"n\":"<<n<<",\"width\":"<<K<<",\"H\":"<<H<<",\"mu\":"<<mult<<",\"base\":"<<old<<",\"dual\":"<<ub<<",\"base_ub\":"<<exact::show(exact::ub(H,old))<<",\"ub\":"<<exact::show(exact::ub(H,ub))<<",\"passes\":"<<t<<",\"sec\":"<<sec()<<",\"rss\":"<<ru.ru_maxrss<<"}\n";
 return 0;
}
}
#ifndef FLOW_LIB
int main(int ac,char**av){try{return arcflow::run(ac,av);}catch(const length_error&){return 3;}}
#endif
