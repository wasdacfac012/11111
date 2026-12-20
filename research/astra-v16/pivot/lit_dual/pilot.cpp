// All-triple tangent upper bound and exact evaluation on a fixed-degree support.
#include "../../tight/common.hpp"
using namespace routing;
using L=long long;
Seq q;
int leftAt[Max][Max],rightAt[Max][Max],edgesBefore[Max][Max],id[Max],lo[Max],hi[Max];
int rankArc[Max][Max];
Load pref[Max];
Sol root;
using Wide=__int128_t;L H;
struct D{L c;Link v;Wide slope;};
D quote(int a,int b,int c){
 auto seam=[](int i,int j){return arc[i?q[i-1]:n][j<n?q[j]:n];};
 auto v=seam(a,b)+seam(b,c)+seam(c,a)-seam(a,a)-seam(b,b)-seam(c,c);
 L fee=flip(pref[b]-pref[a],pref[c]-pref[b]);
 return {fee,v,Wide(v.gain)*500000*capB-Wide(v.risk)*H*capB-Wide(fee)*H*500000};
}
double value(L c,Link v){
 return 100.*(Q+v.gain)/max(1,Q+100000*(n-1))*exp(-c*invB-v.risk*2.e-6);
}
struct Triple{int a,b,c,u,v;D d;bool legal;};
struct Outer{int L,R,z;D d;bool legal;int a,b,c;};
Wide score[2][Max][Max];L innerCount[2][Max][Max];
int main(int argc,char**argv){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 int Dg=argc>2?stoi(argv[2]):32;
 q.resize(n);ifstream f(argv[1]);for(int i=0;i<n;i++){if(!(f>>q[i]))return 3;--q[i];id[q[i]]=i;}
 root=eval(q);assert(root.bill<=capB);H=Q+root.arcs.gain;
 for(int i=0;i<n;i++){
   pref[i+1]=pref[i]+job[q[i]];
   for(int j:post[q[i]])edgesBefore[i+1][id[j]+1]=1;
   for(int j=1,c=0;j<=n;j++)edgesBefore[i+1][j]=edgesBefore[i][j]+(c+=edgesBefore[i+1][j]);
   lo[i]=Lo[q[i]]-i;hi[i]=Hi[q[i]]-i;
 }
 for(int i=0;i<n;i++){
   for(int j=i,l=-n,h=n;j<n;j++){
     leftAt[i][j+1]=l=max(l,lo[j]);rightAt[i][j+1]=h=min(h,hi[j]);
   }
 }
 for(int i=0;i<=n;i++){
   vector<pair<double,int>>s;
   for(int j=0;j<=n;j++){
      rankArc[i][j]=n+2;
      int a=i?q[i-1]:n,b=j<n?q[j]:n;
      if(i==j||a==b)continue;
      if(a==n?Lo[b]>0:b==n?Hi[a]<n-1:(Lo[a]+1>Hi[b]||Hi[a]+1<Lo[b]||preds[a][b]||(succs[a]&preds[b]).any()))continue;
      Link e=arc[a][b];s.push_back({e.risk*2e-6-double(e.gain)/H,j});
   }
   sort(s.begin(),s.end());for(int j=0;j<int(s.size());j++)rankArc[i][s[j].second]=j;
 }
 for(auto&g:score)for(auto&r:g)fill_n(r,n+1,-(Wide(1)<<120));
 auto dag=[](int a,int b,int c){return !edges||edgesBefore[b][c]-edgesBefore[a][c]==edgesBefore[b][b]-edgesBefore[a][b];};
 auto range=[](int a,int b,int c){return pair<int,int>{max(leftAt[a][b]-(c-b),leftAt[b][c]+(b-a)),min(rightAt[a][b]-(c-b),rightAt[b][c]+(b-a))};};
 vector<Triple> inner;vector<Outer>outer;L all=0,geom=0,support=0,raw=0,pairs=0,total=0,dual=0,improves=0;
 double initial=value(root.bill,root.arcs),best=initial;Wide ub=0;
 Seq answer=q;
 for(int a=1;a<n-1;a++)for(int b=a+1;b<n;b++)for(int c=b+1;c<n;c++){
   if(!dag(a,b,c))continue;
   auto [l,h]=range(a,b,c);if(h<l||(!h&&!l))continue;
   auto d=quote(a,b,c);
   for(int side=0;side<2;side++)if(side?l<0:h>0){
      score[side][a][c]=max(score[side][a][c],d.slope);
      ++innerCount[side][a][c];
   }
   if(
#ifdef FULL
       true
#else
       max({rankArc[a][b],rankArc[b][c],rankArc[c][a]})<Dg
#endif
       )
      inner.push_back({a,b,c,l,h,d,l<=0&&h>=0&&root.bill+d.c<=capB});
 }
 for(int side=0;side<2;side++)for(int l=n-2;l>0;l--)for(int r=l+2;r<n;r++){
    auto&s=score[side];auto&m=innerCount[side];
    s[l][r]=max({s[l][r],s[l+1][r],s[l][r-1]});
    m[l][r]+=m[l+1][r]+m[l][r-1]-m[l+1][r-1];
 }
 for(int a=0;a+2<=n;a++)for(int b=a+1;b<n;b++)for(int c=b+1;c<=n;c++){
   ++all;if(!dag(a,b,c))continue;++geom;
   bool in=max({rankArc[a][b],rankArc[b][c],rankArc[c][a]})<Dg;if(in)++support;
   bool validA=rightAt[a][b]>=c-b,validB=leftAt[b][c]<=a-b;
   if(!(validA||validB))continue;
   auto x=quote(a,b,c);
   for(int side=0;side<2;side++){
      int l=side?b:a,r=side?c:b,z=side?a-b:c-b;
      if(r-l<4||!(side?validA:validB))continue;
      if(lo[l]>z||hi[l]<z||lo[r-1]>z||hi[r-1]<z)continue;
      ub=max(ub,x.slope+score[side][l+1][r-1]);
      raw+=innerCount[side][l+1][r-1];
#ifdef FULL
      if(x.slope+score[side][l+1][r-1]>0)
#else
      if(in)
#endif
      outer.push_back({l,r,z,x,validA&&validB&&root.bill+x.c<=capB,a,b,c});
   }
 }
#ifdef FULL
 sort(inner.begin(),inner.end(),[](auto&a,auto&b){return a.d.slope>b.d.slope;});
#endif
 for(auto x:outer){
   int first=x.R,last=x.L-1;
   for(int i=x.L;i<x.R;i++)if(lo[i]>x.z||hi[i]<x.z)first=min(first,i),last=i;
   for(auto y:inner){
#ifdef FULL
      if(x.d.slope+y.d.slope<=0)break;
#endif
      if(y.a<=x.L||y.c>=x.R)continue;
      ++pairs;
      if(y.a>first||y.c<=last||x.z<y.u||x.z>y.v)continue;
      L bill=root.bill+x.d.c+y.d.c;if(bill>capB)continue;
      ++total;dual+=!x.legal&&!y.legal;
      auto v=root.arcs+x.d.v+y.d.v;
      double f=value(bill,v);improves+=f>initial+1e-11;
      if(f<=best+1e-11)continue;
      best=f;answer=q;
      rotate(answer.begin()+y.a,answer.begin()+y.b,answer.begin()+y.c);
      rotate(answer.begin()+x.a,answer.begin()+x.b,answer.begin()+x.c);
      auto s=eval(answer);assert(s.bill==bill&&s.arcs.gain==v.gain&&s.arcs.risk==v.risk);
   }
 }
 double upper=double(ub)/(double(H)*500000*capB);
 assert(best<=initial*exp(upper)+1.e-8);
 cerr<<setprecision(13)<<n<<','<<Dg<<','<<initial<<','<<all<<','<<geom<<','<<raw<<','<<initial*expm1(upper)<<','<<support<<','<<outer.size()<<','<<inner.size()<<','<<pairs<<','<<total<<','<<dual<<','<<improves<<','<<best-initial<<','<<sec()<<"\n";
 for(int x:answer)cout<<x+1<<" ";cout<<'\n';
}
