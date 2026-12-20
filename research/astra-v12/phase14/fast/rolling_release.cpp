// Adaptive interval-release neighborhood. Full restricted scalar DP, NOT global optimization.
// g++ -O3 -std=c++17 -march=native phase14/fast/rolling_release.cpp -o phase14/bin/rolling_release
// rolling_release seconds live_witness [K=9] [audit_path|-] [fixed_mu=1000000]
#define main joint_main_ignored
#include "../../old/AstraJoint.cpp"
#undef main
#include <sys/resource.h>
namespace release {
using namespace routing;using L=long long;using Z=__int128_t;
constexpr L T=1000000000LL,M=1000000,NEG=-(1LL<<61);
int K=9,rankof[Max],ell[Max],rr[Max],width[Max];double stop=1.5;
L H,mu=M;Seq best;long double bestScore=-1,baseScore=-1;
int accepted=0,expanded=0,completed=0,passes=0,maxDisplacement=0,maxWidth=0;L lastScalar=NEG;bool cap=false;
long double score(Sol s){return 100.L*(Q+L(s.arcs.gain))/(Q+100000LL*(n-1))*expl(-(long double)s.bill/capB-(long double)s.arcs.risk/500000);}
bool offer(Seq p){auto e=eval(p);if(e.bill>capB||e.bill>=INF)return false;auto v=score(e);if(v>bestScore){bestScore=v;best=move(p);return true;}return false;}
struct Move{double val;int i,j,type;};
struct Trace{uint16_t mask=65535;uint8_t last=255;};
struct Layer{vector<int>a,c;vector<int> req;vector<vector<int>> maps;vector<L> os;vector<Trace> tr;int cnt=0,expire=0,force=-1;L fixedO=0;};
vector<Layer> layer;
bool build(const Seq&p){
 fill_n(width,n,1);accepted=0;for(int i=0;i<n;++i)rankof[p[i]]=ell[p[i]]=rr[p[i]]=i;
 L os[Max+1]{},ps[Max+1]{};int badL[Max+1]{},badR[Max+1]{};
 for(int i=0;i<n;++i){os[i+1]=os[i]+job[p[i]].tok;ps[i+1]=ps[i]+job[p[i]].fee;badL[i+1]=badL[i]+(Lo[p[i]]>=i);badR[i+1]=badR[i]+(Hi[p[i]]<=i);}
 H=max<L>(1,Q+eval(p).arcs.gain);
 vector<Move> moves;
 auto w=[&](int a,int b){return double(arc[a][b].gain)/H-double(arc[a][b].risk)/500000.;};
 for(int i=0;i<n&&sec()<stop-.02;++i){
  int a=p[i],left=i?p[i-1]:n,right=i+1<n?p[i+1]:n;
  double remove=w(left,right)-w(left,a)-w(a,right);
  vector<Move> local;local.reserve(n*2);
  for(int j=Lo[a];j<=Hi[a];++j)if(j!=i){
   bool legal=true;L dc=0;double dg;
   if(i<j){
    if(badL[j+1]!=badL[i+1])legal=false;
    for(size_t b=succs[a]._Find_first();legal&&b<(size_t)n;b=succs[a]._Find_next(b))if(rankof[b]<=j)legal=false;
    dc=job[a].fee*(os[j+1]-os[i+1])-job[a].tok*(ps[j+1]-ps[i+1]);
    int b=p[j],c=j+1<n?p[j+1]:n;dg=remove+w(b,a)+w(a,c)-w(b,c);
   }else{
    if(badR[i]!=badR[j])legal=false;
    for(size_t b=preds[a]._Find_first();legal&&b<(size_t)n;b=preds[a]._Find_next(b))if(rankof[b]>=j)legal=false;
    dc=job[a].tok*(ps[i]-ps[j])-job[a].fee*(os[i]-os[j]);
    int b=j?p[j-1]:n,c=p[j];dg=remove+w(b,a)+w(a,c)-w(b,c);
   }
   if(legal)local.push_back({dg-double(mu)/M*double(dc)/capB,i,j,0});
   // Far swap releases two tasks, not all intermediate tasks. Original
   // precedence geometry validated by DP; direct proxy only selects a neighborhood.
   if(j>i+1&&Lo[p[j]]<=i&&i<=Hi[p[j]]){
    int b=p[j],l2=p[j-1],r2=j+1<n?p[j+1]:n;
    if(!preds[b][a]){
     L oo=os[j]-os[i+1],pp=ps[j]-ps[i+1];
     L ds=(job[b].tok-job[a].tok)*pp+(job[a].fee-job[b].fee)*oo+job[b].tok*job[a].fee-job[a].tok*job[b].fee;
     double gain=w(left,b)+w(b,right)+w(l2,a)+w(a,r2)-w(left,a)-w(a,right)-w(l2,b)-w(b,r2);
     local.push_back({gain-double(mu)/M*double(ds)/capB,i,j,1});
    }
   }
  }
  int m=min<int>(12,local.size());if(m==0)continue;
  partial_sort(local.begin(),local.begin()+m,local.end(),[](auto&a,auto&b){return a.val>b.val;});moves.insert(moves.end(),local.begin(),local.begin()+m);
 }
 if(sec()>stop-.02)return false;
 sort(moves.begin(),moves.end(),[](auto&a,auto&b){if(a.val!=b.val)return a.val>b.val;return tie(a.i,a.j,a.type)<tie(b.i,b.j,b.type);});
 // Width is a per-position congestion budget, not a displacement radius.
 // Release actual positions demanded by a promising move, preserving original
 // task windows. No fixed backbone, every job can acquire its own interval.
 for(auto m:moves){
  if(sec()>stop-.03)return false;
  vector<pair<int,int>> change;
  auto add=[&](int u,int x){if(x<ell[u]||x>rr[u])change.push_back({u,x});};
  add(p[m.i],m.j);
  if(m.type)add(p[m.j],m.i);
  else if(m.i<m.j)for(int z=m.i+1;z<=m.j;++z)add(p[z],z-1);
  else for(int z=m.j;z<m.i;++z)add(p[z],z+1);
  if(change.empty())continue;
  int dd[Max+1]{};bool ok=true;
  for(auto[u,x]:change){
   if(x<Lo[u]||x>Hi[u]){ok=false;break;}
   if(x<ell[u]){++dd[x];--dd[ell[u]];}else{++dd[rr[u]+1];--dd[x+1];}
  }
  if(!ok)continue;
  int cur=0;for(int j=0;j<n;++j){cur+=dd[j];if(width[j]+cur>K){ok=false;break;}}
  if(!ok)continue;
  cur=0;for(int j=0;j<n;++j){cur+=dd[j];width[j]+=cur;}
  for(auto[u,x]:change){ell[u]=min(ell[u],x);rr[u]=max(rr[u],x);}
  ++accepted;
 }
 maxWidth=*max_element(width,width+n);maxDisplacement=0;for(int j=0;j<n;++j)maxDisplacement=max({maxDisplacement,rankof[j]-ell[j],rr[j]-rankof[j]});
 return true;
}
L edge(int i,int j,L charge){
 return L((Z(T)*arc[i][j].gain+H-1)/H)-T/500000*arc[i][j].risk-charge;
}
bool solve(Seq&p){
 if(sec()>stop-.02)return false;
 layer.assign(n+1,{});
 bitset<Max> fixed[Max+1];size_t mem=0;
 for(int t=0;t<=n;++t){
  auto&z=layer[t];for(int j=0;j<n;++j){if(rr[j]<t){fixed[t].set(j);z.fixedO+=job[j].tok;}else if(ell[j]<t)z.a.push_back(j);if(t<n&&ell[j]<=t&&t<=rr[j])z.c.push_back(j);}
  z.cnt=fixed[t].count();
  if(z.a.size()>size_t(K)||z.c.size()>size_t(K))throw logic_error("width");
  int masks=1<<z.a.size(),last=t?layer[t-1].c.size():1;mem+=size_t(masks)*last*sizeof(Trace);
  if(mem>(80ULL<<20)||sec()>stop-.02){cap=true;return false;}
  z.tr.resize(size_t(masks)*last);z.os.resize(masks);
  for(int b=1;b<masks;++b)z.os[b]=z.os[b&(b-1)]+job[z.a[__builtin_ctz((unsigned)b)]].tok;
  if(t==n)continue;
  bitset<Max> avail=fixed[t];for(int j:z.a)avail.set(j);
  for(int j:z.c){
   int b=0;if((preds[j]&~avail).any())b=-1;else for(int a=0;a<(int)z.a.size();++a)if(preds[j][z.a[a]])b|=1<<a;
   z.req.push_back(b);
   if(rr[j]==t&&ell[j]==t){if(z.force>=0)throw logic_error("two forced");z.force=j;}
  }
  for(int i=0;i<(int)z.a.size();++i)if(rr[z.a[i]]==t)z.expire|=1<<i;
 }
 vector<L> dp(1,0),ndp;
 for(int t=0;t<n;++t){
  if(sec()>stop-.01){cap=true;return false;}
  auto&z=layer[t];auto&u=layer[t+1];int m=1<<z.a.size(),last=t?layer[t-1].c.size():1,nn=1<<u.a.size(),next=u.c.size();
  (void)next;int destLast=z.c.size();ndp.assign(size_t(nn)*destLast,NEG);
  int mapA[Max];fill_n(mapA,n,-1);for(int a=0;a<(int)z.a.size();++a)mapA[z.a[a]]=a;
  int mapB[Max];fill_n(mapB,n,-1);for(int a=0;a<(int)u.a.size();++a)mapB[u.a[a]]=a;
  vector<int> convert(m);for(int b=1;b<m;++b){int a=__builtin_ctz((unsigned)b),idx=mapB[z.a[a]];convert[b]=convert[b&(b-1)]|(idx<0?0:1<<idx);}
  // Dense DP only for the actual uncertain bits at each position.
  for(int b=0;b<m;++b)if(__builtin_popcount((unsigned)b)==t-z.cnt){
   bool live=false;for(int a=0;a<last;++a)if(dp[size_t(b)*last+a]!=NEG){live=true;break;}if(!live)continue;
   ++expanded;
   for(int jx=0;jx<(int)z.c.size();++jx){
    int j=z.c[jx],ix=mapA[j],jb=ix<0?0:1<<ix;
    if((b&jb)||z.req[jx]<0||(z.req[jx]&b)!=z.req[jx]||(z.force>=0&&z.force!=j)||((z.expire&~(b|jb))!=0))continue;
    int nb=convert[b];if(mapB[j]>=0)nb|=1<<mapB[j];
    if(__builtin_popcount((unsigned)nb)!=t+1-u.cnt)continue;
    L cost=(z.fixedO+z.os[b])*job[j].fee;
    L charge=(Z(T/M)*mu*cost)/capB;
    size_t out=size_t(nb)*destLast+jx;
    for(int a=0;a<last;++a){L f=dp[size_t(b)*last+a];if(f==NEG)continue;int old=t?layer[t-1].c[a]:n;f+=edge(old,j,charge);
     if(f>ndp[out]){ndp[out]=f;u.tr[out]={uint16_t(b),uint8_t(a)};}
    }
   }
  }
  dp.swap(ndp);
 }
 auto it=max_element(dp.begin(),dp.end());if(it==dp.end()||*it==NEG)return false;lastScalar=*it;size_t idx=it-dp.begin();p.resize(n);
 for(int t=n;t>0;--t){auto&z=layer[t];int last=layer[t-1].c.size();int a=idx%last;p[t-1]=layer[t-1].c[a];auto q=z.tr[idx];if(q.mask==65535)throw logic_error("trace");idx=size_t(q.mask)*(t>1?layer[t-2].c.size():1)+q.last;}
 L check=0,o=0;int old=n;for(int j:p){check+=edge(old,j,Z(T/M)*mu*o*job[j].fee/capB);o+=job[j].tok;old=j;}
 if(check!=lastScalar||eval(p).bill>=INF)throw logic_error("scalar trace");++completed;return true;
}
int run(int argc,char**argv){
 AstraTextReader rd;if(!rd.load()||!rd.finish()||argc<3)return 2;if(n==1&&Q==0)Q=1;
 stop=atof(argv[1]);ifstream f(argv[2]);Seq p(n);for(int&j:p){if(!(f>>j)||j<1||j>n)return 2;--j;}
 if(!offer(p))return 3;baseScore=bestScore;if(argc>3)K=atoi(argv[3]);if(K<2||K>12)return 2;string audit=argc>4?argv[4]:"-";if(argc>5)mu=stoll(argv[5]);
 if(mu<0||mu>32*M)return 2;
 // One exact, data-dependent interval release neighborhood.
 if(build(p)){
  if(audit!="-"){ofstream o(audit);o<<H<<" "<<mu<<" "<<T<<"\n";for(int j=0;j<n;++j)o<<ell[j]<<" "<<rr[j]<<"\n";}
  Seq z;++passes;if(solve(z))offer(z);
  // A single re-anchor on improved legal incumbent is a second structural
  // neighborhood; audits operate on exactly one graph.
  if(audit=="-"&&bestScore>baseScore&&sec()<stop-.1){Seq old=best;layer.clear();if(build(old)){++passes;if(solve(z))offer(z);}}
 }
 for(int j:best)cout<<j+1<<" ";cout<<"\n";
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cerr<<setprecision(17)<<"{\"before\":"<<baseScore<<",\"after\":"<<bestScore<<",\"H\":"<<H<<",\"mu\":"<<mu<<",\"scalar\":"<<lastScalar<<",\"released\":"<<accepted<<",\"width\":"<<maxWidth<<",\"max_displacement\":"<<maxDisplacement<<",\"passes\":"<<passes<<",\"complete_scalar\":"<<completed<<",\"labels\":"<<expanded<<",\"cap\":"<<(cap?"true":"false")<<",\"wall\":"<<sec()<<",\"rss_kib\":"<<ru.ru_maxrss<<"}\n";return 0;
}
}
int main(int argc,char**argv){try{return release::run(argc,argv);}catch(exception&e){cerr<<e.what()<<"\n";return 4;}}
