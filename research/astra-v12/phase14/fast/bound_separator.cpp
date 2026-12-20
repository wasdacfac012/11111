// Exact structural rank extrema via EDF + precedence propagation and separator/splice audit.
// cpp independent: g++ -O3 -std=c++17 bound_separator.cpp -o bound_separator
#include <bits/stdc++.h>
using namespace std;using I=long long;constexpr int N=501;
using Bits=bitset<N>;using V=vector<int>;
int n,Q,G[N][N],R[N][N]; I B,C0,O[N],P[N];
V rawL,rawH,L,H,E,F,top,pre[N],post[N];Bits anc[N],desc[N];
int decm(const string&s){auto i=s.find('.');if(i==string::npos)return stoi(s)*1000;int q=i?stoi(s.substr(0,i))*1000:0;int w=100;for(size_t j=i+1;j<s.size();j++,w/=10)q+=(s[j]-'0')*w;return q;}
bool read(){
 I init;if(!(cin>>n>>init>>B))return false;
 for(int i=0;i<n;i++){string q;I op;cin>>q>>O[i]>>P[i]>>op;Q+=decm(q);C0+=init*P[i]+O[i]*op;}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){string s;cin>>s;G[i][j]=decm(s);}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){string s;cin>>s;R[i][j]=decm(s);}
 int m;cin>>m;while(m--){int i,j;cin>>i>>j;--i;--j;post[i].push_back(j);pre[j].push_back(i);}
 rawL.resize(n);rawH.resize(n);int deg[N]={};
 for(int i=0;i<n;i++){cin>>rawL[i]>>rawH[i];--rawL[i];--rawH[i];deg[i]=pre[i].size();if(!deg[i])top.push_back(i);}
 L=rawL;H=rawH;
 for(int t=0;t<n;t++){
  if(t>=(int)top.size())return false;int i=top[t];
  L[i]=max(L[i],(int)anc[i].count());
  for(int j:post[i]){anc[j]|=anc[i];anc[j].set(i);L[j]=max(L[j],L[i]+1);if(!--deg[j])top.push_back(j);}
 }
 for(int t=n-1;t>=0;t--){int i=top[t];H[i]=min(H[i],n-1-(int)desc[i].count());for(int j:pre[i]){desc[j]|=desc[i];desc[j].set(i);H[j]=min(H[j],H[i]-1);}}
 return true;
}
long long tests=0;
bool edf(const V&lo,const V&hi,const Bits* sub=nullptr,int start=0,int end=-1){
 ++tests;if(end<0)end=n;
 int head[N],next[N];fill_n(head,n,-1);
 int m=0;
 for(int j=0;j<n;j++)if(!sub||(*sub)[j]){
   int a=max(start,lo[j]),b=min(end-1,hi[j]);if(a>b)return false;
   next[j]=head[a];head[a]=j;m++;
 }
 if(m!=end-start)return false;
 priority_queue<int,vector<int>,greater<int>> pq;
 for(int r=start;r<end;r++){
   for(int j=head[r];j>=0;j=next[j])pq.push(min(end-1,hi[j]));
   if(pq.empty()||pq.top()<r)return false;pq.pop();
 }
 return pq.empty();
}
bool canHi(int j,int r){
 V h=H;h[j]=min(h[j],r);
 for(int t=n-1;t>=0;t--){int i=top[t];if(L[i]>h[i])return false;for(int v:pre[i])h[v]=min(h[v],h[i]-1);}
 return edf(L,h);
}
bool canLo(int j,int r){
 V l=L;l[j]=max(l[j],r);
 for(int t=0;t<n;t++){int i=top[t];if(l[i]>H[i])return false;for(int v:post[i])l[v]=max(l[v],l[i]+1);}
 return edf(l,H);
}
void extrema(){
 E=L;F=H;
 if(!edf(L,H))throw logic_error("structural infeasible");
 for(int j=0;j<n;j++){
   int l=L[j],h=H[j];while(l<h){int r=(l+h)/2;if(canHi(j,r))h=r;else l=r+1;}E[j]=l;
   l=L[j],h=H[j];while(l<h){int r=(l+h+1)/2;if(canLo(j,r))l=r;else h=r-1;}F[j]=l;
 }
}
vector<V> chains;
void cover(){
 int mt[N];fill_n(mt,n,-1);
 for(int i=0;i<n;i++){Bits seen;auto aug=[&](auto&& f,int u)->bool{
   for(size_t j=desc[u]._Find_first();j<(size_t)n;j=desc[u]._Find_next(j))if(!seen[j]){seen.set(j);if(mt[j]<0||f(f,mt[j])){mt[j]=u;return true;}}
   return false;};aug(aug,i);}
 int nx[N];fill_n(nx,n,-1);for(int i=0;i<n;i++)if(mt[i]>=0)nx[mt[i]]=i;
 for(int i=0;i<n;i++)if(mt[i]<0){V c;for(int a=i;a>=0;a=nx[a])c.push_back(a);chains.push_back(move(c));}
}
constexpr I CAP=1000000000;
I binom[N][N];
void comb(){
 for(int t=0;t<=n;t++){binom[t][0]=binom[t][t]=1;for(int j=1;j<t;j++)binom[t][j]=min(CAP,binom[t-1][j]+binom[t-1][j-1]);}
}
I cut_count(int t,V&lo,V&hi){
 lo.clear();hi.clear();int need=t;int unit=0;
 vector<int> width;
 for(auto& c:chains){
  int l=0,h=0;for(int j:c){l+=F[j]<t;h+=E[j]<t;}
  lo.push_back(l);hi.push_back(h);need-=l;
  if(h-l==1)unit++;else if(h>l)width.push_back(h-l);
 }
 if(need<0)return 0;
 int total=unit+accumulate(width.begin(),width.end(),0);if(need>total)return 0;
 if(width.empty())return binom[unit][need];
 // Complement increments if target near upper end; symmetric cardinality count.
 need=min(need,total-need);
 vector<I>a(need+1),b(need+1);a[0]=1;int upto=0;
 for(int w:width){I rolling=0;int upto2=min(need,upto+w);
   for(int x=0;x<=upto2;x++){if(x<=upto)rolling+=a[x];if(x>w&&x-w-1<=upto)rolling-=a[x-w-1];b[x]=min(CAP,rolling);}
   upto=upto2;swap(a,b);
 }
 I cnt=0;for(int x=max(0,need-unit);x<=min(need,upto);x++){I t=min(CAP,a[x]*binom[unit][need-x]);cnt=min(CAP,cnt+t);}return cnt;
}
bool structural(const Bits&p,int t){
 for(size_t j=p._Find_first();j<(size_t)n;j=p._Find_next(j))if((anc[j]&~p).any())return false;
 Bits s;for(int j=0;j<n;j++)s[j]=!p[j];
 return edf(E,F,&p,0,t)&&edf(E,F,&s,t,n);
}
I enumerate_cut(int t,const V&lo,const V&hi){
 int k=chains.size();V mn(k+1),mx(k+1);
 for(int j=k-1;j>=0;j--){mn[j]=mn[j+1]+lo[j];mx[j]=mx[j+1]+hi[j];}
 I count=0;Bits p;
 auto dfs=[&](auto&&f,int a,int rem)->void{
   if(a==k){if(rem==0&&structural(p,t))count++;return;}
   int l=max(lo[a],rem-mx[a+1]),h=min(hi[a],rem-mn[a+1]);
   for(int j=0;j<l;j++)p.set(chains[a][j]);
   for(int x=l;x<=h;x++){if(x>l)p.set(chains[a][x-1]);f(f,a+1,rem-x);}
   for(int j=0;j<h;j++)p.reset(chains[a][j]);
 };
 dfs(dfs,0,t);return count;
}
struct Val{I c=0,g=0,r=0;};
Val ev(const V&p){
 Val v{C0,0,0};I o=0;for(int t=0;t<n;t++){int j=p[t];v.c+=o*P[j];o+=O[j];if(t){v.g+=G[p[t-1]][j];v.r+=R[p[t-1]][j];}}return v;
}
bool valid(const V&p){
 if((int)p.size()!=n)return false;Bits seen;
 for(int t=0;t<n;t++){int j=p[t];if(j<0||j>=n||seen[j]||rawL[j]>t||rawH[j]<t||(anc[j]&~seen).any())return false;seen.set(j);}
 return ev(p).c<=B;
}
long double sc(Val v){return 100.L*(Q+(long double)v.g)/max(1LL,Q+100000LL*(n-1))*expl(-(long double)v.c/B-(long double)v.r/500000);}
long long audPaths=0;bool auditOK=true;
void audit(){
 if(n>10)return;
 V minr(n,n),maxr(n,-1),p;Bits used;
 vector<set<string>> sets(n+1);
 auto dfs=[&](auto&& f,int t)->void{
   if(t==n){++audPaths;Bits w;sets[0].insert(w.to_string());for(int k=0;k<n;k++){minr[p[k]]=min(minr[p[k]],k);maxr[p[k]]=max(maxr[p[k]],k);w.set(p[k]);sets[k+1].insert(w.to_string());}return;}
   for(int j=0;j<n;j++)if(!used[j]&&rawL[j]<=t&&t<=rawH[j]&&!(anc[j]&~used).any()){
    used.set(j);p.push_back(j);f(f,t+1);p.pop_back();used.reset(j);}
 };
 dfs(dfs,0);
 if(minr!=E||maxr!=F)auditOK=false;
 for(int t=1;t<n;t++){V l,h;I u=cut_count(t,l,h);if(u<(I)sets[t].size()||enumerate_cut(t,l,h)!=(I)sets[t].size())auditOK=false;}
}
int main(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(nullptr);if(!read())return 2;
 extrema();cover();comb();if(argc>1&&string(argv[1])=="audit")audit();
 int oldShrink=0,exactShrink=0,point=0,forced=0,rawForced=0,propForced=0,largest=0,prt=0;
 I central=CAP,global=CAP;int bestT=n/2,centralHits=0,cutSmall=0;V lo,hi;
 for(int j=0;j<n;j++){oldShrink+=(L[j]-rawL[j])+(rawH[j]-H[j]);exactShrink+=E[j]-L[j]+H[j]-F[j];point+=E[j]==F[j];}
 for(int t=1;t<n;t++){
   int raw=0,prop=0,amb=0;for(int j=0;j<n;j++){raw+=rawL[j]<t&&t<=rawH[j];prop+=L[j]<t&&t<=H[j];amb+=E[j]<t&&t<=F[j];}
   if(raw==0)rawForced++;if(prop==0)propForced++;
   if(amb==0){forced++;largest=max(largest,t-prt);prt=t;}
   I u=cut_count(t,lo,hi);global=min(global,u);
   if(u<=100)cutSmall++;
   if(4*t>=n&&4*t<=3*n){if(u<=100)centralHits++;if(u<central||(u==central&&abs(2*t-n)<abs(2*bestT-n))){central=u;bestT=t;}}
 }
 largest=max(largest,n-prt);
 I bestExact=-1;if(n>1&&central<=2000){cut_count(bestT,lo,hi);bestExact=enumerate_cut(bestT,lo,hi);if(bestExact<=0||bestExact>central)auditOK=false;}
 vector<V> routes;
 for(int a=1;a<argc;a++)if(string(argv[a])!="audit"){
   ifstream f(argv[a]);V p;int j;while(f>>j)p.push_back(j-1);if(valid(p)&&find(routes.begin(),routes.end(),p)==routes.end())routes.push_back(move(p));
 }
 long long tested=0,shared=0,nontrivial=0,spliced=0,winPair=0,winAll=0;long double best=-1,bestSp=-1;
 for(auto&p:routes)best=max(best,sc(ev(p)));bestSp=best;
 for(size_t a=0;a<routes.size();a++)for(size_t b=0;b<routes.size();b++)if(a!=b){
  auto&p=routes[a];auto&q=routes[b];Bits P1,P2;long double ref=max(sc(ev(p)),sc(ev(q)));
  int prefixDiff=0,suffixDiff=0;for(int j=0;j<n;j++)suffixDiff+=p[j]!=q[j];
  for(int t=1;t<n;t++){
    P1.set(p[t-1]);P2.set(q[t-1]);if(p[t-1]!=q[t-1]){prefixDiff++;suffixDiff--;}++tested;
    if(P1!=P2)continue;++shared;
    if(!prefixDiff||!suffixDiff)continue;++nontrivial;
    V x(p.begin(),p.begin()+t);x.insert(x.end(),q.begin()+t,q.end());
    // Explicit original structural validation: any violation would refute splice theorem.
    Bits seen;for(int r=0;r<n;r++){int j=x[r];if(seen[j]||rawL[j]>r||rawH[j]<r||(anc[j]&~seen).any())throw logic_error("unsafe splice");seen.set(j);}
    Val z=ev(x);if(z.c>B)continue;++spliced;long double f=sc(z);
    if(f>ref+1e-12L)winPair++;if(f>best+1e-12L)winAll++;bestSp=max(bestSp,f);
  }
 }
 cout<<setprecision(18)<<"{\"n\":"<<n<<",\"chains\":"<<chains.size()<<",\"old_shrink\":"<<oldShrink<<",\"exact_shrink\":"<<exactShrink<<",\"fixed_rank\":"<<point<<",\"raw_forced_cuts\":"<<rawForced<<",\"prop_forced_cuts\":"<<propForced<<",\"forced_cuts\":"<<forced<<",\"largest_block\":"<<largest<<",\"global_min_cut_upper\":"<<global<<",\"central_min_cut_upper\":"<<central<<",\"best_central_cut\":"<<bestT<<",\"best_central_exact\":"<<bestExact<<",\"central_cuts_le100\":"<<centralHits<<",\"all_cuts_le100\":"<<cutSmall<<",\"routes\":"<<routes.size()<<",\"pair_cuts\":"<<tested<<",\"shared\":"<<shared<<",\"nontrivial\":"<<nontrivial<<",\"budget_legal\":"<<spliced<<",\"win_pair\":"<<winPair<<",\"win_all\":"<<winAll<<",\"best_parent\":"<<best<<",\"best_splice\":"<<bestSp<<",\"edf_tests\":"<<tests<<",\"audit_ok\":"<<(auditOK?"true":"false")<<",\"audit_paths\":"<<audPaths<<"}\n";
 return auditOK?0:3;
}
