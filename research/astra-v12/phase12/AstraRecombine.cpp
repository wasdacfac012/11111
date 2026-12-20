// Standalone exact two-parent arc/position matching fusion (subject to subset/time cap).
// g++ -std=c++17 -O3 -march=native AstraRecombine.cpp -o recombine
// ./recombine 0.16 parent1.out parent2.out ... < instance.in
// Parents MUST be valid routes generated from the same input inside an enclosing timed solve.
#include <bits/stdc++.h>
using namespace std;using I=long long; using Path=vector<int>;const int N=505;
int n,Q;I B,C0;int O[N],P[N],L[N],H[N],G[N][N],R[N][N];vector<pair<int,int>>prec;
using Clock=chrono::steady_clock;auto start=Clock::now();double elapsed(){return chrono::duration<double>(Clock::now()-start).count();}
double deadline=.16;long long examined[2]={},legal[2]={},improved[2]={};
struct V{I c,g,r;};
V eval(const Path&p){V z{C0,0,0};I s=0;for(int t=0;t<n;t++){int i=p[t];z.c+=s*P[i];s+=O[i];if(t)z.g+=G[p[t-1]][i],z.r+=R[p[t-1]][i];}return z;}
double util(V z){return z.c>B||Q+z.g<=0?-1e100:log(double(Q+z.g))-double(z.c)/B-z.r/500000.;}
bool valid(const Path&p){if(int(p.size())!=n)return false;int pos[N];fill(pos,pos+n,-1);for(int t=0;t<n;t++){int i=p[t];if(i<0||i>=n||pos[i]>=0||t<L[i]||t>H[i])return false;pos[i]=t;}for(auto [a,b]:prec)if(pos[a]>pos[b])return false;return eval(p).c<=B;}
void read(){I init;cin>>n>>init>>B;for(int i=0;i<n;i++){double q;int f;cin>>q>>O[i]>>P[i]>>f;Q+=llround(q*1000);C0+=init*P[i]+1LL*f*O[i];}for(int i=0;i<n;i++)for(int j=0;j<n;j++){double x;cin>>x;G[i][j]=llround(x*1000);}for(int i=0;i<n;i++)for(int j=0;j<n;j++){double x;cin>>x;R[i][j]=llround(x*1000);}int m;cin>>m;while(m--){int a,b;cin>>a>>b;prec.push_back({a-1,b-1});}for(int i=0;i<n;i++){cin>>L[i]>>H[i];L[i]--;H[i]--;}}
// Two assignments map row -> col. Return row-connected alternating cycles.
vector<vector<int>>cycles(const Path&a,const Path&b){int k=a.size();vector<int>own(k);for(int i=0;i<k;i++)own[a[i]]=i;vector<char>seen(k);vector<vector<int>>cs;for(int i=0;i<k;i++)if(!seen[i]){vector<int>c;for(int j=i;!seen[j];j=own[b[j]]){seen[j]=1;c.push_back(j);}if(c.size()>1)cs.push_back(move(c));}return cs;}
Path best;double bs=-1e100;void offer(Path&p,int mode){++examined[mode];if(!valid(p))return;++legal[mode];double s=util(eval(p));if(s>bs+1e-13){best=p;bs=s;++improved[mode];}}
Path succ(const Path&p){Path a(n+1);a[n]=p[0];for(int t=1;t<n;t++)a[p[t-1]]=p[t];a[p[n-1]]=n;return a;}
// A full cycle cover produces a route iff walking from dummy visits all n real tasks.
Path route(const Path&a){Path p;int x=a[n];while(x!=n&&int(p.size())<n){p.push_back(x);x=a[x];}if(x!=n||int(p.size())!=n)return {};return p;}
void arc(const Path&pp,const Path&qq){auto a=succ(pp),b=succ(qq);auto cs=cycles(a,b);int k=cs.size();if(k<2)return;Path w=a; // enumerate Gray code all subsets for modest k; else exact single/pair flips and deterministic sampled subsets.
 if(k<=19){uint64_t old=0;for(uint64_t s=1;s<(1ULL<<k);s++){uint64_t m=s^(s>>1),f=m^old;int i=__builtin_ctzll(f);for(int v:cs[i])w[v]=(m&f)?b[v]:a[v];old=m;auto p=route(w);offer(p,0);if((s&127)==0&&elapsed()>deadline)return;}}
 else {for(int i=0;i<k;i++){for(int v:cs[i])w[v]=b[v];auto p=route(w);offer(p,0);for(int j=0;j<i;j++){for(int v:cs[j])w[v]=b[v];auto p=route(w);offer(p,0);for(int v:cs[j])w[v]=a[v];if(elapsed()>deadline)return;}for(int v:cs[i])w[v]=a[v];}}
}
void slots(const Path&a,const Path&b){auto cs=cycles(a,b);int k=cs.size();if(k<2)return;int pa[N],pb[N],id[N];fill(id,id+n,-1);for(int t=0;t<n;t++)pa[a[t]]=t,pb[b[t]]=t;for(int i=0;i<k;i++)for(int t:cs[i])id[a[t]]=i;
 // A violating cross-parent precedence edge induces an implication between switch bits.
 // Fixed tasks cannot participate in a cross violation: each parent is valid.
 vector<bitset<N>>need(k);for(int i=0;i<k;i++)need[i].set(i);for(auto [i,j]:prec)if(id[i]!=id[j]){
   if(pa[i]>=pb[j]){if(id[i]<0||id[j]<0)abort();need[id[j]].set(id[i]);}
   if(pb[i]>=pa[j]){if(id[i]<0||id[j]<0)abort();need[id[i]].set(id[j]);}}
 for(int i=0;i<k;i++)for(int j=0;j<k;j++)if(need[j][i])need[j]|=need[i];
 vector<int>group(k,-1);vector<vector<int>>items;for(int i=0;i<k;i++)if(group[i]<0){int g=items.size();items.push_back({});for(int j=i;j<k;j++)if(need[i][j]&&need[j][i]){group[j]=g;for(int t:cs[j])items.back().push_back(t);}}
 int m=items.size();if(m<2)return;vector<bitset<N>>req(m);for(int i=0;i<k;i++)for(int j=0;j<k;j++)if(need[i][j])req[group[i]].set(group[j]);
 Path p=a;
 if(m<=22){vector<uint64_t>req64(m);for(int i=0;i<m;i++)req64[i]=req[i].to_ullong();uint64_t old=0;for(uint64_t s=1;s<(1ULL<<m);s++){uint64_t mask=s^(s>>1),f=mask^old;int i=__builtin_ctzll(f);for(int t:items[i])p[t]=(mask&f)?b[t]:a[t];old=mask;bool ok=true;for(uint64_t z=mask;z;z&=z-1)if(req64[__builtin_ctzll(z)]&~mask){ok=false;break;}if(ok)offer(p,1);if((s&127)==0&&elapsed()>deadline)return;}}
 else { // closure of one or two SCCs; if time remains, complementary choices from donor.
  auto build=[&](bitset<N>mask){p=a;for(int i=0;i<m;i++)if(mask[i])for(int t:items[i])p[t]=b[t];offer(p,1);};
  for(int i=0;i<m;i++){build(req[i]);for(int j=0;j<i;j++){build(req[i]|req[j]);if(elapsed()>deadline)return;}}}
}
int main(int argc,char**argv){ios::sync_with_stdio(false);cin.tie(nullptr);if(argc<4)return 2;deadline=stod(argv[1]);read();vector<Path>parents;for(int k=2;k<argc;k++){Path p(n);ifstream f(argv[k]);for(int&i:p){f>>i;--i;}if(valid(p)){parents.push_back(p);if(util(eval(p))>bs){best=p;bs=util(eval(p));}}}if(best.empty())return 3;double initial=bs;int sz=parents.size();for(int i=0;i<sz&&elapsed()<deadline;i++)for(int j=0;j<i&&elapsed()<deadline;j++){if(parents[i]==parents[j])continue;slots(parents[i],parents[j]);if(elapsed()<deadline)arc(parents[i],parents[j]);if(elapsed()<deadline&&best!=parents[i]&&best!=parents[j]){Path cur=best;slots(cur,parents[i]);if(elapsed()<deadline){cur=best;arc(cur,parents[j]);}}}
 for(int i=0;i<n;i++)cout<<best[i]+1<<(i+1==n?'\n':' ');cerr<<setprecision(12)<<"parent="<<initial<<" best="<<bs<<" arc="<<examined[0]<<'/'<<legal[0]<<'/'<<improved[0]<<" slot="<<examined[1]<<'/'<<legal[1]<<'/'<<improved[1]<<" time="<<elapsed()<<'\n';}
