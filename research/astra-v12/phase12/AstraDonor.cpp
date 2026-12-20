// Independent donor-induced interval recombination, C++17.
// Build: g++ -std=c++17 -O3 -march=native AstraDonor.cpp -o donor
// Usage: donor TIME parent1.out parent2.out [more parents...] < instance.in
// Parents are produced from this same input in the enclosing timed run, not stored answers.
#include <bits/stdc++.h>
using namespace std;using I=long long;using Path=vector<int>;const int N=505;
int n,Q,O[N],P[N],L[N],H[N],G[N][N],R[N][N];I B,C0;vector<pair<int,int>>prec;
using Clock=chrono::steady_clock;auto start=Clock::now();double sec(){return chrono::duration<double>(Clock::now()-start).count();}double deadline=.4;
struct V{I c=0,g=0,r=0;V operator+(V x)const{return {c+x.c,g+x.g,r+x.r};}V operator-(V x)const{return {c-x.c,g-x.g,r-x.r};}bool operator==(V x)const{return c==x.c&&g==x.g&&r==x.r;}};
V eval(const Path&p){V z{C0,0,0};I s=0;for(int t=0;t<n;t++){int i=p[t];z.c+=s*P[i];s+=O[i];if(t)z.g+=G[p[t-1]][i],z.r+=R[p[t-1]][i];}return z;}
bool valid(const Path&p){if(int(p.size())!=n)return false;int pos[N];fill(pos,pos+n,-1);for(int i=0;i<n;i++){int x=p[i];if(x<0||x>=n||pos[x]>=0||i<L[x]||i>H[x])return false;pos[x]=i;}for(auto [a,b]:prec)if(pos[a]>=pos[b])return false;return eval(p).c<=B;}
double score(V z){if(z.c>B)return -1e100;if(Q+z.g<=0)return -1e90;return log(double(Q+z.g))-double(z.c)/B-z.r/500000.;}
void read(){I init;cin>>n>>init>>B;for(int i=0;i<n;i++){double q;int f;cin>>q>>O[i]>>P[i]>>f;Q+=llround(q*1000);C0+=init*P[i]+1LL*f*O[i];}for(int i=0;i<n;i++)for(int j=0;j<n;j++){double x;cin>>x;G[i][j]=llround(x*1000);}for(int i=0;i<n;i++)for(int j=0;j<n;j++){double x;cin>>x;R[i][j]=llround(x*1000);}int m;cin>>m;while(m--){int a,b;cin>>a>>b;prec.push_back({a-1,b-1});}for(int i=0;i<n;i++){cin>>L[i]>>H[i];L[i]--;H[i]--;}}
struct Fenwick{I o[N]={},p[N]={};int c[N]={};void insert(int k,int x){for(++k;k<=n;k+=k&-k)o[k]+=O[x],p[k]+=P[x],c[k]++;}tuple<I,I,int>prefix(int k){I a=0,b=0;int d=0;for(;k;k-=k&-k)a+=o[k],b+=p[k],d+=c[k];return {a,b,d};}};
// Two minima: pos-L and H-pos for all present rank keys. Inactive leaves get large sentinels;
// a suffix insertion shifts all existing tasks to the right by one. Point insertion overwrites
// sentinel and pending shifts, so query at root gives exact window feasibility.
struct Slack{const int Z=1<<26;int lo[4*N],hi[4*N],lazy[4*N];Slack(){fill(lo,lo+4*N,Z);fill(hi,hi+4*N,Z);fill(lazy,lazy+4*N,0);}void apply(int i,int d){lo[i]+=d;hi[i]-=d;lazy[i]+=d;}void push(int i){if(lazy[i]){apply(i*2,lazy[i]);apply(i*2+1,lazy[i]);lazy[i]=0;}}void pull(int i){lo[i]=min(lo[i*2],lo[i*2+1]);hi[i]=min(hi[i*2],hi[i*2+1]);}void add(int i,int l,int r,int k){if(r<k)return;if(l>=k){apply(i,1);return;}push(i);int m=(l+r)/2;add(i*2,l,m,k);add(i*2+1,m+1,r,k);pull(i);}void set(int i,int l,int r,int k,int a,int b){if(l==r){lo[i]=a;hi[i]=b;lazy[i]=0;return;}push(i);int m=(l+r)/2;if(k<=m)set(i*2,l,m,k,a,b);else set(i*2+1,m+1,r,k,a,b);pull(i);}void insert(int key,int lower,int upper){if(key+1<n)add(1,0,n-1,key+1);set(1,0,n-1,key,lower,upper);}bool valid(){return lo[1]>=0&&hi[1]>=0;}};
struct Interval{int l,r;V d;};
long long scanned=0,geometry=0,changed=0,multi=0,pairCount=0;Path best;V bv;double bestScore;
void offer(const Path&p,V expected){if(!valid(p))abort();V real=eval(p);if(!(expected==real))abort();double s=score(real);if(s>bestScore+1e-13){best=p;bv=real;bestScore=s;}}
void arrange(Path&p,const Path&base,const int*rank,int l,int r){copy(base.begin()+l,base.begin()+r+1,p.begin()+l);sort(p.begin()+l,p.begin()+r+1,[&](int a,int b){return rank[a]<rank[b];});}
Path combine(const Path&A,const Path&D){Path base=A,donor=D; // copy: global best may be modified by offer.
 int rank[N],byRank[N];for(int i=0;i<n;i++)rank[donor[i]]=i,byRank[i]=donor[i];V old=eval(base);vector<vector<Interval>>end(n+1);int bl=-1,br=-1;double single=bestScore;V sv;
 for(int l=0;l<n;l++){if(sec()>deadline)break;Fenwick fw;Slack slack;set<int>active;I totalP=0,origO=0;V x{},y{};
   for(int r=l;r<n;r++){int i=base[r],k=rank[i];auto [a,b,c]=fw.prefix(k);y.c+=a*P[i]+1LL*O[i]*(totalP-b);x.c+=origO*P[i];origO+=O[i];totalP+=P[i];fw.insert(k,i);slack.insert(k,l+c-L[i],H[i]-(l+c));auto at=active.lower_bound(k);int prev=at==active.begin()?-1:byRank[*std::prev(at)],next=at==active.end()?-1:byRank[*at];if(prev>=0){y.g+=G[prev][i];y.r+=R[prev][i];}if(next>=0){y.g+=G[i][next];y.r+=R[i][next];}if(prev>=0&&next>=0){y.g-=G[prev][next];y.r-=R[prev][next];}active.insert(at,k);if(r>l){x.g+=G[base[r-1]][i];x.r+=R[base[r-1]][i];}++scanned;
#ifdef ASTRA_DONOR_TEST
     {Path aud=base;arrange(aud,base,rank,l,r);bool wok=true;for(int z=l;z<=r;z++)if(z<L[aud[z]]||z>H[aud[z]])wok=false;assert(wok==slack.valid());}
#endif
     if(!slack.valid())continue;++geometry;V delta=y-x;if(r==l)continue;int f=byRank[*active.begin()],e=byRank[*active.rbegin()];if(l>0){delta.g+=G[base[l-1]][f]-G[base[l-1]][base[l]];delta.r+=R[base[l-1]][f]-R[base[l-1]][base[l]];}if(r+1<n){delta.g+=G[e][base[r+1]]-G[base[r]][base[r+1]];delta.r+=R[e][base[r+1]]-R[base[r]][base[r+1]];}
     
#ifdef ASTRA_DONOR_TEST
     {Path aud=base;arrange(aud,base,rank,l,r);assert(eval(aud)==old+delta);int pp[N];for(int z=0;z<n;z++)pp[aud[z]]=z;for(auto [a,b]:prec)assert(pp[a]<pp[b]);}
#endif
     if(!delta.c&&!delta.g&&!delta.r)continue;++changed;V v=old+delta;double s=score(v);if(s>single+1e-13){single=s;bl=l;br=r;sv=v;}end[r+1].push_back({l,r,delta});}
 }
 if(bl>=0){Path p=base;arrange(p,base,rank,bl,br);offer(p,sv);}
 // Weighted interval scheduling: nonadjacent replacement intervals are independent,
 // with >=1 fixed task between them. Their exact (cost,gain,risk) deltas add.
 // For each fixed supporting tangent and eta, exact linear restricted DP.
 double h=max(1LL,Q+old.g);auto dp=[&](double eta){vector<double>dp(n+1);vector<V>val(n+1);vector<const Interval*>take(n+1,nullptr);for(int r=1;r<=n;r++){dp[r]=dp[r-1];val[r]=val[r-1];for(auto &e:end[r]){int b=max(0,e.l-1);double w=dp[b]+e.d.g/h-e.d.r/500000.-eta*e.d.c/B;if(w>dp[r]+1e-14){dp[r]=w;val[r]=val[b]+e.d;take[r]=&e;}}}V q=old+val[n];if(q.c<=B&&score(q)>bestScore+1e-13){Path p=base;for(int r=n;r>0;){if(take[r]){auto&e=*take[r];arrange(p,base,rank,e.l,e.r);r=max(0,e.l-1);}else r--;}++multi;offer(p,q);}return q.c;};
 if(sec()<deadline){I c=dp(1.);if(c>B){double lo=1.,hi=2.;while(sec()<deadline&&hi<256&&dp(hi)>B)lo=hi,hi*=2;for(int k=0;k<8&&sec()<deadline;k++){double md=(lo+hi)*.5;if(dp(md)>B)lo=md;else hi=md;}}}
 ++pairCount;return best;
}
int main(int argc,char**argv){ios::sync_with_stdio(false);cin.tie(nullptr);if(argc<4)return 2;deadline=stod(argv[1]);read();vector<Path>ps;for(int k=2;k<argc;k++){Path p(n);ifstream f(argv[k]);for(int&i:p){f>>i;--i;}if(valid(p))ps.push_back(p);}if(ps.empty())return 3;best=*max_element(ps.begin(),ps.end(),[](const Path&a,const Path&b){return score(eval(a))<score(eval(b));});bv=eval(best);bestScore=score(bv);double initial=bestScore;vector<pair<int,int>>pairs;for(int i=0;i<int(ps.size());i++)for(int j=0;j<int(ps.size());j++)if(i!=j&&ps[i]!=ps[j])pairs.push_back({i,j});for(auto [i,j]:pairs){if(sec()>deadline)break;combine(ps[i],ps[j]);}for(int pass=0;pass<2&&sec()<deadline;pass++){double before=bestScore;for(auto&p:ps)if(best!=p&&sec()<deadline)combine(best,p);if(bestScore<=before+1e-13)break;}
 for(int i=0;i<n;i++)cout<<best[i]+1<<(i+1==n?'\n':' ');cerr<<setprecision(12)<<"initial="<<initial<<" final="<<bestScore<<" scanned="<<scanned<<" geometry="<<geometry<<" changed="<<changed<<" multi="<<multi<<" pairs="<<pairCount<<" sec="<<sec()<<'\n';return 0;}
