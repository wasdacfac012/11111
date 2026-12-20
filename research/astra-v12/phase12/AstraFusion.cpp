// AstraFusion: standalone C++17 experimental primal QAP/fusion solver.
// No external answer read; optional --seed-file used only in explicitly separate warm-start experiments.
// Build: g++ -std=c++17 -O3 -march=native AstraFusion.cpp -o fusion
#include <bits/stdc++.h>
using namespace std; using I=long long;
const int N=505; int n,Q; I B,C0; int O[N],P[N],L[N],H[N],G[N][N],R[N][N];
vector<int> in[N],out[N],top;
using Path=vector<int>; using Clock=chrono::steady_clock;
auto start=Clock::now();double sec(){return chrono::duration<double>(Clock::now()-start).count();}
mt19937_64 eng(1);double rnd(){return generate_canonical<double,52>(eng);}
struct Val{I c=0,g=0,r=0;Val operator+(const Val&x)const{return {c+x.c,g+x.g,r+x.r};}Val operator-(const Val&x)const{return {c-x.c,g-x.g,r-x.r};}};
Val eval(const Path&p){Val z{C0,0,0};I s=0;for(int t=0;t<n;t++){int a=p[t];z.c+=s*P[a];s+=O[a];if(t){z.g+=G[p[t-1]][a];z.r+=R[p[t-1]][a];}}return z;}
bool valid(const Path&p){if((int)p.size()!=n)return false;int seen[N];fill(seen,seen+n,-1);for(int t=0;t<n;t++){int i=p[t];if(i<0||i>=n||seen[i]>=0||t<L[i]||t>H[i])return false;for(int j:in[i])if(seen[j]<0)return false;seen[i]=t;}return true;}
double util(Val z){if(Q+z.g<=0)return -1e50;return log(double(Q+z.g))-double(z.c)/B-z.r/500000.;}
bool better(Val a,Val b){if(a.c>B||b.c>B){if(a.c!=b.c)return a.c<b.c;}return util(a)>util(b)+1e-12;}
void read(){I initial;cin>>n>>initial>>B;for(int i=0;i<n;i++){double q;int f;cin>>q>>O[i]>>P[i]>>f;Q+=llround(q*1000);C0+=initial*P[i]+1LL*f*O[i];}for(int i=0;i<n;i++)for(int j=0;j<n;j++){double x;cin>>x;G[i][j]=llround(x*1000);}for(int i=0;i<n;i++)for(int j=0;j<n;j++){double x;cin>>x;R[i][j]=llround(x*1000);}int m;cin>>m;int d[N]={};while(m--){int a,b;cin>>a>>b;--a;--b;in[b].push_back(a);out[a].push_back(b);d[b]++;}for(int i=0;i<n;i++){cin>>L[i]>>H[i];--L[i];--H[i];if(!d[i])top.push_back(i);}for(int k=0;k<(int)top.size();k++){int i=top[k];for(int j:out[i]){L[j]=max(L[j],L[i]+1);if(!--d[j])top.push_back(j);}}for(int k=n-1;k>=0;k--)for(int j:out[top[k]])H[top[k]]=min(H[top[k]],H[j]-1);}
// Hall frontier: among released tasks whose predecessors are done, deadlines <= first
// tight deadline preserve interval feasibility. Any matching on tightened windows admits EDF.
Path init(double w,double noise){int d[N],cnt[N]={};bool used[N]={};for(int i=0;i<n;i++){d[i]=in[i].size();cnt[H[i]]++;}Path path;I s=0,remO=accumulate(O,O+n,0LL),remP=accumulate(P,P+n,0LL);double x=max(1,Q+80000*(n-1));
 for(int t=0;t<n;t++){int tight=n-1,k=0;for(int h=t;h<n;h++){k+=cnt[h];if(k>=h-t+1){tight=h;break;}}int best=-1;double bm=-1e99;
 for(int j=0;j<n;j++)if(!used[j]&&!d[j]&&L[j]<=t&&H[j]<=tight){double g=t?(G[path.back()][j]/x-R[path.back()][j]/500000.):0.;
 // Exact star derivative for moving j ahead of all suffix items, with a tiny deadline tie-break.
 double cost=(double(O[j])*remP-double(P[j])*remO)/B;double v=g-w*cost+noise*(rnd()-.5)/n-1e-10*H[j];if(v>bm){best=j;bm=v;}}
 if(best<0)return {};path.push_back(best);used[best]=1;cnt[H[best]]--;for(int j:out[best])d[j]--;s+=O[best];remO-=O[best];remP-=P[best];}
 return path;}
// Dense maximum-weight assignment with explicit impossible entries. O(m^3).
vector<int> assign(const vector<vector<double>>&a){int m=a.size();const double INF=1e90;vector<double>u(m+1),v(m+1),mv(m+1);vector<int>p(m+1),way(m+1),res(m);vector<char>used(m+1);
 for(int i=1;i<=m;i++){p[0]=i;fill(mv.begin(),mv.end(),INF);fill(used.begin(),used.end(),0);int j0=0;
 do{used[j0]=1;int i0=p[j0],j1=0;double delta=INF;auto *row=a[i0-1].data();for(int j=1;j<=m;j++)if(!used[j]){double cur=-row[j-1]-u[i0]-v[j];if(cur<mv[j]){mv[j]=cur;way[j]=j0;}if(mv[j]<delta){delta=mv[j];j1=j;}}if(j1==0||delta>=INF/2)return {};for(int j=0;j<=m;j++){if(used[j])u[p[j]]+=delta,v[j]-=delta;else mv[j]-=delta;}j0=j1;}while(p[j0]);
 do{int j1=way[j0];p[j0]=p[j1];j0=j1;}while(j0);}
 for(int j=1;j<=m;j++)res[p[j]-1]=j-1;return res;}
int attempts=0,changes=0,checks=0;double endtime=3.95;
Path fuse(const Path&p,const Path&q){ // exact quadratic coefficients in cycle-choice bits.
 ++checks;Val base=eval(p),best=base;Path bp=p;if(better(eval(q),best)){bp=q;best=eval(q);}int pos[N];for(int t=0;t<n;t++)pos[p[t]]=t;bool seen[N]={};vector<vector<int>> cyc;
 for(int t=0;t<n;t++)if(!seen[t]){vector<int>c;for(int j=t;!seen[j];j=pos[q[j]]){seen[j]=1;c.push_back(j);}if(c.size()>1)cyc.push_back(move(c));}
 int k=cyc.size();if(k==0)return p;if(k>22){ // many independent cycles; coordinate selection exact score per proposal.
   Path b=p;Val bv=base;vector<int>ord(k);iota(ord.begin(),ord.end(),0);for(int pass=0;pass<2;pass++){shuffle(ord.begin(),ord.end(),eng);for(int i:ord){for(int t:cyc[i])b[t]=b[t]==p[t]?q[t]:p[t];Val z=eval(b);if(better(z,bv)){bv=z;if(better(z,best)){bp=b;best=z;}}else for(int t:cyc[i])b[t]=b[t]==p[t]?q[t]:p[t];}if(sec()>endtime)break;}return bp;
 }
 vector<Val>a(k);vector<vector<Val>>w(k,vector<Val>(k));Path b=p;for(int i=0;i<k;i++){for(int t:cyc[i])b[t]=q[t];a[i]=eval(b)-base;for(int t:cyc[i])b[t]=p[t];}
 // Coefficients are unnecessary if k==1; all possible masks already checked.
 if(k==1)return bp;
 for(int i=0;i<k;i++){for(int t:cyc[i])b[t]=q[t];for(int j=0;j<i;j++){for(int t:cyc[j])b[t]=q[t];w[i][j]=w[j][i]=eval(b)-base-a[i]-a[j];for(int t:cyc[j])b[t]=p[t];}for(int t:cyc[i])b[t]=p[t];}
 // Exact enumeration at most 2^14; for larger sets, exact coordinate ascent in the quadratic model.
 uint64_t mask=0,win=0;Val z=base;if(k<=14){for(uint64_t s=1;s<(1ULL<<k);s++){uint64_t next=s^(s>>1),diff=next^mask;int i=__builtin_ctzll(diff);Val d=a[i];for(uint64_t rest=mask&~diff;rest;rest&=rest-1)d=d+w[i][__builtin_ctzll(rest)];z=next&diff?z+d:z-d;mask=next;if(better(z,best)){best=z;win=mask;} } }
 else {for(int pass=0;pass<3;pass++){bool change=false;for(int i=0;i<k;i++){Val d=a[i];for(uint64_t rest=mask&~(1ULL<<i);rest;rest&=rest-1)d=d+w[i][__builtin_ctzll(rest)];Val v=(mask>>i&1)?z-d:z+d;if(better(v,z)){z=v;mask^=1ULL<<i;change=true;if(better(z,best)){best=z;win=mask;}}}if(!change)break;}}
 if(win){bp=p;for(int i=0;i<k;i++)if(win>>i&1)for(int t:cyc[i])bp[t]=q[t];if(eval(bp).c!=best.c||eval(bp).g!=best.g||eval(bp).r!=best.r)abort();}
 return bp;
}
// Fractional expansion of the exact objective QAP. X represented as a mixture of at most
// iterations+1 permutations, so gradients use O(n^2 * iterations) rather than dense O(n^3).
struct State{vector<Path> comp;vector<double> weight;vector<double>o,p;double g,r,c;};
State form(vector<Path> comp,vector<double>w){State s;s.comp=move(comp);s.weight=move(w);s.o.assign(n,0);s.p.assign(n,0);s.g=0;s.r=0;s.c=C0;for(int t=0;t<n;t++)for(int k=0;k<(int)s.comp.size();k++){int i=s.comp[k][t];s.o[t]+=s.weight[k]*O[i];s.p[t]+=s.weight[k]*P[i];}double cum=0;for(int t=0;t<n;t++){s.c+=cum*s.p[t];cum+=s.o[t];}for(int k=0;k<(int)s.comp.size();k++)for(int j=0;j<(int)s.comp.size();j++)for(int t=1;t<n;t++){int i=s.comp[k][t-1],a=s.comp[j][t];double w=s.weight[k]*s.weight[j];s.g+=w*G[i][a];s.r+=w*R[i][a];}return s;}
// Score along continuous line to vertex q; cubic derivative times positive denominator.
// Finding all extrema by derivative's quadratic formula gives exact line search up to floating error.
double linesearch(const State&s,const Path&q,double eta,bool cheap){Val z=eval(q);double bg=0,br=0,bc=0;for(int k=0;k<(int)s.comp.size();k++)for(int t=1;t<n;t++){int i=q[t-1],j=q[t],a=s.comp[k][t-1],b=s.comp[k][t];bg+=s.weight[k]*(G[i][b]+G[a][j]);br+=s.weight[k]*(R[i][b]+R[a][j]);}double so=0,qo=0;for(int t=0;t<n;t++){bc+=so*P[q[t]]+qo*s.p[t];so+=s.o[t];qo+=O[q[t]];}double x0=Q+s.g,x1=bg-2*s.g,x2=z.g+s.g-bg;
 double rawc=s.c-C0;double b0=eta*s.c/B+(cheap?0:s.r/500000.);double b1=eta*(bc-2*rawc)/B+(cheap?0:(br-2*s.r)/500000.);double b2=eta*((z.c-C0)+rawc-bc)/B+(cheap?0:(z.r+s.r-br)/500000.);
 auto obj=[&](double t){double x=x0+t*(x1+t*x2);return (cheap?0:log(max(1.,x)))-(b0+t*(b1+t*b2));};
 // Derivative numerator is cubic, isolate roots via derivative turning points (quadratic).
 double c0=cheap?-b1:x1-b1*x0,c1=cheap?-2*b2:2*x2-b1*x1-2*b2*x0,c2=cheap?0:-b1*x2-2*b2*x1,c3=cheap?0:-2*b2*x2;
 auto d=[&](double a){return ((c3*a+c2)*a+c1)*a+c0;};vector<double>ts={0.,1.};double A=3*c3,BB=2*c2,C=c1;if(abs(A)>1e-16){double e=BB*BB-4*A*C;if(e>=0){double x=(-BB+sqrt(e))/(2*A),y=(-BB-sqrt(e))/(2*A);if(0<x&&x<1)ts.push_back(x);if(0<y&&y<1)ts.push_back(y);}}else if(abs(BB)>1e-16){double x=-C/BB;if(0<x&&x<1)ts.push_back(x);}sort(ts.begin(),ts.end());vector<double>cand=ts;
 for(int i=1;i<(int)ts.size();i++){double a=ts[i-1],b=ts[i],da=d(a),db=d(b);if((da<0)==(db<0))continue;for(int j=0;j<45;j++){double m=(a+b)*.5;if((d(m)<0)==(da<0))a=m;else b=m;}cand.push_back((a+b)*.5);}
 double best=0;for(double t:cand)if(obj(t)>obj(best)+1e-14)best=t;return best;
}
Path improve(const Path&orig,double eta,int mode,bool cheap,int steps){++attempts;int pos[N],lower[N],upper[N];bool active[N]={};for(int t=0;t<n;t++)pos[orig[t]]=t;
 vector<int>holes; // mode 0 all slots; mode 1 irregular maximal independent set; mode 2 parity; mode 3 contiguous interval
 if(mode==0){for(int t=0;t<n;t++)holes.push_back(t);}
 else if(mode==2){for(int t=eng()%2;t<n;t+=2)holes.push_back(t);}
 else if(mode==3){int len=max(2,n/3),off=eng()%max(1,n-len+1);for(int t=off;t<off+len;t++)holes.push_back(t);}
 else {for(int t=eng()%2;t<n;t+=2+(eng()%5==0))holes.push_back(t);}
 int m=holes.size();if(m<2)return orig;for(int t:holes)active[orig[t]]=1;
 for(int i=0;i<n;i++){lower[i]=L[i];upper[i]=H[i];}for(int i=0;i<n;i++)for(int j:out[i]){
   if(!active[i]&&!active[j])continue;
   if(!active[i])lower[j]=max(lower[j],pos[i]+1);else if(!active[j])upper[i]=min(upper[i],pos[j]-1);else{int h=(pos[i]+pos[j]-1)/2;upper[i]=min(upper[i],h);lower[j]=max(lower[j],h+1);}}
 vector<vector<char>>ok(m,vector<char>(m));vector<vector<double>>a(m,vector<double>(m));for(int k=0;k<m;k++){int i=orig[holes[k]];for(int j=0;j<m;j++)ok[k][j]=lower[i]<=holes[j]&&holes[j]<=upper[i];}
 Path best=orig;Val bv=eval(best);State s=form({orig},{1.});
 for(int it=0;it<steps&&sec()<endtime;it++){
   vector<double>cum(n),suf(n);for(int t=1;t<n;t++)cum[t]=cum[t-1]+s.o[t-1];for(int t=n-2;t>=0;t--)suf[t]=suf[t+1]+s.p[t+1];
   double den=max(1.,Q+s.g);int nn=s.comp.size();
   for(int i=0;i<m;i++){int x=orig[holes[i]];for(int k=0;k<m;k++){if(!ok[i][k]){a[i][k]=-1e20;continue;}int t=holes[k];double val=-eta*(cum[t]*P[x]+suf[t]*O[x])/B;if(!cheap){for(int j=0;j<nn;j++){double w=s.weight[j];if(t){int y=s.comp[j][t-1];val+=w*(G[y][x]/den-R[y][x]/500000.);}if(t+1<n){int y=s.comp[j][t+1];val+=w*(G[x][y]/den-R[x][y]/500000.);}}}a[i][k]=val;}}
   auto perm=assign(a);if(perm.empty())break;Path q=orig;for(int i=0;i<m;i++){if(!ok[i][perm[i]])abort();q[holes[perm[i]]]=orig[holes[i]];}if(!valid(q))abort();
   Path f=fuse(best,q);Val fv=eval(f);if(better(fv,bv)){best=move(f);bv=fv;++changes;}if(q==orig&&it==0)break;
   double t=linesearch(s,q,eta,cheap);if(t<1e-6)break;if(t>1-1e-6){s=form({q},{1.});if(it+1==steps)break;}else{auto comp=s.comp;auto w=s.weight;for(double&x:w)x*=1-t;comp.push_back(q);w.push_back(t);s=form(move(comp),move(w));}
 }
 return best;
}
int main(int argc,char**argv){ios::sync_with_stdio(false);cin.tie(nullptr);read();if(argc>1)endtime=atof(argv[1]);if(argc>2)eng.seed(atoll(argv[2]));Path best;Val bv{LLONG_MAX/2,0,0};
 if(argc>3){ifstream f(argv[3]);Path p(n);for(int&i:p){f>>i;--i;}if(!valid(p))return 3;best=p;bv=eval(p);}else{
   for(double w:{1e5,1000.,100.,20.,8.,3.,1.5,.8,.3,.1,0.})for(double z:{0.,.3}){Path p=init(w,z);if(valid(p)){Val v=eval(p);if(better(v,bv)){best=p;bv=v;}}}
 }
 if(best.empty())return 2;Val begin=bv;int cycle=0;double nochange=0;while(sec()<endtime){bool cheap=bv.c>B&&(cycle%2==0);double eta=bv.c>B?20.:(bv.c>0.999*B?4.:1.);int mode=cycle%6==0?0:(cycle%6==1||cycle%6==4?3:1);int steps=mode==0?3:2;Path p=improve(best,eta,mode,cheap,steps);Val v=eval(p);if(better(v,bv)){best=move(p);bv=v;nochange=0;}else nochange++;cycle++;
 if(nochange>12&&sec()<endtime){ // switch support geometry rather than temperature; preserve exact incumbent
   Path p=improve(best,eta,2,cheap,1);Val v=eval(p);if(better(v,bv)){best=move(p);bv=v;}nochange=0;}
 }
 if(!valid(best)||bv.c>B){cerr<<"UNSOLVED bill="<<bv.c<<" budget="<<B<<" attempts="<<attempts<<"\n";return 4;}
 for(int t=0;t<n;t++)cout<<best[t]+1<<(t+1==n?'\n':' ');cerr<<setprecision(12)<<"initial="<<util(begin)<<" final="<<util(bv)<<" attempts="<<attempts<<" changes="<<changes<<" fusions="<<checks<<" elapsed="<<sec()<<"\n";
}
