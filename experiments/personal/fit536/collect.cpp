#include <bits/stdc++.h>
using namespace std;
namespace routing{
using I64 = long long;
using Seq = vector<int>;
using Clock = chrono::steady_clock;
constexpr int Max = 501;
constexpr I64 INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto start = Clock::now();
double limit = 4.30;
double sec(){ return chrono::duration<double>(Clock::now()-start).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int rnd(int count){ return (uint64_t(rng())*count)>>32; }
double roll(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t offset=0,size=0;
int next(){
if(offset==size){
size=fread(buffer,1,sizeof buffer,stdin);
offset=0;
if(!size)return -1;
}
return buffer[offset++];
}
I64 number(bool fixed=false){
int c=next();
while (c>=0&&c<=' ') c=next();
I64 value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=next();
}
if(!fixed)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=next(); c>='0'&&c<='9'; c=next(),place/=10)
value+=place*(c-'0');
}
return value;
}
} input;
struct Link{
int gain=0,risk=0;
Link operator+(Link b) const{ return{gain+b.gain,risk+b.risk}; }
Link operator-(Link b) const{ return{gain-b.gain,risk-b.risk}; }
};
struct Load{
I64 tok=0,fee=0;
Load operator+(Load b) const{ return{tok+b.tok,fee+b.fee}; }
Load operator-(Load b) const{ return{tok-b.tok,fee-b.fee}; }
};
I64 flip(Load a,Load b){ return b.tok*a.fee-a.tok*b.fee; }
int n,Q,Lo[Max],Hi[Max];
I64 capB,fixedBill;
double invB;
Load job[Max];
Link arc[Max][Max];
Seq pre[Max],post[Max],topo;
bitset<Max> preds[Max],succs[Max];
bool freeRun=true,flat=true;
struct Sol{
I64 bill=INF;
Link arcs;
double util() const{
return log(max(1e-100,double(Q+arcs.gain))) - bill*invB - arcs.risk*rho;
}
bool beats(const Sol& other) const{
if(bill==INF)return false;
if(bill>capB||other.bill>capB)return bill<other.bill;
return util()>other.util()+1e-13;
}
};
Sol bestSol,cheap;
Seq ans,backup;
bool readProblem(){
n=input.number();
if(n<1||n>=Max)return false;
I64 initial=input.number();
capB=input.number();
invB=1./capB;
for(int i=0;i<n;++i){
Q+=input.number(true);
job[i]={input.number(),input.number()};
fixedBill+=initial*job[i].fee+input.number()*job[i].tok;
if(flip(job[i],job[0])) flat=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) arc[i][j].gain=input.number(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) arc[i][j].risk=input.number(true);
int m=input.number();
freeRun=(m==0);
while (m--){
int u=input.number()-1,v=input.number()-1;
post[u].push_back(v);
pre[v].push_back(u);
}
vector<int> degree(n);
for(int u=0;u<n;++u){
Lo[u]=input.number()-1;
Hi[u]=input.number()-1;
freeRun &= Lo[u]==0&&Hi[u]==n-1;
degree[u]=pre[u].size();
if(!degree[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(preds[u].count()));
for(int v:post[u]){
preds[v]|=preds[u];
preds[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--degree[v]) topo.push_back(v);
}
}
for(int i=n-1;i>=0;--i){
int v=topo[i];
Hi[v]=min(Hi[v],n-1-int(succs[v].count()));
for(int u:pre[v]){
succs[u]|=succs[v];
succs[u].set(v);
Hi[u]=min(Hi[u],Hi[v]-1);
}
if(Hi[v]<Lo[v])return false;
}
return true;
}
Sol eval(const Seq& path){
if(int(path.size())!=n)return{};
Sol value{fixedBill,{}};
I64 context=0;
bitset<Max> seen;
int last=n;
for(int k=0;k<n;++k){
int u=path[k];
if(u<0||u>=n||seen[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!seen[v])return{};
seen.set(u);
value.bill+=context*job[u].fee;
context+=job[u].tok;
value.arcs=value.arcs+arc[last][u];
last=u;
}
return value;
}
void keep(const Seq& path){
Sol v=eval(path);
if(v.bill<cheap.bill){
cheap=v;
backup=path;
}
if(v.beats(bestSol)){
bestSol=v;
ans=path;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> required(n),allowed(n),amount(all+1);
vector<I64> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) required[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) allowed[i]|=1<<u;
}
for(int mask=1;mask<=all;++mask)
amount[mask]=amount[mask&(mask-1)]+job[__builtin_ctz(mask)].tok;
tail[all]=0;
for(int mask=all-1;mask>=0;--mask){
for(int s=allowed[__builtin_popcount(mask)]&~mask;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(required[u]&~mask))
tail[mask]=min(tail[mask],tail[mask|(1<<u)]+amount[mask]*job[u].fee);
}
}
Seq order;
int mask=0;
for(int k=0;k<n;++k){
for(int s=allowed[k]&~mask;s;s&=s-1){
int u=__builtin_ctz(s),next=mask|(1<<u);
if(!(required[u]&~mask)&&tail[mask]==tail[next]+amount[mask]*job[u].fee){
order.push_back(u);
mask=next;
break;
}
}
}
keep(order);
if(n>11)return false;
order.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int used,Sol cur,int prev)->void{
if((++calls&4095)==0&&sec()>limit*.55) done=false;
if(!done)return;
if(used==all){
if(cur.beats(bestSol)) keep(order);
return;
}
for(int s=allowed[order.size()]&~used;s;s&=s-1){
int u=__builtin_ctz(s),next=used|(1<<u);
I64 bill=cur.bill+amount[used]*job[u].fee;
if(required[u]&~used||bill+tail[next]>capB)continue;
order.push_back(u);
visit(visit,next,{bill,cur.arcs+arc[prev][u]},u);
order.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{fixedBill,{}},n);
return done;
}
Seq schedule(const Seq& hint,bool backwards,double focus){
vector<int> due(n),rel(n),slack(n),degree(n),rank(n);
for(int k=0;k<n;++k){
int u=hint[k];
rank[u]=backwards?n-1-k:k;
rel[u]=backwards?n-1-Hi[u]:Lo[u];
due[u]=backwards?n-1-Lo[u]:Hi[u];
++slack[due[u]];
degree[u]=(backwards?post[u]:pre[u]).size();
}
for(int i=0,total=0;i<n;++i){
total+=slack[i];
slack[i]=i+1-total;
}
Seq result;
int last=n;
double scale=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&slack[bound]>0) ++bound;
int pick=-1;
double best=-1e100;
for(int u=0;u<n;++u){
if(degree[u]||rel[u]>i||due[u]>bound)continue;
Link edge=backwards?arc[u][last]:arc[last][u];
double bid=-double(rank[u])/n;
if(focus>0)
bid+=focus*(n*(edge.gain/scale-rho*edge.risk)+.04*roll());
if(bid>best){best=bid;pick=u;}
}
if(pick<0)return{};
degree[pick]=-1;
for(int v:(backwards?pre[pick]:post[pick])) --degree[v];
for(int j=i+1;j<due[pick];++j) --slack[j];
result.push_back(pick);
last=pick;
}
if(backwards) reverse(result.begin(),result.end());
return result;
}
Seq cover(bool backwards=false){
Seq parent(n,-1),visited(n,-1);
auto augment=[&](auto&& self,int u,int stamp)->bool{
for(int v:(backwards?pre[u]:post[u])) if(visited[v]!=stamp){
visited[v]=stamp;
if(parent[v]<0||self(self,parent[v],stamp)){
parent[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return parent;
}
Seq contract(Seq parent,bool backwards,bool& unique){
vector<Load> size(job,job+n);
vector<Seq> blocks(n);
for(int i=0;i<n;++i) blocks[i]={i};
Seq route;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!blocks[v].empty()){
I64 diff=u<0?0:flip(size[u],size[v]);
if(u<0||(backwards?diff>0:diff<0)){
u=v;
tie=false;
} else if(!diff) tie=true;
}
if(tie) unique=false;
auto& dest=parent[u]<0?route:blocks[parent[u]];
dest.insert(dest.end(),blocks[u].begin(),blocks[u].end());
blocks[u].clear();
if(parent[u]>=0) size[parent[u]]=size[parent[u]]+size[u];
for(int& p:parent) if(p==u) p=parent[u];
}
if(backwards) reverse(route.begin(),route.end());
return route;
}
void interleave(const Seq& a,const Seq& b,double deadline,int rounds){
if(a.empty()||b.empty()||sec()>=deadline)return;
const Seq* line[2]={&a,&b};
int side[Max],where[Max],required[Max]={};
int count[2]={int(a.size()),int(b.size())};
I64 tok[2][Max]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*line[s])[j];
side[u]=s;
where[u]=j;
tok[s][j+1]=tok[s][j]+job[u].tok;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(side[u]!=side[p]) required[u]=max(required[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,total=(count[0]+1)*stride;
struct Step{ I64 extra; int u,to; };
struct Cell{
I64 low=INF;
Step move[2];
int degree=0;
};
vector<Cell> grid(total);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int pos=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*line[s])[index],to=at+(s?1:stride);
if(pos<Lo[u]||pos>Hi[u]||required[u]>pos-index||grid[to].low==INF)continue;
I64 cost=job[u].fee*(tok[0][i]+tok[1][j])+grid[to].low;
state.low=min(state.low,cost);
state.move[state.degree++]={cost,u,to};
}
for(int k=0;k<state.degree;++k) state.move[k].extra-=state.low;
}
}
if(grid[0].low==INF)return;
I64 allowance=capB-fixedBill-grid[0].low;
Seq path;
for(int at=0;at!=total-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].extra!=0];
path.push_back(move.u);
at=move.to;
}
keep(path);
if(allowance<0)return;
vector<array<double,2>> value(total);
double weight=1,low=1,high=0;
for(int it=0;it<rounds&&sec()<deadline;++it){
double scale=max(1,Q+bestSol.arcs.gain);
auto edge=[&](int u,int v){ return arc[u][v].gain/scale-arc[u][v].risk*rho; };
for(int at=total-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.degree;++k){
const Step& x=cell.move[k];
const auto& child=grid[x.to];
double future=child.degree ? -1e100:0.;
for(int h=0;h<child.degree;++h)
future=max(future,edge(x.u,child.move[h].u)+value[x.to][h]);
value[at][k]=future-weight*x.extra*invB;
}
}
int last=n;
I64 available=allowance;
path.clear();
bool constrained=false;
for(int at=0;at!=total-1;){
auto& cell=grid[at];
int k=0;
if(cell.degree==2){
k=value[at][1]+edge(last,cell.move[1].u)>value[at][0]+edge(last,cell.move[0].u);
if(cell.move[k].extra>available){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
available-=x.extra;
last=x.u;
path.push_back(last);
at=x.to;
}
keep(path);
if(constrained) low=weight;
else if(weight>1) high=weight;
else if(Q+bestSol.arcs.gain==scale)break;
else continue;
weight=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(Seq roots,const Seq& next){
int a[3][Max],l[3]={},id[Max],at[Max],need[Max][3]={};
I64 sum[3][Max]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=roots[j];u>=0;u=next[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+job[u].tok;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double scale=max(1,Q+70000*(n-1)),fee=1;
for(int pass=0;pass<9&&sec()<limit*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&sec()>limit*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
I64 t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &best=dp[z%M][i];best=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=arc[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.gain/scale-e.risk*rho;
if(d>best){best=d;from[z][i]=j;}
}
best-=(t-job[u].tok)*job[u].fee*invB*fee;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
Seq q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);keep(q);
if(r.bill>capB){fee*=10;continue;}
if(fee>1)return false;
if(scale==Q+r.arcs.gain)return true;
scale=max(1,Q+r.arcs.gain);
}
return false;
}
double reservation[2][Max],rate=1;
bool pr;
template<class F>void auctions(F c,double chance,int rounds,double last){
double rows[2][Max]={};
for(int h=0;h<rounds&&sec()<last;h++){
int a=h&1;
for(int i=0;i<n;i++){
double best[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-rows[1-a][j];
if(q<=best[9])continue;
int k=9;
while(k&&q>best[k-1])best[k]=best[k-1],k--;
best[k]=q;
}
double v=best[9];
for(int k=8;k>=0;k--)v+=(best[k]-v)*chance;
rows[a][i]+=(v-rows[a][i])*.76;
}
}
memcpy(reservation,rows,sizeof rows);
}
Seq obs;void braid(Seq roots,const Seq& next,int width,double fee,double endAt,bool rev,double entropy){
int m=roots.size();
if(m<2||m>96||sec()>=endAt)return;
int nx[Max],id[Max],due[Max],early[Max],remain[Max]={};
Seq line[96];
Load suf[Max];
for(int i=0;i<m;i++){
auto& l=line[i];
for(int u=roots[i];u>=0;u=next[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int last=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=last;id[u]=i;
due[u]=rev?n-1-Lo[u]:Hi[u];
early[u]=rev?n-1-Hi[u]:Lo[u];
Load a=job[u];if(rev)swap(a.fee,a.tok);
suf[u]=suf[last]+a;remain[u]=remain[last]+1;last=u;
}
}
static I64 D[Max][Max],extra[Max][Max];
static double link[Max][Max];
double scale=max(1,Q+max(bestSol.arcs.gain,60000*(n-1)));
I64 base=fixedBill;
for(int i=0;i<m;i++)for(int u:line[i]){
base+=(suf[u].tok-suf[nx[u]].tok)*suf[nx[u]].fee;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(line[i].size())-1;a>=0;a--)for(int b=int(line[j].size())-1;b>=0;b--){
int u=line[i][a],v=line[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:preds[x])[y]||early[x]>=due[y])return INF;
return D[nx[x]][y]+(suf[x].tok-suf[nx[x]].tok)*suf[y].fee;
};
I64 x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
extra[u][v]=x-z;extra[v][u]=y-z;
}
base+=D[line[i][0]][line[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?arc[v][u]:arc[u][v];
link[u][v]=e.gain/scale-e.risk*rho;
}
if(m>=5&&m<=25){
auctions([&](int i,int j){
return (rev?preds[j][i]:preds[i][j])||early[i]+1>due[j]||early[j]>due[i]+1?0.:link[i][j];},.175,6,endAt);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(reservation[0][i]+reservation[1][j]);
}
static double A[Max][Max],Z[Max][Max],P[Max][Max];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return extra[x][y]*invB*n*fee;};
auto chance=[&](int p,int q){
if((rev?succs[p]:preds[p])[q]||early[p]+1>due[q]||early[q]>due[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(line[i].size())-1;a>=0;a--)for(int b=int(line[j].size())-1;b>=0;b--){
int u=line[i][a],v=line[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(chance(u,v),chance(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int prev,last;I64 cost;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short head[96];uint64_t key;End top,alt;};
struct Item{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int prev,u;};
vector<Record> hist;hist.reserve(2*width*n);
State first{};first.alt=nil;first.top={0,-1,n,base};
for(int i=0;i<m;i++)first.head[i]=line[i][0];
vector<State> layer(1,first),fresh;
int size=1;while(size<2*m*width)size*=2;
vector<int> stamp(size,-1),who(size);
vector<Item> buf;buf.reserve(m*width);
uint64_t hashval[Max],seed=67438199;
for(int i=0;i<n;i++){seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;hashval[i]=seed;}
double unit=fee*invB;
double bias[Max];
for(int u=0;u<n;u++)bias[u]=log(remain[u])*entropy/n;
auto spectrum=[&](auto emit){
static double X[Max][Max],Y[Max][Max];
for(int h=0;h<14;h++){
double temp0[]={.012,.052,.014,.045,.023,.023,.067,.007,.026,.028,.014,.05,.09,.02};
double price0[]={.085,.085,.165,.165,.135,.135,.135,.135,.13,.13,.20,.195,.09,.09};
double alpha0[]={1.,1.,1.,1.,.33,2.2,1.,1.,.06,4.,.6,2.,.35,1.9};
double t=temp0[h],pr=price0[h],a0=alpha0[h];
double table[4097];
for(int i=0;i<=4096;i++)table[i]=t*log1p(exp(-i/192.));
auto sum0=[&](double x,double y){double j=abs(x-y)*(192./t);return max(x,y)+(j>=4096?0:table[int(j+.5)]);};
auto qcost=[&](int i,int j){return extra[i][j]*invB*n*fee*a0;};
auto qpair=[&](int p,int q){
if((rev?succs[p]:preds[p])[q]||early[p]+1>due[q]||early[q]>due[p]+1)return -1e7;
return n*link[p][q]-qcost(p,q)-qcost(q,nx[p])-pr;
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int b=int(line[i].size())-1;b>=0;b--)for(int l=int(line[j].size())-1;l>=0;l--){
int u=line[i][b],v=line[j][l],x=nx[u],y=nx[v];
double c=qcost(u,v),d=qcost(v,u);
double f=sum0(X[x][v]-c,X[u][y]-d);
double g=sum0(sum0(Y[x][v]-c,Y[u][y]-d),Y[x][y]+sum0(qpair(u,v),qpair(v,u)));
X[u][v]=X[v][u]=f;Y[u][v]=Y[v][u]=g;
emit(u,v,h,g-f-Y[x][v]+X[x][v]);
emit(v,u,h,g-f-Y[u][y]+X[u][y]);
}
}
};

static float all[Max][Max][14];
spectrum([&](int u,int v,int h,double x){all[u][v][h]=x;});
int a[96];copy_n(first.head,m,a);
int last=n;
for(int k=0;k<n;k++){
int selected=obs[rev?n-1-k:k],yes=0;
for(int i=0;i<m;i++){
int u=a[i];
if(u==n||early[u]>k)continue;
bool ok=true;
for(int v:(rev?post[u]:pre[u]))if(remain[a[id[v]]]>=remain[v])ok=false;
if(!ok)continue;
I64 c=0;double hold=0;
for(int j=0;j<m;j++)if(i!=j){
int v=a[j];if(v!=n&&due[v]<=k)ok=false;
c+=extra[u][v];hold+=P[u][v];
}
if(!ok)continue;

float row[20]={};
row[0]=n*link[last][u];row[1]=-min(2.,n*c*unit);row[2]=-n*hold;
row[3]=log(remain[u]);
for(int j=0;j<m;j++)if(i!=j)for(int h=0;h<14;h++)row[h+4]-=all[u][a[j]][h];
row[18]=u==selected;row[19]=rev;
yes+=u==selected;
fwrite(row,sizeof row,1,stdout);
}
if(yes!=1)exit(6);
float mark[20]={};mark[18]=-1;fwrite(mark,sizeof mark,1,stdout);
a[id[selected]]=nx[selected];last=selected;
}
}
}
int main(int argc,char** argv){
using namespace routing;
if(!readProblem())return 1;
Seq par=cover(),rt,nt(n,-1);
int span=0;
for(int i=0;i<n;i++){
if(par[i]<0)rt.push_back(i);else nt[par[i]]=i;
span+=Hi[i]-Lo[i];
}
if(rt.size()<5||rt.size()>25||span<=60*n)return 0;
obs.resize(n);
for(int a=1;a<argc;a++){
ifstream in(argv[a]);
for(int& u:obs){if(!(in>>u))return 2;--u;}
bestSol=eval(obs);
if(bestSol.bill>capB)return 3;
for(bool rev:{false,true})braid(rt,nt,1,1.,1000.,rev,.1);
}
}
