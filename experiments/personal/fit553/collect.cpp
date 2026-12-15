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

void sample(Seq a,bool rev){
int range=0;for(int i=0;i<n;i++)range+=Hi[i]-Lo[i];
if(range>75*n||n<50)return;
Sol base=eval(a);if(base.bill>capB)exit(3);
double scale=max(1,Q+base.arcs.gain);
if(rev)reverse(a.begin(),a.end());
auto worth=[&](int u,int v){Link l=rev?arc[v][u]:arc[u][v];return n*(l.gain/scale-rho*l.risk);};
auto terminalFeatures=[&](int u,auto visit,double* f){
double first=-1.5,second=-1.5,third=-1.5,s=.0;
double p1=-1.5,p2=-1.5,p3=-1.5;
int c=0;
visit([&](int v,double gap,double urgency){
double a=worth(u,v);
p1=max(p1,a-.5*gap);p2=max(p2,a-gap);
p3=max(p3,a-.73*gap+.09*urgency);
s+=a;c++;
if(a>first)third=second,second=first,first=a;
else if(a>second)third=second,second=a;
else third=max(third,a);
});
if(c<2)second=first;
if(c<3)third=second;
double r=log(max(1,c));
double x[]={1.,first,second,third,s/max(1,c),p1,p2,p3,r,first*r,second*r,p2*r};
copy_n(x,12,f);
};

constexpr int L=14,M=1<<L;
static float D[M][L+1];
for(int left=1;left+L<n;left+=L+4){
int right=left+L;int node[L+1],need[L]={},succ[L]={};
for(int i=0;i<=L;i++)node[i]=a[left+i];
for(int i=0;i<L;i++)for(int j=0;j<i;j++)if((rev?succs[node[i]]:preds[node[i]])[node[j]]){
need[i]|=1<<j;succ[j]|=1<<i;
}
for(int i=0;i<=L;i++)D[0][i]=worth(node[i],node[L]);
for(int mask=1;mask<M;mask++){
int count=__builtin_popcount(mask),k=right-count,slot=rev?n-1-k:k;
auto d=D[mask];
fill(d,d+L+1,-1e20);
int ok=0;
Load pref;
for(int r=mask;r;r&=r-1){
int i=__builtin_ctz(r),u=node[i];
int bit=1<<i;
if(!((need[i]&mask)||Lo[u]>slot||Hi[u]<slot)){
double z=D[mask^bit][i]-(rev?-1.:1.)*n*invB*flip(pref,job[u]);
if(z>-1e10){
ok|=bit;d[L]=max(d[L],float(z));
for(int t=(M-1)^mask;t;t&=t-1){
int j=__builtin_ctz(t);
d[j]=max(d[j],float(z+worth(node[j],u)));
}
}
}
pref=pref+job[u];
}
if(!ok||count<5||count>12||rnd(8))continue;
int prevslot=rev?slot+1:slot-1;
for(int t=(M-1)^mask;t;t&=t-1){
int j=__builtin_ctz(t),u=node[j];
if((need[j]&mask)||Lo[u]>prevslot||Hi[u]<prevslot)continue;
double f[12];
terminalFeatures(u,[&](auto use){
for(int w=ok;w;w&=w-1){
int i=__builtin_ctz(w),v=node[i];double gap=0;
for(int q=mask&~(1<<i)&~succ[i];q;q&=q-1)
gap=max(gap,worth(node[__builtin_ctz(q)],v));
int slack=rev?slot-Lo[v]:Hi[v]-slot;
use(v,gap,1./(1+slack));
}
},f);
float out[13];
copy_n(f,12,out);out[12]=d[j]-d[L];
fwrite(out,sizeof out,1,stdout);
}
}
}
}
}
int main(int argc,char**argv){
using namespace routing;
if(!readProblem())return 1;
for(int i=1;i<argc;i++){
ifstream fs(argv[i]);Seq a(n);
for(auto& u:a){if(!(fs>>u))return 2;--u;}
sample(a,false);sample(a,true);
}
}
