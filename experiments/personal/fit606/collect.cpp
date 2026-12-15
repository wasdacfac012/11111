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
template<class F>void predict(F consume){
Seq line=topo;
sort(line.begin(),line.end(),[](int u,int v){return flip(job[u],job[v])>0;});
Load pref[Max];
int pos[Max];
for(int i=0;i<n;i++)pos[line[i]]=i,pref[i+1]=pref[i]+job[line[i]];
static float val[Max][Max],bill[Max][Max];
double d=max(1.,Q+86000.*(n-1)),r[Max][4]={},c[Max][4]={};
for(int u=0;u<n;u++)for(int v=0;v<n;v++){
val[u][v]=-1e7;
if(u==v||preds[u][v]||Hi[u]+1<Lo[v]||Lo[u]+1>Hi[v]||(succs[u]&preds[v]).any())continue;
int i=min(pos[u],pos[v]),j=max(pos[u],pos[v]),k=(i+j+1)/2;
double tax=flat?0:n*invB*(flip(job[line[i]],pref[k]-pref[i+1])+flip(pref[j]-pref[k],job[line[j]])+max(0LL,-flip(job[u],job[v])));
bill[u][v]=min(1.,tax);
double a=val[u][v]=n*(arc[u][v].gain/d-rho*arc[u][v].risk)-.52*bill[u][v],b=a;
for(int h=0;h<4;h++){
if(a>r[u][h])swap(a,r[u][h]);
if(b>c[v][h])swap(b,c[v][h]);
}
}
for(int u=0;u<n;u++)for(int v=0;v<n;v++){
double z=val[u][v];if(z<-.36)continue;
double a=z-r[u][z==r[u][0]],b=z-c[v][z==c[v][0]];
double e=z-r[u][3],f=z-c[v][3];
double x=Hi[u]-Lo[u]+1,y=Hi[v]-Lo[v]+1;
double p=(min(Hi[u],Hi[v]-1)-max(Lo[u],Lo[v]-1)+1)/sqrt(x*y);
double w=log((n+1)/sqrt(x*y)),t=bill[u][v],s=(Lo[v]+Hi[v]-Lo[u]-Hi[u])/(x+y);
double F0[]={1,z,a+b,abs(a-b),max(0.,a)+max(0.,b),e+f,abs(e-f),t,sqrt(t),max(0.,e)+max(0.,f),p,w,s,s*s,w*(a+b),w*z,flat?z:0.,flat?a+b:0.,freeRun?t:0.,succs[u][v]?1.:0.};
consume(u,v,F0);
}
}

}
int main(int argc,char**argv){
using namespace routing;
if(!readProblem())return 1;
static int y[Max][Max];
for(int i=1;i<argc;i++){
ifstream f(argv[i]);int a,b;f>>a;
for(int k=1;k<n;k++) {if(!(f>>b))return 2;y[a-1][b-1]++;a=b;}
}
struct Item{float feature[21];int u,v;};
vector<Item> items;
vector<int> groups[2][Max];
predict([&](int u,int v,double* f){
Item a{};copy_n(f,20,a.feature);a.feature[20]=y[u][v];
a.u=u;a.v=v;
groups[0][u].push_back(items.size());groups[1][v].push_back(items.size());
items.push_back(a);
});
vector<bool> active(items.size());
for(int i=0;i<n;i++)for(int z=0;z<2;z++){
auto &a=groups[z][i];int count=min(12,int(a.size()));
auto tag=[&](int j){auto x=items[j].feature;return x[1]+.33*x[2]-.11*x[8];};
partial_sort(a.begin(),a.begin()+count,a.end(),[&](int x,int y){
float q=tag(x),r=tag(y);return q==r?x<y:q>r;
});
for(int j=0;j<count;j++)active[a[j]]=true;
}
for(int i=0;i<int(items.size());i++)if(active[i]){
float v[23]={};
copy_n(items[i].feature,21,v);
v[21]=items[i].u;v[22]=items[i].v;
fwrite(v,sizeof v,1,stdout);
}
}
