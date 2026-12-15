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
template<class F>void inferNodes(F call){
double scale=max(1.,Q+86500.*(n-1));
static float q[Max][Max];
double top[2][Max][8]={};
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double v=-1.;
if(i!=j&&!preds[i][j]&&Hi[i]+1>=Lo[j]&&Lo[i]+1<=Hi[j]&&!(succs[i]&preds[j]).any())
v=n*(arc[i][j].gain/scale-rho*arc[i][j].risk);
double a=q[i][j]=v,b=a;
for(int k=0;k<8;k++){
if(a>top[0][i][k])swap(a,top[0][i][k]);
if(b>top[1][j][k])swap(b,top[1][j][k]);
}
}
for(int i=0;i<n;i++)for(int h=0;h<2;h++){
double m[4]={},count=0;
for(int j=0;j<n;j++){
double a=h?q[j][i]:q[i][j];if(a<=-.55)continue;
double* b=top[1-h][j];
double x=a-.72*b[a==b[0]]-.28*b[3]+.15;
if(x>0)count+=x;
for(double& y:m)if(x>y)swap(x,y);
}
double* t=top[h][i];
double x=log((Hi[i]-Lo[i]+1.)/n);
double y=log1p(count);
double z=log1p((h?pre[i]:post[i]).size());
double f[]={1,t[0],t[1],t[3],t[7],m[0],m[1],m[3],x,y,z,flat?1.:0.,freeRun?1.:0.,h?1.:0.,x*t[0],y*t[0],z*m[0],z*z,double(n)*.002,(h?Hi[i]:n-1-Lo[i])/double(n)};
call(i,h,f,scale);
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
inferNodes([&](int i,int h,double* f,double scale){
double sum=0;
for(int j=0;j<n;j++){
int u=h?j:i,v=h?i:j;
sum+=y[u][v]*n*(arc[u][v].gain/scale-rho*arc[u][v].risk);
}
float row[21];copy_n(f,20,row);row[20]=sum/(argc-1);
fwrite(row,sizeof row,1,stdout);
});
}