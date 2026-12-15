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
template<class F>void locate(F fn){
for(int i=0;i<n;i++){
double r=0,t=0,l=0,h=0,a=0,b=0;
for(int j=0;j<n;j++){
I64 z=flip(job[j],job[i]);
r+=(z>0)+.5*(z==0);
t+=abs(z)*invB;
l+=preds[i][j]&&(z<0);
h+=succs[i][j]&&(z>0);
a+=Hi[j]<Lo[i];
b+=Lo[j]>Hi[i];
}
double x=(Lo[i]+.5)/n,y=(Hi[i]+.5)/n,w=y-x,m=(x+y)/2-.5;
r=r/n-.5;
double p=preds[i].count(),q=succs[i].count(),d=p+q+1;
double c=(p-q)/d;
double f[]={1.,m,w,r,r*w,m*w,(p-q)/n,c,c*w,d/n,(l-h)/d,(a-b)/n,t,t*r,t*m,abs(r),abs(m),abs(c),double(flat),double(freeRun),r*flat,r*freeRun,log(d),1./d};
fn(i,f);
}
}

}
int main(int argc,char**argv){
using namespace routing;
if(!readProblem())return 1;
static float y[3][Max];
for(int i=1;i<argc;i++){
ifstream in(argv[i]);
for(int k=0,u;k<n;k++) {if(!(in>>u))return 2;y[i-1][u-1]=(k+.5)/n-.5;}
}
locate([&](int i,double* f){
float row[27];copy_n(f,24,row);
for(int j=0;j<3;j++)row[24+j]=y[j][i];
fwrite(row,sizeof row,1,stdout);
});
}