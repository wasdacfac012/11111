#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qA = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zI = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zq(int count){ return (uint64_t(rng())*count)>>32; }
double Qa(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q0=0,size=0;
int qd(){
if(q0==size){
size=fread(buffer,1,sizeof buffer,stdin);
q0=0;
if(!size)return -1;
}
return buffer[q0++];
}
zg qU(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zg value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qd();
}
if(!QM)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qd(); c>='0'&&c<='9'; c=qd(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zp;
struct Link{
int qp=0,zt=0;
Link operator+(Link b) const{ return{qp+b.qp,zt+b.zt}; }
Link operator-(Link b) const{ return{qp-b.qp,zt-b.zt}; }
};
struct zB{
zg zA=0,z0=0;
zB operator+(zB b) const{ return{zA+b.zA,z0+b.z0}; }
zB operator-(zB b) const{ return{zA-b.zA,z0-b.z0}; }
};
zg zQ(zB a,zB b){ return b.zA*a.z0-a.zA*b.z0; }
int n,Q,Lo[qA],Hi[qA];
zg qk,zh;
double zn;
zB zv[qA];
Link zo[qA][qA];
qF pre[qA],zV[qA],topo;
bitset<qA> q3[qA],succs[qA];
bool qh=true,zm=true;
struct Sol{
zg qj=INF;
Link qe;
double q9() const{
return log(max(1e-100,double(Q+qe.qp))) - qj*zn - qe.zt*rho;
}
bool beats(const Sol& qv) const{
if(qj==INF)return false;
if(qj>qk||qv.qj>qk)return qj<qv.qj;
return q9()>qv.q9()+1e-13;
}
};
Sol qa,z5;
qF ans,q6;
bool readProblem(){
n=zp.qU();
if(n<1||n>=qA)return false;
zg Q5=zp.qU();
qk=zp.qU();
zn=1./qk;
for(int i=0;i<n;++i){
Q+=zp.qU(true);
zv[i]={zp.qU(),zp.qU()};
zh+=Q5*zv[i].z0+zp.qU()*zv[i].zA;
if(zQ(zv[i],zv[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].qp=zp.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].zt=zp.qU(true);
int m=zp.qU();
qh=(m==0);
while (m--){
int u=zp.qU()-1,v=zp.qU()-1;
zV[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zp.qU()-1;
Hi[u]=zp.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:zV[u]){
q3[v]|=q3[u];
q3[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qR[v]) topo.push_back(v);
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
Sol eval(const qF& qc){
if(int(qc.size())!=n)return{};
Sol value{zh,{}};
zg context=0;
bitset<qA> Qk;
int qG=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qk[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qk[v])return{};
Qk.set(u);
value.qj+=context*zv[u].z0;
context+=zv[u].zA;
value.qe=value.qe+zo[qG][u];
qG=u;
}
return value;
}
void qS(const qF& qc){
Sol v=eval(qc);
if(v.qj<z5.qj){
z5=v;
q6=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qw(n),q5(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q5[qB]=q5[qB&(qB-1)]+zv[__builtin_ctz(qB)].zA;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qw[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q5[qB]*zv[u].z0);
}
}
qF zy;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qK[u]&~qB)&&tail[qB]==tail[qd]+q5[qB]*zv[u].z0){
zy.push_back(u);
qB=qd;
break;
}
}
}
qS(zy);
if(n>11)return false;
zy.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qT)->void{
if((++calls&4095)==0&&qz()>zI*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qS(zy);
return;
}
for(int s=qw[zy.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zg qj=cur.qj+q5[z4]*zv[u].z0;
if(qK[u]&~z4||qj+tail[qd]>qk)continue;
zy.push_back(u);
visit(visit,qd,{qj,cur.qe+zo[qT][u]},u);
zy.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qF qW(const qF& hint,bool qg,double focus){
vector<int> z7(n),rel(n),QE(n),qR(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
z7[u]=qg?n-1-Lo[u]:Hi[u];
++QE[z7[u]];
qR[u]=(qg?zV[u]:pre[u]).size();
}
for(int i=0,zz=0;i<n;++i){
zz+=QE[i];
QE[i]=i+1-zz;
}
qF result;
int qG=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qi=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||z7[u]>bound)continue;
Link zP=qg?zo[u][qG]:zo[qG][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zt)+.04*Qa());
if(bid>qi){qi=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qg?pre[pick]:zV[pick])) --qR[v];
for(int j=i+1;j<z7[pick];++j) --QE[j];
result.push_back(pick);
qG=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qg=false){
qF qs(n,-1),Qe(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qg?pre[u]:zV[u])) if(Qe[v]!=qy){
Qe[v]=qy;
if(qs[v]<0||self(self,qs[v],qy)){
qs[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qs;
}
qF contract(qF qs,bool qg,bool& unique){
vector<zB> size(zv,zv+n);
vector<qF> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qF qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zg zx=u<0?0:zQ(size[u],size[v]);
if(u<0||(qg?zx>0:zx<0)){
u=v;
tie=false;
} else if(!zx) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qV:q7[qs[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qV.begin(),qV.end());
return qV;
}
void Qr(const qF& a,const qF& b,double zk,int Qu){
if(a.empty()||b.empty()||qz()>=zk)return;
const qF* zd[2]={&a,&b};
int QR[qA],where[qA],qK[qA]={};
int count[2]={int(a.size()),int(b.size())};
zg zA[2][qA]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zd[s])[j];
QR[u]=s;
where[u]=j;
zA[s][j+1]=zA[s][j]+zv[u].zA;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zz=(count[0]+1)*stride;
struct Step{ zg qI; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(zz);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zM=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zd[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qK[u]>zM-index||grid[to].low==INF)continue;
zg qr=zv[u].z0*(zA[0][i]+zA[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qR++]={qr,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qv=qk-zh-grid[0].low;
qF qc;
for(int at=0;at!=zz-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qc.push_back(move.u);
at=move.to;
}
qS(qc);
if(Qv<0)return;
vector<array<double,2>> value(zz);
double zH=1,low=1,high=0;
for(int it=0;it<Qu&&qz()<zk;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zo[u][v].qp/qm-zo[u][v].zt*rho; };
for(int at=zz-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& za=grid[x.to];
double future=za.qR ? -1e100:0.;
for(int h=0;h<za.qR;++h)
future=max(future,zP(x.u,za.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qI*zn;
}
}
int qG=n;
zg qM=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zz-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zP(qG,cell.move[1].u)>value[at][0]+zP(qG,cell.move[0].u);
if(cell.move[k].qI>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qI;
qG=x.u;
qc.push_back(qG);
at=x.to;
}
qS(qc);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qp==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zl,const qF& qd){
int a[3][qA],l[3]={},id[qA],at[qA],need[qA][3]={};
zg sum[3][qA]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zl[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zv[u].zA;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z0=1;
for(int pass=0;pass<9&&qz()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zI*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zg t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qi=dp[z%M][i];qi=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zo[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zt*rho;
if(d>qi){qi=d;from[z][i]=j;}
}
qi-=(t-zv[u].zA)*zv[u].z0*zn*z0;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qF q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qS(q);
if(r.qj>qk){z0*=10;continue;}
if(z0>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qt[2][qA],QW=1;
bool pr;
template<class F>void Qz(F c,double Qx,int Qu,double qG){
double QY[2][qA]={};
for(int h=0;h<Qu&&qz()<qG;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qi[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QY[1-a][j];
if(q<=qi[9])continue;
int k=9;
while(k&&q>qi[k-1])qi[k]=qi[k-1],k--;
qi[k]=q;
}
double v=qi[9];
for(int k=8;k>=0;k--)v+=(qi[k]-v)*Qx;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qt,QY,sizeof QY);
}
void braid(qF zl,const qF& qd,int qu,double z0,double qb,bool rev,double Q3){
int m=zl.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qA],id[qA],z7[qA],Qc[qA],z9[qA]={};
qF zd[96];
zB suf[qA];
for(int i=0;i<m;i++){
auto& l=zd[i];
for(int u=zl[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qG=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qG;id[u]=i;
z7[u]=rev?n-1-Lo[u]:Hi[u];
Qc[u]=rev?n-1-Hi[u]:Lo[u];
zB a=zv[u];if(rev)swap(a.z0,a.zA);
suf[u]=suf[qG]+a;z9[u]=z9[qG]+1;qG=u;
}
}
static zg D[qA][qA],qI[qA][qA];
static double link[qA][qA];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zg zc=zh;
for(int i=0;i<m;i++)for(int u:zd[i]){
zc+=(suf[u].zA-suf[nx[u]].zA)*suf[nx[u]].z0;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qc[x]>=z7[y])return INF;
return D[nx[x]][y]+(suf[x].zA-suf[nx[x]].zA)*suf[y].z0;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zc+=D[zd[i][0]][zd[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zo[v][u]:zo[u][v];
link[u][v]=e.qp/qm-e.zt*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qc[i]+1>z7[j]||Qc[j]>z7[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qt[0][i]+qt[1][j]);
}
static double A[qA][qA],Z[qA][qA],P[qA][qA];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zn*n*z0;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||Qc[p]+1>z7[q]||Qc[q]>z7[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,qG;zg qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qq[96];uint64_t key;End top,alt;};
struct Q2{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qu*n);
State first{};first.alt=nil;first.top={0,-1,n,zc};
for(int i=0;i<m;i++)first.Qq[i]=zd[i][0];
vector<State> qO(1,first),zR;
int size=1;while(size<2*m*qu)size*=2;
vector<int> qy(size,-1),who(size);
vector<Q2> buf;buf.reserve(m*qu);
uint64_t QN[qA],zu=67438199;
for(int i=0;i<n;i++){zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;QN[i]=zu;}
double Q7=z0*zn;
double bias[qA];
for(int u=0;u<n;u++)bias[u]=log(z9[u])*Q3/n;
double gram[8][9]={},coef[8]={};int training=0;
for(int i=0;i<8;i++)gram[i][i]=.065;
auto look=[&](unsigned short *a,int qG,int k,int i){
int u=a[i];
if(u==n||Qc[u]>k||z7[u]<k)return -1e5;
for(int v:(rev?zV[u]:pre[u]))if(z9[a[id[v]]]>=z9[v])return -1e5;
double g=link[qG][u]+bias[u];
for(int j=0;j<m;j++)if(j!=i)g-=qI[u][a[j]]*Q7+P[u][a[j]];
return g*n;
};
auto features=[&](unsigned short *a,int qG,int k,double *x){
double b=-.5,c=-.5,d=-.5,sum=0,power=0,Za=0,urg=0;int cnt=0;
for(int i=0;i<m;i++){
int u=a[i];if(u==n||Qc[u]>k)continue;
double g=n*link[qG][u];
if(g>b){d=c;c=b;b=g;}else if(g>c){d=c;c=g;}else if(g>d)d=g;
power+=g*g;sum+=g;cnt++;Za+=n*qt[1][u];urg+=1./(z7[u]+1-k);
}
x[0]=b;x[1]=c;x[2]=d;x[3]=sum/max(1,cnt);x[4]=power/max(1,cnt);
x[5]=Za/max(1,cnt);x[6]=n*qt[0][qG];x[7]=urg;
};
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qO.size());s++){
const auto& p=qO[s];auto a=p.Qq;
int Qi=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z7[a[i]]<=k){
if(Qi!=-1||z7[a[i]]<k){Qi=-2;break;}
Qi=i;
}
if(Qi==-2)continue;
for(int i=Qi<0?0:Qi;i<(Qi<0?m:Qi+1);i++){
int u=a[i];if(u==n||Qc[u]>k)continue;
bool ok=true;
for(int v:(rev?zV[u]:pre[u]))if(z9[a[id[v]]]>=z9[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qk?p.top.val+link[p.top.qG][u]:-1e90;
double y=p.alt.qr+c<=qk?p.alt.val+link[p.alt.qG][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Q7+bias[u]-hold,q.qT,u,q.qr+c};
uint64_t key=p.key^QN[u];
int h=key&(size-1);
while(qy[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(efit&&k+9<n&&int(buf.size())>qu){
if(k%10==4){
double obs[44][9]={},mean[9]={};int w=0;
for(int t=0;t<44;t++){
Q2& h=buf[(t*983+k*37)%buf.size()];unsigned short a[25];
memcpy(a,qO[h.src].Qq,2*m);a[h.i]=nx[a[h.i]];
features(a,h.top.qG,k+1,obs[w]);
double result=-1e4;
for(int zC=0;zC<3;zC++){
unsigned short r[25];memcpy(r,a,2*m);int qG=h.top.qG;double qp=0;
for(int l=k+1;l<=k+7;l++){
double qi[3]={-1e5,-1e5,-1e5};int which[3]={-1,-1,-1};
for(int i=0;i<m;i++){
double v=look(r,qG,l,i);
if(v< -50)continue;
if(z7[r[i]]==l){qi[0]=v;which[0]=i;which[1]=which[2]=-1;break;}
int j=2;if(v<=qi[j])continue;
while(j>0&&v>qi[j-1]){qi[j]=qi[j-1];which[j]=which[j-1];--j;}
qi[j]=v;which[j]=i;
}
int j=l==k+1?zC:0;
if(which[j]<0){qp=-1e4;break;}
qp+=qi[j];int u=which[j];qG=r[u];r[u]=nx[qG];
}
result=max(qp,result);
}
if(result<-30)continue;
obs[w][8]=result;
for(int j=0;j<9;j++)mean[j]+=obs[w][j];w++;
}
if(w>=12){
for(double &v:mean)v/=w;
for(int i=0;i<8;i++)for(int j=0;j<=8;j++){
double c=0;
for(int t=0;t<w;t++)c+=(obs[t][i]-mean[i])*(obs[t][j]-mean[j]);
gram[i][j]=gram[i][j]*.86+c;
}
double S[8][9];memcpy(S,gram,sizeof S);
for(int i=0;i<8;i++){
S[i][i]+=.021;
for(int j=8;j>=i;j--)S[i][j]/=S[i][i];
for(int j=0;j<8;j++)if(j!=i)for(int l=8;l>=i;l--)S[j][l]-=S[i][l]*S[j][i];
}
for(int j=0;j<8;j++)coef[j]=clamp(S[j][8],-1.3,1.3);
training++;
}
}
if(training){
int count=min(int(buf.size()),qu*2);
if(count<int(buf.size()))nth_element(buf.begin(),buf.begin()+count,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(count);
for(auto &h:buf){
unsigned short a[25];memcpy(a,qO[h.src].Qq,2*m);a[h.i]=nx[a[h.i]];
double x[8];features(a,h.top.qG,k+1,x);double v=0;for(int j=0;j<8;j++)v+=coef[j]*x[j];
h.merit+=v*(training>3?.49:.25)/n;
}
}
}
if(int(buf.size())>qu){
nth_element(buf.begin(),buf.begin()+qu,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qu);
}
zR.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zR[j];
t=qO[b.src];t.key=b.key;t.Qq[b.i]=nx[t.Qq[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->qG});e->qT=hist.size()-1;
}
}
qO.swap(zR);
}
for(auto e:{qO[0].top,qO[0].alt})if(e.val>-1e80){
qF qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qS(qc);
}
}
bool QH(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qS(qW(ql,false,0));
qS(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qj<=qk;
if(smallProblem())return true;
qF qs=cover();
qF qd(n,-1),zl;
for(int u=0;u<n;++u){
if(qs[u]<0) zl.push_back(u);
else qd[qs[u]]=u;
}
if(zl.size()==1)return qa.qj<=qk;
if(zl.size()==3&&weave(zl,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zl.size()>=4&&int(zl.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zl.size();
int qu=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zl,qd,z?qu:qu/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zl.size()==2){
qF zd[2];
for(int s=0;s<2;++s)
for(int u=zl[s];u>=0;u=qd[u]) zd[s].push_back(u);
Qr(zd[0],zd[1],min(zI*.65,qz()+.25),22);
}
if(zm)return false;
qF z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zI*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?zV[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qF qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qc[i]]=i;
Sol v=eval(qc);
qS(qc);
if(v.qj==qk&&unique)return true;
if(v.qj>qk){
qS(qW(qc,back,0));
qS(qW(qc,!back,0));
}
if(qa.qj<=qk&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zv[x],zv[y])>0;});
qS(qW(ql,false,0));
qS(qW(ql,true,0));
return false;
}
bool Qo=false;
qF matching(double qm,double z0,double noise,double qb,const vector<qF>& pieces={}){
const bool q2=!pieces.empty();
int m=q2?int(pieces.size()):n+1;
auto expand=[&](const qF& qd){
qF qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q2) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q2){
Link e=zo[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zt-e.qp/qm;
continue;
}
double w=rho*zo[u][v].zt-zo[u][v].qp/qm;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z0*max(0LL,-zQ(zv[u],zv[v]))*zn;
}
qr(u,v)=w+noise*Qa()/n;
}
vector<int> zU(m,-1),qd(m,-1),qT(m);
vector<double> zi(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zs=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zF=-1;
double QJ=0;
while (u!=-1){
double zc=u==QG?0:QJ-qr(u,qd[u])+zi[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zc+qr(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qT[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zU[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zs+1e-12)return false;
QJ=qD[v];
done[v]=1;
zF=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qD[j]-QJ;
while (zF>=0){
u=qT[zF];
zU[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qb)return{};
if(!augment(row))return{};
}
if(zm&&z0==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zo[qc[i-1]][qc[i]];
internal+=rho*e.zt-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Zb=[&](auto&& dfs,int Qw)->void{
if(qz()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z5.qj*zn;
if(Q1<=qa.q9()+1e-12)return;
vector<int> cycle;
bitset<qA> Qk;
for(int i=0;i<m;++i) if(!Qk[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qk[u];u=qd[u]){
Qk.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qS(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zi;
int QM=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zs=qr(u,v)-zi[v]+Q1-qa.q9();
if(augment(u,zs)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zi=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Zb(Zb,0);
if(complete&&!q2&&leafBound<=qa.q9()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z6(m,-1);
int zj=0;
for(int i=0;i<m;++i) if(z6[i]<0){
for(int j=i;z6[j]<0;j=qd[j]) z6[j]=zj;
++zj;
}
priority_queue<Join> Q4;
auto qP=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q4.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zj>1){
if(qz()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zj;
for(int i=0;i<m;++i){ qP(u,i);qP(v,i); }
}
return expand(qd);
}
void zJ(double qb){
if(n<12)return;
vector<double> z8(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zq(min(n,120)));
int center=zq(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zo[u][v].qp/qm-rho*zo[u][v].zt);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=Qa();
switch (iter%4){
case 0: z+=3.*zP(u,v);break;
case 1: z-=2.*max({zP(u,pivot),zP(pivot,u),zP(v,pivot),zP(pivot,v)});break;
case 2: z+=zP(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z8[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z8[a]<z8[b];});
bitset<qA> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qS(matching(qm,0.,0.,min(qb,qz()+.014),QO));
}
}
struct Node{
zg zA,zY;
int begin,end;
};
struct Edge{
int u,to;
zg qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qj<=qk&&upperLog<=qa.q9()+1e-11;
}
void zf(vector<Node>& qZ,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QL=[&](const qF& zy,zg=INF){
if(qN) qS(qF(zy.rbegin(),zy.rend()));
else qS(zy);
};
int end=qZ.size()-1;
qZ[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qE=qZ[i];
int qS=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(qZ[x.to].zY==INF)continue;
x.qI+=qZ[x.to].zY;
qE.zY=min(qE.zY,x.qI);
qe[qS++]=x;
}
qE.end=qS;
for(int j=qE.begin;j<qE.end;++j) qe[j].qI-=qE.zY;
}
if(qZ[0].zY>=INF)return;
const zg Qm=qk-zh-qZ[0].zY;
qF qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qI) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qk-Qm);
if(Qm<0)return;
vector<zg> QF(qZ.size(),INF);
QF[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qE=qZ[i];
int begin=qE.begin;
qE.begin=z4;
if(QF[i]<=Qm) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zg qr=QF[i]+x.qI;
if(qr>Qm)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z4++]=x;
}
qE.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zE=[&](int u,int v){
if(qN) swap(u,v);
return zo[u][v].qp/qm-rho*zo[u][v].zt;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qE=qZ[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qi=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qi=max(qi,qe[p].value+zE(x.u,qe[p].u));
x.value=qi-lambda*zn*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qE=qZ[i];
int zC=qE.begin;
double qi=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qi){qi=d;zC=p;}
}
const auto& x=qe[zC];
zO+=x.qI;
qp+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Qm;
qc.clear();
int qG=n;
for(int i=0;i!=end;){
const Node& qE=qZ[i];
int zC=-1;
double qi=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zE(qG,qe[p].u);
if(d>qi&&qe[p].qI<=left){
qi=d;
zC=p;
}
}
auto& x=qe[zC];
qc.push_back(x.u);
left-=x.qI;
qG=x.u;
i=x.to;
}
QL(qc,qk-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zn*(double(Qm)-qk-lambda*zO+(lambda-1)*Qm);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Qm&&(lambda==1||zO==Qm) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Qm){
lo=lambda; lowGain=qp; lowCost=zO;
} else{
hi=lambda; highGain=qp; highCost=zO;
if(lambda==1||zO==Qm)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qb||Qm==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qk-Qm)*zn;
double zF=qa.q9()-q0;
struct Label{ double zE; zg money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qT,zg cash,double qL)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qL>zF+1e-12){
QL(qc);
zF=qa.q9()-q0;
}
return;
}
pair<double,int> Qb[64];
int count=0;
for(int p=qZ[qE].begin;p<qZ[qE].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zE(qT,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zn<=zF+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&Qb[j-1].first<value){
Qb[j]=Qb[j-1];
--j;
}
Qb[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=Qb[k].second;
const Edge& x=qe[p];
zg rest=cash-x.qI;
double zG=qL+zE(qT,x.u)-x.qI*zn;
bool dominated=false;
int *link=&first[p],Qk=0;
while (*link>=0&&Qk++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zE>=zG){dominated=true;break;}
if(z.money<=rest&&z.zE<=zG) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zG,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zG);
qc.pop_back();
}
};
explore(explore,0,n,Qm,0.);
}
void QA(double qb){
using Set=bitset<qA>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qu=0;
for(int u=0;u<n;++u) qu+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qu);
}
if(peak>32&&n>20){
qF qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qA];
uint64_t zu=913187;
for(int u=0;u<n;++u){
zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;
hashes[u]=zu;
}
vector<Prefix> qO(1),zR;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int zc=0;
for(int k=0;k<n;++k){
qF qM;
int z7=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++z7;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QS=qZ.size();
for(const auto& p:qO){
if((zc&255)==0&&(qz()>qb||qe.size()>680000||qZ.size()>240000))return;
qZ[zc].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z7;++j) if(!p.z4[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q3[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zR[table[h]].z4!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zR.size()>=25000)return;
qy[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
qZ.push_back({qZ[zc].zA+zv[u].zA,INF,0,0});
}
qe.push_back({u,QS+table[h],qZ[zc].zA*zv[u].z0,0});
}
qZ[zc].end=int(qe.size());
++zc;
}
if(zR.empty())return;
qO.swap(zR);
}
if(qz()<qb&&qO.size()==1) zf(qZ,qe,qb,false,true);
}
struct zN{
int Q0,Q6,QK,end;
};
struct zL{
qF qJ;
int zM[qA];
zB ze[qA];
Sol value;
double qx=0;
zg Qm;
explicit zL(qF zy):qJ(move(zy)),value(eval(qJ)),Qm(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qJ[k];
zM[u]=k;
ze[k+1]=ze[k]+zv[u];
}
}
int at(int i) const{ return i>=0&&i<n?qJ[i]:n; }
bool Q9(zN m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qJ[i];
if(i+d-b>Hi[u])return false;
for(int v:zV[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qJ[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qJ[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qJ[k]])return false;
}
return true;
}
double test(zN m,double qn,Sol& qY,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qJ[a]]||a<Lo[qJ[c]]))return qn;
zg Qh=0;
if(!zm){
zB left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qh=zQ(left,middle+right)+zQ(middle,right);
}
zg qj=value.qj+Qh;
if(qj>Qm)return qn;
int Qq=at(a-1),tail=at(d),x=qJ[a],y=qJ[b-1],u=qJ[c],v=qJ[d-1];
Link zx=zo[Qq][u]+zo[y][tail]-zo[Qq][x]-zo[v][tail];
if(b==c) zx=zx+zo[v][x]-zo[y][u];
else{
int f=qJ[b],l=qJ[c-1];
zx=zx+zo[v][f]+zo[l][x]-zo[y][f]-zo[l][u];
}
double charge=Qh*zn+rho*zx.zt;
if(qj>qk||value.qj>qk)
charge+=qx*zn*(max(0LL,qj-qk)-max(0LL,value.qj-qk));
int zc=Q+value.qe.qp;
double gainChange=0;
if(zx.qp){
if(zc>0&&zc+zx.qp>0){
double r=double(zx.qp)/zc;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zx.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q9(m)))return qn;
qY={qj,value.qe+zx};
return deltaScore;
}
void apply(zN m,Sol qY){
auto [a,b,c,d]=m;
auto begin=qJ.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qY;
if(value.beats(qa)||value.qj<z5.qj) qS(qJ);
}
void zZ(double qb,int sweeps){
Qm=max(qk,value.qj);
qx=value.qj>qk?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zq(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qb)return;
double qn=1e-13;
Sol qY;
zN qi{};
auto consider=[&](zN m){
Sol zG;
double d=test(m,qn,zG);
if(d>qn){
qn=d;
qi=m;
qY=zG;
}
};
int lo=Lo[qJ[i]],hi=Hi[qJ[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qJ[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qJ[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qJ[j]]<=i) consider({i,end,j,j+len});
}
if(qi.end){
apply(qi,qY);
Qm=max(qk,value.qj);
}
}
}
}
};
vector<int> outE[qA],inE[qA];
void QQ(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qz()<1.14;
if(pr&&!zm&&qk>=z5.qj&&qk-z5.qj<=qk/82)
QW=clamp(.047*qk/(qk-z5.qj+.001*qk),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qj<=qk)qm=max(qm*.8,double(Q+qa.qe.qp));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zv[i],zv[j])>0;});
int loc[qA];
zB cum[qA];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zv[s[i]];}
static float ql[qA][qA];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zo[i][j].zt-zo[i][j].qp/qm;
if(!zm){
zB p=zv[i]+zv[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zv[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zQ(zv[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zv[s[b]]);
if(loc[i]>loc[j])d+=zQ(zv[j],zv[i]);
z+=d*zn*.95*QW;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},zm?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qt[0][i]+qt[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zN propose(const zL& qc){
int i=zq(n),j=0;
unsigned kind=zq(16);
if(kind<8){
int u=qc.qJ[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zq(wanted.size()),zq(wanted.size()));
j=qc.zM[wanted[z8]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zq(kind>=6?min(33,n):7);
if(zq(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zq(n);
else{
int qC=min(n,kind<11?13:49);
j=i+zq(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zq(min(z3/2,8));
int right=zq(2)?left:1+zq(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zq(min(z3-1,12));
int k=zq(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zL& r,double temp){
int i=zq(n);
int len=1;
if(zq(3)) len+=zq(min(n-i,zq(3)?4:14));
int e=i+len;
const qF& qJ=r.qJ;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qJ[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:zV[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qJ[i],y=qJ[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zP=[&](int a,int b){
return zo[a][b].qp*slope-zo[a][b].zt*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zB load=r.ze[e]-r.ze[i];
double q8[qA];
zg spare=r.Qm-r.value.qj;
q8[i]=insert(r.at(i-1),r.at(e));
double qi=q8[i];
for(int j=i-1;j>=lo;--j){
int u=qJ[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qr=zQ(r.ze[i]-r.ze[j],load);
q8[j]=qr<=spare?insert(r.at(j-1),u)-qr*zn:-1e80;
qi=max(qi,q8[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qJ[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qr=zQ(load,r.ze[j+len]-r.ze[e]);
q8[j]=qr<=spare?insert(u,r.at(j+len))-qr*zn:-1e80;
qi=max(qi,q8[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q8[j]+9*temp>qi) sum+=exp((q8[j]-qi)/temp);
q8[j]=sum;
}
int j=lower_bound(q8+lo,q8+hi+1,Qa()*sum)-q8;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zD(qF a,qF b,bool qg,double qb){
if(a==b||qz()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qA],ib[qA];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qO(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qA]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int q0=qZ.size();
qd.clear();
for(auto Q8:qO){
int x=Q8.x,y=Q8.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zB q4=zv[u];
if(qg) swap(q4.zA,q4.z0);
if(index[i]<q0){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zA+q4.zA,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zA*q4.z0,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qO.swap(qd);
}
zf(qZ,qe,qb,qg);
}
void bridge(zL& r,double temp){
int k=zq(n),u=r.qJ[k];
bool qg=zq(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zq(adj.size()),zq(adj.size()))],j=r.zM[v];
if(qg) swap(k,j);
if(j==k+1)return;
zN qi{};
Sol pick;
double zI=temp*log(Qa());
auto qP=[&](zN m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;qi=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qJ[i]]-i);
if(Lo[r.qJ[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qJ[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qJ[i]])continue;
qP({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qP({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qP({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qP({j,k+1-h,k+1-h,k+1});
}
}
if(qi.end) r.apply(qi,pick);
}
void Zc(zL& qV,double qb,int qo){
double begin=qz();
if(qb<=begin)return;
bool qX=!zm&&z5.qj>=qk-qk/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zm&&qh) heat*=.48;
if(!zm&&qh&&!qo) heat=.094/n;
if(!qX&&!zm&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qV.qJ;
qV.Qm=qX&&qo%3!=0?qk+qk/500:qk;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zm?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qX){
qF qa=ans;
zD(qa,qV.qJ,qo&1,min(qb,qz()+.006));
zD(checkpoint,qV.qJ,!(qo&1),min(qb,qz()+.006));
checkpoint=qV.qJ;
nextJoin+=.16;
}
qV.qx=5+200*t*t*t;
if(t>.83&&qV.value.qj>qk) qV=zL(ans);
if(t>.83) qV.Qm=qk;
if(!qX&&!zm){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qV,temp*.92);
}
for(int q4=0,zz=qX||zm?1024:448;q4<zz;++q4){
zN move=propose(qV);
if(!move.end)continue;
Sol qY;
double zs=temp*log(Qa());
if(qV.test(move,zs,qY)>zs) qV.apply(move,qY);
}
}
}
qF Qp(qF ref,int qC,int qu,bool qN,double z0,
double bias,double qb,bool zT=false){
using zK=uint64_t;
if(qz()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qA],rel[qA],z7[qA];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qN?n-1-Hi[u]:Lo[u]);
z7[u]=min(i+qC,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zo[v][u]:zo[u][v];
return n*(e.qp/qm-rho*e.zt);
};
double row[qA]={},col[qA]={};
for(int q4=0;q4<4&&bias>0;++q4){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q4&1)?b:a,v=(q4&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(z7[u]<n-1)continue; }
else if(rel[u]+1>z7[v]||z7[u]+1<rel[v] ||
(qN?q3[v][u]:q3[u][v]))continue;
double z=worth(u,v)-((q4&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q4&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q2((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q2[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,zb;};
struct End{double qL;int u,zb;};
struct Group{zK qB;End qi,qv;};
vector<Zf> history;
history.reserve(2*qu*n);
vector<Group> qH,qd;
const End empty{-1e80,n,-1};
qH.push_back({(zK(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qu*(4*qC+8)) size*=2;
vector<int> QZ(size,-1),qy(size,-1);
vector<zK> keys(size);
qd.reserve(qu*(qC+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,za;};
vector<Proposal> list;
vector<int> zW;
int Qf=0;
if(zT){
qZ.reserve(n*qu+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qu*4));
list.reserve(qu*(qC+2));
zW.resize(qu*(qC+2)+1);
}
const double Q7=(qN?-1.:1.)*n*z0*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zK need[64]={},zk[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zk[max(0,z7[u]-k)]|=zK(1)<<p;
for(int a:(qN?zV[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zk[d]|=zk[d-1];
qd.clear();
list.clear();
for(const Group& g:qH){
zK z2=full&~g.qB;
zK qw=z2&released;
if(!(g.qB&1)) qw&=1;
for(int d=0;d<qC&&qw;++d){
zK Qn=z2&zk[d];
if(__builtin_popcountll(Qn)>=d+1){qw&=Qn;break;}
}
if(!qw)continue;
const double* a=&q2[g.qi.u*(n+1)];
const double* b=&q2[g.qv.u*(n+1)];
zB crossed;
while (qw){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zK bit=zK(1)<<p;
z2^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qB)){
double s=g.qi.qL+a[u],t=g.qv.qL+b[u];
double value=max(s,t)-Q7*zQ(crossed,zv[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qi.zb:g.qv.zb};
zK za=(g.qB|bit)>>1;
int h=int((za*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[QZ[h]].qB!=za) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=za;
QZ[h]=int(qd.size());
qd.push_back({za,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qL>e.qi.qL){e.qv=e.qi;e.qi=end;}
else if(end.qL>e.qv.qL) e.qv=end;
}
if(zT) list.push_back({Qf+int(&g-qH.data()),u,QZ[h]});
}
}
crossed=crossed+zv[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qu){
nth_element(qd.begin(),qd.begin()+qu,qd.end(),
[](const Group& a,const Group& b){return a.qi.qL>b.qi.qL;});
if(zT){
zK Qg=(zK(1)<<qC)-1;
for(int i=qu;i<int(qd.size());++i) if(qd[i].qB==Qg){
swap(qd[i],qd[qu-1]);
break;
}
}
qd.resize(qu);
}
if(zT){
int q0=qZ.size();
qZ.resize(q0+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zW[QZ[h]]=q0+i;
}
int it=0;
for(int j=Qf;j<q0;++j){
Node& qE=qZ[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.za];
if(to<0)continue;
int u=x.u;
zB q4=zv[u];
if(qN) swap(q4.zA,q4.z0);
qZ[to].zA=qE.zA+q4.zA;
qe.push_back({u,to,qE.zA*q4.z0,0});
}
qE.end=qe.size();
}
Qf=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zb});
e.zb=int(history.size())-1;
};
save(g.qi);
if(g.qv.qL>-1e75) save(g.qv);
}
qH.swap(qd);
}
qF qc;
for(int i=qH[0].qi.zb;i>=0;i=history[i].zb) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qS(qc);
if(zT&&qz()<qb) zf(qZ,qe,qb,qN);
return qc;
}
void bandSearch(qF zc,int w,double qb){
if(qz()>=qb||zc.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qA],qK[qA];
for(int k=0;k<n;++k) where[zc[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zc[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qK[j-left]=qB;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zc[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
zg zA=qZ[id].zA;
unsigned q1=(qB&1)?qw&~qB:qw&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qK[j]&~qB)continue;
int u=zc[left+j],za=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(za)>>w)>(w==7?2:1))continue;
if(lookup[za]<nextLayer){
lookup[za]=qZ.size();
qZ.push_back({zA+zv[u].zA,INF,0,0});
qd.push_back(za);
}
qe.push_back({u,lookup[za],zA*zv[u].z0,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zf(qZ,qe,qb);
}
void remix(const qF& qc,double qb,int Qu){
qF zd[2];
int run=1+zq(6),QR=0;
for(int u:qc){
if(!zq(run)) QR^=1;
zd[QR].push_back(u);
}
Qr(zd[0],zd[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qj>qk;++k){
bool back=k%2,unique;
auto& qZ=back?pre:zV;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zq(i+1)]);
}
qF qc=contract(cover(back),back,unique);
qS(qc);
if(qa.qj>qk) qS(qW(qc,back,0));
}
for(int it=0;qa.qj>qk&&qz()<qb;++it){
if(!q6.empty()){
zL work(q6);
work.zZ(min(qb,qz()+.08),12);
if(qa.qj>qk) bandSearch(q6,4,qb);
if(qa.qj>qk&&qz()<qb)
Qp(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qj<=qk)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q6,qb,0);
}
if(qa.qj<=qk)return;
qF qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?zV[u]:pre[u];
if(!q1.empty()) qs[u]=q1[zq(q1.size())];
}
qF qc=contract(qs,back,unique);
qS(qc);
for(int dir=0;dir<2;++dir){
qF qY=qW(qc,dir,0);
qS(qY);
if(qa.qj<=qk)return;
if(!qY.empty()&&qz()<qb){
zL repair(qY);
repair.zZ(min(qb,qz()+.04),8);
}
}
}
}
qF bundles(const qF& Qg,double jitter,bool inverse){
struct Block{
qF qc;
int rel,z7;
double center;
bitset<qA> in,qT,qd;
};
vector<Block> q7(n);
int zU[qA],Qs[qA];
for(int k=0;k<n;++k){
int u=Qg[k];
zU[u]=u;
Qs[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.z7=Hi[u];
b.qT=q3[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zo[u][v].qp/max(1.,Q+88000.*(n-1))-zo[u][v].zt*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qL=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zx=qL-.5*(row+col);
double zH=zx+.27*qL+jitter*(Qa()-.5);
zH-=.12*abs(Qs[u]-Qs[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto zV=(x.qd|y.qd)&~all;
if((pre&zV).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.z7,y.z7-len,n-sz-int(zV.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.z7=hi;x.in=all;x.qT=pre;x.qd=zV;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q7[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.z7+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qF hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qW(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qA][qA];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qA]={},in[qA]={};
auto w=[&](int u,int v){
Link z=zo[u][v];return z.qp*denom-z.zt*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qt[0][i];
in[i]=.095*in[i]+1.81*qt[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qm=heat/n;
int Qk[qA]={},Ze=0;
qF qH=ans;
double qT=qa.q9();
static float qr[qA][qA];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qA][qA];
vector<pair<int,int>> touched;
auto zz=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qH[k-1],v=qH[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q5=6;
zL QD(ans);
double QB=0;
while(qz()<stop){
double rent=0;
if(QW>1){
qT=QD.value.q9()-QB;
rent=(QW-1)*zn*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zL r=QD;
double z1=QB,Qd=0;
qF branch;
double zS=-1e90;
double zw=qa.q9();
++tries;++qy;
int op=0;
double ticket=Qa()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zq(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zq(2);
double zr=qm*(.3+Qa())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zq(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zq(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zq(n+1-l);
if(zq(2))cut+=l;
}
for(int z=op==1?2+zq(14):0;z>0;--z){
int k=1+zq(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qm=qk+qk/800;
r.qx=3;
if(QW>1||(!narrow&&zq(8))){
struct Q2{
zL r;
int Qn;
double qx;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qL,tax;
};
vector<Q2> qO,QC;
qO.reserve(10);QC.reserve(10);
qO.push_back({QD,cut,QB});
double QV=.81+.14*Qa();
int Ql=4+zq(4);
static int Qe[qA][qA];
for(int z=0;z<min(Qw,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qO.size());j++){
auto& qE=qO[j];auto& p=qE.r;
int k=qE.Qn;
Qe[p.at(k-1)][p.at(k)]=qy;
double zc=p.value.q9()-qE.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qJ[a]]||Lo[p.qJ[b]]>a)return;
int l=p.at(a-1),x=p.qJ[a],m=p.qJ[b-1],y=p.qJ[b],h=p.qJ[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qe[u][v]==qy)return;
zg Qh=mode==0?0:zQ(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qj+Qh>qk)return;
double q=zc+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qh*zn;
double val=q+QV*loss(u,v)-rent*(p.value.qj+Qh-QD.value.qj);
if(val+.3*zr<=qn)return;
val+=.3*zr*Qa();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qL)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qj+Qh,p.value.qe+zo[l][y]+zo[m][t]+zo[h][x]-zo[l][x]-zo[m][y]-zo[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qx+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zM==num)num=min(num+1,Ql);
while(zM&&top[zM-1].qL<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Ql)qn=top[num-1].qL;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qA> F,G;
F.set(k);G.set(k);
auto add=[&](int i,bool left){
if(i<0||i>n)return;
if(left&&!F[i])a[A++]=i,F.set(i);
if(!left&&!G[i])b[B++]=i,G.set(i);
};
int h=z?4:7;
for(int s=-h;s<=h;s++)add(k+s,true),add(k+s,false);
int l=A,r=B;
if(k)for(int v:outE[p.qJ[k-1]]){
add(p.zM[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qJ[k]]){
add(1+p.zM[v],false);
if(B-r>=(z?10:15))break;
}
auto join=[&](int u,int v){
if(k<u&&u<v)push(k,u,v);
else if(u<v&&v<k)push(u,v,k);
else if(v<k&&k<u)push(v,k,u);
};
for(int x=0;x<A;x++)for(int y=0;y<B;y++)join(a[x],b[y]);
for(int x=l;x<A;x++)for(int t=1;t<=h+1;t++){
int v=a[x]+t;
if(v<=n&&!G[v])join(a[x],v);
}
for(int y=r;y<B;y++)for(int t=1;t<=h+1;t++){
int u=b[y]-t;
if(u>=0&&!F[u])join(u,b[y]);
}
}else{
int L=z?7:10;
if(k){
int cnt=z?10:14;
for(int u:outE[p.qJ[k-1]]){
int i=p.zM[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qJ[k]]){
int i=p.zM[u]+1;
if(i<k)for(int w=1;w<=L;w++){push(i-w,i,k);if(w<4)push(i,k,k+w);}
if(!--cnt)break;
}
}
int r=z?13:23;
for(int i=1;i<=r;i++)for(int w=1;w<=3;w++){
push(k,k+i,k+i+w);push(k-i-w,k-i,k);if(w<=2)push(k-i,k,k+w);
}
}
};
if(zm)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qO[p.who].r,p.qd,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qL=p.v.q9()-p.tax-rent*(p.v.qj-QD.value.qj);
if(qL>max(zS,qT-.16/n)){zS=qL;branch=row.qJ;Qd=p.tax;}
}
if(qa.q9()>zw+1e-12)break;
qO.swap(QC);
}
}else
for(int t=0;t<Qw&&qz()<stop;t++){
zN qi{};
Sol qY;
double high=-1e9,zs=-(t?.62:.48)/n;
int qd=-1;
double zb=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zN QT{};
double bias=.019/n;
auto qP=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zx=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zx+=qr[z][x]-qr[y][u];
else zx+=qr[z][r.qJ[b]]+qr[r.qJ[c-1]][x]-qr[y][r.qJ[b]]-qr[r.qJ[c-1]][u];
zB X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zQ(X,Y+Z)+zQ(Y,Z);
zg qj=r.value.qj+dc;
if(qj>r.Qm)return;
double qp=zx-zn*(dc+3*(max(0LL,qj-qk)-max(0LL,r.value.qj-qk)));
if(qp<=zs)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qy)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qJ[b]]==qy||ban[r.qJ[c-1]][x]==qy)return;
check(z,r.qJ[b],a+d-c);check(r.qJ[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zr*Qa();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zb){
third=qv;qv=zb;zb=ql;QT=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zq(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qk[i]==Ze)return;
Qk[i]=Ze;zb=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qq=r.at(a-1),tail=r.at(b);
int x=r.qJ[a],y=r.qJ[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qJ[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qq]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qJ[a-k]]<b-k)break;
qP({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qJ[a+k]]>a)continue;
qP({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qJ[b-k-1]]<b-1)continue;
qP({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qP({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qP({a,a+2,b,b+2});
if(!close){qP({a,a+1,b,b+2});qP({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qP({a,a+1,b,b+i});
qP({a,a+2,b,b+i});
if(b-a>i){qP({a,a+i,b,b+1});qP({a,a+i,b,b+i});}
}
}
}
}
if(zb>-1e8){
double merit=zb+min(bias,.23*(zb-qv+(close?0:zb-third)));
if(merit>high){
high=merit;qi=QT;qY=ins;qd=send;
zs=max(zs,high-bias-floorGap*credit-zr);
}
}
};
++Ze;
int rad=narrow?17:close?7:zq(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qJ[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qJ[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qi.end)break;
for(int k:{qi.Q0,qi.Q6,qi.QK,qi.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qi;
auto qx=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z1-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qi,qY);
z1+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.q9()>zw+1e-12){break;}
if(t>=1&&r.value.qj<=qk&&r.value.q9()-z1>zS&&r.value.q9()-z1>qT-.175/n){
zS=r.value.q9()-z1;Qd=z1;branch=r.qJ;
}
if(r.value.q9()<zw-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zD(ans,r.qJ,zq(2),stop);
bool win=qa.q9()>zw+1e-12;
if(win){zX=0;q5=max(6,q5-2);}
else if(++zX%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qT?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qH=ans;QD=zL(ans);QB=zz(ans);qT=qa.q9()-QB;
}else if(zS+Qd>zw-.86/n&&zS>qT+drift*log(Qa())){
qH=move(branch);qT=zS;QB=Qd;QD=zL(qH);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qi=-1e9;
for(int x=0;x<25;x++){
int j=1+zq(n-1),u=qH[j-1],v=qH[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qi){qi=s;k=j;}
}
bump(k);
}
QB=zz(qH);qT=QD.value.q9()-QB;
}
}
reset();
}
void search(){
if(QH()){Qo=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qz()+.75,zI*.35));
if(!qh) QA(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zm))qf=min(qf,qz()+.61);
if(qa.qj>qk) rescue(hard);
if(qa.qj>qk||qz()>=qf)return;
QQ();
if(qh){
qS(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zm){
for(int t=0;t<3&&!Qo&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qS(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qo)return;
zL Zd(ans);
Zd.zZ(min(qf,qz()+.14),16);
if(zm&&qh) zJ(min(qf,qz()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zS=!qh&&z3<75*n;
qF Qj=q6;
if(!qh&&z5.qj<qk-qk/200){
for(int q4=0;q4<4&&qz()<qf*.13;++q4){
qF qc=bundles(q4<2?q6:ans,.02+q4*.019,q4%2);
if(eval(qc).qj>qk)continue;
zL zu(qc);
qS(qc);
zu.zZ(min(qf,qz()+.023),5);
zD(ans,zu.qJ,q4%2,min(qf,qz()+.012));
}
}
double QX=qa.q9();
int zX=0;
for(int qo=0;qz()<qf;++qo){
if(qa.q9()>QX+1e-8){QX=qa.q9();zX=0;}
else ++zX;
if(zX>=5&&qz()>.94&&(n<=68||z3<=9*n))break;
bool qX=!zm&&z5.qj>=qk-qk/200;
if(zS&&!qX&&qz()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Ql=min(qo%3==0?620:470,148000/n);
qF zu=Qp(ans,w,Ql,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zu).qj<=qk){
zL tune(zu);
tune.zZ(min(qf,qz()+.03),5);
}
}
if(!qh&&qz()<qf){
int w=qX?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qX?.25:.12)));
}
if(qX&&!qh&&qz()<qf){
int qC=qo%3==0?14:qo%3==1?21:10;
int qu=min(520,106000/n);
Qp(qo%3==0?q6:ans,qC,qu,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zm&&qh&&qo) zJ(min(qf,qz()+.15));
qF old=ans;
qF qc=ans;
if(qo%4==2&&(qX||qh||qo>4)){
qF qv=(!qX&&!qh)?
bundles(q6,.1,zq(2)):qW(q6,zq(2),.6+Qa()*2.);
Sol v=eval(qv);
if(v.qj<=qk){
qS(qv);
qc=move(qv);
} else if(qX) qc=q6;
}
if(qo&&qh&&qo%3==1){
qF qv=matching(max(1,Q+qa.qe.qp),zm?0.:5.,.02*Qa(),min(qf,qz()+.12));
if(eval(qv).qj<=qk){
qS(qv);
qc=move(qv);
}
}
zL work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qh) slice*=.45;
if(zS&&!qX) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qf-reserve,qz()+slice),qo);
if(!qh&&qz()<qf){
double qb=min(qf,qz()+.050);
zD(ans,work.qJ,qo&1,qb);
zD(ans,Qj,!(qo&1),qb);
zD(ans,old,qo&1,qb);
Qj=work.qJ;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zL polish(ans);
polish.zZ(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qj<=qk)Zg(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
