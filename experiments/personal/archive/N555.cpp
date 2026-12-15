#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zi = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qz = 501;
constexpr zi INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q3 = Clock::now();
double zK = 4.30;
double qw(){ return chrono::duration<double>(Clock::now()-Q3).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zl(int count){ return (uint64_t(rng())*count)>>32; }
double z4(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q2=0,size=0;
int qb(){
if(q2==size){
size=fread(buffer,1,sizeof buffer,stdin);
q2=0;
if(!size)return -1;
}
return buffer[q2++];
}
zi qW(bool QO=false){
int c=qb();
while (c>=0&&c<=' ') c=qb();
zi value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qb();
}
if(!QO)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qb(); c>='0'&&c<='9'; c=qb(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zt;
struct Link{
int qp=0,zs=0;
Link operator+(Link b) const{ return{qp+b.qp,zs+b.zs}; }
Link operator-(Link b) const{ return{qp-b.qp,zs-b.zs}; }
};
struct zv{
zi zE=0,z1=0;
zv operator+(zv b) const{ return{zE+b.zE,z1+b.z1}; }
zv operator-(zv b) const{ return{zE-b.zE,z1-b.z1}; }
};
zi zO(zv a,zv b){ return b.zE*a.z1-a.zE*b.z1; }
int n,Q,Lo[qz],Hi[qz];
zi qk,zj;
double zn;
zv zx[qz];
Link zq[qz][qz];
qC pre[qz],zV[qz],topo;
bitset<qz> q5[qz],succs[qz];
bool qh=true,zr=true;
struct Sol{
zi qi=INF;
Link qe;
double zc() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zn - qe.zs*rho;
}
bool beats(const Sol& qr) const{
if(qi==INF)return false;
if(qi>qk||qr.qi>qk)return qi<qr.qi;
return zc()>qr.zc()+1e-13;
}
};
Sol qa,z7;
qC ans,q8;
bool readProblem(){
n=zt.qW();
if(n<1||n>=qz)return false;
zi Q8=zt.qW();
qk=zt.qW();
zn=1./qk;
for(int i=0;i<n;++i){
Q+=zt.qW(true);
zx[i]={zt.qW(),zt.qW()};
zj+=Q8*zx[i].z1+zt.qW()*zx[i].zE;
if(zO(zx[i],zx[0])) zr=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qp=zt.qW(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zs=zt.qW(true);
int m=zt.qW();
qh=(m==0);
while (m--){
int u=zt.qW()-1,v=zt.qW()-1;
zV[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qU(n);
for(int u=0;u<n;++u){
Lo[u]=zt.qW()-1;
Hi[u]=zt.qW()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qU[u]=pre[u].size();
if(!qU[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q5[u].count()));
for(int v:zV[u]){
q5[v]|=q5[u];
q5[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qU[v]) topo.push_back(v);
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
Sol eval(const qC& qc){
if(int(qc.size())!=n)return{};
Sol value{zj,{}};
zi context=0;
bitset<qz> zW;
int za=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||zW[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!zW[v])return{};
zW.set(u);
value.qi+=context*zx[u].z1;
context+=zx[u].zE;
value.qe=value.qe+zq[za][u];
za=u;
}
return value;
}
void qR(const qC& qc){
Sol v=eval(qc);
if(v.qi<z7.qi){
z7=v;
q8=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qx(n),q7(all+1);
vector<zi> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qx[i]|=1<<u;
}
for(int qt=1;qt<=all;++qt)
q7[qt]=q7[qt&(qt-1)]+zx[__builtin_ctz(qt)].zE;
tail[all]=0;
for(int qt=all-1;qt>=0;--qt){
for(int s=qx[__builtin_popcount(qt)]&~qt;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qt))
tail[qt]=min(tail[qt],tail[qt|(1<<u)]+q7[qt]*zx[u].z1);
}
}
qC zB;
int qt=0;
for(int k=0;k<n;++k){
for(int s=qx[k]&~qt;s;s&=s-1){
int u=__builtin_ctz(s),qb=qt|(1<<u);
if(!(qK[u]&~qt)&&tail[qt]==tail[qb]+q7[qt]*zx[u].z1){
zB.push_back(u);
qt=qb;
break;
}
}
}
qR(zB);
if(n>11)return false;
zB.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z6,Sol cur,int qT)->void{
if((++calls&4095)==0&&qw()>zK*.55) done=false;
if(!done)return;
if(z6==all){
if(cur.beats(qa)) qR(zB);
return;
}
for(int s=qx[zB.size()]&~z6;s;s&=s-1){
int u=__builtin_ctz(s),qb=z6|(1<<u);
zi qi=cur.qi+q7[z6]*zx[u].z1;
if(qK[u]&~z6||qi+tail[qb]>qk)continue;
zB.push_back(u);
visit(visit,qb,{qi,cur.qe+zq[qT][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zj,{}},n);
return done;
}
qC qY(const qC& hint,bool qg,double focus){
vector<int> Qd(n),rel(n),QG(n),qU(n),z9(n);
for(int k=0;k<n;++k){
int u=hint[k];
z9[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qd[u]=qg?n-1-Lo[u]:Hi[u];
++QG[Qd[u]];
qU[u]=(qg?zV[u]:pre[u]).size();
}
for(int i=0,zC=0;i<n;++i){
zC+=QG[i];
QG[i]=i+1-zC;
}
qC result;
int za=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qj=-1e100;
for(int u=0;u<n;++u){
if(qU[u]||rel[u]>i||Qd[u]>bound)continue;
Link zA=qg?zq[u][za]:zq[za][u];
double bid=-double(z9[u])/n;
if(focus>0)
bid+=focus*(n*(zA.qp/qm-rho*zA.zs)+.04*z4());
if(bid>qj){qj=bid;pick=u;}
}
if(pick<0)return{};
qU[pick]=-1;
for(int v:(qg?pre[pick]:zV[pick])) --qU[v];
for(int j=i+1;j<Qd[pick];++j) --QG[j];
result.push_back(pick);
za=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qC cover(bool qg=false){
qC qu(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qg?pre[u]:zV[u])) if(Qc[v]!=qA){
Qc[v]=qA;
if(qu[v]<0||self(self,qu[v],qA)){
qu[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qu;
}
qC contract(qC qu,bool qg,bool& unique){
vector<zv> size(zx,zx+n);
vector<qC> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qC qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zi zz=u<0?0:zO(size[u],size[v]);
if(u<0||(qg?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qu[u]<0?qX:q9[qu[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qu[u]>=0) size[qu[u]]=size[qu[u]]+size[u];
for(int& p:qu) if(p==u) p=qu[u];
}
if(qg) reverse(qX.begin(),qX.end());
return qX;
}
void Qq(const qC& a,const qC& b,double qP,int Qu){
if(a.empty()||b.empty()||qw()>=qP)return;
const qC* zf[2]={&a,&b};
int QV[qz],where[qz],qK[qz]={};
int count[2]={int(a.size()),int(b.size())};
zi zE[2][qz]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zf[s])[j];
QV[u]=s;
where[u]=j;
zE[s][j+1]=zE[s][j]+zx[u].zE;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QV[u]!=QV[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zC=(count[0]+1)*stride;
struct Step{ zi qJ; int u,to; };
struct Cell{
zi low=INF;
Step move[2];
int qU=0;
};
vector<Cell> grid(zC);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zD=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zf[s])[index],to=at+(s?1:stride);
if(zD<Lo[u]||zD>Hi[u]||qK[u]>zD-index||grid[to].low==INF)continue;
zi qq=zx[u].z1*(zE[0][i]+zE[1][j])+grid[to].low;
state.low=min(state.low,qq);
state.move[state.qU++]={qq,u,to};
}
for(int k=0;k<state.qU;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zi Qv=qk-zj-grid[0].low;
qC qc;
for(int at=0;at!=zC-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qv<0)return;
vector<array<double,2>> value(zC);
double zJ=1,low=1,high=0;
for(int it=0;it<Qu&&qw()<qP;++it){
double qm=max(1,Q+qa.qe.qp);
auto zA=[&](int u,int v){ return zq[u][v].qp/qm-zq[u][v].zs*rho; };
for(int at=zC-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qU;++k){
const Step& x=cell.move[k];
const auto& qO=grid[x.to];
double future=qO.qU ? -1e100:0.;
for(int h=0;h<qO.qU;++h)
future=max(future,zA(x.u,qO.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qJ*zn;
}
}
int za=n;
zi qM=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zC-1;){
auto& cell=grid[at];
int k=0;
if(cell.qU==2){
k=value[at][1]+zA(za,cell.move[1].u)>value[at][0]+zA(za,cell.move[0].u);
if(cell.move[k].qJ>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qJ;
za=x.u;
qc.push_back(za);
at=x.to;
}
qR(qc);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qe.qp==qm)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zo,const qC& qb){
int a[3][qz],l[3]={},id[qz],at[qz],need[qz][3]={};
zi sum[3][qz]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qb[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zx[u].zE;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z1=1;
for(int pass=0;pass<9&&qw()<zK*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qw()>zK*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zi t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qj=dp[z%M][i];qj=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zs*rho;
if(d>qj){qj=d;from[z][i]=j;}
}
qj-=(t-zx[u].zE)*zx[u].z1*zn*z1;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qC q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qR(q);
if(r.qi>qk){z1*=10;continue;}
if(z1>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qv[2][qz],QU=1;
bool pr;
template<class F>void QB(F c,double Qy,int Qu,double za){
double Q1[2][qz]={};
for(int h=0;h<Qu&&qw()<za;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qj[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q1[1-a][j];
if(q<=qj[9])continue;
int k=9;
while(k&&q>qj[k-1])qj[k]=qj[k-1],k--;
qj[k]=q;
}
double v=qj[9];
for(int k=8;k>=0;k--)v+=(qj[k]-v)*Qy;
Q1[a][i]+=(v-Q1[a][i])*.76;
}
}
memcpy(qv,Q1,sizeof Q1);
}
void braid(qC zo,const qC& qb,int qB,double z1,double qd,bool rev,double Q6){
int m=zo.size();
if(m<2||m>96||qw()>=qd)return;
int nx[qz],id[qz],Qd[qz],Qo[qz],Qt[qz]={};
qC zf[96];
zv suf[qz];
for(int i=0;i<m;i++){
auto& l=zf[i];
for(int u=zo[i];u>=0;u=qb[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int za=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=za;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zv a=zx[u];if(rev)swap(a.z1,a.zE);
suf[u]=suf[za]+a;Qt[u]=Qt[za]+1;za=u;
}
}
static zi D[qz][qz],qJ[qz][qz];
static double link[qz][qz];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zi ze=zj;
for(int i=0;i<m;i++)for(int u:zf[i]){
ze+=(suf[u].zE-suf[nx[u]].zE)*suf[nx[u]].z1;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q5[x])[y]||Qo[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zE-suf[nx[x]].zE)*suf[y].z1;
};
zi x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
ze+=D[zf[i][0]][zf[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qp/qm-e.zs*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q5[j][i]:q5[i][j])||Qo[i]+1>Qd[j]||Qo[j]>Qd[i]+1?0.:link[i][j];},.175,6,qd);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qv[0][i]+qv[1][j]);
}
static double A[qz][qz],Z[qz][qz],P[qz][qz];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zn*n*z1;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q5[p])[q]||Qo[p]+1>Qd[q]||Qo[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,za;zi qq;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Zd{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qB*n);
State first{};first.alt=nil;first.top={0,-1,n,ze};
for(int i=0;i<m;i++)first.QA[i]=zf[i][0];
vector<State> qV(1,first),zR;
int size=1;while(size<2*m*qB)size*=2;
vector<int> qA(size,-1),who(size);
vector<Zd> buf;buf.reserve(m*qB);
uint64_t QP[qz],zp=67438199;
for(int i=0;i<n;i++){zp^=zp<<13;zp^=zp>>7;zp^=zp<<17;QP[i]=zp;}
double Q4=z1*zn;
double bias[qz];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q6/n;
for(int k=0;k<n;k++){
if(qw()>qd)return;
buf.clear();
for(int s=0;s<int(qV.size());s++){
const auto& p=qV[s];auto a=p.QA;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qh!=-1||Qd[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?zV[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zi c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qq+c<=qk?p.top.val+link[p.top.za][u]:-1e90;
double y=p.alt.qq+c<=qk?p.alt.val+link[p.alt.za][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Q4+bias[u]-hold,q.qT,u,q.qq+c};
uint64_t key=p.key^QP[u];
int h=key&(size-1);
while(qA[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qB){
nth_element(buf.begin(),buf.begin()+qB,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qB);
}
zR.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zR[j];
t=qV[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->za});e->qT=hist.size()-1;
}
}
qV.swap(zR);
}
for(auto e:{qV[0].top,qV[0].alt})if(e.val>-1e80){
qC qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QJ(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qY(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qk;
if(smallProblem())return true;
qC qu=cover();
qC qb(n,-1),zo;
for(int u=0;u<n;++u){
if(qu[u]<0) zo.push_back(u);
else qb[qu[u]]=u;
}
if(zo.size()==1)return qa.qi<=qk;
if(zo.size()==3&&weave(zo,qb))return true;
int z5=0;
for(int u=0;u<n;u++)z5+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z5>60*n){
int m=zo.size();
int qB=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qw()<1.6;z++){
braid(zo,qb,z?qB:qB/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qC zf[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qb[u]) zf[s].push_back(u);
Qq(zf[0],zf[1],min(zK*.65,qw()+.25),22);
}
if(zr)return false;
qC z9(n);
for(int k=0;k<n;++k) z9[topo[k]]=k;
for(int mode=0;mode<14&&qw()<zK*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qu;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?zV[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z9[p]<z9[old]:z9[p]>z9[old])) old=p;
}
}
bool unique=false;
qC qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z9[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qk&&unique)return true;
if(v.qi>qk){
qR(qY(qc,back,0));
qR(qY(qc,!back,0));
}
if(qa.qi<=qk&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zO(zx[x],zx[y])>0;});
qR(qY(ql,false,0));
qR(qY(ql,true,0));
return false;
}
bool Qn=false;
qC matching(double qm,double z1,double noise,double qd,const vector<qC>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qC& qb){
qC qc;
qc.reserve(n);
for(int u=qb[m-1];u!=m-1;u=qb[u]){
if(!q4) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qq=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qq(u,v)=1e10;continue;}
if(q4){
Link e=zq[pieces[u].back()][pieces[v].front()];
qq(u,v)=rho*e.zs-e.qp/qm;
continue;
}
double w=rho*zq[u][v].zs-zq[u][v].qp/qm;
if(u<n&&v<n){
if(q5[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z1*max(0LL,-zO(zx[u],zx[v]))*zn;
}
qq(u,v)=w+noise*z4()/n;
}
vector<int> zU(m,-1),qb(m,-1),qT(m);
vector<double> zk(m),qG(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zw=1e70)->bool{
fill(qG.begin(),qG.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zH=-1;
double QL=0;
while (u!=-1){
double ze=u==QI?0:QL-qq(u,qb[u])+zk[qb[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=ze+qq(u,j)-zk[j];
if(!forbidden[u*m+j]&&d<qG[j]){
qG[j]=d;
qT[j]=u;
}
if(v<0||qG[j]<qG[v]||(qG[j]==qG[v]&&zU[j]<0)) v=j;
}
if(v<0||qG[v]>1e60||qG[v]>zw+1e-12)return false;
QL=qG[v];
done[v]=1;
zH=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zk[j]+=qG[j]-QL;
while (zH>=0){
u=qT[zH];
zU[zH]=u;
swap(qb[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qw()>=qd)return{};
if(!augment(row))return{};
}
if(zr&&z1==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zq[qc[i-1]][qc[i]];
internal+=rho*e.zs-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Zc=[&](auto&& dfs,int Qw)->void{
if(qw()>=qd||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qq(i,qb[i]);
double Q5=log(qm)-1.+Q/qm-sum-z7.qi*zn;
if(Q5<=qa.zc()+1e-12)return;
vector<int> cycle;
bitset<qz> zW;
for(int i=0;i<m;++i) if(!zW[i]){
int size=0;
vector<int> Qz;
for(int u=i;!zW[u];u=qb[u]){
zW.set(u);
++size;
if(!locked[qb[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q5);
qR(expand(qb));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qb,oldOwner=zU;
auto oldPotential=zk;
int QO=0;
for(int u:cycle){
if(qw()>=qd||explored>40000){complete=false;break;}
int v=qb[u];
qb[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zw=qq(u,v)-zk[v]+Q5-qa.zc();
if(augment(u,zw)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qb=oldNext;
zU=oldOwner;
zk=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qb[cycle[k]]]=0;
};
Zc(Zc,0);
if(complete&&!q4&&leafBound<=qa.zc()+1e-11)
Qn=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z8(m,-1);
int zm=0;
for(int i=0;i<m;++i) if(z8[i]<0){
for(int j=i;z8[j]<0;j=qb[j]) z8[j]=zm;
++zm;
}
priority_queue<Join> Q7;
auto qS=[&](int u,int v){
if(z8[u]==z8[v])return;
int x=qb[u],y=qb[v];
Q7.push({qq(u,y)+qq(v,x)-qq(u,x)-qq(v,y),u,v,x,y});
};
if(zm>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qS(u,v);
while (zm>1){
if(qw()>=qd||Q7.empty())return{};
auto [loss,u,v,x,y]=Q7.top();
Q7.pop();
if(z8[u]==z8[v]||qb[u]!=x||qb[v]!=y)continue;
int old=z8[v];
for(int& id:z8) if(id==old) id=z8[u];
swap(qb[u],qb[v]);
--zm;
for(int i=0;i<m;++i){ qS(u,i);qS(v,i); }
}
return expand(qb);
}
void zL(double qd){
if(n<12)return;
vector<double> z9(n);
qC cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qw()<qd;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zl(min(n,120)));
int center=zl(n),pivot=ans[center];
auto zA=[&](int u,int v){return n*(zq[u][v].qp/qm-rho*zq[u][v].zs);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z4();
switch (iter%4){
case 0: z+=3.*zA(u,v);break;
case 1: z-=2.*max({zA(u,pivot),zA(pivot,u),zA(v,pivot),zA(pivot,v)});break;
case 2: z+=zA(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z9[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z9[a]<z9[b];});
bitset<qz> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qC> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qR(matching(qm,0.,0.,min(qd,qw()+.014),QQ));
}
}
struct Node{
zi zE,zZ;
int begin,end;
};
struct Edge{
int u,to;
zi qJ;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qk&&upperLog<=qa.zc()+1e-11;
}
void zh(vector<Node>& q1,vector<Edge>& qe,double qd,bool qN=false,bool full=false){
auto QN=[&](const qC& zB,zi=INF){
if(qN) qR(qC(zB.rbegin(),zB.rend()));
else qR(zB);
};
int end=q1.size()-1;
q1[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qH=q1[i];
int qR=qH.begin;
for(int j=qH.begin;j<qH.end;++j){
Edge x=qe[j];
if(q1[x.to].zZ==INF)continue;
x.qJ+=q1[x.to].zZ;
qH.zZ=min(qH.zZ,x.qJ);
qe[qR++]=x;
}
qH.end=qR;
for(int j=qH.begin;j<qH.end;++j) qe[j].qJ-=qH.zZ;
}
if(q1[0].zZ>=INF)return;
const zi Qk=qk-zj-q1[0].zZ;
qC qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q1[i].begin;
while (qe[e].qJ) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QN(qc,qk-Qk);
if(Qk<0)return;
vector<zi> QH(q1.size(),INF);
QH[0]=0;
int z6=0;
for(int i=0;i<end;++i){
auto& qH=q1[i];
int begin=qH.begin;
qH.begin=z6;
if(QH[i]<=Qk) for(int j=begin;j<qH.end;++j){
Edge x=qe[j];
zi qq=QH[i]+x.qJ;
if(qq>Qk)continue;
QH[x.to]=min(QH[x.to],qq);
qe[z6++]=x;
}
qH.end=z6;
}
qe.resize(z6);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zi lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zG=[&](int u,int v){
if(qN) swap(u,v);
return zq[u][v].qp/qm-rho*zq[u][v].zs;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qw()<qd;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qw()>=qd)return;
const auto& qH=q1[i];
for(int j=qH.begin;j<qH.end;++j){
Edge& x=qe[j];
const auto& dest=q1[x.to];
double qj=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qj=max(qj,qe[p].value+zG(x.u,qe[p].u));
x.value=qj-lambda*zn*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zi zQ=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qH=q1[i];
int Qm=qH.begin;
double qj=-1e80;
for(int p=qH.begin;p<qH.end;++p){
double d=qe[p].value+zG(prevJob,qe[p].u);
if(d>qj){qj=d;Qm=p;}
}
const auto& x=qe[Qm];
zQ+=x.qJ;
qp+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zi left=Qk;
qc.clear();
int za=n;
for(int i=0;i!=end;){
const Node& qH=q1[i];
int Qm=-1;
double qj=-1e80;
for(int p=qH.begin;p<qH.end;++p){
double d=qe[p].value+zG(za,qe[p].u);
if(d>qj&&qe[p].qJ<=left){
qj=d;
Qm=p;
}
}
auto& x=qe[Qm];
qc.push_back(x.u);
left-=x.qJ;
za=x.u;
i=x.to;
}
QN(qc,qk-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zn*(double(Qk)-qk-lambda*zQ+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qk&&(lambda==1||zQ==Qk) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Qk){
lo=lambda; lowGain=qp; lowCost=zQ;
} else{
hi=lambda; highGain=qp; highCost=zQ;
if(lambda==1||zQ==Qk)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qw()>=qd||Qk==0||qm<=1)return;
const double q2=log(qm)-1.+Q/qm-(qk-Qk)*zn;
double zH=qa.zc()-q2;
struct Label{ double zG; zi money; int qb; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qH,int qT,zi cash,double qL)->void{
if((++calls&2047)==0&&(qw()>=qd||calls>=350000)){
stop=true;
return;
}
if(qH==end){
if(qL>zH+1e-12){
QN(qc);
zH=qa.zc()-q2;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=q1[qH].begin;p<q1[qH].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zG(qT,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zn<=zH+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&Qa[j-1].first<value){
Qa[j]=Qa[j-1];
--j;
}
Qa[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=Qa[k].second;
const Edge& x=qe[p];
zi rest=cash-x.qJ;
double zI=qL+zG(qT,x.u)-x.qJ*zn;
bool dominated=false;
int *link=&first[p],zW=0;
while (*link>=0&&zW++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zG>=zI){dominated=true;break;}
if(z.money<=rest&&z.zG<=zI) *link=z.qb;
else link=&z.qb;
}
if(dominated)continue;
labels.push_back({zI,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zI);
qc.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QC(double qd){
using Set=bitset<qz>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qB=0;
for(int u=0;u<n;++u) qB+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qB);
}
if(peak>32&&n>20){
qC qu=cover();
if(count(qu.begin(),qu.end(),-1)>4)return;
}
struct Prefix{ Set z6; uint64_t key; };
uint64_t hashes[qz];
uint64_t zp=913187;
for(int u=0;u<n;++u){
zp^=zp<<13;zp^=zp>>7;zp^=zp<<17;
hashes[u]=zp;
}
vector<Prefix> qV(1),zR;
vector<Node> q1(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int ze=0;
for(int k=0;k<n;++k){
qC qM;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QW=q1.size();
for(const auto& p:qV){
if((ze&255)==0&&(qw()>qd||qe.size()>680000||q1.size()>240000))return;
q1[ze].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z6[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z6[u]||(q5[u]&~p.z6).any())continue;
if(++branches>30)return;
Set add=p.z6;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&zR[table[h]].z6!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zR.size()>=25000)return;
qA[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
q1.push_back({q1[ze].zE+zx[u].zE,INF,0,0});
}
qe.push_back({u,QW+table[h],q1[ze].zE*zx[u].z1,0});
}
q1[ze].end=int(qe.size());
++ze;
}
if(zR.empty())return;
qV.swap(zR);
}
if(qw()<qd&&qV.size()==1) zh(q1,qe,qd,false,true);
}
struct zP{
int Q3,Q9,QM,end;
};
struct zN{
qC qI;
int zD[qz];
zv zg[qz];
Sol value;
double qy=0;
zi Qk;
explicit zN(qC zB):qI(move(zB)),value(eval(qI)),Qk(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zD[u]=k;
zg[k+1]=zg[k]+zx[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Zb(zP m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:zV[u]) if(zD[v]>=b&&zD[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zD[v]>=b&&zD[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qI[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qI[k]])return false;
}
return true;
}
double test(zP m,double qn,Sol& q0,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qn;
zi Qg=0;
if(!zr){
zv left=zg[b]-zg[a],middle=zg[c]-zg[b],right=zg[d]-zg[c];
Qg=zO(left,middle+right)+zO(middle,right);
}
zi qi=value.qi+Qg;
if(qi>Qk)return qn;
int QA=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zz=zq[QA][u]+zq[y][tail]-zq[QA][x]-zq[v][tail];
if(b==c) zz=zz+zq[v][x]-zq[y][u];
else{
int f=qI[b],l=qI[c-1];
zz=zz+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qg*zn+rho*zz.zs;
if(qi>qk||value.qi>qk)
charge+=qy*zn*(max(0LL,qi-qk)-max(0LL,value.qi-qk));
int ze=Q+value.qe.qp;
double gainChange=0;
if(zz.qp){
if(ze>0&&ze+zz.qp>0){
double r=double(zz.qp)/ze;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zz.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QK&&!Zb(m)))return qn;
q0={qi,value.qe+zz};
return deltaScore;
}
void apply(zP m,Sol q0){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q0;
if(value.beats(qa)||value.qi<z7.qi) qR(qI);
}
void z0(double qd,int sweeps){
Qk=max(qk,value.qi);
qy=value.qi>qk?1e9:0;
qC anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qw()<qd;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zl(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qw()>=qd)return;
double qn=1e-13;
Sol q0;
zP qj{};
auto consider=[&](zP m){
Sol zI;
double d=test(m,qn,zI);
if(d>qn){
qn=d;
qj=m;
q0=zI;
}
};
int lo=Lo[qI[i]],hi=Hi[qI[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qI[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qI[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qI[j]]<=i) consider({i,end,j,j+len});
}
if(qj.end){
apply(qj,q0);
Qk=max(qk,value.qi);
}
}
}
}
};
vector<int> outE[qz],inE[qz];
void QT(){
int z5=0;for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
pr=z5>=70*n&&n>50&&qw()<1.14;
if(pr&&!zr&&qk>=z7.qi&&qk-z7.qi<=qk/82)
QU=clamp(.047*qk/(qk-z7.qi+.001*qk),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qk)qm=max(qm*.8,double(Q+qa.qe.qp));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zO(zx[i],zx[j])>0;});
int loc[qz];
zv cum[qz];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zx[s[i]];}
static float ql[qz][qz];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zs-zq[i][j].qp/qm;
if(!zr){
zv p=zx[i]+zx[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zO(zx[s[k]],p)>0) l=k+1;
else h=k;
}
zi d=zO(zx[s[a]],cum[l]-cum[a+1])+zO(cum[b]-cum[l],zx[s[b]]);
if(loc[i]>loc[j])d+=zO(zx[j],zx[i]);
z+=d*zn*.95*QU;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any()?0.:-double(ql[i][j]);},zr?.34:.64,15,qw()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qv[0][i]+qv[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zP propose(const zN& qc){
int i=zl(n),j=0;
unsigned kind=zl(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z9=min(zl(wanted.size()),zl(wanted.size()));
j=qc.zD[wanted[z9]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zl(kind>=6?min(33,n):7);
if(zl(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zl(n);
else{
int qF=min(n,kind<11?13:49);
j=i+zl(2*qF+1)-qF;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z5=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zl(min(z5/2,8));
int right=zl(2)?left:1+zl(min(z5-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zl(min(z5-1,12));
int k=zl(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QY(zN& r,double temp){
int i=zl(n);
int len=1;
if(zl(3)) len+=zl(min(n-i,zl(3)?4:14));
int e=i+len;
const qC& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zD[p]<i) lo=max(lo,r.zD[p]+1);
for(int s:zV[u]) if(r.zD[s]>=e) hi=min(hi,r.zD[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zA=[&](int a,int b){
return zq[a][b].qp*slope-zq[a][b].zs*rho;
};
auto insert=[&](int a,int b){
return zA(a,x)+zA(y,b)-zA(a,b);
};
zv load=r.zg[e]-r.zg[i];
double zb[qz];
zi spare=r.Qk-r.value.qi;
zb[i]=insert(r.at(i-1),r.at(e));
double qj=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zi qq=zO(r.zg[i]-r.zg[j],load);
zb[j]=qq<=spare?insert(r.at(j-1),u)-qq*zn:-1e80;
qj=max(qj,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zi qq=zO(load,r.zg[j+len]-r.zg[e]);
zb[j]=qq<=spare?insert(u,r.at(j+len))-qq*zn:-1e80;
qj=max(qj,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qj) sum+=exp((zb[j]-qj)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z4()*sum)-zb;
if(j==i||j>hi)return;
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol q0;
if(r.test(m,-1e50,q0,true)>-1e50) r.apply(m,q0);
}
void zF(qC a,qC b,bool qg,double qd){
if(a==b||qw()>=qd)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qz],ib[qz];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qV(1,{0,0}),qb;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(12*n);
qe.reserve(20*n);
q1.push_back({0,INF,0,0});
int index[qz]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qw()>=qd)return;
int q2=q1.size();
qb.clear();
for(auto Za:qV){
int x=Za.x,y=Za.y;
q1[at].begin=int(qe.size());
auto extend=[&](int u){
int zD=qg?n-1-k:k;
if(zD<Lo[u]||zD>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zv q6=zx[u];
if(qg) swap(q6.zE,q6.z1);
if(index[i]<q2){
index[i]=int(q1.size());
q1.push_back({q1[at].zE+q6.zE,INF,0,0});
qb.push_back({i,j});
}
qe.push_back({u,index[i],q1[at].zE*q6.z1,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q1[at++].end=int(qe.size());
}
if(qb.empty())return;
qV.swap(qb);
}
zh(q1,qe,qd,qg);
}
void bridge(zN& r,double temp){
int k=zl(n),u=r.qI[k];
bool qg=zl(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zl(adj.size()),zl(adj.size()))],j=r.zD[v];
if(qg) swap(k,j);
if(j==k+1)return;
zP qj{};
Sol pick;
double zK=temp*log(z4());
auto qS=[&](zP m){
Sol val;
double d=r.test(m,zK,val);
if(d>zK){zK=d;qj=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qI[i]]-i);
if(Lo[r.qI[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qI[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qI[i]])continue;
qS({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qS({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qS({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qS({j,k+1-h,k+1-h,k+1});
}
}
if(qj.end) r.apply(qj,pick);
}
void Ze(zN& qX,double qd,int qo){
double begin=qw();
if(qd<=begin)return;
bool qZ=!zr&&z7.qi>=qk-qk/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zr&&qh) heat*=.48;
if(!zr&&qh&&!qo) heat=.094/n;
if(!qZ&&!zr&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qX.qI;
qX.Qk=qZ&&qo%3!=0?qk+qk/500:qk;
for(;;){
double t=(qw()-begin)/(qd-begin);
if(t>=1.)break;
double temp=heat*exp((qZ||zr?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qZ){
qC qa=ans;
zF(qa,qX.qI,qo&1,min(qd,qw()+.006));
zF(checkpoint,qX.qI,!(qo&1),min(qd,qw()+.006));
checkpoint=qX.qI;
nextJoin+=.16;
}
qX.qy=5+200*t*t*t;
if(t>.83&&qX.value.qi>qk) qX=zN(ans);
if(t>.83) qX.Qk=qk;
if(!qZ&&!zr){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QY(qX,temp*.92);
}
for(int q6=0,zC=qZ||zr?1024:448;q6<zC;++q6){
zP move=propose(qX);
if(!move.end)continue;
Sol q0;
double zw=temp*log(z4());
if(qX.test(move,zw,q0)>zw) qX.apply(move,q0);
}
}
}
qC Qp(qC ref,int qF,int qB,bool qN,double z1,
double bias,double qd,bool zT=false){
using zM=uint64_t;
if(qw()>=qd||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qz],rel[qz],Qd[qz];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qF,qN?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qF,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zq[v][u]:zq[u][v];
return n*(e.qp/qm-rho*e.zs);
};
double row[qz]={},col[qz]={};
for(int q6=0;q6<4&&bias>0;++q6){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qF-1);
int right=a==n?n:min(n,loc[a]+2*qF+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q6&1)?b:a,v=(q6&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qN?q5[v][u]:q5[u][v]))continue;
double z=worth(u,v)-((q6&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q6&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zh{int u,zd;};
struct End{double qL;int u,zd;};
struct Group{zM qt;End qj,qr;};
vector<Zh> history;
history.reserve(2*qB*n);
vector<Group> qE,qb;
const End empty{-1e80,n,-1};
qE.push_back({(zM(1)<<qF)-1,{0,n,-1},empty});
int size=1;
while (size<qB*(4*qF+8)) size*=2;
vector<int> Q2(size,-1),qA(size,-1);
vector<zM> keys(size);
qb.reserve(qB*(qF+2));
vector<Node> q1;
vector<Edge> qe;
struct Proposal{int from,u,qO;};
vector<Proposal> list;
vector<int> zX;
int Qe=0;
if(zT){
q1.reserve(n*qB+1);
q1.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qB*4));
list.reserve(qB*(qF+2));
zX.resize(qB*(qF+2)+1);
}
const double Q4=(qN?-1.:1.)*n*z1*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qw()>=qd)return{};
int left=k-qF,right=min(n-1,k+qF);
zM need[64]={},qP[64]={},released=0;
zM full=(zM(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zM(1)<<p;
qP[max(0,Qd[u]-k)]|=zM(1)<<p;
for(int a:(qN?zV[u]:pre[u]))
if(loc[a]>=left) need[p]|=zM(1)<<(loc[a]-left);
}
for(int d=1;d<=qF;++d) qP[d]|=qP[d-1];
qb.clear();
list.clear();
for(const Group& g:qE){
zM z3=full&~g.qt;
zM qx=z3&released;
if(!(g.qt&1)) qx&=1;
for(int d=0;d<qF&&qx;++d){
zM Ql=z3&qP[d];
if(__builtin_popcountll(Ql)>=d+1){qx&=Ql;break;}
}
if(!qx)continue;
const double* a=&q4[g.qj.u*(n+1)];
const double* b=&q4[g.qr.u*(n+1)];
zv crossed;
while (qx){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zM bit=zM(1)<<p;
z3^=bit;
if(qx&bit){
qx^=bit;
if(!(need[p]&~g.qt)){
double s=g.qj.qL+a[u],t=g.qr.qL+b[u];
double value=max(s,t)-Q4*zO(crossed,zx[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qj.zd:g.qr.zd};
zM qO=(g.qt|bit)>>1;
int h=int((qO*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qb[Q2[h]].qt!=qO) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=qO;
Q2[h]=int(qb.size());
qb.push_back({qO,end,empty});
} else{
auto& e=qb[Q2[h]];
if(end.qL>e.qj.qL){e.qr=e.qj;e.qj=end;}
else if(end.qL>e.qr.qL) e.qr=end;
}
if(zT) list.push_back({Qe+int(&g-qE.data()),u,Q2[h]});
}
}
crossed=crossed+zx[u];
}
}
if(qb.empty())return{};
if(int(qb.size())>qB){
nth_element(qb.begin(),qb.begin()+qB,qb.end(),
[](const Group& a,const Group& b){return a.qj.qL>b.qj.qL;});
if(zT){
zM Qf=(zM(1)<<qF)-1;
for(int i=qB;i<int(qb.size());++i) if(qb[i].qt==Qf){
swap(qb[i],qb[qB-1]);
break;
}
}
qb.resize(qB);
}
if(zT){
int q2=q1.size();
q1.resize(q2+qb.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qb.size());++i){
zM key=qb[i].qt;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zX[Q2[h]]=q2+i;
}
int it=0;
for(int j=Qe;j<q2;++j){
Node& qH=q1[j];
qH.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.qO];
if(to<0)continue;
int u=x.u;
zv q6=zx[u];
if(qN) swap(q6.zE,q6.z1);
q1[to].zE=qH.zE+q6.zE;
qe.push_back({u,to,qH.zE*q6.z1,0});
}
qH.end=qe.size();
}
Qe=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qb){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.qj);
if(g.qr.qL>-1e75) save(g.qr);
}
qE.swap(qb);
}
qC qc;
for(int i=qE[0].qj.zd;i>=0;i=history[i].zd) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qR(qc);
if(zT&&qw()<qd) zh(q1,qe,qd,qN);
return qc;
}
void bandSearch(qC ze,int w,double qd){
if(qw()>=qd||ze.empty())return;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(65536);
qe.reserve(230000);
q1.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qb;
vector<int> lookup(1<<(2*w),-1);
int where[qz],qK[qz];
for(int k=0;k<n;++k) where[ze[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qw()>=qd)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=ze[j];
int qt=0;
for(int p:pre[u]) if(where[p]>=left) qt|=1<<(where[p]-left);
qK[j-left]=qt;
}
int nextLayer=q1.size();
qb.clear();
unsigned qx=0;
for(int i=max(0,left);i<=right;++i){
int u=ze[i];
if(Lo[u]<=k&&k<=Hi[u]) qx|=1u<<(i-left);
}
for(int qt:masks){
int id=startLayer++;
q1[id].begin=qe.size();
zi zE=q1[id].zE;
unsigned q3=(qt&1)?qx&~qt:qx&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qK[j]&~qt)continue;
int u=ze[left+j],qO=(qt|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(qO)>>w)>(w==7?2:1))continue;
if(lookup[qO]<nextLayer){
lookup[qO]=q1.size();
q1.push_back({zE+zx[u].zE,INF,0,0});
qb.push_back(qO);
}
qe.push_back({u,lookup[qO],zE*zx[u].z1,0});
}
q1[id].end=qe.size();
}
masks.swap(qb);
if(qe.size()>800000||masks.empty())return;
}
zh(q1,qe,qd);
}
void remix(const qC& qc,double qd,int Qu){
qC zf[2];
int run=1+zl(6),QV=0;
for(int u:qc){
if(!zl(run)) QV^=1;
zf[QV].push_back(u);
}
Qq(zf[0],zf[1],qd,Qu);
}
void rescue(double qd){
for(int k=0;k<90&&qw()<qd&&qa.qi>qk;++k){
bool back=k%2,unique;
auto& q1=back?pre:zV;
for(int u:topo){
auto& qe=q1[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zl(i+1)]);
}
qC qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qk) qR(qY(qc,back,0));
}
for(int it=0;qa.qi>qk&&qw()<qd;++it){
if(!q8.empty()){
zN work(q8);
work.z0(min(qd,qw()+.08),12);
if(qa.qi>qk) bandSearch(q8,4,qd);
if(qa.qi>qk&&qw()<qd)
Qp(q8,14+it%3*5,160,it%2,1e11,0.,min(qd,qw()+.25),true);
if(qa.qi<=qk)return;
for(int t=0;t<4&&qw()<qd;++t) remix(q8,qd,0);
}
if(qa.qi<=qk)return;
qC qu(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?zV[u]:pre[u];
if(!q3.empty()) qu[u]=q3[zl(q3.size())];
}
qC qc=contract(qu,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qC q0=qY(qc,dir,0);
qR(q0);
if(qa.qi<=qk)return;
if(!q0.empty()&&qw()<qd){
zN repair(q0);
repair.z0(min(qd,qw()+.04),8);
}
}
}
}
qC bundles(const qC& Qf,double jitter,bool inverse){
struct Block{
qC qc;
int rel,Qd;
double center;
bitset<qz> in,qT,qb;
};
vector<Block> q9(n);
int zU[qz],Qr[qz];
for(int k=0;k<n;++k){
int u=Qf[k];
zU[u]=u;
Qr[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qT=q5[u]; b.qb=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zq[u][v].qp/max(1.,Q+88000.*(n-1))-zq[u][v].zs*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qL=Qs(u,v);
double row=out[0]==v&&out.size()>1?Qs(u,out[1]):Qs(u,out[0]);
double col=in[0]==u&&in.size()>1?Qs(in[1],v):Qs(in[0],v);
double zz=qL-.5*(row+col);
double zJ=zz+.27*qL+jitter*(z4()-.5);
zJ-=.12*abs(Qr[u]-Qr[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto zV=(x.qb|y.qb)&~all;
if((pre&zV).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(zV.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qT=pre;x.qb=zV;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qC hint;
for(auto [t,a]:sorted){
auto& qc=q9[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qY(hint,inverse,0);
}
void chunkSearch(const qC& zp,int w,int goal,bool qD,double qP){
if(n<40||qw()>=qP)return;
qC ref=zp;
if(qD)reverse(ref.begin(),ref.end());
double Q4=1./max(1,Q+qa.qe.qp);
auto zA=[&](int x,int y){Link s=qD?zq[y][x]:zq[x][y];return s.qp*Q4-rho*s.zs;};
vector<pair<double,int>> tips;
for(int i=1;i<n;i++){
int u=ref[i-1],v=ref[i];
double qq=n*zA(u,v);
if(pr){
if(qD)swap(u,v);
qq-=.7*n*(qv[0][u]+qv[1][v]);
}
tips.emplace_back(qq+.128*z4(),i);
}
goal=min(n,goal);
partial_sort(tips.begin(),tips.begin()+goal-1,tips.end());
qC cuts{0};
for(int i=0;i<goal-1;i++)cuts.push_back(tips[i].second);
cuts.push_back(n);
sort(cuts.begin(),cuts.end());
struct Block{int u,v,len,lo,hi;zv x;unsigned need;};
Block tile[qz]={};
int id[qz];
for(int i=0;i<goal;i++){
auto& t=tile[i];t.lo=0;t.hi=n;
t.u=ref[cuts[i]];t.v=ref[cuts[i+1]-1];t.len=cuts[i+1]-cuts[i];
for(int l=cuts[i];l<cuts[i+1];l++){
int u=ref[l];id[u]=i;
t.lo=max(t.lo,(qD?n-1-Hi[u]:Lo[u])-(l-cuts[i]));
t.hi=min(t.hi,(qD?n-1-Lo[u]:Hi[u])-(l-cuts[i]));
t.x=t.x+zx[u];
}
}
for(int u=0;u<n;u++)for(int v:(qD?zV[u]:pre[u])){
int d=id[u]-id[v];
if(d>0&&d<=2*w)tile[id[u]].need|=1u<<(2*w-d);
}
struct Rec{int qT,block;};
struct Last{int ptr,u;double val;};
struct G{unsigned qt;int cnt;Last qj[14];};
vector<Rec> QS;
vector<G> cur(1),qb;
cur[0].qt=(1<<w)-1;cur[0].cnt=1;cur[0].qj[0]={-1,n,0};
int address[4096];
const int slots=1<<(2*w);
for(int k=0;k<goal;k++){
if(qw()>=qP)return;
fill_n(address,slots,-1);
qb.clear();
int left=k-w,right=min(k+w,goal-1);
for(auto& Qx:cur){
int zD=cuts[max(left,0)];
for(unsigned zW=Qx.qt;zW;zW&=zW-1){
int q=left+__builtin_ctz(zW);
if(q>=0)zD+=tile[q].len;
}
zv qr;
for(unsigned z=((1u<<(right-left+1))-1)&~Qx.qt;z;z&=z-1){
int p=__builtin_ctz(z),j=left+p;
auto& b=tile[j];
if(b.lo<=zD&&zD<=b.hi&&!((b.need>>(2*w-p))&~Qx.qt)){
int back=-1;double val=-1e50;
for(int i=0;i<Qx.cnt;i++){
auto e=Qx.qj[i];
double a=e.val+zA(e.u,b.u);
if(a>val){val=a;back=e.ptr;}
}
unsigned qO=(Qx.qt|1u<<p)>>1;
if(address[qO]<0){
address[qO]=qb.size();qb.emplace_back();qb.back().qt=qO;qb.back().cnt=0;
}
auto& dst=qb[address[qO]];
dst.qj[dst.cnt++]={int(QS.size()),b.v,val-(qD?-1.:1.)*zn*zO(qr,b.x)};
QS.push_back({back,j});
}
if(!p)break;
qr=qr+b.x;
}
}
if(qb.empty())return;
cur.swap(qb);
}
for(auto& g:cur)for(int i=0;i<g.cnt;i++){
qC qc;
for(int at=g.qj[i].ptr;at>=0;at=QS[at].qT){
int j=QS[at].block;
for(int t=cuts[j+1]-1;t>=cuts[j];--t)qc.push_back(ref[t]);
}
if(!qD)reverse(qc.begin(),qc.end());
qR(qc);
}
}
void Zi(double stop,double heat){
if(n<6||qw()>=stop)return;
double begin=qw();
int tries=0;
static int ban[qz][qz];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qz]={},in[qz]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qp*denom-z.zs*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qv[0][i];
in[i]=.095*in[i]+1.81*qv[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z5=0; for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
bool narrow=z5<n*100;
double qm=heat/n;
int zW[qz]={},Zg=0;
qC qE=ans;
double qT=qa.zc();
static float qq[qz][qz];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qq[i][j]=w(i,j);
static float qs[qz][qz];
vector<pair<int,int>> touched;
auto zC=[&](const qC& a){
double p=0;for(int j=1;j<n;j++)p+=qs[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qs[u][v]=0;qq[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qE[k-1],v=qE[k];
if(!qs[u][v])touched.push_back({u,v});
qs[u][v]+=.064/n;qq[u][v]=w(u,v)-qs[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zY=0,q7=6;
zN QF(ans);
double QD=0;
while(qw()<stop){
double rent=0;
if(QU>1){
qT=QF.value.zc()-QD;
rent=(QU-1)*zn*clamp(6.2*(stop-qw())/(stop-begin)-.54,0.,1.);
}
zN r=QF;
double z2=QD,Qb=0;
qC branch;
double zS=-1e90;
double zy=qa.zc();
++tries;++qA;
int op=0;
double ticket=z4()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zl(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zl(2);
double zu=qm*(.3+z4())*(1.25-.82*(qw()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zl(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zD[list[zl(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zl(n+1-l);
if(zl(2))cut+=l;
}
for(int z=op==1?2+zl(14):0;z>0;--z){
int k=1+zl(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qk+qk/800;
r.qy=3;
if(QU>1||(!narrow&&zl(8))){
struct Zd{
zN r;
int Ql;
double qy;
};
struct Pick{
zP m;Sol v;
int qb,who,u,vv;
double qL,tax;
};
vector<Zd> qV,QE;
qV.reserve(10);QE.reserve(10);
qV.push_back({QF,cut,QD});
double QZ=.81+.14*z4();
int Qj=4+zl(4);
static int Qc[qz][qz];
for(int z=0;z<min(Qw,17)&&qw()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qV.size());j++){
auto& qH=qV[j];auto& p=qH.r;
int k=qH.Ql;
Qc[p.at(k-1)][p.at(k)]=qA;
double ze=p.value.zc()-qH.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qA)return;
zi Qg=mode==0?0:zO(p.zg[b]-p.zg[a],p.zg[d]-p.zg[b]);
if(mode&&p.value.qi+Qg>qk)return;
double q=ze+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t]-Qg*zn;
double val=q+QZ*loss(u,v)-rent*(p.value.qi+Qg-QF.value.qi);
if(val+.3*zu<=qn)return;
val+=.3*zu*z4();
if(val<=qn)return;
int zD=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zD=r;break;}
if(zD<num&&val<=top[zD].qL)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Zb(mv))return;
tsol={p.value.qi+Qg,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qH.qy+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t];
if(zD==num)num=min(num+1,Qj);
while(zD&&top[zD-1].qL<val){top[zD]=top[zD-1];zD--;}
top[zD]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qL;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qz> F,G;
F.set(k);G.set(k);
auto add=[&](int i,bool left){
if(i<0||i>n)return;
if(left&&!F[i])a[A++]=i,F.set(i);
if(!left&&!G[i])b[B++]=i,G.set(i);
};
int h=z?4:7;
for(int s=-h;s<=h;s++)add(k+s,true),add(k+s,false);
int l=A,r=B;
if(k)for(int v:outE[p.qI[k-1]]){
add(p.zD[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
add(1+p.zD[v],false);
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
for(int u:outE[p.qI[k-1]]){
int i=p.zD[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
int i=p.zD[u]+1;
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
if(zr)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qV[p.who].r,p.qb,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qL=p.v.zc()-p.tax-rent*(p.v.qi-QF.value.qi);
if(qL>max(zS,qT-.16/n)){zS=qL;branch=row.qI;Qb=p.tax;}
}
if(qa.zc()>zy+1e-12)break;
qV.swap(QE);
}
}else
for(int t=0;t<Qw&&qw()<stop;t++){
zP qj{};
Sol q0;
double high=-1e9,zw=-(t?.62:.48)/n;
int qb=-1;
double zd=-1e9,qr=-1e9,third=-1e9;
Sol ins;int send=0;zP QX{};
double bias=.019/n;
auto qS=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zz=qq[l][u]+qq[y][q]-qq[l][x]-qq[z][q];
if(b==c)zz+=qq[z][x]-qq[y][u];
else zz+=qq[z][r.qI[b]]+qq[r.qI[c-1]][x]-qq[y][r.qI[b]]-qq[r.qI[c-1]][u];
zv X=r.zg[b]-r.zg[a],Y=r.zg[c]-r.zg[b],Z=r.zg[d]-r.zg[c];
zi dc=zO(X,Y+Z)+zO(Y,Z);
zi qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qp=zz-zn*(dc+3*(max(0LL,qi-qk)-max(0LL,r.value.qi-qk)));
if(qp<=zw)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qA)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qI[b]]==qA||ban[r.qI[c-1]][x]==qA)return;
check(z,r.qI[b],a+d-c);check(r.qI[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zu*z4();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zd){
third=qr;qr=zd;zd=ql;QX=m;ins=v;send=carry;
}else if(ql>qr){third=qr;qr=ql;}
else third=ql;
};
const int H=close?2:zl(3)?4:9;
auto scan=[&](int i){
if(i==cut||zW[i]==Zg)return;
zW[i]=Zg;zd=qr=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qS({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qS({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qS({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
qS({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qS({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qS({a,a+2,b,b+2});
if(!close){qS({a,a+1,b,b+2});qS({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qS({a,a+1,b,b+i});
qS({a,a+2,b,b+i});
if(b-a>i){qS({a,a+i,b,b+1});qS({a,a+i,b,b+i});}
}
}
}
}
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qr+(close?0:zd-third)));
if(merit>high){
high=merit;qj=QX;q0=ins;qb=send;
zw=max(zw,high-bias-floorGap*credit-zu);
}
}
};
++Zg;
int rad=narrow?17:close?7:zl(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zD[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zD[v]+1);if(!--cnt)break;}}
if(!qj.end)break;
for(int k:{qj.Q3,qj.Q9,qj.QM,qj.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qj;
auto qy=[&](int k){return qs[r.at(k-1)][r.at(k)];};
z2-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(qj,q0);
z2+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.zc()>zy+1e-12){break;}
if(t>=1&&r.value.qi<=qk&&r.value.zc()-z2>zS&&r.value.zc()-z2>qT-.175/n){
zS=r.value.zc()-z2;Qb=z2;branch=r.qI;
}
if(r.value.zc()<zy-1./n)break;
cut=qb;
}
if(!qh&&tries%87==0)zF(ans,r.qI,zl(2),stop);
if(tries>=100&&tries%269==123&&n>=60&&QU<=1&&qw()+.025<stop){
int goal=min(n,35+zl(130));
int w=(goal<101&&zl(3)==0)?6:5;
chunkSearch(zl(3)?ans:qE,w,goal,zl(2),min(stop,qw()+.036));
}
bool win=qa.zc()>zy+1e-12;
if(win){zY=0;q7=max(6,q7-2);}
else if(++zY%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qT?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qE=ans;QF=zN(ans);QD=zC(ans);qT=qa.zc()-QD;
}else if(zS+Qb>zy-.86/n&&zS>qT+drift*log(z4())){
qE=move(branch);qT=zS;QD=Qb;QF=zN(qE);
}
if(zY&&zY%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qj=-1e9;
for(int x=0;x<25;x++){
int j=1+zl(n-1),u=qE[j-1],v=qE[j];
double s=(.04/n+loss(u,v))/(1+30*n*qs[u][v]);
if(s>qj){qj=s;k=j;}
}
bump(k);
}
QD=zC(qE);qT=QF.value.zc()-QD;
}
}
reset();
}
void search(){
if(QJ()){Qn=true;return;}
const double hard=zK-.015;
double qf=min(hard,max(qw()+.75,zK*.35));
if(!qh) QC(min(hard*.2,qw()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zr))qf=min(qf,qw()+.61);
if(qa.qi>qk) rescue(hard);
if(qa.qi>qk||qw()>=qf)return;
QT();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zr){
for(int t=0;t<3&&!Qn&&qw()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qf*.30,qw()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qn)return;
zN Zf(ans);
Zf.z0(min(qf,qw()+.14),16);
if(zr&&qh) zL(min(qf,qw()+.65));
int z5=0;
for(int u=0;u<n;++u) z5+=Hi[u]-Lo[u];
bool zS=!qh&&z5<75*n;
qC Qi=q8;
if(!qh&&z7.qi<qk-qk/200){
for(int q6=0;q6<4&&qw()<qf*.13;++q6){
qC qc=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qc).qi>qk)continue;
zN zp(qc);
qR(qc);
zp.z0(min(qf,qw()+.023),5);
zF(ans,zp.qI,q6%2,min(qf,qw()+.012));
}
}
double Q0=qa.zc();
int zY=0;
for(int qo=0;qw()<qf;++qo){
if(qa.zc()>Q0+1e-8){Q0=qa.zc();zY=0;}
else ++zY;
if(zY>=5&&qw()>.94&&(n<=68||z5<=9*n))break;
bool qZ=!zr&&z7.qi>=qk-qk/200;
if(zS&&!qZ&&qw()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qC zp=Qp(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qw()+.50),true);
if(eval(zp).qi<=qk){
zN tune(zp);
tune.z0(min(qf,qw()+.03),5);
}
}
if(!qh&&qw()<qf){
int w=qZ?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qw()+(qZ?.25:.12)));
}
if(qZ&&!qh&&qw()<qf){
int qF=qo%3==0?14:qo%3==1?21:10;
int qB=min(520,106000/n);
Qp(qo%3==0?q8:ans,qF,qB,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qw()+.49),true);
}
if(qo&&!qh){
double qd=min(qf,qw()+.035);
for(int k=0;k<3&&qw()<qd;++k) remix(ans,qd,qZ?10:2);
}
if(zr&&qh&&qo) zL(min(qf,qw()+.15));
qC old=ans;
qC qc=ans;
if(qo%4==2&&(qZ||qh||qo>4)){
qC qr=(!qZ&&!qh)?
bundles(q8,.1,zl(2)):qY(q8,zl(2),.6+z4()*2.);
Sol v=eval(qr);
if(v.qi<=qk){
qR(qr);
qc=move(qr);
} else if(qZ) qc=q8;
}
if(qo&&qh&&qo%3==1){
qC qr=matching(max(1,Q+qa.qe.qp),zr?0.:5.,.02*z4(),min(qf,qw()+.12));
if(eval(qr).qi<=qk){
qR(qr);
qc=move(qr);
}
}
zN work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zr&&!qZ) slice*=.62;
if(qZ) slice*=.83;
if(qZ&&!qh) slice*=.45;
if(zS&&!qZ) slice*=.68;
double reserve=qh?0.:.10;
Ze(work,min(qf-reserve,qw()+slice),qo);
if(!qh&&qw()<qf){
double qd=min(qf,qw()+.050);
zF(ans,work.qI,qo&1,qd);
zF(ans,Qi,!(qo&1),qd);
zF(ans,old,qo&1,qd);
Qi=work.qI;
}
if(qw()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zN polish(ans);
polish.z0(min(qf,qw()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qi<=qk)Zi(zK-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
