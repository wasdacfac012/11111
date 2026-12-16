#include <bits/stdc++.h>
using namespace std;
namespace routing{
using ze = long long;
using qD = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qv = 501;
constexpr ze INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zc = 4.30;
double qw(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zu(int count){ return (uint64_t(rng())*count)>>32; }
double z3(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t qN=0,size=0;
int qc(){
if(qN==size){
size=fread(buffer,1,sizeof buffer,stdin);
qN=0;
if(!size)return -1;
}
return buffer[qN++];
}
ze qW(bool QN=false){
int c=qc();
while (c>=0&&c<=' ') c=qc();
ze value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qc();
}
if(!QN)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qc(); c>='0'&&c<='9'; c=qc(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zs;
struct Link{
int qp=0,zq=0;
Link operator+(Link b) const{ return{qp+b.qp,zq+b.zq}; }
Link operator-(Link b) const{ return{qp-b.qp,zq-b.zq}; }
};
struct zC{
ze zr=0,zQ=0;
zC operator+(zC b) const{ return{zr+b.zr,zQ+b.zQ}; }
zC operator-(zC b) const{ return{zr-b.zr,zQ-b.zQ}; }
};
ze zR(zC a,zC b){ return b.zr*a.zQ-a.zr*b.zQ; }
int n,Q,Lo[qv],Hi[qv];
ze qk,zi;
double zp;
zC zt[qv];
Link zk[qv][qv];
qD pre[qv],z2[qv],topo;
bitset<qv> q4[qv],succs[qv];
bool qi=true,zo=true;
struct Sol{
ze qj=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qp))) - qj*zp - qe.zq*rho;
}
bool beats(const Sol& qx) const{
if(qj==INF)return false;
if(qj>qk||qx.qj>qk)return qj<qx.qj;
return za()>qx.za()+1e-13;
}
};
Sol qa,z5;
qD ans,q7;
bool readProblem(){
n=zs.qW();
if(n<1||n>=qv)return false;
ze Q4=zs.qW();
qk=zs.qW();
zp=1./qk;
for(int i=0;i<n;++i){
Q+=zs.qW(true);
zt[i]={zs.qW(),zs.qW()};
zi+=Q4*zt[i].zQ+zs.qW()*zt[i].zr;
if(zR(zt[i],zt[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zk[i][j].qp=zs.qW(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zk[i][j].zq=zs.qW(true);
int m=zs.qW();
qi=(m==0);
while (m--){
int u=zs.qW()-1,v=zs.qW()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zs.qW()-1;
Hi[u]=zs.qW()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q4[u].count()));
for(int v:z2[u]){
q4[v]|=q4[u];
q4[v].set(u);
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
Sol eval(const qD& qd){
if(int(qd.size())!=n)return{};
Sol value{zi,{}};
ze context=0;
bitset<qv> Qh;
int qV=n;
for(int k=0;k<n;++k){
int u=qd[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qj+=context*zt[u].zQ;
context+=zt[u].zr;
value.qe=value.qe+zk[qV][u];
qV=u;
}
return value;
}
void qS(const qD& qd){
Sol v=eval(qd);
if(v.qj<z5.qj){
z5=v;
q7=qd;
}
if(v.beats(qa)){
qa=v;
ans=qd;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qs(n),qy(n),q6(all+1);
vector<ze> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qs[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qy[i]|=1<<u;
}
for(int qt=1;qt<=all;++qt)
q6[qt]=q6[qt&(qt-1)]+zt[__builtin_ctz(qt)].zr;
tail[all]=0;
for(int qt=all-1;qt>=0;--qt){
for(int s=qy[__builtin_popcount(qt)]&~qt;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qs[u]&~qt))
tail[qt]=min(tail[qt],tail[qt|(1<<u)]+q6[qt]*zt[u].zQ);
}
}
qD zA;
int qt=0;
for(int k=0;k<n;++k){
for(int s=qy[k]&~qt;s;s&=s-1){
int u=__builtin_ctz(s),qc=qt|(1<<u);
if(!(qs[u]&~qt)&&tail[qt]==tail[qc]+q6[qt]*zt[u].zQ){
zA.push_back(u);
qt=qc;
break;
}
}
}
qS(zA);
if(n>11)return false;
zA.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qU)->void{
if((++calls&4095)==0&&qw()>zc*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qS(zA);
return;
}
for(int s=qy[zA.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qc=z4|(1<<u);
ze qj=cur.qj+q6[z4]*zt[u].zQ;
if(qs[u]&~z4||qj+tail[qc]>qk)continue;
zA.push_back(u);
visit(visit,qc,{qj,cur.qe+zk[qU][u]},u);
zA.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qD qY(const qD& hint,bool qh,double focus){
vector<int> Qb(n),rel(n),QF(n),qR(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qb[u]=qh?n-1-Lo[u]:Hi[u];
++QF[Qb[u]];
qR[u]=(qh?z2[u]:pre[u]).size();
}
for(int i=0,zB=0;i<n;++i){
zB+=QF[i];
QF[i]=i+1-zB;
}
qD result;
int qV=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qm=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||Qb[u]>bound)continue;
Link zP=qh?zk[u][qV]:zk[qV][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qn-rho*zP.zq)+.04*z3());
if(bid>qm){qm=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qh?pre[pick]:z2[pick])) --qR[v];
for(int j=i+1;j<Qb[pick];++j) --QF[j];
result.push_back(pick);
qV=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qD cover(bool qh=false){
qD qu(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qh?pre[u]:z2[u])) if(Qa[v]!=qA){
Qa[v]=qA;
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
qD contract(qD qu,bool qh,bool& unique){
vector<zC> size(zt,zt+n);
vector<qD> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qD qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
ze zz=u<0?0:zR(size[u],size[v]);
if(u<0||(qh?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qu[u]<0?qX:q8[qu[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qu[u]>=0) size[qu[u]]=size[qu[u]]+size[u];
for(int& p:qu) if(p==u) p=qu[u];
}
if(qh) reverse(qX.begin(),qX.end());
return qX;
}
void Qp(const qD& a,const qD& b,double zm,int Qt){
if(a.empty()||b.empty()||qw()>=zm)return;
const qD* zg[2]={&a,&b};
int QS[qv],where[qv],qs[qv]={};
int count[2]={int(a.size()),int(b.size())};
ze zr[2][qv]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zg[s])[j];
QS[u]=s;
where[u]=j;
zr[s][j+1]=zr[s][j]+zt[u].zr;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qs[u]=max(qs[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zB=(count[0]+1)*stride;
struct Step{ ze qI; int u,to; };
struct Cell{
ze low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(zB);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zE=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zg[s])[index],to=at+(s?1:stride);
if(zE<Lo[u]||zE>Hi[u]||qs[u]>zE-index||grid[to].low==INF)continue;
ze qr=zt[u].zQ*(zr[0][i]+zr[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qR++]={qr,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
ze Qu=qk-zi-grid[0].low;
qD qd;
for(int at=0;at!=zB-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qd.push_back(move.u);
at=move.to;
}
qS(qd);
if(Qu<0)return;
vector<array<double,2>> value(zB);
double zJ=1,low=1,high=0;
for(int it=0;it<Qt&&qw()<zm;++it){
double qn=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zk[u][v].qp/qn-zk[u][v].zq*rho; };
for(int at=zB-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qR ? -1e100:0.;
for(int h=0;h<zb.qR;++h)
future=max(future,zP(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qI*zp;
}
}
int qV=n;
ze qL=Qu;
qd.clear();
bool constrained=false;
for(int at=0;at!=zB-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zP(qV,cell.move[1].u)>value[at][0]+zP(qV,cell.move[0].u);
if(cell.move[k].qI>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qI;
qV=x.u;
qd.push_back(qV);
at=x.to;
}
qS(qd);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qe.qp==qn)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qD zn,const qD& qc){
int a[3][qv],l[3]={},id[qv],at[qv],need[qv][3]={};
ze sum[3][qv]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qc[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zt[u].zr;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zQ=1;
for(int pass=0;pass<9&&qw()<zc*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qw()>zc*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
ze t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qm=dp[z%M][i];qm=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zk[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qn-e.zq*rho;
if(d>qm){qm=d;from[z][i]=j;}
}
qm-=(t-zt[u].zr)*zt[u].zQ*zp*zQ;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qD q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qS(q);
if(r.qj>qk){zQ*=10;continue;}
if(zQ>1)return false;
if(qn==Q+r.qe.qp)return true;
qn=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qv],QX=1;
bool pr;
template<class F>void QA(F c,double Qw,int Qt,double qV){
double QZ[2][qv]={};
for(int h=0;h<Qt&&qw()<qV;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qm[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QZ[1-a][j];
if(q<=qm[9])continue;
int k=9;
while(k&&q>qm[k-1])qm[k]=qm[k-1],k--;
qm[k]=q;
}
double v=qm[9];
for(int k=8;k>=0;k--)v+=(qm[k]-v)*Qw;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qJ,QZ,sizeof QZ);
}
void braid(qD zn,const qD& qc,int qB,double zQ,double qb,bool rev,double Q2){
int m=zn.size();
if(m<2||m>96||qw()>=qb)return;
int nx[qv],id[qv],Qb[qv],Qn[qv],Qs[qv]={};
qD zg[96];
zC suf[qv];
for(int i=0;i<m;i++){
auto& l=zg[i];
for(int u=zn[i];u>=0;u=qc[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qV=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qV;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zt[u];if(rev)swap(a.zQ,a.zr);
suf[u]=suf[qV]+a;Qs[u]=Qs[qV]+1;qV=u;
}
}
static ze D[qv][qv],qI[qv][qv];
static double link[qv][qv];
double qn=max(1,Q+max(qa.qe.qp,60000*(n-1)));
ze zf=zi;
for(int i=0;i<m;i++)for(int u:zg[i]){
zf+=(suf[u].zr-suf[nx[u]].zr)*suf[nx[u]].zQ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q4[x])[y]||Qn[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zr-suf[nx[x]].zr)*suf[y].zQ;
};
ze x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zf+=D[zg[i][0]][zg[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zk[v][u]:zk[u][v];
link[u][v]=e.qp/qn-e.zq*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q4[j][i]:q4[i][j])||Qn[i]+1>Qb[j]||Qn[j]>Qb[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qv][qv],Z[qv][qv],P[qv][qv];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zp*n*zQ;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q4[p])[q]||Qn[p]+1>Qb[q]||Qn[q]>Qb[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qU,qV;ze qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qU,u;};
vector<Record> hist;hist.reserve(2*qB*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qy[i]=zg[i][0];
vector<State> qT(1,first),zS;
int size=1;while(size<2*m*qB)size*=2;
vector<int> qA(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qB);
uint64_t QO[qv],zx=67438199;
for(int i=0;i<n;i++){zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;QO[i]=zx;}
double Zf=zQ*zp;
double bias[qv];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qw()>qb)return;
buf.clear();
for(int s=0;s<int(qT.size());s++){
const auto& p=qT[s];auto a=p.Qy;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qb[a[i]]<=k){
if(Qf!=-1||Qb[a[i]]<k){Qf=-2;break;}
Qf=i;
}
if(Qf==-2)continue;
for(int i=Qf<0?0:Qf;i<(Qf<0?m:Qf+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
ze c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qk?p.top.val+link[p.top.qV][u]:-1e90;
double y=p.alt.qr+c<=qk?p.alt.val+link[p.alt.qV][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zf+bias[u]-hold,q.qU,u,q.qr+c};
uint64_t key=p.key^QO[u];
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
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qT[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qU,e->qV});e->qU=hist.size()-1;
}
}
qT.swap(zS);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
qD qd;
for(int k=e.qU;k>=0;k=hist[k].qU)qd.push_back(hist[k].u);
if(!rev)reverse(qd.begin(),qd.end());
qS(qd);
}
}
bool QI(){
qD qg=topo;
stable_sort(qg.begin(),qg.end(),[](int x,int y){return Hi[x]<Hi[y];});
qS(qY(qg,false,0));
qS(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qj<=qk;
if(smallProblem())return true;
qD qu=cover();
qD qc(n,-1),zn;
for(int u=0;u<n;++u){
if(qu[u]<0) zn.push_back(u);
else qc[qu[u]]=u;
}
if(zn.size()==1)return qa.qj<=qk;
if(zn.size()==3&&weave(zn,qc))return true;
int zG=0;
for(int u=0;u<n;u++)zG+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&zG>60*n){
int m=zn.size();
int qB=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qw()<1.6;z++){
braid(zn,qc,z?qB:qB/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qD zg[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qc[u]) zg[s].push_back(u);
Qp(zg[0],zg[1],min(zc*.65,qw()+.25),22);
}
if(zo)return false;
qD z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qw()<zc*.25;++mode){
bool back=mode%2;
qD forest(n,-1);
if(mode==0) forest=qu;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z2[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qD qd=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qd[i]]=i;
Sol v=eval(qd);
qS(qd);
if(v.qj==qk&&unique)return true;
if(v.qj>qk){
qS(qY(qd,back,0));
qS(qY(qd,!back,0));
}
if(qa.qj<=qk&&mode>=2)break;
}
stable_sort(qg.begin(),qg.end(),[](int x,int y){return zR(zt[x],zt[y])>0;});
qS(qY(qg,false,0));
qS(qY(qg,true,0));
return false;
}
bool Qm=false;
qD matching(double qn,double zQ,double noise,double qb,const vector<qD>& pieces={}){
const bool q3=!pieces.empty();
int m=q3?int(pieces.size()):n+1;
auto expand=[&](const qD& qc){
qD qd;
qd.reserve(n);
for(int u=qc[m-1];u!=m-1;u=qc[u]){
if(!q3) qd.push_back(u);
else qd.insert(qd.end(),pieces[u].begin(),pieces[u].end());
}
return qd;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q3){
Link e=zk[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zq-e.qp/qn;
continue;
}
double w=rho*zk[u][v].zq-zk[u][v].qp/qn;
if(u<n&&v<n){
if(q4[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zQ*max(0LL,-zR(zt[u],zt[v]))*zp;
}
qr(u,v)=w+noise*z3()/n;
}
vector<int> zV(m,-1),qc(m,-1),qU(m);
vector<double> zj(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zw=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zH=-1;
double QK=0;
while (u!=-1){
double zf=u==QH?0:QK-qr(u,qc[u])+zj[qc[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qU[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zV[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zw+1e-12)return false;
QK=qE[v];
done[v]=1;
zH=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qE[j]-QK;
while (zH>=0){
u=qU[zH];
zV[zH]=u;
swap(qc[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qw()>=qb)return{};
if(!augment(row))return{};
}
if(zo&&zQ==0&&noise==0&&qn==Q+qa.qe.qp){
double internal=0;
if(q3) for(auto& qd:pieces) for(int i=1;i<int(qd.size());++i){
Link e=zk[qd[i-1]][qd[i]];
internal+=rho*e.zq-e.qp/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qv)->void{
if(qw()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qc[i]);
double Q1=log(qn)-1.+Q/qn-sum-z5.qj*zp;
if(Q1<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qv> Qh;
for(int i=0;i<m;++i) if(!Qh[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qh[u];u=qc[u]){
Qh.set(u);
++size;
if(!locked[qc[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qS(expand(qc));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qc,oldOwner=zV;
auto oldPotential=zj;
int QN=0;
for(int u:cycle){
if(qw()>=qb||explored>40000){complete=false;break;}
int v=qc[u];
qc[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zw=qr(u,v)-zj[v]+Q1-qa.za();
if(augment(u,zw)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qc=oldNext;
zV=oldOwner;
zj=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qc[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q3&&leafBound<=qa.za()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z6(m,-1);
int zl=0;
for(int i=0;i<m;++i) if(z6[i]<0){
for(int j=i;z6[j]<0;j=qc[j]) z6[j]=zl;
++zl;
}
priority_queue<Join> Q3;
auto qP=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qc[u],y=qc[v];
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zl>1){
if(qw()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z6[u]==z6[v]||qc[u]!=x||qc[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qc[u],qc[v]);
--zl;
for(int i=0;i<m;++i){ qP(u,i);qP(v,i); }
}
return expand(qc);
}
void zK(double qb){
if(n<12)return;
vector<double> z7(n);
qD cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qw()<qb;++iter){
double qn=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zu(min(n,120)));
int center=zu(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zk[u][v].qp/qn-rho*zk[u][v].zq);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z3();
switch (iter%4){
case 0: z+=3.*zP(u,v);break;
case 1: z-=2.*max({zP(u,pivot),zP(pivot,u),zP(v,pivot),zP(pivot,v)});break;
case 2: z+=zP(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qv> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qD> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qS(matching(qn,0.,0.,min(qb,qw()+.014),QP));
}
}
struct Node{
ze zr,zY;
int begin,end;
};
struct Edge{
int u,to;
ze qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qj<=qk&&upperLog<=qa.za()+1e-11;
}
void qZ(vector<Node>& qO,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QM=[&](const qD& zA,ze=INF){
if(qM) qS(qD(zA.rbegin(),zA.rend()));
else qS(zA);
};
int end=qO.size()-1;
qO[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qF=qO[i];
int qS=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(qO[x.to].zY==INF)continue;
x.qI+=qO[x.to].zY;
qF.zY=min(qF.zY,x.qI);
qe[qS++]=x;
}
qF.end=qS;
for(int j=qF.begin;j<qF.end;++j) qe[j].qI-=qF.zY;
}
if(qO[0].zY>=INF)return;
const ze Qj=qk-zi-qO[0].zY;
qD qd;
qd.reserve(n);
for(int i=0;i!=end;){
int e=qO[i].begin;
while (qe[e].qI) ++e;
qd.push_back(qe[e].u);
i=qe[e].to;
}
QM(qd,qk-Qj);
if(Qj<0)return;
vector<ze> QG(qO.size(),INF);
QG[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qF=qO[i];
int begin=qF.begin;
qF.begin=z4;
if(QG[i]<=Qj) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
ze qr=QG[i]+x.qI;
if(qr>Qj)continue;
QG[x.to]=min(QG[x.to],qr);
qe[z4++]=x;
}
qF.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
ze lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qp);
auto zF=[&](int u,int v){
if(qM) swap(u,v);
return zk[u][v].qp/qn-rho*zk[u][v].zq;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qw()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qw()>=qb)return;
const auto& qF=qO[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=qO[x.to];
double qm=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qm=max(qm,qe[p].value+zF(x.u,qe[p].u));
x.value=qm-lambda*zp*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
ze zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qF=qO[i];
int Ql=qF.begin;
double qm=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qm){qm=d;Ql=p;}
}
const auto& x=qe[Ql];
zO+=x.qI;
qp+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
ze left=Qj;
qd.clear();
int qV=n;
for(int i=0;i!=end;){
const Node& qF=qO[i];
int Ql=-1;
double qm=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(qV,qe[p].u);
if(d>qm&&qe[p].qI<=left){
qm=d;
Ql=p;
}
}
auto& x=qe[Ql];
qd.push_back(x.u);
left-=x.qI;
qV=x.u;
i=x.to;
}
QM(qd,qk-left);
if(full){
double bound=log(qn)-1.+Q/qn+qp
+zp*(double(Qj)-qk-lambda*zO+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Qj&&(lambda==1||zO==Qj) &&
qn!=max(1,Q+qa.qe.qp)&&pass<4){
qn=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Qj){
lo=lambda; lowGain=qp; lowCost=zO;
} else{
hi=lambda; highGain=qp; highCost=zO;
if(lambda==1||zO==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qw()>=qb||Qj==0||qn<=1)return;
const double qN=log(qn)-1.+Q/qn-(qk-Qj)*zp;
double zH=qa.za()-qN;
struct Label{ double zF; ze money; int qc; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qd.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qU,ze cash,double qK)->void{
if((++calls&2047)==0&&(qw()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qK>zH+1e-12){
QM(qd);
zH=qa.za()-qN;
}
return;
}
pair<double,int> z8[64];
int count=0;
for(int p=qO[qF].begin;p<qO[qF].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zF(qU,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zp<=zH+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&z8[j-1].first<value){
z8[j]=z8[j-1];
--j;
}
z8[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=z8[k].second;
const Edge& x=qe[p];
ze rest=cash-x.qI;
double zI=qK+zF(qU,x.u)-x.qI*zp;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zF>=zI){dominated=true;break;}
if(z.money<=rest&&z.zF<=zI) *link=z.qc;
else link=&z.qc;
}
if(dominated)continue;
labels.push_back({zI,rest,first[p]});
first[p]=int(labels.size())-1;
qd.push_back(x.u);
go(go,x.to,x.u,rest,zI);
qd.pop_back();
}
};
explore(explore,0,n,Qj,0.);
}
void QB(double qb){
using Set=bitset<qv>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qB=0;
for(int u=0;u<n;++u) qB+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qB);
}
if(peak>32&&n>20){
qD qu=cover();
if(count(qu.begin(),qu.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qv];
uint64_t zx=913187;
for(int u=0;u<n;++u){
zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;
hashes[u]=zx;
}
vector<Prefix> qT(1),zS;
vector<Node> qO(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qD qL;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QT=qO.size();
for(const auto& p:qT){
if((zf&255)==0&&(qw()>qb||qe.size()>680000||qO.size()>240000))return;
qO[zf].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.z4[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q4[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&zS[table[h]].z4!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zS.size()>=25000)return;
qA[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
qO.push_back({qO[zf].zr+zt[u].zr,INF,0,0});
}
qe.push_back({u,QT+table[h],qO[zf].zr*zt[u].zQ,0});
}
qO[zf].end=int(qe.size());
++zf;
}
if(zS.empty())return;
qT.swap(zS);
}
if(qw()<qb&&qT.size()==1) qZ(qO,qe,qb,false,true);
}
struct zN{
int Q0,Q5,QL,end;
};
struct zM{
qD qH;
int zE[qv];
zC zh[qv];
Sol value;
double qz=0;
ze Qj;
explicit zM(qD zA):qH(move(zA)),value(eval(qH)),Qj(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zE[u]=k;
zh[k+1]=zh[k]+zt[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q8(zN m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zE[v]>=b&&zE[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zE[v]>=b&&zE[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qH[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qH[k]])return false;
}
return true;
}
double test(zN m,double qo,Sol& q1,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qi&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qo;
ze Qe=0;
if(!zo){
zC left=zh[b]-zh[a],middle=zh[c]-zh[b],right=zh[d]-zh[c];
Qe=zR(left,middle+right)+zR(middle,right);
}
ze qj=value.qj+Qe;
if(qj>Qj)return qo;
int Qy=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zz=zk[Qy][u]+zk[y][tail]-zk[Qy][x]-zk[v][tail];
if(b==c) zz=zz+zk[v][x]-zk[y][u];
else{
int f=qH[b],l=qH[c-1];
zz=zz+zk[v][f]+zk[l][x]-zk[y][f]-zk[l][u];
}
double charge=Qe*zp+rho*zz.zq;
if(qj>qk||value.qj>qk)
charge+=qz*zp*(max(0LL,qj-qk)-max(0LL,value.qj-qk));
int zf=Q+value.qe.qp;
double gainChange=0;
if(zz.qp){
if(zf>0&&zf+zz.qp>0){
double r=double(zz.qp)/zf;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zz.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QJ&&!Q8(m)))return qo;
q1={qj,value.qe+zz};
return deltaScore;
}
void apply(zN m,Sol q1){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q1;
if(value.beats(qa)||value.qj<z5.qj) qS(qH);
}
void zZ(double qb,int sweeps){
Qj=max(qk,value.qj);
qz=value.qj>qk?1e9:0;
qD anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qw()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zu(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qw()>=qb)return;
double qo=1e-13;
Sol q1;
zN qm{};
auto consider=[&](zN m){
Sol zI;
double d=test(m,qo,zI);
if(d>qo){
qo=d;
qm=m;
q1=zI;
}
};
int lo=Lo[qH[i]],hi=Hi[qH[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qH[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qH[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qH[j]]<=i) consider({i,end,j,j+len});
}
if(qm.end){
apply(qm,q1);
Qj=max(qk,value.qj);
}
}
}
}
};
vector<int> outE[qv],inE[qv];
void QR(){
int zG=0;for(int i=0;i<n;i++)zG+=Hi[i]-Lo[i];
pr=zG>=70*n&&n>50&&qw()<1.14;
if(pr&&!zo&&qk>=z5.qj&&qk-z5.qj<=qk/82)
QX=clamp(.047*qk/(qk-z5.qj+.001*qk),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qj<=qk)qn=max(qn*.8,double(Q+qa.qe.qp));
qD s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zR(zt[i],zt[j])>0;});
int loc[qv];
zC cum[qv];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zt[s[i]];}
static float qg[qv][qv];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zk[i][j].zq-zk[i][j].qp/qn;
if(!zo){
zC p=zt[i]+zt[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zR(zt[s[k]],p)>0) l=k+1;
else h=k;
}
ze d=zR(zt[s[a]],cum[l]-cum[a+1])+zR(cum[b]-cum[l],zt[s[b]]);
if(loc[i]>loc[j])d+=zR(zt[j],zt[i]);
z+=d*zp*.95*QX;
}
qg[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any()?0.:-double(qg[i][j]);},zo?.34:.64,15,qw()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qg[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any())continue;
ranks.emplace_back(qg[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zN propose(const zM& qd){
int i=zu(n),j=0;
unsigned kind=zu(16);
if(kind<8){
int u=qd.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zu(wanted.size()),zu(wanted.size()));
j=qd.zE[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zu(kind>=6?min(33,n):7);
if(zu(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zu(n);
else{
int qC=min(n,kind<11?13:49);
j=i+zu(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int zG=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zu(min(zG/2,8));
int right=zu(2)?left:1+zu(min(zG-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zu(min(zG-1,12));
int k=zu(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zM& r,double temp){
int i=zu(n);
int len=1;
if(zu(3)) len+=zu(min(n-i,zu(3)?4:14));
int e=i+len;
const qD& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zE[p]<i) lo=max(lo,r.zE[p]+1);
for(int s:z2[u]) if(r.zE[s]>=e) hi=min(hi,r.zE[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zP=[&](int a,int b){
return zk[a][b].qp*slope-zk[a][b].zq*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zC load=r.zh[e]-r.zh[i];
double q9[qv];
ze spare=r.Qj-r.value.qj;
q9[i]=insert(r.at(i-1),r.at(e));
double qm=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
ze qr=zR(r.zh[i]-r.zh[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zp:-1e80;
qm=max(qm,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
ze qr=zR(load,r.zh[j+len]-r.zh[e]);
q9[j]=qr<=spare?insert(u,r.at(j+len))-qr*zp:-1e80;
qm=max(qm,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qm) sum+=exp((q9[j]-qm)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z3()*sum)-q9;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol q1;
if(r.test(m,-1e50,q1,true)>-1e50) r.apply(m,q1);
}
void zD(qD a,qD b,bool qh,double qb){
if(a==b||qw()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qv],ib[qv];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qT(1,{0,0}),qc;
vector<Node> qO;
vector<Edge> qe;
qO.reserve(12*n);
qe.reserve(20*n);
qO.push_back({0,INF,0,0});
int index[qv]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qw()>=qb)return;
int qN=qO.size();
qc.clear();
for(auto Q7:qT){
int x=Q7.x,y=Q7.y;
qO[at].begin=int(qe.size());
auto extend=[&](int u){
int zE=qh?n-1-k:k;
if(zE<Lo[u]||zE>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q5=zt[u];
if(qh) swap(q5.zr,q5.zQ);
if(index[i]<qN){
index[i]=int(qO.size());
qO.push_back({qO[at].zr+q5.zr,INF,0,0});
qc.push_back({i,j});
}
qe.push_back({u,index[i],qO[at].zr*q5.zQ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qO[at++].end=int(qe.size());
}
if(qc.empty())return;
qT.swap(qc);
}
qZ(qO,qe,qb,qh);
}
void bridge(zM& r,double temp){
int k=zu(n),u=r.qH[k];
bool qh=zu(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zu(adj.size()),zu(adj.size()))],j=r.zE[v];
if(qh) swap(k,j);
if(j==k+1)return;
zN qm{};
Sol pick;
double zc=temp*log(z3());
auto qP=[&](zN m){
Sol val;
double d=r.test(m,zc,val);
if(d>zc){zc=d;qm=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qH[i]]-i);
if(Lo[r.qH[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qH[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qH[i]])continue;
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
if(qm.end) r.apply(qm,pick);
}
void Zc(zM& qX,double qb,int ql){
double begin=qw();
if(qb<=begin)return;
bool q0=!zo&&z5.qj>=qk-qk/200;
double heat=(ql%3==0?.15:ql%3==1?.075:.24)/n;
if(zo&&qi) heat*=.48;
if(!zo&&qi&&!ql) heat=.094/n;
if(!q0&&!zo&&ql) heat=(ql%3==1?.054:ql%3==2?.082:.117)/n;
double nextJoin=.15;
qD checkpoint=qX.qH;
qX.Qj=q0&&ql%3!=0?qk+qk/500:qk;
for(;;){
double t=(qw()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((q0||zo?-4.35:ql?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!q0){
qD qa=ans;
zD(qa,qX.qH,ql&1,min(qb,qw()+.006));
zD(checkpoint,qX.qH,!(ql&1),min(qb,qw()+.006));
checkpoint=qX.qH;
nextJoin+=.16;
}
qX.qz=5+200*t*t*t;
if(t>.83&&qX.value.qj>qk) qX=zM(ans);
if(t>.83) qX.Qj=qk;
if(!q0&&!zo){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QV(qX,temp*.92);
}
for(int q5=0,zB=q0||zo?1024:448;q5<zB;++q5){
zN move=propose(qX);
if(!move.end)continue;
Sol q1;
double zw=temp*log(z3());
if(qX.test(move,zw,q1)>zw) qX.apply(move,q1);
}
}
}
qD Qo(qD ref,int qC,int qB,bool qM,double zQ,
double bias,double qb,bool zU=false){
using zL=uint64_t;
if(qw()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qv],rel[qv],Qb[qv];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qM?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qC,qM?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zk[v][u]:zk[u][v];
return n*(e.qp/qn-rho*e.zq);
};
double row[qv]={},col[qv]={};
for(int q5=0;q5<4&&bias>0;++q5){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q5&1)?b:a,v=(q5&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
(qM?q4[v][u]:q4[u][v]))continue;
double z=worth(u,v)-((q5&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q5&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q3((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q3[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zg{int u,zd;};
struct End{double qK;int u,zd;};
struct Group{zL qt;End qm,qx;};
vector<Zg> history;
history.reserve(2*qB*n);
vector<Group> qG,qc;
const End empty{-1e80,n,-1};
qG.push_back({(zL(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qB*(4*qC+8)) size*=2;
vector<int> Qz(size,-1),qA(size,-1);
vector<zL> keys(size);
qc.reserve(qB*(qC+2));
vector<Node> qO;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zW;
int Qc=0;
if(zU){
qO.reserve(n*qB+1);
qO.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qB*4));
list.reserve(qB*(qC+2));
zW.resize(qB*(qC+2)+1);
}
const double Zf=(qM?-1.:1.)*n*zQ*zp;
for(int k=0;k<n;++k){
if((k&3)==0&&qw()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zL need[64]={},zm[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zm[max(0,Qb[u]-k)]|=zL(1)<<p;
for(int a:(qM?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zm[d]|=zm[d-1];
qc.clear();
list.clear();
for(const Group& g:qG){
zL z1=full&~g.qt;
zL qy=z1&released;
if(!(g.qt&1)) qy&=1;
for(int d=0;d<qC&&qy;++d){
zL Qk=z1&zm[d];
if(__builtin_popcountll(Qk)>=d+1){qy&=Qk;break;}
}
if(!qy)continue;
const double* a=&q3[g.qm.u*(n+1)];
const double* b=&q3[g.qx.u*(n+1)];
zC crossed;
while (qy){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zL bit=zL(1)<<p;
z1^=bit;
if(qy&bit){
qy^=bit;
if(!(need[p]&~g.qt)){
double s=g.qm.qK+a[u],t=g.qx.qK+b[u];
double value=max(s,t)-Zf*zR(crossed,zt[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qm.zd:g.qx.zd};
zL zb=(g.qt|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qc[Qz[h]].qt!=zb) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zb;
Qz[h]=int(qc.size());
qc.push_back({zb,end,empty});
} else{
auto& e=qc[Qz[h]];
if(end.qK>e.qm.qK){e.qx=e.qm;e.qm=end;}
else if(end.qK>e.qx.qK) e.qx=end;
}
if(zU) list.push_back({Qc+int(&g-qG.data()),u,Qz[h]});
}
}
crossed=crossed+zt[u];
}
}
if(qc.empty())return{};
if(int(qc.size())>qB){
nth_element(qc.begin(),qc.begin()+qB,qc.end(),
[](const Group& a,const Group& b){return a.qm.qK>b.qm.qK;});
if(zU){
zL Qd=(zL(1)<<qC)-1;
for(int i=qB;i<int(qc.size());++i) if(qc[i].qt==Qd){
swap(qc[i],qc[qB-1]);
break;
}
}
qc.resize(qB);
}
if(zU){
int qN=qO.size();
qO.resize(qN+qc.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qc.size());++i){
zL key=qc[i].qt;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zW[Qz[h]]=qN+i;
}
int it=0;
for(int j=Qc;j<qN;++j){
Node& qF=qO[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zb];
if(to<0)continue;
int u=x.u;
zC q5=zt[u];
if(qM) swap(q5.zr,q5.zQ);
qO[to].zr=qF.zr+q5.zr;
qe.push_back({u,to,qF.zr*q5.zQ,0});
}
qF.end=qe.size();
}
Qc=qN;
if(qe.size()>850000)return{};
}
for(auto& g:qc){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.qm);
if(g.qx.qK>-1e75) save(g.qx);
}
qG.swap(qc);
}
qD qd;
for(int i=qG[0].qm.zd;i>=0;i=history[i].zd) qd.push_back(history[i].u);
if(!qM) reverse(qd.begin(),qd.end());
qS(qd);
if(zU&&qw()<qb) qZ(qO,qe,qb,qM);
return qd;
}
void bandSearch(qD zf,int w,double qb){
if(qw()>=qb||zf.empty())return;
vector<Node> qO;
vector<Edge> qe;
qO.reserve(65536);
qe.reserve(230000);
qO.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qc;
vector<int> lookup(1<<(2*w),-1);
int where[qv],qs[qv];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qw()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qt=0;
for(int p:pre[u]) if(where[p]>=left) qt|=1<<(where[p]-left);
qs[j-left]=qt;
}
int nextLayer=qO.size();
qc.clear();
unsigned qy=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qy|=1u<<(i-left);
}
for(int qt:masks){
int id=startLayer++;
qO[id].begin=qe.size();
ze zr=qO[id].zr;
unsigned q2=(qt&1)?qy&~qt:qy&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qs[j]&~qt)continue;
int u=zf[left+j],zb=(qt|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=qO.size();
qO.push_back({zr+zt[u].zr,INF,0,0});
qc.push_back(zb);
}
qe.push_back({u,lookup[zb],zr*zt[u].zQ,0});
}
qO[id].end=qe.size();
}
masks.swap(qc);
if(qe.size()>800000||masks.empty())return;
}
qZ(qO,qe,qb);
}
void remix(const qD& qd,double qb,int Qt){
qD zg[2];
int run=1+zu(6),QS=0;
for(int u:qd){
if(!zu(run)) QS^=1;
zg[QS].push_back(u);
}
Qp(zg[0],zg[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qw()<qb&&qa.qj>qk;++k){
bool back=k%2,unique;
auto& qO=back?pre:z2;
for(int u:topo){
auto& qe=qO[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zu(i+1)]);
}
qD qd=contract(cover(back),back,unique);
qS(qd);
if(qa.qj>qk) qS(qY(qd,back,0));
}
for(int it=0;qa.qj>qk&&qw()<qb;++it){
if(!q7.empty()){
zM work(q7);
work.zZ(min(qb,qw()+.08),12);
if(qa.qj>qk) bandSearch(q7,4,qb);
if(qa.qj>qk&&qw()<qb)
Qo(q7,14+it%3*5,160,it%2,1e11,0.,min(qb,qw()+.25),true);
if(qa.qj<=qk)return;
for(int t=0;t<4&&qw()<qb;++t) remix(q7,qb,0);
}
if(qa.qj<=qk)return;
qD qu(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z2[u]:pre[u];
if(!q2.empty()) qu[u]=q2[zu(q2.size())];
}
qD qd=contract(qu,back,unique);
qS(qd);
for(int dir=0;dir<2;++dir){
qD q1=qY(qd,dir,0);
qS(q1);
if(qa.qj<=qk)return;
if(!q1.empty()&&qw()<qb){
zM repair(q1);
repair.zZ(min(qb,qw()+.04),8);
}
}
}
}
qD bundles(const qD& Qd,double jitter,bool inverse){
struct Block{
qD qd;
int rel,Qb;
double center;
bitset<qv> in,qU,qc;
};
vector<Block> q8(n);
int zV[qv],Qq[qv];
for(int k=0;k<n;++k){
int u=Qd[k];
zV[u]=u;
Qq[u]=k;
auto& b=q8[u];
b.qd={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qU=q4[u]; b.qc=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zk[u][v].qp/max(1.,Q+88000.*(n-1))-zk[u][v].zq*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qK=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zz=qK-.5*(row+col);
double zJ=zz+.27*qK+jitter*(z3()-.5);
zJ-=.12*abs(Qq[u]-Qq[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qd.size(),sz=len+y.qd.size();
if(sz>30||x.qd.back()!=u||y.qd.front()!=v||(x.qU&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qU|y.qU)&~all;
auto z2=(x.qc|y.qc)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qd) zV[z]=a;
x.qd.insert(x.qd.end(),y.qd.begin(),y.qd.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qU=pre;x.qc=z2;
x.center+=y.center;
y.qd.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qd.empty())continue;
double k=b.center/b.qd.size();
double place=.75*k+.25*(b.rel+b.Qb+b.qd.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qD hint;
for(auto [t,a]:sorted){
auto& qd=q8[a].qd;
hint.insert(hint.end(),qd.begin(),qd.end());
}
return qY(hint,inverse,0);
}
void Q6(double stop,double heat){
if(n<6||qw()>=stop)return;
double begin=qw();
int tries=0;
static int ban[qv][qv];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qv]={},in[qv]={};
auto w=[&](int u,int v){
Link z=zk[u][v];return z.qp*denom-z.zq*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qJ[0][i];
in[i]=.095*in[i]+1.81*qJ[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int zG=0; for(int i=0;i<n;i++)zG+=Hi[i]-Lo[i];
bool narrow=zG<n*100;
double qn=heat/n;
int Qh[qv]={},Ze=0;
qD qG=ans;
double qU=qa.za();
static float qr[qv][qv];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qv][qv];
vector<pair<int,int>> touched;
auto zB=[&](const qD& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qG[k-1],v=qG[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q6=6;
zM QE(ans);
double QC=0;
while(qw()<stop){
double rent=0;
if(QX>1){
qU=QE.value.za()-QC;
rent=(QX-1)*zp*clamp(6.2*(stop-qw())/(stop-begin)-.54,0.,1.);
}
zM r=QE;
double z0=QC,z9=0;
qD branch;
double zT=-1e90;
double zy=qa.za();
++tries;++qA;
int op=0;
double ticket=z3()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zu(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zu(2);
double zv=qn*(.3+z3())*(1.25-.82*(qw()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zu(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zE[list[zu(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zu(n+1-l);
if(zu(2))cut+=l;
}
for(int z=op==1?2+zu(14):0;z>0;--z){
int k=1+zu(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qk+qk/800;
r.qz=3;
if(QX>1||(!narrow&&zu(8))){
struct Zb{
zM r;
int Qk;
double qz;
};
struct Pick{
zN m;Sol v;
int qc,who,u,vv;
double qK,tax;
};
vector<Zb> qT,QD;
qT.reserve(10);QD.reserve(10);
qT.push_back({QE,cut,QC});
double QW=.81+.14*z3();
int Qi=4+zu(4);
static int Qa[qv][qv];
for(int z=0;z<min(Qv,17)&&qw()<stop;z++){
Pick top[10];int num=0;
double qo=qU-.24/n;
for(int j=0;j<int(qT.size());j++){
auto& qF=qT[j];auto& p=qF.r;
int k=qF.Qk;
Qa[p.at(k-1)][p.at(k)]=qA;
double zf=p.value.za()-qF.qz;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qA)return;
ze Qe=mode==0?0:zR(p.zh[b]-p.zh[a],p.zh[d]-p.zh[b]);
if(mode&&p.value.qj+Qe>qk)return;
double q=zf+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qe*zp;
double val=q+QW*loss(u,v)-rent*(p.value.qj+Qe-QE.value.qj);
if(val+.3*zv<=qo)return;
val+=.3*zv*z3();
if(val<=qo)return;
int zE=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zE=r;break;}
if(zE<num&&val<=top[zE].qK)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qj+Qe,p.value.qe+zk[l][y]+zk[m][t]+zk[h][x]-zk[l][x]-zk[m][y]-zk[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qz+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zE==num)num=min(num+1,Qi);
while(zE&&top[zE-1].qK<val){top[zE]=top[zE-1];zE--;}
top[zE]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qo=top[num-1].qK;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qv> F,G;
F.set(k);G.set(k);
auto add=[&](int i,bool left){
if(i<0||i>n)return;
if(left&&!F[i])a[A++]=i,F.set(i);
if(!left&&!G[i])b[B++]=i,G.set(i);
};
int h=z?4:7;
for(int s=-h;s<=h;s++)add(k+s,true),add(k+s,false);
int l=A,r=B;
if(k)for(int v:outE[p.qH[k-1]]){
add(p.zE[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zE[v],false);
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
for(int u:outE[p.qH[k-1]]){
int i=p.zE[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zE[u]+1;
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
if(zo)enumerate(integral_constant<int,0>{});
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qT[p.who].r,p.qc,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qK=p.v.za()-p.tax-rent*(p.v.qj-QE.value.qj);
if(qK>max(zT,qU-.16/n)){zT=qK;branch=row.qH;z9=p.tax;}
}
if(qa.za()>zy+1e-12)break;
qT.swap(QD);
}
}else
for(int t=0;t<Qv&&qw()<stop;t++){
zN qm{};
Sol q1;
double high=-1e9,zw=-(t?.62:.48)/n;
int qc=-1;
double zd=-1e9,qx=-1e9,third=-1e9;
Sol ins;int send=0;zN QU{};
double bias=.019/n;
auto qP=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zz=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zz+=qr[z][x]-qr[y][u];
else zz+=qr[z][r.qH[b]]+qr[r.qH[c-1]][x]-qr[y][r.qH[b]]-qr[r.qH[c-1]][u];
zC X=r.zh[b]-r.zh[a],Y=r.zh[c]-r.zh[b],Z=r.zh[d]-r.zh[c];
ze dc=zR(X,Y+Z)+zR(Y,Z);
ze qj=r.value.qj+dc;
if(qj>r.Qj)return;
double qp=zz-zp*(dc+3*(max(0LL,qj-qk)-max(0LL,r.value.qj-qk)));
if(qp<=zw)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qA)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qA||ban[r.qH[c-1]][x]==qA)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double qg=qp+min(floorGap,weak)*credit+zv*z3();
Sol v;
if(qg+bias<high||qg<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qg>zd){
third=qx;qx=zd;zd=qg;QU=m;ins=v;send=carry;
}else if(qg>qx){third=qx;qx=qg;}
else third=qg;
};
const int H=close?2:zu(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Ze)return;
Qh[i]=Ze;zd=qx=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qH[a-k]]<b-k)break;
qP({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qH[a+k]]>a)continue;
qP({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qH[b-k-1]]<b-1)continue;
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
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qx+(close?0:zd-third)));
if(merit>high){
high=merit;qm=QU;q1=ins;qc=send;
zw=max(zw,high-bias-floorGap*credit-zv);
}
}
};
++Ze;
int rad=narrow?17:close?7:zu(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zE[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zE[v]+1);if(!--cnt)break;}}
if(!qm.end)break;
for(int k:{qm.Q0,qm.Q5,qm.QL,qm.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qm;
auto qz=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z0-=qz(a)+qz(b)+qz(d)+(b==c?0:qz(c));
r.apply(qm,q1);
z0+=qz(a)+qz(a+d-c)+qz(d)+(b==c?0:qz(a+d-b));
if(qa.za()>zy+1e-12){break;}
if(t>=1&&r.value.qj<=qk&&r.value.za()-z0>zT&&r.value.za()-z0>qU-.175/n){
zT=r.value.za()-z0;z9=z0;branch=r.qH;
}
if(r.value.za()<zy-1./n)break;
cut=qc;
}
if(!qi&&tries%87==0)zD(ans,r.qH,zu(2),stop);
bool win=qa.za()>zy+1e-12;
if(win){zX=0;q6=max(6,q6-2);}
else if(++zX%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zT>qU?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qG=ans;QE=zM(ans);QC=zB(ans);qU=qa.za()-QC;
}else if(zT+z9>zy-.86/n&&zT>qU+drift*log(z3())){
qG=move(branch);qU=zT;QC=z9;QE=zM(qG);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qm=-1e9;
for(int x=0;x<25;x++){
int j=1+zu(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qm){qm=s;k=j;}
}
bump(k);
}
QC=zB(qG);qU=QE.value.za()-QC;
}
}
reset();
}
void windowLive(int W,double qb,int ql){
qD ref=ans,ord=ans,spine;
int occupancy[qv]={},zE[qv],qs[qv]={};
int color[qv],qV[qv],startBit[qv]={},endBit[qv]={};
double qg[qv],qn=1./max(1,Q+qa.qe.qp);
fill_n(color,n,-1);fill_n(qV,W,-1);
for(int k=0;k<n;k++){
int u=ref[k],p=k?ref[k-1]:n,v=k+1<n?ref[k+1]:n;
Link t=zk[p][u]+zk[u][v]-zk[p][v];
qg[u]=z3()*1.1-(t.qp*qn-t.zq*rho)*n-(Hi[u]-Lo[u])*(ql%2?.006:0.);
}
sort(ord.begin(),ord.end(),[&](int i,int j){return qg[i]>qg[j];});
for(int u:ord){
bool ok=true;for(int j=Lo[u];j<=Hi[u];j++)if(occupancy[j]>=W){ok=false;break;}
if(ok){color[u]=0;for(int j=Lo[u];j<=Hi[u];j++)occupancy[j]++;}
}
for(int i=0;i<n;i++)for(int u:ref)if(Lo[u]==i&&color[u]>=0){
int s=0;while(s<W&&qV[s]>=i)s++;
if(s==W)return;
qV[s]=Hi[u];color[u]=s;
startBit[i]|=1<<s;endBit[Hi[u]]|=1<<s;
}
for(int u:ref)if(color[u]<0){zE[u]=spine.size();spine.push_back(u);}
for(int u:ref)for(int p:pre[u])if(color[p]<0)qs[u]=max(qs[u],zE[p]+1);
int qN=0,Za=0,slots[16]={};
vector<int> curr(1,startBit[0]),qc,Qz(1<<W,-1);
vector<Node> qO(1,{0,INF,0,0});vector<Edge> edges;
qO.reserve(min(650000,n*(1<<W)));edges.reserve(min(1800000,n*(1<<W)*4));
for(int k=0;k<n;k++){
if(qw()>=qb||qO.size()>645000||edges.size()>1750000)return;
for(int u:ref)if(color[u]>=0&&Lo[u]==k){slots[color[u]]=u;Za++;}
int where=qO.size();
qc.clear();
for(int j=0;j<int(curr.size());j++){
int qt=curr[j],q=k-Za+__builtin_popcount(unsigned(qt)),hard=qt&endBit[k];
int idx=qN+j;
ze zr=qO[idx].zr;
qO[idx].begin=edges.size();
auto put=[&](int u,int flag){
if(Lo[u]>k||Hi[u]<k||qs[u]>q)return;
for(int p:pre[u])if(color[p]>=0&&Hi[p]>=k&&(qt>>color[p]&1))return;
int to=(qt^flag)|startBit[k+1];
if(Qz[to]<where){
Qz[to]=qO.size();
qO.push_back({zr+zt[u].zr,INF,0,0});
qc.push_back(to);
}
edges.push_back({u,Qz[to],zr*zt[u].zQ,0});
};
if(!(hard&(hard-1))){
if(!hard&&q<int(spine.size()))put(spine[q],0);
for(int b=hard?hard:qt;b;b&=b-1)put(slots[__builtin_ctz(b)],b&-b);
}
qO[idx].end=edges.size();
}
if(qc.empty())return;
qN=where;curr.swap(qc);
}
if(curr.size()==1&&qw()<qb)qZ(qO,edges,qb);
}
void windowRun(){
if(Qm||settled()||qa.qj>qk)return;
int zG=0;for(int i=0;i<n;i++)zG+=Hi[i]-Lo[i];
if(n<45||zG>=n*75||qw()>zc-.17){Q6(zc-.016,.089);return;}
for(int ql=0;qw()<zc-.055&&ql<22;ql++){
int W=ql%3==0?9:ql%3==1?10:11;
windowLive(W,min(zc-.028,qw()+.35),ql);
}
Q6(zc-.016,.089);
}
void search(){
if(QI()){Qm=true;return;}
const double hard=zc-.015;
double qf=min(hard,max(qw()+.75,zc*.35));
if(!qi) QB(min(hard*.2,qw()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=n<45?hard-.02:hard-.96;
if(range>=n*95&&(qi||zo))qf=min(qf,qw()+.61);
if(qa.qj>qk) rescue(hard);
if(qa.qj>qk||qw()>=qf)return;
QR();
if(qi){
qS(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zo){
for(int t=0;t<3&&!Qm&&qw()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qS(matching(denom,0.,0.,min(qf*.30,qw()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zM Zd(ans);
Zd.zZ(min(qf,qw()+.14),16);
if(zo&&qi) zK(min(qf,qw()+.65));
int zG=0;
for(int u=0;u<n;++u) zG+=Hi[u]-Lo[u];
bool zT=!qi&&zG<75*n;
qD Qg=q7;
if(!qi&&z5.qj<qk-qk/200){
for(int q5=0;q5<4&&qw()<qf*.13;++q5){
qD qd=bundles(q5<2?q7:ans,.02+q5*.019,q5%2);
if(eval(qd).qj>qk)continue;
zM zx(qd);
qS(qd);
zx.zZ(min(qf,qw()+.023),5);
zD(ans,zx.qH,q5%2,min(qf,qw()+.012));
}
}
double QY=qa.za();
int zX=0;
for(int ql=0;qw()<qf;++ql){
if(qa.za()>QY+1e-8){QY=qa.za();zX=0;}
else ++zX;
if(zX>=5&&qw()>.94&&(n<=68||zG<=9*n))break;
bool q0=!zo&&z5.qj>=qk-qk/200;
if(zT&&!q0&&qw()<qf){
int w=ql%3==0?15:ql%3==1?10:22;
int Qi=min(ql%3==0?620:470,148000/n);
qD zx=Qo(ans,w,Qi,ql%2,ql%3==1?.72:1.,ql%3==1?.2:.78,
min(qf,qw()+.50),true);
if(eval(zx).qj<=qk){
zM tune(zx);
tune.zZ(min(qf,qw()+.03),5);
}
}
if(!qi&&qw()<qf){
int w=q0?5:(ql%3==0?4:ql%3==1?7:9);
bandSearch(ans,w,min(qf,qw()+(q0?.25:.12)));
}
if(q0&&!qi&&qw()<qf){
int qC=ql%3==0?14:ql%3==1?21:10;
int qB=min(520,106000/n);
Qo(ql%3==0?q7:ans,qC,qB,ql%2,
max(1.,marginal*(ql%2?.90:1.04)),ql%3==0?.0:.35,
min(qf,qw()+.49),true);
}
if(ql&&!qi){
double qb=min(qf,qw()+.035);
for(int k=0;k<3&&qw()<qb;++k) remix(ans,qb,q0?10:2);
}
if(zo&&qi&&ql) zK(min(qf,qw()+.15));
qD old=ans;
qD qd=ans;
if(ql%4==2&&(q0||qi||ql>4)){
qD qx=(!q0&&!qi)?
bundles(q7,.1,zu(2)):qY(q7,zu(2),.6+z3()*2.);
Sol v=eval(qx);
if(v.qj<=qk){
qS(qx);
qd=move(qx);
} else if(q0) qd=q7;
}
if(ql&&qi&&ql%3==1){
qD qx=matching(max(1,Q+qa.qe.qp),zo?0.:5.,.02*z3(),min(qf,qw()+.12));
if(eval(qx).qj<=qk){
qS(qx);
qd=move(qx);
}
}
zM work(move(qd));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!q0) slice*=.62;
if(q0) slice*=.83;
if(q0&&!qi) slice*=.45;
if(zT&&!q0) slice*=.68;
double reserve=qi?0.:.10;
Zc(work,min(qf-reserve,qw()+slice),ql);
if(!qi&&qw()<qf){
double qb=min(qf,qw()+.050);
zD(ans,work.qH,ql&1,qb);
zD(ans,Qg,!(ql&1),qb);
zD(ans,old,ql&1,qb);
Qg=work.qH;
}
if(qw()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.zZ(min(qf,qw()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
windowRun();
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
