#include <bits/stdc++.h>
using namespace std;
namespace routing{
using ze = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qy = 501;
constexpr ze INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zM = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zw(int count){ return (uint64_t(rng())*count)>>32; }
double z6(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q2=0,size=0;
int qd(){
if(q2==size){
size=fread(buffer,1,sizeof buffer,stdin);
q2=0;
if(!size)return -1;
}
return buffer[q2++];
}
ze qV(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
ze value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qd();
}
if(!QN)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qd(); c>='0'&&c<='9'; c=qd(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zu;
struct Link{
int qq=0,zs=0;
Link operator+(Link b) const{ return{qq+b.qq,zs+b.zs}; }
Link operator-(Link b) const{ return{qq-b.qq,zs-b.zs}; }
};
struct zE{
ze zt=0,zQ=0;
zE operator+(zE b) const{ return{zt+b.zt,zQ+b.zQ}; }
zE operator-(zE b) const{ return{zt-b.zt,zQ-b.zQ}; }
};
ze zU(zE a,zE b){ return b.zt*a.zQ-a.zt*b.zQ; }
int n,Q,Lo[qy],Hi[qy];
ze qj,zk;
double zo;
zE zv[qy];
Link zq[qy][qy];
qC pre[qy],z5[qy],topo;
bitset<qy> q0[qy],succs[qy];
bool qh=true,zr=true;
struct Sol{
ze qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qq))) - qi*zo - qe.zs*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qj||qu.qi>qj)return qi<qu.qi;
return za()>qu.za()+1e-13;
}
};
Sol qa,z8;
qC ans,q7;
bool readProblem(){
n=zu.qV();
if(n<1||n>=qy)return false;
ze Q5=zu.qV();
qj=zu.qV();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=zu.qV(true);
zv[i]={zu.qV(),zu.qV()};
zk+=Q5*zv[i].zQ+zu.qV()*zv[i].zt;
if(zU(zv[i],zv[0])) zr=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qq=zu.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zs=zu.qV(true);
int m=zu.qV();
qh=(m==0);
while (m--){
int u=zu.qV()-1,v=zu.qV()-1;
z5[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qU(n);
for(int u=0;u<n;++u){
Lo[u]=zu.qV()-1;
Hi[u]=zu.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qU[u]=pre[u].size();
if(!qU[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q0[u].count()));
for(int v:z5[u]){
q0[v]|=q0[u];
q0[v].set(u);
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
Sol eval(const qC& qb){
if(int(qb.size())!=n)return{};
Sol value{zk,{}};
ze context=0;
bitset<qy> zI;
int qR=n;
for(int k=0;k<n;++k){
int u=qb[k];
if(u<0||u>=n||zI[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!zI[v])return{};
zI.set(u);
value.qi+=context*zv[u].zQ;
context+=zv[u].zt;
value.qe=value.qe+zq[qR][u];
qR=u;
}
return value;
}
void qP(const qC& qb){
Sol v=eval(qb);
if(v.qi<z8.qi){
z8=v;
q7=qb;
}
if(v.beats(qa)){
qa=v;
ans=qb;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qw(n),q6(all+1);
vector<ze> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qm=1;qm<=all;++qm)
q6[qm]=q6[qm&(qm-1)]+zv[__builtin_ctz(qm)].zt;
tail[all]=0;
for(int qm=all-1;qm>=0;--qm){
for(int s=qw[__builtin_popcount(qm)]&~qm;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qm))
tail[qm]=min(tail[qm],tail[qm|(1<<u)]+q6[qm]*zv[u].zQ);
}
}
qC zD;
int qm=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qm;s;s&=s-1){
int u=__builtin_ctz(s),qd=qm|(1<<u);
if(!(qK[u]&~qm)&&tail[qm]==tail[qd]+q6[qm]*zv[u].zQ){
zD.push_back(u);
qm=qd;
break;
}
}
}
qP(zD);
if(n>11)return false;
zD.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int zL,Sol cur,int qT)->void{
if((++calls&4095)==0&&qz()>zM*.55) done=false;
if(!done)return;
if(zL==all){
if(cur.beats(qa)) qP(zD);
return;
}
for(int s=qw[zD.size()]&~zL;s;s&=s-1){
int u=__builtin_ctz(s),qd=zL|(1<<u);
ze qi=cur.qi+q6[zL]*zv[u].zQ;
if(qK[u]&~zL||qi+tail[qd]>qj)continue;
zD.push_back(u);
visit(visit,qd,{qi,cur.qe+zq[qT][u]},u);
zD.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zk,{}},n);
return done;
}
qC qW(const qC& hint,bool qg,double focus){
vector<int> Qe(n),rel(n),QF(n),qU(n),Qa(n);
for(int k=0;k<n;++k){
int u=hint[k];
Qa[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qe[u]=qg?n-1-Lo[u]:Hi[u];
++QF[Qe[u]];
qU[u]=(qg?z5[u]:pre[u]).size();
}
for(int i=0,q1=0;i<n;++i){
q1+=QF[i];
QF[i]=i+1-q1;
}
qC result;
int qR=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qU[u]||rel[u]>i||Qe[u]>bound)continue;
Link zC=qg?zq[u][qR]:zq[qR][u];
double bid=-double(Qa[u])/n;
if(focus>0)
bid+=focus*(n*(zC.qq/qn-rho*zC.zs)+.04*z6());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qU[pick]=-1;
for(int v:(qg?pre[pick]:z5[pick])) --qU[v];
for(int j=i+1;j<Qe[pick];++j) --QF[j];
result.push_back(pick);
qR=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qC cover(bool qg=false){
qC qt(n,-1),Qd(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qg?pre[u]:z5[u])) if(Qd[v]!=qA){
Qd[v]=qA;
if(qt[v]<0||self(self,qt[v],qA)){
qt[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qt;
}
qC contract(qC qt,bool qg,bool& unique){
vector<zE> size(zv,zv+n);
vector<qC> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qC qv;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
ze zB=u<0?0:zU(size[u],size[v]);
if(u<0||(qg?zB>0:zB<0)){
u=v;
tie=false;
} else if(!zB) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qv:q8[qt[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qg) reverse(qv.begin(),qv.end());
return qv;
}
void Qr(const qC& a,const qC& b,double zn,int Qu){
if(a.empty()||b.empty()||qz()>=zn)return;
const qC* zg[2]={&a,&b};
int QS[qy],where[qy],qK[qy]={};
int count[2]={int(a.size()),int(b.size())};
ze zt[2][qy]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zg[s])[j];
QS[u]=s;
where[u]=j;
zt[s][j+1]=zt[s][j]+zv[u].zt;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,q1=(count[0]+1)*stride;
struct Step{ ze qJ; int u,to; };
struct Cell{
ze low=INF;
Step move[2];
int qU=0;
};
vector<Cell> grid(q1);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zR=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zg[s])[index],to=at+(s?1:stride);
if(zR<Lo[u]||zR>Hi[u]||qK[u]>zR-index||grid[to].low==INF)continue;
ze qs=zv[u].zQ*(zt[0][i]+zt[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qU++]={qs,u,to};
}
for(int k=0;k<state.qU;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
ze Qv=qj-zk-grid[0].low;
qC qb;
for(int at=0;at!=q1-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qb.push_back(move.u);
at=move.to;
}
qP(qb);
if(Qv<0)return;
vector<array<double,2>> value(q1);
double zb=1,low=1,high=0;
for(int it=0;it<Qu&&qz()<zn;++it){
double qn=max(1,Q+qa.qe.qq);
auto zC=[&](int u,int v){ return zq[u][v].qq/qn-zq[u][v].zs*rho; };
for(int at=q1-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qU;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qU ? -1e100:0.;
for(int h=0;h<zc.qU;++h)
future=max(future,zC(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zb*x.qJ*zo;
}
}
int qR=n;
ze qN=Qv;
qb.clear();
bool constrained=false;
for(int at=0;at!=q1-1;){
auto& cell=grid[at];
int k=0;
if(cell.qU==2){
k=value[at][1]+zC(qR,cell.move[1].u)>value[at][0]+zC(qR,cell.move[0].u);
if(cell.move[k].qJ>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qJ;
qR=x.u;
qb.push_back(qR);
at=x.to;
}
qP(qb);
if(constrained) low=zb;
else if(zb>1) high=zb;
else if(Q+qa.qe.qq==qn)break;
else continue;
zb=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zp,const qC& qd){
int a[3][qy],l[3]={},id[qy],at[qy],need[qy][3]={};
ze sum[3][qy]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zp[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zv[u].zt;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zQ=1;
for(int pass=0;pass<9&&qz()<zM*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zM*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
ze t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qn-e.zs*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zv[u].zt)*zv[u].zQ*zo*zQ;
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
Sol r=eval(q);qP(q);
if(r.qi>qj){zQ*=10;continue;}
if(zQ>1)return false;
if(qn==Q+r.qe.qq)return true;
qn=max(1,Q+r.qe.qq);
}
return false;
}
double qL[2][qy],QX=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double qR){
double QZ[2][qy]={};
for(int h=0;h<Qu&&qz()<qR;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qk[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QZ[1-a][j];
if(q<=qk[9])continue;
int k=9;
while(k&&q>qk[k-1])qk[k]=qk[k-1],k--;
qk[k]=q;
}
double v=qk[9];
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qx;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qL,QZ,sizeof QZ);
}
void braid(qC zp,const qC& qd,int qB,double zQ,double qc,bool rev,double Q3){
int m=zp.size();
if(m<2||m>96||qz()>=qc)return;
int nx[qy],id[qy],Qe[qy],Qp[qy],zG[qy]={};
qC zg[96];
zE suf[qy];
for(int i=0;i<m;i++){
auto& l=zg[i];
for(int u=zp[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qR=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qR;id[u]=i;
Qe[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zE a=zv[u];if(rev)swap(a.zQ,a.zt);
suf[u]=suf[qR]+a;zG[u]=zG[qR]+1;qR=u;
}
}
static ze D[qy][qy],qJ[qy][qy];
static double link[qy][qy];
double qn=max(1,Q+max(qa.qe.qq,60000*(n-1)));
ze zf=zk;
for(int i=0;i<m;i++)for(int u:zg[i]){
zf+=(suf[u].zt-suf[nx[u]].zt)*suf[nx[u]].zQ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q0[x])[y]||Qp[x]>=Qe[y])return INF;
return D[nx[x]][y]+(suf[x].zt-suf[nx[x]].zt)*suf[y].zQ;
};
ze x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zf+=D[zg[i][0]][zg[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qq/qn-e.zs*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q0[j][i]:q0[i][j])||Qp[i]+1>Qe[j]||Qp[j]>Qe[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qy][qy],Z[qy][qy],P[qy][qy];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zo*n*zQ;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q0[p])[q]||Qp[p]+1>Qe[q]||Qp[q]>Qe[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct Saved{qC qv;bitset<qy> zI;};
static vector<Saved> pool[qy];
auto connect=[&](const Saved& a,const Saved& b){
qC zh,rest;
for(int x=0;x<n;x++)if(!a.zI[x]&&!b.zI[x])zh.push_back(x);
for(int x:b.qv)if(!a.zI[x])rest.push_back(x);
if(rest.empty()||a.qv.empty())return;
int h=zh.size(),d=a.qv.size();
if(!h||h>11)return;
int need[11]={};
for(int i=0;i<h;i++)for(int j=0;j<h;j++)if(q0[zh[i]][zh[j]])need[i]|=1<<j;
int q1=1<<h;
static double dp[2048][12];
static unsigned char from[2048][12];
ze zt[2048]={};
for(int i=0;i<q1;i++)fill_n(dp[i],h+1,-1e80);
dp[0][h]=0;
auto zC=[&](int i,int j){
Link e=zq[i][j];return e.qq/double(max(1,Q+qa.qe.qq))-rho*e.zs;
};
for(int qm=0;qm<q1-1;qm++){
if(qm)zt[qm]=zt[qm&(qm-1)]+zv[zh[__builtin_ctz(qm)]].zt;
int t=d+__builtin_popcount(qm);
for(int y=q1-1-qm;y;y&=y-1){
int j=__builtin_ctz(y),v=zh[j];
if(t<Lo[v]||t>Hi[v]||(need[j]&~qm))continue;
int qd=qm|(1<<j);
for(int x=qm?qm:1<<h;x;x&=x-1){
int i=__builtin_ctz(x),u=i==h?a.qv.back():zh[i];
if(dp[qm][i]<-1e70)continue;
double val=dp[qm][i]+zC(u,v)-zo*zt[qm]*zv[v].zQ;
if(val>dp[qd][j])dp[qd][j]=val,from[qd][j]=i;
}
}
}
int qm=q1-1,qR=-1;
double high=-1e60;
for(int i=0;i<h;i++){
double z=dp[qm][i]+zC(zh[i],rest.front());
if(z>high)high=z,qR=i;
}
if(qR<0)return;
qC q=a.qv;q.resize(d+h);
for(int i=h;i--;){
q[d+i]=zh[qR];int v=from[qm][qR];qm^=1<<qR;qR=v;
}
q.insert(q.end(),rest.begin(),rest.end());qP(q);
};
struct End{double val;int qT,qR;ze qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qB*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qz[i]=zg[i][0];
vector<State> qH(1,first),zV;
int size=1;while(size<2*m*qB)size*=2;
vector<int> qA(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qB);
uint64_t QO[qy],zz=67438199;
for(int i=0;i<n;i++){zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;QO[i]=zz;}
double Ze=zQ*zo;
double bias[qy];
for(int u=0;u<n;u++)bias[u]=log(zG[u])*Q3/n;
for(int k=0;k<n;k++){
if(qz()>qc)return;
buf.clear();
for(int s=0;s<int(qH.size());s++){
const auto& p=qH[s];auto a=p.Qz;
int Qi=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qe[a[i]]<=k){
if(Qi!=-1||Qe[a[i]]<k){Qi=-2;break;}
Qi=i;
}
if(Qi==-2)continue;
for(int i=Qi<0?0:Qi;i<(Qi<0?m:Qi+1);i++){
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?z5[u]:pre[u]))if(zG[a[id[v]]]>=zG[v]){ok=false;break;}
if(!ok)continue;
ze c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qj?p.top.val+link[p.top.qR][u]:-1e90;
double y=p.alt.qs+c<=qj?p.alt.val+link[p.alt.qR][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qT,u,q.qs+c};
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
zV.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zV[j];
t=qH[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->qR});e->qT=hist.size()-1;
}
}
qH.swap(zV);
if(efit&&zQ==1&&(rev?k%9==5:k%4==3)&&qz()+.004<qc){
qC ids(qH.size());iota(ids.begin(),ids.end(),0);
int count=min(rev?5:9,int(ids.size()));
partial_sort(ids.begin(),ids.begin()+count,ids.end(),[&](int a,int b){return qH[a].top.val>qH[b].top.val;});
int zL=0;
for(int z=0;z<count&&zL<3;z++){
Saved qb;
for(int j=qH[ids[z]].top.qT;j>=0;j=hist[j].qT){
qb.qv.push_back(hist[j].u);qb.zI[hist[j].u]=1;
}
if(!rev){
reverse(qb.qv.begin(),qb.qv.end());
pool[k+1].push_back(move(qb));
}else{
int zG=n-k-1;
double qk=1e99;
const Saved *pick=nullptr;
for(int x=max(1,zG-11);x<=min(n,zG+3);x++)for(auto& b:pool[x]){
int repeat=(qb.zI&b.zI).count();
int Zh=zG-x+repeat;
if(Zh>11||Zh<1||repeat>5)continue;
double zb=repeat*2.+abs(Zh-8)*.36+z6();
if(zb<qk)pick=&b,qk=zb;
}
if(pick){connect(*pick,qb);zL++;}
}
}
}
}
for(auto e:{qH[0].top,qH[0].alt})if(e.val>-1e80){
qC qb;
for(int k=e.qT;k>=0;k=hist[k].qT)qb.push_back(hist[k].u);
if(!rev)reverse(qb.begin(),qb.end());
qP(qb);
}
}
bool QI(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qW(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qC qt=cover();
qC qd(n,-1),zp;
for(int u=0;u<n;++u){
if(qt[u]<0) zp.push_back(u);
else qd[qt[u]]=u;
}
if(zp.size()==1)return qa.qi<=qj;
if(zp.size()==3&&weave(zp,qd))return true;
int z7=0;
for(int u=0;u<n;u++)z7+=Hi[u]-Lo[u];
if(zp.size()>=4&&int(zp.size())<=min(96,max(24,n/6))&&z7>60*n){
int m=zp.size();
int qB=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zp,qd,z?qB:qB/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zp.size()==2){
qC zg[2];
for(int s=0;s<2;++s)
for(int u=zp[s];u>=0;u=qd[u]) zg[s].push_back(u);
Qr(zg[0],zg[1],min(zM*.65,qz()+.25),22);
}
if(zr)return false;
qC Qa(n);
for(int k=0;k<n;++k) Qa[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zM*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z5[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?Qa[p]<Qa[old]:Qa[p]>Qa[old])) old=p;
}
}
bool unique=false;
qC qb=contract(forest,back,unique);
for(int i=0;i<n;++i) Qa[qb[i]]=i;
Sol v=eval(qb);
qP(qb);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qP(qW(qb,back,0));
qP(qW(qb,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zU(zv[x],zv[y])>0;});
qP(qW(ql,false,0));
qP(qW(ql,true,0));
return false;
}
bool Qo=false;
qC matching(double qn,double zQ,double noise,double qc,const vector<qC>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qC& qd){
qC qb;
qb.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q4) qb.push_back(u);
else qb.insert(qb.end(),pieces[u].begin(),pieces[u].end());
}
return qb;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q4){
Link e=zq[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zs-e.qq/qn;
continue;
}
double w=rho*zq[u][v].zs-zq[u][v].qq/qn;
if(u<n&&v<n){
if(q0[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zQ*max(0LL,-zU(zv[u],zv[v]))*zo;
}
qs(u,v)=w+noise*z6()/n;
}
vector<int> zY(m,-1),qd(m,-1),qT(m);
vector<double> zl(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zy=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zJ=-1;
double QK=0;
while (u!=-1){
double zf=u==QH?0:QK-qs(u,qd[u])+zl[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qs(u,j)-zl[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qT[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zY[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zy+1e-12)return false;
QK=qE[v];
done[v]=1;
zJ=v;
u=zY[v];
}
for(int j=0;j<m;++j) if(done[j]) zl[j]+=qE[j]-QK;
while (zJ>=0){
u=qT[zJ];
zY[zJ]=u;
swap(qd[u],zJ);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qc)return{};
if(!augment(row))return{};
}
if(zr&&zQ==0&&noise==0&&qn==Q+qa.qe.qq){
double internal=0;
if(q4) for(auto& qb:pieces) for(int i=1;i<int(qb.size());++i){
Link e=zq[qb[i-1]][qb[i]];
internal+=rho*e.zs-e.qq/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qw)->void{
if(qz()>=qc||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qd[i]);
double Q2=log(qn)-1.+Q/qn-sum-z8.qi*zo;
if(Q2<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qy> zI;
for(int i=0;i<m;++i) if(!zI[i]){
int size=0;
vector<int> Qy;
for(int u=i;!zI[u];u=qd[u]){
zI.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qP(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zY;
auto oldPotential=zl;
int QN=0;
for(int u:cycle){
if(qz()>=qc||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zY[v]=-1;
forbidden[u*m+v]=1;
double zy=qs(u,v)-zl[v]+Q2-qa.za();
if(augment(u,zy)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zY=oldOwner;
zl=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q4&&leafBound<=qa.za()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z9(m,-1);
int zm=0;
for(int i=0;i<m;++i) if(z9[i]<0){
for(int j=i;z9[j]<0;j=qd[j]) z9[j]=zm;
++zm;
}
priority_queue<Join> Q4;
auto qS=[&](int u,int v){
if(z9[u]==z9[v])return;
int x=qd[u],y=qd[v];
Q4.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zm>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qS(u,v);
while (zm>1){
if(qz()>=qc||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z9[u]==z9[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z9[v];
for(int& id:z9) if(id==old) id=z9[u];
swap(qd[u],qd[v]);
--zm;
for(int i=0;i<m;++i){ qS(u,i);qS(v,i); }
}
return expand(qd);
}
void zN(double qc){
if(n<12)return;
vector<double> Qa(n);
qC cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qc;++iter){
double qn=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zw(min(n,120)));
int center=zw(n),pivot=ans[center];
auto zC=[&](int u,int v){return n*(zq[u][v].qq/qn-rho*zq[u][v].zs);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z6();
switch (iter%4){
case 0: z+=3.*zC(u,v);break;
case 1: z-=2.*max({zC(u,pivot),zC(pivot,u),zC(v,pivot),zC(pivot,v)});break;
case 2: z+=zC(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
Qa[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return Qa[a]<Qa[b];});
bitset<qy> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qC> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qP(matching(qn,0.,0.,min(qc,qz()+.014),QP));
}
}
struct Node{
ze zt,z1;
int begin,end;
};
struct Edge{
int u,to;
ze qJ;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.za()+1e-11;
}
void zj(vector<Node>& qZ,vector<Edge>& qe,double qc,bool qO=false,bool full=false){
auto QM=[&](const qC& zD,ze=INF){
if(qO) qP(qC(zD.rbegin(),zD.rend()));
else qP(zD);
};
int end=qZ.size()-1;
qZ[end].z1=0;
for(int i=end-1;i>=0;--i){
Node& qF=qZ[i];
int qP=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(qZ[x.to].z1==INF)continue;
x.qJ+=qZ[x.to].z1;
qF.z1=min(qF.z1,x.qJ);
qe[qP++]=x;
}
qF.end=qP;
for(int j=qF.begin;j<qF.end;++j) qe[j].qJ-=qF.z1;
}
if(qZ[0].z1>=INF)return;
const ze Ql=qj-zk-qZ[0].z1;
qC qb;
qb.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qJ) ++e;
qb.push_back(qe[e].u);
i=qe[e].to;
}
QM(qb,qj-Ql);
if(Ql<0)return;
vector<ze> QG(qZ.size(),INF);
QG[0]=0;
int zL=0;
for(int i=0;i<end;++i){
auto& qF=qZ[i];
int begin=qF.begin;
qF.begin=zL;
if(QG[i]<=Ql) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
ze qs=QG[i]+x.qJ;
if(qs>Ql)continue;
QG[x.to]=min(QG[x.to],qs);
qe[zL++]=x;
}
qF.end=zL;
}
qe.resize(zL);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
ze lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qq);
auto zH=[&](int u,int v){
if(qO) swap(u,v);
return zq[u][v].qq/qn-rho*zq[u][v].zs;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qc)return;
const auto& qF=qZ[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zH(x.u,qe[p].u));
x.value=qk-lambda*zo*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
ze zT=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qF=qZ[i];
int Qn=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zH(prevJob,qe[p].u);
if(d>qk){qk=d;Qn=p;}
}
const auto& x=qe[Qn];
zT+=x.qJ;
qq+=zH(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
ze left=Ql;
qb.clear();
int qR=n;
for(int i=0;i!=end;){
const Node& qF=qZ[i];
int Qn=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zH(qR,qe[p].u);
if(d>qk&&qe[p].qJ<=left){
qk=d;
Qn=p;
}
}
auto& x=qe[Qn];
qb.push_back(x.u);
left-=x.qJ;
qR=x.u;
i=x.to;
}
QM(qb,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+qq
+zo*(double(Ql)-qj-lambda*zT+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zT<=Ql&&(lambda==1||zT==Ql) &&
qn!=max(1,Q+qa.qe.qq)&&pass<4){
qn=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zT>Ql){
lo=lambda; lowGain=qq; lowCost=zT;
} else{
hi=lambda; highGain=qq; highCost=zT;
if(lambda==1||zT==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qc||Ql==0||qn<=1)return;
const double q2=log(qn)-1.+Q/qn-(qj-Ql)*zo;
double zJ=qa.za()-q2;
struct Label{ double zH; ze money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qb.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qT,ze cash,double qM)->void{
if((++calls&2047)==0&&(qz()>=qc||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qM>zJ+1e-12){
QM(qb);
zJ=qa.za()-q2;
}
return;
}
pair<double,int> Qb[64];
int count=0;
for(int p=qZ[qF].begin;p<qZ[qF].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zH(qT,x.u)+x.value;
if(qM+value+(lambda-1)*cash*zo<=zJ+1e-12)continue;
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
ze rest=cash-x.qJ;
double zK=qM+zH(qT,x.u)-x.qJ*zo;
bool dominated=false;
int *link=&first[p],zI=0;
while (*link>=0&&zI++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zH>=zK){dominated=true;break;}
if(z.money<=rest&&z.zH<=zK) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zK,rest,first[p]});
first[p]=int(labels.size())-1;
qb.push_back(x.u);
go(go,x.to,x.u,rest,zK);
qb.pop_back();
}
};
explore(explore,0,n,Ql,0.);
}
void QB(double qc){
using Set=bitset<qy>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qB=0;
for(int u=0;u<n;++u) qB+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qB);
}
if(peak>32&&n>20){
qC qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set zL; uint64_t key; };
uint64_t hashes[qy];
uint64_t zz=913187;
for(int u=0;u<n;++u){
zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;
hashes[u]=zz;
}
vector<Prefix> qH(1),zV;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qC qN;
int Qe=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++Qe;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zV.clear();
int QT=qZ.size();
for(const auto& p:qH){
if((zf&255)==0&&(qz()>qc||qe.size()>680000||qZ.size()>240000))return;
qZ[zf].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qe;++j) if(!p.zL[qN[j]]){
if(forced>=0){ forced=-2;break; }
forced=qN[j];
}
int branches=0;
if(forced!=-2) for(int u:qN){
if(forced>=0&&Hi[u]>k)break;
if(p.zL[u]||(q0[u]&~p.zL).any())continue;
if(++branches>30)return;
Set add=p.zL;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&zV[table[h]].zL!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zV.size()>=25000)return;
qA[h]=k;
table[h]=int(zV.size());
zV.push_back({add,key});
qZ.push_back({qZ[zf].zt+zv[u].zt,INF,0,0});
}
qe.push_back({u,QT+table[h],qZ[zf].zt*zv[u].zQ,0});
}
qZ[zf].end=int(qe.size());
++zf;
}
if(zV.empty())return;
qH.swap(zV);
}
if(qz()<qc&&qH.size()==1) zj(qZ,qe,qc,false,true);
}
struct zS{
int Q1,Q6,QL,end;
};
struct zP{
qC qI;
int zR[qy];
zE zi[qy];
Sol value;
double qx=0;
ze Ql;
explicit zP(qC zD):qI(move(zD)),value(eval(qI)),Ql(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zR[u]=k;
zi[k+1]=zi[k]+zv[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q8(zS m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z5[u]) if(zR[v]>=b&&zR[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zR[v]>=b&&zR[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qI[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qI[k]])return false;
}
return true;
}
double test(zS m,double qo,Sol& qY,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qo;
ze Qh=0;
if(!zr){
zE left=zi[b]-zi[a],middle=zi[c]-zi[b],right=zi[d]-zi[c];
Qh=zU(left,middle+right)+zU(middle,right);
}
ze qi=value.qi+Qh;
if(qi>Ql)return qo;
int Qz=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zB=zq[Qz][u]+zq[y][tail]-zq[Qz][x]-zq[v][tail];
if(b==c) zB=zB+zq[v][x]-zq[y][u];
else{
int f=qI[b],l=qI[c-1];
zB=zB+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qh*zo+rho*zB.zs;
if(qi>qj||value.qi>qj)
charge+=qx*zo*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zf=Q+value.qe.qq;
double gainChange=0;
if(zB.qq){
if(zf>0&&zf+zB.qq>0){
double r=double(zB.qq)/zf;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zB.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QJ&&!Q8(m)))return qo;
qY={qi,value.qe+zB};
return deltaScore;
}
void apply(zS m,Sol qY){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qY;
if(value.beats(qa)||value.qi<z8.qi) qP(qI);
}
void z2(double qc,int sweeps){
Ql=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qC anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zw(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qc)return;
double qo=1e-13;
Sol qY;
zS qk{};
auto consider=[&](zS m){
Sol zK;
double d=test(m,qo,zK);
if(d>qo){
qo=d;
qk=m;
qY=zK;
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
if(qk.end){
apply(qk,qY);
Ql=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qy],inE[qy];
void QR(){
int z7=0;for(int i=0;i<n;i++)z7+=Hi[i]-Lo[i];
pr=z7>=70*n&&n>50&&qz()<1.14;
if(pr&&!zr&&qj>=z8.qi&&qj-z8.qi<=qj/82)
QX=clamp(.047*qj/(qj-z8.qi+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qn=max(qn*.8,double(Q+qa.qe.qq));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zU(zv[i],zv[j])>0;});
int loc[qy];
zE cum[qy];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zv[s[i]];}
static float ql[qy][qy];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zs-zq[i][j].qq/qn;
if(!zr){
zE p=zv[i]+zv[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zU(zv[s[k]],p)>0) l=k+1;
else h=k;
}
ze d=zU(zv[s[a]],cum[l]-cum[a+1])+zU(cum[b]-cum[l],zv[s[b]]);
if(loc[i]>loc[j])d+=zU(zv[j],zv[i]);
z+=d*zo*.95*QX;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q0[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q0[j]).any()?0.:-double(ql[i][j]);},zr?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q0[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q0[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zS propose(const zP& qb){
int i=zw(n),j=0;
unsigned kind=zw(16);
if(kind<8){
int u=qb.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int Qa=min(zw(wanted.size()),zw(wanted.size()));
j=qb.zR[wanted[Qa]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zw(kind>=6?min(33,n):7);
if(zw(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zw(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zw(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z7=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zw(min(z7/2,8));
int right=zw(2)?left:1+zw(min(z7-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zw(min(z7-1,12));
int k=zw(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zP& r,double temp){
int i=zw(n);
int len=1;
if(zw(3)) len+=zw(min(n-i,zw(3)?4:14));
int e=i+len;
const qC& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zR[p]<i) lo=max(lo,r.zR[p]+1);
for(int s:z5[u]) if(r.zR[s]>=e) hi=min(hi,r.zR[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zC=[&](int a,int b){
return zq[a][b].qq*slope-zq[a][b].zs*rho;
};
auto insert=[&](int a,int b){
return zC(a,x)+zC(y,b)-zC(a,b);
};
zE load=r.zi[e]-r.zi[i];
double q9[qy];
ze spare=r.Ql-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
ze qs=zU(r.zi[i]-r.zi[j],load);
q9[j]=qs<=spare?insert(r.at(j-1),u)-qs*zo:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
ze qs=zU(load,r.zi[j+len]-r.zi[e]);
q9[j]=qs<=spare?insert(u,r.at(j+len))-qs*zo:-1e80;
qk=max(qk,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qk) sum+=exp((q9[j]-qk)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z6()*sum)-q9;
if(j==i||j>hi)return;
zS m=j<i?zS{j,i,i,e}:zS{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zF(qC a,qC b,bool qg,double qc){
if(a==b||qz()>=qc)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qy],ib[qy];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qH(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qy]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qc)return;
int q2=qZ.size();
qd.clear();
for(auto Q7:qH){
int x=Q7.x,y=Q7.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zR=qg?n-1-k:k;
if(zR<Lo[u]||zR>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zE q5=zv[u];
if(qg) swap(q5.zt,q5.zQ);
if(index[i]<q2){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zt+q5.zt,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zt*q5.zQ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qH.swap(qd);
}
zj(qZ,qe,qc,qg);
}
void bridge(zP& r,double temp){
int k=zw(n),u=r.qI[k];
bool qg=zw(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zw(adj.size()),zw(adj.size()))],j=r.zR[v];
if(qg) swap(k,j);
if(j==k+1)return;
zS qk{};
Sol pick;
double zM=temp*log(z6());
auto qS=[&](zS m){
Sol val;
double d=r.test(m,zM,val);
if(d>zM){zM=d;qk=m;pick=val;}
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
if(qk.end) r.apply(qk,pick);
}
void Zb(zP& qv,double qc,int qp){
double begin=qz();
if(qc<=begin)return;
bool qX=!zr&&z8.qi>=qj-qj/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zr&&qh) heat*=.48;
if(!zr&&qh&&!qp) heat=.094/n;
if(!qX&&!zr&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qv.qI;
qv.Ql=qX&&qp%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zr?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qX){
qC qa=ans;
zF(qa,qv.qI,qp&1,min(qc,qz()+.006));
zF(checkpoint,qv.qI,!(qp&1),min(qc,qz()+.006));
checkpoint=qv.qI;
nextJoin+=.16;
}
qv.qx=5+200*t*t*t;
if(t>.83&&qv.value.qi>qj) qv=zP(ans);
if(t>.83) qv.Ql=qj;
if(!qX&&!zr){
for(int k=0;k<100;++k) bridge(qv,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QV(qv,temp*.92);
}
for(int q5=0,q1=qX||zr?1024:448;q5<q1;++q5){
zS move=propose(qv);
if(!move.end)continue;
Sol qY;
double zy=temp*log(z6());
if(qv.test(move,zy,qY)>zy) qv.apply(move,qY);
}
}
}
qC Qq(qC ref,int qD,int qB,bool qO,double zQ,
double bias,double qc,bool zX=false){
using zO=uint64_t;
if(qz()>=qc||int(ref.size())!=n)return{};
if(qO) reverse(ref.begin(),ref.end());
int loc[qy],rel[qy],Qe[qy];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qO?n-1-Hi[u]:Lo[u]);
Qe[u]=min(i+qD,qO?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qO?zq[v][u]:zq[u][v];
return n*(e.qq/qn-rho*e.zs);
};
double row[qy]={},col[qy]={};
for(int q5=0;q5<4&&bias>0;++q5){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q5&1)?b:a,v=(q5&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qe[u]<n-1)continue; }
else if(rel[u]+1>Qe[v]||Qe[u]+1<rel[v] ||
(qO?q0[v][u]:q0[u][v]))continue;
double z=worth(u,v)-((q5&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q5&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,zd;};
struct End{double qM;int u,zd;};
struct Group{zO qm;End qk,qu;};
vector<Zf> history;
history.reserve(2*qB*n);
vector<Group> qG,qd;
const End empty{-1e80,n,-1};
qG.push_back({(zO(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qB*(4*qD+8)) size*=2;
vector<int> Q0(size,-1),qA(size,-1);
vector<zO> keys(size);
qd.reserve(qB*(qD+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zZ;
int Qf=0;
if(zX){
qZ.reserve(n*qB+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qB*4));
list.reserve(qB*(qD+2));
zZ.resize(qB*(qD+2)+1);
}
const double Ze=(qO?-1.:1.)*n*zQ*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qc)return{};
int left=k-qD,right=min(n-1,k+qD);
zO need[64]={},zn[64]={},released=0;
zO full=(zO(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zO(1)<<p;
zn[max(0,Qe[u]-k)]|=zO(1)<<p;
for(int a:(qO?z5[u]:pre[u]))
if(loc[a]>=left) need[p]|=zO(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zn[d]|=zn[d-1];
qd.clear();
list.clear();
for(const Group& g:qG){
zO z4=full&~g.qm;
zO qw=z4&released;
if(!(g.qm&1)) qw&=1;
for(int d=0;d<qD&&qw;++d){
zO Qm=z4&zn[d];
if(__builtin_popcountll(Qm)>=d+1){qw&=Qm;break;}
}
if(!qw)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qu.u*(n+1)];
zE crossed;
while (qw){
int p=__builtin_ctzll(z4);
int u=ref[left+p];
zO bit=zO(1)<<p;
z4^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qm)){
double s=g.qk.qM+a[u],t=g.qu.qM+b[u];
double value=max(s,t)-Ze*zU(crossed,zv[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zd:g.qu.zd};
zO zc=(g.qm|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qd[Q0[h]].qm!=zc) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zc;
Q0[h]=int(qd.size());
qd.push_back({zc,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qM>e.qk.qM){e.qu=e.qk;e.qk=end;}
else if(end.qM>e.qu.qM) e.qu=end;
}
if(zX) list.push_back({Qf+int(&g-qG.data()),u,Q0[h]});
}
}
crossed=crossed+zv[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qB){
nth_element(qd.begin(),qd.begin()+qB,qd.end(),
[](const Group& a,const Group& b){return a.qk.qM>b.qk.qM;});
if(zX){
zO Qg=(zO(1)<<qD)-1;
for(int i=qB;i<int(qd.size());++i) if(qd[i].qm==Qg){
swap(qd[i],qd[qB-1]);
break;
}
}
qd.resize(qB);
}
if(zX){
int q2=qZ.size();
qZ.resize(q2+qd.size(),{0,INF,0,0});
fill(zZ.begin(),zZ.end(),-1);
for(int i=0;i<int(qd.size());++i){
zO key=qd[i].qm;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zZ[Q0[h]]=q2+i;
}
int it=0;
for(int j=Qf;j<q2;++j){
Node& qF=qZ[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zZ[x.zc];
if(to<0)continue;
int u=x.u;
zE q5=zv[u];
if(qO) swap(q5.zt,q5.zQ);
qZ[to].zt=qF.zt+q5.zt;
qe.push_back({u,to,qF.zt*q5.zQ,0});
}
qF.end=qe.size();
}
Qf=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.qk);
if(g.qu.qM>-1e75) save(g.qu);
}
qG.swap(qd);
}
qC qb;
for(int i=qG[0].qk.zd;i>=0;i=history[i].zd) qb.push_back(history[i].u);
if(!qO) reverse(qb.begin(),qb.end());
qP(qb);
if(zX&&qz()<qc) zj(qZ,qe,qc,qO);
return qb;
}
void bandSearch(qC zf,int w,double qc){
if(qz()>=qc||zf.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qy],qK[qy];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qm=0;
for(int p:pre[u]) if(where[p]>=left) qm|=1<<(where[p]-left);
qK[j-left]=qm;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qm:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
ze zt=qZ[id].zt;
unsigned q3=(qm&1)?qw&~qm:qw&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qK[j]&~qm)continue;
int u=zf[left+j],zc=(qm|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=qZ.size();
qZ.push_back({zt+zv[u].zt,INF,0,0});
qd.push_back(zc);
}
qe.push_back({u,lookup[zc],zt*zv[u].zQ,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zj(qZ,qe,qc);
}
void remix(const qC& qb,double qc,int Qu){
qC zg[2];
int run=1+zw(6),QS=0;
for(int u:qb){
if(!zw(run)) QS^=1;
zg[QS].push_back(u);
}
Qr(zg[0],zg[1],qc,Qu);
}
void rescue(double qc){
for(int k=0;k<90&&qz()<qc&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z5;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zw(i+1)]);
}
qC qb=contract(cover(back),back,unique);
qP(qb);
if(qa.qi>qj) qP(qW(qb,back,0));
}
for(int it=0;qa.qi>qj&&qz()<qc;++it){
if(!q7.empty()){
zP work(q7);
work.z2(min(qc,qz()+.08),12);
if(qa.qi>qj) bandSearch(q7,4,qc);
if(qa.qi>qj&&qz()<qc)
Qq(q7,14+it%3*5,160,it%2,1e11,0.,min(qc,qz()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qz()<qc;++t) remix(q7,qc,0);
}
if(qa.qi<=qj)return;
qC qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z5[u]:pre[u];
if(!q3.empty()) qt[u]=q3[zw(q3.size())];
}
qC qb=contract(qt,back,unique);
qP(qb);
for(int dir=0;dir<2;++dir){
qC qY=qW(qb,dir,0);
qP(qY);
if(qa.qi<=qj)return;
if(!qY.empty()&&qz()<qc){
zP repair(qY);
repair.z2(min(qc,qz()+.04),8);
}
}
}
}
qC bundles(const qC& Qg,double jitter,bool inverse){
struct Block{
qC qb;
int rel,Qe;
double center;
bitset<qy> in,qT,qd;
};
vector<Block> q8(n);
int zY[qy],Qs[qy];
for(int k=0;k<n;++k){
int u=Qg[k];
zY[u]=u;
Qs[u]=k;
auto& b=q8[u];
b.qb={u};
b.rel=Lo[u];b.Qe=Hi[u];
b.qT=q0[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zq[u][v].qq/max(1.,Q+88000.*(n-1))-zq[u][v].zs*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qM=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zB=qM-.5*(row+col);
double zb=zB+.27*qM+jitter*(z6()-.5);
zb-=.12*abs(Qs[u]-Qs[v])/n;
if(zb>.034) bids.emplace_back(-zb,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zY[u],b=zY[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qb.size(),sz=len+y.qb.size();
if(sz>30||x.qb.back()!=u||y.qb.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z5=(x.qd|y.qd)&~all;
if((pre&z5).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qe,y.Qe-len,n-sz-int(z5.count())});
if(lo>hi)continue;
for(int z:y.qb) zY[z]=a;
x.qb.insert(x.qb.end(),y.qb.begin(),y.qb.end());
x.rel=lo;x.Qe=hi;x.in=all;x.qT=pre;x.qd=z5;
x.center+=y.center;
y.qb.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qb.empty())continue;
double k=b.center/b.qb.size();
double place=.75*k+.25*(b.rel+b.Qe+b.qb.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qC hint;
for(auto [t,a]:sorted){
auto& qb=q8[a].qb;
hint.insert(hint.end(),qb.begin(),qb.end());
}
return qW(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qy][qy];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qy]={},in[qy]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qq*denom-z.zs*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qL[0][i];
in[i]=.095*in[i]+1.81*qL[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z7=0; for(int i=0;i<n;i++)z7+=Hi[i]-Lo[i];
bool narrow=z7<n*100;
double qn=heat/n;
int zI[qy]={},Zd=0;
qC qG=ans;
double qT=qa.za();
static float qs[qy][qy];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qy][qy];
vector<pair<int,int>> touched;
auto q1=[&](const qC& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qG[k-1],v=qG[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qs[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int z0=0,q6=6;
zP QE(ans);
double QC=0;
while(qz()<stop){
double rent=0;
if(QX>1){
qT=QE.value.za()-QC;
rent=(QX-1)*zo*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zP r=QE;
double z3=QC,Qc=0;
qC branch;
double zW=-1e90;
double zA=qa.za();
++tries;++qA;
int op=0;
double ticket=z6()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zw(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zw(2);
double zx=qn*(.3+z6())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zw(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zR[list[zw(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zw(n+1-l);
if(zw(2))cut+=l;
}
for(int z=op==1?2+zw(14):0;z>0;--z){
int k=1+zw(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qj+qj/800;
r.qx=3;
if(QX>1||(!narrow&&zw(8))){
struct Za{
zP r;
int Qm;
double qx;
};
struct Pick{
zS m;Sol v;
int qd,who,u,vv;
double qM,tax;
};
vector<Za> qH,QD;
qH.reserve(10);QD.reserve(10);
qH.push_back({QE,cut,QC});
double QW=.81+.14*z6();
int Qk=4+zw(4);
static int Qd[qy][qy];
for(int z=0;z<min(Qw,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qo=qT-.24/n;
for(int j=0;j<int(qH.size());j++){
auto& qF=qH[j];auto& p=qF.r;
int k=qF.Qm;
Qd[p.at(k-1)][p.at(k)]=qA;
double zf=p.value.za()-qF.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qd[u][v]==qA)return;
ze Qh=mode==0?0:zU(p.zi[b]-p.zi[a],p.zi[d]-p.zi[b]);
if(mode&&p.value.qi+Qh>qj)return;
double q=zf+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qh*zo;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qh-QE.value.qi);
if(val+.3*zx<=qo)return;
val+=.3*zx*z6();
if(val<=qo)return;
int zR=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zR=r;break;}
if(zR<num&&val<=top[zR].qM)return;
zS mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qi+Qh,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qx+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zR==num)num=min(num+1,Qk);
while(zR&&top[zR-1].qM<val){top[zR]=top[zR-1];zR--;}
top[zR]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qo=top[num-1].qM;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qy> F,G;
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
add(p.zR[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
add(1+p.zR[v],false);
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
int i=p.zR[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
int i=p.zR[u]+1;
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
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qH[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qM=p.v.za()-p.tax-rent*(p.v.qi-QE.value.qi);
if(qM>max(zW,qT-.16/n)){zW=qM;branch=row.qI;Qc=p.tax;}
}
if(qa.za()>zA+1e-12)break;
qH.swap(QD);
}
}else
for(int t=0;t<Qw&&qz()<stop;t++){
zS qk{};
Sol qY;
double high=-1e9,zy=-(t?.62:.48)/n;
int qd=-1;
double zd=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zS QU{};
double bias=.019/n;
auto qS=[&](zS m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zB=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zB+=qs[z][x]-qs[y][u];
else zB+=qs[z][r.qI[b]]+qs[r.qI[c-1]][x]-qs[y][r.qI[b]]-qs[r.qI[c-1]][u];
zE X=r.zi[b]-r.zi[a],Y=r.zi[c]-r.zi[b],Z=r.zi[d]-r.zi[c];
ze dc=zU(X,Y+Z)+zU(Y,Z);
ze qi=r.value.qi+dc;
if(qi>r.Ql)return;
double qq=zB-zo*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qq<=zy)return;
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
double ql=qq+min(floorGap,weak)*credit+zx*z6();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zd){
third=qu;qu=zd;zd=ql;QU=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zw(3)?4:9;
auto scan=[&](int i){
if(i==cut||zI[i]==Zd)return;
zI[i]=Zd;zd=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qS({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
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
double merit=zd+min(bias,.23*(zd-qu+(close?0:zd-third)));
if(merit>high){
high=merit;qk=QU;qY=ins;qd=send;
zy=max(zy,high-bias-floorGap*credit-zx);
}
}
};
++Zd;
int rad=narrow?17:close?7:zw(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zR[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zR[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QL,qk.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z3-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,qY);
z3+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.za()>zA+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-z3>zW&&r.value.za()-z3>qT-.175/n){
zW=r.value.za()-z3;Qc=z3;branch=r.qI;
}
if(r.value.za()<zA-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zF(ans,r.qI,zw(2),stop);
bool win=qa.za()>zA+1e-12;
if(win){z0=0;q6=max(6,q6-2);}
else if(++z0%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zW>qT?2:.28);
if(win||z0>=340){
if(z0>=340||touched.size()>30)reset();
z0=0;qG=ans;QE=zP(ans);QC=q1(ans);qT=qa.za()-QC;
}else if(zW+Qc>zA-.86/n&&zW>qT+drift*log(z6())){
qG=move(branch);qT=zW;QC=Qc;QE=zP(qG);
}
if(z0&&z0%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zw(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=q1(qG);qT=QE.value.za()-QC;
}
}
reset();
}
void search(){
if(QI()){Qo=true;return;}
const double hard=zM-.015;
double qf=min(hard,max(qz()+.75,zM*.35));
if(!qh) QB(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zr))qf=min(qf,qz()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qz()>=qf)return;
QR();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zr){
for(int t=0;t<3&&!Qo&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qP(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qo)return;
zP Zc(ans);
Zc.z2(min(qf,qz()+.14),16);
if(zr&&qh) zN(min(qf,qz()+.65));
int z7=0;
for(int u=0;u<n;++u) z7+=Hi[u]-Lo[u];
bool zW=!qh&&z7<75*n;
qC Qj=q7;
if(!qh&&z8.qi<qj-qj/200){
for(int q5=0;q5<4&&qz()<qf*.13;++q5){
qC qb=bundles(q5<2?q7:ans,.02+q5*.019,q5%2);
if(eval(qb).qi>qj)continue;
zP zz(qb);
qP(qb);
zz.z2(min(qf,qz()+.023),5);
zF(ans,zz.qI,q5%2,min(qf,qz()+.012));
}
}
double QY=qa.za();
int z0=0;
for(int qp=0;qz()<qf;++qp){
if(qa.za()>QY+1e-8){QY=qa.za();z0=0;}
else ++z0;
if(z0>=5&&qz()>.94&&(n<=68||z7<=9*n))break;
bool qX=!zr&&z8.qi>=qj-qj/200;
if(zW&&!qX&&qz()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qk=min(qp%3==0?620:470,148000/n);
qC zz=Qq(ans,w,Qk,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zz).qi<=qj){
zP tune(zz);
tune.z2(min(qf,qz()+.03),5);
}
}
if(!qh&&qz()<qf){
int w=qX?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qX?.25:.12)));
}
if(qX&&!qh&&qz()<qf){
int qD=qp%3==0?14:qp%3==1?21:10;
int qB=min(520,106000/n);
Qq(qp%3==0?q7:ans,qD,qB,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qp&&!qh){
double qc=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qc;++k) remix(ans,qc,qX?10:2);
}
if(zr&&qh&&qp) zN(min(qf,qz()+.15));
qC old=ans;
qC qb=ans;
if(qp%4==2&&(qX||qh||qp>4)){
qC qu=(!qX&&!qh)?
bundles(q7,.1,zw(2)):qW(q7,zw(2),.6+z6()*2.);
Sol v=eval(qu);
if(v.qi<=qj){
qP(qu);
qb=move(qu);
} else if(qX) qb=q7;
}
if(qp&&qh&&qp%3==1){
qC qu=matching(max(1,Q+qa.qe.qq),zr?0.:5.,.02*z6(),min(qf,qz()+.12));
if(eval(qu).qi<=qj){
qP(qu);
qb=move(qu);
}
}
zP work(move(qb));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zr&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qh) slice*=.45;
if(zW&&!qX) slice*=.68;
double reserve=qh?0.:.10;
Zb(work,min(qf-reserve,qz()+slice),qp);
if(!qh&&qz()<qf){
double qc=min(qf,qz()+.050);
zF(ans,work.qI,qp&1,qc);
zF(ans,Qj,!(qp&1),qc);
zF(ans,old,qp&1,qc);
Qj=work.qI;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zP polish(ans);
polish.z2(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qi<=qj)Zg(zM-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
