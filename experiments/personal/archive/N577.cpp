#include <bits/stdc++.h>
using namespace std;
namespace routing{
using q5 = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qy = 501;
constexpr q5 INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q2 = Clock::now();
double zL = 4.30;
double qw(){ return chrono::duration<double>(Clock::now()-Q2).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zs(int count){ return (uint64_t(rng())*count)>>32; }
double Qd(){ return (rng()+0.5)/4294967296.; }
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
q5 qU(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
q5 value=0;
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
} zq;
struct Link{
int qq=0,zv=0;
Link operator+(Link b) const{ return{qq+b.qq,zv+b.zv}; }
Link operator-(Link b) const{ return{qq-b.qq,zv-b.zv}; }
};
struct zE{
q5 zD=0,z1=0;
zE operator+(zE b) const{ return{zD+b.zD,z1+b.z1}; }
zE operator-(zE b) const{ return{zD-b.zD,z1-b.z1}; }
};
q5 zS(zE a,zE b){ return b.zD*a.z1-a.zD*b.z1; }
int n,Q,Lo[qy],Hi[qy];
q5 qj,zh;
double zn;
zE zx[qy];
Link zo[qy][qy];
qC pre[qy],zW[qy],topo;
bitset<qy> q3[qy],succs[qy];
bool qi=true,zm=true;
struct Sol{
q5 qf=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qq))) - qf*zn - qe.zv*rho;
}
bool beats(const Sol& qv) const{
if(qf==INF)return false;
if(qf>qj||qv.qf>qj)return qf<qv.qf;
return za()>qv.za()+1e-13;
}
};
Sol qa,z8;
qC ans,q7;
bool readProblem(){
n=zq.qU();
if(n<1||n>=qy)return false;
q5 Q7=zq.qU();
qj=zq.qU();
zn=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qU(true);
zx[i]={zq.qU(),zq.qU()};
zh+=Q7*zx[i].z1+zq.qU()*zx[i].zD;
if(zS(zx[i],zx[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].qq=zq.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].zv=zq.qU(true);
int m=zq.qU();
qi=(m==0);
while (m--){
int u=zq.qU()-1,v=zq.qU()-1;
zW[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qT(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qU()-1;
Hi[u]=zq.qU()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qT[u]=pre[u].size();
if(!qT[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:zW[u]){
q3[v]|=q3[u];
q3[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qT[v]) topo.push_back(v);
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
Sol value{zh,{}};
q5 context=0;
bitset<qy> Ql;
int qR=n;
for(int k=0;k<n;++k){
int u=qb[k];
if(u<0||u>=n||Ql[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Ql[v])return{};
Ql.set(u);
value.qf+=context*zx[u].z1;
context+=zx[u].zD;
value.qe=value.qe+zo[qR][u];
qR=u;
}
return value;
}
void qP(const qC& qb){
Sol v=eval(qb);
if(v.qf<z8.qf){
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
vector<int> qK(n),qz(n),q6(all+1);
vector<q5> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qz[i]|=1<<u;
}
for(int qD=1;qD<=all;++qD)
q6[qD]=q6[qD&(qD-1)]+zx[__builtin_ctz(qD)].zD;
tail[all]=0;
for(int qD=all-1;qD>=0;--qD){
for(int s=qz[__builtin_popcount(qD)]&~qD;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qD))
tail[qD]=min(tail[qD],tail[qD|(1<<u)]+q6[qD]*zx[u].z1);
}
}
qC zB;
int qD=0;
for(int k=0;k<n;++k){
for(int s=qz[k]&~qD;s;s&=s-1){
int u=__builtin_ctz(s),qd=qD|(1<<u);
if(!(qK[u]&~qD)&&tail[qD]==tail[qd]+q6[qD]*zx[u].z1){
zB.push_back(u);
qD=qd;
break;
}
}
}
qP(zB);
if(n>11)return false;
zB.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z7,Sol cur,int qB)->void{
if((++calls&4095)==0&&qw()>zL*.55) done=false;
if(!done)return;
if(z7==all){
if(cur.beats(qa)) qP(zB);
return;
}
for(int s=qz[zB.size()]&~z7;s;s&=s-1){
int u=__builtin_ctz(s),qd=z7|(1<<u);
q5 qf=cur.qf+q6[z7]*zx[u].z1;
if(qK[u]&~z7||qf+tail[qd]>qj)continue;
zB.push_back(u);
visit(visit,qd,{qf,cur.qe+zo[qB][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qC qW(const qC& hint,bool qh,double focus){
vector<int> z4(n),rel(n),QF(n),qT(n),Qb(n);
for(int k=0;k<n;++k){
int u=hint[k];
Qb[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
z4[u]=qh?n-1-Lo[u]:Hi[u];
++QF[z4[u]];
qT[u]=(qh?zW[u]:pre[u]).size();
}
for(int i=0,zC=0;i<n;++i){
zC+=QF[i];
QF[i]=i+1-zC;
}
qC result;
int qR=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qT[u]||rel[u]>i||z4[u]>bound)continue;
Link zR=qh?zo[u][qR]:zo[qR][u];
double bid=-double(Qb[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qq/qm-rho*zR.zv)+.04*Qd());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qT[pick]=-1;
for(int v:(qh?pre[pick]:zW[pick])) --qT[v];
for(int j=i+1;j<z4[pick];++j) --QF[j];
result.push_back(pick);
qR=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qC cover(bool qh=false){
qC qr(n,-1),Qg(n,-1);
auto augment=[&](auto&& self,int u,int qt)->bool{
for(int v:(qh?pre[u]:zW[u])) if(Qg[v]!=qt){
Qg[v]=qt;
if(qr[v]<0||self(self,qr[v],qt)){
qr[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qr;
}
qC contract(qC qr,bool qh,bool& unique){
vector<zE> size(zx,zx+n);
vector<qC> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qC qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
q5 zz=u<0?0:zS(size[u],size[v]);
if(u<0||(qh?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qr[u]<0?qV:q8[qr[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qr[u]>=0) size[qr[u]]=size[qr[u]]+size[u];
for(int& p:qr) if(p==u) p=qr[u];
}
if(qh) reverse(qV.begin(),qV.end());
return qV;
}
void Qt(const qC& a,const qC& b,double zk,int Qw){
if(a.empty()||b.empty()||qw()>=zk)return;
const qC* ze[2]={&a,&b};
int QS[qy],where[qy],qK[qy]={};
int count[2]={int(a.size()),int(b.size())};
q5 zD[2][qy]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QS[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zx[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zC=(count[0]+1)*stride;
struct Step{ q5 qI; int u,to; };
struct Cell{
q5 low=INF;
Step move[2];
int qT=0;
};
vector<Cell> grid(zC);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zr=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*ze[s])[index],to=at+(s?1:stride);
if(zr<Lo[u]||zr>Hi[u]||qK[u]>zr-index||grid[to].low==INF)continue;
q5 qp=zx[u].z1*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qp);
state.move[state.qT++]={qp,u,to};
}
for(int k=0;k<state.qT;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
q5 Qx=qj-zh-grid[0].low;
qC qb;
for(int at=0;at!=zC-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qb.push_back(move.u);
at=move.to;
}
qP(qb);
if(Qx<0)return;
vector<array<double,2>> value(zC);
double zK=1,low=1,high=0;
for(int it=0;it<Qw&&qw()<zk;++it){
double qm=max(1,Q+qa.qe.qq);
auto zR=[&](int u,int v){ return zo[u][v].qq/qm-zo[u][v].zv*rho; };
for(int at=zC-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qT;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qT ? -1e100:0.;
for(int h=0;h<zb.qT;++h)
future=max(future,zR(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zK*x.qI*zn;
}
}
int qR=n;
q5 qN=Qx;
qb.clear();
bool constrained=false;
for(int at=0;at!=zC-1;){
auto& cell=grid[at];
int k=0;
if(cell.qT==2){
k=value[at][1]+zR(qR,cell.move[1].u)>value[at][0]+zR(qR,cell.move[0].u);
if(cell.move[k].qI>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qI;
qR=x.u;
qb.push_back(qR);
at=x.to;
}
qP(qb);
if(constrained) low=zK;
else if(zK>1) high=zK;
else if(Q+qa.qe.qq==qm)break;
else continue;
zK=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zl,const qC& qd){
int a[3][qy],l[3]={},id[qy],at[qy],need[qy][3]={};
q5 sum[3][qy]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zl[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zx[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z1=1;
for(int pass=0;pass<9&&qw()<zL*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qw()>zL*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
q5 t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zo[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qm-e.zv*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zx[u].zD)*zx[u].z1*zn*z1;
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
if(r.qf>qj){z1*=10;continue;}
if(z1>1)return false;
if(qm==Q+r.qe.qq)return true;
qm=max(1,Q+r.qe.qq);
}
return false;
}
double qL[2][qy],QY=1;
bool pr;
template<class F>void QA(F c,double Qz,int Qw,double qR){
double Q0[2][qy]={};
for(int h=0;h<Qw&&qw()<qR;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qk[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q0[1-a][j];
if(q<=qk[9])continue;
int k=9;
while(k&&q>qk[k-1])qk[k]=qk[k-1],k--;
qk[k]=q;
}
double v=qk[9];
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qz;
Q0[a][i]+=(v-Q0[a][i])*.76;
}
}
memcpy(qL,Q0,sizeof Q0);
}
void braid(qC zl,const qC& qd,int qx,double z1,double qc,bool rev,double Q5){
int m=zl.size();
if(m<2||m>96||qw()>=qc)return;
int nx[qy],id[qy],z4[qy],z9[qy],Qc[qy]={};
qC ze[96];
zE suf[qy];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zl[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qR=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qR;id[u]=i;
z4[u]=rev?n-1-Lo[u]:Hi[u];
z9[u]=rev?n-1-Hi[u]:Lo[u];
zE a=zx[u];if(rev)swap(a.z1,a.zD);
suf[u]=suf[qR]+a;Qc[u]=Qc[qR]+1;qR=u;
}
}
static q5 D[qy][qy],qI[qy][qy];
static double link[qy][qy];
double qm=max(1,Q+max(qa.qe.qq,60000*(n-1)));
q5 zd=zh;
for(int i=0;i<m;i++)for(int u:ze[i]){
zd+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].z1;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||z9[x]>=z4[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].z1;
};
q5 x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zd+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zo[v][u]:zo[u][v];
link[u][v]=e.qq/qm-e.zv*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||z9[i]+1>z4[j]||z9[j]>z4[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qy][qy],Z[qy][qy],P[qy][qy];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zn*n*z1;};
auto Qz=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||z9[p]+1>z4[q]||z9[q]>z4[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qz(u,v),Qz(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qB,qR;q5 qp;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short z5[96];uint64_t key;End top,alt;};
struct Zc{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qB,u;};
vector<Record> hist;hist.reserve(2*qx*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.z5[i]=ze[i][0];
vector<State> qu(1,first),zp;
int size=1;while(size<2*m*qx)size*=2;
vector<int> qt(size,-1),who(size);
vector<Zc> buf;buf.reserve(m*qx);
uint64_t Qo[qy],zw=67438199;
for(int i=0;i<n;i++){zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;Qo[i]=zw;}
double Q3=z1*zn;
double bias[qy];
for(int u=0;u<n;u++)bias[u]=log(Qc[u])*Q5/n;
if(efit&&m>=8&&m<=20&&n>80){
struct Pair{End e;int pen;};
struct Node{Pair x,y;uint64_t key;int qr,a,b;};
vector<Node> board;
static q5 C[qy][qy];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)C[i][j]=min(qj+1,qI[i][j]);
qC needed[qy];
for(int i=0;i<n;i++)for(int j:(rev?zW[i]:pre[i]))if(id[i]!=id[j])needed[i].push_back(j);
int bound=min(2050,max(256,int(qx*.72))),goal=bound;
double st=qw(),numbers=0;
for(int k=0;k<n;k+=2){
if(qw()>=qc)return;
if(k+1==n){
for(const auto& p:qu)for(int i=0;i<m;i++)if(p.z5[i]!=n){
int u=p.z5[i];
for(auto &q:{p.top,p.alt})if(q.val>-1e80){
qC qb{u};for(int z=q.qB;z>=0;z=hist[z].qB)qb.push_back(hist[z].u);
if(!rev)reverse(qb.begin(),qb.end());qP(qb);
}
}
return;
}
if(k>=20&&k%8==4){
double QV=.938*(qc-qw())*numbers/((qw()-st)*(n-k));
goal=clamp(int(min(double(bound),max(0.,QV))),65,bound);
}
numbers+=qu.size()*2;
board.clear();
for(int index=0;index<int(qu.size());index++){
auto& p=qu[index];auto a=p.z5;
int need[20],lock=0,urgent=0,live=0;
q5 qf[20]={};double hold[20]={};
auto QO=[&](int u){
int late=-1;
for(int v:needed[u])if(Qc[a[id[v]]]>=Qc[v]){
if(late!=-1)return -2;late=v;
}
return late;
};
for(int i=0;i<m;i++){
int u=a[i];need[i]=-2;if(u==n)continue;
live|=1<<i;if(z4[u]<=k)lock|=1<<i;if(z4[u]<=k+1)urgent|=1<<i;
if(z9[u]>k+1)continue;
need[i]=QO(u);if(need[i]==-2)continue;
for(int j=0;j<m;j++)if(j!=i){qf[i]+=C[u][a[j]];hold[i]+=P[u][a[j]];}
}
if(__builtin_popcount(lock)>1||__builtin_popcount(urgent)>2)continue;
struct zF{double val;int i,j;Pair e;};
zF pool[8];int count=0;double low=-1e80;
for(int q=lock?lock:live;q;q&=q-1){
int i=__builtin_ctz(q);int u=a[i],t=nx[u];
if(need[i]!=-1||z9[u]>k||z4[u]<k)continue;
double x=p.top.val+link[p.top.qR][u],y=p.alt.val+link[p.alt.qR][u];
double old=bias[u]-hold[i]-qf[i]*Q3;
int zA=urgent&~(1<<i);
if(t!=n&&z4[t]<=k+1)zA|=1<<i;
if(__builtin_popcount(zA)>1)continue;
for(int r=zA?zA:live;r;r&=r-1){
int j=__builtin_ctz(r);int v=j==i?t:a[j];
if(v==n||z9[v]>k+1||z4[v]<k+1)continue;
q5 c=0;double h=0;
if(j==i){
if(QO(v)!=-1)continue;
for(int l=0;l<m;l++)if(l!=i){c+=C[v][a[l]];h+=P[v][a[l]];}
}else{
if(need[j]!=-1&&need[j]!=u)continue;
c=qf[j]+C[v][t]-C[v][u];h=hold[j]+P[v][t]-P[v][u];
}
q5 zP=qf[i]+c;
double value=old+link[u][v]+bias[v]-h-c*Q3;
if(value+max(x,y)<=low)continue;
bool f=x>=y;
if((f?p.top:p.alt).qp+zP>qj)f=!f;
auto& a0=f?p.top:p.alt;if(a0.val<-1e80||a0.qp+zP>qj)continue;
value+=f?x:y;if(value<=low)continue;
int zr=count;while(zr&&pool[zr-1].val<value){if(zr<7)pool[zr]=pool[zr-1];zr--;}
pool[zr]={value,i,j,{{value,a0.qB,v,a0.qp+zP},u}};
if(count<7)count++;
if(count==7)low=pool[6].val;
}
}
for(int d=0;d<count;d++){
auto& v=pool[d];auto e=v.e;
uint64_t key=p.key^Qo[e.pen]^Qo[e.e.qR];
int h=key&(size-1);
while(qt[h]==k&&board[who[h]].key!=key)h=(h+1)&(size-1);
if(qt[h]!=k){
qt[h]=k;who[h]=board.size();
board.push_back({e,{nil,n},key,index,v.i,v.j});
}else{
auto& g=board[who[h]];
if(e.e.val>g.x.e.val){
if(e.e.qR!=g.x.e.qR)g.y=g.x;
g.x=e;
}else if(e.e.qR!=g.x.e.qR&&e.e.val>g.y.e.val)g.y=e;
}
}
}
if(board.empty())return;
if(int(board.size())>goal){
nth_element(board.begin(),board.begin()+goal,board.end(),[](auto&a,auto&b){return a.x.e.val>b.x.e.val;});board.resize(goal);
}
zp.resize(board.size());
for(int i=0;i<int(board.size());i++){
auto& b=board[i];auto& r=zp[i];
r=qu[b.qr];r.z5[b.a]=nx[r.z5[b.a]];r.z5[b.b]=nx[r.z5[b.b]];r.key=b.key;
auto store=[&](Pair q){
End e=q.e;
if(e.val>-1e80){int qB=hist.size();hist.push_back({e.qB,q.pen});hist.push_back({qB,e.qR});e.qB=qB+1;}
return e;
};
r.top=store(b.x);r.alt=store(b.y);
}
qu.swap(zp);
}
for(auto e:{qu[0].top,qu[0].alt})if(e.val>-1e80){
qC qb;for(int k=e.qB;k>=0;k=hist[k].qB)qb.push_back(hist[k].u);
if(!rev)reverse(qb.begin(),qb.end());qP(qb);
}
return;
}
for(int k=0;k<n;k++){
if(qw()>qc)return;
buf.clear();
for(int s=0;s<int(qu.size());s++){
const auto& p=qu[s];auto a=p.z5;
int zA=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z4[a[i]]<=k){
if(zA!=-1||z4[a[i]]<k){zA=-2;break;}
zA=i;
}
if(zA==-2)continue;
for(int i=zA<0?0:zA;i<(zA<0?m:zA+1);i++){
int u=a[i];if(u==n||z9[u]>k)continue;
bool ok=true;
for(int v:(rev?zW[u]:pre[u]))if(Qc[a[id[v]]]>=Qc[v]){ok=false;break;}
if(!ok)continue;
q5 c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qp+c<=qj?p.top.val+link[p.top.qR][u]:-1e90;
double y=p.alt.qp+c<=qj?p.alt.val+link[p.alt.qR][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Q3+bias[u]-hold,q.qB,u,q.qp+c};
uint64_t key=p.key^Qo[u];
int h=key&(size-1);
while(qt[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qt[h]!=k){
qt[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qx){
nth_element(buf.begin(),buf.begin()+qx,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qx);
}
zp.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zp[j];
t=qu[b.src];t.key=b.key;t.z5[b.i]=nx[t.z5[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qB,e->qR});e->qB=hist.size()-1;
}
}
qu.swap(zp);
}
for(auto e:{qu[0].top,qu[0].alt})if(e.val>-1e80){
qC qb;
for(int k=e.qB;k>=0;k=hist[k].qB)qb.push_back(hist[k].u);
if(!rev)reverse(qb.begin(),qb.end());
qP(qb);
}
}
bool QI(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qW(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qf<=qj;
if(smallProblem())return true;
qC qr=cover();
qC qd(n,-1),zl;
for(int u=0;u<n;++u){
if(qr[u]<0) zl.push_back(u);
else qd[qr[u]]=u;
}
if(zl.size()==1)return qa.qf<=qj;
if(zl.size()==3&&weave(zl,qd))return true;
int z6=0;
for(int u=0;u<n;u++)z6+=Hi[u]-Lo[u];
if(zl.size()>=4&&int(zl.size())<=min(96,max(24,n/6))&&z6>60*n){
int m=zl.size();
int qx=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qw()<1.6;z++){
braid(zl,qd,z?qx:qx/3,z==2?1.1:1.,m>=8&&m<=20?(z?2.78:1.16):2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zl.size()==2){
qC ze[2];
for(int s=0;s<2;++s)
for(int u=zl[s];u>=0;u=qd[u]) ze[s].push_back(u);
Qt(ze[0],ze[1],min(zL*.65,qw()+.25),22);
}
if(zm)return false;
qC Qb(n);
for(int k=0;k<n;++k) Qb[topo[k]]=k;
for(int mode=0;mode<14&&qw()<zL*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qr;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?zW[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?Qb[p]<Qb[old]:Qb[p]>Qb[old])) old=p;
}
}
bool unique=false;
qC qb=contract(forest,back,unique);
for(int i=0;i<n;++i) Qb[qb[i]]=i;
Sol v=eval(qb);
qP(qb);
if(v.qf==qj&&unique)return true;
if(v.qf>qj){
qP(qW(qb,back,0));
qP(qW(qb,!back,0));
}
if(qa.qf<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zS(zx[x],zx[y])>0;});
qP(qW(ql,false,0));
qP(qW(ql,true,0));
return false;
}
bool Qr=false;
qC matching(double qm,double z1,double noise,double qc,const vector<qC>& pieces={}){
const bool q2=!pieces.empty();
int m=q2?int(pieces.size()):n+1;
auto expand=[&](const qC& qd){
qC qb;
qb.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q2) qb.push_back(u);
else qb.insert(qb.end(),pieces[u].begin(),pieces[u].end());
}
return qb;
};
vector<double> costs(m*m);
auto qp=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qp(u,v)=1e10;continue;}
if(q2){
Link e=zo[pieces[u].back()][pieces[v].front()];
qp(u,v)=rho*e.zv-e.qq/qm;
continue;
}
double w=rho*zo[u][v].zv-zo[u][v].qq/qm;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z1*max(0LL,-zS(zx[u],zx[v]))*zn;
}
qp(u,v)=w+noise*Qd()/n;
}
vector<int> zV(m,-1),qd(m,-1),qB(m);
vector<double> zi(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zu=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zI=-1;
double QK=0;
while (u!=-1){
double zd=u==QH?0:QK-qp(u,qd[u])+zi[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qp(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qB[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zV[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zu+1e-12)return false;
QK=qF[v];
done[v]=1;
zI=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qF[j]-QK;
while (zI>=0){
u=qB[zI];
zV[zI]=u;
swap(qd[u],zI);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qw()>=qc)return{};
if(!augment(row))return{};
}
if(zm&&z1==0&&noise==0&&qm==Q+qa.qe.qq){
double internal=0;
if(q2) for(auto& qb:pieces) for(int i=1;i<int(qb.size());++i){
Link e=zo[qb[i-1]][qb[i]];
internal+=rho*e.zv-e.qq/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Zb=[&](auto&& dfs,int Qy)->void{
if(qw()>=qc||Qy>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qp(i,qd[i]);
double Q4=log(qm)-1.+Q/qm-sum-z8.qf*zn;
if(Q4<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qy> Ql;
for(int i=0;i<m;++i) if(!Ql[i]){
int size=0;
vector<int> zP;
for(int u=i;!Ql[u];u=qd[u]){
Ql.set(u);
++size;
if(!locked[qd[u]]) zP.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q4);
qP(expand(qd));
return;
}
if(zP.empty())return;
if(cycle.empty()||zP.size()<cycle.size()) cycle=move(zP);
}
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zi;
int QN=0;
for(int u:cycle){
if(qw()>=qc||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zu=qp(u,v)-zi[v]+Q4-qa.za();
if(augment(u,zu)) dfs(dfs,Qy+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zi=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Zb(Zb,0);
if(complete&&!q2&&leafBound<=qa.za()+1e-11)
Qr=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> Qa(m,-1);
int zj=0;
for(int i=0;i<m;++i) if(Qa[i]<0){
for(int j=i;Qa[j]<0;j=qd[j]) Qa[j]=zj;
++zj;
}
priority_queue<Join> Q6;
auto qS=[&](int u,int v){
if(Qa[u]==Qa[v])return;
int x=qd[u],y=qd[v];
Q6.push({qp(u,y)+qp(v,x)-qp(u,x)-qp(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qS(u,v);
while (zj>1){
if(qw()>=qc||Q6.empty())return{};
auto [loss,u,v,x,y]=Q6.top();
Q6.pop();
if(Qa[u]==Qa[v]||qd[u]!=x||qd[v]!=y)continue;
int old=Qa[v];
for(int& id:Qa) if(id==old) id=Qa[u];
swap(qd[u],qd[v]);
--zj;
for(int i=0;i<m;++i){ qS(u,i);qS(v,i); }
}
return expand(qd);
}
void zM(double qc){
if(n<12)return;
vector<double> Qb(n);
qC cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qw()<qc;++iter){
double qm=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zs(min(n,120)));
int center=zs(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zo[u][v].qq/qm-rho*zo[u][v].zv);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=Qd();
switch (iter%4){
case 0: z+=3.*zR(u,v);break;
case 1: z-=2.*max({zR(u,pivot),zR(pivot,u),zR(v,pivot),zR(pivot,v)});break;
case 2: z+=zR(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
Qb[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return Qb[a]<Qb[b];});
bitset<qy> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qC> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qP(matching(qm,0.,0.,min(qc,qw()+.014),QP));
}
}
struct Node{
q5 zD,zZ;
int begin,end;
};
struct Edge{
int u,to;
q5 qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qf<=qj&&upperLog<=qa.za()+1e-11;
}
void zg(vector<Node>& qZ,vector<Edge>& qe,double qc,bool qO=false,bool full=false){
auto QM=[&](const qC& zB,q5=INF){
if(qO) qP(qC(zB.rbegin(),zB.rend()));
else qP(zB);
};
int end=qZ.size()-1;
qZ[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qG=qZ[i];
int qP=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qe[j];
if(qZ[x.to].zZ==INF)continue;
x.qI+=qZ[x.to].zZ;
qG.zZ=min(qG.zZ,x.qI);
qe[qP++]=x;
}
qG.end=qP;
for(int j=qG.begin;j<qG.end;++j) qe[j].qI-=qG.zZ;
}
if(qZ[0].zZ>=INF)return;
const q5 Qn=qj-zh-qZ[0].zZ;
qC qb;
qb.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qI) ++e;
qb.push_back(qe[e].u);
i=qe[e].to;
}
QM(qb,qj-Qn);
if(Qn<0)return;
vector<q5> QG(qZ.size(),INF);
QG[0]=0;
int z7=0;
for(int i=0;i<end;++i){
auto& qG=qZ[i];
int begin=qG.begin;
qG.begin=z7;
if(QG[i]<=Qn) for(int j=begin;j<qG.end;++j){
Edge x=qe[j];
q5 qp=QG[i]+x.qI;
if(qp>Qn)continue;
QG[x.to]=min(QG[x.to],qp);
qe[z7++]=x;
}
qG.end=z7;
}
qe.resize(z7);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
q5 lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qq);
auto zH=[&](int u,int v){
if(qO) swap(u,v);
return zo[u][v].qq/qm-rho*zo[u][v].zv;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qw()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qw()>=qc)return;
const auto& qG=qZ[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zH(x.u,qe[p].u));
x.value=qk-lambda*zn*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
q5 zQ=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qG=qZ[i];
int Qq=qG.begin;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zH(prevJob,qe[p].u);
if(d>qk){qk=d;Qq=p;}
}
const auto& x=qe[Qq];
zQ+=x.qI;
qq+=zH(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
q5 left=Qn;
qb.clear();
int qR=n;
for(int i=0;i!=end;){
const Node& qG=qZ[i];
int Qq=-1;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zH(qR,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
Qq=p;
}
}
auto& x=qe[Qq];
qb.push_back(x.u);
left-=x.qI;
qR=x.u;
i=x.to;
}
QM(qb,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qq
+zn*(double(Qn)-qj-lambda*zQ+(lambda-1)*Qn);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qn&&(lambda==1||zQ==Qn) &&
qm!=max(1,Q+qa.qe.qq)&&pass<4){
qm=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Qn){
lo=lambda; lowGain=qq; lowCost=zQ;
} else{
hi=lambda; highGain=qq; highCost=zQ;
if(lambda==1||zQ==Qn)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qw()>=qc||Qn==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qj-Qn)*zn;
double zI=qa.za()-q0;
struct Label{ double zH; q5 money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qb.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qB,q5 cash,double qM)->void{
if((++calls&2047)==0&&(qw()>=qc||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qM>zI+1e-12){
QM(qb);
zI=qa.za()-q0;
}
return;
}
pair<double,int> Qe[64];
int count=0;
for(int p=qZ[qG].begin;p<qZ[qG].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zH(qB,x.u)+x.value;
if(qM+value+(lambda-1)*cash*zn<=zI+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&Qe[j-1].first<value){
Qe[j]=Qe[j-1];
--j;
}
Qe[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=Qe[k].second;
const Edge& x=qe[p];
q5 rest=cash-x.qI;
double zJ=qM+zH(qB,x.u)-x.qI*zn;
bool dominated=false;
int *link=&first[p],Ql=0;
while (*link>=0&&Ql++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zH>=zJ){dominated=true;break;}
if(z.money<=rest&&z.zH<=zJ) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zJ,rest,first[p]});
first[p]=int(labels.size())-1;
qb.push_back(x.u);
go(go,x.to,x.u,rest,zJ);
qb.pop_back();
}
};
explore(explore,0,n,Qn,0.);
}
void QB(double qc){
using Set=bitset<qy>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qx=0;
for(int u=0;u<n;++u) qx+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qx);
}
if(peak>32&&n>20){
qC qr=cover();
if(count(qr.begin(),qr.end(),-1)>4)return;
}
struct Prefix{ Set z7; uint64_t key; };
uint64_t hashes[qy];
uint64_t zw=913187;
for(int u=0;u<n;++u){
zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;
hashes[u]=zw;
}
vector<Prefix> qu(1),zp;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qt(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qC qN;
int z4=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++z4;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zp.clear();
int QT=qZ.size();
for(const auto& p:qu){
if((zd&255)==0&&(qw()>qc||qe.size()>680000||qZ.size()>240000))return;
qZ[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z4;++j) if(!p.z7[qN[j]]){
if(forced>=0){ forced=-2;break; }
forced=qN[j];
}
int branches=0;
if(forced!=-2) for(int u:qN){
if(forced>=0&&Hi[u]>k)break;
if(p.z7[u]||(q3[u]&~p.z7).any())continue;
if(++branches>30)return;
Set add=p.z7;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qt[h]==k&&zp[table[h]].z7!=add) h=(h+1)&65535;
if(qt[h]!=k){
if(zp.size()>=25000)return;
qt[h]=k;
table[h]=int(zp.size());
zp.push_back({add,key});
qZ.push_back({qZ[zd].zD+zx[u].zD,INF,0,0});
}
qe.push_back({u,QT+table[h],qZ[zd].zD*zx[u].z1,0});
}
qZ[zd].end=int(qe.size());
++zd;
}
if(zp.empty())return;
qu.swap(zp);
}
if(qw()<qc&&qu.size()==1) zg(qZ,qe,qc,false,true);
}
struct zF{
int Q2,Q8,QL,end;
};
struct zO{
qC qJ;
int zr[qy];
zE zf[qy];
Sol value;
double qA=0;
q5 Qn;
explicit zO(qC zB):qJ(move(zB)),value(eval(qJ)),Qn(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qJ[k];
zr[u]=k;
zf[k+1]=zf[k]+zx[u];
}
}
int at(int i) const{ return i>=0&&i<n?qJ[i]:n; }
bool Za(zF m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qJ[i];
if(i+d-b>Hi[u])return false;
for(int v:zW[u]) if(zr[v]>=b&&zr[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qJ[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zr[v]>=b&&zr[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qJ[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qJ[k]])return false;
}
return true;
}
double test(zF m,double qn,Sol& qY,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qi&&(a+d-b>Hi[qJ[a]]||a<Lo[qJ[c]]))return qn;
q5 Qj=0;
if(!zm){
zE left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qj=zS(left,middle+right)+zS(middle,right);
}
q5 qf=value.qf+Qj;
if(qf>Qn)return qn;
int z5=at(a-1),tail=at(d),x=qJ[a],y=qJ[b-1],u=qJ[c],v=qJ[d-1];
Link zz=zo[z5][u]+zo[y][tail]-zo[z5][x]-zo[v][tail];
if(b==c) zz=zz+zo[v][x]-zo[y][u];
else{
int f=qJ[b],l=qJ[c-1];
zz=zz+zo[v][f]+zo[l][x]-zo[y][f]-zo[l][u];
}
double charge=Qj*zn+rho*zz.zv;
if(qf>qj||value.qf>qj)
charge+=qA*zn*(max(0LL,qf-qj)-max(0LL,value.qf-qj));
int zd=Q+value.qe.qq;
double gainChange=0;
if(zz.qq){
if(zd>0&&zd+zz.qq>0){
double r=double(zz.qq)/zd;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zz.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QJ&&!Za(m)))return qn;
qY={qf,value.qe+zz};
return deltaScore;
}
void apply(zF m,Sol qY){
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
if(value.beats(qa)||value.qf<z8.qf) qP(qJ);
}
void z0(double qc,int sweeps){
Qn=max(qj,value.qf);
qA=value.qf>qj?1e9:0;
qC anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qw()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zs(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qw()>=qc)return;
double qn=1e-13;
Sol qY;
zF qk{};
auto consider=[&](zF m){
Sol zJ;
double d=test(m,qn,zJ);
if(d>qn){
qn=d;
qk=m;
qY=zJ;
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
if(qk.end){
apply(qk,qY);
Qn=max(qj,value.qf);
}
}
}
}
};
vector<int> outE[qy],inE[qy];
void QR(){
int z6=0;for(int i=0;i<n;i++)z6+=Hi[i]-Lo[i];
pr=z6>=70*n&&n>50&&qw()<1.14;
if(pr&&!zm&&qj>=z8.qf&&qj-z8.qf<=qj/82)
QY=clamp(.047*qj/(qj-z8.qf+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qf<=qj)qm=max(qm*.8,double(Q+qa.qe.qq));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zS(zx[i],zx[j])>0;});
int loc[qy];
zE cum[qy];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zx[s[i]];}
static float ql[qy][qy];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zo[i][j].zv-zo[i][j].qq/qm;
if(!zm){
zE p=zx[i]+zx[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zS(zx[s[k]],p)>0) l=k+1;
else h=k;
}
q5 d=zS(zx[s[a]],cum[l]-cum[a+1])+zS(cum[b]-cum[l],zx[s[b]]);
if(loc[i]>loc[j])d+=zS(zx[j],zx[i]);
z+=d*zn*.95*QY;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},zm?.34:.64,15,qw()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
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
zF propose(const zO& qb){
int i=zs(n),j=0;
unsigned kind=zs(16);
if(kind<8){
int u=qb.qJ[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int Qb=min(zs(wanted.size()),zs(wanted.size()));
j=qb.zr[wanted[Qb]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zs(kind>=6?min(33,n):7);
if(zs(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zs(n);
else{
int qE=min(n,kind<11?13:49);
j=i+zs(2*qE+1)-qE;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z6=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zs(min(z6/2,8));
int right=zs(2)?left:1+zs(min(z6-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zs(min(z6-1,12));
int k=zs(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QW(zO& r,double temp){
int i=zs(n);
int len=1;
if(zs(3)) len+=zs(min(n-i,zs(3)?4:14));
int e=i+len;
const qC& qJ=r.qJ;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qJ[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zr[p]<i) lo=max(lo,r.zr[p]+1);
for(int s:zW[u]) if(r.zr[s]>=e) hi=min(hi,r.zr[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qJ[i],y=qJ[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zR=[&](int a,int b){
return zo[a][b].qq*slope-zo[a][b].zv*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zE load=r.zf[e]-r.zf[i];
double q9[qy];
q5 spare=r.Qn-r.value.qf;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qJ[j];
if(Hi[u]<j+len){lo=j+1;break;}
q5 qp=zS(r.zf[i]-r.zf[j],load);
q9[j]=qp<=spare?insert(r.at(j-1),u)-qp*zn:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qJ[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
q5 qp=zS(load,r.zf[j+len]-r.zf[e]);
q9[j]=qp<=spare?insert(u,r.at(j+len))-qp*zn:-1e80;
qk=max(qk,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qk) sum+=exp((q9[j]-qk)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,Qd()*sum)-q9;
if(j==i||j>hi)return;
zF m=j<i?zF{j,i,i,e}:zF{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zG(qC a,qC b,bool qh,double qc){
if(a==b||qw()>=qc)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qy],ib[qy];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qu(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qy]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qw()>=qc)return;
int q0=qZ.size();
qd.clear();
for(auto Q9:qu){
int x=Q9.x,y=Q9.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zr=qh?n-1-k:k;
if(zr<Lo[u]||zr>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zE q4=zx[u];
if(qh) swap(q4.zD,q4.z1);
if(index[i]<q0){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zD+q4.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zD*q4.z1,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qu.swap(qd);
}
zg(qZ,qe,qc,qh);
}
void bridge(zO& r,double temp){
int k=zs(n),u=r.qJ[k];
bool qh=zs(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zs(adj.size()),zs(adj.size()))],j=r.zr[v];
if(qh) swap(k,j);
if(j==k+1)return;
zF qk{};
Sol pick;
double zL=temp*log(Qd());
auto qS=[&](zF m){
Sol val;
double d=r.test(m,zL,val);
if(d>zL){zL=d;qk=m;pick=val;}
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
void Zd(zO& qV,double qc,int qo){
double begin=qw();
if(qc<=begin)return;
bool qX=!zm&&z8.qf>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zm&&qi) heat*=.48;
if(!zm&&qi&&!qo) heat=.094/n;
if(!qX&&!zm&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qV.qJ;
qV.Qn=qX&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qw()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zm?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qX){
qC qa=ans;
zG(qa,qV.qJ,qo&1,min(qc,qw()+.006));
zG(checkpoint,qV.qJ,!(qo&1),min(qc,qw()+.006));
checkpoint=qV.qJ;
nextJoin+=.16;
}
qV.qA=5+200*t*t*t;
if(t>.83&&qV.value.qf>qj) qV=zO(ans);
if(t>.83) qV.Qn=qj;
if(!qX&&!zm){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QW(qV,temp*.92);
}
for(int q4=0,zC=qX||zm?1024:448;q4<zC;++q4){
zF move=propose(qV);
if(!move.end)continue;
Sol qY;
double zu=temp*log(Qd());
if(qV.test(move,zu,qY)>zu) qV.apply(move,qY);
}
}
}
qC Qs(qC ref,int qE,int qx,bool qO,double z1,
double bias,double qc,bool zU=false){
using zN=uint64_t;
if(qw()>=qc||int(ref.size())!=n)return{};
if(qO) reverse(ref.begin(),ref.end());
int loc[qy],rel[qy],z4[qy];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qE,qO?n-1-Hi[u]:Lo[u]);
z4[u]=min(i+qE,qO?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qO?zo[v][u]:zo[u][v];
return n*(e.qq/qm-rho*e.zv);
};
double row[qy]={},col[qy]={};
for(int q4=0;q4<4&&bias>0;++q4){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qE-1);
int right=a==n?n:min(n,loc[a]+2*qE+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q4&1)?b:a,v=(q4&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(z4[u]<n-1)continue; }
else if(rel[u]+1>z4[v]||z4[u]+1<rel[v] ||
(qO?q3[v][u]:q3[u][v]))continue;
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
struct Zg{int u,zc;};
struct End{double qM;int u,zc;};
struct Group{zN qD;End qk,qv;};
vector<Zg> history;
history.reserve(2*qx*n);
vector<Group> qH,qd;
const End empty{-1e80,n,-1};
qH.push_back({(zN(1)<<qE)-1,{0,n,-1},empty});
int size=1;
while (size<qx*(4*qE+8)) size*=2;
vector<int> Q1(size,-1),qt(size,-1);
vector<zN> keys(size);
qd.reserve(qx*(qE+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zX;
int Qh=0;
if(zU){
qZ.reserve(n*qx+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qx*4));
list.reserve(qx*(qE+2));
zX.resize(qx*(qE+2)+1);
}
const double Q3=(qO?-1.:1.)*n*z1*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qw()>=qc)return{};
int left=k-qE,right=min(n-1,k+qE);
zN need[64]={},zk[64]={},released=0;
zN full=(zN(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zN(1)<<p;
zk[max(0,z4[u]-k)]|=zN(1)<<p;
for(int a:(qO?zW[u]:pre[u]))
if(loc[a]>=left) need[p]|=zN(1)<<(loc[a]-left);
}
for(int d=1;d<=qE;++d) zk[d]|=zk[d-1];
qd.clear();
list.clear();
for(const Group& g:qH){
zN z3=full&~g.qD;
zN qz=z3&released;
if(!(g.qD&1)) qz&=1;
for(int d=0;d<qE&&qz;++d){
zN Qp=z3&zk[d];
if(__builtin_popcountll(Qp)>=d+1){qz&=Qp;break;}
}
if(!qz)continue;
const double* a=&q2[g.qk.u*(n+1)];
const double* b=&q2[g.qv.u*(n+1)];
zE crossed;
while (qz){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zN bit=zN(1)<<p;
z3^=bit;
if(qz&bit){
qz^=bit;
if(!(need[p]&~g.qD)){
double s=g.qk.qM+a[u],t=g.qv.qM+b[u];
double value=max(s,t)-Q3*zS(crossed,zx[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qv.zc};
zN zb=(g.qD|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qt[h]==k&&qd[Q1[h]].qD!=zb) h=(h+1)&(size-1);
if(qt[h]!=k){
qt[h]=k;
keys[h]=zb;
Q1[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[Q1[h]];
if(end.qM>e.qk.qM){e.qv=e.qk;e.qk=end;}
else if(end.qM>e.qv.qM) e.qv=end;
}
if(zU) list.push_back({Qh+int(&g-qH.data()),u,Q1[h]});
}
}
crossed=crossed+zx[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qx){
nth_element(qd.begin(),qd.begin()+qx,qd.end(),
[](const Group& a,const Group& b){return a.qk.qM>b.qk.qM;});
if(zU){
zN Qi=(zN(1)<<qE)-1;
for(int i=qx;i<int(qd.size());++i) if(qd[i].qD==Qi){
swap(qd[i],qd[qx-1]);
break;
}
}
qd.resize(qx);
}
if(zU){
int q0=qZ.size();
qZ.resize(q0+qd.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qd.size());++i){
zN key=qd[i].qD;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qt[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qt[h]!=k)return{};
zX[Q1[h]]=q0+i;
}
int it=0;
for(int j=Qh;j<q0;++j){
Node& qG=qZ[j];
qG.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.zb];
if(to<0)continue;
int u=x.u;
zE q4=zx[u];
if(qO) swap(q4.zD,q4.z1);
qZ[to].zD=qG.zD+q4.zD;
qe.push_back({u,to,qG.zD*q4.z1,0});
}
qG.end=qe.size();
}
Qh=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qv.qM>-1e75) save(g.qv);
}
qH.swap(qd);
}
qC qb;
for(int i=qH[0].qk.zc;i>=0;i=history[i].zc) qb.push_back(history[i].u);
if(!qO) reverse(qb.begin(),qb.end());
qP(qb);
if(zU&&qw()<qc) zg(qZ,qe,qc,qO);
return qb;
}
void bandSearch(qC zd,int w,double qc){
if(qw()>=qc||zd.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qy],qK[qy];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qw()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qD=0;
for(int p:pre[u]) if(where[p]>=left) qD|=1<<(where[p]-left);
qK[j-left]=qD;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qz=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qz|=1u<<(i-left);
}
for(int qD:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
q5 zD=qZ[id].zD;
unsigned q1=(qD&1)?qz&~qD:qz&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qK[j]&~qD)continue;
int u=zd[left+j],zb=(qD|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=qZ.size();
qZ.push_back({zD+zx[u].zD,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zD*zx[u].z1,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(qZ,qe,qc);
}
void remix(const qC& qb,double qc,int Qw){
qC ze[2];
int run=1+zs(6),QS=0;
for(int u:qb){
if(!zs(run)) QS^=1;
ze[QS].push_back(u);
}
Qt(ze[0],ze[1],qc,Qw);
}
void rescue(double qc){
for(int k=0;k<90&&qw()<qc&&qa.qf>qj;++k){
bool back=k%2,unique;
auto& qZ=back?pre:zW;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zs(i+1)]);
}
qC qb=contract(cover(back),back,unique);
qP(qb);
if(qa.qf>qj) qP(qW(qb,back,0));
}
for(int it=0;qa.qf>qj&&qw()<qc;++it){
if(!q7.empty()){
zO work(q7);
work.z0(min(qc,qw()+.08),12);
if(qa.qf>qj) bandSearch(q7,4,qc);
if(qa.qf>qj&&qw()<qc)
Qs(q7,14+it%3*5,160,it%2,1e11,0.,min(qc,qw()+.25),true);
if(qa.qf<=qj)return;
for(int t=0;t<4&&qw()<qc;++t) remix(q7,qc,0);
}
if(qa.qf<=qj)return;
qC qr(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?zW[u]:pre[u];
if(!q1.empty()) qr[u]=q1[zs(q1.size())];
}
qC qb=contract(qr,back,unique);
qP(qb);
for(int dir=0;dir<2;++dir){
qC qY=qW(qb,dir,0);
qP(qY);
if(qa.qf<=qj)return;
if(!qY.empty()&&qw()<qc){
zO repair(qY);
repair.z0(min(qc,qw()+.04),8);
}
}
}
}
qC bundles(const qC& Qi,double jitter,bool inverse){
struct Block{
qC qb;
int rel,z4;
double center;
bitset<qy> in,qB,qd;
};
vector<Block> q8(n);
int zV[qy],Qu[qy];
for(int k=0;k<n;++k){
int u=Qi[k];
zV[u]=u;
Qu[u]=k;
auto& b=q8[u];
b.qb={u};
b.rel=Lo[u];b.z4=Hi[u];
b.qB=q3[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qv=[&](int u,int v){
return n*(zo[u][v].qq/max(1.,Q+88000.*(n-1))-zo[u][v].zv*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qM=Qv(u,v);
double row=out[0]==v&&out.size()>1?Qv(u,out[1]):Qv(u,out[0]);
double col=in[0]==u&&in.size()>1?Qv(in[1],v):Qv(in[0],v);
double zz=qM-.5*(row+col);
double zK=zz+.27*qM+jitter*(Qd()-.5);
zK-=.12*abs(Qu[u]-Qu[v])/n;
if(zK>.034) bids.emplace_back(-zK,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qb.size(),sz=len+y.qb.size();
if(sz>30||x.qb.back()!=u||y.qb.front()!=v||(x.qB&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qB|y.qB)&~all;
auto zW=(x.qd|y.qd)&~all;
if((pre&zW).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.z4,y.z4-len,n-sz-int(zW.count())});
if(lo>hi)continue;
for(int z:y.qb) zV[z]=a;
x.qb.insert(x.qb.end(),y.qb.begin(),y.qb.end());
x.rel=lo;x.z4=hi;x.in=all;x.qB=pre;x.qd=zW;
x.center+=y.center;
y.qb.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qb.empty())continue;
double k=b.center/b.qb.size();
double place=.75*k+.25*(b.rel+b.z4+b.qb.size()-1)*.5;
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
void Zh(double stop,double heat){
if(n<6||qw()>=stop)return;
double begin=qw();
int tries=0;
static int ban[qy][qy];
static int qt=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qy]={},in[qy]={};
auto w=[&](int u,int v){
Link z=zo[u][v];return z.qq*denom-z.zv*rho;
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
int z6=0; for(int i=0;i<n;i++)z6+=Hi[i]-Lo[i];
bool narrow=z6<n*100;
double qm=heat/n;
int Ql[qy]={},Zf=0;
qC qH=ans;
double qB=qa.za();
static float qp[qy][qy];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qp[i][j]=w(i,j);
static float qs[qy][qy];
vector<pair<int,int>> touched;
auto zC=[&](const qC& a){
double p=0;for(int j=1;j<n;j++)p+=qs[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qs[u][v]=0;qp[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qH[k-1],v=qH[k];
if(!qs[u][v])touched.push_back({u,v});
qs[u][v]+=.064/n;qp[u][v]=w(u,v)-qs[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zY=0,q6=6;
zO QE(ans);
double QC=0;
while(qw()<stop){
double rent=0;
if(QY>1){
qB=QE.value.za()-QC;
rent=(QY-1)*zn*clamp(6.2*(stop-qw())/(stop-begin)-.54,0.,1.);
}
zO r=QE;
double z2=QC,Qf=0;
qC branch;
double zT=-1e90;
double zy=qa.za();
++tries;++qt;
int op=0;
double ticket=Qd()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qy=4+zs(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zs(2);
double zt=qm*(.3+Qd())*(1.25-.82*(qw()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zs(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zr[list[zs(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qy);
cut=zs(n+1-l);
if(zs(2))cut+=l;
}
for(int z=op==1?2+zs(14):0;z>0;--z){
int k=1+zs(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qn=qj+qj/800;
r.qA=3;
if(QY>1||(!narrow&&zs(8))){
struct Zc{
zO r;
int Qp;
double qA;
};
struct Pick{
zF m;Sol v;
int qd,who,u,vv;
double qM,tax;
};
vector<Zc> qu,QD;
qu.reserve(10);QD.reserve(10);
qu.push_back({QE,cut,QC});
double QX=.81+.14*Qd();
int Qm=4+zs(4);
static int Qg[qy][qy];
for(int z=0;z<min(Qy,17)&&qw()<stop;z++){
Pick top[10];int num=0;
double qn=qB-.24/n;
for(int j=0;j<int(qu.size());j++){
auto& qG=qu[j];auto& p=qG.r;
int k=qG.Qp;
Qg[p.at(k-1)][p.at(k)]=qt;
double zd=p.value.za()-qG.qA;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qJ[a]]||Lo[p.qJ[b]]>a)return;
int l=p.at(a-1),x=p.qJ[a],m=p.qJ[b-1],y=p.qJ[b],h=p.qJ[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qg[u][v]==qt)return;
q5 Qj=mode==0?0:zS(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qf+Qj>qj)return;
double q=zd+qp[l][y]+qp[m][t]+qp[h][x]-qp[l][x]-qp[m][y]-qp[h][t]-Qj*zn;
double val=q+QX*loss(u,v)-rent*(p.value.qf+Qj-QE.value.qf);
if(val+.3*zt<=qn)return;
val+=.3*zt*Qd();
if(val<=qn)return;
int zr=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zr=r;break;}
if(zr<num&&val<=top[zr].qM)return;
zF mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Za(mv))return;
tsol={p.value.qf+Qj,p.value.qe+zo[l][y]+zo[m][t]+zo[h][x]-zo[l][x]-zo[m][y]-zo[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qA+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t];
if(zr==num)num=min(num+1,Qm);
while(zr&&top[zr-1].qM<val){top[zr]=top[zr-1];zr--;}
top[zr]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qm)qn=top[num-1].qM;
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
if(k)for(int v:outE[p.qJ[k-1]]){
add(p.zr[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qJ[k]]){
add(1+p.zr[v],false);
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
int i=p.zr[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qJ[k]]){
int i=p.zr[u]+1;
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
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qu[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qM=p.v.za()-p.tax-rent*(p.v.qf-QE.value.qf);
if(qM>max(zT,qB-.16/n)){zT=qM;branch=row.qJ;Qf=p.tax;}
}
if(qa.za()>zy+1e-12)break;
qu.swap(QD);
}
}else
for(int t=0;t<Qy&&qw()<stop;t++){
zF qk{};
Sol qY;
double high=-1e9,zu=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zF QU{};
double bias=.019/n;
auto qS=[&](zF m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qt||ban[y][q]==qt)return;
double zz=qp[l][u]+qp[y][q]-qp[l][x]-qp[z][q];
if(b==c)zz+=qp[z][x]-qp[y][u];
else zz+=qp[z][r.qJ[b]]+qp[r.qJ[c-1]][x]-qp[y][r.qJ[b]]-qp[r.qJ[c-1]][u];
zE X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
q5 dc=zS(X,Y+Z)+zS(Y,Z);
q5 qf=r.value.qf+dc;
if(qf>r.Qn)return;
double qq=zz-zn*(dc+3*(max(0LL,qf-qj)-max(0LL,r.value.qf-qj)));
if(qq<=zu)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qt)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qJ[b]]==qt||ban[r.qJ[c-1]][x]==qt)return;
check(z,r.qJ[b],a+d-c);check(r.qJ[c-1],x,a+d-b);
}
double ql=qq+min(floorGap,weak)*credit+zt*Qd();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qv;qv=zc;zc=ql;QU=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zs(3)?4:9;
auto scan=[&](int i){
if(i==cut||Ql[i]==Zf)return;
Ql[i]=Zf;zc=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int z5=r.at(a-1),tail=r.at(b);
int x=r.qJ[a],y=r.qJ[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qJ[b+k-1]]>a+k-1)break;
qS({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[z5]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qJ[a-k]]<b-k)break;
qS({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qJ[a+k]]>a)continue;
qS({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qJ[b-k-1]]<b-1)continue;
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
if(zc>-1e8){
double merit=zc+min(bias,.23*(zc-qv+(close?0:zc-third)));
if(merit>high){
high=merit;qk=QU;qY=ins;qd=send;
zu=max(zu,high-bias-floorGap*credit-zt);
}
}
};
++Zf;
int rad=narrow?17:close?7:zs(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qJ[cut-1]]){scan(r.zr[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qJ[cut]]){scan(r.zr[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q2,qk.Q8,qk.QL,qk.end})ban[r.at(k-1)][r.at(k)]=qt;
auto [a,b,c,d]=qk;
auto qA=[&](int k){return qs[r.at(k-1)][r.at(k)];};
z2-=qA(a)+qA(b)+qA(d)+(b==c?0:qA(c));
r.apply(qk,qY);
z2+=qA(a)+qA(a+d-c)+qA(d)+(b==c?0:qA(a+d-b));
if(qa.za()>zy+1e-12){break;}
if(t>=1&&r.value.qf<=qj&&r.value.za()-z2>zT&&r.value.za()-z2>qB-.175/n){
zT=r.value.za()-z2;Qf=z2;branch=r.qJ;
}
if(r.value.za()<zy-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zG(ans,r.qJ,zs(2),stop);
bool win=qa.za()>zy+1e-12;
if(win){zY=0;q6=max(6,q6-2);}
else if(++zY%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zT>qB?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qH=ans;QE=zO(ans);QC=zC(ans);qB=qa.za()-QC;
}else if(zT+Qf>zy-.86/n&&zT>qB+drift*log(Qd())){
qH=move(branch);qB=zT;QC=Qf;QE=zO(qH);
}
if(zY&&zY%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zs(n-1),u=qH[j-1],v=qH[j];
double s=(.04/n+loss(u,v))/(1+30*n*qs[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zC(qH);qB=QE.value.za()-QC;
}
}
reset();
}
void search(){
if(QI()){Qr=true;return;}
const double hard=zL-.015;
double qg=min(hard,max(qw()+.75,zL*.35));
if(!qi) QB(min(hard*.2,qw()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qg=hard-.02;
if(range>=n*95&&(qi||zm))qg=min(qg,qw()+.61);
if(qa.qf>qj) rescue(hard);
if(qa.qf>qj||qw()>=qg)return;
QR();
if(qi){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qg*.28));
if(zm){
for(int t=0;t<3&&!Qr&&qw()<qg*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qP(matching(denom,0.,0.,min(qg*.30,qw()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qr)return;
zO Ze(ans);
Ze.z0(min(qg,qw()+.14),16);
if(zm&&qi) zM(min(qg,qw()+.65));
int z6=0;
for(int u=0;u<n;++u) z6+=Hi[u]-Lo[u];
bool zT=!qi&&z6<75*n;
qC Qk=q7;
if(!qi&&z8.qf<qj-qj/200){
for(int q4=0;q4<4&&qw()<qg*.13;++q4){
qC qb=bundles(q4<2?q7:ans,.02+q4*.019,q4%2);
if(eval(qb).qf>qj)continue;
zO zw(qb);
qP(qb);
zw.z0(min(qg,qw()+.023),5);
zG(ans,zw.qJ,q4%2,min(qg,qw()+.012));
}
}
double QZ=qa.za();
int zY=0;
for(int qo=0;qw()<qg;++qo){
if(qa.za()>QZ+1e-8){QZ=qa.za();zY=0;}
else ++zY;
if(zY>=5&&qw()>.94&&(n<=68||z6<=9*n))break;
bool qX=!zm&&z8.qf>=qj-qj/200;
if(zT&&!qX&&qw()<qg){
int w=qo%3==0?15:qo%3==1?10:22;
int Qm=min(qo%3==0?620:470,148000/n);
qC zw=Qs(ans,w,Qm,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qg,qw()+.50),true);
if(eval(zw).qf<=qj){
zO tune(zw);
tune.z0(min(qg,qw()+.03),5);
}
}
if(!qi&&qw()<qg){
int w=qX?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qg,qw()+(qX?.25:.12)));
}
if(qX&&!qi&&qw()<qg){
int qE=qo%3==0?14:qo%3==1?21:10;
int qx=min(520,106000/n);
Qs(qo%3==0?q7:ans,qE,qx,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qg,qw()+.49),true);
}
if(qo&&!qi){
double qc=min(qg,qw()+.035);
for(int k=0;k<3&&qw()<qc;++k) remix(ans,qc,qX?10:2);
}
if(zm&&qi&&qo) zM(min(qg,qw()+.15));
qC old=ans;
qC qb=ans;
if(qo%4==2&&(qX||qi||qo>4)){
qC qv=(!qX&&!qi)?
bundles(q7,.1,zs(2)):qW(q7,zs(2),.6+Qd()*2.);
Sol v=eval(qv);
if(v.qf<=qj){
qP(qv);
qb=move(qv);
} else if(qX) qb=q7;
}
if(qo&&qi&&qo%3==1){
qC qv=matching(max(1,Q+qa.qe.qq),zm?0.:5.,.02*Qd(),min(qg,qw()+.12));
if(eval(qv).qf<=qj){
qP(qv);
qb=move(qv);
}
}
zO work(move(qb));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qi) slice*=.45;
if(zT&&!qX) slice*=.68;
double reserve=qi?0.:.10;
Zd(work,min(qg-reserve,qw()+slice),qo);
if(!qi&&qw()<qg){
double qc=min(qg,qw()+.050);
zG(ans,work.qJ,qo&1,qc);
zG(ans,Qk,!(qo&1),qc);
zG(ans,old,qo&1,qc);
Qk=work.qJ;
}
if(qw()>=qg-reserve-.001&&reserve>0){
bandSearch(ans,4,qg);
break;
}
zO polish(ans);
polish.z0(min(qg,qw()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qr&&!settled()&&qa.qf<=qj)Zh(zL-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
