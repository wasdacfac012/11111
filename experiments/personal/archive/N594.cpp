#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zk = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qx = 501;
constexpr zk INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q4 = Clock::now();
double zL = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q4).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zq(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q5=0,size=0;
int qb(){
if(q5==size){
size=fread(buffer,1,sizeof buffer,stdin);
q5=0;
if(!size)return -1;
}
return buffer[q5++];
}
zk qV(bool QP=false){
int c=qb();
while (c>=0&&c<=' ') c=qb();
zk value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qb();
}
if(!QP)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qb(); c>='0'&&c<='9'; c=qb(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zw;
struct Link{
int qo=0,zu=0;
Link operator+(Link b) const{ return{qo+b.qo,zu+b.zu}; }
Link operator-(Link b) const{ return{qo-b.qo,zu-b.zu}; }
};
struct zy{
zk zF=0,z1=0;
zy operator+(zy b) const{ return{zF+b.zF,z1+b.z1}; }
zy operator-(zy b) const{ return{zF-b.zF,z1-b.z1}; }
};
zk zQ(zy a,zy b){ return b.zF*a.z1-a.zF*b.z1; }
int n,Q,Lo[qx],Hi[qx];
zk qk,zl;
double zp;
zy zt[qx];
Link zg[qx][qx];
qE pre[qx],z4[qx],topo;
bitset<qx> q8[qx],succs[qx];
bool qi=true,zs=true;
struct Sol{
zk qj=INF;
Link qe;
double zf() const{
return log(max(1e-100,double(Q+qe.qo))) - qj*zp - qe.zu*rho;
}
bool beats(const Sol& qr) const{
if(qj==INF)return false;
if(qj>qk||qr.qj>qk)return qj<qr.qj;
return zf()>qr.zf()+1e-13;
}
};
Sol qa,z6;
qE ans,zc;
bool readProblem(){
n=zw.qV();
if(n<1||n>=qx)return false;
zk Q8=zw.qV();
qk=zw.qV();
zp=1./qk;
for(int i=0;i<n;++i){
Q+=zw.qV(true);
zt[i]={zw.qV(),zw.qV()};
zl+=Q8*zt[i].z1+zw.qV()*zt[i].zF;
if(zQ(zt[i],zt[0])) zs=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zg[i][j].qo=zw.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zg[i][j].zu=zw.qV(true);
int m=zw.qV();
qi=(m==0);
while (m--){
int u=zw.qV()-1,v=zw.qV()-1;
z4[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qT(n);
for(int u=0;u<n;++u){
Lo[u]=zw.qV()-1;
Hi[u]=zw.qV()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qT[u]=pre[u].size();
if(!qT[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q8[u].count()));
for(int v:z4[u]){
q8[v]|=q8[u];
q8[v].set(u);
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
Sol eval(const qE& qd){
if(int(qd.size())!=n)return{};
Sol value{zl,{}};
zk context=0;
bitset<qx> Qj;
int qR=n;
for(int k=0;k<n;++k){
int u=qd[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qj+=context*zt[u].z1;
context+=zt[u].zF;
value.qe=value.qe+zg[qR][u];
qR=u;
}
return value;
}
void qP(const qE& qd){
Sol v=eval(qd);
if(v.qj<z6.qj){
z6=v;
zc=qd;
}
if(v.beats(qa)){
qa=v;
ans=qd;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qL(n),qB(n),zb(all+1);
vector<zk> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qL[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qB[i]|=1<<u;
}
for(int qn=1;qn<=all;++qn)
zb[qn]=zb[qn&(qn-1)]+zt[__builtin_ctz(qn)].zF;
tail[all]=0;
for(int qn=all-1;qn>=0;--qn){
for(int s=qB[__builtin_popcount(qn)]&~qn;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qL[u]&~qn))
tail[qn]=min(tail[qn],tail[qn|(1<<u)]+zb[qn]*zt[u].z1);
}
}
qE q4;
int qn=0;
for(int k=0;k<n;++k){
for(int s=qB[k]&~qn;s;s&=s-1){
int u=__builtin_ctz(s),qb=qn|(1<<u);
if(!(qL[u]&~qn)&&tail[qn]==tail[qb]+zb[qn]*zt[u].z1){
q4.push_back(u);
qn=qb;
break;
}
}
}
qP(q4);
if(n>11)return false;
q4.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int zD,Sol cur,int qA)->void{
if((++calls&4095)==0&&qz()>zL*.55) done=false;
if(!done)return;
if(zD==all){
if(cur.beats(qa)) qP(q4);
return;
}
for(int s=qB[q4.size()]&~zD;s;s&=s-1){
int u=__builtin_ctz(s),qb=zD|(1<<u);
zk qj=cur.qj+zb[zD]*zt[u].z1;
if(qL[u]&~zD||qj+tail[qb]>qk)continue;
q4.push_back(u);
visit(visit,qb,{qj,cur.qe+zg[qA][u]},u);
q4.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zl,{}},n);
return done;
}
qE qY(const qE& hint,bool qh,double focus){
vector<int> Qc(n),rel(n),QH(n),qT(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qc[u]=qh?n-1-Lo[u]:Hi[u];
++QH[Qc[u]];
qT[u]=(qh?z4[u]:pre[u]).size();
}
for(int i=0,zC=0;i<n;++i){
zC+=QH[i];
QH[i]=i+1-zC;
}
qE result;
int qR=n;
double qq=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QH[bound]>0) ++bound;
int pick=-1;
double qg=-1e100;
for(int u=0;u<n;++u){
if(qT[u]||rel[u]>i||Qc[u]>bound)continue;
Link zT=qh?zg[u][qR]:zg[qR][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zT.qo/qq-rho*zT.zu)+.04*z8());
if(bid>qg){qg=bid;pick=u;}
}
if(pick<0)return{};
qT[pick]=-1;
for(int v:(qh?pre[pick]:z4[pick])) --qT[v];
for(int j=i+1;j<Qc[pick];++j) --QH[j];
result.push_back(pick);
qR=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qh=false){
qE qy(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qw)->bool{
for(int v:(qh?pre[u]:z4[u])) if(Qb[v]!=qw){
Qb[v]=qw;
if(qy[v]<0||self(self,qy[v],qw)){
qy[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qy;
}
qE contract(qE qy,bool qh,bool& unique){
vector<zy> size(zt,zt+n);
vector<qE> zd(n);
for(int i=0;i<n;++i) zd[i]={i};
qE qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!zd[v].empty()){
zk zB=u<0?0:zQ(size[u],size[v]);
if(u<0||(qh?zB>0:zB<0)){
u=v;
tie=false;
} else if(!zB) tie=true;
}
if(tie) unique=false;
auto& dest=qy[u]<0?qX:zd[qy[u]];
dest.insert(dest.end(),zd[u].begin(),zd[u].end());
zd[u].clear();
if(qy[u]>=0) size[qy[u]]=size[qy[u]]+size[u];
for(int& p:qy) if(p==u) p=qy[u];
}
if(qh) reverse(qX.begin(),qX.end());
return qX;
}
void Qs(const qE& a,const qE& b,double zo,int Qw){
if(a.empty()||b.empty()||qz()>=zo)return;
const qE* q1[2]={&a,&b};
int QV[qx],where[qx],qL[qx]={};
int count[2]={int(a.size()),int(b.size())};
zk zF[2][qx]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*q1[s])[j];
QV[u]=s;
where[u]=j;
zF[s][j+1]=zF[s][j]+zt[u].zF;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QV[u]!=QV[p]) qL[u]=max(qL[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zC=(count[0]+1)*stride;
struct Step{ zk qK; int u,to; };
struct Cell{
zk low=INF;
Step move[2];
int qT=0;
};
vector<Cell> grid(zC);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zE=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*q1[s])[index],to=at+(s?1:stride);
if(zE<Lo[u]||zE>Hi[u]||qL[u]>zE-index||grid[to].low==INF)continue;
zk qv=zt[u].z1*(zF[0][i]+zF[1][j])+grid[to].low;
state.low=min(state.low,qv);
state.move[state.qT++]={qv,u,to};
}
for(int k=0;k<state.qT;++k) state.move[k].qK-=state.low;
}
}
if(grid[0].low==INF)return;
zk Qx=qk-zl-grid[0].low;
qE qd;
for(int at=0;at!=zC-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qK!=0];
qd.push_back(move.u);
at=move.to;
}
qP(qd);
if(Qx<0)return;
vector<array<double,2>> value(zC);
double zK=1,low=1,high=0;
for(int it=0;it<Qw&&qz()<zo;++it){
double qq=max(1,Q+qa.qe.qo);
auto zT=[&](int u,int v){ return zg[u][v].qo/qq-zg[u][v].zu*rho; };
for(int at=zC-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qT;++k){
const Step& x=cell.move[k];
const auto& zh=grid[x.to];
double future=zh.qT ? -1e100:0.;
for(int h=0;h<zh.qT;++h)
future=max(future,zT(x.u,zh.move[h].u)+value[x.to][h]);
value[at][k]=future-zK*x.qK*zp;
}
}
int qR=n;
zk qN=Qx;
qd.clear();
bool constrained=false;
for(int at=0;at!=zC-1;){
auto& cell=grid[at];
int k=0;
if(cell.qT==2){
k=value[at][1]+zT(qR,cell.move[1].u)>value[at][0]+zT(qR,cell.move[0].u);
if(cell.move[k].qK>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qK;
qR=x.u;
qd.push_back(qR);
at=x.to;
}
qP(qd);
if(constrained) low=zK;
else if(zK>1) high=zK;
else if(Q+qa.qe.qo==qq)break;
else continue;
zK=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zr,const qE& qb){
int a[3][qx],l[3]={},id[qx],at[qx],need[qx][3]={};
zk sum[3][qx]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zr[j];u>=0;u=qb[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zt[u].zF;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qq=max(1,Q+70000*(n-1)),z1=1;
for(int pass=0;pass<9&&qz()<zL*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zL*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zk t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qg=dp[z%M][i];qg=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zg[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qo/qq-e.zu*rho;
if(d>qg){qg=d;from[z][i]=j;}
}
qg-=(t-zt[u].zF)*zt[u].z1*zp*z1;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qE q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qP(q);
if(r.qj>qk){z1*=10;continue;}
if(z1>1)return false;
if(qq==Q+r.qe.qo)return true;
qq=max(1,Q+r.qe.qo);
}
return false;
}
double qM[2][qx],QU=1;
bool pr;
template<class F>void QD(F c,double Qz,int Qw,double qR){
double Q2[2][qx]={};
for(int h=0;h<Qw&&qz()<qR;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qg[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q2[1-a][j];
if(q<=qg[9])continue;
int k=9;
while(k&&q>qg[k-1])qg[k]=qg[k-1],k--;
qg[k]=q;
}
double v=qg[9];
for(int k=8;k>=0;k--)v+=(qg[k]-v)*Qz;
Q2[a][i]+=(v-Q2[a][i])*.76;
}
}
memcpy(qM,Q2,sizeof Q2);
}
void braid(qE zr,const qE& qb,int qt,double z1,double qc,bool rev,double Q6){
int m=zr.size();
if(m<2||m>96||qz()>=qc)return;
int nx[qx],id[qx],Qc[qx],Qq[qx],Qv[qx]={};
qE q1[96];
zy suf[qx];
for(int i=0;i<m;i++){
auto& l=q1[i];
for(int u=zr[i];u>=0;u=qb[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qR=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qR;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qq[u]=rev?n-1-Hi[u]:Lo[u];
zy a=zt[u];if(rev)swap(a.z1,a.zF);
suf[u]=suf[qR]+a;Qv[u]=Qv[qR]+1;qR=u;
}
}
static zk D[qx][qx],qK[qx][qx];
static double link[qx][qx];
double qq=max(1,Q+max(qa.qe.qo,60000*(n-1)));
zk q0=zl;
for(int i=0;i<m;i++)for(int u:q1[i]){
q0+=(suf[u].zF-suf[nx[u]].zF)*suf[nx[u]].z1;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(q1[i].size())-1;a>=0;a--)for(int b=int(q1[j].size())-1;b>=0;b--){
int u=q1[i][a],v=q1[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q8[x])[y]||Qq[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zF-suf[nx[x]].zF)*suf[y].z1;
};
zk x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qK[u][v]=x-z;qK[v][u]=y-z;
}
q0+=D[q1[i][0]][q1[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zg[v][u]:zg[u][v];
link[u][v]=e.qo/qq-e.zu*rho;
}
if(m>=5&&m<=25){
QD([&](int i,int j){
return (rev?q8[j][i]:q8[i][j])||Qq[i]+1>Qc[j]||Qq[j]>Qc[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qM[0][i]+qM[1][j]);
}
static double A[qx][qx],Z[qx][qx],P[qx][qx];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qK[x][y]*zp*n*z1;};
auto Qz=[&](int p,int q){
if((rev?succs[p]:q8[p])[q]||Qq[p]+1>Qc[q]||Qq[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(q1[i].size())-1;a>=0;a--)for(int b=int(q1[j].size())-1;b>=0;b--){
int u=q1[i][a],v=q1[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qz(u,v),Qz(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qA,qR;zk qv;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QB[96];uint64_t key;End top,alt;};
struct Zd{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qA,u;};
vector<Record> hist;hist.reserve(2*qt*n);
State first{};first.alt=nil;first.top={0,-1,n,q0};
for(int i=0;i<m;i++)first.QB[i]=q1[i][0];
vector<State> qH(1,first),zU;
int size=1;while(size<2*m*qt)size*=2;
vector<int> qw(size,-1),who(size);
vector<Zd> buf;buf.reserve(m*qt);
uint64_t QQ[qx],q9=67438199;
for(int i=0;i<n;i++){q9^=q9<<13;q9^=q9>>7;q9^=q9<<17;QQ[i]=q9;}
double Zh=z1*zp;
double bias[qx];
for(int u=0;u<n;u++)bias[u]=log(Qv[u])*Q6/n;
for(int k=0;k<n;k++){
if(qz()>qc)return;
buf.clear();
for(int s=0;s<int(qH.size());s++){
const auto& p=qH[s];auto a=p.QB;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qh!=-1||Qc[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qq[u]>k)continue;
bool ok=true;
for(int v:(rev?z4[u]:pre[u]))if(Qv[a[id[v]]]>=Qv[v]){ok=false;break;}
if(!ok)continue;
zk c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qK[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qv+c<=qk?p.top.val+link[p.top.qR][u]:-1e90;
double y=p.alt.qv+c<=qk?p.alt.val+link[p.alt.qR][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zh+bias[u]-hold,q.qA,u,q.qv+c};
uint64_t key=p.key^QQ[u];
int h=key&(size-1);
while(qw[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qw[h]!=k){
qw[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qt){
nth_element(buf.begin(),buf.begin()+qt,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qt);
}
zU.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zU[j];
t=qH[b.src];t.key=b.key;t.QB[b.i]=nx[t.QB[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qA,e->qR});e->qA=hist.size()-1;
}
}
qH.swap(zU);
}
for(auto e:{qH[0].top,qH[0].alt})if(e.val>-1e80){
qE qd;
for(int k=e.qA;k>=0;k=hist[k].qA)qd.push_back(hist[k].u);
if(!rev)reverse(qd.begin(),qd.end());
qP(qd);
}
}
bool QK(){
qE ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qY(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qj<=qk;
if(smallProblem())return true;
qE qy=cover();
qE qb(n,-1),zr;
for(int u=0;u<n;++u){
if(qy[u]<0) zr.push_back(u);
else qb[qy[u]]=u;
}
if(zr.size()==1)return qa.qj<=qk;
if(zr.size()==3&&weave(zr,qb))return true;
int z5=0;
for(int u=0;u<n;u++)z5+=Hi[u]-Lo[u];
if(zr.size()>=4&&int(zr.size())<=min(96,max(24,n/6))&&z5>60*n){
int m=zr.size();
int qt=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zr,qb,z?qt:qt/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zr.size()==2){
qE q1[2];
for(int s=0;s<2;++s)
for(int u=zr[s];u>=0;u=qb[u]) q1[s].push_back(u);
Qs(q1[0],q1[1],min(zL*.65,qz()+.25),22);
}
if(zs)return false;
qE z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zL*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qy;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q6=back?z4[u]:pre[u];
for(int p:q6){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qE qd=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qd[i]]=i;
Sol v=eval(qd);
qP(qd);
if(v.qj==qk&&unique)return true;
if(v.qj>qk){
qP(qY(qd,back,0));
qP(qY(qd,!back,0));
}
if(qa.qj<=qk&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zt[x],zt[y])>0;});
qP(qY(ql,false,0));
qP(qY(ql,true,0));
return false;
}
bool Qp=false;
qE matching(double qq,double z1,double noise,double qc,const vector<qE>& pieces={}){
const bool q7=!pieces.empty();
int m=q7?int(pieces.size()):n+1;
auto expand=[&](const qE& qb){
qE qd;
qd.reserve(n);
for(int u=qb[m-1];u!=m-1;u=qb[u]){
if(!q7) qd.push_back(u);
else qd.insert(qd.end(),pieces[u].begin(),pieces[u].end());
}
return qd;
};
vector<double> costs(m*m);
auto qv=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qv(u,v)=1e10;continue;}
if(q7){
Link e=zg[pieces[u].back()][pieces[v].front()];
qv(u,v)=rho*e.zu-e.qo/qq;
continue;
}
double w=rho*zg[u][v].zu-zg[u][v].qo/qq;
if(u<n&&v<n){
if(q8[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z1*max(0LL,-zQ(zt[u],zt[v]))*zp;
}
qv(u,v)=w+noise*z8()/n;
}
vector<int> zW(m,-1),qb(m,-1),qA(m);
vector<double> zm(m),qG(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QJ,double zz=1e70)->bool{
fill(qG.begin(),qG.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QJ,zI=-1;
double QM=0;
while (u!=-1){
double q0=u==QJ?0:QM-qv(u,qb[u])+zm[qb[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=q0+qv(u,j)-zm[j];
if(!forbidden[u*m+j]&&d<qG[j]){
qG[j]=d;
qA[j]=u;
}
if(v<0||qG[j]<qG[v]||(qG[j]==qG[v]&&zW[j]<0)) v=j;
}
if(v<0||qG[v]>1e60||qG[v]>zz+1e-12)return false;
QM=qG[v];
done[v]=1;
zI=v;
u=zW[v];
}
for(int j=0;j<m;++j) if(done[j]) zm[j]+=qG[j]-QM;
while (zI>=0){
u=qA[zI];
zW[zI]=u;
swap(qb[u],zI);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qc)return{};
if(!augment(row))return{};
}
if(zs&&z1==0&&noise==0&&qq==Q+qa.qe.qo){
double internal=0;
if(q7) for(auto& qd:pieces) for(int i=1;i<int(qd.size());++i){
Link e=zg[qd[i-1]][qd[i]];
internal+=rho*e.zu-e.qo/qq;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Zc=[&](auto&& dfs,int Qy)->void{
if(qz()>=qc||Qy>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qv(i,qb[i]);
double Q5=log(qq)-1.+Q/qq-sum-z6.qj*zp;
if(Q5<=qa.zf()+1e-12)return;
vector<int> cycle;
bitset<qx> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> QA;
for(int u=i;!Qj[u];u=qb[u]){
Qj.set(u);
++size;
if(!locked[qb[u]]) QA.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q5);
qP(expand(qb));
return;
}
if(QA.empty())return;
if(cycle.empty()||QA.size()<cycle.size()) cycle=move(QA);
}
auto oldNext=qb,oldOwner=zW;
auto oldPotential=zm;
int QP=0;
for(int u:cycle){
if(qz()>=qc||explored>40000){complete=false;break;}
int v=qb[u];
qb[u]=zW[v]=-1;
forbidden[u*m+v]=1;
double zz=qv(u,v)-zm[v]+Q5-qa.zf();
if(augment(u,zz)) dfs(dfs,Qy+1);
forbidden[u*m+v]=0;
qb=oldNext;
zW=oldOwner;
zm=oldPotential;
locked[v]=1;
++QP;
}
for(int k=0;k<QP;++k) locked[qb[cycle[k]]]=0;
};
Zc(Zc,0);
if(complete&&!q7&&leafBound<=qa.zf()+1e-11)
Qp=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> q2(m,-1);
int zn=0;
for(int i=0;i<m;++i) if(q2[i]<0){
for(int j=i;q2[j]<0;j=qb[j]) q2[j]=zn;
++zn;
}
priority_queue<Join> Q7;
auto qS=[&](int u,int v){
if(q2[u]==q2[v])return;
int x=qb[u],y=qb[v];
Q7.push({qv(u,y)+qv(v,x)-qv(u,x)-qv(v,y),u,v,x,y});
};
if(zn>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qS(u,v);
while (zn>1){
if(qz()>=qc||Q7.empty())return{};
auto [loss,u,v,x,y]=Q7.top();
Q7.pop();
if(q2[u]==q2[v]||qb[u]!=x||qb[v]!=y)continue;
int old=q2[v];
for(int& id:q2) if(id==old) id=q2[u];
swap(qb[u],qb[v]);
--zn;
for(int i=0;i<m;++i){ qS(u,i);qS(v,i); }
}
return expand(qb);
}
void zN(double qc){
if(n<12)return;
vector<double> z7(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qc;++iter){
double qq=max(1,Q+qa.qe.qo);
int size=min(n-1,25+zq(min(n,120)));
int center=zq(n),pivot=ans[center];
auto zT=[&](int u,int v){return n*(zg[u][v].qo/qq-rho*zg[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z8();
switch (iter%4){
case 0: z+=3.*zT(u,v);break;
case 1: z-=2.*max({zT(u,pivot),zT(pivot,u),zT(v,pivot),zT(pivot,v)});break;
case 2: z+=zT(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qx> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QR(1);
for(int i=0;i<n;++i){
if(split[i]) QR.emplace_back();
QR.back().push_back(ans[i]);
}
QR.push_back({n});
qP(matching(qq,0.,0.,min(qc,qz()+.014),QR));
}
}
struct Node{
zk zF,zZ;
int begin,end;
};
struct Edge{
int u,to;
zk qK;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qj<=qk&&upperLog<=qa.zf()+1e-11;
}
void zj(vector<Node>& q3,vector<Edge>& qe,double qc,bool qO=false,bool full=false){
auto QO=[&](const qE& q4,zk=INF){
if(qO) qP(qE(q4.rbegin(),q4.rend()));
else qP(q4);
};
int end=q3.size()-1;
q3[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qI=q3[i];
int qP=qI.begin;
for(int j=qI.begin;j<qI.end;++j){
Edge x=qe[j];
if(q3[x.to].zZ==INF)continue;
x.qK+=q3[x.to].zZ;
qI.zZ=min(qI.zZ,x.qK);
qe[qP++]=x;
}
qI.end=qP;
for(int j=qI.begin;j<qI.end;++j) qe[j].qK-=qI.zZ;
}
if(q3[0].zZ>=INF)return;
const zk Ql=qk-zl-q3[0].zZ;
qE qd;
qd.reserve(n);
for(int i=0;i!=end;){
int e=q3[i].begin;
while (qe[e].qK) ++e;
qd.push_back(qe[e].u);
i=qe[e].to;
}
QO(qd,qk-Ql);
if(Ql<0)return;
vector<zk> QI(q3.size(),INF);
QI[0]=0;
int zD=0;
for(int i=0;i<end;++i){
auto& qI=q3[i];
int begin=qI.begin;
qI.begin=zD;
if(QI[i]<=Ql) for(int j=begin;j<qI.end;++j){
Edge x=qe[j];
zk qv=QI[i]+x.qK;
if(qv>Ql)continue;
QI[x.to]=min(QI[x.to],qv);
qe[zD++]=x;
}
qI.end=zD;
}
qe.resize(zD);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zk lowCost=-1,highCost=-1;
double qq=max(1,Q+qa.qe.qo);
auto zH=[&](int u,int v){
if(qO) swap(u,v);
return zg[u][v].qo/qq-rho*zg[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qc)return;
const auto& qI=q3[i];
for(int j=qI.begin;j<qI.end;++j){
Edge& x=qe[j];
const auto& dest=q3[x.to];
double qg=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qg=max(qg,qe[p].value+zH(x.u,qe[p].u));
x.value=qg-lambda*zp*x.qK;
}
}
lambdaUsed=lambda;
int prevJob=n;
zk zS=0;
double qo=0;
for(int i=0;i!=end;){
const Node& qI=q3[i];
int Qo=qI.begin;
double qg=-1e80;
for(int p=qI.begin;p<qI.end;++p){
double d=qe[p].value+zH(prevJob,qe[p].u);
if(d>qg){qg=d;Qo=p;}
}
const auto& x=qe[Qo];
zS+=x.qK;
qo+=zH(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zk left=Ql;
qd.clear();
int qR=n;
for(int i=0;i!=end;){
const Node& qI=q3[i];
int Qo=-1;
double qg=-1e80;
for(int p=qI.begin;p<qI.end;++p){
double d=qe[p].value+zH(qR,qe[p].u);
if(d>qg&&qe[p].qK<=left){
qg=d;
Qo=p;
}
}
auto& x=qe[Qo];
qd.push_back(x.u);
left-=x.qK;
qR=x.u;
i=x.to;
}
QO(qd,qk-left);
if(full){
double bound=log(qq)-1.+Q/qq+qo
+zp*(double(Ql)-qk-lambda*zS+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zS<=Ql&&(lambda==1||zS==Ql) &&
qq!=max(1,Q+qa.qe.qo)&&pass<4){
qq=max(1,Q+qa.qe.qo);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zS>Ql){
lo=lambda; lowGain=qo; lowCost=zS;
} else{
hi=lambda; highGain=qo; highCost=zS;
if(lambda==1||zS==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qc||Ql==0||qq<=1)return;
const double q5=log(qq)-1.+Q/qq-(qk-Ql)*zp;
double zI=qa.zf()-q5;
struct Label{ double zH; zk money; int qb; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qd.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qI,int qA,zk cash,double qs)->void{
if((++calls&2047)==0&&(qz()>=qc||calls>=350000)){
stop=true;
return;
}
if(qI==end){
if(qs>zI+1e-12){
QO(qd);
zI=qa.zf()-q5;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q3[qI].begin;p<q3[qI].end;++p){
const Edge& x=qe[p];
if(x.qK>cash)continue;
double value=zH(qA,x.u)+x.value;
if(qs+value+(lambda-1)*cash*zp<=zI+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&z9[j-1].first<value){
z9[j]=z9[j-1];
--j;
}
z9[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=z9[k].second;
const Edge& x=qe[p];
zk rest=cash-x.qK;
double zJ=qs+zH(qA,x.u)-x.qK*zp;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zH>=zJ){dominated=true;break;}
if(z.money<=rest&&z.zH<=zJ) *link=z.qb;
else link=&z.qb;
}
if(dominated)continue;
labels.push_back({zJ,rest,first[p]});
first[p]=int(labels.size())-1;
qd.push_back(x.u);
go(go,x.to,x.u,rest,zJ);
qd.pop_back();
}
};
explore(explore,0,n,Ql,0.);
}
void QE(double qc){
using Set=bitset<qx>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qt=0;
for(int u=0;u<n;++u) qt+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qt);
}
if(peak>32&&n>20){
qE qy=cover();
if(count(qy.begin(),qy.end(),-1)>4)return;
}
struct Prefix{ Set zD; uint64_t key; };
uint64_t hashes[qx];
uint64_t q9=913187;
for(int u=0;u<n;++u){
q9^=q9<<13;q9^=q9>>7;q9^=q9<<17;
hashes[u]=q9;
}
vector<Prefix> qH(1),zU;
vector<Node> q3(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qw(65536,-1);
int q0=0;
for(int k=0;k<n;++k){
qE qN;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zU.clear();
int QW=q3.size();
for(const auto& p:qH){
if((q0&255)==0&&(qz()>qc||qe.size()>680000||q3.size()>240000))return;
q3[q0].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.zD[qN[j]]){
if(forced>=0){ forced=-2;break; }
forced=qN[j];
}
int branches=0;
if(forced!=-2) for(int u:qN){
if(forced>=0&&Hi[u]>k)break;
if(p.zD[u]||(q8[u]&~p.zD).any())continue;
if(++branches>30)return;
Set add=p.zD;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qw[h]==k&&zU[table[h]].zD!=add) h=(h+1)&65535;
if(qw[h]!=k){
if(zU.size()>=25000)return;
qw[h]=k;
table[h]=int(zU.size());
zU.push_back({add,key});
q3.push_back({q3[q0].zF+zt[u].zF,INF,0,0});
}
qe.push_back({u,QW+table[h],q3[q0].zF*zt[u].z1,0});
}
q3[q0].end=int(qe.size());
++q0;
}
if(zU.empty())return;
qH.swap(zU);
}
if(qz()<qc&&qH.size()==1) zj(q3,qe,qc,false,true);
}
struct zR{
int Q4,Q9,QN,end;
};
struct zP{
qE qJ;
int zE[qx];
zy zi[qx];
Sol value;
double qD=0;
zk Ql;
explicit zP(qE q4):qJ(move(q4)),value(eval(qJ)),Ql(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qJ[k];
zE[u]=k;
zi[k+1]=zi[k]+zt[u];
}
}
int at(int i) const{ return i>=0&&i<n?qJ[i]:n; }
bool Zb(zR m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qJ[i];
if(i+d-b>Hi[u])return false;
for(int v:z4[u]) if(zE[v]>=b&&zE[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qJ[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zE[v]>=b&&zE[v]<c)return false;
}
int QS=(d-c)-(b-a);
if(QS>0){
for(int k=b;k<c;++k) if(k+QS>Hi[qJ[k]])return false;
} else if(QS<0){
for(int k=b;k<c;++k) if(k+QS<Lo[qJ[k]])return false;
}
return true;
}
double test(zR m,double qm,Sol& qZ,bool QL=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qm;
if(!qi&&(a+d-b>Hi[qJ[a]]||a<Lo[qJ[c]]))return qm;
zk Qg=0;
if(!zs){
zy left=zi[b]-zi[a],middle=zi[c]-zi[b],right=zi[d]-zi[c];
Qg=zQ(left,middle+right)+zQ(middle,right);
}
zk qj=value.qj+Qg;
if(qj>Ql)return qm;
int QB=at(a-1),tail=at(d),x=qJ[a],y=qJ[b-1],u=qJ[c],v=qJ[d-1];
Link zB=zg[QB][u]+zg[y][tail]-zg[QB][x]-zg[v][tail];
if(b==c) zB=zB+zg[v][x]-zg[y][u];
else{
int f=qJ[b],l=qJ[c-1];
zB=zB+zg[v][f]+zg[l][x]-zg[y][f]-zg[l][u];
}
double charge=Qg*zp+rho*zB.zu;
if(qj>qk||value.qj>qk)
charge+=qD*zp*(max(0LL,qj-qk)-max(0LL,value.qj-qk));
int q0=Q+value.qe.qo;
double gainChange=0;
if(zB.qo){
if(q0>0&&q0+zB.qo>0){
double r=double(zB.qo)/q0;
if(r-charge<=qm)return qm;
gainChange=log1p(r);
} else gainChange=zB.qo>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qm||(!QL&&!Zb(m)))return qm;
qZ={qj,value.qe+zB};
return deltaScore;
}
void apply(zR m,Sol qZ){
auto [a,b,c,d]=m;
auto begin=qJ.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qZ;
if(value.beats(qa)||value.qj<z6.qj) qP(qJ);
}
void z0(double qc,int sweeps){
Ql=max(qk,value.qj);
qD=value.qj>qk?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zq(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qc)return;
double qm=1e-13;
Sol qZ;
zR qg{};
auto consider=[&](zR m){
Sol zJ;
double d=test(m,qm,zJ);
if(d>qm){
qm=d;
qg=m;
qZ=zJ;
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
if(qg.end){
apply(qg,qZ);
Ql=max(qk,value.qj);
}
}
}
}
};
vector<int> outE[qx],inE[qx];
void QT(){
int z5=0;for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
pr=z5>=70*n&&n>50&&qz()<1.14;
if(pr&&!zs&&qk>=z6.qj&&qk-z6.qj<=qk/82)
QU=clamp(.047*qk/(qk-z6.qj+.001*qk),1.,32.);
double qq=max(1.,Q+88000.*(n-1));
if(qa.qj<=qk)qq=max(qq*.8,double(Q+qa.qe.qo));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zt[i],zt[j])>0;});
int loc[qx];
zy cum[qx];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zt[s[i]];}
static float ql[qx][qx];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zg[i][j].zu-zg[i][j].qo/qq;
if(!zs){
zy p=zt[i]+zt[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zt[s[k]],p)>0) l=k+1;
else h=k;
}
zk d=zQ(zt[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zt[s[b]]);
if(loc[i]>loc[j])d+=zQ(zt[j],zt[i]);
z+=d*zp*.95*QU;
}
ql[i][j]=z;
}
if(pr){
QD([&](int i,int j){
return q8[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q8[j]).any()?0.:-double(ql[i][j]);},zs?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qM[0][i]+qM[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q8[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q8[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zR propose(const zP& qd){
int i=zq(n),j=0;
unsigned kind=zq(16);
if(kind<8){
int u=qd.qJ[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zq(wanted.size()),zq(wanted.size()));
j=qd.zE[wanted[z7]];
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
int qF=min(n,kind<11?13:49);
j=i+zq(2*qF+1)-qF;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z5=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zq(min(z5/2,8));
int right=zq(2)?left:1+zq(min(z5-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zq(min(z5-1,12));
int k=zq(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QZ(zP& r,double temp){
int i=zq(n);
int len=1;
if(zq(3)) len+=zq(min(n-i,zq(3)?4:14));
int e=i+len;
const qE& qJ=r.qJ;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qJ[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zE[p]<i) lo=max(lo,r.zE[p]+1);
for(int s:z4[u]) if(r.zE[s]>=e) hi=min(hi,r.zE[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qJ[i],y=qJ[e-1];
const double slope=1./max(1,Q+r.value.qe.qo);
auto zT=[&](int a,int b){
return zg[a][b].qo*slope-zg[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zT(a,x)+zT(y,b)-zT(a,b);
};
zy load=r.zi[e]-r.zi[i];
double ze[qx];
zk spare=r.Ql-r.value.qj;
ze[i]=insert(r.at(i-1),r.at(e));
double qg=ze[i];
for(int j=i-1;j>=lo;--j){
int u=qJ[j];
if(Hi[u]<j+len){lo=j+1;break;}
zk qv=zQ(r.zi[i]-r.zi[j],load);
ze[j]=qv<=spare?insert(r.at(j-1),u)-qv*zp:-1e80;
qg=max(qg,ze[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qJ[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zk qv=zQ(load,r.zi[j+len]-r.zi[e]);
ze[j]=qv<=spare?insert(u,r.at(j+len))-qv*zp:-1e80;
qg=max(qg,ze[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(ze[j]+9*temp>qg) sum+=exp((ze[j]-qg)/temp);
ze[j]=sum;
}
int j=lower_bound(ze+lo,ze+hi+1,z8()*sum)-ze;
if(j==i||j>hi)return;
zR m=j<i?zR{j,i,i,e}:zR{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zG(qE a,qE b,bool qh,double qc){
if(a==b||qz()>=qc)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qx],ib[qx];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qH(1,{0,0}),qb;
vector<Node> q3;
vector<Edge> qe;
q3.reserve(12*n);
qe.reserve(20*n);
q3.push_back({0,INF,0,0});
int index[qx]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qc)return;
int q5=q3.size();
qb.clear();
for(auto Za:qH){
int x=Za.x,y=Za.y;
q3[at].begin=int(qe.size());
auto extend=[&](int u){
int zE=qh?n-1-k:k;
if(zE<Lo[u]||zE>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zy za=zt[u];
if(qh) swap(za.zF,za.z1);
if(index[i]<q5){
index[i]=int(q3.size());
q3.push_back({q3[at].zF+za.zF,INF,0,0});
qb.push_back({i,j});
}
qe.push_back({u,index[i],q3[at].zF*za.z1,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q3[at++].end=int(qe.size());
}
if(qb.empty())return;
qH.swap(qb);
}
zj(q3,qe,qc,qh);
}
void bridge(zP& r,double temp){
int k=zq(n),u=r.qJ[k];
bool qh=zq(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zq(adj.size()),zq(adj.size()))],j=r.zE[v];
if(qh) swap(k,j);
if(j==k+1)return;
zR qg{};
Sol pick;
double zL=temp*log(z8());
auto qS=[&](zR m){
Sol val;
double d=r.test(m,zL,val);
if(d>zL){zL=d;qg=m;pick=val;}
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
if(qg.end) r.apply(qg,pick);
}
void Ze(zP& qX,double qc,int qp){
double begin=qz();
if(qc<=begin)return;
bool qU=!zs&&z6.qj>=qk-qk/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zs&&qi) heat*=.48;
if(!zs&&qi&&!qp) heat=.094/n;
if(!qU&&!zs&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qX.qJ;
qX.Ql=qU&&qp%3!=0?qk+qk/500:qk;
for(;;){
double t=(qz()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qU||zs?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qU){
qE qa=ans;
zG(qa,qX.qJ,qp&1,min(qc,qz()+.006));
zG(checkpoint,qX.qJ,!(qp&1),min(qc,qz()+.006));
checkpoint=qX.qJ;
nextJoin+=.16;
}
qX.qD=5+200*t*t*t;
if(t>.83&&qX.value.qj>qk) qX=zP(ans);
if(t>.83) qX.Ql=qk;
if(!qU&&!zs){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QZ(qX,temp*.92);
}
for(int za=0,zC=qU||zs?1024:448;za<zC;++za){
zR move=propose(qX);
if(!move.end)continue;
Sol qZ;
double zz=temp*log(z8());
if(qX.test(move,zz,qZ)>zz) qX.apply(move,qZ);
}
}
}
qE Qr(qE ref,int qF,int qt,bool qO,double z1,
double bias,double qc,bool zV=false){
using zO=uint64_t;
if(qz()>=qc||int(ref.size())!=n)return{};
if(qO) reverse(ref.begin(),ref.end());
int loc[qx],rel[qx],Qc[qx];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qF,qO?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qF,qO?n-1-Lo[u]:Hi[u]);
}
double qq=max(1,Q+qa.qe.qo);
auto worth=[&](int u,int v){
const Link& e=qO?zg[v][u]:zg[u][v];
return n*(e.qo/qq-rho*e.zu);
};
double row[qx]={},col[qx]={};
for(int za=0;za<4&&bias>0;++za){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qF-1);
int right=a==n?n:min(n,loc[a]+2*qF+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(za&1)?b:a,v=(za&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qO?q8[v][u]:q8[u][v]))continue;
double z=worth(u,v)-((za&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (za&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q7((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q7[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct QX{int u,qW;};
struct End{double qs;int u,qW;};
struct Group{zO qn;End qg,qr;};
vector<QX> history;
history.reserve(2*qt*n);
vector<Group> qC,qb;
const End empty{-1e80,n,-1};
qC.push_back({(zO(1)<<qF)-1,{0,n,-1},empty});
int size=1;
while (size<qt*(4*qF+8)) size*=2;
vector<int> Q3(size,-1),qw(size,-1);
vector<zO> keys(size);
qb.reserve(qt*(qF+2));
vector<Node> q3;
vector<Edge> qe;
struct Proposal{int from,u,zh;};
vector<Proposal> list;
vector<int> zX;
int Qd=0;
if(zV){
q3.reserve(n*qt+1);
q3.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qt*4));
list.reserve(qt*(qF+2));
zX.resize(qt*(qF+2)+1);
}
const double Zh=(qO?-1.:1.)*n*z1*zp;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qc)return{};
int left=k-qF,right=min(n-1,k+qF);
zO need[64]={},zo[64]={},released=0;
zO full=(zO(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zO(1)<<p;
zo[max(0,Qc[u]-k)]|=zO(1)<<p;
for(int a:(qO?z4[u]:pre[u]))
if(loc[a]>=left) need[p]|=zO(1)<<(loc[a]-left);
}
for(int d=1;d<=qF;++d) zo[d]|=zo[d-1];
qb.clear();
list.clear();
for(const Group& g:qC){
zO z3=full&~g.qn;
zO qB=z3&released;
if(!(g.qn&1)) qB&=1;
for(int d=0;d<qF&&qB;++d){
zO Qn=z3&zo[d];
if(__builtin_popcountll(Qn)>=d+1){qB&=Qn;break;}
}
if(!qB)continue;
const double* a=&q7[g.qg.u*(n+1)];
const double* b=&q7[g.qr.u*(n+1)];
zy crossed;
while (qB){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zO bit=zO(1)<<p;
z3^=bit;
if(qB&bit){
qB^=bit;
if(!(need[p]&~g.qn)){
double s=g.qg.qs+a[u],t=g.qr.qs+b[u];
double value=max(s,t)-Zh*zQ(crossed,zt[u]);
if(k==n-1) value+=q7[u*(n+1)+n];
End end{value,u,s>=t?g.qg.qW:g.qr.qW};
zO zh=(g.qn|bit)>>1;
int h=int((zh*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&qb[Q3[h]].qn!=zh) h=(h+1)&(size-1);
if(qw[h]!=k){
qw[h]=k;
keys[h]=zh;
Q3[h]=int(qb.size());
qb.push_back({zh,end,empty});
} else{
auto& e=qb[Q3[h]];
if(end.qs>e.qg.qs){e.qr=e.qg;e.qg=end;}
else if(end.qs>e.qr.qs) e.qr=end;
}
if(zV) list.push_back({Qd+int(&g-qC.data()),u,Q3[h]});
}
}
crossed=crossed+zt[u];
}
}
if(qb.empty())return{};
if(int(qb.size())>qt){
nth_element(qb.begin(),qb.begin()+qt,qb.end(),
[](const Group& a,const Group& b){return a.qg.qs>b.qg.qs;});
if(zV){
zO Qe=(zO(1)<<qF)-1;
for(int i=qt;i<int(qb.size());++i) if(qb[i].qn==Qe){
swap(qb[i],qb[qt-1]);
break;
}
}
qb.resize(qt);
}
if(zV){
int q5=q3.size();
q3.resize(q5+qb.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qb.size());++i){
zO key=qb[i].qn;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qw[h]!=k)return{};
zX[Q3[h]]=q5+i;
}
int it=0;
for(int j=Qd;j<q5;++j){
Node& qI=q3[j];
qI.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.zh];
if(to<0)continue;
int u=x.u;
zy za=zt[u];
if(qO) swap(za.zF,za.z1);
q3[to].zF=qI.zF+za.zF;
qe.push_back({u,to,qI.zF*za.z1,0});
}
qI.end=qe.size();
}
Qd=q5;
if(qe.size()>850000)return{};
}
for(auto& g:qb){
auto save=[&](End& e){
history.push_back({e.u,e.qW});
e.qW=int(history.size())-1;
};
save(g.qg);
if(g.qr.qs>-1e75) save(g.qr);
}
qC.swap(qb);
}
qE qd;
for(int i=qC[0].qg.qW;i>=0;i=history[i].qW) qd.push_back(history[i].u);
if(!qO) reverse(qd.begin(),qd.end());
qP(qd);
if(zV&&qz()<qc) zj(q3,qe,qc,qO);
return qd;
}
void bandSearch(qE q0,int w,double qc){
if(qz()>=qc||q0.empty())return;
vector<Node> q3;
vector<Edge> qe;
q3.reserve(65536);
qe.reserve(230000);
q3.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qb;
vector<int> lookup(1<<(2*w),-1);
int where[qx],qL[qx];
for(int k=0;k<n;++k) where[q0[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=q0[j];
int qn=0;
for(int p:pre[u]) if(where[p]>=left) qn|=1<<(where[p]-left);
qL[j-left]=qn;
}
int nextLayer=q3.size();
qb.clear();
unsigned qB=0;
for(int i=max(0,left);i<=right;++i){
int u=q0[i];
if(Lo[u]<=k&&k<=Hi[u]) qB|=1u<<(i-left);
}
for(int qn:masks){
int id=startLayer++;
q3[id].begin=qe.size();
zk zF=q3[id].zF;
unsigned q6=(qn&1)?qB&~qn:qB&1;
for(;q6;q6&=q6-1){
int j=__builtin_ctz(q6);
if(qL[j]&~qn)continue;
int u=q0[left+j],zh=(qn|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zh)>>w)>(w==7?2:1))continue;
if(lookup[zh]<nextLayer){
lookup[zh]=q3.size();
q3.push_back({zF+zt[u].zF,INF,0,0});
qb.push_back(zh);
}
qe.push_back({u,lookup[zh],zF*zt[u].z1,0});
}
q3[id].end=qe.size();
}
masks.swap(qb);
if(qe.size()>800000||masks.empty())return;
}
zj(q3,qe,qc);
}
void remix(const qE& qd,double qc,int Qw){
qE q1[2];
int run=1+zq(6),QV=0;
for(int u:qd){
if(!zq(run)) QV^=1;
q1[QV].push_back(u);
}
Qs(q1[0],q1[1],qc,Qw);
}
void rescue(double qc){
for(int k=0;k<90&&qz()<qc&&qa.qj>qk;++k){
bool back=k%2,unique;
auto& q3=back?pre:z4;
for(int u:topo){
auto& qe=q3[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zq(i+1)]);
}
qE qd=contract(cover(back),back,unique);
qP(qd);
if(qa.qj>qk) qP(qY(qd,back,0));
}
for(int it=0;qa.qj>qk&&qz()<qc;++it){
if(!zc.empty()){
zP work(zc);
work.z0(min(qc,qz()+.08),12);
if(qa.qj>qk) bandSearch(zc,4,qc);
if(qa.qj>qk&&qz()<qc)
Qr(zc,14+it%3*5,160,it%2,1e11,0.,min(qc,qz()+.25),true);
if(qa.qj<=qk)return;
for(int t=0;t<4&&qz()<qc;++t) remix(zc,qc,0);
}
if(qa.qj<=qk)return;
qE qy(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q6=back?z4[u]:pre[u];
if(!q6.empty()) qy[u]=q6[zq(q6.size())];
}
qE qd=contract(qy,back,unique);
qP(qd);
for(int dir=0;dir<2;++dir){
qE qZ=qY(qd,dir,0);
qP(qZ);
if(qa.qj<=qk)return;
if(!qZ.empty()&&qz()<qc){
zP repair(qZ);
repair.z0(min(qc,qz()+.04),8);
}
}
}
}
qE bundles(const qE& Qe,double jitter,bool inverse){
struct Block{
qE qd;
int rel,Qc;
double center;
bitset<qx> in,qA,qb;
};
vector<Block> zd(n);
int zW[qx],Qt[qx];
for(int k=0;k<n;++k){
int u=Qe[k];
zW[u]=u;
Qt[u]=k;
auto& b=zd[u];
b.qd={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qA=q8[u]; b.qb=succs[u];b.in.set(u);
b.center=k;
}
auto Qu=[&](int u,int v){
return n*(zg[u][v].qo/max(1.,Q+88000.*(n-1))-zg[u][v].zu*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qs=Qu(u,v);
double row=out[0]==v&&out.size()>1?Qu(u,out[1]):Qu(u,out[0]);
double col=in[0]==u&&in.size()>1?Qu(in[1],v):Qu(in[0],v);
double zB=qs-.5*(row+col);
double zK=zB+.27*qs+jitter*(z8()-.5);
zK-=.12*abs(Qt[u]-Qt[v])/n;
if(zK>.034) bids.emplace_back(-zK,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zW[u],b=zW[v];
if(a==b)continue;
auto& x=zd[a];auto& y=zd[b];
int len=x.qd.size(),sz=len+y.qd.size();
if(sz>30||x.qd.back()!=u||y.qd.front()!=v||(x.qA&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qA|y.qA)&~all;
auto z4=(x.qb|y.qb)&~all;
if((pre&z4).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z4.count())});
if(lo>hi)continue;
for(int z:y.qd) zW[z]=a;
x.qd.insert(x.qd.end(),y.qd.begin(),y.qd.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qA=pre;x.qb=z4;
x.center+=y.center;
y.qd.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=zd[a];
if(b.qd.empty())continue;
double k=b.center/b.qd.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qd.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qd=zd[a].qd;
hint.insert(hint.end(),qd.begin(),qd.end());
}
return qY(hint,inverse,0);
}
void communal(qE q4,int q9,int qt,double qc){
if(n<50||qz()+.003>=qc)return;
static bool built=false;static qE cluster[qx];
if(!built){
built=true;int Qm=0;
for(int i=0;i<n;i++)for(int j=0;j<n;j++)Qm=max(Qm,zg[i][j].qo);
double confidence[qx]={};
for(double qm:{.93,.86,.79,.73}){
int q2[qx];iota(q2,q2+n,0);
auto Qf=[&](int u){while(u!=q2[u])u=q2[u]=q2[q2[u]];return u;};
for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(max(zg[i][j].qo,zg[j][i].qo)>qm*Qm)q2[Qf(i)]=Qf(j);
qE team[qx];
for(int i=0;i<n;i++)team[Qf(i)].push_back(i);
for(int g=0;g<n;g++){
auto& t=team[g];int count=t.size();if(count<5||count>n/3)continue;
double a=0,b=0;
for(int x:t)for(int j=0;j<n;j++)if(x!=j)(Qf(j)==g?a:b)+=zg[x][j].qo;
double v=a/count/(count-1)-b/count/(n-count);
if(v<.09*Qm)continue;
v*=sqrt(double(count));
for(int x:t)if(v>confidence[x])confidence[x]=v,cluster[x]=t;
}
}
}
qE zv=cluster[q9];
if(zv.empty()){
bool zD[qx]={};zv.push_back(q9);zD[q9]=true;
for(int i=0;i<int(zv.size())&&zv.size()<20;i++){
int u=zv[i];
for(int z=0;z<4;z++){
auto& q1=z%2?outE[u]:inE[u];
if(q1.empty())continue;
int v=q1[zq(min(5,int(q1.size())))];
if(!zD[v])zD[v]=true,zv.push_back(v);
}
}
}
while(zv.size()>24){
int j=zq(zv.size());if(zv[j]==q9)continue;
zv[j]=zv.back();zv.pop_back();
}
int m=zv.size();if(m<4)return;
bool free[qx]={};int id[qx],qW[qx],qA[qx],req[qx]={},before[qx]={},first[qx];
for(int u:zv)free[u]=true;
qE spine,items;zy Zj[qx];
int qR=n;
for(int u:q4){
qW[u]=(1<<items.size())-1;qA[u]=qR;qR=u;first[u]=spine.size();
if(free[u]){id[u]=items.size();items.push_back(u);}
else {id[u]=spine.size();spine.push_back(u);Zj[spine.size()]=Zj[id[u]]+zt[u];}
}
for(int x:q4)for(int v:pre[x]){
if(free[v])req[x]|=1<<id[v];else before[x]=max(before[x],id[v]+1);
}
zy sums[2][4096];
for(int h=0;h<2;h++)for(int qn=1;qn<(1<<clamp(m-h*12,0,12));qn++)
sums[h][qn]=sums[h][qn&(qn-1)]+zt[items[12*h+__builtin_ctz(qn)]];
int full=(1<<m)-1,M=spine.size();
struct End{double qs;int qR,qA;};
struct State{int qn;End qg,qr;};
struct QX{int u,qA;};
vector<State> qH={{0,{0,n,-1},{-1.e80,n,-1}}},qb;
vector<QX> hist;hist.reserve(2*n*qt);
int qw[4096]={},zE[4096];
double denom=1./max(1,Q+qa.qe.qo);
auto value=[&](int u,int v){return zg[u][v].qo*denom-zg[u][v].zu*rho;};
int q0=0;
for(int k=0;k<n;k++){
if((k&15)==0&&qz()>=qc)return;
if(free[q4[k]])q0|=1<<id[q4[k]];
qb.clear();
for(auto& t:qH){
int j=k-__builtin_popcount(t.qn);
int QC=full^t.qn;
auto add=[&](int u,int qn){
if(Lo[u]>k||Hi[u]<k||before[u]>j||(req[u]&QC))return;
int skipped=QC&qW[u];
auto block=sums[0][skipped&4095]+sums[1][skipped>>12];
if(first[u]>j)block=block+(Zj[first[u]]-Zj[j]);
double x=t.qg.qs+value(t.qg.qR,u);
double y=t.qr.qs+value(t.qr.qR,u);
End e{max(x,y)-value(qA[u],u)-zp*QU*zQ(block,zt[u]),u,x>=y?t.qg.qA:t.qr.qA};
int h=(unsigned(qn)*2654435761u)>>20;
while(qw[h]==k+1&&qb[zE[h]].qn!=qn)h=(h+1)&4095;
if(qw[h]!=k+1){
qw[h]=k+1;zE[h]=qb.size();qb.push_back({qn,e,{-1.e80,n,-1}});
}else{
auto& a=qb[zE[h]];
if(e.qs>a.qg.qs)swap(e,a.qg);
if(e.qs>a.qr.qs)a.qr=e;
}
};
if(j<M)add(spine[j],t.qn);
for(int z=QC;z;z&=z-1)add(items[__builtin_ctz(z)],t.qn|(z&-z));
}
if(qb.empty())return;
if(int(qb.size())>qt){
nth_element(qb.begin(),qb.begin()+qt,qb.end(),[&](auto&a,auto&b){
return (a.qn==q0?1.e50:a.qg.qs)>(b.qn==q0?1.e50:b.qg.qs);
});
qb.resize(qt);
}
for(auto& a:qb)for(auto u:{&a.qg,&a.qr})if(u->qs>-1.e70){
hist.push_back({u->qR,u->qA});u->qA=hist.size()-1;
}
qH.swap(qb);
}
for(auto e:{qH[0].qg,qH[0].qr})if(e.qA>=0){
qE qd;for(int j=e.qA;j>=0;j=hist[j].qA)qd.push_back(hist[j].u);
reverse(qd.begin(),qd.end());qP(qd);
}
}
void Zi(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qx][qx];
static int qw=0;
double denom=1./max(1,Q+qa.qe.qo);
double out[qx]={},in[qx]={};
auto w=[&](int u,int v){
Link z=zg[u][v];return z.qo*denom-z.zu*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qM[0][i];
in[i]=.095*in[i]+1.81*qM[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z5=0; for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
bool narrow=z5<n*100;
double qq=heat/n;
int Qj[qx]={},Zg=0;
qE qC=ans;
double qA=qa.zf();
static float qv[qx][qx];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qv[i][j]=w(i,j);
static float qu[qx][qx];
vector<pair<int,int>> touched;
auto zC=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qu[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qu[u][v]=0;qv[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qC[k-1],v=qC[k];
if(!qu[u][v])touched.push_back({u,v});
qu[u][v]+=.064/n;qv[u][v]=w(u,v)-qu[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zY=0,zb=6;
zP Qf(ans);
double QF=0;
while(qz()<stop){
double rent=0;
if(QU>1){
qA=Qf.value.zf()-QF;
rent=(QU-1)*zp*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zP r=Qf;
double z2=QF,Qa=0;
qE branch;
double zM=-1e90;
double zA=qa.zf();
++tries;++qw;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qy=4+zq(zb);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zq(2);
double zx=qq*(.3+z8())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zq(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zE[list[zq(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qy);
cut=zq(n+1-l);
if(zq(2))cut+=l;
}
for(int z=op==1?2+zq(14):0;z>0;--z){
int k=1+zq(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qk+qk/800;
r.qD=3;
if(QU>1||(!narrow&&zq(8))){
struct Zd{
zP r;
int Qn;
double qD;
};
struct Pick{
zR m;Sol v;
int qb,who,u,vv;
double qs,tax;
};
vector<Zd> qH,QG;
qH.reserve(10);QG.reserve(10);
qH.push_back({Qf,cut,QF});
double Q0=.81+.14*z8();
int Qk=4+zq(4);
static int Qb[qx][qx];
for(int z=0;z<min(Qy,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qm=qA-.24/n;
for(int j=0;j<int(qH.size());j++){
auto& qI=qH[j];auto& p=qI.r;
int k=qI.Qn;
Qb[p.at(k-1)][p.at(k)]=qw;
double q0=p.value.zf()-qI.qD;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qJ[a]]||Lo[p.qJ[b]]>a)return;
int l=p.at(a-1),x=p.qJ[a],m=p.qJ[b-1],y=p.qJ[b],h=p.qJ[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qw)return;
zk Qg=mode==0?0:zQ(p.zi[b]-p.zi[a],p.zi[d]-p.zi[b]);
if(mode&&p.value.qj+Qg>qk)return;
double q=q0+qv[l][y]+qv[m][t]+qv[h][x]-qv[l][x]-qv[m][y]-qv[h][t]-Qg*zp;
double val=q+Q0*loss(u,v)-rent*(p.value.qj+Qg-Qf.value.qj);
if(val+.3*zx<=qm)return;
val+=.3*zx*z8();
if(val<=qm)return;
int zE=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zE=r;break;}
if(zE<num&&val<=top[zE].qs)return;
zR mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Zb(mv))return;
tsol={p.value.qj+Qg,p.value.qe+zg[l][y]+zg[m][t]+zg[h][x]-zg[l][x]-zg[m][y]-zg[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qI.qD+qu[l][y]+qu[m][t]+qu[h][x]-qu[l][x]-qu[m][y]-qu[h][t];
if(zE==num)num=min(num+1,Qk);
while(zE&&top[zE-1].qs<val){top[zE]=top[zE-1];zE--;}
top[zE]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qm=top[num-1].qs;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qx> F,G;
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
add(p.zE[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qJ[k]]){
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
for(int u:outE[p.qJ[k-1]]){
int i=p.zE[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qJ[k]]){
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
if(zs)enumerate(integral_constant<int,0>{});
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QG.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QG.push_back({qH[p.who].r,p.qb,p.tax});
auto& row=QG.back().r;
row.apply(p.m,p.v);
double qs=p.v.zf()-p.tax-rent*(p.v.qj-Qf.value.qj);
if(qs>max(zM,qA-.16/n)){zM=qs;branch=row.qJ;Qa=p.tax;}
}
if(qa.zf()>zA+1e-12)break;
qH.swap(QG);
}
}else
for(int t=0;t<Qy&&qz()<stop;t++){
zR qg{};
Sol qZ;
double high=-1e9,zz=-(t?.62:.48)/n;
int qb=-1;
double qW=-1e9,qr=-1e9,third=-1e9;
Sol ins;int send=0;zR QY{};
double bias=.019/n;
auto qS=[&](zR m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qw||ban[y][q]==qw)return;
double zB=qv[l][u]+qv[y][q]-qv[l][x]-qv[z][q];
if(b==c)zB+=qv[z][x]-qv[y][u];
else zB+=qv[z][r.qJ[b]]+qv[r.qJ[c-1]][x]-qv[y][r.qJ[b]]-qv[r.qJ[c-1]][u];
zy X=r.zi[b]-r.zi[a],Y=r.zi[c]-r.zi[b],Z=r.zi[d]-r.zi[c];
zk dc=zQ(X,Y+Z)+zQ(Y,Z);
zk qj=r.value.qj+dc;
if(qj>r.Ql)return;
double qo=zB-zp*(dc+3*(max(0LL,qj-qk)-max(0LL,r.value.qj-qk)));
if(qo<=zz)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qw)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qJ[b]]==qw||ban[r.qJ[c-1]][x]==qw)return;
check(z,r.qJ[b],a+d-c);check(r.qJ[c-1],x,a+d-b);
}
double ql=qo+min(floorGap,weak)*credit+zx*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>qW){
third=qr;qr=qW;qW=ql;QY=m;ins=v;send=carry;
}else if(ql>qr){third=qr;qr=ql;}
else third=ql;
};
const int H=close?2:zq(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zg)return;
Qj[i]=Zg;qW=qr=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QB=r.at(a-1),tail=r.at(b);
int x=r.qJ[a],y=r.qJ[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qJ[b+k-1]]>a+k-1)break;
qS({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QB]){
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
if(qW>-1e8){
double merit=qW+min(bias,.23*(qW-qr+(close?0:qW-third)));
if(merit>high){
high=merit;qg=QY;qZ=ins;qb=send;
zz=max(zz,high-bias-floorGap*credit-zx);
}
}
};
++Zg;
int rad=narrow?17:close?7:zq(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qJ[cut-1]]){scan(r.zE[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qJ[cut]]){scan(r.zE[v]+1);if(!--cnt)break;}}
if(!qg.end)break;
for(int k:{qg.Q4,qg.Q9,qg.QN,qg.end})ban[r.at(k-1)][r.at(k)]=qw;
auto [a,b,c,d]=qg;
auto qD=[&](int k){return qu[r.at(k-1)][r.at(k)];};
z2-=qD(a)+qD(b)+qD(d)+(b==c?0:qD(c));
r.apply(qg,qZ);
z2+=qD(a)+qD(a+d-c)+qD(d)+(b==c?0:qD(a+d-b));
if(qa.zf()>zA+1e-12){break;}
if(t>=1&&r.value.qj<=qk&&r.value.zf()-z2>zM&&r.value.zf()-z2>qA-.175/n){
zM=r.value.zf()-z2;Qa=z2;branch=r.qJ;
}
if(r.value.zf()<zA-1./n)break;
cut=qb;
}
if(!qi&&tries%87==0)zG(ans,r.qJ,zq(2),stop);
if(tries%232==17&&qz()+.02<stop)communal(qC,qC[min(n-1,cut)],59,min(stop,qz()+.023));
bool win=qa.zf()>zA+1e-12;
if(win){zY=0;zb=max(6,zb-2);}
else if(++zY%84==0)zb=min(19,zb+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zM>qA?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qC=ans;Qf=zP(ans);QF=zC(ans);qA=qa.zf()-QF;
}else if(zM+Qa>zA-.86/n&&zM>qA+drift*log(z8())){
qC=move(branch);qA=zM;QF=Qa;Qf=zP(qC);
}
if(zY&&zY%21==0){
for(int z=0;z<1+zb/7;z++){
int k=1;double qg=-1e9;
for(int x=0;x<25;x++){
int j=1+zq(n-1),u=qC[j-1],v=qC[j];
double s=(.04/n+loss(u,v))/(1+30*n*qu[u][v]);
if(s>qg){qg=s;k=j;}
}
bump(k);
}
QF=zC(qC);qA=Qf.value.zf()-QF;
}
}
reset();
}
void search(){
if(QK()){Qp=true;return;}
const double hard=zL-.015;
double qf=min(hard,max(qz()+.75,zL*.35));
if(!qi) QE(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=hard-.02;
if(range>=n*95&&(qi||zs))qf=min(qf,qz()+.61);
if(qa.qj>qk) rescue(hard);
if(qa.qj>qk||qz()>=qf)return;
QT();
if(qi){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zs){
for(int t=0;t<3&&!Qp&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qo);
qP(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qo==denom)break;
}
}
}
if(Qp)return;
zP Zf(ans);
Zf.z0(min(qf,qz()+.14),16);
if(zs&&qi) zN(min(qf,qz()+.65));
int z5=0;
for(int u=0;u<n;++u) z5+=Hi[u]-Lo[u];
bool zM=!qi&&z5<75*n;
qE Qi=zc;
if(!qi&&z6.qj<qk-qk/200){
for(int za=0;za<4&&qz()<qf*.13;++za){
qE qd=bundles(za<2?zc:ans,.02+za*.019,za%2);
if(eval(qd).qj>qk)continue;
zP q9(qd);
qP(qd);
q9.z0(min(qf,qz()+.023),5);
zG(ans,q9.qJ,za%2,min(qf,qz()+.012));
}
}
double Q1=qa.zf();
int zY=0;
for(int qp=0;qz()<qf;++qp){
if(qa.zf()>Q1+1e-8){Q1=qa.zf();zY=0;}
else ++zY;
if(zY>=5&&qz()>.94&&(n<=68||z5<=9*n))break;
bool qU=!zs&&z6.qj>=qk-qk/200;
if(zM&&!qU&&qp&&qz()+.04<qf)communal(ans,zq(n),91,min(qf,qz()+.029));
if(zM&&!qU&&qz()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qk=min(qp%3==0?620:470,148000/n);
qE q9=Qr(ans,w,Qk,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(q9).qj<=qk){
zP tune(q9);
tune.z0(min(qf,qz()+.03),5);
}
}
if(!qi&&qz()<qf){
int w=qU?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qU?.25:.12)));
}
if(qU&&!qi&&qz()<qf){
int qF=qp%3==0?14:qp%3==1?21:10;
int qt=min(520,106000/n);
Qr(qp%3==0?zc:ans,qF,qt,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qp&&!qi){
double qc=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qc;++k) remix(ans,qc,qU?10:2);
}
if(zs&&qi&&qp) zN(min(qf,qz()+.15));
qE old=ans;
qE qd=ans;
if(qp%4==2&&(qU||qi||qp>4)){
qE qr=(!qU&&!qi)?
bundles(zc,.1,zq(2)):qY(zc,zq(2),.6+z8()*2.);
Sol v=eval(qr);
if(v.qj<=qk){
qP(qr);
qd=move(qr);
} else if(qU) qd=zc;
}
if(qp&&qi&&qp%3==1){
qE qr=matching(max(1,Q+qa.qe.qo),zs?0.:5.,.02*z8(),min(qf,qz()+.12));
if(eval(qr).qj<=qk){
qP(qr);
qd=move(qr);
}
}
zP work(move(qd));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zs&&!qU) slice*=.62;
if(qU) slice*=.83;
if(qU&&!qi) slice*=.45;
if(zM&&!qU) slice*=.68;
double reserve=qi?0.:.10;
Ze(work,min(qf-reserve,qz()+slice),qp);
if(!qi&&qz()<qf){
double qc=min(qf,qz()+.050);
zG(ans,work.qJ,qp&1,qc);
zG(ans,Qi,!(qp&1),qc);
zG(ans,old,qp&1,qc);
Qi=work.qJ;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zP polish(ans);
polish.z0(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qp&&!settled()&&qa.qj<=qk)Zi(zL-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
