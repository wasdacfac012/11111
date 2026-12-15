#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zi = long long;
using qD = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qv = 501;
constexpr zi INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q2 = Clock::now();
double zI = 4.30;
double qA(){ return chrono::duration<double>(Clock::now()-Q2).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int q6(int count){ return (uint64_t(rng())*count)>>32; }
double zW(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q3=0,size=0;
int qb(){
if(q3==size){
size=fread(buffer,1,sizeof buffer,stdin);
q3=0;
if(!size)return -1;
}
return buffer[q3++];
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
} zr;
struct Link{
int qq=0,zu=0;
Link operator+(Link b) const{ return{qq+b.qq,zu+b.zu}; }
Link operator-(Link b) const{ return{qq-b.qq,zu-b.zu}; }
};
struct zC{
zi zB=0,z0=0;
zC operator+(zC b) const{ return{zB+b.zB,z0+b.z0}; }
zC operator-(zC b) const{ return{zB-b.zB,z0-b.z0}; }
};
zi zR(zC a,zC b){ return b.zB*a.z0-a.zB*b.z0; }
int n,Q,Lo[qv],Hi[qv];
zi qj,zj;
double zp;
zC zw[qv];
Link zq[qv][qv];
qD pre[qv],z3[qv],topo;
bitset<qv> q7[qv],succs[qv];
bool qh=true,zo=true;
struct Sol{
zi qi=INF;
Link qe;
double q9() const{
return log(max(1e-100,double(Q+qe.qq))) - qi*zp - qe.zu*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qj||qu.qi>qj)return qi<qu.qi;
return q9()>qu.q9()+1e-13;
}
};
Sol qa,z6;
qD ans,za;
bool readProblem(){
n=zr.qW();
if(n<1||n>=qv)return false;
zi Q6=zr.qW();
qj=zr.qW();
zp=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qW(true);
zw[i]={zr.qW(),zr.qW()};
zj+=Q6*zw[i].z0+zr.qW()*zw[i].zB;
if(zR(zw[i],zw[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qq=zr.qW(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zu=zr.qW(true);
int m=zr.qW();
qh=(m==0);
while (m--){
int u=zr.qW()-1,v=zr.qW()-1;
z3[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qW()-1;
Hi[u]=zr.qW()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q7[u].count()));
for(int v:z3[u]){
q7[v]|=q7[u];
q7[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qP[v]) topo.push_back(v);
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
Sol value{zj,{}};
zi context=0;
bitset<qv> Qi;
int qV=n;
for(int k=0;k<n;++k){
int u=qd[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qi+=context*zw[u].z0;
context+=zw[u].zB;
value.qe=value.qe+zq[qV][u];
qV=u;
}
return value;
}
void qR(const qD& qd){
Sol v=eval(qd);
if(v.qi<z6.qi){
z6=v;
za=qd;
}
if(v.beats(qa)){
qa=v;
ans=qd;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qJ(n),qw(n),qU(all+1);
vector<zi> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
qU[qB]=qU[qB&(qB-1)]+zw[__builtin_ctz(qB)].zB;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qw[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+qU[qB]*zw[u].z0);
}
}
qD zz;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qb=qB|(1<<u);
if(!(qJ[u]&~qB)&&tail[qB]==tail[qb]+qU[qB]*zw[u].z0){
zz.push_back(u);
qB=qb;
break;
}
}
}
qR(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z5,Sol cur,int qT)->void{
if((++calls&4095)==0&&qA()>zI*.55) done=false;
if(!done)return;
if(z5==all){
if(cur.beats(qa)) qR(zz);
return;
}
for(int s=qw[zz.size()]&~z5;s;s&=s-1){
int u=__builtin_ctz(s),qb=z5|(1<<u);
zi qi=cur.qi+qU[z5]*zw[u].z0;
if(qJ[u]&~z5||qi+tail[qb]>qj)continue;
zz.push_back(u);
visit(visit,qb,{qi,cur.qe+zq[qT][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zj,{}},n);
return done;
}
qD qY(const qD& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QG(n),qP(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QG[Qc[u]];
qP[u]=(qg?z3[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QG[i];
QG[i]=i+1-zA;
}
qD result;
int qV=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qc[u]>bound)continue;
Link zQ=qg?zq[u][qV]:zq[qV][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qq/qm-rho*zQ.zu)+.04*zW());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z3[pick])) --qP[v];
for(int j=i+1;j<Qc[pick];++j) --QG[j];
result.push_back(pick);
qV=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qD cover(bool qg=false){
qD qt(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qg?pre[u]:z3[u])) if(Qb[v]!=qy){
Qb[v]=qy;
if(qt[v]<0||self(self,qt[v],qy)){
qt[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qt;
}
qD contract(qD qt,bool qg,bool& unique){
vector<zC> size(zw,zw+n);
vector<qD> zb(n);
for(int i=0;i<n;++i) zb[i]={i};
qD qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!zb[v].empty()){
zi zy=u<0?0:zR(size[u],size[v]);
if(u<0||(qg?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qX:zb[qt[u]];
dest.insert(dest.end(),zb[u].begin(),zb[u].end());
zb[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qg) reverse(qX.begin(),qX.end());
return qX;
}
void Qq(const qD& a,const qD& b,double zm,int Qv){
if(a.empty()||b.empty()||qA()>=zm)return;
const qD* zf[2]={&a,&b};
int QT[qv],where[qv],qJ[qv]={};
int count[2]={int(a.size()),int(b.size())};
zi zB[2][qv]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zf[s])[j];
QT[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zw[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zi qI; int u,to; };
struct Cell{
zi low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zA);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zN=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zf[s])[index],to=at+(s?1:stride);
if(zN<Lo[u]||zN>Hi[u]||qJ[u]>zN-index||grid[to].low==INF)continue;
zi qs=zw[u].z0*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qP++]={qs,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zi Qw=qj-zj-grid[0].low;
qD qd;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qd.push_back(move.u);
at=move.to;
}
qR(qd);
if(Qw<0)return;
vector<array<double,2>> value(zA);
double zH=1,low=1,high=0;
for(int it=0;it<Qv&&qA()<zm;++it){
double qm=max(1,Q+qa.qe.qq);
auto zQ=[&](int u,int v){ return zq[u][v].qq/qm-zq[u][v].zu*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qP ? -1e100:0.;
for(int h=0;h<zd.qP;++h)
future=max(future,zQ(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qI*zp;
}
}
int qV=n;
zi qM=Qw;
qd.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zQ(qV,cell.move[1].u)>value[at][0]+zQ(qV,cell.move[0].u);
if(cell.move[k].qI>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qI;
qV=x.u;
qd.push_back(qV);
at=x.to;
}
qR(qd);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qq==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qD zn,const qD& qb){
int a[3][qv],l[3]={},id[qv],at[qv],need[qv][3]={};
zi sum[3][qv]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qb[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z0=1;
for(int pass=0;pass<9&&qA()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qA()>zI*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zi t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qm-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zw[u].zB)*zw[u].z0*zp*z0;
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
Sol r=eval(q);qR(q);
if(r.qi>qj){z0*=10;continue;}
if(z0>1)return false;
if(qm==Q+r.qe.qq)return true;
qm=max(1,Q+r.qe.qq);
}
return false;
}
double qK[2][qv],QY=1;
bool pr;
template<class F>void QC(F c,double Qz,int Qv,double qV){
double Q0[2][qv]={};
for(int h=0;h<Qv&&qA()<qV;h++){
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
memcpy(qK,Q0,sizeof Q0);
}
void braid(qD zn,const qD& qb,int qz,double z0,double qc,bool rev,double Q4){
int m=zn.size();
if(m<2||m>96||qA()>=qc)return;
int nx[qv],id[qv],Qc[qv],Qo[qv],Qt[qv]={};
qD zf[96];
zC suf[qv];
for(int i=0;i<m;i++){
auto& l=zf[i];
for(int u=zn[i];u>=0;u=qb[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qV=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qV;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zw[u];if(rev)swap(a.z0,a.zB);
suf[u]=suf[qV]+a;Qt[u]=Qt[qV]+1;qV=u;
}
}
static zi D[qv][qv],qI[qv][qv];
static double link[qv][qv];
double qm=max(1,Q+max(qa.qe.qq,60000*(n-1)));
zi q2=zj;
for(int i=0;i<m;i++)for(int u:zf[i]){
q2+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].z0;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q7[x])[y]||Qo[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].z0;
};
zi x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
q2+=D[zf[i][0]][zf[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qq/qm-e.zu*rho;
}
if(m>=5&&m<=25){
QC([&](int i,int j){
return (rev?q7[j][i]:q7[i][j])||Qo[i]+1>Qc[j]||Qo[j]>Qc[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qv][qv],Z[qv][qv],P[qv][qv];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zp*n*z0;};
auto Qz=[&](int p,int q){
if((rev?succs[p]:q7[p])[q]||Qo[p]+1>Qc[q]||Qo[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qz(u,v),Qz(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,qV;zi qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QB[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,q2};
for(int i=0;i<m;i++)first.QB[i]=zf[i][0];
vector<State> qS(1,first),zS;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qz);
uint64_t QP[qv],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QP[i]=zv;}
double Zf=z0*zp;
double bias[qv];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q4/n;
for(int k=0;k<n;k++){
if(qA()>qc)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.QB;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qg!=-1||Qc[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z3[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zi c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qj?p.top.val+link[p.top.qV][u]:-1e90;
double y=p.alt.qs+c<=qj?p.alt.val+link[p.alt.qV][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zf+bias[u]-hold,q.qT,u,q.qs+c};
uint64_t key=p.key^QP[u];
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
if(int(buf.size())>qz){
nth_element(buf.begin(),buf.begin()+qz,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qz);
}
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qS[b.src];t.key=b.key;t.QB[b.i]=nx[t.QB[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->qV});e->qT=hist.size()-1;
}
}
qS.swap(zS);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qD qd;
for(int k=e.qT;k>=0;k=hist[k].qT)qd.push_back(hist[k].u);
if(!rev)reverse(qd.begin(),qd.end());
qR(qd);
}
}
bool QJ(){
qD ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qY(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qD qt=cover();
qD qb(n,-1),zn;
for(int u=0;u<n;++u){
if(qt[u]<0) zn.push_back(u);
else qb[qt[u]]=u;
}
if(zn.size()==1)return qa.qi<=qj;
if(zn.size()==3&&weave(zn,qb))return true;
int z4=0;
for(int u=0;u<n;u++)z4+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z4>60*n){
int m=zn.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qA()<1.6;z++){
braid(zn,qb,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qD zf[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qb[u]) zf[s].push_back(u);
Qq(zf[0],zf[1],min(zI*.65,qA()+.25),22);
}
if(zo)return false;
qD z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qA()<zI*.25;++mode){
bool back=mode%2;
qD forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q4=back?z3[u]:pre[u];
for(int p:q4){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qD qd=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qd[i]]=i;
Sol v=eval(qd);
qR(qd);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qY(qd,back,0));
qR(qY(qd,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zR(zw[x],zw[y])>0;});
qR(qY(ql,false,0));
qR(qY(ql,true,0));
return false;
}
bool Qn=false;
qD matching(double qm,double z0,double noise,double qc,const vector<qD>& pieces={}){
const bool q5=!pieces.empty();
int m=q5?int(pieces.size()):n+1;
auto expand=[&](const qD& qb){
qD qd;
qd.reserve(n);
for(int u=qb[m-1];u!=m-1;u=qb[u]){
if(!q5) qd.push_back(u);
else qd.insert(qd.end(),pieces[u].begin(),pieces[u].end());
}
return qd;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q5){
Link e=zq[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zu-e.qq/qm;
continue;
}
double w=rho*zq[u][v].zu-zq[u][v].qq/qm;
if(u<n&&v<n){
if(q7[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z0*max(0LL,-zR(zw[u],zw[v]))*zp;
}
qs(u,v)=w+noise*zW()/n;
}
vector<int> zV(m,-1),qb(m,-1),qT(m);
vector<double> zk(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zt=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zF=-1;
double QL=0;
while (u!=-1){
double q2=u==QI?0:QL-qs(u,qb[u])+zk[qb[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=q2+qs(u,j)-zk[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qT[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zV[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zt+1e-12)return false;
QL=qE[v];
done[v]=1;
zF=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zk[j]+=qE[j]-QL;
while (zF>=0){
u=qT[zF];
zV[zF]=u;
swap(qb[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qA()>=qc)return{};
if(!augment(row))return{};
}
if(zo&&z0==0&&noise==0&&qm==Q+qa.qe.qq){
double internal=0;
if(q5) for(auto& qd:pieces) for(int i=1;i<int(qd.size());++i){
Link e=zq[qd[i-1]][qd[i]];
internal+=rho*e.zu-e.qq/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qx)->void{
if(qA()>=qc||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qb[i]);
double Q3=log(qm)-1.+Q/qm-sum-z6.qi*zp;
if(Q3<=qa.q9()+1e-12)return;
vector<int> cycle;
bitset<qv> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> QA;
for(int u=i;!Qi[u];u=qb[u]){
Qi.set(u);
++size;
if(!locked[qb[u]]) QA.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qR(expand(qb));
return;
}
if(QA.empty())return;
if(cycle.empty()||QA.size()<cycle.size()) cycle=move(QA);
}
auto oldNext=qb,oldOwner=zV;
auto oldPotential=zk;
int QO=0;
for(int u:cycle){
if(qA()>=qc||explored>40000){complete=false;break;}
int v=qb[u];
qb[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zt=qs(u,v)-zk[v]+Q3-qa.q9();
if(augment(u,zt)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qb=oldNext;
zV=oldOwner;
zk=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qb[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q5&&leafBound<=qa.q9()+1e-11)
Qn=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z7(m,-1);
int zl=0;
for(int i=0;i<m;++i) if(z7[i]<0){
for(int j=i;z7[j]<0;j=qb[j]) z7[j]=zl;
++zl;
}
priority_queue<Join> Q5;
auto qO=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qb[u],y=qb[v];
Q5.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zl>1){
if(qA()>=qc||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z7[u]==z7[v]||qb[u]!=x||qb[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qb[u],qb[v]);
--zl;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qb);
}
void zJ(double qc){
if(n<12)return;
vector<double> z8(n);
qD cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qA()<qc;++iter){
double qm=max(1,Q+qa.qe.qq);
int size=min(n-1,25+q6(min(n,120)));
int center=q6(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zq[u][v].qq/qm-rho*zq[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=zW();
switch (iter%4){
case 0: z+=3.*zQ(u,v);break;
case 1: z-=2.*max({zQ(u,pivot),zQ(pivot,u),zQ(v,pivot),zQ(pivot,v)});break;
case 2: z+=zQ(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z8[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z8[a]<z8[b];});
bitset<qv> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qD> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qR(matching(qm,0.,0.,min(qc,qA()+.014),QQ));
}
}
struct Node{
zi zB,zY;
int begin,end;
};
struct Edge{
int u,to;
zi qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.q9()+1e-11;
}
void zh(vector<Node>& q1,vector<Edge>& qe,double qc,bool qN=false,bool full=false){
auto QN=[&](const qD& zz,zi=INF){
if(qN) qR(qD(zz.rbegin(),zz.rend()));
else qR(zz);
};
int end=q1.size()-1;
q1[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qF=q1[i];
int qR=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(q1[x.to].zY==INF)continue;
x.qI+=q1[x.to].zY;
qF.zY=min(qF.zY,x.qI);
qe[qR++]=x;
}
qF.end=qR;
for(int j=qF.begin;j<qF.end;++j) qe[j].qI-=qF.zY;
}
if(q1[0].zY>=INF)return;
const zi Qk=qj-zj-q1[0].zY;
qD qd;
qd.reserve(n);
for(int i=0;i!=end;){
int e=q1[i].begin;
while (qe[e].qI) ++e;
qd.push_back(qe[e].u);
i=qe[e].to;
}
QN(qd,qj-Qk);
if(Qk<0)return;
vector<zi> QH(q1.size(),INF);
QH[0]=0;
int z5=0;
for(int i=0;i<end;++i){
auto& qF=q1[i];
int begin=qF.begin;
qF.begin=z5;
if(QH[i]<=Qk) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zi qs=QH[i]+x.qI;
if(qs>Qk)continue;
QH[x.to]=min(QH[x.to],qs);
qe[z5++]=x;
}
qF.end=z5;
}
qe.resize(z5);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zi lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qq);
auto zE=[&](int u,int v){
if(qN) swap(u,v);
return zq[u][v].qq/qm-rho*zq[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qA()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qA()>=qc)return;
const auto& qF=q1[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=q1[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zE(x.u,qe[p].u));
x.value=qk-lambda*zp*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zi zP=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qF=q1[i];
int Qm=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zP+=x.qI;
qq+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zi left=Qk;
qd.clear();
int qV=n;
for(int i=0;i!=end;){
const Node& qF=q1[i];
int Qm=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zE(qV,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qd.push_back(x.u);
left-=x.qI;
qV=x.u;
i=x.to;
}
QN(qd,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qq
+zp*(double(Qk)-qj-lambda*zP+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Qk&&(lambda==1||zP==Qk) &&
qm!=max(1,Q+qa.qe.qq)&&pass<4){
qm=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Qk){
lo=lambda; lowGain=qq; lowCost=zP;
} else{
hi=lambda; highGain=qq; highCost=zP;
if(lambda==1||zP==Qk)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qA()>=qc||Qk==0||qm<=1)return;
const double q3=log(qm)-1.+Q/qm-(qj-Qk)*zp;
double zF=qa.q9()-q3;
struct Label{ double zE; zi money; int qb; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qd.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qT,zi cash,double qL)->void{
if((++calls&2047)==0&&(qA()>=qc||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qL>zF+1e-12){
QN(qd);
zF=qa.q9()-q3;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q1[qF].begin;p<q1[qF].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zE(qT,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zp<=zF+1e-12)continue;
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
zi rest=cash-x.qI;
double zG=qL+zE(qT,x.u)-x.qI*zp;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zE>=zG){dominated=true;break;}
if(z.money<=rest&&z.zE<=zG) *link=z.qb;
else link=&z.qb;
}
if(dominated)continue;
labels.push_back({zG,rest,first[p]});
first[p]=int(labels.size())-1;
qd.push_back(x.u);
go(go,x.to,x.u,rest,zG);
qd.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QD(double qc){
using Set=bitset<qv>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qz=0;
for(int u=0;u<n;++u) qz+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qz);
}
if(peak>32&&n>20){
qD qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z5; uint64_t key; };
uint64_t hashes[qv];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qS(1),zS;
vector<Node> q1(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int q2=0;
for(int k=0;k<n;++k){
qD qM;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QU=q1.size();
for(const auto& p:qS){
if((q2&255)==0&&(qA()>qc||qe.size()>680000||q1.size()>240000))return;
q1[q2].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z5[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z5[u]||(q7[u]&~p.z5).any())continue;
if(++branches>30)return;
Set add=p.z5;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zS[table[h]].z5!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zS.size()>=25000)return;
qy[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
q1.push_back({q1[q2].zB+zw[u].zB,INF,0,0});
}
qe.push_back({u,QU+table[h],q1[q2].zB*zw[u].z0,0});
}
q1[q2].end=int(qe.size());
++q2;
}
if(zS.empty())return;
qS.swap(zS);
}
if(qA()<qc&&qS.size()==1) zh(q1,qe,qc,false,true);
}
struct zO{
int Q2,Q7,QM,end;
};
struct zM{
qD qH;
int zN[qv];
zC zg[qv];
Sol value;
double qx=0;
zi Qk;
explicit zM(qD zz):qH(move(zz)),value(eval(qH)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zN[u]=k;
zg[k+1]=zg[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q9(zO m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z3[u]) if(zN[v]>=b&&zN[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zN[v]>=b&&zN[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qH[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qH[k]])return false;
}
return true;
}
double test(zO m,double qn,Sol& q0,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zi Qf=0;
if(!zo){
zC left=zg[b]-zg[a],middle=zg[c]-zg[b],right=zg[d]-zg[c];
Qf=zR(left,middle+right)+zR(middle,right);
}
zi qi=value.qi+Qf;
if(qi>Qk)return qn;
int QB=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zy=zq[QB][u]+zq[y][tail]-zq[QB][x]-zq[v][tail];
if(b==c) zy=zy+zq[v][x]-zq[y][u];
else{
int f=qH[b],l=qH[c-1];
zy=zy+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qf*zp+rho*zy.zu;
if(qi>qj||value.qi>qj)
charge+=qx*zp*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int q2=Q+value.qe.qq;
double gainChange=0;
if(zy.qq){
if(q2>0&&q2+zy.qq>0){
double r=double(zy.qq)/q2;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zy.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QK&&!Q9(m)))return qn;
q0={qi,value.qe+zy};
return deltaScore;
}
void apply(zO m,Sol q0){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q0;
if(value.beats(qa)||value.qi<z6.qi) qR(qH);
}
void zZ(double qc,int sweeps){
Qk=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qD anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qA()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[q6(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qA()>=qc)return;
double qn=1e-13;
Sol q0;
zO qk{};
auto consider=[&](zO m){
Sol zG;
double d=test(m,qn,zG);
if(d>qn){
qn=d;
qk=m;
q0=zG;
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
if(qk.end){
apply(qk,q0);
Qk=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qv],inE[qv];
void QS(){
int z4=0;for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
pr=z4>=70*n&&n>50&&qA()<1.14;
if(pr&&!zo&&qj>=z6.qi&&qj-z6.qi<=qj/82)
QY=clamp(.047*qj/(qj-z6.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qq));
qD s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zR(zw[i],zw[j])>0;});
int loc[qv];
zC cum[qv];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qv][qv];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zu-zq[i][j].qq/qm;
if(!zo){
zC p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zR(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zi d=zR(zw[s[a]],cum[l]-cum[a+1])+zR(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zR(zw[j],zw[i]);
z+=d*zp*.95*QY;
}
ql[i][j]=z;
}
if(pr){
QC([&](int i,int j){
return q7[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q7[j]).any()?0.:-double(ql[i][j]);},zo?.34:.64,15,qA()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q7[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q7[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zO propose(const zM& qd){
int i=q6(n),j=0;
unsigned kind=q6(16);
if(kind<8){
int u=qd.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(q6(wanted.size()),q6(wanted.size()));
j=qd.zN[wanted[z8]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=q6(kind>=6?min(33,n):7);
if(q6(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=q6(n);
else{
int qC=min(n,kind<11?13:49);
j=i+q6(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z4=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+q6(min(z4/2,8));
int right=q6(2)?left:1+q6(min(z4-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+q6(min(z4-1,12));
int k=q6(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QW(zM& r,double temp){
int i=q6(n);
int len=1;
if(q6(3)) len+=q6(min(n-i,q6(3)?4:14));
int e=i+len;
const qD& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zN[p]<i) lo=max(lo,r.zN[p]+1);
for(int s:z3[u]) if(r.zN[s]>=e) hi=min(hi,r.zN[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zQ=[&](int a,int b){
return zq[a][b].qq*slope-zq[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zC load=r.zg[e]-r.zg[i];
double zc[qv];
zi spare=r.Qk-r.value.qi;
zc[i]=insert(r.at(i-1),r.at(e));
double qk=zc[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zi qs=zR(r.zg[i]-r.zg[j],load);
zc[j]=qs<=spare?insert(r.at(j-1),u)-qs*zp:-1e80;
qk=max(qk,zc[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zi qs=zR(load,r.zg[j+len]-r.zg[e]);
zc[j]=qs<=spare?insert(u,r.at(j+len))-qs*zp:-1e80;
qk=max(qk,zc[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zc[j]+9*temp>qk) sum+=exp((zc[j]-qk)/temp);
zc[j]=sum;
}
int j=lower_bound(zc+lo,zc+hi+1,zW()*sum)-zc;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol q0;
if(r.test(m,-1e50,q0,true)>-1e50) r.apply(m,q0);
}
void zD(qD a,qD b,bool qg,double qc){
if(a==b||qA()>=qc)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qv],ib[qv];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qb;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(12*n);
qe.reserve(20*n);
q1.push_back({0,INF,0,0});
int index[qv]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qA()>=qc)return;
int q3=q1.size();
qb.clear();
for(auto Q8:qS){
int x=Q8.x,y=Q8.y;
q1[at].begin=int(qe.size());
auto extend=[&](int u){
int zN=qg?n-1-k:k;
if(zN<Lo[u]||zN>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q8=zw[u];
if(qg) swap(q8.zB,q8.z0);
if(index[i]<q3){
index[i]=int(q1.size());
q1.push_back({q1[at].zB+q8.zB,INF,0,0});
qb.push_back({i,j});
}
qe.push_back({u,index[i],q1[at].zB*q8.z0,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q1[at++].end=int(qe.size());
}
if(qb.empty())return;
qS.swap(qb);
}
zh(q1,qe,qc,qg);
}
void bridge(zM& r,double temp){
int k=q6(n),u=r.qH[k];
bool qg=q6(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(q6(adj.size()),q6(adj.size()))],j=r.zN[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO qk{};
Sol pick;
double zI=temp*log(zW());
auto qO=[&](zO m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;qk=m;pick=val;}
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
qO({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qO({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qO({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qO({j,k+1-h,k+1-h,k+1});
}
}
if(qk.end) r.apply(qk,pick);
}
void Zc(zM& qX,double qc,int qo){
double begin=qA();
if(qc<=begin)return;
bool qZ=!zo&&z6.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zo&&qh) heat*=.48;
if(!zo&&qh&&!qo) heat=.094/n;
if(!qZ&&!zo&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qD checkpoint=qX.qH;
qX.Qk=qZ&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qA()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qZ||zo?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qZ){
qD qa=ans;
zD(qa,qX.qH,qo&1,min(qc,qA()+.006));
zD(checkpoint,qX.qH,!(qo&1),min(qc,qA()+.006));
checkpoint=qX.qH;
nextJoin+=.16;
}
qX.qx=5+200*t*t*t;
if(t>.83&&qX.value.qi>qj) qX=zM(ans);
if(t>.83) qX.Qk=qj;
if(!qZ&&!zo){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QW(qX,temp*.92);
}
for(int q8=0,zA=qZ||zo?1024:448;q8<zA;++q8){
zO move=propose(qX);
if(!move.end)continue;
Sol q0;
double zt=temp*log(zW());
if(qX.test(move,zt,q0)>zt) qX.apply(move,q0);
}
}
}
qD Qp(qD ref,int qC,int qz,bool qN,double z0,
double bias,double qc,bool zU=false){
using zL=uint64_t;
if(qA()>=qc||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qv],rel[qv],Qc[qv];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qN?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qC,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qN?zq[v][u]:zq[u][v];
return n*(e.qq/qm-rho*e.zu);
};
double row[qv]={},col[qv]={};
for(int q8=0;q8<4&&bias>0;++q8){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q8&1)?b:a,v=(q8&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qN?q7[v][u]:q7[u][v]))continue;
double z=worth(u,v)-((q8&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q8&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q5((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q5[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zg{int u,ze;};
struct End{double qL;int u,ze;};
struct Group{zL qB;End qk,qu;};
vector<Zg> history;
history.reserve(2*qz*n);
vector<Group> qG,qb;
const End empty{-1e80,n,-1};
qG.push_back({(zL(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qC+8)) size*=2;
vector<int> Q1(size,-1),qy(size,-1);
vector<zL> keys(size);
qb.reserve(qz*(qC+2));
vector<Node> q1;
vector<Edge> qe;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zX;
int Qd=0;
if(zU){
q1.reserve(n*qz+1);
q1.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qC+2));
zX.resize(qz*(qC+2)+1);
}
const double Zf=(qN?-1.:1.)*n*z0*zp;
for(int k=0;k<n;++k){
if((k&3)==0&&qA()>=qc)return{};
int left=k-qC,right=min(n-1,k+qC);
zL need[64]={},zm[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zm[max(0,Qc[u]-k)]|=zL(1)<<p;
for(int a:(qN?z3[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zm[d]|=zm[d-1];
qb.clear();
list.clear();
for(const Group& g:qG){
zL z2=full&~g.qB;
zL qw=z2&released;
if(!(g.qB&1)) qw&=1;
for(int d=0;d<qC&&qw;++d){
zL Ql=z2&zm[d];
if(__builtin_popcountll(Ql)>=d+1){qw&=Ql;break;}
}
if(!qw)continue;
const double* a=&q5[g.qk.u*(n+1)];
const double* b=&q5[g.qu.u*(n+1)];
zC crossed;
while (qw){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zL bit=zL(1)<<p;
z2^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qL+a[u],t=g.qu.qL+b[u];
double value=max(s,t)-Zf*zR(crossed,zw[u]);
if(k==n-1) value+=q5[u*(n+1)+n];
End end{value,u,s>=t?g.qk.ze:g.qu.ze};
zL zd=(g.qB|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qb[Q1[h]].qB!=zd) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zd;
Q1[h]=int(qb.size());
qb.push_back({zd,end,empty});
} else{
auto& e=qb[Q1[h]];
if(end.qL>e.qk.qL){e.qu=e.qk;e.qk=end;}
else if(end.qL>e.qu.qL) e.qu=end;
}
if(zU) list.push_back({Qd+int(&g-qG.data()),u,Q1[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qb.empty())return{};
if(int(qb.size())>qz){
nth_element(qb.begin(),qb.begin()+qz,qb.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zU){
zL Qe=(zL(1)<<qC)-1;
for(int i=qz;i<int(qb.size());++i) if(qb[i].qB==Qe){
swap(qb[i],qb[qz-1]);
break;
}
}
qb.resize(qz);
}
if(zU){
int q3=q1.size();
q1.resize(q3+qb.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qb.size());++i){
zL key=qb[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zX[Q1[h]]=q3+i;
}
int it=0;
for(int j=Qd;j<q3;++j){
Node& qF=q1[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.zd];
if(to<0)continue;
int u=x.u;
zC q8=zw[u];
if(qN) swap(q8.zB,q8.z0);
q1[to].zB=qF.zB+q8.zB;
qe.push_back({u,to,qF.zB*q8.z0,0});
}
qF.end=qe.size();
}
Qd=q3;
if(qe.size()>850000)return{};
}
for(auto& g:qb){
auto save=[&](End& e){
history.push_back({e.u,e.ze});
e.ze=int(history.size())-1;
};
save(g.qk);
if(g.qu.qL>-1e75) save(g.qu);
}
qG.swap(qb);
}
qD qd;
for(int i=qG[0].qk.ze;i>=0;i=history[i].ze) qd.push_back(history[i].u);
if(!qN) reverse(qd.begin(),qd.end());
qR(qd);
if(zU&&qA()<qc) zh(q1,qe,qc,qN);
return qd;
}
void bandSearch(qD q2,int w,double qc){
if(qA()>=qc||q2.empty())return;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(65536);
qe.reserve(230000);
q1.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qb;
vector<int> lookup(1<<(2*w),-1);
int where[qv],qJ[qv];
for(int k=0;k<n;++k) where[q2[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qA()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=q2[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qJ[j-left]=qB;
}
int nextLayer=q1.size();
qb.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=q2[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
q1[id].begin=qe.size();
zi zB=q1[id].zB;
unsigned q4=(qB&1)?qw&~qB:qw&1;
for(;q4;q4&=q4-1){
int j=__builtin_ctz(q4);
if(qJ[j]&~qB)continue;
int u=q2[left+j],zd=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=q1.size();
q1.push_back({zB+zw[u].zB,INF,0,0});
qb.push_back(zd);
}
qe.push_back({u,lookup[zd],zB*zw[u].z0,0});
}
q1[id].end=qe.size();
}
masks.swap(qb);
if(qe.size()>800000||masks.empty())return;
}
zh(q1,qe,qc);
}
void remix(const qD& qd,double qc,int Qv){
qD zf[2];
int run=1+q6(6),QT=0;
for(int u:qd){
if(!q6(run)) QT^=1;
zf[QT].push_back(u);
}
Qq(zf[0],zf[1],qc,Qv);
}
void rescue(double qc){
for(int k=0;k<90&&qA()<qc&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q1=back?pre:z3;
for(int u:topo){
auto& qe=q1[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[q6(i+1)]);
}
qD qd=contract(cover(back),back,unique);
qR(qd);
if(qa.qi>qj) qR(qY(qd,back,0));
}
for(int it=0;qa.qi>qj&&qA()<qc;++it){
if(!za.empty()){
zM work(za);
work.zZ(min(qc,qA()+.08),12);
if(qa.qi>qj) bandSearch(za,4,qc);
if(qa.qi>qj&&qA()<qc)
Qp(za,14+it%3*5,160,it%2,1e11,0.,min(qc,qA()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qA()<qc;++t) remix(za,qc,0);
}
if(qa.qi<=qj)return;
qD qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q4=back?z3[u]:pre[u];
if(!q4.empty()) qt[u]=q4[q6(q4.size())];
}
qD qd=contract(qt,back,unique);
qR(qd);
for(int dir=0;dir<2;++dir){
qD q0=qY(qd,dir,0);
qR(q0);
if(qa.qi<=qj)return;
if(!q0.empty()&&qA()<qc){
zM repair(q0);
repair.zZ(min(qc,qA()+.04),8);
}
}
}
}
qD bundles(const qD& Qe,double jitter,bool inverse){
struct Block{
qD qd;
int rel,Qc;
double center;
bitset<qv> in,qT,qb;
};
vector<Block> zb(n);
int zV[qv],Qr[qv];
for(int k=0;k<n;++k){
int u=Qe[k];
zV[u]=u;
Qr[u]=k;
auto& b=zb[u];
b.qd={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qT=q7[u]; b.qb=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zq[u][v].qq/max(1.,Q+88000.*(n-1))-zq[u][v].zu*rho);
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
double zy=qL-.5*(row+col);
double zH=zy+.27*qL+jitter*(zW()-.5);
zH-=.12*abs(Qr[u]-Qr[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=zb[a];auto& y=zb[b];
int len=x.qd.size(),sz=len+y.qd.size();
if(sz>30||x.qd.back()!=u||y.qd.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z3=(x.qb|y.qb)&~all;
if((pre&z3).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z3.count())});
if(lo>hi)continue;
for(int z:y.qd) zV[z]=a;
x.qd.insert(x.qd.end(),y.qd.begin(),y.qd.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qT=pre;x.qb=z3;
x.center+=y.center;
y.qd.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=zb[a];
if(b.qd.empty())continue;
double k=b.center/b.qd.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qd.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qD hint;
for(auto [t,a]:sorted){
auto& qd=zb[a].qd;
hint.insert(hint.end(),qd.begin(),qd.end());
}
return qY(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qA()>=stop)return;
double begin=qA();
int tries=0;
static int ban[qv][qv];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qv]={},in[qv]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qq*denom-z.zu*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qK[0][i];
in[i]=.095*in[i]+1.81*qK[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z4=0; for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
bool narrow=z4<n*100;
double qm=heat/n;
int Qi[qv]={},Ze=0;
qD qG=ans;
double qT=qa.q9();
static float qs[qv][qv];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qv][qv];
vector<pair<int,int>> touched;
auto zA=[&](const qD& a){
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
int zK=0,qU=6;
struct Person{
int qb[qv]={};
double quality;
Person(const qD& s){
int qV=n;
for(int j:s){qb[qV]=j;qV=j;}
qb[qV]=n;
quality=eval(s).q9();
}
};
vector<Person> qp;
qp.reserve(12);
qp.emplace_back(ans);
static float velocity[qv][qv];
int Qy=0;
zM Qu(ans);
double QE=0;
while(qA()<stop){
double rent=0;
if(QY>1){
qT=Qu.value.q9()-QE;
rent=(QY-1)*zp*clamp(6.2*(stop-qA())/(stop-begin)-.54,0.,1.);
}
zM r=Qu;
double z1=QE,Qa=0;
qD branch;
double zT=-1e90;
double zx=qa.q9();
++tries;++qy;
int op=0;
double ticket=zW()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+q6(qU);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=q6(2);
double zs=qm*(.3+zW())*(1.25-.82*(qA()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=q6(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zN[list[q6(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=q6(n+1-l);
if(q6(2))cut+=l;
}
for(int z=op==1?2+q6(14):0;z>0;--z){
int k=1+q6(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
if(tries%39==12||zK==339){
Person v(Qu.qH);
int d=n+2,j=0;
for(int i=0;i<int(qp.size());i++){
int q=0;for(int k=0;k<=n;k++)q+=qp[i].qb[k]!=v.qb[k];
if(q<d)d=q,j=i;
}
if(d<=5){
if(v.quality>qp[j].quality)qp[j]=v;
}else if(qp.size()<11)qp.push_back(v);
else if(v.quality>qp[j].quality||q6(3)==0)qp[j]=v;
else{
int a=q6(qp.size()),b=q6(qp.size());
if(qp[a].quality>qp[b].quality)a=b;
if(v.quality>qp[a].quality)qp[a]=v;
}
}
if(qp.size()>=4&&tries%23==5){
int a=q6(qp.size()),b,c;
do b=q6(qp.size());while(a==b);
do c=q6(qp.size());while(a==c||b==c);
if(qp[b].quality<qp[c].quality&&q6(3))swap(b,c);
Person q2(Qu.qH);
double F=.32+.68*zW(),factor=(.038+.105*zW())/n;
int picked=-1,qU=0;
for(int i=0;i<=n;i++){
fill_n(velocity[i],n+1,0.);
if(q6(10)>=7)continue;
velocity[i][qp[a].qb[i]]+=factor;
velocity[i][qp[b].qb[i]]+=factor*F;
velocity[i][qp[c].qb[i]]-=factor*F;
velocity[i][q2.qb[i]]-=factor;
if(velocity[i][q2.qb[i]]<0&&!q6(++qU))picked=i;
}
Qy=4+q6(7);
if(picked>=0)cut=picked==n?0:Qu.zN[picked]+1;
}else if(Qy)Qy--;
r.Qk=qj+qj/800;
r.qx=3;
if(QY>1||(!narrow&&q6(8))){
struct Zb{
zM r;
int Ql;
double qx;
};
struct Pick{
zO m;Sol v;
int qb,who,u,vv;
double qL,tax;
};
vector<Zb> qS,QF;
qS.reserve(10);QF.reserve(10);
qS.push_back({Qu,cut,QE});
double QX=.81+.14*zW();
int Qj=4+q6(4);
static int Qb[qv][qv];
for(int z=0;z<min(Qx,17)&&qA()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qF=qS[j];auto& p=qF.r;
int k=qF.Ql;
Qb[p.at(k-1)][p.at(k)]=qy;
double q2=p.value.q9()-qF.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qy)return;
zi Qf=mode==0?0:zR(p.zg[b]-p.zg[a],p.zg[d]-p.zg[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=q2+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qf*zp;
double val=q+QX*loss(u,v)-rent*(p.value.qi+Qf-Qu.value.qi);
if(Qy)val+=velocity[l][y]+velocity[m][t]+velocity[h][x]-velocity[l][x]-velocity[m][y]-velocity[h][t];
if(val+.3*zs<=qn)return;
val+=.3*zs*zW();
if(val<=qn)return;
int zN=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zN=r;break;}
if(zN<num&&val<=top[zN].qL)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qx+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zN==num)num=min(num+1,Qj);
while(zN&&top[zN-1].qL<val){top[zN]=top[zN-1];zN--;}
top[zN]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qL;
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
add(p.zN[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zN[v],false);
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
int i=p.zN[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zN[u]+1;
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
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QF.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QF.push_back({qS[p.who].r,p.qb,p.tax});
auto& row=QF.back().r;
row.apply(p.m,p.v);
double qL=p.v.q9()-p.tax-rent*(p.v.qi-Qu.value.qi);
if(qL>max(zT,qT-.16/n)){zT=qL;branch=row.qH;Qa=p.tax;}
}
if(qa.q9()>zx+1e-12)break;
qS.swap(QF);
}
}else
for(int t=0;t<Qx&&qA()<stop;t++){
zO qk{};
Sol q0;
double high=-1e9,zt=-(t?.62:.48)/n;
int qb=-1;
double ze=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zO QV{};
double bias=.019/n;
auto qO=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zy=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zy+=qs[z][x]-qs[y][u];
else zy+=qs[z][r.qH[b]]+qs[r.qH[c-1]][x]-qs[y][r.qH[b]]-qs[r.qH[c-1]][u];
zC X=r.zg[b]-r.zg[a],Y=r.zg[c]-r.zg[b],Z=r.zg[d]-r.zg[c];
zi dc=zR(X,Y+Z)+zR(Y,Z);
zi qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qq=zy-zp*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qq<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qy)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qy||ban[r.qH[c-1]][x]==qy)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qq+min(floorGap,weak)*credit+zs*zW();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>ze){
third=qu;qu=ze;ze=ql;QV=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:q6(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Ze)return;
Qi[i]=Ze;ze=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QB=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QB]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qH[a-k]]<b-k)break;
qO({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qH[a+k]]>a)continue;
qO({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qH[b-k-1]]<b-1)continue;
qO({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qO({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qO({a,a+2,b,b+2});
if(!close){qO({a,a+1,b,b+2});qO({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qO({a,a+1,b,b+i});
qO({a,a+2,b,b+i});
if(b-a>i){qO({a,a+i,b,b+1});qO({a,a+i,b,b+i});}
}
}
}
}
if(ze>-1e8){
double merit=ze+min(bias,.23*(ze-qu+(close?0:ze-third)));
if(merit>high){
high=merit;qk=QV;q0=ins;qb=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Ze;
int rad=narrow?17:close?7:q6(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zN[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zN[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q2,qk.Q7,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z1-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,q0);
z1+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.q9()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.q9()-z1>zT&&r.value.q9()-z1>qT-.175/n){
zT=r.value.q9()-z1;Qa=z1;branch=r.qH;
}
if(r.value.q9()<zx-1./n)break;
cut=qb;
}
if(!qh&&tries%87==0)zD(ans,r.qH,q6(2),stop);
bool win=qa.q9()>zx+1e-12;
if(win){zK=0;qU=max(6,qU-2);}
else if(++zK%84==0)qU=min(19,qU+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zT>qT?2:.28);
if(win||zK>=340){
if(zK>=340||touched.size()>30)reset();
zK=0;qG=ans;Qu=zM(ans);QE=zA(ans);qT=qa.q9()-QE;
}else if(zT+Qa>zx-.86/n&&zT>qT+drift*log(zW())){
qG=move(branch);qT=zT;QE=Qa;Qu=zM(qG);
}
if(zK&&zK%21==0){
for(int z=0;z<1+qU/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+q6(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QE=zA(qG);qT=Qu.value.q9()-QE;
}
}
reset();
}
void search(){
if(QJ()){Qn=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qA()+.75,zI*.35));
if(!qh) QD(min(hard*.2,qA()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zo))qf=min(qf,qA()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qA()>=qf)return;
QS();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zo){
for(int t=0;t<3&&!Qn&&qA()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qR(matching(denom,0.,0.,min(qf*.30,qA()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qn)return;
zM Zd(ans);
Zd.zZ(min(qf,qA()+.14),16);
if(zo&&qh) zJ(min(qf,qA()+.65));
int z4=0;
for(int u=0;u<n;++u) z4+=Hi[u]-Lo[u];
bool zT=!qh&&z4<75*n;
qD Qh=za;
if(!qh&&z6.qi<qj-qj/200){
for(int q8=0;q8<4&&qA()<qf*.13;++q8){
qD qd=bundles(q8<2?za:ans,.02+q8*.019,q8%2);
if(eval(qd).qi>qj)continue;
zM zv(qd);
qR(qd);
zv.zZ(min(qf,qA()+.023),5);
zD(ans,zv.qH,q8%2,min(qf,qA()+.012));
}
}
double QZ=qa.q9();
int zK=0;
for(int qo=0;qA()<qf;++qo){
if(qa.q9()>QZ+1e-8){QZ=qa.q9();zK=0;}
else ++zK;
if(zK>=5&&qA()>.94&&(n<=68||z4<=9*n))break;
bool qZ=!zo&&z6.qi>=qj-qj/200;
if(zT&&!qZ&&qA()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qD zv=Qp(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qA()+.50),true);
if(eval(zv).qi<=qj){
zM tune(zv);
tune.zZ(min(qf,qA()+.03),5);
}
}
if(!qh&&qA()<qf){
int w=qZ?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qA()+(qZ?.25:.12)));
}
if(qZ&&!qh&&qA()<qf){
int qC=qo%3==0?14:qo%3==1?21:10;
int qz=min(520,106000/n);
Qp(qo%3==0?za:ans,qC,qz,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qA()+.49),true);
}
if(qo&&!qh){
double qc=min(qf,qA()+.035);
for(int k=0;k<3&&qA()<qc;++k) remix(ans,qc,qZ?10:2);
}
if(zo&&qh&&qo) zJ(min(qf,qA()+.15));
qD old=ans;
qD qd=ans;
if(qo%4==2&&(qZ||qh||qo>4)){
qD qu=(!qZ&&!qh)?
bundles(za,.1,q6(2)):qY(za,q6(2),.6+zW()*2.);
Sol v=eval(qu);
if(v.qi<=qj){
qR(qu);
qd=move(qu);
} else if(qZ) qd=za;
}
if(qo&&qh&&qo%3==1){
qD qu=matching(max(1,Q+qa.qe.qq),zo?0.:5.,.02*zW(),min(qf,qA()+.12));
if(eval(qu).qi<=qj){
qR(qu);
qd=move(qu);
}
}
zM work(move(qd));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qZ) slice*=.62;
if(qZ) slice*=.83;
if(qZ&&!qh) slice*=.45;
if(zT&&!qZ) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qf-reserve,qA()+slice),qo);
if(!qh&&qA()<qf){
double qc=min(qf,qA()+.050);
zD(ans,work.qH,qo&1,qc);
zD(ans,Qh,!(qo&1),qc);
zD(ans,old,qo&1,qc);
Qh=work.qH;
}
if(qA()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.zZ(min(qf,qA()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qi<=qj)Zh(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
