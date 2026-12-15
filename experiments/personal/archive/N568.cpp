#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qD = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qz = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zI = 4.30;
double qw(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zr(int count){ return (uint64_t(rng())*count)>>32; }
double z7(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t qZ=0,size=0;
int qd(){
if(qZ==size){
size=fread(buffer,1,sizeof buffer,stdin);
qZ=0;
if(!size)return -1;
}
return buffer[qZ++];
}
zg qT(bool QM=false){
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
} zq;
struct Link{
int qp=0,zu=0;
Link operator+(Link b) const{ return{qp+b.qp,zu+b.zu}; }
Link operator-(Link b) const{ return{qp-b.qp,zu-b.zu}; }
};
struct zw{
zg zB=0,zY=0;
zw operator+(zw b) const{ return{zB+b.zB,zY+b.zY}; }
zw operator-(zw b) const{ return{zB-b.zB,zY-b.zY}; }
};
zg zD(zw a,zw b){ return b.zB*a.zY-a.zB*b.zY; }
int n,Q,Lo[qz],Hi[qz];
zg qj,zh;
double zo;
zw zp[qz];
Link zm[qz][qz];
qD pre[qz],z1[qz],topo;
bitset<qz> q2[qz],succs[qz];
bool qi=true,zn=true;
struct Sol{
zg qg=INF;
Link qe;
double q9() const{
return log(max(1e-100,double(Q+qe.qp))) - qg*zo - qe.zu*rho;
}
bool beats(const Sol& qt) const{
if(qg==INF)return false;
if(qg>qj||qt.qg>qj)return qg<qt.qg;
return q9()>qt.q9()+1e-13;
}
};
Sol qa,z4;
qD ans,q5;
bool readProblem(){
n=zq.qT();
if(n<1||n>=qz)return false;
zg Q4=zq.qT();
qj=zq.qT();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qT(true);
zp[i]={zq.qT(),zq.qT()};
zh+=Q4*zp[i].zY+zq.qT()*zp[i].zB;
if(zD(zp[i],zp[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zm[i][j].qp=zq.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zm[i][j].zu=zq.qT(true);
int m=zq.qT();
qi=(m==0);
while (m--){
int u=zq.qT()-1,v=zq.qT()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qS(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qT()-1;
Hi[u]=zq.qT()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qS[u]=pre[u].size();
if(!qS[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q2[u].count()));
for(int v:z1[u]){
q2[v]|=q2[u];
q2[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qS[v]) topo.push_back(v);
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
Sol eval(const qD& qb){
if(int(qb.size())!=n)return{};
Sol value{zh,{}};
zg context=0;
bitset<qz> Qi;
int q7=n;
for(int k=0;k<n;++k){
int u=qb[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qg+=context*zp[u].zY;
context+=zp[u].zB;
value.qe=value.qe+zm[q7][u];
q7=u;
}
return value;
}
void qP(const qD& qb){
Sol v=eval(qb);
if(v.qg<z4.qg){
z4=v;
q5=qb;
}
if(v.beats(qa)){
qa=v;
ans=qb;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qJ(n),qu(n),q4(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qu[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q4[qB]=q4[qB&(qB-1)]+zp[__builtin_ctz(qB)].zB;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qu[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q4[qB]*zp[u].zY);
}
}
qD zz;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qu[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qJ[u]&~qB)&&tail[qB]==tail[qd]+q4[qB]*zp[u].zY){
zz.push_back(u);
qB=qd;
break;
}
}
}
qP(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qO)->void{
if((++calls&4095)==0&&qw()>zI*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qP(zz);
return;
}
for(int s=qu[zz.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qd=z3|(1<<u);
zg qg=cur.qg+q4[z3]*zp[u].zY;
if(qJ[u]&~z3||qg+tail[qd]>qj)continue;
zz.push_back(u);
visit(visit,qd,{qg,cur.qe+zm[qO][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qD qV(const qD& hint,bool qh,double focus){
vector<int> z8(n),rel(n),QF(n),qS(n),z6(n);
for(int k=0;k<n;++k){
int u=hint[k];
z6[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
z8[u]=qh?n-1-Lo[u]:Hi[u];
++QF[z8[u]];
qS[u]=(qh?z1[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QF[i];
QF[i]=i+1-zA;
}
qD result;
int q7=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qS[u]||rel[u]>i||z8[u]>bound)continue;
Link zP=qh?zm[u][q7]:zm[q7][u];
double bid=-double(z6[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zu)+.04*z7());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qS[pick]=-1;
for(int v:(qh?pre[pick]:z1[pick])) --qS[v];
for(int j=i+1;j<z8[pick];++j) --QF[j];
result.push_back(pick);
q7=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qD cover(bool qh=false){
qD qs(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qx)->bool{
for(int v:(qh?pre[u]:z1[u])) if(Qb[v]!=qx){
Qb[v]=qx;
if(qs[v]<0||self(self,qs[v],qx)){
qs[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qs;
}
qD contract(qD qs,bool qh,bool& unique){
vector<zw> size(zp,zp+n);
vector<qD> q6(n);
for(int i=0;i<n;++i) q6[i]={i};
qD qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q6[v].empty()){
zg zy=u<0?0:zD(size[u],size[v]);
if(u<0||(qh?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qU:q6[qs[u]];
dest.insert(dest.end(),q6[u].begin(),q6[u].end());
q6[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qh) reverse(qU.begin(),qU.end());
return qU;
}
void Qq(const qD& a,const qD& b,double zk,int Qu){
if(a.empty()||b.empty()||qw()>=zk)return;
const qD* zd[2]={&a,&b};
int QR[qz],where[qz],qJ[qz]={};
int count[2]={int(a.size()),int(b.size())};
zg zB[2][qz]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zd[s])[j];
QR[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zp[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zg qI; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qS=0;
};
vector<Cell> grid(zA);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zM=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zd[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qJ[u]>zM-index||grid[to].low==INF)continue;
zg qr=zp[u].zY*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qS++]={qr,u,to};
}
for(int k=0;k<state.qS;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qw=qj-zh-grid[0].low;
qD qb;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qb.push_back(move.u);
at=move.to;
}
qP(qb);
if(Qw<0)return;
vector<array<double,2>> value(zA);
double zH=1,low=1,high=0;
for(int it=0;it<Qu&&qw()<zk;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zm[u][v].qp/qm-zm[u][v].zu*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qS;++k){
const Step& x=cell.move[k];
const auto& za=grid[x.to];
double future=za.qS ? -1e100:0.;
for(int h=0;h<za.qS;++h)
future=max(future,zP(x.u,za.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qI*zo;
}
}
int q7=n;
zg qM=Qw;
qb.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qS==2){
k=value[at][1]+zP(q7,cell.move[1].u)>value[at][0]+zP(q7,cell.move[0].u);
if(cell.move[k].qI>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qI;
q7=x.u;
qb.push_back(q7);
at=x.to;
}
qP(qb);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qp==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qD zl,const qD& qd){
int a[3][qz],l[3]={},id[qz],at[qz],need[qz][3]={};
zg sum[3][qz]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zl[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zp[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zY=1;
for(int pass=0;pass<9&&qw()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qw()>zI*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zg t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zm[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zp[u].zB)*zp[u].zY*zo*zY;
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
Sol r=eval(q);qP(q);
if(r.qg>qj){zY*=10;continue;}
if(zY>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qK[2][qz],QW=1;
bool pr;
template<class F>void QA(F c,double Qy,int Qu,double q7){
double QY[2][qz]={};
for(int h=0;h<Qu&&qw()<q7;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qk[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QY[1-a][j];
if(q<=qk[9])continue;
int k=9;
while(k&&q>qk[k-1])qk[k]=qk[k-1],k--;
qk[k]=q;
}
double v=qk[9];
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qy;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qK,QY,sizeof QY);
}
void braid(qD zl,const qD& qd,int qy,double zY,double qc,bool rev,double Q2){
int m=zl.size();
if(m<2||m>96||qw()>=qc)return;
int nx[qz],id[qz],z8[qz],Qo[qz],Qt[qz]={};
qD zd[96];
zw suf[qz];
for(int i=0;i<m;i++){
auto& l=zd[i];
for(int u=zl[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q7=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q7;id[u]=i;
z8[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zw a=zp[u];if(rev)swap(a.zY,a.zB);
suf[u]=suf[q7]+a;Qt[u]=Qt[q7]+1;q7=u;
}
}
static zg D[qz][qz],qI[qz][qz];
static double link[qz][qz];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zg zc=zh;
for(int i=0;i<m;i++)for(int u:zd[i]){
zc+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].zY;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q2[x])[y]||Qo[x]>=z8[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].zY;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zc+=D[zd[i][0]][zd[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zm[v][u]:zm[u][v];
link[u][v]=e.qp/qm-e.zu*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q2[j][i]:q2[i][j])||Qo[i]+1>z8[j]||Qo[j]>z8[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qz][qz],Z[qz][qz],P[qz][qz];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zo*n*zY;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q2[p])[q]||Qo[p]+1>z8[q]||Qo[q]>z8[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qO,q7;zg qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qv[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qO,u;};
vector<Record> hist;hist.reserve(2*qy*n);
State first{};first.alt=nil;first.top={0,-1,n,zc};
for(int i=0;i<m;i++)first.Qv[i]=zd[i][0];
vector<State> qA(1,first),zQ;
int size=1;while(size<2*m*qy)size*=2;
vector<int> qx(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qy);
uint64_t QN[qz],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QN[i]=zv;}
double Zd=zY*zo;
double bias[qz];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q2/n;
auto extend=[&](const End &e,int Qd){
if(qa.qg>qj||e.qO<0)return;
qD qb=ans;if(rev)reverse(qb.begin(),qb.end());
int qG[qz],j=Qd;
for(int r=e.qO;r>=0;r=hist[r].qO)qG[--j]=hist[r].u;
if(j)return;
Sol q=qa;
int late=0;
auto val=[&](int x,int y){return rev?zm[y][x]:zm[x][y];};
auto get=[&](int i){return i<0||i>=n?n:qb[i];};
for(int i=0;i<Qd;i++){
int u=qG[i],r=i;
while(qb[r]!=u)r++;
if(r==i)continue;
int l=get(i-1),v=get(i),h=qb[r-1],t=get(r+1);
q.qe=q.qe+val(l,u)+val(u,v)+val(h,t)-val(l,v)-val(h,u)-val(u,t);
zw block{};
late-=r>z8[u];
for(int k=r;k>i;k--){
int x=qb[k-1];late+=k-1==z8[x];block=block+zp[x];qb[k]=x;
}
qb[i]=u;
q.qg+=rev?zD(zp[u],block):zD(block,zp[u]);
if(!late&&q.beats(qa)){
if(rev)reverse(qb.begin(),qb.end());
qP(qb);
if(rev)reverse(qb.begin(),qb.end());
}
}
};
for(int k=0;k<n;k++){
if(qw()>qc)return;
buf.clear();
for(int s=0;s<int(qA.size());s++){
const auto& p=qA[s];auto a=p.Qv;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z8[a[i]]<=k){
if(Qg!=-1||z8[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.q7][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.q7][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qO,u,q.qr+c};
uint64_t key=p.key^QN[u];
int h=key&(size-1);
while(qx[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qx[h]!=k){
qx[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qy){
nth_element(buf.begin(),buf.begin()+qy,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qy);
}
zQ.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zQ[j];
t=qA[b.src];t.key=b.key;t.Qv[b.i]=nx[t.Qv[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qO,e->q7});e->qO=hist.size()-1;
}
}
qA.swap(zQ);
if(efit&&qa.qg<=qj&&k>25&&(k%41==12||qw()>qc-.008||k==n-1)){
int count=min(18,int(qA.size()));
nth_element(qA.begin(),qA.begin()+count,qA.end(),[](auto& a,auto& b){return a.top.val>b.top.val;});
for(int d=0;d<count;d++)extend(qA[d].top,k+1);
if(k==n-1||qw()>=qc-.005)break;
}
}
for(int i=0;i<m;i++)if(qA[0].Qv[i]!=n)return;
for(auto e:{qA[0].top,qA[0].alt})if(e.val>-1e80){
qD qb;
for(int k=e.qO;k>=0;k=hist[k].qO)qb.push_back(hist[k].u);
if(!rev)reverse(qb.begin(),qb.end());
qP(qb);
}
}
bool QI(){
qD ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qV(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qg<=qj;
if(smallProblem())return true;
qD qs=cover();
qD qd(n,-1),zl;
for(int u=0;u<n;++u){
if(qs[u]<0) zl.push_back(u);
else qd[qs[u]]=u;
}
if(zl.size()==1)return qa.qg<=qj;
if(zl.size()==3&&weave(zl,qd))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zl.size()>=4&&int(zl.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zl.size();
int qy=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qw()<1.6;z++){
braid(zl,qd,z?qy:qy/3,z==2?1.1:1.,2.48,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zl.size()==2){
qD zd[2];
for(int s=0;s<2;++s)
for(int u=zl[s];u>=0;u=qd[u]) zd[s].push_back(u);
Qq(zd[0],zd[1],min(zI*.65,qw()+.25),22);
}
if(zn)return false;
qD z6(n);
for(int k=0;k<n;++k) z6[topo[k]]=k;
for(int mode=0;mode<14&&qw()<zI*.25;++mode){
bool back=mode%2;
qD forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q0=back?z1[u]:pre[u];
for(int p:q0){
int& old=forest[u];
if(old<0||(back?z6[p]<z6[old]:z6[p]>z6[old])) old=p;
}
}
bool unique=false;
qD qb=contract(forest,back,unique);
for(int i=0;i<n;++i) z6[qb[i]]=i;
Sol v=eval(qb);
qP(qb);
if(v.qg==qj&&unique)return true;
if(v.qg>qj){
qP(qV(qb,back,0));
qP(qV(qb,!back,0));
}
if(qa.qg<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zD(zp[x],zp[y])>0;});
qP(qV(ql,false,0));
qP(qV(ql,true,0));
return false;
}
bool Qn=false;
qD matching(double qm,double zY,double noise,double qc,const vector<qD>& pieces={}){
const bool q1=!pieces.empty();
int m=q1?int(pieces.size()):n+1;
auto expand=[&](const qD& qd){
qD qb;
qb.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q1) qb.push_back(u);
else qb.insert(qb.end(),pieces[u].begin(),pieces[u].end());
}
return qb;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q1){
Link e=zm[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zu-e.qp/qm;
continue;
}
double w=rho*zm[u][v].zu-zm[u][v].qp/qm;
if(u<n&&v<n){
if(q2[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zY*max(0LL,-zD(zp[u],zp[v]))*zo;
}
qr(u,v)=w+noise*z7()/n;
}
vector<int> zT(m,-1),qd(m,-1),qO(m);
vector<double> zi(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zt=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zF=-1;
double Qd=0;
while (u!=-1){
double zc=u==QH?0:Qd-qr(u,qd[u])+zi[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zc+qr(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qO[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zT[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zt+1e-12)return false;
Qd=qE[v];
done[v]=1;
zF=v;
u=zT[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qE[j]-Qd;
while (zF>=0){
u=qO[zF];
zT[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qw()>=qc)return{};
if(!augment(row))return{};
}
if(zn&&zY==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q1) for(auto& qb:pieces) for(int i=1;i<int(qb.size());++i){
Link e=zm[qb[i-1]][qb[i]];
internal+=rho*e.zu-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qx)->void{
if(qw()>=qc||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z4.qg*zo;
if(Q1<=qa.q9()+1e-12)return;
vector<int> cycle;
bitset<qz> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qz;
for(int u=i;!Qi[u];u=qd[u]){
Qi.set(u);
++size;
if(!locked[qd[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qP(expand(qd));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qd,oldOwner=zT;
auto oldPotential=zi;
int QM=0;
for(int u:cycle){
if(qw()>=qc||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zT[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zi[v]+Q1-qa.q9();
if(augment(u,zt)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qd=oldNext;
zT=oldOwner;
zi=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q1&&leafBound<=qa.q9()+1e-11)
Qn=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z5(m,-1);
int zj=0;
for(int i=0;i<m;++i) if(z5[i]<0){
for(int j=i;z5[j]<0;j=qd[j]) z5[j]=zj;
++zj;
}
priority_queue<Join> Q3;
auto qR=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qd[u],y=qd[v];
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qR(u,v);
while (zj>1){
if(qw()>=qc||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z5[u]==z5[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qd[u],qd[v]);
--zj;
for(int i=0;i<m;++i){ qR(u,i);qR(v,i); }
}
return expand(qd);
}
void zJ(double qc){
if(n<12)return;
vector<double> z6(n);
qD cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qw()<qc;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zm[u][v].qp/qm-rho*zm[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z7();
switch (iter%4){
case 0: z+=3.*zP(u,v);break;
case 1: z-=2.*max({zP(u,pivot),zP(pivot,u),zP(v,pivot),zP(pivot,v)});break;
case 2: z+=zP(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z6[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z6[a]<z6[b];});
bitset<qz> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qD> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qP(matching(qm,0.,0.,min(qc,qw()+.014),QO));
}
}
struct Node{
zg zB,zW;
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
return qa.qg<=qj&&upperLog<=qa.q9()+1e-11;
}
void zf(vector<Node>& qY,vector<Edge>& qe,double qc,bool qN=false,bool full=false){
auto QL=[&](const qD& zz,zg=INF){
if(qN) qP(qD(zz.rbegin(),zz.rend()));
else qP(zz);
};
int end=qY.size()-1;
qY[end].zW=0;
for(int i=end-1;i>=0;--i){
Node& qF=qY[i];
int qP=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(qY[x.to].zW==INF)continue;
x.qI+=qY[x.to].zW;
qF.zW=min(qF.zW,x.qI);
qe[qP++]=x;
}
qF.end=qP;
for(int j=qF.begin;j<qF.end;++j) qe[j].qI-=qF.zW;
}
if(qY[0].zW>=INF)return;
const zg Qk=qj-zh-qY[0].zW;
qD qb;
qb.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qI) ++e;
qb.push_back(qe[e].u);
i=qe[e].to;
}
QL(qb,qj-Qk);
if(Qk<0)return;
vector<zg> QG(qY.size(),INF);
QG[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qF=qY[i];
int begin=qF.begin;
qF.begin=z3;
if(QG[i]<=Qk) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zg qr=QG[i]+x.qI;
if(qr>Qk)continue;
QG[x.to]=min(QG[x.to],qr);
qe[z3++]=x;
}
qF.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zE=[&](int u,int v){
if(qN) swap(u,v);
return zm[u][v].qp/qm-rho*zm[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qw()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qw()>=qc)return;
const auto& qF=qY[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=qY[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zE(x.u,qe[p].u));
x.value=qk-lambda*zo*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qF=qY[i];
int Qm=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zO+=x.qI;
qp+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Qk;
qb.clear();
int q7=n;
for(int i=0;i!=end;){
const Node& qF=qY[i];
int Qm=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zE(q7,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qb.push_back(x.u);
left-=x.qI;
q7=x.u;
i=x.to;
}
QL(qb,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zo*(double(Qk)-qj-lambda*zO+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Qk&&(lambda==1||zO==Qk) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Qk){
lo=lambda; lowGain=qp; lowCost=zO;
} else{
hi=lambda; highGain=qp; highCost=zO;
if(lambda==1||zO==Qk)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qw()>=qc||Qk==0||qm<=1)return;
const double qZ=log(qm)-1.+Q/qm-(qj-Qk)*zo;
double zF=qa.q9()-qZ;
struct Label{ double zE; zg money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qb.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qO,zg cash,double qL)->void{
if((++calls&2047)==0&&(qw()>=qc||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qL>zF+1e-12){
QL(qb);
zF=qa.q9()-qZ;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qY[qF].begin;p<qY[qF].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zE(qO,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zo<=zF+1e-12)continue;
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
zg rest=cash-x.qI;
double zG=qL+zE(qO,x.u)-x.qI*zo;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zE>=zG){dominated=true;break;}
if(z.money<=rest&&z.zE<=zG) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zG,rest,first[p]});
first[p]=int(labels.size())-1;
qb.push_back(x.u);
go(go,x.to,x.u,rest,zG);
qb.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QB(double qc){
using Set=bitset<qz>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qy=0;
for(int u=0;u<n;++u) qy+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qy);
}
if(peak>32&&n>20){
qD qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qz];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qA(1),zQ;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qx(65536,-1);
int zc=0;
for(int k=0;k<n;++k){
qD qM;
int z8=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++z8;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zQ.clear();
int QS=qY.size();
for(const auto& p:qA){
if((zc&255)==0&&(qw()>qc||qe.size()>680000||qY.size()>240000))return;
qY[zc].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z8;++j) if(!p.z3[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(q2[u]&~p.z3).any())continue;
if(++branches>30)return;
Set add=p.z3;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qx[h]==k&&zQ[table[h]].z3!=add) h=(h+1)&65535;
if(qx[h]!=k){
if(zQ.size()>=25000)return;
qx[h]=k;
table[h]=int(zQ.size());
zQ.push_back({add,key});
qY.push_back({qY[zc].zB+zp[u].zB,INF,0,0});
}
qe.push_back({u,QS+table[h],qY[zc].zB*zp[u].zY,0});
}
qY[zc].end=int(qe.size());
++zc;
}
if(zQ.empty())return;
qA.swap(zQ);
}
if(qw()<qc&&qA.size()==1) zf(qY,qe,qc,false,true);
}
struct zN{
int Q0,Q5,QK,end;
};
struct zL{
qD qG;
int zM[qz];
zw ze[qz];
Sol value;
double qv=0;
zg Qk;
explicit zL(qD zz):qG(move(zz)),value(eval(qG)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zM[u]=k;
ze[k+1]=ze[k]+zp[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q7(zN m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qG[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qG[k]])return false;
}
return true;
}
double test(zN m,double qn,Sol& qX,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qi&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zg Qf=0;
if(!zn){
zw left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qf=zD(left,middle+right)+zD(middle,right);
}
zg qg=value.qg+Qf;
if(qg>Qk)return qn;
int Qv=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zy=zm[Qv][u]+zm[y][tail]-zm[Qv][x]-zm[v][tail];
if(b==c) zy=zy+zm[v][x]-zm[y][u];
else{
int f=qG[b],l=qG[c-1];
zy=zy+zm[v][f]+zm[l][x]-zm[y][f]-zm[l][u];
}
double charge=Qf*zo+rho*zy.zu;
if(qg>qj||value.qg>qj)
charge+=qv*zo*(max(0LL,qg-qj)-max(0LL,value.qg-qj));
int zc=Q+value.qe.qp;
double gainChange=0;
if(zy.qp){
if(zc>0&&zc+zy.qp>0){
double r=double(zy.qp)/zc;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zy.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QJ&&!Q7(m)))return qn;
qX={qg,value.qe+zy};
return deltaScore;
}
void apply(zN m,Sol qX){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qX;
if(value.beats(qa)||value.qg<z4.qg) qP(qG);
}
void zX(double qc,int sweeps){
Qk=max(qj,value.qg);
qv=value.qg>qj?1e9:0;
qD anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qw()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qw()>=qc)return;
double qn=1e-13;
Sol qX;
zN qk{};
auto consider=[&](zN m){
Sol zG;
double d=test(m,qn,zG);
if(d>qn){
qn=d;
qk=m;
qX=zG;
}
};
int lo=Lo[qG[i]],hi=Hi[qG[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qG[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qG[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qG[j]]<=i) consider({i,end,j,j+len});
}
if(qk.end){
apply(qk,qX);
Qk=max(qj,value.qg);
}
}
}
}
};
vector<int> outE[qz],inE[qz];
void QQ(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qw()<1.14;
if(pr&&!zn&&qj>=z4.qg&&qj-z4.qg<=qj/82)
QW=clamp(.047*qj/(qj-z4.qg+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qg<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qD s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zD(zp[i],zp[j])>0;});
int loc[qz];
zw cum[qz];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zp[s[i]];}
static float ql[qz][qz];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zm[i][j].zu-zm[i][j].qp/qm;
if(!zn){
zw p=zp[i]+zp[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zD(zp[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zD(zp[s[a]],cum[l]-cum[a+1])+zD(cum[b]-cum[l],zp[s[b]]);
if(loc[i]>loc[j])d+=zD(zp[j],zp[i]);
z+=d*zo*.95*QW;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qw()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zN propose(const zL& qb){
int i=zr(n),j=0;
unsigned kind=zr(16);
if(kind<8){
int u=qb.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z6=min(zr(wanted.size()),zr(wanted.size()));
j=qb.zM[wanted[z6]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zr(kind>=6?min(33,n):7);
if(zr(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zr(n);
else{
int qC=min(n,kind<11?13:49);
j=i+zr(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z2=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zr(min(z2/2,8));
int right=zr(2)?left:1+zr(min(z2-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zr(min(z2-1,12));
int k=zr(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zL& r,double temp){
int i=zr(n);
int len=1;
if(zr(3)) len+=zr(min(n-i,zr(3)?4:14));
int e=i+len;
const qD& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:z1[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zP=[&](int a,int b){
return zm[a][b].qp*slope-zm[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zw load=r.ze[e]-r.ze[i];
double q8[qz];
zg spare=r.Qk-r.value.qg;
q8[i]=insert(r.at(i-1),r.at(e));
double qk=q8[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qr=zD(r.ze[i]-r.ze[j],load);
q8[j]=qr<=spare?insert(r.at(j-1),u)-qr*zo:-1e80;
qk=max(qk,q8[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qr=zD(load,r.ze[j+len]-r.ze[e]);
q8[j]=qr<=spare?insert(u,r.at(j+len))-qr*zo:-1e80;
qk=max(qk,q8[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q8[j]+9*temp>qk) sum+=exp((q8[j]-qk)/temp);
q8[j]=sum;
}
int j=lower_bound(q8+lo,q8+hi+1,z7()*sum)-q8;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zC(qD a,qD b,bool qh,double qc){
if(a==b||qw()>=qc)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qz],ib[qz];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qA(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qz]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qw()>=qc)return;
int qZ=qY.size();
qd.clear();
for(auto Q6:qA){
int x=Q6.x,y=Q6.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qh?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zw q3=zp[u];
if(qh) swap(q3.zB,q3.zY);
if(index[i]<qZ){
index[i]=int(qY.size());
qY.push_back({qY[at].zB+q3.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zB*q3.zY,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qd.empty())return;
qA.swap(qd);
}
zf(qY,qe,qc,qh);
}
void bridge(zL& r,double temp){
int k=zr(n),u=r.qG[k];
bool qh=zr(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zM[v];
if(qh) swap(k,j);
if(j==k+1)return;
zN qk{};
Sol pick;
double zI=temp*log(z7());
auto qR=[&](zN m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;qk=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qG[i]]-i);
if(Lo[r.qG[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qG[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qG[i]])continue;
qR({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qR({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qR({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qR({j,k+1-h,k+1-h,k+1});
}
}
if(qk.end) r.apply(qk,pick);
}
void Za(zL& qU,double qc,int qo){
double begin=qw();
if(qc<=begin)return;
bool qW=!zn&&z4.qg>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zn&&qi) heat*=.48;
if(!zn&&qi&&!qo) heat=.094/n;
if(!qW&&!zn&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qD checkpoint=qU.qG;
qU.Qk=qW&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qw()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zn?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qW){
qD qa=ans;
zC(qa,qU.qG,qo&1,min(qc,qw()+.006));
zC(checkpoint,qU.qG,!(qo&1),min(qc,qw()+.006));
checkpoint=qU.qG;
nextJoin+=.16;
}
qU.qv=5+200*t*t*t;
if(t>.83&&qU.value.qg>qj) qU=zL(ans);
if(t>.83) qU.Qk=qj;
if(!qW&&!zn){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QU(qU,temp*.92);
}
for(int q3=0,zA=qW||zn?1024:448;q3<zA;++q3){
zN move=propose(qU);
if(!move.end)continue;
Sol qX;
double zt=temp*log(z7());
if(qU.test(move,zt,qX)>zt) qU.apply(move,qX);
}
}
}
qD Qp(qD ref,int qC,int qy,bool qN,double zY,
double bias,double qc,bool zS=false){
using zK=uint64_t;
if(qw()>=qc||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qz],rel[qz],z8[qz];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qN?n-1-Hi[u]:Lo[u]);
z8[u]=min(i+qC,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zm[v][u]:zm[u][v];
return n*(e.qp/qm-rho*e.zu);
};
double row[qz]={},col[qz]={};
for(int q3=0;q3<4&&bias>0;++q3){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q3&1)?b:a,v=(q3&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(z8[u]<n-1)continue; }
else if(rel[u]+1>z8[v]||z8[u]+1<rel[v] ||
(qN?q2[v][u]:q2[u][v]))continue;
double z=worth(u,v)-((q3&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q3&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q1((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q1[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Ze{int u,zb;};
struct End{double qL;int u,zb;};
struct Group{zK qB;End qk,qt;};
vector<Ze> history;
history.reserve(2*qy*n);
vector<Group> qH,qd;
const End empty{-1e80,n,-1};
qH.push_back({(zK(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qy*(4*qC+8)) size*=2;
vector<int> QZ(size,-1),qx(size,-1);
vector<zK> keys(size);
qd.reserve(qy*(qC+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,za;};
vector<Proposal> list;
vector<int> zU;
int Qc=0;
if(zS){
qY.reserve(n*qy+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qy*4));
list.reserve(qy*(qC+2));
zU.resize(qy*(qC+2)+1);
}
const double Zd=(qN?-1.:1.)*n*zY*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qw()>=qc)return{};
int left=k-qC,right=min(n-1,k+qC);
zK need[64]={},zk[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zk[max(0,z8[u]-k)]|=zK(1)<<p;
for(int a:(qN?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zk[d]|=zk[d-1];
qd.clear();
list.clear();
for(const Group& g:qH){
zK z0=full&~g.qB;
zK qu=z0&released;
if(!(g.qB&1)) qu&=1;
for(int d=0;d<qC&&qu;++d){
zK Ql=z0&zk[d];
if(__builtin_popcountll(Ql)>=d+1){qu&=Ql;break;}
}
if(!qu)continue;
const double* a=&q1[g.qk.u*(n+1)];
const double* b=&q1[g.qt.u*(n+1)];
zw crossed;
while (qu){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zK bit=zK(1)<<p;
z0^=bit;
if(qu&bit){
qu^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qL+a[u],t=g.qt.qL+b[u];
double value=max(s,t)-Zd*zD(crossed,zp[u]);
if(k==n-1) value+=q1[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zb:g.qt.zb};
zK za=(g.qB|bit)>>1;
int h=int((za*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&qd[QZ[h]].qB!=za) h=(h+1)&(size-1);
if(qx[h]!=k){
qx[h]=k;
keys[h]=za;
QZ[h]=int(qd.size());
qd.push_back({za,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qL>e.qk.qL){e.qt=e.qk;e.qk=end;}
else if(end.qL>e.qt.qL) e.qt=end;
}
if(zS) list.push_back({Qc+int(&g-qH.data()),u,QZ[h]});
}
}
crossed=crossed+zp[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qy){
nth_element(qd.begin(),qd.begin()+qy,qd.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zS){
zK Qe=(zK(1)<<qC)-1;
for(int i=qy;i<int(qd.size());++i) if(qd[i].qB==Qe){
swap(qd[i],qd[qy-1]);
break;
}
}
qd.resize(qy);
}
if(zS){
int qZ=qY.size();
qY.resize(qZ+qd.size(),{0,INF,0,0});
fill(zU.begin(),zU.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qx[h]!=k)return{};
zU[QZ[h]]=qZ+i;
}
int it=0;
for(int j=Qc;j<qZ;++j){
Node& qF=qY[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zU[x.za];
if(to<0)continue;
int u=x.u;
zw q3=zp[u];
if(qN) swap(q3.zB,q3.zY);
qY[to].zB=qF.zB+q3.zB;
qe.push_back({u,to,qF.zB*q3.zY,0});
}
qF.end=qe.size();
}
Qc=qZ;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zb});
e.zb=int(history.size())-1;
};
save(g.qk);
if(g.qt.qL>-1e75) save(g.qt);
}
qH.swap(qd);
}
qD qb;
for(int i=qH[0].qk.zb;i>=0;i=history[i].zb) qb.push_back(history[i].u);
if(!qN) reverse(qb.begin(),qb.end());
qP(qb);
if(zS&&qw()<qc) zf(qY,qe,qc,qN);
return qb;
}
void bandSearch(qD zc,int w,double qc){
if(qw()>=qc||zc.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qz],qJ[qz];
for(int k=0;k<n;++k) where[zc[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qw()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zc[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qJ[j-left]=qB;
}
int nextLayer=qY.size();
qd.clear();
unsigned qu=0;
for(int i=max(0,left);i<=right;++i){
int u=zc[i];
if(Lo[u]<=k&&k<=Hi[u]) qu|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zg zB=qY[id].zB;
unsigned q0=(qB&1)?qu&~qB:qu&1;
for(;q0;q0&=q0-1){
int j=__builtin_ctz(q0);
if(qJ[j]&~qB)continue;
int u=zc[left+j],za=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(za)>>w)>(w==7?2:1))continue;
if(lookup[za]<nextLayer){
lookup[za]=qY.size();
qY.push_back({zB+zp[u].zB,INF,0,0});
qd.push_back(za);
}
qe.push_back({u,lookup[za],zB*zp[u].zY,0});
}
qY[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zf(qY,qe,qc);
}
void remix(const qD& qb,double qc,int Qu){
qD zd[2];
int run=1+zr(6),QR=0;
for(int u:qb){
if(!zr(run)) QR^=1;
zd[QR].push_back(u);
}
Qq(zd[0],zd[1],qc,Qu);
}
void rescue(double qc){
for(int k=0;k<90&&qw()<qc&&qa.qg>qj;++k){
bool back=k%2,unique;
auto& qY=back?pre:z1;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qD qb=contract(cover(back),back,unique);
qP(qb);
if(qa.qg>qj) qP(qV(qb,back,0));
}
for(int it=0;qa.qg>qj&&qw()<qc;++it){
if(!q5.empty()){
zL work(q5);
work.zX(min(qc,qw()+.08),12);
if(qa.qg>qj) bandSearch(q5,4,qc);
if(qa.qg>qj&&qw()<qc)
Qp(q5,14+it%3*5,160,it%2,1e11,0.,min(qc,qw()+.25),true);
if(qa.qg<=qj)return;
for(int t=0;t<4&&qw()<qc;++t) remix(q5,qc,0);
}
if(qa.qg<=qj)return;
qD qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q0=back?z1[u]:pre[u];
if(!q0.empty()) qs[u]=q0[zr(q0.size())];
}
qD qb=contract(qs,back,unique);
qP(qb);
for(int dir=0;dir<2;++dir){
qD qX=qV(qb,dir,0);
qP(qX);
if(qa.qg<=qj)return;
if(!qX.empty()&&qw()<qc){
zL repair(qX);
repair.zX(min(qc,qw()+.04),8);
}
}
}
}
qD bundles(const qD& Qe,double jitter,bool inverse){
struct Block{
qD qb;
int rel,z8;
double center;
bitset<qz> in,qO,qd;
};
vector<Block> q6(n);
int zT[qz],Qr[qz];
for(int k=0;k<n;++k){
int u=Qe[k];
zT[u]=u;
Qr[u]=k;
auto& b=q6[u];
b.qb={u};
b.rel=Lo[u];b.z8=Hi[u];
b.qO=q2[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zm[u][v].qp/max(1.,Q+88000.*(n-1))-zm[u][v].zu*rho);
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
double zH=zy+.27*qL+jitter*(z7()-.5);
zH-=.12*abs(Qr[u]-Qr[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zT[u],b=zT[v];
if(a==b)continue;
auto& x=q6[a];auto& y=q6[b];
int len=x.qb.size(),sz=len+y.qb.size();
if(sz>30||x.qb.back()!=u||y.qb.front()!=v||(x.qO&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qO|y.qO)&~all;
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.z8,y.z8-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qb) zT[z]=a;
x.qb.insert(x.qb.end(),y.qb.begin(),y.qb.end());
x.rel=lo;x.z8=hi;x.in=all;x.qO=pre;x.qd=z1;
x.center+=y.center;
y.qb.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q6[a];
if(b.qb.empty())continue;
double k=b.center/b.qb.size();
double place=.75*k+.25*(b.rel+b.z8+b.qb.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qD hint;
for(auto [t,a]:sorted){
auto& qb=q6[a].qb;
hint.insert(hint.end(),qb.begin(),qb.end());
}
return qV(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qw()>=stop)return;
double begin=qw();
int tries=0;
static int ban[qz][qz];
static int qx=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qz]={},in[qz]={};
auto w=[&](int u,int v){
Link z=zm[u][v];return z.qp*denom-z.zu*rho;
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
int z2=0; for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
bool narrow=z2<n*100;
double qm=heat/n;
int Qi[qz]={},Zc=0;
qD qH=ans;
double qO=qa.q9();
static float qr[qz][qz];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qz][qz];
vector<pair<int,int>> touched;
auto zA=[&](const qD& a){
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
int zV=0,q4=6;
zL QE(ans);
double QC=0;
while(qw()<stop){
double rent=0;
if(QW>1){
qO=QE.value.q9()-QC;
rent=(QW-1)*zo*clamp(6.2*(stop-qw())/(stop-begin)-.54,0.,1.);
}
zL r=QE;
double zZ=QC,Qa=0;
qD branch;
double zR=-1e90;
double zx=qa.q9();
++tries;++qx;
int op=0;
double ticket=z7()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zr(q4);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qm*(.3+z7())*(1.25-.82*(qw()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zr(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zr(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zr(n+1-l);
if(zr(2))cut+=l;
}
for(int z=op==1?2+zr(14):0;z>0;--z){
int k=1+zr(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qj+qj/800;
r.qv=3;
if(QW>1||(!narrow&&zr(8))){
struct Q9{
zL r;
int Ql;
double qv;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qL,tax;
};
vector<Q9> qA,QD;
qA.reserve(10);QD.reserve(10);
qA.push_back({QE,cut,QC});
double QV=.81+.14*z7();
int Qj=4+zr(4);
static int Qb[qz][qz];
for(int z=0;z<min(Qx,17)&&qw()<stop;z++){
Pick top[10];int num=0;
double qn=qO-.24/n;
for(int j=0;j<int(qA.size());j++){
auto& qF=qA[j];auto& p=qF.r;
int k=qF.Ql;
Qb[p.at(k-1)][p.at(k)]=qx;
double zc=p.value.q9()-qF.qv;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qx)return;
zg Qf=mode==0?0:zD(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qg+Qf>qj)return;
double q=zc+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qf*zo;
double val=q+QV*loss(u,v)-rent*(p.value.qg+Qf-QE.value.qg);
if(val+.3*zs<=qn)return;
val+=.3*zs*z7();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qL)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qg+Qf,p.value.qe+zm[l][y]+zm[m][t]+zm[h][x]-zm[l][x]-zm[m][y]-zm[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qv+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zM==num)num=min(num+1,Qj);
while(zM&&top[zM-1].qL<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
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
if(k)for(int v:outE[p.qG[k-1]]){
add(p.zM[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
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
for(int u:outE[p.qG[k-1]]){
int i=p.zM[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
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
if(zn)enumerate(integral_constant<int,0>{});
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qA[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qL=p.v.q9()-p.tax-rent*(p.v.qg-QE.value.qg);
if(qL>max(zR,qO-.16/n)){zR=qL;branch=row.qG;Qa=p.tax;}
}
if(qa.q9()>zx+1e-12)break;
qA.swap(QD);
}
}else
for(int t=0;t<Qx&&qw()<stop;t++){
zN qk{};
Sol qX;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zb=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zN QT{};
double bias=.019/n;
auto qR=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qx||ban[y][q]==qx)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zw X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zD(X,Y+Z)+zD(Y,Z);
zg qg=r.value.qg+dc;
if(qg>r.Qk)return;
double qp=zy-zo*(dc+3*(max(0LL,qg-qj)-max(0LL,r.value.qg-qj)));
if(qp<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qx)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qG[b]]==qx||ban[r.qG[c-1]][x]==qx)return;
check(z,r.qG[b],a+d-c);check(r.qG[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zs*z7();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zb){
third=qt;qt=zb;zb=ql;QT=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zc)return;
Qi[i]=Zc;zb=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qv=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qR({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qv]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qG[a-k]]<b-k)break;
qR({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qG[a+k]]>a)continue;
qR({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qG[b-k-1]]<b-1)continue;
qR({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qR({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qR({a,a+2,b,b+2});
if(!close){qR({a,a+1,b,b+2});qR({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qR({a,a+1,b,b+i});
qR({a,a+2,b,b+i});
if(b-a>i){qR({a,a+i,b,b+1});qR({a,a+i,b,b+i});}
}
}
}
}
if(zb>-1e8){
double merit=zb+min(bias,.23*(zb-qt+(close?0:zb-third)));
if(merit>high){
high=merit;qk=QT;qX=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Zc;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qx;
auto [a,b,c,d]=qk;
auto qv=[&](int k){return qq[r.at(k-1)][r.at(k)];};
zZ-=qv(a)+qv(b)+qv(d)+(b==c?0:qv(c));
r.apply(qk,qX);
zZ+=qv(a)+qv(a+d-c)+qv(d)+(b==c?0:qv(a+d-b));
if(qa.q9()>zx+1e-12){break;}
if(t>=1&&r.value.qg<=qj&&r.value.q9()-zZ>zR&&r.value.q9()-zZ>qO-.175/n){
zR=r.value.q9()-zZ;Qa=zZ;branch=r.qG;
}
if(r.value.q9()<zx-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zC(ans,r.qG,zr(2),stop);
bool win=qa.q9()>zx+1e-12;
if(win){zV=0;q4=max(6,q4-2);}
else if(++zV%84==0)q4=min(19,q4+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zR>qO?2:.28);
if(win||zV>=340){
if(zV>=340||touched.size()>30)reset();
zV=0;qH=ans;QE=zL(ans);QC=zA(ans);qO=qa.q9()-QC;
}else if(zR+Qa>zx-.86/n&&zR>qO+drift*log(z7())){
qH=move(branch);qO=zR;QC=Qa;QE=zL(qH);
}
if(zV&&zV%21==0){
for(int z=0;z<1+q4/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qH[j-1],v=qH[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zA(qH);qO=QE.value.q9()-QC;
}
}
reset();
}
void search(){
if(QI()){Qn=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qw()+.75,zI*.35));
if(!qi) QB(min(hard*.2,qw()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=hard-.02;
if(range>=n*95&&(qi||zn))qf=min(qf,qw()+.61);
if(qa.qg>qj) rescue(hard);
if(qa.qg>qj||qw()>=qf)return;
QQ();
if(qi){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qn&&qw()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qP(matching(denom,0.,0.,min(qf*.30,qw()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qn)return;
zL Zb(ans);
Zb.zX(min(qf,qw()+.14),16);
if(zn&&qi) zJ(min(qf,qw()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zR=!qi&&z2<75*n;
qD Qh=q5;
if(!qi&&z4.qg<qj-qj/200){
for(int q3=0;q3<4&&qw()<qf*.13;++q3){
qD qb=bundles(q3<2?q5:ans,.02+q3*.019,q3%2);
if(eval(qb).qg>qj)continue;
zL zv(qb);
qP(qb);
zv.zX(min(qf,qw()+.023),5);
zC(ans,zv.qG,q3%2,min(qf,qw()+.012));
}
}
double QX=qa.q9();
int zV=0;
for(int qo=0;qw()<qf;++qo){
if(qa.q9()>QX+1e-8){QX=qa.q9();zV=0;}
else ++zV;
if(zV>=5&&qw()>.94&&(n<=68||z2<=9*n))break;
bool qW=!zn&&z4.qg>=qj-qj/200;
if(zR&&!qW&&qw()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qD zv=Qp(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qw()+.50),true);
if(eval(zv).qg<=qj){
zL tune(zv);
tune.zX(min(qf,qw()+.03),5);
}
}
if(!qi&&qw()<qf){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qw()+(qW?.25:.12)));
}
if(qW&&!qi&&qw()<qf){
int qC=qo%3==0?14:qo%3==1?21:10;
int qy=min(520,106000/n);
Qp(qo%3==0?q5:ans,qC,qy,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qw()+.49),true);
}
if(qo&&!qi){
double qc=min(qf,qw()+.035);
for(int k=0;k<3&&qw()<qc;++k) remix(ans,qc,qW?10:2);
}
if(zn&&qi&&qo) zJ(min(qf,qw()+.15));
qD old=ans;
qD qb=ans;
if(qo%4==2&&(qW||qi||qo>4)){
qD qt=(!qW&&!qi)?
bundles(q5,.1,zr(2)):qV(q5,zr(2),.6+z7()*2.);
Sol v=eval(qt);
if(v.qg<=qj){
qP(qt);
qb=move(qt);
} else if(qW) qb=q5;
}
if(qo&&qi&&qo%3==1){
qD qt=matching(max(1,Q+qa.qe.qp),zn?0.:5.,.02*z7(),min(qf,qw()+.12));
if(eval(qt).qg<=qj){
qP(qt);
qb=move(qt);
}
}
zL work(move(qb));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qi) slice*=.45;
if(zR&&!qW) slice*=.68;
double reserve=qi?0.:.10;
Za(work,min(qf-reserve,qw()+slice),qo);
if(!qi&&qw()<qf){
double qc=min(qf,qw()+.050);
zC(ans,work.qG,qo&1,qc);
zC(ans,Qh,!(qo&1),qc);
zC(ans,old,qo&1,qc);
Qh=work.qG;
}
if(qw()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zL polish(ans);
polish.zX(min(qf,qw()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qg<=qj)Zf(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
