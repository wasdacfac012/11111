#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zj = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qC = 501;
constexpr zj INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto QH = Clock::now();
double zL = 4.30;
double qx(){ return chrono::duration<double>(Clock::now()-QH).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zt(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q3=0,size=0;
int qd(){
if(q3==size){
size=fread(buffer,1,sizeof buffer,stdin);
q3=0;
if(!size)return -1;
}
return buffer[q3++];
}
zj qY(bool QO=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zj value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qd();
}
if(!QO)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qd(); c>='0'&&c<='9'; c=qd(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zr;
struct Link{
int qq=0,zw=0;
Link operator+(Link b) const{ return{qq+b.qq,zw+b.zw}; }
Link operator-(Link b) const{ return{qq-b.qq,zw-b.zw}; }
};
struct zy{
zj zE=0,zU=0;
zy operator+(zy b) const{ return{zE+b.zE,zU+b.zU}; }
zy operator-(zy b) const{ return{zE-b.zE,zU-b.zU}; }
};
zj zP(zy a,zy b){ return b.zE*a.zU-a.zE*b.zU; }
int n,Q,Lo[qC],Hi[qC];
zj qj,zk;
double zp;
zy zs[qC];
Link zq[qC][qC];
qF pre[qC],zX[qC],topo;
bitset<qC> q6[qC],succs[qC];
bool qh=true,zo=true;
struct Sol{
zj qi=INF;
Link qf;
double zd() const{
return log(max(1e-100,double(Q+qf.qq))) - qi*zp - qf.zw*rho;
}
bool beats(const Sol& qy) const{
if(qi==INF)return false;
if(qi>qj||qy.qi>qj)return qi<qy.qi;
return zd()>qy.zd()+1e-13;
}
};
Sol qa,z5;
qF ans,q9;
bool readProblem(){
n=zr.qY();
if(n<1||n>=qC)return false;
zj Q5=zr.qY();
qj=zr.qY();
zp=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qY(true);
zs[i]={zr.qY(),zr.qY()};
zk+=Q5*zs[i].zU+zr.qY()*zs[i].zE;
if(zP(zs[i],zs[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qq=zr.qY(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zw=zr.qY(true);
int m=zr.qY();
qh=(m==0);
while (m--){
int u=zr.qY()-1,v=zr.qY()-1;
zX[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qW(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qY()-1;
Hi[u]=zr.qY()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qW[u]=pre[u].size();
if(!qW[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q6[u].count()));
for(int v:zX[u]){
q6[v]|=q6[u];
q6[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qW[v]) topo.push_back(v);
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
Sol value{zk,{}};
zj context=0;
bitset<qC> Qj;
int zb=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qi+=context*zs[u].zU;
context+=zs[u].zE;
value.qf=value.qf+zq[zb][u];
zb=u;
}
return value;
}
void qU(const qF& qc){
Sol v=eval(qc);
if(v.qi<z5.qi){
z5=v;
q9=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qM(n),qm(n),q8(all+1);
vector<zj> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qM[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qm[i]|=1<<u;
}
for(int qD=1;qD<=all;++qD)
q8[qD]=q8[qD&(qD-1)]+zs[__builtin_ctz(qD)].zE;
tail[all]=0;
for(int qD=all-1;qD>=0;--qD){
for(int s=qm[__builtin_popcount(qD)]&~qD;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qM[u]&~qD))
tail[qD]=min(tail[qD],tail[qD|(1<<u)]+q8[qD]*zs[u].zU);
}
}
qF zC;
int qD=0;
for(int k=0;k<n;++k){
for(int s=qm[k]&~qD;s;s&=s-1){
int u=__builtin_ctz(s),qd=qD|(1<<u);
if(!(qM[u]&~qD)&&tail[qD]==tail[qd]+q8[qD]*zs[u].zU){
zC.push_back(u);
qD=qd;
break;
}
}
}
qU(zC);
if(n>11)return false;
zC.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qP)->void{
if((++calls&4095)==0&&qx()>zL*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qU(zC);
return;
}
for(int s=qm[zC.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zj qi=cur.qi+q8[z4]*zs[u].zU;
if(qM[u]&~z4||qi+tail[qd]>qj)continue;
zC.push_back(u);
visit(visit,qd,{qi,cur.qf+zq[qP][u]},u);
zC.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zk,{}},n);
return done;
}
qF q0(const qF& hint,bool qg,double focus){
vector<int> Qa(n),rel(n),QF(n),qW(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qa[u]=qg?n-1-Lo[u]:Hi[u];
++QF[Qa[u]];
qW[u]=(qg?zX[u]:pre[u]).size();
}
for(int i=0,zD=0;i<n;++i){
zD+=QF[i];
QF[i]=i+1-zD;
}
qF result;
int zb=n;
double qo=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qW[u]||rel[u]>i||Qa[u]>bound)continue;
Link zT=qg?zq[u][zb]:zq[zb][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zT.qq/qo-rho*zT.zw)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qW[pick]=-1;
for(int v:(qg?pre[pick]:zX[pick])) --qW[v];
for(int j=i+1;j<Qa[pick];++j) --QF[j];
result.push_back(pick);
zb=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qg=false){
qF qv(n,-1),Qd(n,-1);
auto augment=[&](auto&& self,int u,int qu)->bool{
for(int v:(qg?pre[u]:zX[u])) if(Qd[v]!=qu){
Qd[v]=qu;
if(qv[v]<0||self(self,qv[v],qu)){
qv[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qv;
}
qF contract(qF qv,bool qg,bool& unique){
vector<zy> size(zs,zs+n);
vector<qF> za(n);
for(int i=0;i<n;++i) za[i]={i};
qF qZ;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!za[v].empty()){
zj zA=u<0?0:zP(size[u],size[v]);
if(u<0||(qg?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qv[u]<0?qZ:za[qv[u]];
dest.insert(dest.end(),za[u].begin(),za[u].end());
za[u].clear();
if(qv[u]>=0) size[qv[u]]=size[qv[u]]+size[u];
for(int& p:qv) if(p==u) p=qv[u];
}
if(qg) reverse(qZ.begin(),qZ.end());
return qZ;
}
void Qq(const qF& a,const qF& b,double qG,int Qu){
if(a.empty()||b.empty()||qx()>=qG)return;
const qF* zg[2]={&a,&b};
int QT[qC],where[qC],qM[qC]={};
int count[2]={int(a.size()),int(b.size())};
zj zE[2][qC]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zg[s])[j];
QT[u]=s;
where[u]=j;
zE[s][j+1]=zE[s][j]+zs[u].zE;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qM[u]=max(qM[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zD=(count[0]+1)*stride;
struct Step{ zj qL; int u,to; };
struct Cell{
zj low=INF;
Step move[2];
int qW=0;
};
vector<Cell> grid(zD);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zQ=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zg[s])[index],to=at+(s?1:stride);
if(zQ<Lo[u]||zQ>Hi[u]||qM[u]>zQ-index||grid[to].low==INF)continue;
zj qt=zs[u].zU*(zE[0][i]+zE[1][j])+grid[to].low;
state.low=min(state.low,qt);
state.move[state.qW++]={qt,u,to};
}
for(int k=0;k<state.qW;++k) state.move[k].qL-=state.low;
}
}
if(grid[0].low==INF)return;
zj Qv=qj-zk-grid[0].low;
qF qc;
for(int at=0;at!=zD-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qL!=0];
qc.push_back(move.u);
at=move.to;
}
qU(qc);
if(Qv<0)return;
vector<array<double,2>> value(zD);
double zK=1,low=1,high=0;
for(int it=0;it<Qu&&qx()<qG;++it){
double qo=max(1,Q+qa.qf.qq);
auto zT=[&](int u,int v){ return zq[u][v].qq/qo-zq[u][v].zw*rho; };
for(int at=zD-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qW;++k){
const Step& x=cell.move[k];
const auto& qT=grid[x.to];
double future=qT.qW ? -1e100:0.;
for(int h=0;h<qT.qW;++h)
future=max(future,zT(x.u,qT.move[h].u)+value[x.to][h]);
value[at][k]=future-zK*x.qL*zp;
}
}
int zb=n;
zj qO=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zD-1;){
auto& cell=grid[at];
int k=0;
if(cell.qW==2){
k=value[at][1]+zT(zb,cell.move[1].u)>value[at][0]+zT(zb,cell.move[0].u);
if(cell.move[k].qL>qO){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qO-=x.qL;
zb=x.u;
qc.push_back(zb);
at=x.to;
}
qU(qc);
if(constrained) low=zK;
else if(zK>1) high=zK;
else if(Q+qa.qf.qq==qo)break;
else continue;
zK=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zn,const qF& qd){
int a[3][qC],l[3]={},id[qC],at[qC],need[qC][3]={};
zj sum[3][qC]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zs[u].zE;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qo=max(1,Q+70000*(n-1)),zU=1;
for(int pass=0;pass<9&&qx()<zL*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zL*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zj t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qo-e.zw*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zs[u].zE)*zs[u].zU*zp*zU;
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
Sol r=eval(q);qU(q);
if(r.qi>qj){zU*=10;continue;}
if(zU>1)return false;
if(qo==Q+r.qf.qq)return true;
qo=max(1,Q+r.qf.qq);
}
return false;
}
double qN[2][qC],QY=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double zb){
double Q0[2][qC]={};
for(int h=0;h<Qu&&qx()<zb;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qx;
Q0[a][i]+=(v-Q0[a][i])*.76;
}
}
memcpy(qN,Q0,sizeof Q0);
}
void braid(qF zn,const qF& qd,int qB,double zU,double qb,bool rev,double Q3){
int m=zn.size();
if(m<2||m>96||qx()>=qb)return;
int nx[qC],id[qC],Qa[qC],Qp[qC],Qt[qC]={};
qF zg[96];
zy suf[qC];
for(int i=0;i<m;i++){
auto& l=zg[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int zb=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=zb;id[u]=i;
Qa[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zy a=zs[u];if(rev)swap(a.zU,a.zE);
suf[u]=suf[zb]+a;Qt[u]=Qt[zb]+1;zb=u;
}
}
static zj D[qC][qC],qL[qC][qC];
static double link[qC][qC];
double qo=max(1,Q+max(qa.qf.qq,60000*(n-1)));
zj zf=zk;
for(int i=0;i<m;i++)for(int u:zg[i]){
zf+=(suf[u].zE-suf[nx[u]].zE)*suf[nx[u]].zU;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q6[x])[y]||Qp[x]>=Qa[y])return INF;
return D[nx[x]][y]+(suf[x].zE-suf[nx[x]].zE)*suf[y].zU;
};
zj x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qL[u][v]=x-z;qL[v][u]=y-z;
}
zf+=D[zg[i][0]][zg[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qq/qo-e.zw*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q6[j][i]:q6[i][j])||Qp[i]+1>Qa[j]||Qp[j]>Qa[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qN[0][i]+qN[1][j]);
}
static double A[qC][qC],Z[qC][qC],P[qC][qC];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qL[x][y]*zp*n*zU;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q6[p])[q]||Qp[p]+1>Qa[q]||Qp[q]>Qa[p]+1)return -1e7;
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
struct End{double val;int qP,zb;zj qt;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qP,u;};
vector<Record> hist;hist.reserve(2*qB*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qz[i]=zg[i][0];
vector<State> qA(1,first),zV;
int size=1;while(size<2*m*qB)size*=2;
vector<int> qu(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qB);
uint64_t QP[qC],zx=67438199;
for(int i=0;i<n;i++){zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;QP[i]=zx;}
double Q7=zU*zp;
double bias[qC];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q3/n;
for(int k=0;k<n;k++){
if(qx()>qb)return;
buf.clear();
for(int s=0;s<int(qA.size());s++){
const auto& p=qA[s];auto a=p.Qz;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qa[a[i]]<=k){
if(Qh!=-1||Qa[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?zX[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zj c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qL[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qt+c<=qj?p.top.val+link[p.top.zb][u]:-1e90;
double y=p.alt.qt+c<=qj?p.alt.val+link[p.alt.zb][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Q7+bias[u]-hold,q.qP,u,q.qt+c};
uint64_t key=p.key^QP[u];
int h=key&(size-1);
while(qu[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qu[h]!=k){
qu[h]=k;who[h]=buf.size();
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
t=qA[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qP,e->zb});e->qP=hist.size()-1;
}
}
qA.swap(zV);
}
for(auto e:{qA[0].top,qA[0].alt})if(e.val>-1e80){
qF qc;
for(int k=e.qP;k>=0;k=hist[k].qP)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qU(qc);
}
}
bool QJ(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qU(q0(ql,false,0));
qU(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qF qv=cover();
qF qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qv[u]<0) zn.push_back(u);
else qd[qv[u]]=u;
}
if(zn.size()==1)return qa.qi<=qj;
if(zn.size()==3&&weave(zn,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zn.size();
int qB=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qx()<1.6;z++){
braid(zn,qd,z?qB:qB/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qF zg[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) zg[s].push_back(u);
Qq(zg[0],zg[1],min(zL*.65,qx()+.25),22);
}
if(zo)return false;
qF z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zL*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qv;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q4=back?zX[u]:pre[u];
for(int p:q4){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qF qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qU(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qU(q0(qc,back,0));
qU(q0(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zP(zs[x],zs[y])>0;});
qU(q0(ql,false,0));
qU(q0(ql,true,0));
return false;
}
bool Qo=false;
qF matching(double qo,double zU,double noise,double qb,const vector<qF>& pieces={}){
const bool qR=!pieces.empty();
int m=qR?int(pieces.size()):n+1;
auto expand=[&](const qF& qd){
qF qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!qR) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qt=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qt(u,v)=1e10;continue;}
if(qR){
Link e=zq[pieces[u].back()][pieces[v].front()];
qt(u,v)=rho*e.zw-e.qq/qo;
continue;
}
double w=rho*zq[u][v].zw-zq[u][v].qq/qo;
if(u<n&&v<n){
if(q6[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zU*max(0LL,-zP(zs[u],zs[v]))*zp;
}
qt(u,v)=w+noise*z8()/n;
}
vector<int> zW(m,-1),qd(m,-1),qP(m);
vector<double> zl(m),qH(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zv=1e70)->bool{
fill(qH.begin(),qH.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zI=-1;
double QL=0;
while (u!=-1){
double zf=u==QI?0:QL-qt(u,qd[u])+zl[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qt(u,j)-zl[j];
if(!forbidden[u*m+j]&&d<qH[j]){
qH[j]=d;
qP[j]=u;
}
if(v<0||qH[j]<qH[v]||(qH[j]==qH[v]&&zW[j]<0)) v=j;
}
if(v<0||qH[v]>1e60||qH[v]>zv+1e-12)return false;
QL=qH[v];
done[v]=1;
zI=v;
u=zW[v];
}
for(int j=0;j<m;++j) if(done[j]) zl[j]+=qH[j]-QL;
while (zI>=0){
u=qP[zI];
zW[zI]=u;
swap(qd[u],zI);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qb)return{};
if(!augment(row))return{};
}
if(zo&&zU==0&&noise==0&&qo==Q+qa.qf.qq){
double internal=0;
if(qR) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zq[qc[i-1]][qc[i]];
internal+=rho*e.zw-e.qq/qo;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qw)->void{
if(qx()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qt(i,qd[i]);
double Q2=log(qo)-1.+Q/qo-sum-z5.qi*zp;
if(Q2<=qa.zd()+1e-12)return;
vector<int> cycle;
bitset<qC> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qj[u];u=qd[u]){
Qj.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qU(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zW;
auto oldPotential=zl;
int QO=0;
for(int u:cycle){
if(qx()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zW[v]=-1;
forbidden[u*m+v]=1;
double zv=qt(u,v)-zl[v]+Q2-qa.zd();
if(augment(u,zv)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zW=oldOwner;
zl=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qd[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!qR&&leafBound<=qa.zd()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z6(m,-1);
int zm=0;
for(int i=0;i<m;++i) if(z6[i]<0){
for(int j=i;z6[j]<0;j=qd[j]) z6[j]=zm;
++zm;
}
priority_queue<Join> Q4;
auto qV=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q4.push({qt(u,y)+qt(v,x)-qt(u,x)-qt(v,y),u,v,x,y});
};
if(zm>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qV(u,v);
while (zm>1){
if(qx()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zm;
for(int i=0;i<m;++i){ qV(u,i);qV(v,i); }
}
return expand(qd);
}
void zN(double qb){
if(n<12)return;
vector<double> z7(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qb;++iter){
double qo=max(1,Q+qa.qf.qq);
int size=min(n-1,25+zt(min(n,120)));
int center=zt(n),pivot=ans[center];
auto zT=[&](int u,int v){return n*(zq[u][v].qq/qo-rho*zq[u][v].zw);};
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
bitset<qC> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qU(matching(qo,0.,0.,min(qb,qx()+.014),QQ));
}
}
struct Node{
zj zE,z0;
int begin,end;
};
struct Edge{
int u,to;
zj qL;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.zd()+1e-11;
}
void zi(vector<Node>& q2,vector<Edge>& qf,double qb,bool qE=false,bool full=false){
auto QN=[&](const qF& zC,zj=INF){
if(qE) qU(qF(zC.rbegin(),zC.rend()));
else qU(zC);
};
int end=q2.size()-1;
q2[end].z0=0;
for(int i=end-1;i>=0;--i){
Node& qI=q2[i];
int qU=qI.begin;
for(int j=qI.begin;j<qI.end;++j){
Edge x=qf[j];
if(q2[x.to].z0==INF)continue;
x.qL+=q2[x.to].z0;
qI.z0=min(qI.z0,x.qL);
qf[qU++]=x;
}
qI.end=qU;
for(int j=qI.begin;j<qI.end;++j) qf[j].qL-=qI.z0;
}
if(q2[0].z0>=INF)return;
const zj Ql=qj-zk-q2[0].z0;
qF qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q2[i].begin;
while (qf[e].qL) ++e;
qc.push_back(qf[e].u);
i=qf[e].to;
}
QN(qc,qj-Ql);
if(Ql<0)return;
vector<zj> QG(q2.size(),INF);
QG[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qI=q2[i];
int begin=qI.begin;
qI.begin=z4;
if(QG[i]<=Ql) for(int j=begin;j<qI.end;++j){
Edge x=qf[j];
zj qt=QG[i]+x.qL;
if(qt>Ql)continue;
QG[x.to]=min(QG[x.to],qt);
qf[z4++]=x;
}
qI.end=z4;
}
qf.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zj lowCost=-1,highCost=-1;
double qo=max(1,Q+qa.qf.qq);
auto zH=[&](int u,int v){
if(qE) swap(u,v);
return zq[u][v].qq/qo-rho*zq[u][v].zw;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qx()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qx()>=qb)return;
const auto& qI=q2[i];
for(int j=qI.begin;j<qI.end;++j){
Edge& x=qf[j];
const auto& dest=q2[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qf[p].value+zH(x.u,qf[p].u));
x.value=qk-lambda*zp*x.qL;
}
}
lambdaUsed=lambda;
int prevJob=n;
zj zS=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qI=q2[i];
int Qn=qI.begin;
double qk=-1e80;
for(int p=qI.begin;p<qI.end;++p){
double d=qf[p].value+zH(prevJob,qf[p].u);
if(d>qk){qk=d;Qn=p;}
}
const auto& x=qf[Qn];
zS+=x.qL;
qq+=zH(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zj left=Ql;
qc.clear();
int zb=n;
for(int i=0;i!=end;){
const Node& qI=q2[i];
int Qn=-1;
double qk=-1e80;
for(int p=qI.begin;p<qI.end;++p){
double d=qf[p].value+zH(zb,qf[p].u);
if(d>qk&&qf[p].qL<=left){
qk=d;
Qn=p;
}
}
auto& x=qf[Qn];
qc.push_back(x.u);
left-=x.qL;
zb=x.u;
i=x.to;
}
QN(qc,qj-left);
if(full){
double bound=log(qo)-1.+Q/qo+qq
+zp*(double(Ql)-qj-lambda*zS+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zS<=Ql&&(lambda==1||zS==Ql) &&
qo!=max(1,Q+qa.qf.qq)&&pass<4){
qo=max(1,Q+qa.qf.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zS>Ql){
lo=lambda; lowGain=qq; lowCost=zS;
} else{
hi=lambda; highGain=qq; highCost=zS;
if(lambda==1||zS==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qx()>=qb||Ql==0||qo<=1)return;
const double q3=log(qo)-1.+Q/qo-(qj-Ql)*zp;
double zI=qa.zd()-q3;
struct Label{ double zH; zj money; int qd; };
vector<int> first(qf.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qI,int qP,zj cash,double qw)->void{
if((++calls&2047)==0&&(qx()>=qb||calls>=350000)){
stop=true;
return;
}
if(qI==end){
if(qw>zI+1e-12){
QN(qc);
zI=qa.zd()-q3;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q2[qI].begin;p<q2[qI].end;++p){
const Edge& x=qf[p];
if(x.qL>cash)continue;
double value=zH(qP,x.u)+x.value;
if(qw+value+(lambda-1)*cash*zp<=zI+1e-12)continue;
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
const Edge& x=qf[p];
zj rest=cash-x.qL;
double zJ=qw+zH(qP,x.u)-x.qL*zp;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zH>=zJ){dominated=true;break;}
if(z.money<=rest&&z.zH<=zJ) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zJ,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zJ);
qc.pop_back();
}
};
explore(explore,0,n,Ql,0.);
}
void QB(double qb){
using Set=bitset<qC>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qB=0;
for(int u=0;u<n;++u) qB+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qB);
}
if(peak>32&&n>20){
qF qv=cover();
if(count(qv.begin(),qv.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qC];
uint64_t zx=913187;
for(int u=0;u<n;++u){
zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;
hashes[u]=zx;
}
vector<Prefix> qA(1),zV;
vector<Node> q2(1,{0,INF,0,0});
vector<Edge> qf;
vector<int> table(65536,-1),qu(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qF qO;
int Qa=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qO.push_back(u);
if(Hi[u]==k) ++Qa;
}
sort(qO.begin(),qO.end(),[](int a,int b){return Hi[a]<Hi[b];});
zV.clear();
int QU=q2.size();
for(const auto& p:qA){
if((zf&255)==0&&(qx()>qb||qf.size()>680000||q2.size()>240000))return;
q2[zf].begin=int(qf.size());
int forced=-1;
for(int j=0;j<Qa;++j) if(!p.z4[qO[j]]){
if(forced>=0){ forced=-2;break; }
forced=qO[j];
}
int branches=0;
if(forced!=-2) for(int u:qO){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q6[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qu[h]==k&&zV[table[h]].z4!=add) h=(h+1)&65535;
if(qu[h]!=k){
if(zV.size()>=25000)return;
qu[h]=k;
table[h]=int(zV.size());
zV.push_back({add,key});
q2.push_back({q2[zf].zE+zs[u].zE,INF,0,0});
}
qf.push_back({u,QU+table[h],q2[zf].zE*zs[u].zU,0});
}
q2[zf].end=int(qf.size());
++zf;
}
if(zV.empty())return;
qA.swap(zV);
}
if(qx()<qb&&qA.size()==1) zi(q2,qf,qb,false,true);
}
struct zR{
int QH,Q6,QM,end;
};
struct zO{
qF qK;
int zQ[qC];
zy zh[qC];
Sol value;
double qz=0;
zj Ql;
explicit zO(qF zC):qK(move(zC)),value(eval(qK)),Ql(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qK[k];
zQ[u]=k;
zh[k+1]=zh[k]+zs[u];
}
}
int at(int i) const{ return i>=0&&i<n?qK[i]:n; }
bool Q9(zR m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qK[i];
if(i+d-b>Hi[u])return false;
for(int v:zX[u]) if(zQ[v]>=b&&zQ[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qK[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zQ[v]>=b&&zQ[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qK[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qK[k]])return false;
}
return true;
}
double test(zR m,double qp,Sol& q1,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qp;
if(!qh&&(a+d-b>Hi[qK[a]]||a<Lo[qK[c]]))return qp;
zj Qg=0;
if(!zo){
zy left=zh[b]-zh[a],middle=zh[c]-zh[b],right=zh[d]-zh[c];
Qg=zP(left,middle+right)+zP(middle,right);
}
zj qi=value.qi+Qg;
if(qi>Ql)return qp;
int Qz=at(a-1),tail=at(d),x=qK[a],y=qK[b-1],u=qK[c],v=qK[d-1];
Link zA=zq[Qz][u]+zq[y][tail]-zq[Qz][x]-zq[v][tail];
if(b==c) zA=zA+zq[v][x]-zq[y][u];
else{
int f=qK[b],l=qK[c-1];
zA=zA+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qg*zp+rho*zA.zw;
if(qi>qj||value.qi>qj)
charge+=qz*zp*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zf=Q+value.qf.qq;
double gainChange=0;
if(zA.qq){
if(zf>0&&zf+zA.qq>0){
double r=double(zA.qq)/zf;
if(r-charge<=qp)return qp;
gainChange=log1p(r);
} else gainChange=zA.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qp||(!QK&&!Q9(m)))return qp;
q1={qi,value.qf+zA};
return deltaScore;
}
void apply(zR m,Sol q1){
auto [a,b,c,d]=m;
auto begin=qK.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q1;
if(value.beats(qa)||value.qi<z5.qi) qU(qK);
}
void z1(double qb,int sweeps){
Ql=max(qj,value.qi);
qz=value.qi>qj?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zt(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qb)return;
double qp=1e-13;
Sol q1;
zR qk{};
auto consider=[&](zR m){
Sol zJ;
double d=test(m,qp,zJ);
if(d>qp){
qp=d;
qk=m;
q1=zJ;
}
};
int lo=Lo[qK[i]],hi=Hi[qK[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qK[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qK[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qK[j]]<=i) consider({i,end,j,j+len});
}
if(qk.end){
apply(qk,q1);
Ql=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qC],inE[qC];
void QS(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qx()<1.14;
if(pr&&!zo&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QY=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qo=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qo=max(qo*.8,double(Q+qa.qf.qq));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zP(zs[i],zs[j])>0;});
int loc[qC];
zy cum[qC];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zs[s[i]];}
static float ql[qC][qC];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zw-zq[i][j].qq/qo;
if(!zo){
zy p=zs[i]+zs[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zP(zs[s[k]],p)>0) l=k+1;
else h=k;
}
zj d=zP(zs[s[a]],cum[l]-cum[a+1])+zP(cum[b]-cum[l],zs[s[b]]);
if(loc[i]>loc[j])d+=zP(zs[j],zs[i]);
z+=d*zp*.95*QY;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q6[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q6[j]).any()?0.:-double(ql[i][j]);},zo?.34:.64,15,qx()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qN[0][i]+qN[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q6[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q6[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zR propose(const zO& qc){
int i=zt(n),j=0;
unsigned kind=zt(16);
if(kind<8){
int u=qc.qK[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zt(wanted.size()),zt(wanted.size()));
j=qc.zQ[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zt(kind>=6?min(33,n):7);
if(zt(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zt(n);
else{
int qr=min(n,kind<11?13:49);
j=i+zt(2*qr+1)-qr;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zt(min(z3/2,8));
int right=zt(2)?left:1+zt(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zt(min(z3-1,12));
int k=zt(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QW(zO& r,double temp){
int i=zt(n);
int len=1;
if(zt(3)) len+=zt(min(n-i,zt(3)?4:14));
int e=i+len;
const qF& qK=r.qK;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qK[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zQ[p]<i) lo=max(lo,r.zQ[p]+1);
for(int s:zX[u]) if(r.zQ[s]>=e) hi=min(hi,r.zQ[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qK[i],y=qK[e-1];
const double slope=1./max(1,Q+r.value.qf.qq);
auto zT=[&](int a,int b){
return zq[a][b].qq*slope-zq[a][b].zw*rho;
};
auto insert=[&](int a,int b){
return zT(a,x)+zT(y,b)-zT(a,b);
};
zy load=r.zh[e]-r.zh[i];
double zc[qC];
zj spare=r.Ql-r.value.qi;
zc[i]=insert(r.at(i-1),r.at(e));
double qk=zc[i];
for(int j=i-1;j>=lo;--j){
int u=qK[j];
if(Hi[u]<j+len){lo=j+1;break;}
zj qt=zP(r.zh[i]-r.zh[j],load);
zc[j]=qt<=spare?insert(r.at(j-1),u)-qt*zp:-1e80;
qk=max(qk,zc[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qK[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zj qt=zP(load,r.zh[j+len]-r.zh[e]);
zc[j]=qt<=spare?insert(u,r.at(j+len))-qt*zp:-1e80;
qk=max(qk,zc[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zc[j]+9*temp>qk) sum+=exp((zc[j]-qk)/temp);
zc[j]=sum;
}
int j=lower_bound(zc+lo,zc+hi+1,z8()*sum)-zc;
if(j==i||j>hi)return;
zR m=j<i?zR{j,i,i,e}:zR{i,e,e,j+len};
Sol q1;
if(r.test(m,-1e50,q1,true)>-1e50) r.apply(m,q1);
}
void zG(qF a,qF b,bool qg,double qb){
if(a==b||qx()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qC],ib[qC];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qA(1,{0,0}),qd;
vector<Node> q2;
vector<Edge> qf;
q2.reserve(12*n);
qf.reserve(20*n);
q2.push_back({0,INF,0,0});
int index[qC]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qb)return;
int q3=q2.size();
qd.clear();
for(auto Q8:qA){
int x=Q8.x,y=Q8.y;
q2[at].begin=int(qf.size());
auto extend=[&](int u){
int zQ=qg?n-1-k:k;
if(zQ<Lo[u]||zQ>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zy q7=zs[u];
if(qg) swap(q7.zE,q7.zU);
if(index[i]<q3){
index[i]=int(q2.size());
q2.push_back({q2[at].zE+q7.zE,INF,0,0});
qd.push_back({i,j});
}
qf.push_back({u,index[i],q2[at].zE*q7.zU,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q2[at++].end=int(qf.size());
}
if(qd.empty())return;
qA.swap(qd);
}
zi(q2,qf,qb,qg);
}
void bridge(zO& r,double temp){
int k=zt(n),u=r.qK[k];
bool qg=zt(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zt(adj.size()),zt(adj.size()))],j=r.zQ[v];
if(qg) swap(k,j);
if(j==k+1)return;
zR qk{};
Sol pick;
double zL=temp*log(z8());
auto qV=[&](zR m){
Sol val;
double d=r.test(m,zL,val);
if(d>zL){zL=d;qk=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qK[i]]-i);
if(Lo[r.qK[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qK[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qK[i]])continue;
qV({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qV({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qV({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qV({j,k+1-h,k+1-h,k+1});
}
}
if(qk.end) r.apply(qk,pick);
}
void Zc(zO& qZ,double qb,int qn){
double begin=qx();
if(qb<=begin)return;
bool qX=!zo&&z5.qi>=qj-qj/200;
double heat=(qn%3==0?.15:qn%3==1?.075:.24)/n;
if(zo&&qh) heat*=.48;
if(!zo&&qh&&!qn) heat=.094/n;
if(!qX&&!zo&&qn) heat=(qn%3==1?.054:qn%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qZ.qK;
qZ.Ql=qX&&qn%3!=0?qj+qj/500:qj;
for(;;){
double t=(qx()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zo?-4.35:qn?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qX){
qF qa=ans;
zG(qa,qZ.qK,qn&1,min(qb,qx()+.006));
zG(checkpoint,qZ.qK,!(qn&1),min(qb,qx()+.006));
checkpoint=qZ.qK;
nextJoin+=.16;
}
qZ.qz=5+200*t*t*t;
if(t>.83&&qZ.value.qi>qj) qZ=zO(ans);
if(t>.83) qZ.Ql=qj;
if(!qX&&!zo){
for(int k=0;k<100;++k) bridge(qZ,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QW(qZ,temp*.92);
}
for(int q7=0,zD=qX||zo?1024:448;q7<zD;++q7){
zR move=propose(qZ);
if(!move.end)continue;
Sol q1;
double zv=temp*log(z8());
if(qZ.test(move,zv,q1)>zv) qZ.apply(move,q1);
}
}
}
qF Qb(qF ref,int qr,int qB,bool qE,double zU,
double bias,double qb,bool zB=false){
using q5=uint64_t;
if(qx()>=qb||int(ref.size())!=n)return{};
if(qE) reverse(ref.begin(),ref.end());
int loc[qC],rel[qC],Qa[qC];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qr,qE?n-1-Hi[u]:Lo[u]);
Qa[u]=min(i+qr,qE?n-1-Lo[u]:Hi[u]);
}
double qo=max(1,Q+qa.qf.qq);
auto worth=[&](int u,int v){
const Link& e=qE?zq[v][u]:zq[u][v];
return n*(e.qq/qo-rho*e.zw);
};
double row[qC]={},col[qC]={};
for(int q7=0;q7<4&&bias>0;++q7){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qr-1);
int right=a==n?n:min(n,loc[a]+2*qr+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q7&1)?b:a,v=(q7&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qa[u]<n-1)continue; }
else if(rel[u]+1>Qa[v]||Qa[u]+1<rel[v] ||
(qE?q6[v][u]:q6[u][v]))continue;
double z=worth(u,v)-((q7&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q7&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> qR((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
qR[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,ze;};
struct End{double qw;int u,ze;};
struct Group{q5 qD;End qk,qy;};
vector<Zf> history;
history.reserve(2*qB*n);
vector<Group> qJ,qd;
const End empty{-1e80,n,-1};
qJ.push_back({(q5(1)<<qr)-1,{0,n,-1},empty});
int size=1;
while (size<qB*(4*qr+8)) size*=2;
vector<int> Q1(size,-1),qu(size,-1);
vector<q5> keys(size);
qd.reserve(qB*(qr+2));
vector<Node> q2;
vector<Edge> qf;
struct Proposal{int from,u,qT;};
vector<Proposal> list;
vector<int> zY;
int Qe=0;
if(zB){
q2.reserve(n*qB+1);
q2.push_back({0,INF,0,0});
qf.reserve(min(650000,n*qB*4));
list.reserve(qB*(qr+2));
zY.resize(qB*(qr+2)+1);
}
const double Q7=(qE?-1.:1.)*n*zU*zp;
if(zB&&zU<1.15&&bias>.45&&qb-qx()>.77){
struct T{q5 key;float high,second;unsigned a,b;};
const int maxW=13824,H=65536;
vector<T> map(H),qA;
vector<int> qu(H,-1),zF;
vector<unsigned> hist;
int offsets[qC+1];
hist.reserve(2*maxW*n);
qA.push_back({(1ULL<<qr)-1,0,-1e35f,unsigned(n),unsigned(n)});
int use=maxW;
double QH=qx(),mass=0;
for(int k=0;k<n;k++){
if(qx()+.005>=qb)return{};
if(k>=12&&k%5==0){
double per=(qx()-QH)/mass;
use=clamp(int(min(double(maxW),.9*max(.0,qb-qx()-.007)/(per*(n-k)))),40,maxW);
}
mass+=qA.size();
int left=k-qr,right=min(n-1,k+qr);
q5 need[64]={},qG[64]={},released=0;
q5 full=(1ULL<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k)released|=1ULL<<p;
qG[max(0,Qa[u]-k)]|=1ULL<<p;
for(int a:(qE?zX[u]:pre[u]))if(loc[a]>=left)need[p]|=1ULL<<(loc[a]-left);
}
for(int d=1;d<=qr;++d)qG[d]|=qG[d-1];
zF.clear();
for(int i=0;i<int(qA.size());i++){
auto& t=qA[i];
q5 qS=full&~t.key;
q5 qm=qS&released;
if(!(t.key&1))qm&=1;
for(int d=0;d<qr&&qm;d++){
q5 must=qS&qG[d];
if(__builtin_popcountll(must)>=d+1){qm&=must;break;}
}
const double* a=&qR[(t.a&511)*(n+1)];
const double* b=&qR[(t.b&511)*(n+1)];
zy crossed;
while(qm){
int p=__builtin_ctzll(qS);
q5 bit=1ULL<<p;
int u=ref[p+left];
qS^=bit;
if((qm&bit)&&!(need[p]&~t.key)){
double x=t.high+a[u],y=t.second+b[u];
float qw=max(x,y)-Q7*zP(crossed,zs[u])+(k+1==n?qR[u*(n+1)+n]:0.);
unsigned qP=((2*i+(x<y))<<9)|u;
q5 qT=(t.key|bit)>>1;
int h=(qT*11995408973635179863ULL)>>48;
T& q=map[h];
if(qu[h]!=k){
qu[h]=k;zF.push_back(h);q={qT,qw,-1e35f,qP,unsigned(n)};
}else if(qw>q.high){
if(q.key==qT){q.b=q.a;q.second=q.high;}
else{q.key=qT;q.second=-1e35f;q.b=n;}
q.high=qw;q.a=qP;
}else if(q.key==qT&&qw>q.second){q.b=qP;q.second=qw;}
}
qm&=~bit;
crossed=crossed+zs[u];
}
}
if(zF.empty())return{};
if(int(zF.size())>use){
nth_element(zF.begin(),zF.begin()+use,zF.end(),[&](int i,int j){return map[i].high>map[j].high;});
zF.resize(use);
}
qA.clear();offsets[k]=hist.size();
for(int h:zF){
auto& t=map[h];hist.push_back(t.a);hist.push_back(t.b);qA.push_back(t);
}
}
qF qc(n);
for(int k=n-1,i=0;k>=0;k--){
auto x=hist[offsets[k]+i];
qc[k]=x&511;i=x>>9;
}
if(qE)reverse(qc.begin(),qc.end());
qU(qc);
return qc;
}
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qb)return{};
int left=k-qr,right=min(n-1,k+qr);
q5 need[64]={},qG[64]={},released=0;
q5 full=(q5(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=q5(1)<<p;
qG[max(0,Qa[u]-k)]|=q5(1)<<p;
for(int a:(qE?zX[u]:pre[u]))
if(loc[a]>=left) need[p]|=q5(1)<<(loc[a]-left);
}
for(int d=1;d<=qr;++d) qG[d]|=qG[d-1];
qd.clear();
list.clear();
for(const Group& g:qJ){
q5 qS=full&~g.qD;
q5 qm=qS&released;
if(!(g.qD&1)) qm&=1;
for(int d=0;d<qr&&qm;++d){
q5 Qm=qS&qG[d];
if(__builtin_popcountll(Qm)>=d+1){qm&=Qm;break;}
}
if(!qm)continue;
const double* a=&qR[g.qk.u*(n+1)];
const double* b=&qR[g.qy.u*(n+1)];
zy crossed;
while (qm){
int p=__builtin_ctzll(qS);
int u=ref[left+p];
q5 bit=q5(1)<<p;
qS^=bit;
if(qm&bit){
qm^=bit;
if(!(need[p]&~g.qD)){
double s=g.qk.qw+a[u],t=g.qy.qw+b[u];
double value=max(s,t)-Q7*zP(crossed,zs[u]);
if(k==n-1) value+=qR[u*(n+1)+n];
End end{value,u,s>=t?g.qk.ze:g.qy.ze};
q5 qT=(g.qD|bit)>>1;
int h=int((qT*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qu[h]==k&&qd[Q1[h]].qD!=qT) h=(h+1)&(size-1);
if(qu[h]!=k){
qu[h]=k;
keys[h]=qT;
Q1[h]=int(qd.size());
qd.push_back({qT,end,empty});
} else{
auto& e=qd[Q1[h]];
if(end.qw>e.qk.qw){e.qy=e.qk;e.qk=end;}
else if(end.qw>e.qy.qw) e.qy=end;
}
if(zB) list.push_back({Qe+int(&g-qJ.data()),u,Q1[h]});
}
}
crossed=crossed+zs[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qB){
nth_element(qd.begin(),qd.begin()+qB,qd.end(),
[](const Group& a,const Group& b){return a.qk.qw>b.qk.qw;});
if(zB){
q5 Qf=(q5(1)<<qr)-1;
for(int i=qB;i<int(qd.size());++i) if(qd[i].qD==Qf){
swap(qd[i],qd[qB-1]);
break;
}
}
qd.resize(qB);
}
if(zB){
int q3=q2.size();
q2.resize(q3+qd.size(),{0,INF,0,0});
fill(zY.begin(),zY.end(),-1);
for(int i=0;i<int(qd.size());++i){
q5 key=qd[i].qD;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qu[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qu[h]!=k)return{};
zY[Q1[h]]=q3+i;
}
int it=0;
for(int j=Qe;j<q3;++j){
Node& qI=q2[j];
qI.begin=qf.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zY[x.qT];
if(to<0)continue;
int u=x.u;
zy q7=zs[u];
if(qE) swap(q7.zE,q7.zU);
q2[to].zE=qI.zE+q7.zE;
qf.push_back({u,to,qI.zE*q7.zU,0});
}
qI.end=qf.size();
}
Qe=q3;
if(qf.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.ze});
e.ze=int(history.size())-1;
};
save(g.qk);
if(g.qy.qw>-1e75) save(g.qy);
}
qJ.swap(qd);
}
qF qc;
for(int i=qJ[0].qk.ze;i>=0;i=history[i].ze) qc.push_back(history[i].u);
if(!qE) reverse(qc.begin(),qc.end());
qU(qc);
if(zB&&qx()<qb) zi(q2,qf,qb,qE);
return qc;
}
void bandSearch(qF zf,int w,double qb){
if(qx()>=qb||zf.empty())return;
vector<Node> q2;
vector<Edge> qf;
q2.reserve(65536);
qf.reserve(230000);
q2.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qC],qM[qC];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qx()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qD=0;
for(int p:pre[u]) if(where[p]>=left) qD|=1<<(where[p]-left);
qM[j-left]=qD;
}
int nextLayer=q2.size();
qd.clear();
unsigned qm=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qm|=1u<<(i-left);
}
for(int qD:masks){
int id=startLayer++;
q2[id].begin=qf.size();
zj zE=q2[id].zE;
unsigned q4=(qD&1)?qm&~qD:qm&1;
for(;q4;q4&=q4-1){
int j=__builtin_ctz(q4);
if(qM[j]&~qD)continue;
int u=zf[left+j],qT=(qD|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(qT)>>w)>(w==7?2:1))continue;
if(lookup[qT]<nextLayer){
lookup[qT]=q2.size();
q2.push_back({zE+zs[u].zE,INF,0,0});
qd.push_back(qT);
}
qf.push_back({u,lookup[qT],zE*zs[u].zU,0});
}
q2[id].end=qf.size();
}
masks.swap(qd);
if(qf.size()>800000||masks.empty())return;
}
zi(q2,qf,qb);
}
void remix(const qF& qc,double qb,int Qu){
qF zg[2];
int run=1+zt(6),QT=0;
for(int u:qc){
if(!zt(run)) QT^=1;
zg[QT].push_back(u);
}
Qq(zg[0],zg[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qx()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q2=back?pre:zX;
for(int u:topo){
auto& qf=q2[u];
for(int i=int(qf.size())-1;i>0;--i) swap(qf[i],qf[zt(i+1)]);
}
qF qc=contract(cover(back),back,unique);
qU(qc);
if(qa.qi>qj) qU(q0(qc,back,0));
}
for(int it=0;qa.qi>qj&&qx()<qb;++it){
if(!q9.empty()){
zO work(q9);
work.z1(min(qb,qx()+.08),12);
if(qa.qi>qj) bandSearch(q9,4,qb);
if(qa.qi>qj&&qx()<qb)
Qb(q9,14+it%3*5,160,it%2,1e11,0.,min(qb,qx()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qx()<qb;++t) remix(q9,qb,0);
}
if(qa.qi<=qj)return;
qF qv(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q4=back?zX[u]:pre[u];
if(!q4.empty()) qv[u]=q4[zt(q4.size())];
}
qF qc=contract(qv,back,unique);
qU(qc);
for(int dir=0;dir<2;++dir){
qF q1=q0(qc,dir,0);
qU(q1);
if(qa.qi<=qj)return;
if(!q1.empty()&&qx()<qb){
zO repair(q1);
repair.z1(min(qb,qx()+.04),8);
}
}
}
}
qF bundles(const qF& Qf,double jitter,bool inverse){
struct Block{
qF qc;
int rel,Qa;
double center;
bitset<qC> in,qP,qd;
};
vector<Block> za(n);
int zW[qC],Qr[qC];
for(int k=0;k<n;++k){
int u=Qf[k];
zW[u]=u;
Qr[u]=k;
auto& b=za[u];
b.qc={u};
b.rel=Lo[u];b.Qa=Hi[u];
b.qP=q6[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zq[u][v].qq/max(1.,Q+88000.*(n-1))-zq[u][v].zw*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qw=Qs(u,v);
double row=out[0]==v&&out.size()>1?Qs(u,out[1]):Qs(u,out[0]);
double col=in[0]==u&&in.size()>1?Qs(in[1],v):Qs(in[0],v);
double zA=qw-.5*(row+col);
double zK=zA+.27*qw+jitter*(z8()-.5);
zK-=.12*abs(Qr[u]-Qr[v])/n;
if(zK>.034) bids.emplace_back(-zK,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zW[u],b=zW[v];
if(a==b)continue;
auto& x=za[a];auto& y=za[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qP&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qP|y.qP)&~all;
auto zX=(x.qd|y.qd)&~all;
if((pre&zX).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qa,y.Qa-len,n-sz-int(zX.count())});
if(lo>hi)continue;
for(int z:y.qc) zW[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qa=hi;x.in=all;x.qP=pre;x.qd=zX;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=za[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qa+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qF hint;
for(auto [t,a]:sorted){
auto& qc=za[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return q0(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qC][qC];
static int qu=0;
double denom=1./max(1,Q+qa.qf.qq);
double out[qC]={},in[qC]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qq*denom-z.zw*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qN[0][i];
in[i]=.095*in[i]+1.81*qN[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qo=heat/n;
int Qj[qC]={},Ze=0;
qF qJ=ans;
double qP=qa.zd();
static float qt[qC][qC];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qt[i][j]=w(i,j);
static float qs[qC][qC];
vector<pair<int,int>> touched;
auto zD=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qs[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qs[u][v]=0;qt[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qJ[k-1],v=qJ[k];
if(!qs[u][v])touched.push_back({u,v});
qs[u][v]+=.064/n;qt[u][v]=w(u,v)-qs[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zZ=0,q8=6;
zO QE(ans);
double QC=0;
while(qx()<stop){
double rent=0;
if(QY>1){
qP=QE.value.zd()-QC;
rent=(QY-1)*zp*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zO r=QE;
double z2=QC,Qc=0;
qF branch;
double zM=-1e90;
double zz=qa.zd();
++tries;++qu;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zt(q8);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zt(2);
double zu=qo*(.3+z8())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zt(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zQ[list[zt(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zt(n+1-l);
if(zt(2))cut+=l;
}
for(int z=op==1?2+zt(14):0;z>0;--z){
int k=1+zt(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qj+qj/800;
r.qz=3;
if(QY>1||(!narrow&&zt(8))){
struct Zb{
zO r;
int Qm;
double qz;
};
struct Pick{
zR m;Sol v;
int qd,who,u,vv;
double qw,tax;
};
vector<Zb> qA,QD;
qA.reserve(10);QD.reserve(10);
qA.push_back({QE,cut,QC});
double QX=.81+.14*z8();
int Qk=4+zt(4);
static int Qd[qC][qC];
for(int z=0;z<min(Qw,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qp=qP-.24/n;
for(int j=0;j<int(qA.size());j++){
auto& qI=qA[j];auto& p=qI.r;
int k=qI.Qm;
Qd[p.at(k-1)][p.at(k)]=qu;
double zf=p.value.zd()-qI.qz;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qK[a]]||Lo[p.qK[b]]>a)return;
int l=p.at(a-1),x=p.qK[a],m=p.qK[b-1],y=p.qK[b],h=p.qK[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qd[u][v]==qu)return;
zj Qg=mode==0?0:zP(p.zh[b]-p.zh[a],p.zh[d]-p.zh[b]);
if(mode&&p.value.qi+Qg>qj)return;
double q=zf+qt[l][y]+qt[m][t]+qt[h][x]-qt[l][x]-qt[m][y]-qt[h][t]-Qg*zp;
double val=q+QX*loss(u,v)-rent*(p.value.qi+Qg-QE.value.qi);
if(val+.3*zu<=qp)return;
val+=.3*zu*z8();
if(val<=qp)return;
int zQ=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zQ=r;break;}
if(zQ<num&&val<=top[zQ].qw)return;
zR mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qi+Qg,p.value.qf+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qI.qz+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t];
if(zQ==num)num=min(num+1,Qk);
while(zQ&&top[zQ-1].qw<val){top[zQ]=top[zQ-1];zQ--;}
top[zQ]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qp=top[num-1].qw;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qC> F,G;
F.set(k);G.set(k);
auto add=[&](int i,bool left){
if(i<0||i>n)return;
if(left&&!F[i])a[A++]=i,F.set(i);
if(!left&&!G[i])b[B++]=i,G.set(i);
};
int h=z?4:7;
for(int s=-h;s<=h;s++)add(k+s,true),add(k+s,false);
int l=A,r=B;
if(k)for(int v:outE[p.qK[k-1]]){
add(p.zQ[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qK[k]]){
add(1+p.zQ[v],false);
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
for(int u:outE[p.qK[k-1]]){
int i=p.zQ[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qK[k]]){
int i=p.zQ[u]+1;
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
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qA[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qw=p.v.zd()-p.tax-rent*(p.v.qi-QE.value.qi);
if(qw>max(zM,qP-.16/n)){zM=qw;branch=row.qK;Qc=p.tax;}
}
if(qa.zd()>zz+1e-12)break;
qA.swap(QD);
}
}else
for(int t=0;t<Qw&&qx()<stop;t++){
zR qk{};
Sol q1;
double high=-1e9,zv=-(t?.62:.48)/n;
int qd=-1;
double ze=-1e9,qy=-1e9,third=-1e9;
Sol ins;int send=0;zR QV{};
double bias=.019/n;
auto qV=[&](zR m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qu||ban[y][q]==qu)return;
double zA=qt[l][u]+qt[y][q]-qt[l][x]-qt[z][q];
if(b==c)zA+=qt[z][x]-qt[y][u];
else zA+=qt[z][r.qK[b]]+qt[r.qK[c-1]][x]-qt[y][r.qK[b]]-qt[r.qK[c-1]][u];
zy X=r.zh[b]-r.zh[a],Y=r.zh[c]-r.zh[b],Z=r.zh[d]-r.zh[c];
zj dc=zP(X,Y+Z)+zP(Y,Z);
zj qi=r.value.qi+dc;
if(qi>r.Ql)return;
double qq=zA-zp*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qq<=zv)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qu)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qK[b]]==qu||ban[r.qK[c-1]][x]==qu)return;
check(z,r.qK[b],a+d-c);check(r.qK[c-1],x,a+d-b);
}
double ql=qq+min(floorGap,weak)*credit+zu*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>ze){
third=qy;qy=ze;ze=ql;QV=m;ins=v;send=carry;
}else if(ql>qy){third=qy;qy=ql;}
else third=ql;
};
const int H=close?2:zt(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Ze)return;
Qj[i]=Ze;ze=qy=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qK[a],y=r.qK[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qK[b+k-1]]>a+k-1)break;
qV({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qK[a-k]]<b-k)break;
qV({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qK[a+k]]>a)continue;
qV({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qK[b-k-1]]<b-1)continue;
qV({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qV({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qV({a,a+2,b,b+2});
if(!close){qV({a,a+1,b,b+2});qV({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qV({a,a+1,b,b+i});
qV({a,a+2,b,b+i});
if(b-a>i){qV({a,a+i,b,b+1});qV({a,a+i,b,b+i});}
}
}
}
}
if(ze>-1e8){
double merit=ze+min(bias,.23*(ze-qy+(close?0:ze-third)));
if(merit>high){
high=merit;qk=QV;q1=ins;qd=send;
zv=max(zv,high-bias-floorGap*credit-zu);
}
}
};
++Ze;
int rad=narrow?17:close?7:zt(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qK[cut-1]]){scan(r.zQ[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qK[cut]]){scan(r.zQ[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.QH,qk.Q6,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qu;
auto [a,b,c,d]=qk;
auto qz=[&](int k){return qs[r.at(k-1)][r.at(k)];};
z2-=qz(a)+qz(b)+qz(d)+(b==c?0:qz(c));
r.apply(qk,q1);
z2+=qz(a)+qz(a+d-c)+qz(d)+(b==c?0:qz(a+d-b));
if(qa.zd()>zz+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.zd()-z2>zM&&r.value.zd()-z2>qP-.175/n){
zM=r.value.zd()-z2;Qc=z2;branch=r.qK;
}
if(r.value.zd()<zz-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zG(ans,r.qK,zt(2),stop);
bool win=qa.zd()>zz+1e-12;
if(win){zZ=0;q8=max(6,q8-2);}
else if(++zZ%84==0)q8=min(19,q8+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zM>qP?2:.28);
if(win||zZ>=340){
if(zZ>=340||touched.size()>30)reset();
zZ=0;qJ=ans;QE=zO(ans);QC=zD(ans);qP=qa.zd()-QC;
}else if(zM+Qc>zz-.86/n&&zM>qP+drift*log(z8())){
qJ=move(branch);qP=zM;QC=Qc;QE=zO(qJ);
}
if(zZ&&zZ%21==0){
for(int z=0;z<1+q8/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zt(n-1),u=qJ[j-1],v=qJ[j];
double s=(.04/n+loss(u,v))/(1+30*n*qs[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zD(qJ);qP=QE.value.zd()-QC;
}
}
reset();
}
void search(){
if(QJ()){Qo=true;return;}
const double hard=zL-.015;
double qe=min(hard,max(qx()+.75,zL*.35));
if(!qh) QB(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qe=hard-.02;
if(range>=n*95&&(qh||zo))qe=min(qe,qx()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qx()>=qe)return;
QS();
if(qh){
qU(matching(max(1.,Q+91000.*(n-1)),0.,0.,qe*.28));
if(zo){
for(int t=0;t<3&&!Qo&&qx()<qe*.30;++t){
int denom=max(1,Q+qa.qf.qq);
qU(matching(denom,0.,0.,min(qe*.30,qx()+.29)));
if(Q+qa.qf.qq==denom)break;
}
}
}
if(Qo)return;
zO Zd(ans);
Zd.z1(min(qe,qx()+.14),16);
if(zo&&qh) zN(min(qe,qx()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zM=!qh&&z3<75*n;
qF Qi=q9;
if(!qh&&z5.qi<qj-qj/200){
for(int q7=0;q7<4&&qx()<qe*.13;++q7){
qF qc=bundles(q7<2?q9:ans,.02+q7*.019,q7%2);
if(eval(qc).qi>qj)continue;
zO zx(qc);
qU(qc);
zx.z1(min(qe,qx()+.023),5);
zG(ans,zx.qK,q7%2,min(qe,qx()+.012));
}
}
double QZ=qa.zd();
int zZ=0;
for(int qn=0;qx()<qe;++qn){
if(qa.zd()>QZ+1e-8){QZ=qa.zd();zZ=0;}
else ++zZ;
if(zZ>=5&&qx()>.94&&(n<=68||z3<=9*n))break;
bool qX=!zo&&z5.qi>=qj-qj/200;
if(qn==1&&zM&&!qX&&qx()+.97<qe){
Qb(ans,21,450,true,1.,.75,min(qe,qx()+2.21),true);
}
if(zM&&!qX&&qx()<qe){
int w=qn%3==0?15:qn%3==1?10:22;
int Qk=min(qn%3==0?620:470,148000/n);
qF zx=Qb(ans,w,Qk,qn%2,qn%3==1?.72:1.,qn%3==1?.2:.78,
min(qe,qx()+.50),true);
if(eval(zx).qi<=qj){
zO tune(zx);
tune.z1(min(qe,qx()+.03),5);
}
}
if(!qh&&qx()<qe){
int w=qX?5:(qn%3==0?4:qn%3==1?7:9);
bandSearch(ans,w,min(qe,qx()+(qX?.25:.12)));
}
if(qX&&!qh&&qx()<qe){
int qr=qn%3==0?14:qn%3==1?21:10;
int qB=min(520,106000/n);
Qb(qn%3==0?q9:ans,qr,qB,qn%2,
max(1.,marginal*(qn%2?.90:1.04)),qn%3==0?.0:.35,
min(qe,qx()+.49),true);
}
if(qn&&!qh){
double qb=min(qe,qx()+.035);
for(int k=0;k<3&&qx()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zo&&qh&&qn) zN(min(qe,qx()+.15));
qF old=ans;
qF qc=ans;
if(qn%4==2&&(qX||qh||qn>4)){
qF qy=(!qX&&!qh)?
bundles(q9,.1,zt(2)):q0(q9,zt(2),.6+z8()*2.);
Sol v=eval(qy);
if(v.qi<=qj){
qU(qy);
qc=move(qy);
} else if(qX) qc=q9;
}
if(qn&&qh&&qn%3==1){
qF qy=matching(max(1,Q+qa.qf.qq),zo?0.:5.,.02*z8(),min(qe,qx()+.12));
if(eval(qy).qi<=qj){
qU(qy);
qc=move(qy);
}
}
zO work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qh) slice*=.45;
if(zM&&!qX) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qe-reserve,qx()+slice),qn);
if(!qh&&qx()<qe){
double qb=min(qe,qx()+.050);
zG(ans,work.qK,qn&1,qb);
zG(ans,Qi,!(qn&1),qb);
zG(ans,old,qn&1,qb);
Qi=work.qK;
}
if(qx()>=qe-reserve-.001&&reserve>0){
bandSearch(ans,4,qe);
break;
}
zO polish(ans);
polish.z1(min(qe,qx()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qi<=qj)Zg(zL-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
