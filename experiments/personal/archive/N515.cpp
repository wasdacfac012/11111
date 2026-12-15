#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qt = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zH = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zr(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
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
int qp=0,zu=0;
Link operator+(Link b) const{ return{qp+b.qp,zu+b.zu}; }
Link operator-(Link b) const{ return{qp-b.qp,zu-b.zu}; }
};
struct zB{
zg zA=0,zY=0;
zB operator+(zB b) const{ return{zA+b.zA,zY+b.zY}; }
zB operator-(zB b) const{ return{zA-b.zA,zY-b.zY}; }
};
zg zL(zB a,zB b){ return b.zA*a.zY-a.zA*b.zY; }
int n,Q,Lo[qt],Hi[qt];
zg qj,zh;
double zl;
zB zq[qt];
Link zo[qt][qt];
qE pre[qt],z1[qt],topo;
bitset<qt> qV[qt],succs[qt];
bool qh=true,zn=true;
struct Sol{
zg qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zl - qe.zu*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qj||qu.qi>qj)return qi<qu.qi;
return za()>qu.za()+1e-13;
}
};
Sol qa,z4;
qE ans,q7;
bool readProblem(){
n=zp.qU();
if(n<1||n>=qt)return false;
zg Q4=zp.qU();
qj=zp.qU();
zl=1./qj;
for(int i=0;i<n;++i){
Q+=zp.qU(true);
zq[i]={zp.qU(),zp.qU()};
zh+=Q4*zq[i].zY+zp.qU()*zq[i].zA;
if(zL(zq[i],zq[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].qp=zp.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].zu=zp.qU(true);
int m=zp.qU();
qh=(m==0);
while (m--){
int u=zp.qU()-1,v=zp.qU()-1;
z1[u].push_back(v);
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
Lo[u]=max(Lo[u],int(qV[u].count()));
for(int v:z1[u]){
qV[v]|=qV[u];
qV[v].set(u);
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
Sol eval(const qE& qc){
if(int(qc.size())!=n)return{};
Sol value{zh,{}};
zg context=0;
bitset<qt> Qk;
int q0=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qk[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qk[v])return{};
Qk.set(u);
value.qi+=context*zq[u].zY;
context+=zq[u].zA;
value.qe=value.qe+zo[q0][u];
q0=u;
}
return value;
}
void qS(const qE& qc){
Sol v=eval(qc);
if(v.qi<z4.qi){
z4=v;
q7=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qI(n),qv(n),q6(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q6[qA]=q6[qA&(qA-1)]+zq[__builtin_ctz(qA)].zA;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qv[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q6[qA]*zq[u].zY);
}
}
qE zy;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qd]+q6[qA]*zq[u].zY){
zy.push_back(u);
qA=qd;
break;
}
}
}
qS(zy);
if(n>11)return false;
zy.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qP)->void{
if((++calls&4095)==0&&qz()>zH*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qS(zy);
return;
}
for(int s=qv[zy.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qd=z3|(1<<u);
zg qi=cur.qi+q6[z3]*zq[u].zY;
if(qI[u]&~z3||qi+tail[qd]>qj)continue;
zy.push_back(u);
visit(visit,qd,{qi,cur.qe+zo[qP][u]},u);
zy.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qE qX(const qE& hint,bool qg,double focus){
vector<int> z9(n),rel(n),QE(n),qR(n),z6(n);
for(int k=0;k<n;++k){
int u=hint[k];
z6[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
z9[u]=qg?n-1-Lo[u]:Hi[u];
++QE[z9[u]];
qR[u]=(qg?z1[u]:pre[u]).size();
}
for(int i=0,zz=0;i<n;++i){
zz+=QE[i];
QE[i]=i+1-zz;
}
qE result;
int q0=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||z9[u]>bound)continue;
Link zP=qg?zo[u][q0]:zo[q0][u];
double bid=-double(z6[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zu)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qg?pre[pick]:z1[pick])) --qR[v];
for(int j=i+1;j<z9[pick];++j) --QE[j];
result.push_back(pick);
q0=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qs(n,-1),Qd(n,-1);
auto augment=[&](auto&& self,int u,int qx)->bool{
for(int v:(qg?pre[u]:z1[u])) if(Qd[v]!=qx){
Qd[v]=qx;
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
qE contract(qE qs,bool qg,bool& unique){
vector<zB> size(zq,zq+n);
vector<qE> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qE qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
zg zx=u<0?0:zL(size[u],size[v]);
if(u<0||(qg?zx>0:zx<0)){
u=v;
tie=false;
} else if(!zx) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qW:q8[qs[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qr(const qE& a,const qE& b,double zk,int Qu){
if(a.empty()||b.empty()||qz()>=zk)return;
const qE* qN[2]={&a,&b};
int QR[qt],where[qt],qI[qt]={};
int count[2]={int(a.size()),int(b.size())};
zg zA[2][qt]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*qN[s])[j];
QR[u]=s;
where[u]=j;
zA[s][j+1]=zA[s][j]+zq[u].zA;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zz=(count[0]+1)*stride;
struct Step{ zg qH; int u,to; };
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
int u=(*qN[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qI[u]>zM-index||grid[to].low==INF)continue;
zg qr=zq[u].zY*(zA[0][i]+zA[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qR++]={qr,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qv=qj-zh-grid[0].low;
qE qc;
for(int at=0;at!=zz-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qS(qc);
if(Qv<0)return;
vector<array<double,2>> value(zz);
double zG=1,low=1,high=0;
for(int it=0;it<Qu&&qz()<zk;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zo[u][v].qp/qm-zo[u][v].zu*rho; };
for(int at=zz-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qR ? -1e100:0.;
for(int h=0;h<zb.qR;++h)
future=max(future,zP(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zG*x.qH*zl;
}
}
int q0=n;
zg qL=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zz-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zP(q0,cell.move[1].u)>value[at][0]+zP(q0,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
q0=x.u;
qc.push_back(q0);
at=x.to;
}
qS(qc);
if(constrained) low=zG;
else if(zG>1) high=zG;
else if(Q+qa.qe.qp==qm)break;
else continue;
zG=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zm,const qE& qd){
int a[3][qt],l[3]={},id[qt],at[qt],need[qt][3]={};
zg sum[3][qt]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zm[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zq[u].zA;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zY=1;
for(int pass=0;pass<9&&qz()<zH*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zH*.65)return false;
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
Link e=zo[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zq[u].zA)*zq[u].zY*zl*zY;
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
Sol r=eval(q);qS(q);
if(r.qi>qj){zY*=10;continue;}
if(zY>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qt],QW=1;
bool pr;
template<class F>void Qz(F c,double Qf,int Qu,double q0){
double QY[2][qt]={};
for(int h=0;h<Qu&&qz()<q0;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qf;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qJ,QY,sizeof QY);
}
void braid(qE zm,const qE& qd,int qy,double zY,double qb,bool rev,double Q2){
int m=zm.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qt],id[qt],z9[qt],Qb[qt],z7[qt]={};
qE qN[96];
zB suf[qt];
for(int i=0;i<m;i++){
auto& l=qN[i];
for(int u=zm[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q0=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q0;id[u]=i;
z9[u]=rev?n-1-Lo[u]:Hi[u];
Qb[u]=rev?n-1-Hi[u]:Lo[u];
zB a=zq[u];if(rev)swap(a.zY,a.zA);
suf[u]=suf[q0]+a;z7[u]=z7[q0]+1;q0=u;
}
}
static zg D[qt][qt],qH[qt][qt];
static double link[qt][qt];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zg zd=zh;
for(int i=0;i<m;i++)for(int u:qN[i]){
zd+=(suf[u].zA-suf[nx[u]].zA)*suf[nx[u]].zY;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(qN[i].size())-1;a>=0;a--)for(int b=int(qN[j].size())-1;b>=0;b--){
int u=qN[i][a],v=qN[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qV[x])[y]||Qb[x]>=z9[y])return INF;
return D[nx[x]][y]+(suf[x].zA-suf[nx[x]].zA)*suf[y].zY;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zd+=D[qN[i][0]][qN[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zo[v][u]:zo[u][v];
link[u][v]=e.qp/qm-e.zu*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?qV[j][i]:qV[i][j])||Qb[i]+1>z9[j]||Qb[j]>z9[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qt][qt],Z[qt][qt],P[qt][qt];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zl*n*zY;};
auto Qf=[&](int p,int q){
if((rev?succs[p]:qV[p])[q]||Qb[p]+1>z9[q]||Qb[q]>z9[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(qN[i].size())-1;a>=0;a--)for(int b=int(qN[j].size())-1;b>=0;b--){
int u=qN[i][a],v=qN[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qf(u,v),Qf(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
static float cmpOrder[qt][qt];
auto recordOrder=[&](int u,int v,double* f){
constexpr double weights[]={0.179783,0.0951269,0.680663,0.0120582,1.00616,-1.18273,0.994933,0.662777,0.154186,0.134899,6.15868,0.223169,-2.48995,2.49783,0.170192,1.26485};
double q=1./(1.+exp(-clamp(inner_product(f,f+16,weights,0.),-20.,20.)));
cmpOrder[u][v]=q;cmpOrder[v][u]=1-q;
};
static double ma[qt][qt],mz[qt][qt];
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int u:qN[i])for(int v:qN[j])ma[u][v]=mz[u][v]=0;
int a=qN[i][0],b=qN[j][0];
ma[a][b]=mz[a][b]=1;
for(int u:qN[i]){
double pa=0,pz=0;
for(int v:qN[j]){
int x=nx[u],y=nx[v];
auto e=[&](double d){return d< -24*T?0.:exp(min(0.,d/T));};
double p=ma[u][v]*e(A[x][v]-tax(u,v)-A[u][v]);
ma[x][v]+=p;ma[u][y]+=ma[u][v]-p;
double r=mz[u][v]*e(Z[x][v]-tax(u,v)-Z[u][v]);
double w=mz[u][v]*e(Z[x][y]+Qf(u,v)-Z[u][v]);
double z=mz[u][v]*e(Z[x][y]+Qf(v,u)-Z[u][v]);
mz[x][v]+=r;mz[x][y]+=w+z;mz[u][y]+=max(0.,mz[u][v]-r-w-z);
pa+=p;pz+=r+w;
auto logit=[](double p){p=clamp(p,.0001,.9999);return log(p/(1-p));};
double h=(z7[u]-.5)/qN[i].size()-(z7[v]-.5)/qN[j].size();
double l=double(Qb[v]-Qb[u])/n,d=double(z9[v]-z9[u])/n;
auto pred=[&](int x){return log(1.+(rev?succs[x]:qV[x]).count());};
auto suc=[&](int x){return log(1.+(rev?qV[x]:succs[x]).count());};
double f[]={pa-.5,pz-.5,logit(pa),logit(pz),h,h*abs(h),l,d,pred(v)-pred(u),suc(u)-suc(v),min(tax(v,u),1.)-min(tax(u,v),1.),n*(link[u][v]-link[v][u]),n*(P[u][v]-P[v][u]),(rev?-1:1)*n*zl*zL(zq[u],zq[v]),(pa-.5)*abs(h),(pz-.5)*abs(h)};
recordOrder(u,v,f);
pz+=z;
}
}
}
int former[qt];
for(int i=0;i<m;i++){
int q0=n;
for(int v:qN[i]){former[v]=q0;q0=v;}
}
auto odds=[&](int p,int q){return p==n||q==n?1.:double(cmpOrder[p][q]);};
auto pressure=[&](int p,int qP,int q){
if(p==n)return 0.;return -.012/n*log(.034+max(0.,odds(qP,q)+odds(former[q],p)-1.));
};
for(int u=0;u<n;u++)for(int v=0;v<n;v++)if(id[u]!=id[v]){
P[u][v]+=pressure(nx[u],u,v)-pressure(u,former[u],v);
}
}
struct End{double val;int qP,q0;zg qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qP,u;};
vector<Record> hist;hist.reserve(2*qy*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.Qy[i]=qN[i][0];
vector<State> qT(1,first),zQ;
int size=1;while(size<2*m*qy)size*=2;
vector<int> qx(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qy);
uint64_t QN[qt],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QN[i]=zv;}
double Zd=zY*zl;
double bias[qt];
for(int u=0;u<n;u++)bias[u]=log(z7[u])*Q2/n;
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qT.size());s++){
const auto& p=qT[s];auto a=p.Qy;
int Qi=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z9[a[i]]<=k){
if(Qi!=-1||z9[a[i]]<k){Qi=-2;break;}
Qi=i;
}
if(Qi==-2)continue;
for(int i=Qi<0?0:Qi;i<(Qi<0?m:Qi+1);i++){
int u=a[i];if(u==n||Qb[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(z7[a[id[v]]]>=z7[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.q0][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.q0][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qP,u,q.qr+c};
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
t=qT[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qP,e->q0});e->qP=hist.size()-1;
}
}
qT.swap(zQ);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qP;k>=0;k=hist[k].qP)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qS(qc);
}
}
bool QH(){
qE ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qS(qX(ql,false,0));
qS(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qE qs=cover();
qE qd(n,-1),zm;
for(int u=0;u<n;++u){
if(qs[u]<0) zm.push_back(u);
else qd[qs[u]]=u;
}
if(zm.size()==1)return qa.qi<=qj;
if(zm.size()==3&&weave(zm,qd))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zm.size();
int qy=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zm,qd,z?qy:qy/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qE qN[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qd[u]) qN[s].push_back(u);
Qr(qN[0],qN[1],min(zH*.65,qz()+.25),22);
}
if(zn)return false;
qE z6(n);
for(int k=0;k<n;++k) z6[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zH*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z1[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z6[p]<z6[old]:z6[p]>z6[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z6[qc[i]]=i;
Sol v=eval(qc);
qS(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qS(qX(qc,back,0));
qS(qX(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zL(zq[x],zq[y])>0;});
qS(qX(ql,false,0));
qS(qX(ql,true,0));
return false;
}
bool Qp=false;
qE matching(double qm,double zY,double noise,double qb,const vector<qE>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qE& qd){
qE qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q4) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q4){
Link e=zo[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zu-e.qp/qm;
continue;
}
double w=rho*zo[u][v].zu-zo[u][v].qp/qm;
if(u<n&&v<n){
if(qV[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zY*max(0LL,-zL(zq[u],zq[v]))*zl;
}
qr(u,v)=w+noise*z8()/n;
}
vector<int> zT(m,-1),qd(m,-1),qP(m);
vector<double> zi(m),qC(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zt=1e70)->bool{
fill(qC.begin(),qC.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zE=-1;
double QJ=0;
while (u!=-1){
double zd=u==QG?0:QJ-qr(u,qd[u])+zi[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qr(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qC[j]){
qC[j]=d;
qP[j]=u;
}
if(v<0||qC[j]<qC[v]||(qC[j]==qC[v]&&zT[j]<0)) v=j;
}
if(v<0||qC[v]>1e60||qC[v]>zt+1e-12)return false;
QJ=qC[v];
done[v]=1;
zE=v;
u=zT[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qC[j]-QJ;
while (zE>=0){
u=qP[zE];
zT[zE]=u;
swap(qd[u],zE);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qb)return{};
if(!augment(row))return{};
}
if(zn&&zY==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zo[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qw)->void{
if(qz()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z4.qi*zl;
if(Q1<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qt> Qk;
for(int i=0;i<m;++i) if(!Qk[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qk[u];u=qd[u]){
Qk.set(u);
++size;
if(!locked[qd[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qS(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zT;
auto oldPotential=zi;
int QM=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zT[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zi[v]+Q1-qa.za();
if(augment(u,zt)) dfs(dfs,Qw+1);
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
if(complete&&!q4&&leafBound<=qa.za()+1e-11)
Qp=true;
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
auto qO=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qd[u],y=qd[v];
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zj>1){
if(qz()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z5[u]==z5[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qd[u],qd[v]);
--zj;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zI(double qb){
if(n<12)return;
vector<double> z6(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zo[u][v].qp/qm-rho*zo[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z8();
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
bitset<qt> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qS(matching(qm,0.,0.,min(qb,qz()+.014),QO));
}
}
struct Node{
zg zA,zW;
int begin,end;
};
struct Edge{
int u,to;
zg qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.za()+1e-11;
}
void zf(vector<Node>& q1,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QL=[&](const qE& zy,zg=INF){
if(qM) qS(qE(zy.rbegin(),zy.rend()));
else qS(zy);
};
int end=q1.size()-1;
q1[end].zW=0;
for(int i=end-1;i>=0;--i){
Node& qD=q1[i];
int qS=qD.begin;
for(int j=qD.begin;j<qD.end;++j){
Edge x=qe[j];
if(q1[x.to].zW==INF)continue;
x.qH+=q1[x.to].zW;
qD.zW=min(qD.zW,x.qH);
qe[qS++]=x;
}
qD.end=qS;
for(int j=qD.begin;j<qD.end;++j) qe[j].qH-=qD.zW;
}
if(q1[0].zW>=INF)return;
const zg Qm=qj-zh-q1[0].zW;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q1[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qm);
if(Qm<0)return;
vector<zg> QF(q1.size(),INF);
QF[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qD=q1[i];
int begin=qD.begin;
qD.begin=z3;
if(QF[i]<=Qm) for(int j=begin;j<qD.end;++j){
Edge x=qe[j];
zg qr=QF[i]+x.qH;
if(qr>Qm)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z3++]=x;
}
qD.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zD=[&](int u,int v){
if(qM) swap(u,v);
return zo[u][v].qp/qm-rho*zo[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qD=q1[i];
for(int j=qD.begin;j<qD.end;++j){
Edge& x=qe[j];
const auto& dest=q1[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zD(x.u,qe[p].u));
x.value=qk-lambda*zl*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qD=q1[i];
int Qo=qD.begin;
double qk=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zD(prevJob,qe[p].u);
if(d>qk){qk=d;Qo=p;}
}
const auto& x=qe[Qo];
zO+=x.qH;
qp+=zD(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Qm;
qc.clear();
int q0=n;
for(int i=0;i!=end;){
const Node& qD=q1[i];
int Qo=-1;
double qk=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zD(q0,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Qo=p;
}
}
auto& x=qe[Qo];
qc.push_back(x.u);
left-=x.qH;
q0=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zl*(double(Qm)-qj-lambda*zO+(lambda-1)*Qm);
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
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qb||Qm==0||qm<=1)return;
const double q2=log(qm)-1.+Q/qm-(qj-Qm)*zl;
double zE=qa.za()-q2;
struct Label{ double zD; zg money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qD,int qP,zg cash,double qK)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qD==end){
if(qK>zE+1e-12){
QL(qc);
zE=qa.za()-q2;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=q1[qD].begin;p<q1[qD].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zD(qP,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zl<=zE+1e-12)continue;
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
zg rest=cash-x.qH;
double zF=qK+zD(qP,x.u)-x.qH*zl;
bool dominated=false;
int *link=&first[p],Qk=0;
while (*link>=0&&Qk++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zD>=zF){dominated=true;break;}
if(z.money<=rest&&z.zD<=zF) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zF,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zF);
qc.pop_back();
}
};
explore(explore,0,n,Qm,0.);
}
void QA(double qb){
using Set=bitset<qt>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qy=0;
for(int u=0;u<n;++u) qy+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qy);
}
if(peak>32&&n>20){
qE qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qt];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qT(1),zQ;
vector<Node> q1(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qx(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qE qL;
int z9=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++z9;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zQ.clear();
int QS=q1.size();
for(const auto& p:qT){
if((zd&255)==0&&(qz()>qb||qe.size()>680000||q1.size()>240000))return;
q1[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z9;++j) if(!p.z3[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(qV[u]&~p.z3).any())continue;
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
q1.push_back({q1[zd].zA+zq[u].zA,INF,0,0});
}
qe.push_back({u,QS+table[h],q1[zd].zA*zq[u].zY,0});
}
q1[zd].end=int(qe.size());
++zd;
}
if(zQ.empty())return;
qT.swap(zQ);
}
if(qz()<qb&&qT.size()==1) zf(q1,qe,qb,false,true);
}
struct zN{
int Q0,Q5,QK,end;
};
struct zK{
qE qG;
int zM[qt];
zB ze[qt];
Sol value;
double qw=0;
zg Qm;
explicit zK(qE zy):qG(move(zy)),value(eval(qG)),Qm(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zM[u]=k;
ze[k+1]=ze[k]+zq[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q7(zN m) const{
if(qh)return true;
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
double test(zN m,double qn,Sol& qZ,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zg Qh=0;
if(!zn){
zB left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qh=zL(left,middle+right)+zL(middle,right);
}
zg qi=value.qi+Qh;
if(qi>Qm)return qn;
int Qy=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zx=zo[Qy][u]+zo[y][tail]-zo[Qy][x]-zo[v][tail];
if(b==c) zx=zx+zo[v][x]-zo[y][u];
else{
int f=qG[b],l=qG[c-1];
zx=zx+zo[v][f]+zo[l][x]-zo[y][f]-zo[l][u];
}
double charge=Qh*zl+rho*zx.zu;
if(qi>qj||value.qi>qj)
charge+=qw*zl*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zd=Q+value.qe.qp;
double gainChange=0;
if(zx.qp){
if(zd>0&&zd+zx.qp>0){
double r=double(zx.qp)/zd;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zx.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
qZ={qi,value.qe+zx};
return deltaScore;
}
void apply(zN m,Sol qZ){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qZ;
if(value.beats(qa)||value.qi<z4.qi) qS(qG);
}
void zX(double qb,int sweeps){
Qm=max(qj,value.qi);
qw=value.qi>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qb)return;
double qn=1e-13;
Sol qZ;
zN qk{};
auto consider=[&](zN m){
Sol zF;
double d=test(m,qn,zF);
if(d>qn){
qn=d;
qk=m;
qZ=zF;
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
apply(qk,qZ);
Qm=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qt],inE[qt];
void QQ(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qz()<1.14;
if(pr&&!zn&&qj>=z4.qi&&qj-z4.qi<=qj/82)
QW=clamp(.047*qj/(qj-z4.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zL(zq[i],zq[j])>0;});
int loc[qt];
zB cum[qt];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zq[s[i]];}
static float ql[qt][qt];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zo[i][j].zu-zo[i][j].qp/qm;
if(!zn){
zB p=zq[i]+zq[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zL(zq[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zL(zq[s[a]],cum[l]-cum[a+1])+zL(cum[b]-cum[l],zq[s[b]]);
if(loc[i]>loc[j])d+=zL(zq[j],zq[i]);
z+=d*zl*.95*QW;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return qV[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qV[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qV[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qV[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zN propose(const zK& qc){
int i=zr(n),j=0;
unsigned kind=zr(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z6=min(zr(wanted.size()),zr(wanted.size()));
j=qc.zM[wanted[z6]];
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
int qB=min(n,kind<11?13:49);
j=i+zr(2*qB+1)-qB;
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
void QU(zK& r,double temp){
int i=zr(n);
int len=1;
if(zr(3)) len+=zr(min(n-i,zr(3)?4:14));
int e=i+len;
const qE& qG=r.qG;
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
return zo[a][b].qp*slope-zo[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zB load=r.ze[e]-r.ze[i];
double q9[qt];
zg spare=r.Qm-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qr=zL(r.ze[i]-r.ze[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zl:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qr=zL(load,r.ze[j+len]-r.ze[e]);
q9[j]=qr<=spare?insert(u,r.at(j+len))-qr*zl:-1e80;
qk=max(qk,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qk) sum+=exp((q9[j]-qk)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z8()*sum)-q9;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zC(qE a,qE b,bool qg,double qb){
if(a==b||qz()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qt],ib[qt];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qT(1,{0,0}),qd;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(12*n);
qe.reserve(20*n);
q1.push_back({0,INF,0,0});
int index[qt]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int q2=q1.size();
qd.clear();
for(auto Q6:qT){
int x=Q6.x,y=Q6.y;
q1[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zB q5=zq[u];
if(qg) swap(q5.zA,q5.zY);
if(index[i]<q2){
index[i]=int(q1.size());
q1.push_back({q1[at].zA+q5.zA,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q1[at].zA*q5.zY,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q1[at++].end=int(qe.size());
}
if(qd.empty())return;
qT.swap(qd);
}
zf(q1,qe,qb,qg);
}
void bridge(zK& r,double temp){
int k=zr(n),u=r.qG[k];
bool qg=zr(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zM[v];
if(qg) swap(k,j);
if(j==k+1)return;
zN qk{};
Sol pick;
double zH=temp*log(z8());
auto qO=[&](zN m){
Sol val;
double d=r.test(m,zH,val);
if(d>zH){zH=d;qk=m;pick=val;}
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
void Za(zK& qW,double qb,int qo){
double begin=qz();
if(qb<=begin)return;
bool qY=!zn&&z4.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zn&&qh) heat*=.48;
if(!zn&&qh&&!qo) heat=.094/n;
if(!qY&&!zn&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qW.qG;
qW.Qm=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zn?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qE qa=ans;
zC(qa,qW.qG,qo&1,min(qb,qz()+.006));
zC(checkpoint,qW.qG,!(qo&1),min(qb,qz()+.006));
checkpoint=qW.qG;
nextJoin+=.16;
}
qW.qw=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zK(ans);
if(t>.83) qW.Qm=qj;
if(!qY&&!zn){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qW,temp*.92);
}
for(int q5=0,zz=qY||zn?1024:448;q5<zz;++q5){
zN move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zt=temp*log(z8());
if(qW.test(move,zt,qZ)>zt) qW.apply(move,qZ);
}
}
}
qE Qq(qE ref,int qB,int qy,bool qM,double zY,
double bias,double qb,bool zS=false){
using zJ=uint64_t;
if(qz()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qt],rel[qt],z9[qt];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qM?n-1-Hi[u]:Lo[u]);
z9[u]=min(i+qB,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zo[v][u]:zo[u][v];
return n*(e.qp/qm-rho*e.zu);
};
double row[qt]={},col[qt]={};
for(int q5=0;q5<4&&bias>0;++q5){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qB-1);
int right=a==n?n:min(n,loc[a]+2*qB+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q5&1)?b:a,v=(q5&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(z9[u]<n-1)continue; }
else if(rel[u]+1>z9[v]||z9[u]+1<rel[v] ||
(qM?qV[v][u]:qV[u][v]))continue;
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
struct Ze{int u,zc;};
struct End{double qK;int u,zc;};
struct Group{zJ qA;End qk,qu;};
vector<Ze> history;
history.reserve(2*qy*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zJ(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qy*(4*qB+8)) size*=2;
vector<int> QZ(size,-1),qx(size,-1);
vector<zJ> keys(size);
qd.reserve(qy*(qB+2));
vector<Node> q1;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zU;
int Qe=0;
if(zS){
q1.reserve(n*qy+1);
q1.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qy*4));
list.reserve(qy*(qB+2));
zU.resize(qy*(qB+2)+1);
}
const double Zd=(qM?-1.:1.)*n*zY*zl;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zJ need[64]={},zk[64]={},released=0;
zJ full=(zJ(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zJ(1)<<p;
zk[max(0,z9[u]-k)]|=zJ(1)<<p;
for(int a:(qM?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zJ(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zk[d]|=zk[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zJ z0=full&~g.qA;
zJ qv=z0&released;
if(!(g.qA&1)) qv&=1;
for(int d=0;d<qB&&qv;++d){
zJ Qn=z0&zk[d];
if(__builtin_popcountll(Qn)>=d+1){qv&=Qn;break;}
}
if(!qv)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qu.u*(n+1)];
zB crossed;
while (qv){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zJ bit=zJ(1)<<p;
z0^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qA)){
double s=g.qk.qK+a[u],t=g.qu.qK+b[u];
double value=max(s,t)-Zd*zL(crossed,zq[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qu.zc};
zJ zb=(g.qA|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&qd[QZ[h]].qA!=zb) h=(h+1)&(size-1);
if(qx[h]!=k){
qx[h]=k;
keys[h]=zb;
QZ[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qK>e.qk.qK){e.qu=e.qk;e.qk=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zS) list.push_back({Qe+int(&g-qF.data()),u,QZ[h]});
}
}
crossed=crossed+zq[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qy){
nth_element(qd.begin(),qd.begin()+qy,qd.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zS){
zJ Qg=(zJ(1)<<qB)-1;
for(int i=qy;i<int(qd.size());++i) if(qd[i].qA==Qg){
swap(qd[i],qd[qy-1]);
break;
}
}
qd.resize(qy);
}
if(zS){
int q2=q1.size();
q1.resize(q2+qd.size(),{0,INF,0,0});
fill(zU.begin(),zU.end(),-1);
for(int i=0;i<int(qd.size());++i){
zJ key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qx[h]!=k)return{};
zU[QZ[h]]=q2+i;
}
int it=0;
for(int j=Qe;j<q2;++j){
Node& qD=q1[j];
qD.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zU[x.zb];
if(to<0)continue;
int u=x.u;
zB q5=zq[u];
if(qM) swap(q5.zA,q5.zY);
q1[to].zA=qD.zA+q5.zA;
qe.push_back({u,to,qD.zA*q5.zY,0});
}
qD.end=qe.size();
}
Qe=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qu.qK>-1e75) save(g.qu);
}
qF.swap(qd);
}
qE qc;
for(int i=qF[0].qk.zc;i>=0;i=history[i].zc) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qS(qc);
if(zS&&qz()<qb) zf(q1,qe,qb,qM);
return qc;
}
void bandSearch(qE zd,int w,double qb){
if(qz()>=qb||zd.empty())return;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(65536);
qe.reserve(230000);
q1.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qt],qI[qt];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qI[j-left]=qA;
}
int nextLayer=q1.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
q1[id].begin=qe.size();
zg zA=q1[id].zA;
unsigned q3=(qA&1)?qv&~qA:qv&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qI[j]&~qA)continue;
int u=zd[left+j],zb=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=q1.size();
q1.push_back({zA+zq[u].zA,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zA*zq[u].zY,0});
}
q1[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zf(q1,qe,qb);
}
void remix(const qE& qc,double qb,int Qu){
qE qN[2];
int run=1+zr(6),QR=0;
for(int u:qc){
if(!zr(run)) QR^=1;
qN[QR].push_back(u);
}
Qr(qN[0],qN[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q1=back?pre:z1;
for(int u:topo){
auto& qe=q1[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qS(qc);
if(qa.qi>qj) qS(qX(qc,back,0));
}
for(int it=0;qa.qi>qj&&qz()<qb;++it){
if(!q7.empty()){
zK work(q7);
work.zX(min(qb,qz()+.08),12);
if(qa.qi>qj) bandSearch(q7,4,qb);
if(qa.qi>qj&&qz()<qb)
Qq(q7,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q7,qb,0);
}
if(qa.qi<=qj)return;
qE qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z1[u]:pre[u];
if(!q3.empty()) qs[u]=q3[zr(q3.size())];
}
qE qc=contract(qs,back,unique);
qS(qc);
for(int dir=0;dir<2;++dir){
qE qZ=qX(qc,dir,0);
qS(qZ);
if(qa.qi<=qj)return;
if(!qZ.empty()&&qz()<qb){
zK repair(qZ);
repair.zX(min(qb,qz()+.04),8);
}
}
}
}
qE bundles(const qE& Qg,double jitter,bool inverse){
struct Block{
qE qc;
int rel,z9;
double center;
bitset<qt> in,qP,qd;
};
vector<Block> q8(n);
int zT[qt],Qs[qt];
for(int k=0;k<n;++k){
int u=Qg[k];
zT[u]=u;
Qs[u]=k;
auto& b=q8[u];
b.qc={u};
b.rel=Lo[u];b.z9=Hi[u];
b.qP=qV[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zo[u][v].qp/max(1.,Q+88000.*(n-1))-zo[u][v].zu*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qK=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zx=qK-.5*(row+col);
double zG=zx+.27*qK+jitter*(z8()-.5);
zG-=.12*abs(Qs[u]-Qs[v])/n;
if(zG>.034) bids.emplace_back(-zG,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zT[u],b=zT[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qP&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qP|y.qP)&~all;
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.z9,y.z9-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qc) zT[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.z9=hi;x.in=all;x.qP=pre;x.qd=z1;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.z9+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q8[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qX(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qt][qt];
static int qx=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qt]={},in[qt]={};
auto w=[&](int u,int v){
Link z=zo[u][v];return z.qp*denom-z.zu*rho;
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
int z2=0; for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
bool narrow=z2<n*100;
double qm=heat/n;
int Qk[qt]={},Zc=0;
qE qF=ans;
double qP=qa.za();
static float qr[qt][qt];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qt][qt];
vector<pair<int,int>> touched;
auto zz=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qF[k-1],v=qF[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zV=0,q6=6;
zK QD(ans);
double QB=0;
while(qz()<stop){
double rent=0;
if(QW>1){
qP=QD.value.za()-QB;
rent=(QW-1)*zl*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zK r=QD;
double zZ=QB,Qc=0;
qE branch;
double zR=-1e90;
double zw=qa.za();
++tries;++qx;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zr(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qm*(.3+z8())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zr(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zr(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zr(n+1-l);
if(zr(2))cut+=l;
}
for(int z=op==1?2+zr(14):0;z>0;--z){
int k=1+zr(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qm=qj+qj/800;
r.qw=3;
if(QW>1||(!narrow&&zr(8))){
struct Q9{
zK r;
int Qn;
double qw;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Q9> qT,QC;
qT.reserve(10);QC.reserve(10);
qT.push_back({QD,cut,QB});
double QV=.81+.14*z8();
int Ql=4+zr(4);
static int Qd[qt][qt];
for(int z=0;z<min(Qw,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qn=qP-.24/n;
for(int j=0;j<int(qT.size());j++){
auto& qD=qT[j];auto& p=qD.r;
int k=qD.Qn;
Qd[p.at(k-1)][p.at(k)]=qx;
double zd=p.value.za()-qD.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qd[u][v]==qx)return;
zg Qh=mode==0?0:zL(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qi+Qh>qj)return;
double q=zd+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qh*zl;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qh-QD.value.qi);
if(val+.3*zs<=qn)return;
val+=.3*zs*z8();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qK)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qh,p.value.qe+zo[l][y]+zo[m][t]+zo[h][x]-zo[l][x]-zo[m][y]-zo[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qD.qw+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zM==num)num=min(num+1,Ql);
while(zM&&top[zM-1].qK<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Ql)qn=top[num-1].qK;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qt> F,G;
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
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qT[p.who].r,p.qd,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qK=p.v.za()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qK>max(zR,qP-.16/n)){zR=qK;branch=row.qG;Qc=p.tax;}
}
if(qa.za()>zw+1e-12)break;
qT.swap(QC);
}
}else
for(int t=0;t<Qw&&qz()<stop;t++){
zN qk{};
Sol qZ;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zN QT{};
double bias=.019/n;
auto qO=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qx||ban[y][q]==qx)return;
double zx=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zx+=qr[z][x]-qr[y][u];
else zx+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zB X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zL(X,Y+Z)+zL(Y,Z);
zg qi=r.value.qi+dc;
if(qi>r.Qm)return;
double qp=zx-zl*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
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
double ql=qp+min(floorGap,weak)*credit+zs*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qu;qu=zc;zc=ql;QT=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qk[i]==Zc)return;
Qk[i]=Zc;zc=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qG[a-k]]<b-k)break;
qO({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qG[a+k]]>a)continue;
qO({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qG[b-k-1]]<b-1)continue;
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
if(zc>-1e8){
double merit=zc+min(bias,.23*(zc-qu+(close?0:zc-third)));
if(merit>high){
high=merit;qk=QT;qZ=ins;qd=send;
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
auto qw=[&](int k){return qq[r.at(k-1)][r.at(k)];};
zZ-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qk,qZ);
zZ+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.za()>zw+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-zZ>zR&&r.value.za()-zZ>qP-.175/n){
zR=r.value.za()-zZ;Qc=zZ;branch=r.qG;
}
if(r.value.za()<zw-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zC(ans,r.qG,zr(2),stop);
bool win=qa.za()>zw+1e-12;
if(win){zV=0;q6=max(6,q6-2);}
else if(++zV%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zR>qP?2:.28);
if(win||zV>=340){
if(zV>=340||touched.size()>30)reset();
zV=0;qF=ans;QD=zK(ans);QB=zz(ans);qP=qa.za()-QB;
}else if(zR+Qc>zw-.86/n&&zR>qP+drift*log(z8())){
qF=move(branch);qP=zR;QB=Qc;QD=zK(qF);
}
if(zV&&zV%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QB=zz(qF);qP=QD.value.za()-QB;
}
}
reset();
}
void search(){
if(QH()){Qp=true;return;}
const double hard=zH-.015;
double qf=min(hard,max(qz()+.75,zH*.35));
if(!qh) QA(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zn))qf=min(qf,qz()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qz()>=qf)return;
QQ();
if(qh){
qS(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qp&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qS(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qp)return;
zK Zb(ans);
Zb.zX(min(qf,qz()+.14),16);
if(zn&&qh) zI(min(qf,qz()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zR=!qh&&z2<75*n;
qE Qj=q7;
if(!qh&&z4.qi<qj-qj/200){
for(int q5=0;q5<4&&qz()<qf*.13;++q5){
qE qc=bundles(q5<2?q7:ans,.02+q5*.019,q5%2);
if(eval(qc).qi>qj)continue;
zK zv(qc);
qS(qc);
zv.zX(min(qf,qz()+.023),5);
zC(ans,zv.qG,q5%2,min(qf,qz()+.012));
}
}
double QX=qa.za();
int zV=0;
for(int qo=0;qz()<qf;++qo){
if(qa.za()>QX+1e-8){QX=qa.za();zV=0;}
else ++zV;
if(zV>=5&&qz()>.94&&(n<=68||z2<=9*n))break;
bool qY=!zn&&z4.qi>=qj-qj/200;
if(zR&&!qY&&qz()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Ql=min(qo%3==0?620:470,148000/n);
qE zv=Qq(ans,w,Ql,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zv).qi<=qj){
zK tune(zv);
tune.zX(min(qf,qz()+.03),5);
}
}
if(!qh&&qz()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qY?.25:.12)));
}
if(qY&&!qh&&qz()<qf){
int qB=qo%3==0?14:qo%3==1?21:10;
int qy=min(520,106000/n);
Qq(qo%3==0?q7:ans,qB,qy,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zn&&qh&&qo) zI(min(qf,qz()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qY||qh||qo>4)){
qE qu=(!qY&&!qh)?
bundles(q7,.1,zr(2)):qX(q7,zr(2),.6+z8()*2.);
Sol v=eval(qu);
if(v.qi<=qj){
qS(qu);
qc=move(qu);
} else if(qY) qc=q7;
}
if(qo&&qh&&qo%3==1){
qE qu=matching(max(1,Q+qa.qe.qp),zn?0.:5.,.02*z8(),min(qf,qz()+.12));
if(eval(qu).qi<=qj){
qS(qu);
qc=move(qu);
}
}
zK work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zR&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qz()+slice),qo);
if(!qh&&qz()<qf){
double qb=min(qf,qz()+.050);
zC(ans,work.qG,qo&1,qb);
zC(ans,Qj,!(qo&1),qb);
zC(ans,old,qo&1,qb);
Qj=work.qG;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zK polish(ans);
polish.zX(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qp&&!settled()&&qa.qi<=qj)Zf(zH-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
