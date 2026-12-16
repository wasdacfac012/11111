#include <bits/stdc++.h>
using namespace std;
namespace routing{
using q7 = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qx = 501;
constexpr q7 INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q2 = Clock::now();
double zv = 4.30;
double qv(){ return chrono::duration<double>(Clock::now()-Q2).count(); }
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
size_t q2=0,size=0;
int qe(){
if(q2==size){
size=fread(buffer,1,sizeof buffer,stdin);
q2=0;
if(!size)return -1;
}
return buffer[q2++];
}
q7 qW(bool QO=false){
int c=qe();
while (c>=0&&c<=' ') c=qe();
q7 value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qe();
}
if(!QO)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qe(); c>='0'&&c<='9'; c=qe(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zu;
struct Link{
int qp=0,zt=0;
Link operator+(Link b) const{ return{qp+b.qp,zt+b.zt}; }
Link operator-(Link b) const{ return{qp-b.qp,zt-b.zt}; }
};
struct zD{
q7 zh=0,zL=0;
zD operator+(zD b) const{ return{zh+b.zh,zL+b.zL}; }
zD operator-(zD b) const{ return{zh-b.zh,zL-b.zL}; }
};
q7 zS(zD a,zD b){ return b.zh*a.zL-a.zh*b.zL; }
int n,Q,Lo[qx],Hi[qx];
q7 qj,zl;
double zb;
zD zm[qx];
Link ze[qx][qx];
qC pre[qx],z2[qx],topo;
bitset<qx> q1[qx],succs[qx];
bool qh=true,zq=true;
struct Sol{
q7 qf=INF;
Link qd;
double q6() const{
return log(max(1e-100,double(Q+qd.qp))) - qf*zb - qd.zt*rho;
}
bool beats(const Sol& qu) const{
if(qf==INF)return false;
if(qf>qj||qu.qf>qj)return qf<qu.qf;
return q6()>qu.q6()+1e-13;
}
};
Sol qa,z4;
qC ans,q9;
bool readProblem(){
n=zu.qW();
if(n<1||n>=qx)return false;
q7 Q6=zu.qW();
qj=zu.qW();
zb=1./qj;
for(int i=0;i<n;++i){
Q+=zu.qW(true);
zm[i]={zu.qW(),zu.qW()};
zl+=Q6*zm[i].zL+zu.qW()*zm[i].zh;
if(zS(zm[i],zm[0])) zq=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) ze[i][j].qp=zu.qW(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) ze[i][j].zt=zu.qW(true);
int m=zu.qW();
qh=(m==0);
while (m--){
int u=zu.qW()-1,v=zu.qW()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qS(n);
for(int u=0;u<n;++u){
Lo[u]=zu.qW()-1;
Hi[u]=zu.qW()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qS[u]=pre[u].size();
if(!qS[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q1[u].count()));
for(int v:z2[u]){
q1[v]|=q1[u];
q1[v].set(u);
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
Sol eval(const qC& qc){
if(int(qc.size())!=n)return{};
Sol value{zl,{}};
q7 context=0;
bitset<qx> Qi;
int qV=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qf+=context*zm[u].zL;
context+=zm[u].zh;
value.qd=value.qd+ze[qV][u];
qV=u;
}
return value;
}
void qO(const qC& qc){
Sol v=eval(qc);
if(v.qf<z4.qf){
z4=v;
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
vector<int> qI(n),qy(n),q8(all+1);
vector<q7> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qy[i]|=1<<u;
}
for(int qt=1;qt<=all;++qt)
q8[qt]=q8[qt&(qt-1)]+zm[__builtin_ctz(qt)].zh;
tail[all]=0;
for(int qt=all-1;qt>=0;--qt){
for(int s=qy[__builtin_popcount(qt)]&~qt;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qt))
tail[qt]=min(tail[qt],tail[qt|(1<<u)]+q8[qt]*zm[u].zL);
}
}
qC zB;
int qt=0;
for(int k=0;k<n;++k){
for(int s=qy[k]&~qt;s;s&=s-1){
int u=__builtin_ctz(s),qe=qt|(1<<u);
if(!(qI[u]&~qt)&&tail[qt]==tail[qe]+q8[qt]*zm[u].zL){
zB.push_back(u);
qt=qe;
break;
}
}
}
qO(zB);
if(n>11)return false;
zB.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qU)->void{
if((++calls&4095)==0&&qv()>zv*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qO(zB);
return;
}
for(int s=qy[zB.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qe=z3|(1<<u);
q7 qf=cur.qf+q8[z3]*zm[u].zL;
if(qI[u]&~z3||qf+tail[qe]>qj)continue;
zB.push_back(u);
visit(visit,qe,{qf,cur.qd+ze[qU][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zl,{}},n);
return done;
}
qC qY(const qC& hint,bool qi,double focus){
vector<int> Qb(n),rel(n),QF(n),qS(n),z6(n);
for(int k=0;k<n;++k){
int u=hint[k];
z6[u]=qi?n-1-k:k;
rel[u]=qi?n-1-Hi[u]:Lo[u];
Qb[u]=qi?n-1-Lo[u]:Hi[u];
++QF[Qb[u]];
qS[u]=(qi?z2[u]:pre[u]).size();
}
for(int i=0,zC=0;i<n;++i){
zC+=QF[i];
QF[i]=i+1-zC;
}
qC result;
int qV=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qS[u]||rel[u]>i||Qb[u]>bound)continue;
Link zR=qi?ze[u][qV]:ze[qV][u];
double bid=-double(z6[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qp/qm-rho*zR.zt)+.04*z7());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qS[pick]=-1;
for(int v:(qi?pre[pick]:z2[pick])) --qS[v];
for(int j=i+1;j<Qb[pick];++j) --QF[j];
result.push_back(pick);
qV=pick;
}
if(qi) reverse(result.begin(),result.end());
return result;
}
qC cover(bool qi=false){
qC qs(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qi?pre[u]:z2[u])) if(Qa[v]!=qA){
Qa[v]=qA;
if(qs[v]<0||self(self,qs[v],qA)){
qs[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qs;
}
qC contract(qC qs,bool qi,bool& unique){
vector<zD> size(zm,zm+n);
vector<qC> za(n);
for(int i=0;i<n;++i) za[i]={i};
qC qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!za[v].empty()){
q7 zA=u<0?0:zS(size[u],size[v]);
if(u<0||(qi?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qX:za[qs[u]];
dest.insert(dest.end(),za[u].begin(),za[u].end());
za[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qi) reverse(qX.begin(),qX.end());
return qX;
}
void Qq(const qC& a,const qC& b,double zp,int Qv){
if(a.empty()||b.empty()||qv()>=zp)return;
const qC* qP[2]={&a,&b};
int QT[qx],where[qx],qI[qx]={};
int count[2]={int(a.size()),int(b.size())};
q7 zh[2][qx]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*qP[s])[j];
QT[u]=s;
where[u]=j;
zh[s][j+1]=zh[s][j]+zm[u].zh;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zC=(count[0]+1)*stride;
struct Step{ q7 qH; int u,to; };
struct Cell{
q7 low=INF;
Step move[2];
int qS=0;
};
vector<Cell> grid(zC);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zF=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*qP[s])[index],to=at+(s?1:stride);
if(zF<Lo[u]||zF>Hi[u]||qI[u]>zF-index||grid[to].low==INF)continue;
q7 qr=zm[u].zL*(zh[0][i]+zh[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qS++]={qr,u,to};
}
for(int k=0;k<state.qS;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
q7 Qw=qj-zl-grid[0].low;
qC qc;
for(int at=0;at!=zC-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qO(qc);
if(Qw<0)return;
vector<array<double,2>> value(zC);
double zK=1,low=1,high=0;
for(int it=0;it<Qv&&qv()<zp;++it){
double qm=max(1,Q+qa.qd.qp);
auto zR=[&](int u,int v){ return ze[u][v].qp/qm-ze[u][v].zt*rho; };
for(int at=zC-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qS;++k){
const Step& x=cell.move[k];
const auto& zf=grid[x.to];
double future=zf.qS ? -1e100:0.;
for(int h=0;h<zf.qS;++h)
future=max(future,zR(x.u,zf.move[h].u)+value[x.to][h]);
value[at][k]=future-zK*x.qH*zb;
}
}
int qV=n;
q7 qL=Qw;
qc.clear();
bool constrained=false;
for(int at=0;at!=zC-1;){
auto& cell=grid[at];
int k=0;
if(cell.qS==2){
k=value[at][1]+zR(qV,cell.move[1].u)>value[at][0]+zR(qV,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
qV=x.u;
qc.push_back(qV);
at=x.to;
}
qO(qc);
if(constrained) low=zK;
else if(zK>1) high=zK;
else if(Q+qa.qd.qp==qm)break;
else continue;
zK=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zs,const qC& qe){
int a[3][qx],l[3]={},id[qx],at[qx],need[qx][3]={};
q7 sum[3][qx]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zs[j];u>=0;u=qe[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zm[u].zh;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zL=1;
for(int pass=0;pass<9&&qv()<zv*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qv()>zv*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
q7 t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=ze[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zt*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zm[u].zh)*zm[u].zL*zb*zL;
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
Sol r=eval(q);qO(q);
if(r.qf>qj){zL*=10;continue;}
if(zL>1)return false;
if(qm==Q+r.qd.qp)return true;
qm=max(1,Q+r.qd.qp);
}
return false;
}
double qJ[2][qx],QZ=1;
bool pr;
template<class F>void QB(F c,double Qy,int Qv,double qV){
double Q1[2][qx]={};
for(int h=0;h<Qv&&qv()<qV;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qk[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q1[1-a][j];
if(q<=qk[9])continue;
int k=9;
while(k&&q>qk[k-1])qk[k]=qk[k-1],k--;
qk[k]=q;
}
double v=qk[9];
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qy;
Q1[a][i]+=(v-Q1[a][i])*.76;
}
}
memcpy(qJ,Q1,sizeof Q1);
}
void braid(qC zs,const qC& qe,int qB,double zL,double qb,bool rev,double Q4){
int m=zs.size();
if(m<2||m>96||qv()>=qb)return;
int nx[qx],id[qx],Qb[qx],Qo[qx],Qt[qx]={};
qC qP[96];
zD suf[qx];
for(int i=0;i<m;i++){
auto& l=qP[i];
for(int u=zs[i];u>=0;u=qe[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qV=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qV;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zD a=zm[u];if(rev)swap(a.zL,a.zh);
suf[u]=suf[qV]+a;Qt[u]=Qt[qV]+1;qV=u;
}
}
static q7 D[qx][qx],qH[qx][qx];
static double link[qx][qx];
double qm=max(1,Q+max(qa.qd.qp,60000*(n-1)));
q7 zi=zl;
for(int i=0;i<m;i++)for(int u:qP[i]){
zi+=(suf[u].zh-suf[nx[u]].zh)*suf[nx[u]].zL;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(qP[i].size())-1;a>=0;a--)for(int b=int(qP[j].size())-1;b>=0;b--){
int u=qP[i][a],v=qP[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q1[x])[y]||Qo[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zh-suf[nx[x]].zh)*suf[y].zL;
};
q7 x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zi+=D[qP[i][0]][qP[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?ze[v][u]:ze[u][v];
link[u][v]=e.qp/qm-e.zt*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q1[j][i]:q1[i][j])||Qo[i]+1>Qb[j]||Qo[j]>Qb[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qx][qx],Z[qx][qx],P[qx][qx];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zb*n*zL;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q1[p])[q]||Qo[p]+1>Qb[q]||Qo[q]>Qb[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(qP[i].size())-1;a>=0;a--)for(int b=int(qP[j].size())-1;b>=0;b--){
int u=qP[i][a],v=qP[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qU,qV;q7 qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qh[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qU,u;};
vector<Record> hist;hist.reserve(2*qB*n);
State first{};first.alt=nil;first.top={0,-1,n,zi};
for(int i=0;i<m;i++)first.Qh[i]=qP[i][0];
vector<State> qT(1,first),zT;
int size=1;while(size<2*m*qB)size*=2;
vector<int> qA(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qB);
uint64_t QP[qx],zy=67438199;
for(int i=0;i<n;i++){zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;QP[i]=zy;}
double Zf=zL*zb;
double bias[qx];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q4/n;
for(int k=0;k<n;k++){
if(qv()>qb)return;
buf.clear();
for(int s=0;s<int(qT.size());s++){
const auto& p=qT[s];auto a=p.Qh;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qb[a[i]]<=k){
if(Qf!=-1||Qb[a[i]]<k){Qf=-2;break;}
Qf=i;
}
if(Qf==-2)continue;
for(int i=Qf<0?0:Qf;i<(Qf<0?m:Qf+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
q7 c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.qV][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.qV][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zf+bias[u]-hold,q.qU,u,q.qr+c};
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
zT.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zT[j];
t=qT[b.src];t.key=b.key;t.Qh[b.i]=nx[t.Qh[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qU,e->qV});e->qU=hist.size()-1;
}
}
qT.swap(zT);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
qC qc;
for(int k=e.qU;k>=0;k=hist[k].qU)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qO(qc);
}
}
bool QJ(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qO(qY(ql,false,0));
qO(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qf<=qj;
if(smallProblem())return true;
qC qs=cover();
qC qe(n,-1),zs;
for(int u=0;u<n;++u){
if(qs[u]<0) zs.push_back(u);
else qe[qs[u]]=u;
}
if(zs.size()==1)return qa.qf<=qj;
if(zs.size()==3&&weave(zs,qe))return true;
int zH=0;
for(int u=0;u<n;u++)zH+=Hi[u]-Lo[u];
if(zs.size()>=4&&int(zs.size())<=min(96,max(24,n/6))&&zH>60*n){
int m=zs.size();
int qB=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qv()<1.6;z++){
braid(zs,qe,z?qB:qB/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zs.size()==2){
qC qP[2];
for(int s=0;s<2;++s)
for(int u=zs[s];u>=0;u=qe[u]) qP[s].push_back(u);
Qq(qP[0],qP[1],min(zv*.65,qv()+.25),22);
}
if(zq)return false;
qC z6(n);
for(int k=0;k<n;++k) z6[topo[k]]=k;
for(int mode=0;mode<14&&qv()<zv*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z2[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z6[p]<z6[old]:z6[p]>z6[old])) old=p;
}
}
bool unique=false;
qC qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z6[qc[i]]=i;
Sol v=eval(qc);
qO(qc);
if(v.qf==qj&&unique)return true;
if(v.qf>qj){
qO(qY(qc,back,0));
qO(qY(qc,!back,0));
}
if(qa.qf<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zS(zm[x],zm[y])>0;});
qO(qY(ql,false,0));
qO(qY(ql,true,0));
return false;
}
bool Qn=false;
qC matching(double qm,double zL,double noise,double qb,const vector<qC>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qC& qe){
qC qc;
qc.reserve(n);
for(int u=qe[m-1];u!=m-1;u=qe[u]){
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
Link e=ze[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zt-e.qp/qm;
continue;
}
double w=rho*ze[u][v].zt-ze[u][v].qp/qm;
if(u<n&&v<n){
if(q1[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zL*max(0LL,-zS(zm[u],zm[v]))*zb;
}
qr(u,v)=w+noise*z7()/n;
}
vector<int> zW(m,-1),qe(m,-1),qU(m);
vector<double> zn(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zx=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zI=-1;
double QL=0;
while (u!=-1){
double zi=u==QH?0:QL-qr(u,qe[u])+zn[qe[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zi+qr(u,j)-zn[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qU[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zW[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zx+1e-12)return false;
QL=qE[v];
done[v]=1;
zI=v;
u=zW[v];
}
for(int j=0;j<m;++j) if(done[j]) zn[j]+=qE[j]-QL;
while (zI>=0){
u=qU[zI];
zW[zI]=u;
swap(qe[u],zI);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qv()>=qb)return{};
if(!augment(row))return{};
}
if(zq&&zL==0&&noise==0&&qm==Q+qa.qd.qp){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=ze[qc[i-1]][qc[i]];
internal+=rho*e.zt-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qx)->void{
if(qv()>=qb||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qe[i]);
double Q3=log(qm)-1.+Q/qm-sum-z4.qf*zb;
if(Q3<=qa.q6()+1e-12)return;
vector<int> cycle;
bitset<qx> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qz;
for(int u=i;!Qi[u];u=qe[u]){
Qi.set(u);
++size;
if(!locked[qe[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qO(expand(qe));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qe,oldOwner=zW;
auto oldPotential=zn;
int QO=0;
for(int u:cycle){
if(qv()>=qb||explored>40000){complete=false;break;}
int v=qe[u];
qe[u]=zW[v]=-1;
forbidden[u*m+v]=1;
double zx=qr(u,v)-zn[v]+Q3-qa.q6();
if(augment(u,zx)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qe=oldNext;
zW=oldOwner;
zn=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qe[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q4&&leafBound<=qa.q6()+1e-11)
Qn=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z5(m,-1);
int zo=0;
for(int i=0;i<m;++i) if(z5[i]<0){
for(int j=i;z5[j]<0;j=qe[j]) z5[j]=zo;
++zo;
}
priority_queue<Join> Q5;
auto qR=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qe[u],y=qe[v];
Q5.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zo>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qR(u,v);
while (zo>1){
if(qv()>=qb||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z5[u]==z5[v]||qe[u]!=x||qe[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qe[u],qe[v]);
--zo;
for(int i=0;i<m;++i){ qR(u,i);qR(v,i); }
}
return expand(qe);
}
void zM(double qb){
if(n<12)return;
vector<double> z6(n);
qC cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qv()<qb;++iter){
double qm=max(1,Q+qa.qd.qp);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(ze[u][v].qp/qm-rho*ze[u][v].zt);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z7();
switch (iter%4){
case 0: z+=3.*zR(u,v);break;
case 1: z-=2.*max({zR(u,pivot),zR(pivot,u),zR(v,pivot),zR(pivot,v)});break;
case 2: z+=zR(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z6[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z6[a]<z6[b];});
bitset<qx> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qC> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qO(matching(qm,0.,0.,min(qb,qv()+.014),QQ));
}
}
struct Node{
q7 zh,zd;
int begin,end;
};
struct Edge{
int u,to;
q7 qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qf<=qj&&upperLog<=qa.q6()+1e-11;
}
void zk(vector<Node>& q0,vector<Edge>& qd,double qb,bool qM=false,bool full=false){
auto QN=[&](const qC& zB,q7=INF){
if(qM) qO(qC(zB.rbegin(),zB.rend()));
else qO(zB);
};
int end=q0.size()-1;
q0[end].zd=0;
for(int i=end-1;i>=0;--i){
Node& qF=q0[i];
int qO=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qd[j];
if(q0[x.to].zd==INF)continue;
x.qH+=q0[x.to].zd;
qF.zd=min(qF.zd,x.qH);
qd[qO++]=x;
}
qF.end=qO;
for(int j=qF.begin;j<qF.end;++j) qd[j].qH-=qF.zd;
}
if(q0[0].zd>=INF)return;
const q7 Qk=qj-zl-q0[0].zd;
qC qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qd[e].qH) ++e;
qc.push_back(qd[e].u);
i=qd[e].to;
}
QN(qc,qj-Qk);
if(Qk<0)return;
vector<q7> QG(q0.size(),INF);
QG[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qF=q0[i];
int begin=qF.begin;
qF.begin=z3;
if(QG[i]<=Qk) for(int j=begin;j<qF.end;++j){
Edge x=qd[j];
q7 qr=QG[i]+x.qH;
if(qr>Qk)continue;
QG[x.to]=min(QG[x.to],qr);
qd[z3++]=x;
}
qF.end=z3;
}
qd.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
q7 lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qd.qp);
auto zG=[&](int u,int v){
if(qM) swap(u,v);
return ze[u][v].qp/qm-rho*ze[u][v].zt;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qv()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qv()>=qb)return;
const auto& qF=q0[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qd[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qd[p].value+zG(x.u,qd[p].u));
x.value=qk-lambda*zb*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
q7 zQ=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qF=q0[i];
int Qm=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qd[p].value+zG(prevJob,qd[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qd[Qm];
zQ+=x.qH;
qp+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
q7 left=Qk;
qc.clear();
int qV=n;
for(int i=0;i!=end;){
const Node& qF=q0[i];
int Qm=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qd[p].value+zG(qV,qd[p].u);
if(d>qk&&qd[p].qH<=left){
qk=d;
Qm=p;
}
}
auto& x=qd[Qm];
qc.push_back(x.u);
left-=x.qH;
qV=x.u;
i=x.to;
}
QN(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zb*(double(Qk)-qj-lambda*zQ+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qk&&(lambda==1||zQ==Qk) &&
qm!=max(1,Q+qa.qd.qp)&&pass<4){
qm=max(1,Q+qa.qd.qp);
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
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qv()>=qb||Qk==0||qm<=1)return;
const double q2=log(qm)-1.+Q/qm-(qj-Qk)*zb;
double zI=qa.q6()-q2;
struct Label{ double zG; q7 money; int qe; };
vector<int> first(qd.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qU,q7 cash,double qK)->void{
if((++calls&2047)==0&&(qv()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qK>zI+1e-12){
QN(qc);
zI=qa.q6()-q2;
}
return;
}
pair<double,int> z8[64];
int count=0;
for(int p=q0[qF].begin;p<q0[qF].end;++p){
const Edge& x=qd[p];
if(x.qH>cash)continue;
double value=zG(qU,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zb<=zI+1e-12)continue;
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
const Edge& x=qd[p];
q7 rest=cash-x.qH;
double zJ=qK+zG(qU,x.u)-x.qH*zb;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zG>=zJ){dominated=true;break;}
if(z.money<=rest&&z.zG<=zJ) *link=z.qe;
else link=&z.qe;
}
if(dominated)continue;
labels.push_back({zJ,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zJ);
qc.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QC(double qb){
using Set=bitset<qx>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qB=0;
for(int u=0;u<n;++u) qB+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qB);
}
if(peak>32&&n>20){
qC qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qx];
uint64_t zy=913187;
for(int u=0;u<n;++u){
zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;
hashes[u]=zy;
}
vector<Prefix> qT(1),zT;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qd;
vector<int> table(65536,-1),qA(65536,-1);
int zi=0;
for(int k=0;k<n;++k){
qC qL;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QU=q0.size();
for(const auto& p:qT){
if((zi&255)==0&&(qv()>qb||qd.size()>680000||q0.size()>240000))return;
q0[zi].begin=int(qd.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.z3[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(q1[u]&~p.z3).any())continue;
if(++branches>30)return;
Set add=p.z3;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&zT[table[h]].z3!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zT.size()>=25000)return;
qA[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
q0.push_back({q0[zi].zh+zm[u].zh,INF,0,0});
}
qd.push_back({u,QU+table[h],q0[zi].zh*zm[u].zL,0});
}
q0[zi].end=int(qd.size());
++zi;
}
if(zT.empty())return;
qT.swap(zT);
}
if(qv()<qb&&qT.size()==1) zk(q0,qd,qb,false,true);
}
struct zP{
int Q2,Q7,QM,end;
};
struct zO{
qC qw;
int zF[qx];
zD zj[qx];
Sol value;
double qz=0;
q7 Qk;
explicit zO(qC zB):qw(move(zB)),value(eval(qw)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qw[k];
zF[u]=k;
zj[k+1]=zj[k]+zm[u];
}
}
int at(int i) const{ return i>=0&&i<n?qw[i]:n; }
bool Q9(zP m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qw[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zF[v]>=b&&zF[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qw[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zF[v]>=b&&zF[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qw[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qw[k]])return false;
}
return true;
}
double test(zP m,double qn,Sol& qN,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qw[a]]||a<Lo[qw[c]]))return qn;
q7 Qe=0;
if(!zq){
zD left=zj[b]-zj[a],middle=zj[c]-zj[b],right=zj[d]-zj[c];
Qe=zS(left,middle+right)+zS(middle,right);
}
q7 qf=value.qf+Qe;
if(qf>Qk)return qn;
int Qh=at(a-1),tail=at(d),x=qw[a],y=qw[b-1],u=qw[c],v=qw[d-1];
Link zA=ze[Qh][u]+ze[y][tail]-ze[Qh][x]-ze[v][tail];
if(b==c) zA=zA+ze[v][x]-ze[y][u];
else{
int f=qw[b],l=qw[c-1];
zA=zA+ze[v][f]+ze[l][x]-ze[y][f]-ze[l][u];
}
double charge=Qe*zb+rho*zA.zt;
if(qf>qj||value.qf>qj)
charge+=qz*zb*(max(0LL,qf-qj)-max(0LL,value.qf-qj));
int zi=Q+value.qd.qp;
double gainChange=0;
if(zA.qp){
if(zi>0&&zi+zA.qp>0){
double r=double(zA.qp)/zi;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zA.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QK&&!Q9(m)))return qn;
qN={qf,value.qd+zA};
return deltaScore;
}
void apply(zP m,Sol qN){
auto [a,b,c,d]=m;
auto begin=qw.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qN;
if(value.beats(qa)||value.qf<z4.qf) qO(qw);
}
void zZ(double qb,int sweeps){
Qk=max(qj,value.qf);
qz=value.qf>qj?1e9:0;
qC anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qv()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qv()>=qb)return;
double qn=1e-13;
Sol qN;
zP qk{};
auto consider=[&](zP m){
Sol zJ;
double d=test(m,qn,zJ);
if(d>qn){
qn=d;
qk=m;
qN=zJ;
}
};
int lo=Lo[qw[i]],hi=Hi[qw[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qw[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qw[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qw[j]]<=i) consider({i,end,j,j+len});
}
if(qk.end){
apply(qk,qN);
Qk=max(qj,value.qf);
}
}
}
}
};
vector<int> outE[qx],inE[qx];
void QS(){
int zH=0;for(int i=0;i<n;i++)zH+=Hi[i]-Lo[i];
pr=zH>=70*n&&n>50&&qv()<1.14;
if(pr&&!zq&&qj>=z4.qf&&qj-z4.qf<=qj/82)
QZ=clamp(.047*qj/(qj-z4.qf+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qf<=qj)qm=max(qm*.8,double(Q+qa.qd.qp));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zS(zm[i],zm[j])>0;});
int loc[qx];
zD cum[qx];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zm[s[i]];}
static float ql[qx][qx];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*ze[i][j].zt-ze[i][j].qp/qm;
if(!zq){
zD p=zm[i]+zm[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zS(zm[s[k]],p)>0) l=k+1;
else h=k;
}
q7 d=zS(zm[s[a]],cum[l]-cum[a+1])+zS(cum[b]-cum[l],zm[s[b]]);
if(loc[i]>loc[j])d+=zS(zm[j],zm[i]);
z+=d*zb*.95*QZ;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q1[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q1[j]).any()?0.:-double(ql[i][j]);},zq?.34:.64,15,qv()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q1[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q1[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zP propose(const zO& qc){
int i=zr(n),j=0;
unsigned kind=zr(16);
if(kind<8){
int u=qc.qw[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z6=min(zr(wanted.size()),zr(wanted.size()));
j=qc.zF[wanted[z6]];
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
int qD=min(n,kind<11?13:49);
j=i+zr(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int zH=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zr(min(zH/2,8));
int right=zr(2)?left:1+zr(min(zH-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zr(min(zH-1,12));
int k=zr(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QW(zO& r,double temp){
int i=zr(n);
int len=1;
if(zr(3)) len+=zr(min(n-i,zr(3)?4:14));
int e=i+len;
const qC& qw=r.qw;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qw[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zF[p]<i) lo=max(lo,r.zF[p]+1);
for(int s:z2[u]) if(r.zF[s]>=e) hi=min(hi,r.zF[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qw[i],y=qw[e-1];
const double slope=1./max(1,Q+r.value.qd.qp);
auto zR=[&](int a,int b){
return ze[a][b].qp*slope-ze[a][b].zt*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zD load=r.zj[e]-r.zj[i];
double zc[qx];
q7 spare=r.Qk-r.value.qf;
zc[i]=insert(r.at(i-1),r.at(e));
double qk=zc[i];
for(int j=i-1;j>=lo;--j){
int u=qw[j];
if(Hi[u]<j+len){lo=j+1;break;}
q7 qr=zS(r.zj[i]-r.zj[j],load);
zc[j]=qr<=spare?insert(r.at(j-1),u)-qr*zb:-1e80;
qk=max(qk,zc[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qw[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
q7 qr=zS(load,r.zj[j+len]-r.zj[e]);
zc[j]=qr<=spare?insert(u,r.at(j+len))-qr*zb:-1e80;
qk=max(qk,zc[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zc[j]+9*temp>qk) sum+=exp((zc[j]-qk)/temp);
zc[j]=sum;
}
int j=lower_bound(zc+lo,zc+hi+1,z7()*sum)-zc;
if(j==i||j>hi)return;
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol qN;
if(r.test(m,-1e50,qN,true)>-1e50) r.apply(m,qN);
}
void zE(qC a,qC b,bool qi,double qb){
if(a==b||qv()>=qb)return;
if(qi){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qx],ib[qx];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qT(1,{0,0}),qe;
vector<Node> q0;
vector<Edge> qd;
q0.reserve(12*n);
qd.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qx]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qv()>=qb)return;
int q2=q0.size();
qe.clear();
for(auto Q8:qT){
int x=Q8.x,y=Q8.y;
q0[at].begin=int(qd.size());
auto extend=[&](int u){
int zF=qi?n-1-k:k;
if(zF<Lo[u]||zF>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zD q5=zm[u];
if(qi) swap(q5.zh,q5.zL);
if(index[i]<q2){
index[i]=int(q0.size());
q0.push_back({q0[at].zh+q5.zh,INF,0,0});
qe.push_back({i,j});
}
qd.push_back({u,index[i],q0[at].zh*q5.zL,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qd.size());
}
if(qe.empty())return;
qT.swap(qe);
}
zk(q0,qd,qb,qi);
}
void bridge(zO& r,double temp){
int k=zr(n),u=r.qw[k];
bool qi=zr(2);
const auto& adj=qi?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zF[v];
if(qi) swap(k,j);
if(j==k+1)return;
zP qk{};
Sol pick;
double zv=temp*log(z7());
auto qR=[&](zP m){
Sol val;
double d=r.test(m,zv,val);
if(d>zv){zv=d;qk=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qw[i]]-i);
if(Lo[r.qw[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qw[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qw[i]])continue;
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
void Zc(zO& qX,double qb,int qo){
double begin=qv();
if(qb<=begin)return;
bool qZ=!zq&&z4.qf>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zq&&qh) heat*=.48;
if(!zq&&qh&&!qo) heat=.094/n;
if(!qZ&&!zq&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qX.qw;
qX.Qk=qZ&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qv()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qZ||zq?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qZ){
qC qa=ans;
zE(qa,qX.qw,qo&1,min(qb,qv()+.006));
zE(checkpoint,qX.qw,!(qo&1),min(qb,qv()+.006));
checkpoint=qX.qw;
nextJoin+=.16;
}
qX.qz=5+200*t*t*t;
if(t>.83&&qX.value.qf>qj) qX=zO(ans);
if(t>.83) qX.Qk=qj;
if(!qZ&&!zq){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QW(qX,temp*.92);
}
for(int q5=0,zC=qZ||zq?1024:448;q5<zC;++q5){
zP move=propose(qX);
if(!move.end)continue;
Sol qN;
double zx=temp*log(z7());
if(qX.test(move,zx,qN)>zx) qX.apply(move,qN);
}
}
}
qC Qp(qC ref,int qD,int qB,bool qM,double zL,
double bias,double qb,bool zV=false){
using zN=uint64_t;
if(qv()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qx],rel[qx],Qb[qx];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qM?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qD,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qd.qp);
auto worth=[&](int u,int v){
const Link& e=qM?ze[v][u]:ze[u][v];
return n*(e.qp/qm-rho*e.zt);
};
double row[qx]={},col[qx]={};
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
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
(qM?q1[v][u]:q1[u][v]))continue;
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
struct Zg{int u,zg;};
struct End{double qK;int u,zg;};
struct Group{zN qt;End qk,qu;};
vector<Zg> history;
history.reserve(2*qB*n);
vector<Group> qG,qe;
const End empty{-1e80,n,-1};
qG.push_back({(zN(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qB*(4*qD+8)) size*=2;
vector<int> QA(size,-1),qA(size,-1);
vector<zN> keys(size);
qe.reserve(qB*(qD+2));
vector<Node> q0;
vector<Edge> qd;
struct Proposal{int from,u,zf;};
vector<Proposal> list;
vector<int> zX;
int Qc=0;
if(zV){
q0.reserve(n*qB+1);
q0.push_back({0,INF,0,0});
qd.reserve(min(650000,n*qB*4));
list.reserve(qB*(qD+2));
zX.resize(qB*(qD+2)+1);
}
const double Zf=(qM?-1.:1.)*n*zL*zb;
for(int k=0;k<n;++k){
if((k&3)==0&&qv()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zN need[64]={},zp[64]={},released=0;
zN full=(zN(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zN(1)<<p;
zp[max(0,Qb[u]-k)]|=zN(1)<<p;
for(int a:(qM?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zN(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zp[d]|=zp[d-1];
qe.clear();
list.clear();
for(const Group& g:qG){
zN z1=full&~g.qt;
zN qy=z1&released;
if(!(g.qt&1)) qy&=1;
for(int d=0;d<qD&&qy;++d){
zN Ql=z1&zp[d];
if(__builtin_popcountll(Ql)>=d+1){qy&=Ql;break;}
}
if(!qy)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qu.u*(n+1)];
zD crossed;
while (qy){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zN bit=zN(1)<<p;
z1^=bit;
if(qy&bit){
qy^=bit;
if(!(need[p]&~g.qt)){
double s=g.qk.qK+a[u],t=g.qu.qK+b[u];
double value=max(s,t)-Zf*zS(crossed,zm[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zg:g.qu.zg};
zN zf=(g.qt|bit)>>1;
int h=int((zf*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qe[QA[h]].qt!=zf) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zf;
QA[h]=int(qe.size());
qe.push_back({zf,end,empty});
} else{
auto& e=qe[QA[h]];
if(end.qK>e.qk.qK){e.qu=e.qk;e.qk=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zV) list.push_back({Qc+int(&g-qG.data()),u,QA[h]});
}
}
crossed=crossed+zm[u];
}
}
if(qe.empty())return{};
if(int(qe.size())>qB){
nth_element(qe.begin(),qe.begin()+qB,qe.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zV){
zN Qd=(zN(1)<<qD)-1;
for(int i=qB;i<int(qe.size());++i) if(qe[i].qt==Qd){
swap(qe[i],qe[qB-1]);
break;
}
}
qe.resize(qB);
}
if(zV){
int q2=q0.size();
q0.resize(q2+qe.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qe.size());++i){
zN key=qe[i].qt;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zX[QA[h]]=q2+i;
}
int it=0;
for(int j=Qc;j<q2;++j){
Node& qF=q0[j];
qF.begin=qd.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.zf];
if(to<0)continue;
int u=x.u;
zD q5=zm[u];
if(qM) swap(q5.zh,q5.zL);
q0[to].zh=qF.zh+q5.zh;
qd.push_back({u,to,qF.zh*q5.zL,0});
}
qF.end=qd.size();
}
Qc=q2;
if(qd.size()>850000)return{};
}
for(auto& g:qe){
auto save=[&](End& e){
history.push_back({e.u,e.zg});
e.zg=int(history.size())-1;
};
save(g.qk);
if(g.qu.qK>-1e75) save(g.qu);
}
qG.swap(qe);
}
qC qc;
for(int i=qG[0].qk.zg;i>=0;i=history[i].zg) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qO(qc);
if(zV&&qv()<qb) zk(q0,qd,qb,qM);
return qc;
}
void bandSearch(qC zi,int w,double qb){
if(qv()>=qb||zi.empty())return;
vector<Node> q0;
vector<Edge> qd;
q0.reserve(65536);
qd.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qe;
vector<int> lookup(1<<(2*w),-1);
int where[qx],qI[qx];
for(int k=0;k<n;++k) where[zi[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qv()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zi[j];
int qt=0;
for(int p:pre[u]) if(where[p]>=left) qt|=1<<(where[p]-left);
qI[j-left]=qt;
}
int nextLayer=q0.size();
qe.clear();
unsigned qy=0;
for(int i=max(0,left);i<=right;++i){
int u=zi[i];
if(Lo[u]<=k&&k<=Hi[u]) qy|=1u<<(i-left);
}
for(int qt:masks){
int id=startLayer++;
q0[id].begin=qd.size();
q7 zh=q0[id].zh;
unsigned q3=(qt&1)?qy&~qt:qy&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qI[j]&~qt)continue;
int u=zi[left+j],zf=(qt|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zf)>>w)>(w==7?2:1))continue;
if(lookup[zf]<nextLayer){
lookup[zf]=q0.size();
q0.push_back({zh+zm[u].zh,INF,0,0});
qe.push_back(zf);
}
qd.push_back({u,lookup[zf],zh*zm[u].zL,0});
}
q0[id].end=qd.size();
}
masks.swap(qe);
if(qd.size()>800000||masks.empty())return;
}
zk(q0,qd,qb);
}
void remix(const qC& qc,double qb,int Qv){
qC qP[2];
int run=1+zr(6),QT=0;
for(int u:qc){
if(!zr(run)) QT^=1;
qP[QT].push_back(u);
}
Qq(qP[0],qP[1],qb,Qv);
}
void rescue(double qb){
for(int k=0;k<90&&qv()<qb&&qa.qf>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z2;
for(int u:topo){
auto& qd=q0[u];
for(int i=int(qd.size())-1;i>0;--i) swap(qd[i],qd[zr(i+1)]);
}
qC qc=contract(cover(back),back,unique);
qO(qc);
if(qa.qf>qj) qO(qY(qc,back,0));
}
for(int it=0;qa.qf>qj&&qv()<qb;++it){
if(!q9.empty()){
zO work(q9);
work.zZ(min(qb,qv()+.08),12);
if(qa.qf>qj) bandSearch(q9,4,qb);
if(qa.qf>qj&&qv()<qb)
Qp(q9,14+it%3*5,160,it%2,1e11,0.,min(qb,qv()+.25),true);
if(qa.qf<=qj)return;
for(int t=0;t<4&&qv()<qb;++t) remix(q9,qb,0);
}
if(qa.qf<=qj)return;
qC qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z2[u]:pre[u];
if(!q3.empty()) qs[u]=q3[zr(q3.size())];
}
qC qc=contract(qs,back,unique);
qO(qc);
for(int dir=0;dir<2;++dir){
qC qN=qY(qc,dir,0);
qO(qN);
if(qa.qf<=qj)return;
if(!qN.empty()&&qv()<qb){
zO repair(qN);
repair.zZ(min(qb,qv()+.04),8);
}
}
}
}
qC bundles(const qC& Qd,double jitter,bool inverse){
struct Block{
qC qc;
int rel,Qb;
double center;
bitset<qx> in,qU,qe;
};
vector<Block> za(n);
int zW[qx],Qr[qx];
for(int k=0;k<n;++k){
int u=Qd[k];
zW[u]=u;
Qr[u]=k;
auto& b=za[u];
b.qc={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qU=q1[u]; b.qe=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(ze[u][v].qp/max(1.,Q+88000.*(n-1))-ze[u][v].zt*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qK=Qs(u,v);
double row=out[0]==v&&out.size()>1?Qs(u,out[1]):Qs(u,out[0]);
double col=in[0]==u&&in.size()>1?Qs(in[1],v):Qs(in[0],v);
double zA=qK-.5*(row+col);
double zK=zA+.27*qK+jitter*(z7()-.5);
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
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qU&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qU|y.qU)&~all;
auto z2=(x.qe|y.qe)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zW[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qU=pre;x.qe=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=za[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qb+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qC hint;
for(auto [t,a]:sorted){
auto& qc=za[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qY(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qv()>=stop)return;
double begin=qv();
int tries=0;
static int ban[qx][qx];
static int qA=0;
double denom=1./max(1,Q+qa.qd.qp);
double out[qx]={},in[qx]={};
auto w=[&](int u,int v){
Link z=ze[u][v];return z.qp*denom-z.zt*rho;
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
int zH=0; for(int i=0;i<n;i++)zH+=Hi[i]-Lo[i];
bool narrow=zH<n*100;
double qm=heat/n;
int Qi[qx]={},Ze=0;
qC qG=ans;
double qU=qa.q6();
static float qr[qx][qx];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qx][qx];
vector<pair<int,int>> touched;
auto zC=[&](const qC& a){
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
int zY=0,q8=6;
zO Qu(ans);
double QD=0;
while(qv()<stop){
double rent=0;
if(QZ>1){
qU=Qu.value.q6()-QD;
rent=(QZ-1)*zb*clamp(6.2*(stop-qv())/(stop-begin)-.54,0.,1.);
}
zO r=Qu;
double z0=QD,z9=0;
qC branch;
double zU=-1e90;
double zz=qa.q6();
++tries;++qA;
int op=0;
double ticket=z7()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zr(q8);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zw=qm*(.3+z7())*(1.25-.82*(qv()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zr(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zF[list[zr(min(7,int(list.size())))]];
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
r.qz=3;
if(QZ>1||(!narrow&&zr(8))){
struct Zb{
zO r;
int Ql;
double qz;
};
struct Pick{
zP m;Sol v;
int qe,who,u,vv;
double qK,tax;
};
vector<Zb> qT,QE;
qT.reserve(10);QE.reserve(10);
qT.push_back({Qu,cut,QD});
double QX=.81+.14*z7();
int Qj=4+zr(4);
static int Qa[qx][qx];
for(int z=0;z<min(Qx,17)&&qv()<stop;z++){
Pick top[10];int num=0;
double qn=qU-.24/n;
for(int j=0;j<int(qT.size());j++){
auto& qF=qT[j];auto& p=qF.r;
int k=qF.Ql;
Qa[p.at(k-1)][p.at(k)]=qA;
double zi=p.value.q6()-qF.qz;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qw[a]]||Lo[p.qw[b]]>a)return;
int l=p.at(a-1),x=p.qw[a],m=p.qw[b-1],y=p.qw[b],h=p.qw[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qA)return;
q7 Qe=mode==0?0:zS(p.zj[b]-p.zj[a],p.zj[d]-p.zj[b]);
if(mode&&p.value.qf+Qe>qj)return;
double q=zi+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qe*zb;
double val=q+QX*loss(u,v)-rent*(p.value.qf+Qe-Qu.value.qf);
if(val+.3*zw<=qn)return;
val+=.3*zw*z7();
if(val<=qn)return;
int zF=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zF=r;break;}
if(zF<num&&val<=top[zF].qK)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qf+Qe,p.value.qd+ze[l][y]+ze[m][t]+ze[h][x]-ze[l][x]-ze[m][y]-ze[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qz+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zF==num)num=min(num+1,Qj);
while(zF&&top[zF-1].qK<val){top[zF]=top[zF-1];zF--;}
top[zF]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qK;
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
if(k)for(int v:outE[p.qw[k-1]]){
add(p.zF[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qw[k]]){
add(1+p.zF[v],false);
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
for(int u:outE[p.qw[k-1]]){
int i=p.zF[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qw[k]]){
int i=p.zF[u]+1;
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
if(zq)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qT[p.who].r,p.qe,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qK=p.v.q6()-p.tax-rent*(p.v.qf-Qu.value.qf);
if(qK>max(zU,qU-.16/n)){zU=qK;branch=row.qw;z9=p.tax;}
}
if(qa.q6()>zz+1e-12)break;
qT.swap(QE);
}
}else
for(int t=0;t<Qx&&qv()<stop;t++){
zP qk{};
Sol qN;
double high=-1e9,zx=-(t?.62:.48)/n;
int qe=-1;
double zg=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zP QV{};
double bias=.019/n;
auto qR=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zA=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zA+=qr[z][x]-qr[y][u];
else zA+=qr[z][r.qw[b]]+qr[r.qw[c-1]][x]-qr[y][r.qw[b]]-qr[r.qw[c-1]][u];
zD X=r.zj[b]-r.zj[a],Y=r.zj[c]-r.zj[b],Z=r.zj[d]-r.zj[c];
q7 dc=zS(X,Y+Z)+zS(Y,Z);
q7 qf=r.value.qf+dc;
if(qf>r.Qk)return;
double qp=zA-zb*(dc+3*(max(0LL,qf-qj)-max(0LL,r.value.qf-qj)));
if(qp<=zx)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qA)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qw[b]]==qA||ban[r.qw[c-1]][x]==qA)return;
check(z,r.qw[b],a+d-c);check(r.qw[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zw*z7();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zg){
third=qu;qu=zg;zg=ql;QV=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Ze)return;
Qi[i]=Ze;zg=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qh=r.at(a-1),tail=r.at(b);
int x=r.qw[a],y=r.qw[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qw[b+k-1]]>a+k-1)break;
qR({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qh]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qw[a-k]]<b-k)break;
qR({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qw[a+k]]>a)continue;
qR({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qw[b-k-1]]<b-1)continue;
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
if(zg>-1e8){
double merit=zg+min(bias,.23*(zg-qu+(close?0:zg-third)));
if(merit>high){
high=merit;qk=QV;qN=ins;qe=send;
zx=max(zx,high-bias-floorGap*credit-zw);
}
}
};
++Ze;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qw[cut-1]]){scan(r.zF[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qw[cut]]){scan(r.zF[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q2,qk.Q7,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qk;
auto qz=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z0-=qz(a)+qz(b)+qz(d)+(b==c?0:qz(c));
r.apply(qk,qN);
z0+=qz(a)+qz(a+d-c)+qz(d)+(b==c?0:qz(a+d-b));
if(qa.q6()>zz+1e-12){break;}
if(t>=1&&r.value.qf<=qj&&r.value.q6()-z0>zU&&r.value.q6()-z0>qU-.175/n){
zU=r.value.q6()-z0;z9=z0;branch=r.qw;
}
if(r.value.q6()<zz-1./n)break;
cut=qe;
}
if(!qh&&tries%87==0)zE(ans,r.qw,zr(2),stop);
bool win=qa.q6()>zz+1e-12;
if(win){zY=0;q8=max(6,q8-2);}
else if(++zY%84==0)q8=min(19,q8+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zU>qU?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qG=ans;Qu=zO(ans);QD=zC(ans);qU=qa.q6()-QD;
}else if(zU+z9>zz-.86/n&&zU>qU+drift*log(z7())){
qG=move(branch);qU=zU;QD=z9;Qu=zO(qG);
}
if(zY&&zY%21==0){
for(int z=0;z<1+q8/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QD=zC(qG);qU=Qu.value.q6()-QD;
}
}
reset();
}
void sliceSolve(int l,int r,int m,int *bucket,double qb){
using Mask=uint64_t;
int w=r-l;
if(w>62||w<3)return;
qC qP[22];
int rad[22],stride[22],V=1;
qC ref=ans;
int qw[64];Mask preMask[64]={};
for(int i=0;i<w;i++){
qw[i]=ref[l+i];qP[bucket[i]].push_back(i);
for(int j=0;j<i;j++)if(q1[qw[i]][qw[j]])preMask[i]|=1ULL<<j;
}
for(int i=0;i<m;i++){
stride[i]=V;rad[i]=qP[i].size()+1;
if(V>150000/rad[i])return;
V*=rad[i];
}
int left=l?ref[l-1]:n,right=r<n?ref[r]:n;
Sol outside=qa;
q7 zh=0;
for(int i=0;i<w;i++){
int u=qw[i];
outside.qf-=zh*zm[u].zL;zh+=zm[u].zh;
outside.qd=outside.qd-ze[i?qw[i-1]:left][u];
}
outside.qd=outside.qd-ze[qw[w-1]][right];
struct Cell{Mask qt;q7 zh,low;unsigned open;};
vector<Cell>D(V);
for(int s=1;s<V;s++){
int i=0;while(s/stride[i]%rad[i]==0)i++;
int a=qP[i][s/stride[i]%rad[i]-1];
auto &p=D[s-stride[i]];
D[s]={p.qt|(1ULL<<a),p.zh+zm[qw[a]].zh,0,0};
}
const double denom=max(1,Q+qa.qd.qp),qm=1./denom;
const double constant=log(denom)-qa.qd.qp*qm;
auto QY=[&](Link x){return x.qp*qm-x.zt*rho;};
double QI[64][64];
for(int i=0;i<=w;i++)for(int j=0;j<=w;j++)QI[i][j]=QY(ze[i==w?left:qw[i]][j==w?right:qw[j]]);
vector<double> zd(size_t(V)*m,-1.e80);
for(int s=V-1;s>=0;s--){
if(!(s&511)&&qv()>=qb)return;
auto &v=D[s];int k=l+__builtin_popcountll(v.qt);
int back[22],Qh[22],zF[22],cnt=0;
double qk[22];
v.low=s==V-1?0:INF;
for(int i=0;i<m;i++){
int j=s/stride[i]%rad[i];
if(j)back[cnt]=qP[i][j-1],zF[cnt]=i,cnt++;
if(j+1==rad[i])continue;
int a=qP[i][j],u=qw[a];
if(k<Lo[u]||k>Hi[u]||(preMask[a]&~v.qt))continue;
int t=s+stride[i];
if(D[t].low==INF)continue;
q7 qf=v.zh*zm[u].zL;
v.low=min(v.low,D[t].low+qf);
v.open|=1u<<i;Qh[i]=a;
qk[i]=zd[t*m+i]-qf*zb;
}
for(int t=0;t<cnt;t++){
double q=s==V-1?QI[back[t]][w]:-1.e80;
for(unsigned b=v.open;b;b&=b-1){
int i=__builtin_ctz(b);
q=max(q,QI[back[t]][Qh[i]]+qk[i]);
}
zd[s*m+zF[t]]=q;
}
}
int ticks=0;
qC qN=ref;
auto dfs=[&](auto&&self,int s,int k,int qV,Sol a)->void{
if(++ticks>22000||(!(ticks&255)&&qv()>=qb)){ticks=23000;return;}
if(s==V-1){
a.qd=a.qd+ze[qV][right];
if(a.beats(qa))qO(qN);
return;
}
auto &v=D[s];
double lower=qa.q6()-constant-QY(a.qd)+a.qf*zb;
pair<double,int> list[22];int cnt=0;
for(unsigned b=v.open;b;b&=b-1){
int i=__builtin_ctz(b),t=s+stride[i];
int u=qw[qP[i][s/stride[i]%rad[i]]];
q7 d=v.zh*zm[u].zL;
if(a.qf+d+D[t].low>qj)continue;
double bound=QY(ze[qV][u])-d*zb+zd[t*m+i];
if(bound+1e-12>=lower)list[cnt++]={bound,i};
}
sort(list,list+cnt,greater<pair<double,int>>());
for(int j=0;j<cnt&&ticks<=22000;j++){
int i=list[j].second;
int u=qw[qP[i][s/stride[i]%rad[i]]];
qN[k]=u;
self(self,s+stride[i],k+1,u,Sol{a.qf+v.zh*zm[u].zL,a.qd+ze[qV][u]});
}
};
dfs(dfs,0,l,left,outside);
}
void blockSearch(){
int zH=0;for(int i=0;i<n;i++)zH+=Hi[i]-Lo[i];
qC Qu=cover();
int id[qx],m=0;
for(int u:topo)id[u]=Qu[u]<0?m++:id[Qu[u]];
bool use=n>60&&m>=5&&m<=25&&zH>=85*n&&!zq&&!qh;
Zh(zv-(use?.57:.016),.089);
if(!use)return;
for(int round=0;qv()<zv-.032;round++){
int w=min(n,32+zr(28)),l=zr(n-w+1);
int QA[qx]={},len[qx]={},bucket[64];
for(int j=l;j<l+w;j++)len[id[ans[j]]]++;
int d=0,K=1;
for(int t=0;t<4*m&&d<6;t++){
int a=zr(m);
if(!len[a]||QA[a]||K*(len[a]+1)>87000/(w+1))continue;
QA[a]=++d;K*=len[a]+1;
}
if(!d)continue;
for(int i=0;i<w;i++)bucket[i]=QA[id[ans[l+i]]];
sliceSolve(l,l+w,d+1,bucket,zv-.026);
}
}
void search(){
if(QJ()){Qn=true;return;}
const double hard=zv-.015;
double qg=min(hard,max(qv()+.75,zv*.35));
if(!qh) QC(min(hard*.2,qv()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qg=hard-.02;
if(range>=n*95&&(qh||zq))qg=min(qg,qv()+.61);
if(qa.qf>qj) rescue(hard);
if(qa.qf>qj||qv()>=qg)return;
QS();
if(qh){
qO(matching(max(1.,Q+91000.*(n-1)),0.,0.,qg*.28));
if(zq){
for(int t=0;t<3&&!Qn&&qv()<qg*.30;++t){
int denom=max(1,Q+qa.qd.qp);
qO(matching(denom,0.,0.,min(qg*.30,qv()+.29)));
if(Q+qa.qd.qp==denom)break;
}
}
}
if(Qn)return;
zO Zd(ans);
Zd.zZ(min(qg,qv()+.14),16);
if(zq&&qh) zM(min(qg,qv()+.65));
int zH=0;
for(int u=0;u<n;++u) zH+=Hi[u]-Lo[u];
bool zU=!qh&&zH<75*n;
qC Qg=q9;
if(!qh&&z4.qf<qj-qj/200){
for(int q5=0;q5<4&&qv()<qg*.13;++q5){
qC qc=bundles(q5<2?q9:ans,.02+q5*.019,q5%2);
if(eval(qc).qf>qj)continue;
zO zy(qc);
qO(qc);
zy.zZ(min(qg,qv()+.023),5);
zE(ans,zy.qw,q5%2,min(qg,qv()+.012));
}
}
double Q0=qa.q6();
int zY=0;
for(int qo=0;qv()<qg;++qo){
if(qa.q6()>Q0+1e-8){Q0=qa.q6();zY=0;}
else ++zY;
if(zY>=5&&qv()>.94&&(n<=68||zH<=9*n))break;
bool qZ=!zq&&z4.qf>=qj-qj/200;
if(zU&&!qZ&&qv()<qg){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qC zy=Qp(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qg,qv()+.50),true);
if(eval(zy).qf<=qj){
zO tune(zy);
tune.zZ(min(qg,qv()+.03),5);
}
}
if(!qh&&qv()<qg){
int w=qZ?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qg,qv()+(qZ?.25:.12)));
}
if(qZ&&!qh&&qv()<qg){
int qD=qo%3==0?14:qo%3==1?21:10;
int qB=min(520,106000/n);
Qp(qo%3==0?q9:ans,qD,qB,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qg,qv()+.49),true);
}
if(qo&&!qh){
double qb=min(qg,qv()+.035);
for(int k=0;k<3&&qv()<qb;++k) remix(ans,qb,qZ?10:2);
}
if(zq&&qh&&qo) zM(min(qg,qv()+.15));
qC old=ans;
qC qc=ans;
if(qo%4==2&&(qZ||qh||qo>4)){
qC qu=(!qZ&&!qh)?
bundles(q9,.1,zr(2)):qY(q9,zr(2),.6+z7()*2.);
Sol v=eval(qu);
if(v.qf<=qj){
qO(qu);
qc=move(qu);
} else if(qZ) qc=q9;
}
if(qo&&qh&&qo%3==1){
qC qu=matching(max(1,Q+qa.qd.qp),zq?0.:5.,.02*z7(),min(qg,qv()+.12));
if(eval(qu).qf<=qj){
qO(qu);
qc=move(qu);
}
}
zO work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zq&&!qZ) slice*=.62;
if(qZ) slice*=.83;
if(qZ&&!qh) slice*=.45;
if(zU&&!qZ) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qg-reserve,qv()+slice),qo);
if(!qh&&qv()<qg){
double qb=min(qg,qv()+.050);
zE(ans,work.qw,qo&1,qb);
zE(ans,Qg,!(qo&1),qb);
zE(ans,old,qo&1,qb);
Qg=work.qw;
}
if(qv()>=qg-reserve-.001&&reserve>0){
bandSearch(ans,4,qg);
break;
}
zO polish(ans);
polish.zZ(min(qg,qv()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qf<=qj)blockSearch();
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
