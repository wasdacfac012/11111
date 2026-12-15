#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zi = long long;
using qA = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qt = 501;
constexpr zi INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zn = 4.30;
double qx(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zs(int count){ return (uint64_t(rng())*count)>>32; }
double z7(){ return (rng()+0.5)/4294967296.; }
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
zi qX(bool QM=false){
int c=qc();
while (c>=0&&c<=' ') c=qc();
zi value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qc();
}
if(!QM)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qc(); c>='0'&&c<='9'; c=qc(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zr;
struct Link{
int qq=0,zv=0;
Link operator+(Link b) const{ return{qq+b.qq,zv+b.zv}; }
Link operator-(Link b) const{ return{qq-b.qq,zv-b.zv}; }
};
struct zD{
zi zC=0,zL=0;
zD operator+(zD b) const{ return{zC+b.zC,zL+b.zL}; }
zD operator-(zD b) const{ return{zC-b.zC,zL-b.zL}; }
};
zi zQ(zD a,zD b){ return b.zC*a.zL-a.zC*b.zL; }
int n,Q,Lo[qt],Hi[qt];
zi qj,zj;
double zp;
zD zx[qt];
Link zq[qt][qt];
qA pre[qt],z1[qt],topo;
bitset<qt> qU[qt],succs[qt];
bool qf=true,zm=true;
struct Sol{
zi qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qq))) - qi*zp - qe.zv*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qj||qu.qi>qj)return qi<qu.qi;
return za()>qu.za()+1e-13;
}
};
Sol qa,z4;
qA ans,q6;
bool readProblem(){
n=zr.qX();
if(n<1||n>=qt)return false;
zi Q4=zr.qX();
qj=zr.qX();
zp=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qX(true);
zx[i]={zr.qX(),zr.qX()};
zj+=Q4*zx[i].zL+zr.qX()*zx[i].zC;
if(zQ(zx[i],zx[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qq=zr.qX(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zv=zr.qX(true);
int m=zr.qX();
qf=(m==0);
while (m--){
int u=zr.qX()-1,v=zr.qX()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qX()-1;
Hi[u]=zr.qX()-1;
qf &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qU[u].count()));
for(int v:z1[u]){
qU[v]|=qU[u];
qU[v].set(u);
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
Sol eval(const qA& qd){
if(int(qd.size())!=n)return{};
Sol value{zj,{}};
zi context=0;
bitset<qt> Qh;
int q8=n;
for(int k=0;k<n;++k){
int u=qd[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zx[u].zL;
context+=zx[u].zC;
value.qe=value.qe+zq[q8][u];
q8=u;
}
return value;
}
void qR(const qA& qd){
Sol v=eval(qd);
if(v.qi<z4.qi){
z4=v;
q6=qd;
}
if(v.beats(qa)){
qa=v;
ans=qd;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qI(n),qv(n),q5(all+1);
vector<zi> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q5[qB]=q5[qB&(qB-1)]+zx[__builtin_ctz(qB)].zC;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qv[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q5[qB]*zx[u].zL);
}
}
qA zA;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qc=qB|(1<<u);
if(!(qI[u]&~qB)&&tail[qB]==tail[qc]+q5[qB]*zx[u].zL){
zA.push_back(u);
qB=qc;
break;
}
}
}
qR(zA);
if(n>11)return false;
zA.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qV)->void{
if((++calls&4095)==0&&qx()>zn*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qR(zA);
return;
}
for(int s=qv[zA.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qc=z3|(1<<u);
zi qi=cur.qi+q5[z3]*zx[u].zL;
if(qI[u]&~z3||qi+tail[qc]>qj)continue;
zA.push_back(u);
visit(visit,qc,{qi,cur.qe+zq[qV][u]},u);
zA.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zj,{}},n);
return done;
}
qA qZ(const qA& hint,bool qh,double focus){
vector<int> Qb(n),rel(n),QE(n),qP(n),z6(n);
for(int k=0;k<n;++k){
int u=hint[k];
z6[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qb[u]=qh?n-1-Lo[u]:Hi[u];
++QE[Qb[u]];
qP[u]=(qh?z1[u]:pre[u]).size();
}
for(int i=0,zB=0;i<n;++i){
zB+=QE[i];
QE[i]=i+1-zB;
}
qA result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double ql=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qb[u]>bound)continue;
Link zP=qh?zq[u][q8]:zq[q8][u];
double bid=-double(z6[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qq/qm-rho*zP.zv)+.04*z7());
if(bid>ql){ql=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qh?pre[pick]:z1[pick])) --qP[v];
for(int j=i+1;j<Qb[pick];++j) --QE[j];
result.push_back(pick);
q8=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qA cover(bool qh=false){
qA qs(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qh?pre[u]:z1[u])) if(Qa[v]!=qy){
Qa[v]=qy;
if(qs[v]<0||self(self,qs[v],qy)){
qs[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qs;
}
qA contract(qA qs,bool qh,bool& unique){
vector<zD> size(zx,zx+n);
vector<qA> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qA qY;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zi zz=u<0?0:zQ(size[u],size[v]);
if(u<0||(qh?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qY:q7[qs[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qh) reverse(qY.begin(),qY.end());
return qY;
}
void Qp(const qA& a,const qA& b,double zl,int Qt){
if(a.empty()||b.empty()||qx()>=zl)return;
const qA* zf[2]={&a,&b};
int QS[qt],where[qt],qI[qt]={};
int count[2]={int(a.size()),int(b.size())};
zi zC[2][qt]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zf[s])[j];
QS[u]=s;
where[u]=j;
zC[s][j+1]=zC[s][j]+zx[u].zC;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zB=(count[0]+1)*stride;
struct Step{ zi qH; int u,to; };
struct Cell{
zi low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zB);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zM=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zf[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qI[u]>zM-index||grid[to].low==INF)continue;
zi qp=zx[u].zL*(zC[0][i]+zC[1][j])+grid[to].low;
state.low=min(state.low,qp);
state.move[state.qP++]={qp,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zi Qu=qj-zj-grid[0].low;
qA qd;
for(int at=0;at!=zB-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qd.push_back(move.u);
at=move.to;
}
qR(qd);
if(Qu<0)return;
vector<array<double,2>> value(zB);
double zb=1,low=1,high=0;
for(int it=0;it<Qt&&qx()<zl;++it){
double qm=max(1,Q+qa.qe.qq);
auto zP=[&](int u,int v){ return zq[u][v].qq/qm-zq[u][v].zv*rho; };
for(int at=zB-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qP ? -1e100:0.;
for(int h=0;h<zc.qP;++h)
future=max(future,zP(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zb*x.qH*zp;
}
}
int q8=n;
zi qL=Qu;
qd.clear();
bool constrained=false;
for(int at=0;at!=zB-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zP(q8,cell.move[1].u)>value[at][0]+zP(q8,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
q8=x.u;
qd.push_back(q8);
at=x.to;
}
qR(qd);
if(constrained) low=zb;
else if(zb>1) high=zb;
else if(Q+qa.qe.qq==qm)break;
else continue;
zb=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qA zo,const qA& qc){
int a[3][qt],l[3]={},id[qt],at[qt],need[qt][3]={};
zi sum[3][qt]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qc[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zx[u].zC;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zL=1;
for(int pass=0;pass<9&&qx()<zn*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zn*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zi t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &ql=dp[z%M][i];ql=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qm-e.zv*rho;
if(d>ql){ql=d;from[z][i]=j;}
}
ql-=(t-zx[u].zC)*zx[u].zL*zp*zL;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qA q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qR(q);
if(r.qi>qj){zL*=10;continue;}
if(zL>1)return false;
if(qm==Q+r.qe.qq)return true;
qm=max(1,Q+r.qe.qq);
}
return false;
}
double qJ[2][qt],QR=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double q8){
double QY[2][qt]={};
for(int h=0;h<Qt&&qx()<q8;h++){
int a=h&1;
for(int i=0;i<n;i++){
double ql[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QY[1-a][j];
if(q<=ql[9])continue;
int k=9;
while(k&&q>ql[k-1])ql[k]=ql[k-1],k--;
ql[k]=q;
}
double v=ql[9];
for(int k=8;k>=0;k--)v+=(ql[k]-v)*Qw;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qJ,QY,sizeof QY);
}
void braid(qA zo,const qA& qc,int qz,double zL,double qb,bool rev,double Q2){
int m=zo.size();
if(m<2||m>96||qx()>=qb)return;
int nx[qt],id[qt],Qb[qt],Qn[qt],Qs[qt]={};
qA zf[96];
zD suf[qt];
for(int i=0;i<m;i++){
auto& l=zf[i];
for(int u=zo[i];u>=0;u=qc[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zD a=zx[u];if(rev)swap(a.zL,a.zC);
suf[u]=suf[q8]+a;Qs[u]=Qs[q8]+1;q8=u;
}
}
static zi D[qt][qt],qH[qt][qt];
static double link[qt][qt];
double qm=max(1,Q+max(qa.qe.qq,60000*(n-1)));
zi ze=zj;
for(int i=0;i<m;i++)for(int u:zf[i]){
ze+=(suf[u].zC-suf[nx[u]].zC)*suf[nx[u]].zL;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qU[x])[y]||Qn[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zC-suf[nx[x]].zC)*suf[y].zL;
};
zi x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
ze+=D[zf[i][0]][zf[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qq/qm-e.zv*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?qU[j][i]:qU[i][j])||Qn[i]+1>Qb[j]||Qn[j]>Qb[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qt][qt],Z[qt][qt],P[qt][qt];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zp*n*zL;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:qU[p])[q]||Qn[p]+1>Qb[q]||Qn[q]>Qb[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qV,q8;zi qp;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qV,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,ze};
for(int i=0;i<m;i++)first.Qy[i]=zf[i][0];
vector<State> qS(1,first),zR;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qz);
uint64_t QN[qt],zw=67438199;
for(int i=0;i<n;i++){zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;QN[i]=zw;}
double Zf=zL*zp;
double bias[qt];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qx()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qy;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qb[a[i]]<=k){
if(Qf!=-1||Qb[a[i]]<k){Qf=-2;break;}
Qf=i;
}
if(Qf==-2)continue;
for(int i=Qf<0?0:Qf;i<(Qf<0?m:Qf+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zi c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qp+c<=qj?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qp+c<=qj?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zf+bias[u]-hold,q.qV,u,q.qp+c};
uint64_t key=p.key^QN[u];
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
zR.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zR[j];
t=qS[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qV,e->q8});e->qV=hist.size()-1;
}
}
qS.swap(zR);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qA qd;
for(int k=e.qV;k>=0;k=hist[k].qV)qd.push_back(hist[k].u);
if(!rev)reverse(qd.begin(),qd.end());
qR(qd);
}
}
bool QH(){
qA qk=topo;
stable_sort(qk.begin(),qk.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qZ(qk,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qA qs=cover();
qA qc(n,-1),zo;
for(int u=0;u<n;++u){
if(qs[u]<0) zo.push_back(u);
else qc[qs[u]]=u;
}
if(zo.size()==1)return qa.qi<=qj;
if(zo.size()==3&&weave(zo,qc))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zo.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qx()<1.6;z++){
braid(zo,qc,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qA zf[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qc[u]) zf[s].push_back(u);
Qp(zf[0],zf[1],min(zn*.65,qx()+.25),22);
}
if(zm)return false;
qA z6(n);
for(int k=0;k<n;++k) z6[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zn*.25;++mode){
bool back=mode%2;
qA forest(n,-1);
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
qA qd=contract(forest,back,unique);
for(int i=0;i<n;++i) z6[qd[i]]=i;
Sol v=eval(qd);
qR(qd);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qZ(qd,back,0));
qR(qZ(qd,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(qk.begin(),qk.end(),[](int x,int y){return zQ(zx[x],zx[y])>0;});
qR(qZ(qk,false,0));
qR(qZ(qk,true,0));
return false;
}
bool Qm=false;
static double Lcost[qt][qt],dualGap[qt][qt],bestBound;
qA matching(double qm,double zL,double noise,double qb,const vector<qA>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qA& qc){
qA qd;
qd.reserve(n);
for(int u=qc[m-1];u!=m-1;u=qc[u]){
if(!q4) qd.push_back(u);
else qd.insert(qd.end(),pieces[u].begin(),pieces[u].end());
}
return qd;
};
vector<double> costs(m*m);
auto qp=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(zL<0){qp(u,v)=Lcost[u][v];continue;}
if(u==v){qp(u,v)=1e10;continue;}
if(q4){
Link e=zq[pieces[u].back()][pieces[v].front()];
qp(u,v)=rho*e.zv-e.qq/qm;
continue;
}
double w=rho*zq[u][v].zv-zq[u][v].qq/qm;
if(u<n&&v<n){
if(qU[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zL*max(0LL,-zQ(zx[u],zx[v]))*zp;
}
qp(u,v)=w+noise*z7()/n;
}
vector<int> zU(m,-1),qc(m,-1),qV(m);
vector<double> qT(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zu=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zG=-1;
double QJ=0;
while (u!=-1){
double ze=u==QG?0:QJ-qp(u,qc[u])+qT[qc[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=ze+qp(u,j)-qT[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qV[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zU[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zu+1e-12)return false;
QJ=qD[v];
done[v]=1;
zG=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) qT[j]+=qD[j]-QJ;
while (zG>=0){
u=qV[zG];
zU[zG]=u;
swap(qc[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qb)return{};
if(!augment(row))return{};
}
if(zL<0){
double dual=-noise;
for(int i=0;i<m;i++)dual+=qp(i,qc[i]);
if(dual>bestBound){
bestBound=dual;
for(int i=0;i<n;i++){
double q=qp(i,qc[i])-qT[qc[i]];
for(int j=0;j<n;j++)dualGap[i][j]=qp(i,j)-q-qT[j];
}
}
return qc;
}
if(zm&&zL==0&&noise==0&&qm==Q+qa.qe.qq){
double internal=0;
if(q4) for(auto& qd:pieces) for(int i=1;i<int(qd.size());++i){
Link e=zq[qd[i-1]][qd[i]];
internal+=rho*e.zv-e.qq/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qv)->void{
if(qx()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qp(i,qc[i]);
double Q1=log(qm)-1.+Q/qm-sum-z4.qi*zp;
if(Q1<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qt> Qh;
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
qR(expand(qc));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qc,oldOwner=zU;
auto oldPotential=qT;
int QM=0;
for(int u:cycle){
if(qx()>=qb||explored>40000){complete=false;break;}
int v=qc[u];
qc[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zu=qp(u,v)-qT[v]+Q1-qa.za();
if(augment(u,zu)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qc=oldNext;
zU=oldOwner;
qT=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qc[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q4&&leafBound<=qa.za()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z5(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(z5[i]<0){
for(int j=i;z5[j]<0;j=qc[j]) z5[j]=zk;
++zk;
}
priority_queue<Join> Q3;
auto qO=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qc[u],y=qc[v];
Q3.push({qp(u,y)+qp(v,x)-qp(u,x)-qp(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qx()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z5[u]==z5[v]||qc[u]!=x||qc[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qc[u],qc[v]);
--zk;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qc);
}
void zI(double qb){
if(n<12)return;
vector<double> z6(n);
qA cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qb;++iter){
double qm=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zs(min(n,120)));
int center=zs(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zq[u][v].qq/qm-rho*zq[u][v].zv);};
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
bitset<qt> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qA> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qR(matching(qm,0.,0.,min(qb,qx()+.014),QO));
}
}
struct Node{
zi zC,zX;
int begin,end;
};
struct Edge{
int u,to;
zi qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.za()+1e-11;
}
void zh(vector<Node>& q2,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QL=[&](const qA& zA,zi=INF){
if(qM) qR(qA(zA.rbegin(),zA.rend()));
else qR(zA);
};
int end=q2.size()-1;
q2[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qE=q2[i];
int qR=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(q2[x.to].zX==INF)continue;
x.qH+=q2[x.to].zX;
qE.zX=min(qE.zX,x.qH);
qe[qR++]=x;
}
qE.end=qR;
for(int j=qE.begin;j<qE.end;++j) qe[j].qH-=qE.zX;
}
if(q2[0].zX>=INF)return;
const zi Qj=qj-zj-q2[0].zX;
qA qd;
qd.reserve(n);
for(int i=0;i!=end;){
int e=q2[i].begin;
while (qe[e].qH) ++e;
qd.push_back(qe[e].u);
i=qe[e].to;
}
QL(qd,qj-Qj);
if(Qj<0)return;
vector<zi> QF(q2.size(),INF);
QF[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qE=q2[i];
int begin=qE.begin;
qE.begin=z3;
if(QF[i]<=Qj) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zi qp=QF[i]+x.qH;
if(qp>Qj)continue;
QF[x.to]=min(QF[x.to],qp);
qe[z3++]=x;
}
qE.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zi lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qq);
auto zF=[&](int u,int v){
if(qM) swap(u,v);
return zq[u][v].qq/qm-rho*zq[u][v].zv;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qx()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qx()>=qb)return;
const auto& qE=q2[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=q2[x.to];
double ql=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
ql=max(ql,qe[p].value+zF(x.u,qe[p].u));
x.value=ql-lambda*zp*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zi zO=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qE=q2[i];
int Ql=qE.begin;
double ql=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>ql){ql=d;Ql=p;}
}
const auto& x=qe[Ql];
zO+=x.qH;
qq+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zi left=Qj;
qd.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qE=q2[i];
int Ql=-1;
double ql=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zF(q8,qe[p].u);
if(d>ql&&qe[p].qH<=left){
ql=d;
Ql=p;
}
}
auto& x=qe[Ql];
qd.push_back(x.u);
left-=x.qH;
q8=x.u;
i=x.to;
}
QL(qd,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qq
+zp*(double(Qj)-qj-lambda*zO+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Qj&&(lambda==1||zO==Qj) &&
qm!=max(1,Q+qa.qe.qq)&&pass<4){
qm=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Qj){
lo=lambda; lowGain=qq; lowCost=zO;
} else{
hi=lambda; highGain=qq; highCost=zO;
if(lambda==1||zO==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qx()>=qb||Qj==0||qm<=1)return;
const double qN=log(qm)-1.+Q/qm-(qj-Qj)*zp;
double zG=qa.za()-qN;
struct Label{ double zF; zi money; int qc; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qd.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qV,zi cash,double qK)->void{
if((++calls&2047)==0&&(qx()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qK>zG+1e-12){
QL(qd);
zG=qa.za()-qN;
}
return;
}
pair<double,int> z8[64];
int count=0;
for(int p=q2[qE].begin;p<q2[qE].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zF(qV,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zp<=zG+1e-12)continue;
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
zi rest=cash-x.qH;
double zH=qK+zF(qV,x.u)-x.qH*zp;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zF>=zH){dominated=true;break;}
if(z.money<=rest&&z.zF<=zH) *link=z.qc;
else link=&z.qc;
}
if(dominated)continue;
labels.push_back({zH,rest,first[p]});
first[p]=int(labels.size())-1;
qd.push_back(x.u);
go(go,x.to,x.u,rest,zH);
qd.pop_back();
}
};
explore(explore,0,n,Qj,0.);
}
void QA(double qb){
using Set=bitset<qt>;
if(qf&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qz=0;
for(int u=0;u<n;++u) qz+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qz);
}
if(peak>32&&n>20){
qA qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qt];
uint64_t zw=913187;
for(int u=0;u<n;++u){
zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;
hashes[u]=zw;
}
vector<Prefix> qS(1),zR;
vector<Node> q2(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int ze=0;
for(int k=0;k<n;++k){
qA qL;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QT=q2.size();
for(const auto& p:qS){
if((ze&255)==0&&(qx()>qb||qe.size()>680000||q2.size()>240000))return;
q2[ze].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.z3[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(qU[u]&~p.z3).any())continue;
if(++branches>30)return;
Set add=p.z3;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zR[table[h]].z3!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zR.size()>=25000)return;
qy[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
q2.push_back({q2[ze].zC+zx[u].zC,INF,0,0});
}
qe.push_back({u,QT+table[h],q2[ze].zC*zx[u].zL,0});
}
q2[ze].end=int(qe.size());
++ze;
}
if(zR.empty())return;
qS.swap(zR);
}
if(qx()<qb&&qS.size()==1) zh(q2,qe,qb,false,true);
}
struct zN{
int Q0,Q5,QK,end;
};
struct zK{
qA qG;
int zM[qt];
zD zg[qt];
Sol value;
double qw=0;
zi Qj;
explicit zK(qA zA):qG(move(zA)),value(eval(qG)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zM[u]=k;
zg[k+1]=zg[k]+zx[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q9(zN m) const{
if(qf)return true;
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
double test(zN m,double qn,Sol& q1,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qf&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zi Qe=0;
if(!zm){
zD left=zg[b]-zg[a],middle=zg[c]-zg[b],right=zg[d]-zg[c];
Qe=zQ(left,middle+right)+zQ(middle,right);
}
zi qi=value.qi+Qe;
if(qi>Qj)return qn;
int Qy=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zz=zq[Qy][u]+zq[y][tail]-zq[Qy][x]-zq[v][tail];
if(b==c) zz=zz+zq[v][x]-zq[y][u];
else{
int f=qG[b],l=qG[c-1];
zz=zz+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qe*zp+rho*zz.zv;
if(qi>qj||value.qi>qj)
charge+=qw*zp*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int ze=Q+value.qe.qq;
double gainChange=0;
if(zz.qq){
if(ze>0&&ze+zz.qq>0){
double r=double(zz.qq)/ze;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zz.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q9(m)))return qn;
q1={qi,value.qe+zz};
return deltaScore;
}
void apply(zN m,Sol q1){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q1;
if(value.beats(qa)||value.qi<z4.qi) qR(qG);
}
void zY(double qb,int sweeps){
Qj=max(qj,value.qi);
qw=value.qi>qj?1e9:0;
qA anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zs(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qb)return;
double qn=1e-13;
Sol q1;
zN ql{};
auto consider=[&](zN m){
Sol zH;
double d=test(m,qn,zH);
if(d>qn){
qn=d;
ql=m;
q1=zH;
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
if(ql.end){
apply(ql,q1);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qt],inE[qt];
void QQ(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qx()<1.14;
if(pr&&!zm&&qj>=z4.qi&&qj-z4.qi<=qj/82)
QR=clamp(.047*qj/(qj-z4.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qq));
qA s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zx[i],zx[j])>0;});
int loc[qt];
zD cum[qt];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zx[s[i]];}
static float qk[qt][qt];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zv-zq[i][j].qq/qm;
if(!zm){
zD p=zx[i]+zx[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zx[s[k]],p)>0) l=k+1;
else h=k;
}
zi d=zQ(zx[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zx[s[b]]);
if(loc[i]>loc[j])d+=zQ(zx[j],zx[i]);
z+=d*zp*.95*QR;
}
qk[i][j]=z;
}
bestBound=-1e80;
if(pr&&(zm||qf||QR>1)){
struct Rule{bitset<qt> set;qA tasks;int zn;double zb;};
vector<Rule> rules;
double until=qx()+.123,qN=0;bestBound=-1e80;
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
if(i==j)Lcost[i][j]=1e9;
else if(i==n)Lcost[i][j]=Lo[j]?1e8:0;
else if(j==n)Lcost[i][j]=Hi[i]!=n-1?1e8:0;
else Lcost[i][j]=(qU[i][j]||Lo[i]+1>Hi[j]||Hi[i]+1<Lo[j]||(succs[i]&qU[j]).any())?1e8:qk[i][j];
}
for(int qW=0;qW<14&&qx()<until;qW++){
qA mate=matching(qm,-1.,qN,until);
if(mate.empty())break;
auto add=[&](qA x,int need){
if(int(x.size())<need||rules.size()>=260)return;
bitset<qt> bits;for(int u:x)bits[u]=1;
for(auto& rule:rules)if(bits==rule.set)return;
rules.push_back({bits,x,int(x.size())-need,0.});
};
bitset<qt> done;
for(int i=n;i>=0;i--)if(!done[i]){
qA Q8;
for(int j=i;!done[j];j=mate[j]){
done[j]=true;Q8.push_back(j);
}
if(i<n)add(Q8,1);
}
if(!qf){
for(int i=0;i<n;i++){
bitset<qt> before,Q6,S;
int lo=0,hi=n;
qA x;
for(int u=i;u<n&&!S[u]&&x.size()<26;u=mate[u]){
x.push_back(u);S[u]=1;
before|=qU[u];Q6|=succs[u];
lo=max(lo,Lo[u]);hi=min(hi,Hi[u]);
if(lo>=hi+int(x.size())||((before&Q6)&~S).any()){
add(x,2);break;
}
}
}
}
if(rules.empty())break;
vector<int> times(n,0);
for(auto& rule:rules)for(int u:rule.tasks)times[u]++;
bool changed=false;
for(auto& rule:rules){
int count=0,maxuse=1;
for(int u:rule.tasks){
count+=rule.set[mate[u]];maxuse=max(maxuse,times[u]);
}
int err=count-rule.zn;
if(!err)continue;
double move=max(-rule.zb,.057*err/(n*sqrt((1.+qW)*maxuse)));
if(!move)continue;
rule.zb+=move;
qN+=move*rule.zn;
for(int u:rule.tasks)for(int v:rule.tasks)Lcost[u][v]+=move;
changed=true;
}
if(!changed)break;
}
}
if(pr){
Qz([&](int i,int j){
return qU[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qU[j]).any()?0.:-double(qk[i][j]);},zm?.34:.64,15,qx()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qk[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qU[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qU[j]).any())continue;
ranks.emplace_back(qk[i][j]+(bestBound>-1e70?.52*dualGap[i][j]:0.),v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zN propose(const zK& qd){
int i=zs(n),j=0;
unsigned kind=zs(16);
if(kind<8){
int u=qd.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z6=min(zs(wanted.size()),zs(wanted.size()));
j=qd.zM[wanted[z6]];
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
int qC=min(n,kind<11?13:49);
j=i+zs(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z2=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zs(min(z2/2,8));
int right=zs(2)?left:1+zs(min(z2-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zs(min(z2-1,12));
int k=zs(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zK& r,double temp){
int i=zs(n);
int len=1;
if(zs(3)) len+=zs(min(n-i,zs(3)?4:14));
int e=i+len;
const qA& qG=r.qG;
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
const double slope=1./max(1,Q+r.value.qe.qq);
auto zP=[&](int a,int b){
return zq[a][b].qq*slope-zq[a][b].zv*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zD load=r.zg[e]-r.zg[i];
double q9[qt];
zi spare=r.Qj-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double ql=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zi qp=zQ(r.zg[i]-r.zg[j],load);
q9[j]=qp<=spare?insert(r.at(j-1),u)-qp*zp:-1e80;
ql=max(ql,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zi qp=zQ(load,r.zg[j+len]-r.zg[e]);
q9[j]=qp<=spare?insert(u,r.at(j+len))-qp*zp:-1e80;
ql=max(ql,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>ql) sum+=exp((q9[j]-ql)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z7()*sum)-q9;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol q1;
if(r.test(m,-1e50,q1,true)>-1e50) r.apply(m,q1);
}
void zE(qA a,qA b,bool qh,double qb){
if(a==b||qx()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qt],ib[qt];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qc;
vector<Node> q2;
vector<Edge> qe;
q2.reserve(12*n);
qe.reserve(20*n);
q2.push_back({0,INF,0,0});
int index[qt]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qb)return;
int qN=q2.size();
qc.clear();
for(auto Q7:qS){
int x=Q7.x,y=Q7.y;
q2[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qh?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zD qW=zx[u];
if(qh) swap(qW.zC,qW.zL);
if(index[i]<qN){
index[i]=int(q2.size());
q2.push_back({q2[at].zC+qW.zC,INF,0,0});
qc.push_back({i,j});
}
qe.push_back({u,index[i],q2[at].zC*qW.zL,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q2[at++].end=int(qe.size());
}
if(qc.empty())return;
qS.swap(qc);
}
zh(q2,qe,qb,qh);
}
void bridge(zK& r,double temp){
int k=zs(n),u=r.qG[k];
bool qh=zs(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zs(adj.size()),zs(adj.size()))],j=r.zM[v];
if(qh) swap(k,j);
if(j==k+1)return;
zN ql{};
Sol pick;
double zn=temp*log(z7());
auto qO=[&](zN m){
Sol val;
double d=r.test(m,zn,val);
if(d>zn){zn=d;ql=m;pick=val;}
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
if(ql.end) r.apply(ql,pick);
}
void Zc(zK& qY,double qb,int qo){
double begin=qx();
if(qb<=begin)return;
bool q0=!zm&&z4.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zm&&qf) heat*=.48;
if(!zm&&qf&&!qo) heat=.094/n;
if(!q0&&!zm&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qA checkpoint=qY.qG;
qY.Qj=q0&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qx()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((q0||zm?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qf&&!q0){
qA qa=ans;
zE(qa,qY.qG,qo&1,min(qb,qx()+.006));
zE(checkpoint,qY.qG,!(qo&1),min(qb,qx()+.006));
checkpoint=qY.qG;
nextJoin+=.16;
}
qY.qw=5+200*t*t*t;
if(t>.83&&qY.value.qi>qj) qY=zK(ans);
if(t>.83) qY.Qj=qj;
if(!q0&&!zm){
for(int k=0;k<100;++k) bridge(qY,temp*.87);
int moves=qf?10:52;
for(int k=0;k<moves;++k) QV(qY,temp*.92);
}
for(int qW=0,zB=q0||zm?1024:448;qW<zB;++qW){
zN move=propose(qY);
if(!move.end)continue;
Sol q1;
double zu=temp*log(z7());
if(qY.test(move,zu,q1)>zu) qY.apply(move,q1);
}
}
}
qA Qo(qA ref,int qC,int qz,bool qM,double zL,
double bias,double qb,bool zT=false){
using zJ=uint64_t;
if(qx()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qt],rel[qt],Qb[qt];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qM?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qC,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qM?zq[v][u]:zq[u][v];
return n*(e.qq/qm-rho*e.zv);
};
double row[qt]={},col[qt]={};
for(int qW=0;qW<4&&bias>0;++qW){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(qW&1)?b:a,v=(qW&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
(qM?qU[v][u]:qU[u][v]))continue;
double z=worth(u,v)-((qW&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (qW&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zg{int u,zd;};
struct End{double qK;int u,zd;};
struct Group{zJ qB;End ql,qu;};
vector<Zg> history;
history.reserve(2*qz*n);
vector<Group> qF,qc;
const End empty{-1e80,n,-1};
qF.push_back({(zJ(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qC+8)) size*=2;
vector<int> QZ(size,-1),qy(size,-1);
vector<zJ> keys(size);
qc.reserve(qz*(qC+2));
vector<Node> q2;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zV;
int Qc=0;
if(zT){
q2.reserve(n*qz+1);
q2.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qC+2));
zV.resize(qz*(qC+2)+1);
}
const double Zf=(qM?-1.:1.)*n*zL*zp;
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zJ need[64]={},zl[64]={},released=0;
zJ full=(zJ(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zJ(1)<<p;
zl[max(0,Qb[u]-k)]|=zJ(1)<<p;
for(int a:(qM?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zJ(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zl[d]|=zl[d-1];
qc.clear();
list.clear();
for(const Group& g:qF){
zJ z0=full&~g.qB;
zJ qv=z0&released;
if(!(g.qB&1)) qv&=1;
for(int d=0;d<qC&&qv;++d){
zJ Qk=z0&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qv&=Qk;break;}
}
if(!qv)continue;
const double* a=&q4[g.ql.u*(n+1)];
const double* b=&q4[g.qu.u*(n+1)];
zD crossed;
while (qv){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zJ bit=zJ(1)<<p;
z0^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qB)){
double s=g.ql.qK+a[u],t=g.qu.qK+b[u];
double value=max(s,t)-Zf*zQ(crossed,zx[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.ql.zd:g.qu.zd};
zJ zc=(g.qB|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qc[QZ[h]].qB!=zc) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zc;
QZ[h]=int(qc.size());
qc.push_back({zc,end,empty});
} else{
auto& e=qc[QZ[h]];
if(end.qK>e.ql.qK){e.qu=e.ql;e.ql=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zT) list.push_back({Qc+int(&g-qF.data()),u,QZ[h]});
}
}
crossed=crossed+zx[u];
}
}
if(qc.empty())return{};
if(int(qc.size())>qz){
nth_element(qc.begin(),qc.begin()+qz,qc.end(),
[](const Group& a,const Group& b){return a.ql.qK>b.ql.qK;});
if(zT){
zJ Qd=(zJ(1)<<qC)-1;
for(int i=qz;i<int(qc.size());++i) if(qc[i].qB==Qd){
swap(qc[i],qc[qz-1]);
break;
}
}
qc.resize(qz);
}
if(zT){
int qN=q2.size();
q2.resize(qN+qc.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qc.size());++i){
zJ key=qc[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zV[QZ[h]]=qN+i;
}
int it=0;
for(int j=Qc;j<qN;++j){
Node& qE=q2[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zc];
if(to<0)continue;
int u=x.u;
zD qW=zx[u];
if(qM) swap(qW.zC,qW.zL);
q2[to].zC=qE.zC+qW.zC;
qe.push_back({u,to,qE.zC*qW.zL,0});
}
qE.end=qe.size();
}
Qc=qN;
if(qe.size()>850000)return{};
}
for(auto& g:qc){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.ql);
if(g.qu.qK>-1e75) save(g.qu);
}
qF.swap(qc);
}
qA qd;
for(int i=qF[0].ql.zd;i>=0;i=history[i].zd) qd.push_back(history[i].u);
if(!qM) reverse(qd.begin(),qd.end());
qR(qd);
if(zT&&qx()<qb) zh(q2,qe,qb,qM);
return qd;
}
void bandSearch(qA ze,int w,double qb){
if(qx()>=qb||ze.empty())return;
vector<Node> q2;
vector<Edge> qe;
q2.reserve(65536);
qe.reserve(230000);
q2.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qc;
vector<int> lookup(1<<(2*w),-1);
int where[qt],qI[qt];
for(int k=0;k<n;++k) where[ze[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qx()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=ze[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qI[j-left]=qB;
}
int nextLayer=q2.size();
qc.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=ze[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
q2[id].begin=qe.size();
zi zC=q2[id].zC;
unsigned q3=(qB&1)?qv&~qB:qv&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qI[j]&~qB)continue;
int u=ze[left+j],zc=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=q2.size();
q2.push_back({zC+zx[u].zC,INF,0,0});
qc.push_back(zc);
}
qe.push_back({u,lookup[zc],zC*zx[u].zL,0});
}
q2[id].end=qe.size();
}
masks.swap(qc);
if(qe.size()>800000||masks.empty())return;
}
zh(q2,qe,qb);
}
void remix(const qA& qd,double qb,int Qt){
qA zf[2];
int run=1+zs(6),QS=0;
for(int u:qd){
if(!zs(run)) QS^=1;
zf[QS].push_back(u);
}
Qp(zf[0],zf[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qx()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q2=back?pre:z1;
for(int u:topo){
auto& qe=q2[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zs(i+1)]);
}
qA qd=contract(cover(back),back,unique);
qR(qd);
if(qa.qi>qj) qR(qZ(qd,back,0));
}
for(int it=0;qa.qi>qj&&qx()<qb;++it){
if(!q6.empty()){
zK work(q6);
work.zY(min(qb,qx()+.08),12);
if(qa.qi>qj) bandSearch(q6,4,qb);
if(qa.qi>qj&&qx()<qb)
Qo(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qx()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qx()<qb;++t) remix(q6,qb,0);
}
if(qa.qi<=qj)return;
qA qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z1[u]:pre[u];
if(!q3.empty()) qs[u]=q3[zs(q3.size())];
}
qA qd=contract(qs,back,unique);
qR(qd);
for(int dir=0;dir<2;++dir){
qA q1=qZ(qd,dir,0);
qR(q1);
if(qa.qi<=qj)return;
if(!q1.empty()&&qx()<qb){
zK repair(q1);
repair.zY(min(qb,qx()+.04),8);
}
}
}
}
qA bundles(const qA& Qd,double jitter,bool inverse){
struct Block{
qA qd;
int rel,Qb;
double center;
bitset<qt> in,qV,qc;
};
vector<Block> q7(n);
int zU[qt],Qq[qt];
for(int k=0;k<n;++k){
int u=Qd[k];
zU[u]=u;
Qq[u]=k;
auto& b=q7[u];
b.qd={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qV=qU[u]; b.qc=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zq[u][v].qq/max(1.,Q+88000.*(n-1))-zq[u][v].zv*rho);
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
double zb=zz+.27*qK+jitter*(z7()-.5);
zb-=.12*abs(Qq[u]-Qq[v])/n;
if(zb>.034) bids.emplace_back(-zb,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qd.size(),sz=len+y.qd.size();
if(sz>30||x.qd.back()!=u||y.qd.front()!=v||(x.qV&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qV|y.qV)&~all;
auto z1=(x.qc|y.qc)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qd) zU[z]=a;
x.qd.insert(x.qd.end(),y.qd.begin(),y.qd.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qV=pre;x.qc=z1;
x.center+=y.center;
y.qd.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q7[a];
if(b.qd.empty())continue;
double k=b.center/b.qd.size();
double place=.75*k+.25*(b.rel+b.Qb+b.qd.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qA hint;
for(auto [t,a]:sorted){
auto& qd=q7[a].qd;
hint.insert(hint.end(),qd.begin(),qd.end());
}
return qZ(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qt][qt];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qt]={},in[qt]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qq*denom-z.zv*rho;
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
int Qh[qt]={},Ze=0;
qA qF=ans;
double qV=qa.za();
static float qp[qt][qt];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qp[i][j]=w(i,j);
static float qr[qt][qt];
vector<pair<int,int>> touched;
auto zB=[&](const qA& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qp[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qF[k-1],v=qF[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qp[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q5=6;
zK QD(ans);
double QB=0;
while(qx()<stop){
double rent=0;
if(QR>1){
qV=QD.value.za()-QB;
rent=(QR-1)*zp*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zK r=QD;
double zZ=QB,z9=0;
qA branch;
double zS=-1e90;
double zy=qa.za();
++tries;++qy;
int op=0;
double ticket=z7()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zs(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zs(2);
double zt=qm*(.3+z7())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zs(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zs(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zs(n+1-l);
if(zs(2))cut+=l;
}
for(int z=op==1?2+zs(14):0;z>0;--z){
int k=1+zs(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qw=3;
if(QR>1||(!narrow&&zs(8))){
struct Zb{
zK r;
int Qk;
double qw;
};
struct Pick{
zN m;Sol v;
int qc,who,u,vv;
double qK,tax;
};
vector<Zb> qS,QC;
qS.reserve(10);QC.reserve(10);
qS.push_back({QD,cut,QB});
double QW=.81+.14*z7();
int Qi=4+zs(4);
static int Qa[qt][qt];
for(int z=0;z<min(Qv,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qn=qV-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qE=qS[j];auto& p=qE.r;
int k=qE.Qk;
Qa[p.at(k-1)][p.at(k)]=qy;
double ze=p.value.za()-qE.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qy)return;
zi Qe=mode==0?0:zQ(p.zg[b]-p.zg[a],p.zg[d]-p.zg[b]);
if(mode&&p.value.qi+Qe>qj)return;
double q=ze+qp[l][y]+qp[m][t]+qp[h][x]-qp[l][x]-qp[m][y]-qp[h][t]-Qe*zp;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qe-QD.value.qi);
if(val+.3*zt<=qn)return;
val+=.3*zt*z7();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qK)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qi+Qe,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qw+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zM==num)num=min(num+1,Qi);
while(zM&&top[zM-1].qK<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qK;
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
if(zm)enumerate(integral_constant<int,0>{});
else if(qf)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qS[p.who].r,p.qc,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qK=p.v.za()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qK>max(zS,qV-.16/n)){zS=qK;branch=row.qG;z9=p.tax;}
}
if(qa.za()>zy+1e-12)break;
qS.swap(QC);
}
}else
for(int t=0;t<Qv&&qx()<stop;t++){
zN ql{};
Sol q1;
double high=-1e9,zu=-(t?.62:.48)/n;
int qc=-1;
double zd=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zN QU{};
double bias=.019/n;
auto qO=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zz=qp[l][u]+qp[y][q]-qp[l][x]-qp[z][q];
if(b==c)zz+=qp[z][x]-qp[y][u];
else zz+=qp[z][r.qG[b]]+qp[r.qG[c-1]][x]-qp[y][r.qG[b]]-qp[r.qG[c-1]][u];
zD X=r.zg[b]-r.zg[a],Y=r.zg[c]-r.zg[b],Z=r.zg[d]-r.zg[c];
zi dc=zQ(X,Y+Z)+zQ(Y,Z);
zi qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qq=zz-zp*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qq<=zu)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qy)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qG[b]]==qy||ban[r.qG[c-1]][x]==qy)return;
check(z,r.qG[b],a+d-c);check(r.qG[c-1],x,a+d-b);
}
double qk=qq+min(floorGap,weak)*credit+zt*z7();
Sol v;
if(qk+bias<high||qk<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qk>zd){
third=qu;qu=zd;zd=qk;QU=m;ins=v;send=carry;
}else if(qk>qu){third=qu;qu=qk;}
else third=qk;
};
const int H=close?2:zs(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Ze)return;
Qh[i]=Ze;zd=qu=third=-1e9;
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
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qu+(close?0:zd-third)));
if(merit>high){
high=merit;ql=QU;q1=ins;qc=send;
zu=max(zu,high-bias-floorGap*credit-zt);
}
}
};
++Ze;
int rad=narrow?17:close?7:zs(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!ql.end)break;
for(int k:{ql.Q0,ql.Q5,ql.QK,ql.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=ql;
auto qw=[&](int k){return qr[r.at(k-1)][r.at(k)];};
zZ-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(ql,q1);
zZ+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.za()>zy+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-zZ>zS&&r.value.za()-zZ>qV-.175/n){
zS=r.value.za()-zZ;z9=zZ;branch=r.qG;
}
if(r.value.za()<zy-1./n)break;
cut=qc;
}
if(!qf&&tries%87==0)zE(ans,r.qG,zs(2),stop);
bool win=qa.za()>zy+1e-12;
if(win){zW=0;q5=max(6,q5-2);}
else if(++zW%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qV?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qF=ans;QD=zK(ans);QB=zB(ans);qV=qa.za()-QB;
}else if(zS+z9>zy-.86/n&&zS>qV+drift*log(z7())){
qF=move(branch);qV=zS;QB=z9;QD=zK(qF);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double ql=-1e9;
for(int x=0;x<25;x++){
int j=1+zs(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>ql){ql=s;k=j;}
}
bump(k);
}
QB=zB(qF);qV=QD.value.za()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zn-.015;
double qg=min(hard,max(qx()+.75,zn*.35));
if(!qf) QA(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qf)qg=hard-.02;
if(range>=n*95&&(qf||zm))qg=min(qg,qx()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qx()>=qg)return;
QQ();
if(qf){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qg*.28));
if(zm){
for(int t=0;t<3&&!Qm&&qx()<qg*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qR(matching(denom,0.,0.,min(qg*.30,qx()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qm)return;
zK Zd(ans);
Zd.zY(min(qg,qx()+.14),16);
if(zm&&qf) zI(min(qg,qx()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zS=!qf&&z2<75*n;
qA Qg=q6;
if(!qf&&z4.qi<qj-qj/200){
for(int qW=0;qW<4&&qx()<qg*.13;++qW){
qA qd=bundles(qW<2?q6:ans,.02+qW*.019,qW%2);
if(eval(qd).qi>qj)continue;
zK zw(qd);
qR(qd);
zw.zY(min(qg,qx()+.023),5);
zE(ans,zw.qG,qW%2,min(qg,qx()+.012));
}
}
double QX=qa.za();
int zW=0;
for(int qo=0;qx()<qg;++qo){
if(qa.za()>QX+1e-8){QX=qa.za();zW=0;}
else ++zW;
if(zW>=5&&qx()>.94&&(n<=68||z2<=9*n))break;
bool q0=!zm&&z4.qi>=qj-qj/200;
if(zS&&!q0&&qx()<qg){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qA zw=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qg,qx()+.50),true);
if(eval(zw).qi<=qj){
zK tune(zw);
tune.zY(min(qg,qx()+.03),5);
}
}
if(!qf&&qx()<qg){
int w=q0?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qg,qx()+(q0?.25:.12)));
}
if(q0&&!qf&&qx()<qg){
int qC=qo%3==0?14:qo%3==1?21:10;
int qz=min(520,106000/n);
Qo(qo%3==0?q6:ans,qC,qz,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qg,qx()+.49),true);
}
if(qo&&!qf){
double qb=min(qg,qx()+.035);
for(int k=0;k<3&&qx()<qb;++k) remix(ans,qb,q0?10:2);
}
if(zm&&qf&&qo) zI(min(qg,qx()+.15));
qA old=ans;
qA qd=ans;
if(qo%4==2&&(q0||qf||qo>4)){
qA qu=(!q0&&!qf)?
bundles(q6,.1,zs(2)):qZ(q6,zs(2),.6+z7()*2.);
Sol v=eval(qu);
if(v.qi<=qj){
qR(qu);
qd=move(qu);
} else if(q0) qd=q6;
}
if(qo&&qf&&qo%3==1){
qA qu=matching(max(1,Q+qa.qe.qq),zm?0.:5.,.02*z7(),min(qg,qx()+.12));
if(eval(qu).qi<=qj){
qR(qu);
qd=move(qu);
}
}
zK work(move(qd));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!q0) slice*=.62;
if(q0) slice*=.83;
if(q0&&!qf) slice*=.45;
if(zS&&!q0) slice*=.68;
double reserve=qf?0.:.10;
Zc(work,min(qg-reserve,qx()+slice),qo);
if(!qf&&qx()<qg){
double qb=min(qg,qx()+.050);
zE(ans,work.qG,qo&1,qb);
zE(ans,Qg,!(qo&1),qb);
zE(ans,old,qo&1,qb);
Qg=work.qG;
}
if(qx()>=qg-reserve-.001&&reserve>0){
bandSearch(ans,4,qg);
break;
}
zK polish(ans);
polish.zY(min(qg,qx()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zh(zn-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
