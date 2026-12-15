#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zf = long long;
using qG = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qw = 501;
constexpr zf INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zI = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zp(int count){ return (uint64_t(rng())*count)>>32; }
double z9(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q1=0,size=0;
int qd(){
if(q1==size){
size=fread(buffer,1,sizeof buffer,stdin);
q1=0;
if(!size)return -1;
}
return buffer[q1++];
}
zf qU(bool QO=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zf value=0;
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
int qp=0,zv=0;
Link operator+(Link b) const{ return{qp+b.qp,zv+b.zv}; }
Link operator-(Link b) const{ return{qp-b.qp,zv-b.zv}; }
};
struct zy{
zf zC=0,z1=0;
zy operator+(zy b) const{ return{zC+b.zC,z1+b.z1}; }
zy operator-(zy b) const{ return{zC-b.zC,z1-b.z1}; }
};
zf zM(zy a,zy b){ return b.zC*a.z1-a.zC*b.z1; }
int n,Q,Lo[qw],Hi[qw];
zf qj,zj;
double zn;
zy zx[qw];
Link zq[qw][qw];
qG pre[qw],z4[qw],topo;
bitset<qw> q4[qw],succs[qw];
bool qi=true,za=true;
struct Sol{
zf qf=INF;
Link qe;
double qZ() const{
return log(max(1e-100,double(Q+qe.qp))) - qf*zn - qe.zv*rho;
}
bool beats(const Sol& qv) const{
if(qf==INF)return false;
if(qf>qj||qv.qf>qj)return qf<qv.qf;
return qZ()>qv.qZ()+1e-13;
}
};
Sol qa,z7;
qG ans,q8;
bool readProblem(){
n=zr.qU();
if(n<1||n>=qw)return false;
zf Q6=zr.qU();
qj=zr.qU();
zn=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qU(true);
zx[i]={zr.qU(),zr.qU()};
zj+=Q6*zx[i].z1+zr.qU()*zx[i].zC;
if(zM(zx[i],zx[0])) za=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qp=zr.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zv=zr.qU(true);
int m=zr.qU();
qi=(m==0);
while (m--){
int u=zr.qU()-1,v=zr.qU()-1;
z4[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qt(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qU()-1;
Hi[u]=zr.qU()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qt[u]=pre[u].size();
if(!qt[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q4[u].count()));
for(int v:z4[u]){
q4[v]|=q4[u];
q4[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qt[v]) topo.push_back(v);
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
Sol eval(const qG& qb){
if(int(qb.size())!=n)return{};
Sol value{zj,{}};
zf context=0;
bitset<qw> Qb;
int zb=n;
for(int k=0;k<n;++k){
int u=qb[k];
if(u<0||u>=n||Qb[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qb[v])return{};
Qb.set(u);
value.qf+=context*zx[u].z1;
context+=zx[u].zC;
value.qe=value.qe+zq[zb][u];
zb=u;
}
return value;
}
void qO(const qG& qb){
Sol v=eval(qb);
if(v.qf<z7.qf){
z7=v;
q8=qb;
}
if(v.beats(qa)){
qa=v;
ans=qb;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qx(n),q7(all+1);
vector<zf> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qx[i]|=1<<u;
}
for(int qE=1;qE<=all;++qE)
q7[qE]=q7[qE&(qE-1)]+zx[__builtin_ctz(qE)].zC;
tail[all]=0;
for(int qE=all-1;qE>=0;--qE){
for(int s=qx[__builtin_popcount(qE)]&~qE;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qE))
tail[qE]=min(tail[qE],tail[qE|(1<<u)]+q7[qE]*zx[u].z1);
}
}
qG qS;
int qE=0;
for(int k=0;k<n;++k){
for(int s=qx[k]&~qE;s;s&=s-1){
int u=__builtin_ctz(s),qd=qE|(1<<u);
if(!(qK[u]&~qE)&&tail[qE]==tail[qd]+q7[qE]*zx[u].z1){
qS.push_back(u);
qE=qd;
break;
}
}
}
qO(qS);
if(n>11)return false;
qS.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z6,Sol cur,int qT)->void{
if((++calls&4095)==0&&qz()>zI*.55) done=false;
if(!done)return;
if(z6==all){
if(cur.beats(qa)) qO(qS);
return;
}
for(int s=qx[qS.size()]&~z6;s;s&=s-1){
int u=__builtin_ctz(s),qd=z6|(1<<u);
zf qf=cur.qf+q7[z6]*zx[u].z1;
if(qK[u]&~z6||qf+tail[qd]>qj)continue;
qS.push_back(u);
visit(visit,qd,{qf,cur.qe+zq[qT][u]},u);
qS.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zj,{}},n);
return done;
}
qG qW(const qG& hint,bool qh,double focus){
vector<int> Qd(n),rel(n),QG(n),qt(n),zO(n);
for(int k=0;k<n;++k){
int u=hint[k];
zO[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qd[u]=qh?n-1-Lo[u]:Hi[u];
++QG[Qd[u]];
qt[u]=(qh?z4[u]:pre[u]).size();
}
for(int i=0,zt=0;i<n;++i){
zt+=QG[i];
QG[i]=i+1-zt;
}
qG result;
int zb=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qt[u]||rel[u]>i||Qd[u]>bound)continue;
Link zS=qh?zq[u][zb]:zq[zb][u];
double bid=-double(zO[u])/n;
if(focus>0)
bid+=focus*(n*(zS.qp/qm-rho*zS.zv)+.04*z9());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qt[pick]=-1;
for(int v:(qh?pre[pick]:z4[pick])) --qt[v];
for(int j=i+1;j<Qd[pick];++j) --QG[j];
result.push_back(pick);
zb=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qG cover(bool qh=false){
qG qu(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qB)->bool{
for(int v:(qh?pre[u]:z4[u])) if(Qc[v]!=qB){
Qc[v]=qB;
if(qu[v]<0||self(self,qu[v],qB)){
qu[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qu;
}
qG contract(qG qu,bool qh,bool& unique){
vector<zy> size(zx,zx+n);
vector<qG> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qG qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zf zA=u<0?0:zM(size[u],size[v]);
if(u<0||(qh?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qu[u]<0?qV:q9[qu[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qu[u]>=0) size[qu[u]]=size[qu[u]]+size[u];
for(int& p:qu) if(p==u) p=qu[u];
}
if(qh) reverse(qV.begin(),qV.end());
return qV;
}
void Qq(const qG& a,const qG& b,double zm,int Qu){
if(a.empty()||b.empty()||qz()>=zm)return;
const qG* zh[2]={&a,&b};
int QS[qw],where[qw],qK[qw]={};
int count[2]={int(a.size()),int(b.size())};
zf zC[2][qw]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zh[s])[j];
QS[u]=s;
where[u]=j;
zC[s][j+1]=zC[s][j]+zx[u].zC;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zt=(count[0]+1)*stride;
struct Step{ zf qA; int u,to; };
struct Cell{
zf low=INF;
Step move[2];
int qt=0;
};
vector<Cell> grid(zt);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zN=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zh[s])[index],to=at+(s?1:stride);
if(zN<Lo[u]||zN>Hi[u]||qK[u]>zN-index||grid[to].low==INF)continue;
zf qr=zx[u].z1*(zC[0][i]+zC[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qt++]={qr,u,to};
}
for(int k=0;k<state.qt;++k) state.move[k].qA-=state.low;
}
}
if(grid[0].low==INF)return;
zf Qw=qj-zj-grid[0].low;
qG qb;
for(int at=0;at!=zt-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qA!=0];
qb.push_back(move.u);
at=move.to;
}
qO(qb);
if(Qw<0)return;
vector<array<double,2>> value(zt);
double zH=1,low=1,high=0;
for(int it=0;it<Qu&&qz()<zm;++it){
double qm=max(1,Q+qa.qe.qp);
auto zS=[&](int u,int v){ return zq[u][v].qp/qm-zq[u][v].zv*rho; };
for(int at=zt-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qt;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qt ? -1e100:0.;
for(int h=0;h<zd.qt;++h)
future=max(future,zS(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qA*zn;
}
}
int zb=n;
zf qM=Qw;
qb.clear();
bool constrained=false;
for(int at=0;at!=zt-1;){
auto& cell=grid[at];
int k=0;
if(cell.qt==2){
k=value[at][1]+zS(zb,cell.move[1].u)>value[at][0]+zS(zb,cell.move[0].u);
if(cell.move[k].qA>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qA;
zb=x.u;
qb.push_back(zb);
at=x.to;
}
qO(qb);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qp==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qG zo,const qG& qd){
int a[3][qw],l[3]={},id[qw],at[qw],need[qw][3]={};
zf sum[3][qw]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zx[u].zC;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z1=1;
for(int pass=0;pass<9&&qz()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zI*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zf t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zv*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zx[u].zC)*zx[u].z1*zn*z1;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qG q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qO(q);
if(r.qf>qj){z1*=10;continue;}
if(z1>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qL[2][qw],QX=1;
bool pr;
template<class F>void QC(F c,double Qy,int Qu,double zb){
double QZ[2][qw]={};
for(int h=0;h<Qu&&qz()<zb;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qy;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qL,QZ,sizeof QZ);
}
void braid(qG zo,const qG& qd,int qC,double z1,double qc,bool rev,double Q3){
int m=zo.size();
if(m<2||m>96||qz()>=qc)return;
int nx[qw],id[qw],Qd[qw],Qo[qw],Qt[qw]={};
qG zh[96];
zy suf[qw];
for(int i=0;i<m;i++){
auto& l=zh[i];
for(int u=zo[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int zb=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=zb;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zy a=zx[u];if(rev)swap(a.z1,a.zC);
suf[u]=suf[zb]+a;Qt[u]=Qt[zb]+1;zb=u;
}
}
static zf D[qw][qw],qA[qw][qw];
static double link[qw][qw];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zf zg=zj;
for(int i=0;i<m;i++)for(int u:zh[i]){
zg+=(suf[u].zC-suf[nx[u]].zC)*suf[nx[u]].z1;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q4[x])[y]||Qo[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zC-suf[nx[x]].zC)*suf[y].z1;
};
zf x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qA[u][v]=x-z;qA[v][u]=y-z;
}
zg+=D[zh[i][0]][zh[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qp/qm-e.zv*rho;
}
if(m>=5&&m<=25){
QC([&](int i,int j){
return (rev?q4[j][i]:q4[i][j])||Qo[i]+1>Qd[j]||Qo[j]>Qd[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qw][qw],Z[qw][qw],P[qw][qw];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qA[x][y]*zn*n*z1;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q4[p])[q]||Qo[p]+1>Qd[q]||Qo[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,zb;zf qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qC*n);
State first{};first.alt=nil;first.top={0,-1,n,zg};
for(int i=0;i<m;i++)first.QA[i]=zh[i][0];
vector<State> qR(1,first),zT;
int size=1;while(size<2*m*qC)size*=2;
vector<int> qB(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qC);
uint64_t QP[qw],zw=67438199;
for(int i=0;i<n;i++){zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;QP[i]=zw;}
double Zf=z1*zn;
double bias[qw];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q3/n;
for(int k=0;k<n;k++){
if(qz()>qc)return;
buf.clear();
for(int s=0;s<int(qR.size());s++){
const auto& p=qR[s];auto a=p.QA;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qh!=-1||Qd[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z4[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zf c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qA[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.zb][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.zb][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zf+bias[u]-hold,q.qT,u,q.qr+c};
uint64_t key=p.key^QP[u];
int h=key&(size-1);
while(qB[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qB[h]!=k){
qB[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qC){
nth_element(buf.begin(),buf.begin()+qC,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qC);
}
zT.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zT[j];
t=qR[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->zb});e->qT=hist.size()-1;
}
}
qR.swap(zT);
}
for(auto e:{qR[0].top,qR[0].alt})if(e.val>-1e80){
qG qb;
for(int k=e.qT;k>=0;k=hist[k].qT)qb.push_back(hist[k].u);
if(!rev)reverse(qb.begin(),qb.end());
qO(qb);
}
}
bool QJ(){
qG ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qO(qW(ql,false,0));
qO(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qf<=qj;
if(smallProblem())return true;
qG qu=cover();
qG qd(n,-1),zo;
for(int u=0;u<n;++u){
if(qu[u]<0) zo.push_back(u);
else qd[qu[u]]=u;
}
if(zo.size()==1)return qa.qf<=qj;
if(zo.size()==3&&weave(zo,qd))return true;
int z5=0;
for(int u=0;u<n;u++)z5+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z5>60*n){
int m=zo.size();
int qC=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zo,qd,z?qC:qC/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qG zh[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qd[u]) zh[s].push_back(u);
Qq(zh[0],zh[1],min(zI*.65,qz()+.25),22);
}
if(za)return false;
qG zO(n);
for(int k=0;k<n;++k) zO[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zI*.25;++mode){
bool back=mode%2;
qG forest(n,-1);
if(mode==0) forest=qu;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z4[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?zO[p]<zO[old]:zO[p]>zO[old])) old=p;
}
}
bool unique=false;
qG qb=contract(forest,back,unique);
for(int i=0;i<n;++i) zO[qb[i]]=i;
Sol v=eval(qb);
qO(qb);
if(v.qf==qj&&unique)return true;
if(v.qf>qj){
qO(qW(qb,back,0));
qO(qW(qb,!back,0));
}
if(qa.qf<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zM(zx[x],zx[y])>0;});
qO(qW(ql,false,0));
qO(qW(ql,true,0));
return false;
}
bool Qn=false;
qG matching(double qm,double z1,double noise,double qc,const vector<qG>& pieces={}){
const bool q3=!pieces.empty();
int m=q3?int(pieces.size()):n+1;
auto expand=[&](const qG& qd){
qG qb;
qb.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q3) qb.push_back(u);
else qb.insert(qb.end(),pieces[u].begin(),pieces[u].end());
}
return qb;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q3){
Link e=zq[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zv-e.qp/qm;
continue;
}
double w=rho*zq[u][v].zv-zq[u][v].qp/qm;
if(u<n&&v<n){
if(q4[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z1*max(0LL,-zM(zx[u],zx[v]))*zn;
}
qr(u,v)=w+noise*z9()/n;
}
vector<int> zW(m,-1),qd(m,-1),qT(m);
vector<double> zk(m),qH(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zu=1e70)->bool{
fill(qH.begin(),qH.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zF=-1;
double QL=0;
while (u!=-1){
double zg=u==QI?0:QL-qr(u,qd[u])+zk[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zg+qr(u,j)-zk[j];
if(!forbidden[u*m+j]&&d<qH[j]){
qH[j]=d;
qT[j]=u;
}
if(v<0||qH[j]<qH[v]||(qH[j]==qH[v]&&zW[j]<0)) v=j;
}
if(v<0||qH[v]>1e60||qH[v]>zu+1e-12)return false;
QL=qH[v];
done[v]=1;
zF=v;
u=zW[v];
}
for(int j=0;j<m;++j) if(done[j]) zk[j]+=qH[j]-QL;
while (zF>=0){
u=qT[zF];
zW[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qc)return{};
if(!augment(row))return{};
}
if(za&&z1==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q3) for(auto& qb:pieces) for(int i=1;i<int(qb.size());++i){
Link e=zq[qb[i-1]][qb[i]];
internal+=rho*e.zv-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qx)->void{
if(qz()>=qc||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q2=log(qm)-1.+Q/qm-sum-z7.qf*zn;
if(Q2<=qa.qZ()+1e-12)return;
vector<int> cycle;
bitset<qw> Qb;
for(int i=0;i<m;++i) if(!Qb[i]){
int size=0;
vector<int> Qz;
for(int u=i;!Qb[u];u=qd[u]){
Qb.set(u);
++size;
if(!locked[qd[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qO(expand(qd));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qd,oldOwner=zW;
auto oldPotential=zk;
int QO=0;
for(int u:cycle){
if(qz()>=qc||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zW[v]=-1;
forbidden[u*m+v]=1;
double zu=qr(u,v)-zk[v]+Q2-qa.qZ();
if(augment(u,zu)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qd=oldNext;
zW=oldOwner;
zk=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qd[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q3&&leafBound<=qa.qZ()+1e-11)
Qn=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z8(m,-1);
int zl=0;
for(int i=0;i<m;++i) if(z8[i]<0){
for(int j=i;z8[j]<0;j=qd[j]) z8[j]=zl;
++zl;
}
priority_queue<Join> Q5;
auto qP=[&](int u,int v){
if(z8[u]==z8[v])return;
int x=qd[u],y=qd[v];
Q5.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zl>1){
if(qz()>=qc||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z8[u]==z8[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z8[v];
for(int& id:z8) if(id==old) id=z8[u];
swap(qd[u],qd[v]);
--zl;
for(int i=0;i<m;++i){ qP(u,i);qP(v,i); }
}
return expand(qd);
}
void zJ(double qc){
if(n<12)return;
vector<double> zO(n);
qG cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qc;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zp(min(n,120)));
int center=zp(n),pivot=ans[center];
auto zS=[&](int u,int v){return n*(zq[u][v].qp/qm-rho*zq[u][v].zv);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z9();
switch (iter%4){
case 0: z+=3.*zS(u,v);break;
case 1: z-=2.*max({zS(u,pivot),zS(pivot,u),zS(v,pivot),zS(pivot,v)});break;
case 2: z+=zS(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
zO[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return zO[a]<zO[b];});
bitset<qw> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qG> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qO(matching(qm,0.,0.,min(qc,qz()+.014),QQ));
}
}
struct Node{
zf zC,zZ;
int begin,end;
};
struct Edge{
int u,to;
zf qA;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qf<=qj&&upperLog<=qa.qZ()+1e-11;
}
void zi(vector<Node>& q0,vector<Edge>& qe,double qc,bool qN=false,bool full=false){
auto QN=[&](const qG& qS,zf=INF){
if(qN) qO(qG(qS.rbegin(),qS.rend()));
else qO(qS);
};
int end=q0.size()-1;
q0[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qI=q0[i];
int qO=qI.begin;
for(int j=qI.begin;j<qI.end;++j){
Edge x=qe[j];
if(q0[x.to].zZ==INF)continue;
x.qA+=q0[x.to].zZ;
qI.zZ=min(qI.zZ,x.qA);
qe[qO++]=x;
}
qI.end=qO;
for(int j=qI.begin;j<qI.end;++j) qe[j].qA-=qI.zZ;
}
if(q0[0].zZ>=INF)return;
const zf Qk=qj-zj-q0[0].zZ;
qG qb;
qb.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qA) ++e;
qb.push_back(qe[e].u);
i=qe[e].to;
}
QN(qb,qj-Qk);
if(Qk<0)return;
vector<zf> QH(q0.size(),INF);
QH[0]=0;
int z6=0;
for(int i=0;i<end;++i){
auto& qI=q0[i];
int begin=qI.begin;
qI.begin=z6;
if(QH[i]<=Qk) for(int j=begin;j<qI.end;++j){
Edge x=qe[j];
zf qr=QH[i]+x.qA;
if(qr>Qk)continue;
QH[x.to]=min(QH[x.to],qr);
qe[z6++]=x;
}
qI.end=z6;
}
qe.resize(z6);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zf lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zE=[&](int u,int v){
if(qN) swap(u,v);
return zq[u][v].qp/qm-rho*zq[u][v].zv;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qc)return;
const auto& qI=q0[i];
for(int j=qI.begin;j<qI.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zE(x.u,qe[p].u));
x.value=qk-lambda*zn*x.qA;
}
}
lambdaUsed=lambda;
int prevJob=n;
zf zR=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qI=q0[i];
int Qm=qI.begin;
double qk=-1e80;
for(int p=qI.begin;p<qI.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zR+=x.qA;
qp+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zf left=Qk;
qb.clear();
int zb=n;
for(int i=0;i!=end;){
const Node& qI=q0[i];
int Qm=-1;
double qk=-1e80;
for(int p=qI.begin;p<qI.end;++p){
double d=qe[p].value+zE(zb,qe[p].u);
if(d>qk&&qe[p].qA<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qb.push_back(x.u);
left-=x.qA;
zb=x.u;
i=x.to;
}
QN(qb,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zn*(double(Qk)-qj-lambda*zR+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zR<=Qk&&(lambda==1||zR==Qk) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zR>Qk){
lo=lambda; lowGain=qp; lowCost=zR;
} else{
hi=lambda; highGain=qp; highCost=zR;
if(lambda==1||zR==Qk)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qc||Qk==0||qm<=1)return;
const double q1=log(qm)-1.+Q/qm-(qj-Qk)*zn;
double zF=qa.qZ()-q1;
struct Label{ double zE; zf money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qb.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qI,int qT,zf cash,double qD)->void{
if((++calls&2047)==0&&(qz()>=qc||calls>=350000)){
stop=true;
return;
}
if(qI==end){
if(qD>zF+1e-12){
QN(qb);
zF=qa.qZ()-q1;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=q0[qI].begin;p<q0[qI].end;++p){
const Edge& x=qe[p];
if(x.qA>cash)continue;
double value=zE(qT,x.u)+x.value;
if(qD+value+(lambda-1)*cash*zn<=zF+1e-12)continue;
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
zf rest=cash-x.qA;
double zG=qD+zE(qT,x.u)-x.qA*zn;
bool dominated=false;
int *link=&first[p],Qb=0;
while (*link>=0&&Qb++<32){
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
void QD(double qc){
using Set=bitset<qw>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qC=0;
for(int u=0;u<n;++u) qC+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qC);
}
if(peak>32&&n>20){
qG qu=cover();
if(count(qu.begin(),qu.end(),-1)>4)return;
}
struct Prefix{ Set z6; uint64_t key; };
uint64_t hashes[qw];
uint64_t zw=913187;
for(int u=0;u<n;++u){
zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;
hashes[u]=zw;
}
vector<Prefix> qR(1),zT;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qB(65536,-1);
int zg=0;
for(int k=0;k<n;++k){
qG qM;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QT=q0.size();
for(const auto& p:qR){
if((zg&255)==0&&(qz()>qc||qe.size()>680000||q0.size()>240000))return;
q0[zg].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z6[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z6[u]||(q4[u]&~p.z6).any())continue;
if(++branches>30)return;
Set add=p.z6;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qB[h]==k&&zT[table[h]].z6!=add) h=(h+1)&65535;
if(qB[h]!=k){
if(zT.size()>=25000)return;
qB[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
q0.push_back({q0[zg].zC+zx[u].zC,INF,0,0});
}
qe.push_back({u,QT+table[h],q0[zg].zC*zx[u].z1,0});
}
q0[zg].end=int(qe.size());
++zg;
}
if(zT.empty())return;
qR.swap(zT);
}
if(qz()<qc&&qR.size()==1) zi(q0,qe,qc,false,true);
}
struct zQ{
int Q1,Q7,QM,end;
};
struct zL{
qG qJ;
int zN[qw];
zy q5[qw];
Sol value;
double qy=0;
zf Qk;
explicit zL(qG qS):qJ(move(qS)),value(eval(qJ)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qJ[k];
zN[u]=k;
q5[k+1]=q5[k]+zx[u];
}
}
int at(int i) const{ return i>=0&&i<n?qJ[i]:n; }
bool Q9(zQ m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qJ[i];
if(i+d-b>Hi[u])return false;
for(int v:z4[u]) if(zN[v]>=b&&zN[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qJ[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zN[v]>=b&&zN[v]<c)return false;
}
int Qv=(d-c)-(b-a);
if(Qv>0){
for(int k=b;k<c;++k) if(k+Qv>Hi[qJ[k]])return false;
} else if(Qv<0){
for(int k=b;k<c;++k) if(k+Qv<Lo[qJ[k]])return false;
}
return true;
}
double test(zQ m,double qn,Sol& qY,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qi&&(a+d-b>Hi[qJ[a]]||a<Lo[qJ[c]]))return qn;
zf Qg=0;
if(!za){
zy left=q5[b]-q5[a],middle=q5[c]-q5[b],right=q5[d]-q5[c];
Qg=zM(left,middle+right)+zM(middle,right);
}
zf qf=value.qf+Qg;
if(qf>Qk)return qn;
int QA=at(a-1),tail=at(d),x=qJ[a],y=qJ[b-1],u=qJ[c],v=qJ[d-1];
Link zA=zq[QA][u]+zq[y][tail]-zq[QA][x]-zq[v][tail];
if(b==c) zA=zA+zq[v][x]-zq[y][u];
else{
int f=qJ[b],l=qJ[c-1];
zA=zA+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qg*zn+rho*zA.zv;
if(qf>qj||value.qf>qj)
charge+=qy*zn*(max(0LL,qf-qj)-max(0LL,value.qf-qj));
int zg=Q+value.qe.qp;
double gainChange=0;
if(zA.qp){
if(zg>0&&zg+zA.qp>0){
double r=double(zA.qp)/zg;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zA.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QK&&!Q9(m)))return qn;
qY={qf,value.qe+zA};
return deltaScore;
}
void apply(zQ m,Sol qY){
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
if(value.beats(qa)||value.qf<z7.qf) qO(qJ);
}
void z0(double qc,int sweeps){
Qk=max(qj,value.qf);
qy=value.qf>qj?1e9:0;
qG anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zp(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qc)return;
double qn=1e-13;
Sol qY;
zQ qk{};
auto consider=[&](zQ m){
Sol zG;
double d=test(m,qn,zG);
if(d>qn){
qn=d;
qk=m;
qY=zG;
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
Qk=max(qj,value.qf);
}
}
}
}
};
vector<int> outE[qw],inE[qw];
void QR(){
int z5=0;for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
pr=z5>=70*n&&n>50&&qz()<1.14;
if(pr&&!za&&qj>=z7.qf&&qj-z7.qf<=qj/82)
QX=clamp(.047*qj/(qj-z7.qf+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qf<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qG s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zM(zx[i],zx[j])>0;});
int loc[qw];
zy cum[qw];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zx[s[i]];}
static float ql[qw][qw];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zv-zq[i][j].qp/qm;
if(!za){
zy p=zx[i]+zx[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zM(zx[s[k]],p)>0) l=k+1;
else h=k;
}
zf d=zM(zx[s[a]],cum[l]-cum[a+1])+zM(cum[b]-cum[l],zx[s[b]]);
if(loc[i]>loc[j])d+=zM(zx[j],zx[i]);
z+=d*zn*.95*QX;
}
ql[i][j]=z;
}
if(pr){
QC([&](int i,int j){
return q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any()?0.:-double(ql[i][j]);},za?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zQ propose(const zL& qb){
int i=zp(n),j=0;
unsigned kind=zp(16);
if(kind<8){
int u=qb.qJ[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int zO=min(zp(wanted.size()),zp(wanted.size()));
j=qb.zN[wanted[zO]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zp(kind>=6?min(33,n):7);
if(zp(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zp(n);
else{
int qF=min(n,kind<11?13:49);
j=i+zp(2*qF+1)-qF;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z5=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zp(min(z5/2,8));
int right=zp(2)?left:1+zp(min(z5-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zp(min(z5-1,12));
int k=zp(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zL& r,double temp){
int i=zp(n);
int len=1;
if(zp(3)) len+=zp(min(n-i,zp(3)?4:14));
int e=i+len;
const qG& qJ=r.qJ;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qJ[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zN[p]<i) lo=max(lo,r.zN[p]+1);
for(int s:z4[u]) if(r.zN[s]>=e) hi=min(hi,r.zN[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qJ[i],y=qJ[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zS=[&](int a,int b){
return zq[a][b].qp*slope-zq[a][b].zv*rho;
};
auto insert=[&](int a,int b){
return zS(a,x)+zS(y,b)-zS(a,b);
};
zy load=r.q5[e]-r.q5[i];
double zc[qw];
zf spare=r.Qk-r.value.qf;
zc[i]=insert(r.at(i-1),r.at(e));
double qk=zc[i];
for(int j=i-1;j>=lo;--j){
int u=qJ[j];
if(Hi[u]<j+len){lo=j+1;break;}
zf qr=zM(r.q5[i]-r.q5[j],load);
zc[j]=qr<=spare?insert(r.at(j-1),u)-qr*zn:-1e80;
qk=max(qk,zc[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qJ[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zf qr=zM(load,r.q5[j+len]-r.q5[e]);
zc[j]=qr<=spare?insert(u,r.at(j+len))-qr*zn:-1e80;
qk=max(qk,zc[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zc[j]+9*temp>qk) sum+=exp((zc[j]-qk)/temp);
zc[j]=sum;
}
int j=lower_bound(zc+lo,zc+hi+1,z9()*sum)-zc;
if(j==i||j>hi)return;
zQ m=j<i?zQ{j,i,i,e}:zQ{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zD(qG a,qG b,bool qh,double qc){
if(a==b||qz()>=qc)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qw],ib[qw];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qR(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qw]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qc)return;
int q1=q0.size();
qd.clear();
for(auto Q8:qR){
int x=Q8.x,y=Q8.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zN=qh?n-1-k:k;
if(zN<Lo[u]||zN>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zy q6=zx[u];
if(qh) swap(q6.zC,q6.z1);
if(index[i]<q1){
index[i]=int(q0.size());
q0.push_back({q0[at].zC+q6.zC,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zC*q6.z1,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qd.empty())return;
qR.swap(qd);
}
zi(q0,qe,qc,qh);
}
void bridge(zL& r,double temp){
int k=zp(n),u=r.qJ[k];
bool qh=zp(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zp(adj.size()),zp(adj.size()))],j=r.zN[v];
if(qh) swap(k,j);
if(j==k+1)return;
zQ qk{};
Sol pick;
double zI=temp*log(z9());
auto qP=[&](zQ m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;qk=m;pick=val;}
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
if(qk.end) r.apply(qk,pick);
}
void Zc(zL& qV,double qc,int qo){
double begin=qz();
if(qc<=begin)return;
bool qX=!za&&z7.qf>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(za&&qi) heat*=.48;
if(!za&&qi&&!qo) heat=.094/n;
if(!qX&&!za&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qG checkpoint=qV.qJ;
qV.Qk=qX&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qX||za?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qX){
qG qa=ans;
zD(qa,qV.qJ,qo&1,min(qc,qz()+.006));
zD(checkpoint,qV.qJ,!(qo&1),min(qc,qz()+.006));
checkpoint=qV.qJ;
nextJoin+=.16;
}
qV.qy=5+200*t*t*t;
if(t>.83&&qV.value.qf>qj) qV=zL(ans);
if(t>.83) qV.Qk=qj;
if(!qX&&!za){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QV(qV,temp*.92);
}
for(int q6=0,zt=qX||za?1024:448;q6<zt;++q6){
zQ move=propose(qV);
if(!move.end)continue;
Sol qY;
double zu=temp*log(z9());
if(qV.test(move,zu,qY)>zu) qV.apply(move,qY);
}
}
}
qG Qp(qG ref,int qF,int qC,bool qN,double z1,
double bias,double qc,bool zV=false){
using zK=uint64_t;
if(qz()>=qc||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qw],rel[qw],Qd[qw];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qF,qN?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qF,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zq[v][u]:zq[u][v];
return n*(e.qp/qm-rho*e.zv);
};
double row[qw]={},col[qw]={};
for(int q6=0;q6<4&&bias>0;++q6){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qF-1);
int right=a==n?n:min(n,loc[a]+2*qF+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q6&1)?b:a,v=(q6&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qN?q4[v][u]:q4[u][v]))continue;
double z=worth(u,v)-((q6&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q6&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q3((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q3[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zg{int u,ze;};
struct End{double qD;int u,ze;};
struct Group{zK qE;End qk,qv;};
vector<Zg> history;
history.reserve(2*qC*n);
vector<Group> qs,qd;
const End empty{-1e80,n,-1};
qs.push_back({(zK(1)<<qF)-1,{0,n,-1},empty});
int size=1;
while (size<qC*(4*qF+8)) size*=2;
vector<int> Q0(size,-1),qB(size,-1);
vector<zK> keys(size);
qd.reserve(qC*(qF+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zX;
int Qe=0;
if(zV){
q0.reserve(n*qC+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qC*4));
list.reserve(qC*(qF+2));
zX.resize(qC*(qF+2)+1);
}
const double Zf=(qN?-1.:1.)*n*z1*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qc)return{};
int left=k-qF,right=min(n-1,k+qF);
zK need[64]={},zm[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zm[max(0,Qd[u]-k)]|=zK(1)<<p;
for(int a:(qN?z4[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qF;++d) zm[d]|=zm[d-1];
qd.clear();
list.clear();
for(const Group& g:qs){
zK z3=full&~g.qE;
zK qx=z3&released;
if(!(g.qE&1)) qx&=1;
for(int d=0;d<qF&&qx;++d){
zK Ql=z3&zm[d];
if(__builtin_popcountll(Ql)>=d+1){qx&=Ql;break;}
}
if(!qx)continue;
const double* a=&q3[g.qk.u*(n+1)];
const double* b=&q3[g.qv.u*(n+1)];
zy crossed;
while (qx){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zK bit=zK(1)<<p;
z3^=bit;
if(qx&bit){
qx^=bit;
if(!(need[p]&~g.qE)){
double s=g.qk.qD+a[u],t=g.qv.qD+b[u];
double value=max(s,t)-Zf*zM(crossed,zx[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qk.ze:g.qv.ze};
zK zd=(g.qE|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qB[h]==k&&qd[Q0[h]].qE!=zd) h=(h+1)&(size-1);
if(qB[h]!=k){
qB[h]=k;
keys[h]=zd;
Q0[h]=int(qd.size());
qd.push_back({zd,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qD>e.qk.qD){e.qv=e.qk;e.qk=end;}
else if(end.qD>e.qv.qD) e.qv=end;
}
if(zV) list.push_back({Qe+int(&g-qs.data()),u,Q0[h]});
}
}
crossed=crossed+zx[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qC){
nth_element(qd.begin(),qd.begin()+qC,qd.end(),
[](const Group& a,const Group& b){return a.qk.qD>b.qk.qD;});
if(zV){
zK Qf=(zK(1)<<qF)-1;
for(int i=qC;i<int(qd.size());++i) if(qd[i].qE==Qf){
swap(qd[i],qd[qC-1]);
break;
}
}
qd.resize(qC);
}
if(zV){
int q1=q0.size();
q0.resize(q1+qd.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qE;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qB[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qB[h]!=k)return{};
zX[Q0[h]]=q1+i;
}
int it=0;
for(int j=Qe;j<q1;++j){
Node& qI=q0[j];
qI.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.zd];
if(to<0)continue;
int u=x.u;
zy q6=zx[u];
if(qN) swap(q6.zC,q6.z1);
q0[to].zC=qI.zC+q6.zC;
qe.push_back({u,to,qI.zC*q6.z1,0});
}
qI.end=qe.size();
}
Qe=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.ze});
e.ze=int(history.size())-1;
};
save(g.qk);
if(g.qv.qD>-1e75) save(g.qv);
}
qs.swap(qd);
}
qG qb;
for(int i=qs[0].qk.ze;i>=0;i=history[i].ze) qb.push_back(history[i].u);
if(!qN) reverse(qb.begin(),qb.end());
qO(qb);
if(zV&&qz()<qc) zi(q0,qe,qc,qN);
return qb;
}
void bandSearch(qG zg,int w,double qc){
if(qz()>=qc||zg.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qw],qK[qw];
for(int k=0;k<n;++k) where[zg[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zg[j];
int qE=0;
for(int p:pre[u]) if(where[p]>=left) qE|=1<<(where[p]-left);
qK[j-left]=qE;
}
int nextLayer=q0.size();
qd.clear();
unsigned qx=0;
for(int i=max(0,left);i<=right;++i){
int u=zg[i];
if(Lo[u]<=k&&k<=Hi[u]) qx|=1u<<(i-left);
}
for(int qE:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zf zC=q0[id].zC;
unsigned q2=(qE&1)?qx&~qE:qx&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qK[j]&~qE)continue;
int u=zg[left+j],zd=(qE|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=q0.size();
q0.push_back({zC+zx[u].zC,INF,0,0});
qd.push_back(zd);
}
qe.push_back({u,lookup[zd],zC*zx[u].z1,0});
}
q0[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zi(q0,qe,qc);
}
void remix(const qG& qb,double qc,int Qu){
qG zh[2];
int run=1+zp(6),QS=0;
for(int u:qb){
if(!zp(run)) QS^=1;
zh[QS].push_back(u);
}
Qq(zh[0],zh[1],qc,Qu);
}
void rescue(double qc){
for(int k=0;k<90&&qz()<qc&&qa.qf>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z4;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zp(i+1)]);
}
qG qb=contract(cover(back),back,unique);
qO(qb);
if(qa.qf>qj) qO(qW(qb,back,0));
}
for(int it=0;qa.qf>qj&&qz()<qc;++it){
if(!q8.empty()){
zL work(q8);
work.z0(min(qc,qz()+.08),12);
if(qa.qf>qj) bandSearch(q8,4,qc);
if(qa.qf>qj&&qz()<qc)
Qp(q8,14+it%3*5,160,it%2,1e11,0.,min(qc,qz()+.25),true);
if(qa.qf<=qj)return;
for(int t=0;t<4&&qz()<qc;++t) remix(q8,qc,0);
}
if(qa.qf<=qj)return;
qG qu(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z4[u]:pre[u];
if(!q2.empty()) qu[u]=q2[zp(q2.size())];
}
qG qb=contract(qu,back,unique);
qO(qb);
for(int dir=0;dir<2;++dir){
qG qY=qW(qb,dir,0);
qO(qY);
if(qa.qf<=qj)return;
if(!qY.empty()&&qz()<qc){
zL repair(qY);
repair.z0(min(qc,qz()+.04),8);
}
}
}
}
qG bundles(const qG& Qf,double jitter,bool inverse){
struct Block{
qG qb;
int rel,Qd;
double center;
bitset<qw> in,qT,qd;
};
vector<Block> q9(n);
int zW[qw],Qr[qw];
for(int k=0;k<n;++k){
int u=Qf[k];
zW[u]=u;
Qr[u]=k;
auto& b=q9[u];
b.qb={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qT=q4[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zq[u][v].qp/max(1.,Q+88000.*(n-1))-zq[u][v].zv*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qD=Qs(u,v);
double row=out[0]==v&&out.size()>1?Qs(u,out[1]):Qs(u,out[0]);
double col=in[0]==u&&in.size()>1?Qs(in[1],v):Qs(in[0],v);
double zA=qD-.5*(row+col);
double zH=zA+.27*qD+jitter*(z9()-.5);
zH-=.12*abs(Qr[u]-Qr[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zW[u],b=zW[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qb.size(),sz=len+y.qb.size();
if(sz>30||x.qb.back()!=u||y.qb.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z4=(x.qd|y.qd)&~all;
if((pre&z4).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z4.count())});
if(lo>hi)continue;
for(int z:y.qb) zW[z]=a;
x.qb.insert(x.qb.end(),y.qb.begin(),y.qb.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qT=pre;x.qd=z4;
x.center+=y.center;
y.qb.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qb.empty())continue;
double k=b.center/b.qb.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qb.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qG hint;
for(auto [t,a]:sorted){
auto& qb=q9[a].qb;
hint.insert(hint.end(),qb.begin(),qb.end());
}
return qW(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qw][qw];
static int qB=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qw]={},in[qw]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qp*denom-z.zv*rho;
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
int z5=0; for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
bool narrow=z5<n*100;
double qm=heat/n;
int Qb[qw]={},Ze=0;
qG qs=ans;
double qT=qa.qZ();
static float qr[qw][qw];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qw][qw];
vector<pair<int,int>> touched;
auto zt=[&](const qG& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qs[k-1],v=qs[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zY=0,q7=6;
zL zP(ans);
double QE=0;
while(qz()<stop){
double rent=0;
if(QX>1){
qT=zP.value.qZ()-QE;
rent=(QX-1)*zn*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zL r=zP;
double z2=QE,zU=0;
qG branch;
double zB=-1e90;
double zz=qa.qZ();
++tries;++qB;
int op=0;
double ticket=z9()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zp(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zp(2);
double zs=qm*(.3+z9())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zp(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zN[list[zp(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zp(n+1-l);
if(zp(2))cut+=l;
}
for(int z=op==1?2+zp(14):0;z>0;--z){
int k=1+zp(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qj+qj/800;
r.qy=3;
if(QX>1||(!narrow&&zp(8))){
struct Zb{
zL r;
int Ql;
double qy;
};
struct Pick{
zQ m;Sol v;
int qd,who,u,vv;
double qD,tax;
};
vector<Zb> qR,QF;
qR.reserve(10);QF.reserve(10);
qR.push_back({zP,cut,QE});
double QW=.81+.14*z9();
int Qj=4+zp(4);
static int Qc[qw][qw];
for(int z=0;z<min(Qx,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qR.size());j++){
auto& qI=qR[j];auto& p=qI.r;
int k=qI.Ql;
Qc[p.at(k-1)][p.at(k)]=qB;
double zg=p.value.qZ()-qI.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qJ[a]]||Lo[p.qJ[b]]>a)return;
int l=p.at(a-1),x=p.qJ[a],m=p.qJ[b-1],y=p.qJ[b],h=p.qJ[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qB)return;
zf Qg=mode==0?0:zM(p.q5[b]-p.q5[a],p.q5[d]-p.q5[b]);
if(mode&&p.value.qf+Qg>qj)return;
double q=zg+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qg*zn;
double val=q+QW*loss(u,v)-rent*(p.value.qf+Qg-zP.value.qf);
if(val+.3*zs<=qn)return;
val+=.3*zs*z9();
if(val<=qn)return;
int zN=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zN=r;break;}
if(zN<num&&val<=top[zN].qD)return;
zQ mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qf+Qg,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qI.qy+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zN==num)num=min(num+1,Qj);
while(zN&&top[zN-1].qD<val){top[zN]=top[zN-1];zN--;}
top[zN]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qD;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qw> F,G;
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
add(p.zN[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qJ[k]]){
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
for(int u:outE[p.qJ[k-1]]){
int i=p.zN[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qJ[k]]){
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
if(za)enumerate(integral_constant<int,0>{});
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QF.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QF.push_back({qR[p.who].r,p.qd,p.tax});
auto& row=QF.back().r;
row.apply(p.m,p.v);
double qD=p.v.qZ()-p.tax-rent*(p.v.qf-zP.value.qf);
if(qD>max(zB,qT-.16/n)){zB=qD;branch=row.qJ;zU=p.tax;}
}
if(qa.qZ()>zz+1e-12)break;
qR.swap(QF);
}
}else
for(int t=0;t<Qx&&qz()<stop;t++){
zQ qk{};
Sol qY;
double high=-1e9,zu=-(t?.62:.48)/n;
int qd=-1;
double ze=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zQ QU{};
double bias=.019/n;
auto qP=[&](zQ m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qB||ban[y][q]==qB)return;
double zA=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zA+=qr[z][x]-qr[y][u];
else zA+=qr[z][r.qJ[b]]+qr[r.qJ[c-1]][x]-qr[y][r.qJ[b]]-qr[r.qJ[c-1]][u];
zy X=r.q5[b]-r.q5[a],Y=r.q5[c]-r.q5[b],Z=r.q5[d]-r.q5[c];
zf dc=zM(X,Y+Z)+zM(Y,Z);
zf qf=r.value.qf+dc;
if(qf>r.Qk)return;
double qp=zA-zn*(dc+3*(max(0LL,qf-qj)-max(0LL,r.value.qf-qj)));
if(qp<=zu)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qB)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qJ[b]]==qB||ban[r.qJ[c-1]][x]==qB)return;
check(z,r.qJ[b],a+d-c);check(r.qJ[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zs*z9();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>ze){
third=qv;qv=ze;ze=ql;QU=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zp(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qb[i]==Ze)return;
Qb[i]=Ze;ze=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qJ[a],y=r.qJ[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qJ[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qJ[a-k]]<b-k)break;
qP({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qJ[a+k]]>a)continue;
qP({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qJ[b-k-1]]<b-1)continue;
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
if(ze>-1e8){
double merit=ze+min(bias,.23*(ze-qv+(close?0:ze-third)));
if(merit>high){
high=merit;qk=QU;qY=ins;qd=send;
zu=max(zu,high-bias-floorGap*credit-zs);
}
}
};
++Ze;
int rad=narrow?17:close?7:zp(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qJ[cut-1]]){scan(r.zN[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qJ[cut]]){scan(r.zN[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q7,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qB;
auto [a,b,c,d]=qk;
auto qy=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z2-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(qk,qY);
z2+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.qZ()>zz+1e-12){break;}
if(t>=1&&r.value.qf<=qj&&r.value.qZ()-z2>zB&&r.value.qZ()-z2>qT-.175/n){
zB=r.value.qZ()-z2;zU=z2;branch=r.qJ;
}
if(r.value.qZ()<zz-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zD(ans,r.qJ,zp(2),stop);
if(n>=32&&tries%131==41&&qz()+.019<stop){
auto triangles=[&](){
struct T{int a,b,c,dir;double qD,zO;};
vector<T> pool;
int adj[qw][12],qt[qw]={};
double old[qw];
for(int i=0;i<=n;i++){
int x=zP.at(i-1),y=zP.at(i);
old[i]=w(x,y);
auto add=[&](int j){
if(j<0||j>n||abs(j-i)<2||qt[i]>=11)return;
for(int z=0;z<qt[i];z++)if(adj[i][z]==j)return;
adj[i][qt[i]++]=j;
};
if(i)for(int u:outE[x]){add(zP.zN[u]);if(qt[i]>=7)break;}
add(i-2);add(i+2);add(i-3-zp(9));add(i+3+zp(9));
}
auto qp=[&](int i,int j){return w(zP.at(i-1),zP.at(j))-old[i];};
for(int i=0;i<=n;i++)for(int x=0;x<qt[i];x++){
int j=adj[i][x];double q=qp(i,j);
for(int y=0;y<qt[j];y++){
int k=adj[j][y];if(abs(k-i)<2)continue;
int a=min({i,j,k}),c=max({i,j,k}),b=i+j+k-a-c;
if(c-a>=n)continue;
bool Q4=i==a?j==b:i==b?j==c:j==a;
double s=q+qp(j,k)+qp(k,i);
if(s<-.65/n)continue;
double Zi=s-(za?.051:.19)*(c-a)/(n*double(n));
pool.push_back({a,b,c,Q4?2:4,s,Zi});
}
}
if(pool.size()<2)return;
sort(pool.begin(),pool.end(),[](auto&a,auto&b){return a.zO>b.zO;});
vector<T> list;
unordered_set<uint32_t> Qb;
for(auto &q:pool){
if(!Qb.emplace((((q.a*512+q.b)*512+q.c)<<1)+(q.dir==2)).second)continue;
list.push_back(q);if(list.size()>=475)break;
}
double QB=-.11/n;
for(int i=0;i<int(list.size());i++){
if((i&7)==0&&qz()+.002>=stop)return;
for(int j=0;j<i;j++){
auto &x=list[i].a<list[j].a?list[i]:list[j];
auto &y=list[i].a<list[j].a?list[j]:list[i];
if(x.dir==2&&y.dir==2)continue;
if(x.b<=y.a||x.c<=y.b||x.a>=y.a||x.b>=y.b||x.c>=y.c)continue;
double sum=x.qD+y.qD;if(za&&sum<QB-1.e-7)continue;
int p[7]={x.a,y.a,x.b,y.b,x.c,y.c,n},qS[6],u=0;
for(int k=0;k<6;k++){
if(u==6)return;
u=(u+(u&1?y.dir:x.dir))%6;qS[k]=u++;
}
if(u!=6)continue;
zf qA=0;
if(!za){
zy a[6];for(int k=0;k<6;k++)a[k]=zP.q5[p[k+1]]-zP.q5[p[k]];
for(int k=0;k<6;k++)for(int l=0;l<k;l++)if(qS[l]>qS[k])qA+=zM(a[qS[k]],a[qS[l]]);
if(zP.value.qf+qA>qj)continue;
}
sum-=qA*zn;if(sum<QB-1.e-7)continue;
qG qb;qb.reserve(n);qb.insert(qb.end(),qs.begin(),qs.begin()+p[0]);
for(int r:qS)qb.insert(qb.end(),qs.begin()+p[r],qs.begin()+p[r+1]);
Sol v=eval(qb);
if(v.qf<=qj){
double Qv=v.qZ()-zP.value.qZ();
if(Qv>QB){
QB=Qv;qO(qb);
double tax=zt(qb),inc=v.qZ()-tax-rent*(v.qf-zP.value.qf);
if(inc>zB){branch=qb;zB=inc;zU=tax;}
}
}
}
}
};
triangles();
}
bool win=qa.qZ()>zz+1e-12;
if(win){zY=0;q7=max(6,q7-2);}
else if(++zY%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zB>qT?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qs=ans;zP=zL(ans);QE=zt(ans);qT=qa.qZ()-QE;
}else if(zB+zU>zz-.86/n&&zB>qT+drift*log(z9())){
qs=move(branch);qT=zB;QE=zU;zP=zL(qs);
}
if(zY&&zY%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zp(n-1),u=qs[j-1],v=qs[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QE=zt(qs);qT=zP.value.qZ()-QE;
}
}
reset();
}
void search(){
if(QJ()){Qn=true;return;}
const double hard=zI-.015;
double qg=min(hard,max(qz()+.75,zI*.35));
if(!qi) QD(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qg=hard-.02;
if(range>=n*95&&(qi||za))qg=min(qg,qz()+.61);
if(qa.qf>qj) rescue(hard);
if(qa.qf>qj||qz()>=qg)return;
QR();
if(qi){
qO(matching(max(1.,Q+91000.*(n-1)),0.,0.,qg*.28));
if(za){
for(int t=0;t<3&&!Qn&&qz()<qg*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qO(matching(denom,0.,0.,min(qg*.30,qz()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qn)return;
zL Zd(ans);
Zd.z0(min(qg,qz()+.14),16);
if(za&&qi) zJ(min(qg,qz()+.65));
int z5=0;
for(int u=0;u<n;++u) z5+=Hi[u]-Lo[u];
bool zB=!qi&&z5<75*n;
qG Qi=q8;
if(!qi&&z7.qf<qj-qj/200){
for(int q6=0;q6<4&&qz()<qg*.13;++q6){
qG qb=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qb).qf>qj)continue;
zL zw(qb);
qO(qb);
zw.z0(min(qg,qz()+.023),5);
zD(ans,zw.qJ,q6%2,min(qg,qz()+.012));
}
}
double QY=qa.qZ();
int zY=0;
for(int qo=0;qz()<qg;++qo){
if(qa.qZ()>QY+1e-8){QY=qa.qZ();zY=0;}
else ++zY;
if(zY>=5&&qz()>.94&&(n<=68||z5<=9*n))break;
bool qX=!za&&z7.qf>=qj-qj/200;
if(zB&&!qX&&qz()<qg){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qG zw=Qp(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qg,qz()+.50),true);
if(eval(zw).qf<=qj){
zL tune(zw);
tune.z0(min(qg,qz()+.03),5);
}
}
if(!qi&&qz()<qg){
int w=qX?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qg,qz()+(qX?.25:.12)));
}
if(qX&&!qi&&qz()<qg){
int qF=qo%3==0?14:qo%3==1?21:10;
int qC=min(520,106000/n);
Qp(qo%3==0?q8:ans,qF,qC,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qg,qz()+.49),true);
}
if(qo&&!qi){
double qc=min(qg,qz()+.035);
for(int k=0;k<3&&qz()<qc;++k) remix(ans,qc,qX?10:2);
}
if(za&&qi&&qo) zJ(min(qg,qz()+.15));
qG old=ans;
qG qb=ans;
if(qo%4==2&&(qX||qi||qo>4)){
qG qv=(!qX&&!qi)?
bundles(q8,.1,zp(2)):qW(q8,zp(2),.6+z9()*2.);
Sol v=eval(qv);
if(v.qf<=qj){
qO(qv);
qb=move(qv);
} else if(qX) qb=q8;
}
if(qo&&qi&&qo%3==1){
qG qv=matching(max(1,Q+qa.qe.qp),za?0.:5.,.02*z9(),min(qg,qz()+.12));
if(eval(qv).qf<=qj){
qO(qv);
qb=move(qv);
}
}
zL work(move(qb));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!za&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qi) slice*=.45;
if(zB&&!qX) slice*=.68;
double reserve=qi?0.:.10;
Zc(work,min(qg-reserve,qz()+slice),qo);
if(!qi&&qz()<qg){
double qc=min(qg,qz()+.050);
zD(ans,work.qJ,qo&1,qc);
zD(ans,Qi,!(qo&1),qc);
zD(ans,old,qo&1,qc);
Qi=work.qJ;
}
if(qz()>=qg-reserve-.001&&reserve>0){
bandSearch(ans,4,qg);
break;
}
zL polish(ans);
polish.z0(min(qg,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qf<=qj)Zh(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
