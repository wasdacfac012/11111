#include <bits/stdc++.h>
using namespace std;
namespace routing{
using ze = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qz = 501;
constexpr ze INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zL = 4.30;
double qt(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zn(int count){ return (uint64_t(rng())*count)>>32; }
double z9(){ return (rng()+0.5)/4294967296.; }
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
ze qU(bool QN=false){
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
} zs;
struct Link{
int qp=0,zy=0;
Link operator+(Link b) const{ return{qp+b.qp,zy+b.zy}; }
Link operator-(Link b) const{ return{qp-b.qp,zy-b.zy}; }
};
struct zE{
ze zD=0,zZ=0;
zE operator+(zE b) const{ return{zD+b.zD,zZ+b.zZ}; }
zE operator-(zE b) const{ return{zD-b.zD,zZ-b.zZ}; }
};
ze zP(zE a,zE b){ return b.zD*a.zZ-a.zD*b.zZ; }
int n,Q,Lo[qz],Hi[qz];
ze qk,zi;
double zr;
zE zx[qz];
Link zb[qz][qz];
qE pre[qz],z2[qz],topo;
bitset<qz> q3[qz],succs[qz];
bool qg=true,zm=true;
struct Sol{
ze qh=INF;
Link qe;
double q0() const{
return log(max(1e-100,double(Q+qe.qp))) - qh*zr - qe.zy*rho;
}
bool beats(const Sol& qu) const{
if(qh==INF)return false;
if(qh>qk||qu.qh>qk)return qh<qu.qh;
return q0()>qu.q0()+1e-13;
}
};
Sol qa,z5;
qE ans,q7;
bool readProblem(){
n=zs.qU();
if(n<1||n>=qz)return false;
ze Q6=zs.qU();
qk=zs.qU();
zr=1./qk;
for(int i=0;i<n;++i){
Q+=zs.qU(true);
zx[i]={zs.qU(),zs.qU()};
zi+=Q6*zx[i].zZ+zs.qU()*zx[i].zD;
if(zP(zx[i],zx[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zb[i][j].qp=zs.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zb[i][j].zy=zs.qU(true);
int m=zs.qU();
qg=(m==0);
while (m--){
int u=zs.qU()-1,v=zs.qU()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zs.qU()-1;
Hi[u]=zs.qU()-1;
qg &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:z2[u]){
q3[v]|=q3[u];
q3[v].set(u);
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
Sol eval(const qE& qb){
if(int(qb.size())!=n)return{};
Sol value{zi,{}};
ze context=0;
bitset<qz> Qi;
int q9=n;
for(int k=0;k<n;++k){
int u=qb[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qh+=context*zx[u].zZ;
context+=zx[u].zD;
value.qe=value.qe+zb[q9][u];
q9=u;
}
return value;
}
void qO(const qE& qb){
Sol v=eval(qb);
if(v.qh<z5.qh){
z5=v;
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
vector<int> qI(n),qv(n),q6(all+1);
vector<ze> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q6[qC]=q6[qC&(qC-1)]+zx[__builtin_ctz(qC)].zD;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qv[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q6[qC]*zx[u].zZ);
}
}
qE zB;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qd=qC|(1<<u);
if(!(qI[u]&~qC)&&tail[qC]==tail[qd]+q6[qC]*zx[u].zZ){
zB.push_back(u);
qC=qd;
break;
}
}
}
qO(zB);
if(n>11)return false;
zB.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qT)->void{
if((++calls&4095)==0&&qt()>zL*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qO(zB);
return;
}
for(int s=qv[zB.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
ze qh=cur.qh+q6[z4]*zx[u].zZ;
if(qI[u]&~z4||qh+tail[qd]>qk)continue;
zB.push_back(u);
visit(visit,qd,{qh,cur.qe+zb[qT][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qW(const qE& hint,bool qi,double focus){
vector<int> Qd(n),rel(n),QF(n),qR(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qi?n-1-k:k;
rel[u]=qi?n-1-Hi[u]:Lo[u];
Qd[u]=qi?n-1-Lo[u]:Hi[u];
++QF[Qd[u]];
qR[u]=(qi?z2[u]:pre[u]).size();
}
for(int i=0,zC=0;i<n;++i){
zC+=QF[i];
QF[i]=i+1-zC;
}
qE result;
int q9=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qj=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||Qd[u]>bound)continue;
Link zR=qi?zb[u][q9]:zb[q9][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qp/qm-rho*zR.zy)+.04*z9());
if(bid>qj){qj=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qi?pre[pick]:z2[pick])) --qR[v];
for(int j=i+1;j<Qd[pick];++j) --QF[j];
result.push_back(pick);
q9=pick;
}
if(qi) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qi=false){
qE qs(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qx)->bool{
for(int v:(qi?pre[u]:z2[u])) if(Qc[v]!=qx){
Qc[v]=qx;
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
qE contract(qE qs,bool qi,bool& unique){
vector<zE> size(zx,zx+n);
vector<qE> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qE qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
ze zA=u<0?0:zP(size[u],size[v]);
if(u<0||(qi?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qV:q8[qs[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qi) reverse(qV.begin(),qV.end());
return qV;
}
void Qq(const qE& a,const qE& b,double zl,int Qu){
if(a.empty()||b.empty()||qt()>=zl)return;
const qE* zg[2]={&a,&b};
int QS[qz],where[qz],qI[qz]={};
int count[2]={int(a.size()),int(b.size())};
ze zD[2][qz]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zg[s])[j];
QS[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zx[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zC=(count[0]+1)*stride;
struct Step{ ze qA; int u,to; };
struct Cell{
ze low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(zC);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zM=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zg[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qI[u]>zM-index||grid[to].low==INF)continue;
ze qr=zx[u].zZ*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qR++]={qr,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qA-=state.low;
}
}
if(grid[0].low==INF)return;
ze Qv=qk-zi-grid[0].low;
qE qb;
for(int at=0;at!=zC-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qA!=0];
qb.push_back(move.u);
at=move.to;
}
qO(qb);
if(Qv<0)return;
vector<array<double,2>> value(zC);
double zJ=1,low=1,high=0;
for(int it=0;it<Qu&&qt()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zR=[&](int u,int v){ return zb[u][v].qp/qm-zb[u][v].zy*rho; };
for(int at=zC-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qR ? -1e100:0.;
for(int h=0;h<zc.qR;++h)
future=max(future,zR(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qA*zr;
}
}
int q9=n;
ze qL=Qv;
qb.clear();
bool constrained=false;
for(int at=0;at!=zC-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zR(q9,cell.move[1].u)>value[at][0]+zR(q9,cell.move[0].u);
if(cell.move[k].qA>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qA;
q9=x.u;
qb.push_back(q9);
at=x.to;
}
qO(qb);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qe.qp==qm)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zo,const qE& qd){
int a[3][qz],l[3]={},id[qz],at[qz],need[qz][3]={};
ze sum[3][qz]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zx[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zZ=1;
for(int pass=0;pass<9&&qt()<zL*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qt()>zL*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
ze t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qj=dp[z%M][i];qj=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zb[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zy*rho;
if(d>qj){qj=d;from[z][i]=j;}
}
qj-=(t-zx[u].zD)*zx[u].zZ*zr*zZ;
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
Sol r=eval(q);qO(q);
if(r.qh>qk){zZ*=10;continue;}
if(zZ>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qz],QX=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double q9){
double QZ[2][qz]={};
for(int h=0;h<Qu&&qt()<q9;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qj[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QZ[1-a][j];
if(q<=qj[9])continue;
int k=9;
while(k&&q>qj[k-1])qj[k]=qj[k-1],k--;
qj[k]=q;
}
double v=qj[9];
for(int k=8;k>=0;k--)v+=(qj[k]-v)*Qx;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qJ,QZ,sizeof QZ);
}
void braid(qE zo,const qE& qd,int qy,double zZ,double qc,bool rev,double Q4){
int m=zo.size();
if(m<2||m>96||qt()>=qc)return;
int nx[qz],id[qz],Qd[qz],Qo[qz],Qt[qz]={};
qE zg[96];
zE suf[qz];
for(int i=0;i<m;i++){
auto& l=zg[i];
for(int u=zo[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q9=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q9;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zE a=zx[u];if(rev)swap(a.zZ,a.zD);
suf[u]=suf[q9]+a;Qt[u]=Qt[q9]+1;q9=u;
}
}
static ze D[qz][qz],qA[qz][qz];
static double link[qz][qz];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
ze zf=zi;
for(int i=0;i<m;i++)for(int u:zg[i]){
zf+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].zZ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qo[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].zZ;
};
ze x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qA[u][v]=x-z;qA[v][u]=y-z;
}
zf+=D[zg[i][0]][zg[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zb[v][u]:zb[u][v];
link[u][v]=e.qp/qm-e.zy*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qo[i]+1>Qd[j]||Qo[j]>Qd[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qz][qz],Z[qz][qz],P[qz][qz];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qA[x][y]*zr*n*zZ;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||Qo[p]+1>Qd[q]||Qo[q]>Qd[p]+1)return -1e7;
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
struct End{double val;int qT,q9;ze qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qy*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qz[i]=zg[i][0];
vector<State> qS(1,first),zS;
int size=1;while(size<2*m*qy)size*=2;
vector<int> qx(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qy);
uint64_t QO[qz],zp=67438199;
for(int i=0;i<n;i++){zp^=zp<<13;zp^=zp>>7;zp^=zp<<17;QO[i]=zp;}
double Ze=zZ*zr;
double bias[qz];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q4/n;
for(int k=0;k<n;k++){
if(qt()>qc)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qz;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qg!=-1||Qd[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
ze c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qA[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qk?p.top.val+link[p.top.q9][u]:-1e90;
double y=p.alt.qr+c<=qk?p.alt.val+link[p.alt.q9][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qT,u,q.qr+c};
uint64_t key=p.key^QO[u];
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
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qS[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->q9});e->qT=hist.size()-1;
}
}
qS.swap(zS);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qE qb;
for(int k=e.qT;k>=0;k=hist[k].qT)qb.push_back(hist[k].u);
if(!rev)reverse(qb.begin(),qb.end());
qO(qb);
}
}
bool QI(){
qE ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qO(qW(ql,false,0));
qO(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qh<=qk;
if(smallProblem())return true;
qE qs=cover();
qE qd(n,-1),zo;
for(int u=0;u<n;++u){
if(qs[u]<0) zo.push_back(u);
else qd[qs[u]]=u;
}
if(zo.size()==1)return qa.qh<=qk;
if(zo.size()==3&&weave(zo,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zo.size();
int qy=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qt()<1.6;z++){
braid(zo,qd,z?qy:qy/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qE zg[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qd[u]) zg[s].push_back(u);
Qq(zg[0],zg[1],min(zL*.65,qt()+.25),22);
}
if(zm)return false;
qE z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qt()<zL*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?z2[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qE qb=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qb[i]]=i;
Sol v=eval(qb);
qO(qb);
if(v.qh==qk&&unique)return true;
if(v.qh>qk){
qO(qW(qb,back,0));
qO(qW(qb,!back,0));
}
if(qa.qh<=qk&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zP(zx[x],zx[y])>0;});
qO(qW(ql,false,0));
qO(qW(ql,true,0));
return false;
}
bool Qn=false;
qE matching(double qm,double zZ,double noise,double qc,const vector<qE>& pieces={}){
const bool q2=!pieces.empty();
int m=q2?int(pieces.size()):n+1;
auto expand=[&](const qE& qd){
qE qb;
qb.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q2) qb.push_back(u);
else qb.insert(qb.end(),pieces[u].begin(),pieces[u].end());
}
return qb;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q2){
Link e=zb[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zy-e.qp/qm;
continue;
}
double w=rho*zb[u][v].zy-zb[u][v].qp/qm;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zZ*max(0LL,-zP(zx[u],zx[v]))*zr;
}
qr(u,v)=w+noise*z9()/n;
}
vector<int> zV(m,-1),qd(m,-1),qT(m);
vector<double> zj(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zw=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zH=-1;
double QK=0;
while (u!=-1){
double zf=u==QH?0:QK-qr(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qT[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zV[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zw+1e-12)return false;
QK=qF[v];
done[v]=1;
zH=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qF[j]-QK;
while (zH>=0){
u=qT[zH];
zV[zH]=u;
swap(qd[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qt()>=qc)return{};
if(!augment(row))return{};
}
if(zm&&zZ==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q2) for(auto& qb:pieces) for(int i=1;i<int(qb.size());++i){
Link e=zb[qb[i-1]][qb[i]];
internal+=rho*e.zy-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qw)->void{
if(qt()>=qc||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q3=log(qm)-1.+Q/qm-sum-z5.qh*zr;
if(Q3<=qa.q0()+1e-12)return;
vector<int> cycle;
bitset<qz> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qi[u];u=qd[u]){
Qi.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qO(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zj;
int QN=0;
for(int u:cycle){
if(qt()>=qc||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zw=qr(u,v)-zj[v]+Q3-qa.q0();
if(augment(u,zw)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zj=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q2&&leafBound<=qa.q0()+1e-11)
Qn=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z6(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(z6[i]<0){
for(int j=i;z6[j]<0;j=qd[j]) z6[j]=zk;
++zk;
}
priority_queue<Join> Q5;
auto qP=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q5.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zk>1){
if(qt()>=qc||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qP(u,i);qP(v,i); }
}
return expand(qd);
}
void zN(double qc){
if(n<12)return;
vector<double> z8(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qt()<qc;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zn(min(n,120)));
int center=zn(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zb[u][v].qp/qm-rho*zb[u][v].zy);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z9();
switch (iter%4){
case 0: z+=3.*zR(u,v);break;
case 1: z-=2.*max({zR(u,pivot),zR(pivot,u),zR(v,pivot),zR(pivot,v)});break;
case 2: z+=zR(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z8[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z8[a]<z8[b];});
bitset<qz> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qO(matching(qm,0.,0.,min(qc,qt()+.014),QP));
}
}
struct Node{
ze zD,zX;
int begin,end;
};
struct Edge{
int u,to;
ze qA;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qh<=qk&&upperLog<=qa.q0()+1e-11;
}
void zh(vector<Node>& qY,vector<Edge>& qe,double qc,bool qM=false,bool full=false){
auto QM=[&](const qE& zB,ze=INF){
if(qM) qO(qE(zB.rbegin(),zB.rend()));
else qO(zB);
};
int end=qY.size()-1;
qY[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qG=qY[i];
int qO=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qe[j];
if(qY[x.to].zX==INF)continue;
x.qA+=qY[x.to].zX;
qG.zX=min(qG.zX,x.qA);
qe[qO++]=x;
}
qG.end=qO;
for(int j=qG.begin;j<qG.end;++j) qe[j].qA-=qG.zX;
}
if(qY[0].zX>=INF)return;
const ze Qk=qk-zi-qY[0].zX;
qE qb;
qb.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qA) ++e;
qb.push_back(qe[e].u);
i=qe[e].to;
}
QM(qb,qk-Qk);
if(Qk<0)return;
vector<ze> QG(qY.size(),INF);
QG[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qG=qY[i];
int begin=qG.begin;
qG.begin=z4;
if(QG[i]<=Qk) for(int j=begin;j<qG.end;++j){
Edge x=qe[j];
ze qr=QG[i]+x.qA;
if(qr>Qk)continue;
QG[x.to]=min(QG[x.to],qr);
qe[z4++]=x;
}
qG.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
ze lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zG=[&](int u,int v){
if(qM) swap(u,v);
return zb[u][v].qp/qm-rho*zb[u][v].zy;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qt()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qt()>=qc)return;
const auto& qG=qY[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qe[j];
const auto& dest=qY[x.to];
double qj=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qj=max(qj,qe[p].value+zG(x.u,qe[p].u));
x.value=qj-lambda*zr*x.qA;
}
}
lambdaUsed=lambda;
int prevJob=n;
ze zQ=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qG=qY[i];
int Qm=qG.begin;
double qj=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zG(prevJob,qe[p].u);
if(d>qj){qj=d;Qm=p;}
}
const auto& x=qe[Qm];
zQ+=x.qA;
qp+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
ze left=Qk;
qb.clear();
int q9=n;
for(int i=0;i!=end;){
const Node& qG=qY[i];
int Qm=-1;
double qj=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zG(q9,qe[p].u);
if(d>qj&&qe[p].qA<=left){
qj=d;
Qm=p;
}
}
auto& x=qe[Qm];
qb.push_back(x.u);
left-=x.qA;
q9=x.u;
i=x.to;
}
QM(qb,qk-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zr*(double(Qk)-qk-lambda*zQ+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qk&&(lambda==1||zQ==Qk) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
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
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qt()>=qc||Qk==0||qm<=1)return;
const double qZ=log(qm)-1.+Q/qm-(qk-Qk)*zr;
double zH=qa.q0()-qZ;
struct Label{ double zG; ze money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qb.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qT,ze cash,double qK)->void{
if((++calls&2047)==0&&(qt()>=qc||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qK>zH+1e-12){
QM(qb);
zH=qa.q0()-qZ;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=qY[qG].begin;p<qY[qG].end;++p){
const Edge& x=qe[p];
if(x.qA>cash)continue;
double value=zG(qT,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zr<=zH+1e-12)continue;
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
ze rest=cash-x.qA;
double zI=qK+zG(qT,x.u)-x.qA*zr;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zG>=zI){dominated=true;break;}
if(z.money<=rest&&z.zG<=zI) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zI,rest,first[p]});
first[p]=int(labels.size())-1;
qb.push_back(x.u);
go(go,x.to,x.u,rest,zI);
qb.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QB(double qc){
using Set=bitset<qz>;
if(qg&&n>16)return;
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
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qz];
uint64_t zp=913187;
for(int u=0;u<n;++u){
zp^=zp<<13;zp^=zp>>7;zp^=zp<<17;
hashes[u]=zp;
}
vector<Prefix> qS(1),zS;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qx(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qE qL;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QT=qY.size();
for(const auto& p:qS){
if((zf&255)==0&&(qt()>qc||qe.size()>680000||qY.size()>240000))return;
qY[zf].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z4[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q3[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qx[h]==k&&zS[table[h]].z4!=add) h=(h+1)&65535;
if(qx[h]!=k){
if(zS.size()>=25000)return;
qx[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
qY.push_back({qY[zf].zD+zx[u].zD,INF,0,0});
}
qe.push_back({u,QT+table[h],qY[zf].zD*zx[u].zZ,0});
}
qY[zf].end=int(qe.size());
++zf;
}
if(zS.empty())return;
qS.swap(zS);
}
if(qt()<qc&&qS.size()==1) zh(qY,qe,qc,false,true);
}
struct zu{
int Q1,Q7,QL,end;
};
struct zv{
qE qB;
int zM[qz];
zE q4[qz];
Sol value;
double qw=0;
ze Qk;
explicit zv(qE zB):qB(move(zB)),value(eval(qB)),Qk(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qB[k];
zM[u]=k;
q4[k+1]=q4[k]+zx[u];
}
}
int at(int i) const{ return i>=0&&i<n?qB[i]:n; }
bool Q9(zu m) const{
if(qg)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qB[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qB[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qB[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qB[k]])return false;
}
return true;
}
double test(zu m,double qn,Sol& qN,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qg&&(a+d-b>Hi[qB[a]]||a<Lo[qB[c]]))return qn;
ze zK=0;
if(!zm){
zE left=q4[b]-q4[a],middle=q4[c]-q4[b],right=q4[d]-q4[c];
zK=zP(left,middle+right)+zP(middle,right);
}
ze qh=value.qh+zK;
if(qh>Qk)return qn;
int Qz=at(a-1),tail=at(d),x=qB[a],y=qB[b-1],u=qB[c],v=qB[d-1];
Link zA=zb[Qz][u]+zb[y][tail]-zb[Qz][x]-zb[v][tail];
if(b==c) zA=zA+zb[v][x]-zb[y][u];
else{
int f=qB[b],l=qB[c-1];
zA=zA+zb[v][f]+zb[l][x]-zb[y][f]-zb[l][u];
}
double charge=zK*zr+rho*zA.zy;
if(qh>qk||value.qh>qk)
charge+=qw*zr*(max(0LL,qh-qk)-max(0LL,value.qh-qk));
int zf=Q+value.qe.qp;
double gainChange=0;
if(zA.qp){
if(zf>0&&zf+zA.qp>0){
double r=double(zA.qp)/zf;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zA.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QJ&&!Q9(m)))return qn;
qN={qh,value.qe+zA};
return deltaScore;
}
void apply(zu m,Sol qN){
auto [a,b,c,d]=m;
auto begin=qB.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qN;
if(value.beats(qa)||value.qh<z5.qh) qO(qB);
}
void zY(double qc,int sweeps){
Qk=max(qk,value.qh);
qw=value.qh>qk?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qt()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zn(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qt()>=qc)return;
double qn=1e-13;
Sol qN;
zu qj{};
auto consider=[&](zu m){
Sol zI;
double d=test(m,qn,zI);
if(d>qn){
qn=d;
qj=m;
qN=zI;
}
};
int lo=Lo[qB[i]],hi=Hi[qB[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qB[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qB[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qB[j]]<=i) consider({i,end,j,j+len});
}
if(qj.end){
apply(qj,qN);
Qk=max(qk,value.qh);
}
}
}
}
};
vector<int> outE[qz],inE[qz];
void QR(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qt()<1.14;
if(pr&&!zm&&qk>=z5.qh&&qk-z5.qh<=qk/82)
QX=clamp(.047*qk/(qk-z5.qh+.001*qk),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qh<=qk)qm=max(qm*.8,double(Q+qa.qe.qp));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zP(zx[i],zx[j])>0;});
int loc[qz];
zE cum[qz];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zx[s[i]];}
static float ql[qz][qz];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zb[i][j].zy-zb[i][j].qp/qm;
if(!zm){
zE p=zx[i]+zx[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zP(zx[s[k]],p)>0) l=k+1;
else h=k;
}
ze d=zP(zx[s[a]],cum[l]-cum[a+1])+zP(cum[b]-cum[l],zx[s[b]]);
if(loc[i]>loc[j])d+=zP(zx[j],zx[i]);
z+=d*zr*.95*QX;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},zm?.34:.64,15,qt()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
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
zu propose(const zv& qb){
int i=zn(n),j=0;
unsigned kind=zn(16);
if(kind<8){
int u=qb.qB[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zn(wanted.size()),zn(wanted.size()));
j=qb.zM[wanted[z8]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zn(kind>=6?min(33,n):7);
if(zn(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zn(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zn(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zn(min(z3/2,8));
int right=zn(2)?left:1+zn(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zn(min(z3-1,12));
int k=zn(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zv& r,double temp){
int i=zn(n);
int len=1;
if(zn(3)) len+=zn(min(n-i,zn(3)?4:14));
int e=i+len;
const qE& qB=r.qB;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qB[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:z2[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qB[i],y=qB[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zR=[&](int a,int b){
return zb[a][b].qp*slope-zb[a][b].zy*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zE load=r.q4[e]-r.q4[i];
double za[qz];
ze spare=r.Qk-r.value.qh;
za[i]=insert(r.at(i-1),r.at(e));
double qj=za[i];
for(int j=i-1;j>=lo;--j){
int u=qB[j];
if(Hi[u]<j+len){lo=j+1;break;}
ze qr=zP(r.q4[i]-r.q4[j],load);
za[j]=qr<=spare?insert(r.at(j-1),u)-qr*zr:-1e80;
qj=max(qj,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qB[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
ze qr=zP(load,r.q4[j+len]-r.q4[e]);
za[j]=qr<=spare?insert(u,r.at(j+len))-qr*zr:-1e80;
qj=max(qj,za[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(za[j]+9*temp>qj) sum+=exp((za[j]-qj)/temp);
za[j]=sum;
}
int j=lower_bound(za+lo,za+hi+1,z9()*sum)-za;
if(j==i||j>hi)return;
zu m=j<i?zu{j,i,i,e}:zu{i,e,e,j+len};
Sol qN;
if(r.test(m,-1e50,qN,true)>-1e50) r.apply(m,qN);
}
void zF(qE a,qE b,bool qi,double qc){
if(a==b||qt()>=qc)return;
if(qi){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qz],ib[qz];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qz]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qt()>=qc)return;
int qZ=qY.size();
qd.clear();
for(auto Q8:qS){
int x=Q8.x,y=Q8.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qi?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zE q5=zx[u];
if(qi) swap(q5.zD,q5.zZ);
if(index[i]<qZ){
index[i]=int(qY.size());
qY.push_back({qY[at].zD+q5.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zD*q5.zZ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zh(qY,qe,qc,qi);
}
void bridge(zv& r,double temp){
int k=zn(n),u=r.qB[k];
bool qi=zn(2);
const auto& adj=qi?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zn(adj.size()),zn(adj.size()))],j=r.zM[v];
if(qi) swap(k,j);
if(j==k+1)return;
zu qj{};
Sol pick;
double zL=temp*log(z9());
auto qP=[&](zu m){
Sol val;
double d=r.test(m,zL,val);
if(d>zL){zL=d;qj=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qB[i]]-i);
if(Lo[r.qB[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qB[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qB[i]])continue;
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
if(qj.end) r.apply(qj,pick);
}
void Zc(zv& qV,double qc,int qo){
double begin=qt();
if(qc<=begin)return;
bool qX=!zm&&z5.qh>=qk-qk/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zm&&qg) heat*=.48;
if(!zm&&qg&&!qo) heat=.094/n;
if(!qX&&!zm&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qV.qB;
qV.Qk=qX&&qo%3!=0?qk+qk/500:qk;
for(;;){
double t=(qt()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zm?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qg&&!qX){
qE qa=ans;
zF(qa,qV.qB,qo&1,min(qc,qt()+.006));
zF(checkpoint,qV.qB,!(qo&1),min(qc,qt()+.006));
checkpoint=qV.qB;
nextJoin+=.16;
}
qV.qw=5+200*t*t*t;
if(t>.83&&qV.value.qh>qk) qV=zv(ans);
if(t>.83) qV.Qk=qk;
if(!qX&&!zm){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qg?10:52;
for(int k=0;k<moves;++k) QV(qV,temp*.92);
}
for(int q5=0,zC=qX||zm?1024:448;q5<zC;++q5){
zu move=propose(qV);
if(!move.end)continue;
Sol qN;
double zw=temp*log(z9());
if(qV.test(move,zw,qN)>zw) qV.apply(move,qN);
}
}
}
qE Qp(qE ref,int qD,int qy,bool qM,double zZ,
double bias,double qc,bool zU=false){
using zO=uint64_t;
if(qt()>=qc||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qz],rel[qz],Qd[qz];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qM?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qD,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zb[v][u]:zb[u][v];
return n*(e.qp/qm-rho*e.zy);
};
double row[qz]={},col[qz]={};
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
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qM?q3[v][u]:q3[u][v]))continue;
double z=worth(u,v)-((q5&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q5&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q2((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q2[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,zd;};
struct End{double qK;int u,zd;};
struct Group{zO qC;End qj,qu;};
vector<Zf> history;
history.reserve(2*qy*n);
vector<Group> qH,qd;
const End empty{-1e80,n,-1};
qH.push_back({(zO(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qy*(4*qD+8)) size*=2;
vector<int> Q0(size,-1),qx(size,-1);
vector<zO> keys(size);
qd.reserve(qy*(qD+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zW;
int Qe=0;
if(zU){
qY.reserve(n*qy+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qy*4));
list.reserve(qy*(qD+2));
zW.resize(qy*(qD+2)+1);
}
const double Ze=(qM?-1.:1.)*n*zZ*zr;
for(int k=0;k<n;++k){
if((k&3)==0&&qt()>=qc)return{};
int left=k-qD,right=min(n-1,k+qD);
zO need[64]={},zl[64]={},released=0;
zO full=(zO(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zO(1)<<p;
zl[max(0,Qd[u]-k)]|=zO(1)<<p;
for(int a:(qM?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zO(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qH){
zO z1=full&~g.qC;
zO qv=z1&released;
if(!(g.qC&1)) qv&=1;
for(int d=0;d<qD&&qv;++d){
zO Ql=z1&zl[d];
if(__builtin_popcountll(Ql)>=d+1){qv&=Ql;break;}
}
if(!qv)continue;
const double* a=&q2[g.qj.u*(n+1)];
const double* b=&q2[g.qu.u*(n+1)];
zE crossed;
while (qv){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zO bit=zO(1)<<p;
z1^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qC)){
double s=g.qj.qK+a[u],t=g.qu.qK+b[u];
double value=max(s,t)-Ze*zP(crossed,zx[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qj.zd:g.qu.zd};
zO zc=(g.qC|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&qd[Q0[h]].qC!=zc) h=(h+1)&(size-1);
if(qx[h]!=k){
qx[h]=k;
keys[h]=zc;
Q0[h]=int(qd.size());
qd.push_back({zc,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qK>e.qj.qK){e.qu=e.qj;e.qj=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zU) list.push_back({Qe+int(&g-qH.data()),u,Q0[h]});
}
}
crossed=crossed+zx[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qy){
nth_element(qd.begin(),qd.begin()+qy,qd.end(),
[](const Group& a,const Group& b){return a.qj.qK>b.qj.qK;});
if(zU){
zO Qf=(zO(1)<<qD)-1;
for(int i=qy;i<int(qd.size());++i) if(qd[i].qC==Qf){
swap(qd[i],qd[qy-1]);
break;
}
}
qd.resize(qy);
}
if(zU){
int qZ=qY.size();
qY.resize(qZ+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zO key=qd[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qx[h]!=k)return{};
zW[Q0[h]]=qZ+i;
}
int it=0;
for(int j=Qe;j<qZ;++j){
Node& qG=qY[j];
qG.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zc];
if(to<0)continue;
int u=x.u;
zE q5=zx[u];
if(qM) swap(q5.zD,q5.zZ);
qY[to].zD=qG.zD+q5.zD;
qe.push_back({u,to,qG.zD*q5.zZ,0});
}
qG.end=qe.size();
}
Qe=qZ;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.qj);
if(g.qu.qK>-1e75) save(g.qu);
}
qH.swap(qd);
}
qE qb;
for(int i=qH[0].qj.zd;i>=0;i=history[i].zd) qb.push_back(history[i].u);
if(!qM) reverse(qb.begin(),qb.end());
qO(qb);
if(zU&&qt()<qc) zh(qY,qe,qc,qM);
return qb;
}
void bandSearch(qE zf,int w,double qc){
if(qt()>=qc||zf.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qz],qI[qz];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qt()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qI[j-left]=qC;
}
int nextLayer=qY.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
qY[id].begin=qe.size();
ze zD=qY[id].zD;
unsigned q1=(qC&1)?qv&~qC:qv&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qI[j]&~qC)continue;
int u=zf[left+j],zc=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=qY.size();
qY.push_back({zD+zx[u].zD,INF,0,0});
qd.push_back(zc);
}
qe.push_back({u,lookup[zc],zD*zx[u].zZ,0});
}
qY[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(qY,qe,qc);
}
void remix(const qE& qb,double qc,int Qu){
qE zg[2];
int run=1+zn(6),QS=0;
for(int u:qb){
if(!zn(run)) QS^=1;
zg[QS].push_back(u);
}
Qq(zg[0],zg[1],qc,Qu);
}
void rescue(double qc){
for(int k=0;k<90&&qt()<qc&&qa.qh>qk;++k){
bool back=k%2,unique;
auto& qY=back?pre:z2;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zn(i+1)]);
}
qE qb=contract(cover(back),back,unique);
qO(qb);
if(qa.qh>qk) qO(qW(qb,back,0));
}
for(int it=0;qa.qh>qk&&qt()<qc;++it){
if(!q7.empty()){
zv work(q7);
work.zY(min(qc,qt()+.08),12);
if(qa.qh>qk) bandSearch(q7,4,qc);
if(qa.qh>qk&&qt()<qc)
Qp(q7,14+it%3*5,160,it%2,1e11,0.,min(qc,qt()+.25),true);
if(qa.qh<=qk)return;
for(int t=0;t<4&&qt()<qc;++t) remix(q7,qc,0);
}
if(qa.qh<=qk)return;
qE qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?z2[u]:pre[u];
if(!q1.empty()) qs[u]=q1[zn(q1.size())];
}
qE qb=contract(qs,back,unique);
qO(qb);
for(int dir=0;dir<2;++dir){
qE qN=qW(qb,dir,0);
qO(qN);
if(qa.qh<=qk)return;
if(!qN.empty()&&qt()<qc){
zv repair(qN);
repair.zY(min(qc,qt()+.04),8);
}
}
}
}
qE bundles(const qE& Qf,double jitter,bool inverse){
struct Block{
qE qb;
int rel,Qd;
double center;
bitset<qz> in,qT,qd;
};
vector<Block> q8(n);
int zV[qz],Qr[qz];
for(int k=0;k<n;++k){
int u=Qf[k];
zV[u]=u;
Qr[u]=k;
auto& b=q8[u];
b.qb={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qT=q3[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zb[u][v].qp/max(1.,Q+88000.*(n-1))-zb[u][v].zy*rho);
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
double zJ=zA+.27*qK+jitter*(z9()-.5);
zJ-=.12*abs(Qr[u]-Qr[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qb.size(),sz=len+y.qb.size();
if(sz>30||x.qb.back()!=u||y.qb.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qb) zV[z]=a;
x.qb.insert(x.qb.end(),y.qb.begin(),y.qb.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qT=pre;x.qd=z2;
x.center+=y.center;
y.qb.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qb.empty())continue;
double k=b.center/b.qb.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qb.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qb=q8[a].qb;
hint.insert(hint.end(),qb.begin(),qb.end());
}
return qW(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qt()>=stop)return;
double begin=qt();
int tries=0;
static int ban[qz][qz];
static int qx=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qz]={},in[qz]={};
auto w=[&](int u,int v){
Link z=zb[u][v];return z.qp*denom-z.zy*rho;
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
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qm=heat/n;
int Qi[qz]={},Q2=0;
qE qH=ans;
double qT=qa.q0();
static float qr[qz][qz];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qz][qz];
vector<pair<int,int>> touched;
auto zC=[&](const qE& a){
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
int zq=0,q6=6;
zv QE(ans);
double QC=0;
while(qt()<stop){
double rent=0;
if(QX>1){
qT=QE.value.q0()-QC;
rent=(QX-1)*zr*clamp(6.2*(stop-qt())/(stop-begin)-.54,0.,1.);
}
zv r=QE;
double z0=QC,Qb=0;
qE branch;
double zT=-1e90;
double zz=qa.q0();
++tries;++qx;
int op=0;
double ticket=z9()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zn(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zn(2);
double zt=qm*(.3+z9())*(1.25-.82*(qt()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zn(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zn(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zn(n+1-l);
if(zn(2))cut+=l;
}
for(int z=op==1?2+zn(14):0;z>0;--z){
int k=1+zn(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qk+qk/800;
r.qw=3;
if(QX>1||(!narrow&&zn(8))){
struct Zb{
zv r;
int Ql;
double qw;
};
struct Pick{
zu m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Zb> qS,QD;
qS.reserve(10);QD.reserve(10);
qS.push_back({QE,cut,QC});
double QW=.81+.14*z9();
int Qj=4+zn(4);
static int Qc[qz][qz];
for(int z=0;z<min(Qw,17)&&qt()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qG=qS[j];auto& p=qG.r;
int k=qG.Ql;
Qc[p.at(k-1)][p.at(k)]=qx;
double zf=p.value.q0()-qG.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qB[a]]||Lo[p.qB[b]]>a)return;
int l=p.at(a-1),x=p.qB[a],m=p.qB[b-1],y=p.qB[b],h=p.qB[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qx)return;
ze zK=mode==0?0:zP(p.q4[b]-p.q4[a],p.q4[d]-p.q4[b]);
if(mode&&p.value.qh+zK>qk)return;
double q=zf+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-zK*zr;
double val=q+QW*loss(u,v)-rent*(p.value.qh+zK-QE.value.qh);
if(val+.3*zt<=qn)return;
val+=.3*zt*z9();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qK)return;
zu mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qh+zK,p.value.qe+zb[l][y]+zb[m][t]+zb[h][x]-zb[l][x]-zb[m][y]-zb[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qw+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zM==num)num=min(num+1,Qj);
while(zM&&top[zM-1].qK<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qK;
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
if(k)for(int v:outE[p.qB[k-1]]){
add(p.zM[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qB[k]]){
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
for(int u:outE[p.qB[k-1]]){
int i=p.zM[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qB[k]]){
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
else if(qg)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qK=p.v.q0()-p.tax-rent*(p.v.qh-QE.value.qh);
if(qK>max(zT,qT-.16/n)){zT=qK;branch=row.qB;Qb=p.tax;}
}
if(qa.q0()>zz+1e-12)break;
qS.swap(QD);
}
}else
for(int t=0;t<Qw&&qt()<stop;t++){
zu qj{};
Sol qN;
double high=-1e9,zw=-(t?.62:.48)/n;
int qd=-1;
double zd=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zu QU{};
double bias=.019/n;
auto qP=[&](zu m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qx||ban[y][q]==qx)return;
double zA=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zA+=qr[z][x]-qr[y][u];
else zA+=qr[z][r.qB[b]]+qr[r.qB[c-1]][x]-qr[y][r.qB[b]]-qr[r.qB[c-1]][u];
zE X=r.q4[b]-r.q4[a],Y=r.q4[c]-r.q4[b],Z=r.q4[d]-r.q4[c];
ze dc=zP(X,Y+Z)+zP(Y,Z);
ze qh=r.value.qh+dc;
if(qh>r.Qk)return;
double qp=zA-zr*(dc+3*(max(0LL,qh-qk)-max(0LL,r.value.qh-qk)));
if(qp<=zw)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qx)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qB[b]]==qx||ban[r.qB[c-1]][x]==qx)return;
check(z,r.qB[b],a+d-c);check(r.qB[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zt*z9();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zd){
third=qu;qu=zd;zd=ql;QU=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zn(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Q2)return;
Qi[i]=Q2;zd=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qB[a],y=r.qB[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qB[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qB[a-k]]<b-k)break;
qP({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qB[a+k]]>a)continue;
qP({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qB[b-k-1]]<b-1)continue;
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
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qu+(close?0:zd-third)));
if(merit>high){
high=merit;qj=QU;qN=ins;qd=send;
zw=max(zw,high-bias-floorGap*credit-zt);
}
}
};
++Q2;
int rad=narrow?17:close?7:zn(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qB[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qB[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qj.end)break;
for(int k:{qj.Q1,qj.Q7,qj.QL,qj.end})ban[r.at(k-1)][r.at(k)]=qx;
auto [a,b,c,d]=qj;
auto qw=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z0-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qj,qN);
z0+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.q0()>zz+1e-12){break;}
if(t>=1&&r.value.qh<=qk&&r.value.q0()-z0>zT&&r.value.q0()-z0>qT-.175/n){
zT=r.value.q0()-z0;Qb=z0;branch=r.qB;
}
if(r.value.q0()<zz-1./n)break;
cut=qd;
}
if(!qg&&tries%87==0)zF(ans,r.qB,zn(2),stop);
bool win=qa.q0()>zz+1e-12;
if(win){zq=0;q6=max(6,q6-2);}
else if(++zq%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zT>qT?2:.28);
if(win||zq>=340){
if(zq>=340||touched.size()>30)reset();
zq=0;qH=ans;QE=zv(ans);QC=zC(ans);qT=qa.q0()-QC;
}else if(zT+Qb>zz-.86/n&&zT>qT+drift*log(z9())){
qH=move(branch);qT=zT;QC=Qb;QE=zv(qH);
}
if(zq&&zq%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qj=-1e9;
for(int x=0;x<25;x++){
int j=1+zn(n-1),u=qH[j-1],v=qH[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qj){qj=s;k=j;}
}
bump(k);
}
QC=zC(qH);qT=QE.value.q0()-QC;
}
}
reset();
}
void variable(zv& r,double stop){
qE pool[6];double cache[6];int size=0;
int zq=0;int qd=0,Q2=0;
auto reversePass=[&](int i){
int x=r.qB[i],l=r.at(i-1);
Link zK{};
ze qA=0;
for(int j=i+1;j<n&&j<=i+26;j++){
int v=r.qB[j],a=r.qB[j-1],t=r.at(j+1);
if(Lo[v]>i&&Hi[x]<j)break;
zK=zK+zb[v][a]-zb[a][v];
qA+=zP(r.q4[j]-r.q4[i],zx[v]);
if(Lo[v]>i||Hi[x]<j)continue;
Sol test{r.value.qh+qA,r.value.qe+zK+zb[l][v]+zb[x][t]-zb[l][x]-zb[v][t]};
if(test.qh>qk||!test.beats(r.value))continue;
qE qb=r.qB;reverse(qb.begin()+i,qb.begin()+j+1);
if(eval(qb).qh<=qk){
qO(qb);r=zv(move(qb));return true;
}
}
return false;
};
while(qt()<stop){
int z7=0;
while(z7<6&&qt()<stop){
bool win=false;
int zp=zn(n);
for(int z=0;z<n;z++){
if((z&31)==0&&qt()>=stop)return;
int i=(zp+z)%n;
if(z7==5){if(reversePass(i)){win=true;break;}continue;}
int len=z7<3?z7+1:z7==3?1:2;
if(i+len>n)continue;
zu qj{};Sol value;double high=1.e-13;
auto test=[&](zu m){
Sol qN;double v=r.test(m,high,qN);
if(v>high){high=v;qj=m;value=qN;}
};
auto place=[&](int j){
if(z7<3){
if(j>=0&&j<i)test({j,i,i,i+len});
else if(j>i+len&&j<=n)test({i,i+len,i+len,j});
}else{
if(j>=0&&j+len<=i)test({j,j+len,i,i+len});
else if(j>=i+len&&j+len<=n)test({i,i+len,j,j+len});
}
};
for(int j=i-8;j<=i+8;j++)place(j);
for(int x:inE[r.qB[i]])place(r.zM[x]+1);
for(int x:outE[r.qB[i+len-1]])place(r.zM[x]-(z7<3?0:len));
place(0);place(z7<3?n:n-len);
if(qj.end){r.apply(qj,value);win=true;break;}
}
if(win)z7=0;else z7++;
}
if(size<6||r.value.q0()>cache[0]){
int i=size<6?size++:0;pool[i]=r.qB;cache[i]=r.value.q0();
for(;i>0&&cache[i]<cache[i-1];i--){swap(cache[i],cache[i-1]);swap(pool[i],pool[i-1]);}
for(;i+1<size&&cache[i]>cache[i+1];i++){swap(cache[i],cache[i+1]);swap(pool[i],pool[i+1]);}
}
if(r.qB==ans)zq=0;else zq++;
r=zv(++Q2%3==0?pool[max(zn(size),zn(size))]:ans);
for(int h=0;h<min(11,3+zq/3)&&qt()<stop;h++){
zu qj{};double high=-1e9;Sol value;
for(int z=0;z<45;z++){
zu m=propose(r);if(!m.end)continue;
Sol t;double q=r.test(m,high,t);
if(q>high){high=q;value=t;qj=m;}
}
if(qj.end)r.apply(qj,value);
}
}
}
void search(){
if(QI()){Qn=true;return;}
const double hard=zL-.015;
double qf=min(hard,max(qt()+.75,zL*.35));
if(!qg) QB(min(hard*.2,qt()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qg)qf=hard-.02;
if(range>=n*95&&(qg||zm))qf=min(qf,qt()+.61);
if(qa.qh>qk) rescue(hard);
if(qa.qh>qk||qt()>=qf)return;
QR();
if(qg){
qO(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zm){
for(int t=0;t<3&&!Qn&&qt()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qO(matching(denom,0.,0.,min(qf*.30,qt()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qn)return;
zv Zd(ans);
Zd.zY(min(qf,qt()+.14),16);
if(zm&&qg) zN(min(qf,qt()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zT=!qg&&z3<75*n;
qE Qh=q7;
if(!qg&&z5.qh<qk-qk/200){
for(int q5=0;q5<4&&qt()<qf*.13;++q5){
qE qb=bundles(q5<2?q7:ans,.02+q5*.019,q5%2);
if(eval(qb).qh>qk)continue;
zv zp(qb);
qO(qb);
zp.zY(min(qf,qt()+.023),5);
zF(ans,zp.qB,q5%2,min(qf,qt()+.012));
}
}
double QY=qa.q0();
int zq=0;
for(int qo=0;qt()<qf;++qo){
if(qa.q0()>QY+1e-8){QY=qa.q0();zq=0;}
else ++zq;
if(zq>=5&&qt()>.94&&(n<=68||z3<=9*n))break;
bool qX=!zm&&z5.qh>=qk-qk/200;
if(zT&&!qX&&qt()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qE zp=Qp(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qt()+.50),true);
if(eval(zp).qh<=qk){
zv tune(zp);
tune.zY(min(qf,qt()+.03),5);
}
}
if(!qg&&qt()<qf){
int w=qX?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qt()+(qX?.25:.12)));
}
if(qX&&!qg&&qt()<qf){
int qD=qo%3==0?14:qo%3==1?21:10;
int qy=min(520,106000/n);
Qp(qo%3==0?q7:ans,qD,qy,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qt()+.49),true);
}
if(qo&&!qg){
double qc=min(qf,qt()+.035);
for(int k=0;k<3&&qt()<qc;++k) remix(ans,qc,qX?10:2);
}
if(zm&&qg&&qo) zN(min(qf,qt()+.15));
qE old=ans;
qE qb=ans;
if(qo%4==2&&(qX||qg||qo>4)){
qE qu=(!qX&&!qg)?
bundles(q7,.1,zn(2)):qW(q7,zn(2),.6+z9()*2.);
Sol v=eval(qu);
if(v.qh<=qk){
qO(qu);
qb=move(qu);
} else if(qX) qb=q7;
}
if(qo&&qg&&qo%3==1){
qE qu=matching(max(1,Q+qa.qe.qp),zm?0.:5.,.02*z9(),min(qf,qt()+.12));
if(eval(qu).qh<=qk){
qO(qu);
qb=move(qu);
}
}
zv work(move(qb));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qg) slice*=.45;
if(zT&&!qX) slice*=.68;
double reserve=qg?0.:.10;
if(qg||zm)variable(work,min(qf-reserve,qt()+slice));else Zc(work,min(qf-reserve,qt()+slice),qo);
if(!qg&&qt()<qf){
double qc=min(qf,qt()+.050);
zF(ans,work.qB,qo&1,qc);
zF(ans,Qh,!(qo&1),qc);
zF(ans,old,qo&1,qc);
Qh=work.qB;
}
if(qt()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zv polish(ans);
polish.zY(min(qf,qt()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qh<=qk)Zg(zL-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
