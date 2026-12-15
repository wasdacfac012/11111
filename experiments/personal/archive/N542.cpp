#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zi = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qs = 501;
constexpr zi INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zJ = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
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
size_t q2=0,size=0;
int qd(){
if(q2==size){
size=fread(buffer,1,sizeof buffer,stdin);
q2=0;
if(!size)return -1;
}
return buffer[q2++];
}
zi qV(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zi value=0;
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
} zr;
struct Link{
int qp=0,zq=0;
Link operator+(Link b) const{ return{qp+b.qp,zq+b.zq}; }
Link operator-(Link b) const{ return{qp-b.qp,zq-b.zq}; }
};
struct zy{
zi zD=0,zY=0;
zy operator+(zy b) const{ return{zD+b.zD,zY+b.zY}; }
zy operator-(zy b) const{ return{zD-b.zD,zY-b.zY}; }
};
zi zv(zy a,zy b){ return b.zD*a.zY-a.zD*b.zY; }
int n,Q,Lo[qs],Hi[qs];
zi qj,zj;
double zn;
zy zg[qs];
Link zp[qs][qs];
qC pre[qs],z1[qs],topo;
bitset<qs> qW[qs],succs[qs];
bool qh=true,q9=true;
struct Sol{
zi qf=INF;
Link qe;
double zc() const{
return log(max(1e-100,double(Q+qe.qp))) - qf*zn - qe.zq*rho;
}
bool beats(const Sol& qu) const{
if(qf==INF)return false;
if(qf>qj||qu.qf>qj)return qf<qu.qf;
return zc()>qu.zc()+1e-13;
}
};
Sol qa,z4;
qC ans,q7;
bool readProblem(){
n=zr.qV();
if(n<1||n>=qs)return false;
zi Q4=zr.qV();
qj=zr.qV();
zn=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qV(true);
zg[i]={zr.qV(),zr.qV()};
zj+=Q4*zg[i].zY+zr.qV()*zg[i].zD;
if(zv(zg[i],zg[0])) q9=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qp=zr.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zq=zr.qV(true);
int m=zr.qV();
qh=(m==0);
while (m--){
int u=zr.qV()-1,v=zr.qV()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qV()-1;
Hi[u]=zr.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qW[u].count()));
for(int v:z1[u]){
qW[v]|=qW[u];
qW[v].set(u);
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
Sol eval(const qC& qc){
if(int(qc.size())!=n)return{};
Sol value{zj,{}};
zi context=0;
bitset<qs> Qh;
int za=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qf+=context*zg[u].zY;
context+=zg[u].zD;
value.qe=value.qe+zp[za][u];
za=u;
}
return value;
}
void qR(const qC& qc){
Sol v=eval(qc);
if(v.qf<z4.qf){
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
vector<zi> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q6[qA]=q6[qA&(qA-1)]+zg[__builtin_ctz(qA)].zD;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qv[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q6[qA]*zg[u].zY);
}
}
qC zB;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qd]+q6[qA]*zg[u].zY){
zB.push_back(u);
qA=qd;
break;
}
}
}
qR(zB);
if(n>11)return false;
zB.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qU)->void{
if((++calls&4095)==0&&qz()>zJ*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qR(zB);
return;
}
for(int s=qv[zB.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qd=z3|(1<<u);
zi qf=cur.qf+q6[z3]*zg[u].zY;
if(qI[u]&~z3||qf+tail[qd]>qj)continue;
zB.push_back(u);
visit(visit,qd,{qf,cur.qe+zp[qU][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zj,{}},n);
return done;
}
qC qY(const qC& hint,bool qi,double focus){
vector<int> Qb(n),rel(n),QE(n),qP(n),z6(n);
for(int k=0;k<n;++k){
int u=hint[k];
z6[u]=qi?n-1-k:k;
rel[u]=qi?n-1-Hi[u]:Lo[u];
Qb[u]=qi?n-1-Lo[u]:Hi[u];
++QE[Qb[u]];
qP[u]=(qi?z1[u]:pre[u]).size();
}
for(int i=0,zC=0;i<n;++i){
zC+=QE[i];
QE[i]=i+1-zC;
}
qC result;
int za=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qb[u]>bound)continue;
Link zP=qi?zp[u][za]:zp[za][u];
double bid=-double(z6[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zq)+.04*z7());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qi?pre[pick]:z1[pick])) --qP[v];
for(int j=i+1;j<Qb[pick];++j) --QE[j];
result.push_back(pick);
za=pick;
}
if(qi) reverse(result.begin(),result.end());
return result;
}
qC cover(bool qi=false){
qC qt(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qx)->bool{
for(int v:(qi?pre[u]:z1[u])) if(Qa[v]!=qx){
Qa[v]=qx;
if(qt[v]<0||self(self,qt[v],qx)){
qt[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qt;
}
qC contract(qC qt,bool qi,bool& unique){
vector<zy> size(zg,zg+n);
vector<qC> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qC qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
zi zA=u<0?0:zv(size[u],size[v]);
if(u<0||(qi?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qX:q8[qt[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qi) reverse(qX.begin(),qX.end());
return qX;
}
void Qp(const qC& a,const qC& b,double zm,int Qt){
if(a.empty()||b.empty()||qz()>=zm)return;
const qC* qN[2]={&a,&b};
int QR[qs],where[qs],qI[qs]={};
int count[2]={int(a.size()),int(b.size())};
zi zD[2][qs]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*qN[s])[j];
QR[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zg[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zC=(count[0]+1)*stride;
struct Step{ zi qH; int u,to; };
struct Cell{
zi low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zC);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zx=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*qN[s])[index],to=at+(s?1:stride);
if(zx<Lo[u]||zx>Hi[u]||qI[u]>zx-index||grid[to].low==INF)continue;
zi qr=zg[u].zY*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zi Qu=qj-zj-grid[0].low;
qC qc;
for(int at=0;at!=zC-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qu<0)return;
vector<array<double,2>> value(zC);
double zI=1,low=1,high=0;
for(int it=0;it<Qt&&qz()<zm;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zp[u][v].qp/qm-zp[u][v].zq*rho; };
for(int at=zC-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qP ? -1e100:0.;
for(int h=0;h<zd.qP;++h)
future=max(future,zP(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qH*zn;
}
}
int za=n;
zi qL=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zC-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zP(za,cell.move[1].u)>value[at][0]+zP(za,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
za=x.u;
qc.push_back(za);
at=x.to;
}
qR(qc);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qp==qm)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zo,const qC& qd){
int a[3][qs],l[3]={},id[qs],at[qs],need[qs][3]={};
zi sum[3][qs]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zg[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zY=1;
for(int pass=0;pass<9&&qz()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zJ*.65)return false;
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
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zq*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zg[u].zD)*zg[u].zY*zn*zY;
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
Sol r=eval(q);qR(q);
if(r.qf>qj){zY*=10;continue;}
if(zY>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qs],QW=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double za){
double QY[2][qs]={};
for(int h=0;h<Qt&&qz()<za;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qw;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qJ,QY,sizeof QY);
}
template<class F>void predict(F consume){
qC qN=topo;
sort(qN.begin(),qN.end(),[](int u,int v){return zv(zg[u],zg[v])>0;});
zy qS[qs];
int zx[qs];
for(int i=0;i<n;i++)zx[qN[i]]=i,qS[i+1]=qS[i]+zg[qN[i]];
static float val[qs][qs],qf[qs][qs];
double d=max(1.,Q+86000.*(n-1)),r[qs][4]={},c[qs][4]={};
for(int u=0;u<n;u++)for(int v=0;v<n;v++){
val[u][v]=-1e7;
if(u==v||qW[u][v]||Hi[u]+1<Lo[v]||Lo[u]+1>Hi[v]||(succs[u]&qW[v]).any())continue;
int i=min(zx[u],zx[v]),j=max(zx[u],zx[v]),k=(i+j+1)/2;
double tax=q9?0:n*zn*(zv(zg[qN[i]],qS[k]-qS[i+1])+zv(qS[j]-qS[k],zg[qN[j]])+max(0LL,-zv(zg[u],zg[v])));
qf[u][v]=min(1.,tax);
double a=val[u][v]=n*(zp[u][v].qp/d-rho*zp[u][v].zq)-.52*qf[u][v],b=a;
for(int h=0;h<4;h++){
if(a>r[u][h])swap(a,r[u][h]);
if(b>c[v][h])swap(b,c[v][h]);
}
}
for(int u=0;u<n;u++)for(int v=0;v<n;v++){
double z=val[u][v];if(z<-.36)continue;
double a=z-r[u][z==r[u][0]],b=z-c[v][z==c[v][0]];
double e=z-r[u][3],f=z-c[v][3];
double x=Hi[u]-Lo[u]+1,y=Hi[v]-Lo[v]+1;
double p=(min(Hi[u],Hi[v]-1)-max(Lo[u],Lo[v]-1)+1)/sqrt(x*y);
double w=log((n+1)/sqrt(x*y)),t=qf[u][v],s=(Lo[v]+Hi[v]-Lo[u]-Hi[u])/(x+y);
double F0[]={1,z,a+b,abs(a-b),max(0.,a)+max(0.,b),e+f,abs(e-f),t,sqrt(t),max(0.,e)+max(0.,f),p,w,s,s*s,w*(a+b),w*z,q9?z:0.,q9?a+b:0.,qh?t:0.,succs[u][v]?1.:0.};
consume(u,v,F0);
}
}
static float advice[qs][qs];
void learnEdge(){
static bool once=false;
if(once||n<50)return;
once=true;
static const short forest[32][24]={
{2,-352,5,1039,2,-1518,10,2773,-1291,-1072,3064,3064,9,0,3064,3064,0,0,3064,3064,0,0,3064,3064},
{5,209,5,1039,5,-700,10,2773,-1308,-1055,929,3064,0,0,0,0,0,0,3064,3064,0,0,3064,3064},
{2,-352,2,-2270,5,1039,13,209,-1191,-1293,0,0,3064,828,3064,3064,0,0,0,0,3064,3064,3064,3064},
{14,-1,2,-2761,5,1039,10,2209,-1361,-1264,0,0,-271,1085,1255,3064,0,0,0,0,99,3064,3064,3064},
{5,209,5,-1649,9,1466,11,7343,-1269,-345,0,0,96,2246,0,0,0,0,0,0,1952,3064,3064,3064},
{2,-811,15,52,7,22,11,7343,-1211,-781,-1132,937,332,-81,-222,708,2552,0,1525,70,2065,1159,-356,1861},
{2,-3211,4,551,13,547,7,43,-1279,-1185,-1353,-1297,0,0,0,0,540,117,-97,-646,3064,1623,445,1571},
{2,-3410,2,156,10,1858,13,0,0,-1341,-1374,-1154,0,0,0,0,0,-581,-237,243,0,-86,1783,771},
{5,-2479,4,1149,7,1672,14,-4410,-1364,-1255,265,-832,0,0,0,0,465,58,3064,857,0,1589,0,0},
{1,-213,19,0,5,-112,11,10141,-1274,2033,0,0,177,-29,0,0,-238,221,207,547,3064,33,1327,2006},
{2,-3780,10,999,7,1672,11,4932,-1270,-1122,-797,170,-1261,-1243,-532,1996,-989,-625,-924,935,9,271,592,3064},
{5,-2100,13,105,16,855,14,-576,-106,-1344,-84,0,-1077,0,-77,0,399,110,-128,663,-192,-491,308,353},
{2,-3955,19,0,2,-587,7,1300,-1271,-302,0,0,-84,157,0,0,-131,1321,174,-845,3064,-155,430,0},
{5,-2828,7,2537,10,1236,18,639,-1251,0,-1100,-1197,126,0,2174,-591,-583,0,64,-584,511,0,3064,-387},
{14,1312,13,58,7,43,11,7343,122,-264,113,532,68,-283,-706,661,1401,1081,1500,-1217,903,944,829,1392},
{2,-4422,7,2537,11,4358,8,360,-1253,-1102,-1133,-1072,0,-185,0,916,-186,30,434,-253,0,459,0,3064},
{10,468,5,1039,18,0,7,733,-980,-444,0,0,-895,-15,0,0,-32,1482,-305,-696,96,-392,855,1402},
{10,2371,11,7343,7,217,15,1150,-483,-220,-1187,-1390,-287,-21,916,1282,-35,156,225,-890,-150,-282,1541,477},
{2,-4422,17,775,2,-1518,18,0,-989,-1246,0,0,0,0,0,0,326,-646,-95,52,0,0,853,0},
{5,-290,2,-1518,13,313,14,-576,369,-662,-372,0,-384,-498,-460,-336,281,92,995,0,127,128,197,-244},
{17,-2706,9,2140,10,3526,8,420,-833,0,-824,0,0,0,0,0,48,-294,52,133,524,481,1058,1512},
{17,-1776,5,-700,5,-1177,13,455,-918,-831,-174,356,0,0,-326,312,109,-667,822,-98,0,0,-22,-23},
{14,1312,3,438,7,10,15,1150,-125,240,-32,-294,-203,156,260,-141,0,1279,0,921,0,813,0,-655},
{5,-3562,11,12330,13,773,16,478,-988,0,-1047,0,-118,0,-104,0,25,-22,-473,196,163,0,1177,0},
{18,90,7,874,10,3526,8,1230,-70,-87,51,1424,0,344,0,3064,0,0,-160,-265,0,0,0,-593},
{9,92,1,1184,8,699,18,44,-54,-327,230,-459,-130,-906,-814,-772,280,723,897,-21,117,580,-432,-28},
{13,2765,4,1149,12,-603,7,15,151,-44,25,-46,776,-1090,707,1766,-791,-602,-730,185,47,67,-1100,542},
{6,565,2,-107,7,10,12,1004,-23,303,-23,-87,588,-326,10,-66,-783,121,-360,-357,-111,-623,464,420},
{10,156,2,-4992,7,2537,15,-2,-91,0,-24,0,-123,-1225,-20,0,-1154,-419,-133,-13,162,0,3064,-220},
{14,-3132,8,1459,14,-872,13,209,-476,-342,0,0,61,397,0,0,-50,154,36,-87,1265,-38,-57,-457},
{11,4932,2,-811,7,10,10,2517,257,-186,-874,86,-158,-80,-1066,-1,137,181,12,-394,43,607,535,83},
{12,-3231,6,565,3,242,10,3077,-623,0,-622,0,148,0,377,0,-173,-19,180,59,1029,-298,-230,-271}
};
for(auto& qN:advice)fill_n(qN,n,-3.f);
predict([&](int u,int v,double* f){
if(f[1]<-.15&&f[2]<-.45)return;
int z=-5*4096;
float x[20];
for(int i=0;i<20;i++)x[i]=float(f[i])*4096;
for(auto &t:forest){
int a=(x[t[0]]>t[1])*8+(x[t[2]]>t[3])*4+(x[t[4]]>t[5])*2+(x[t[6]]>t[7]);
z+=t[8+a];
}
advice[u][v]=clamp(z/4096.f+2.75f,-3.f,3.f);
});
}
void braid(qC zo,const qC& qd,int qy,double zY,double qb,bool rev,double Q2){
int m=zo.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qs],id[qs],Qb[qs],Qn[qs],Qs[qs]={};
qC qN[96];
zy suf[qs];
for(int i=0;i<m;i++){
auto& l=qN[i];
for(int u=zo[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int za=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=za;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zy a=zg[u];if(rev)swap(a.zY,a.zD);
suf[u]=suf[za]+a;Qs[u]=Qs[za]+1;za=u;
}
}
static zi D[qs][qs],qH[qs][qs];
static double link[qs][qs];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zi zf=zj;
for(int i=0;i<m;i++)for(int u:qN[i]){
zf+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].zY;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(qN[i].size())-1;a>=0;a--)for(int b=int(qN[j].size())-1;b>=0;b--){
int u=qN[i][a],v=qN[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qW[x])[y]||Qn[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].zY;
};
zi x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zf+=D[qN[i][0]][qN[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qp/qm-e.zq*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?qW[j][i]:qW[i][j])||Qn[i]+1>Qb[j]||Qn[j]>Qb[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qs][qs],Z[qs][qs],P[qs][qs];
bool efit=m>=5&&m<=25;
if(efit){
learnEdge();double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zn*n*zY;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:qW[p])[q]||Qn[p]+1>Qb[q]||Qn[q]>Qb[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25)+.011*(rev?advice[q][p]:advice[p][q]);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(qN[i].size())-1;a>=0;a--)for(int b=int(qN[j].size())-1;b>=0;b--){
int u=qN[i][a],v=qN[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qU,za;zi qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qU,u;};
vector<Record> hist;hist.reserve(2*qy*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qy[i]=qN[i][0];
vector<State> qT(1,first),zQ;
int size=1;while(size<2*m*qy)size*=2;
vector<int> qx(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qy);
uint64_t QN[qs],zw=67438199;
for(int i=0;i<n;i++){zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;QN[i]=zw;}
double Zd=zY*zn;
double bias[qs];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qT.size());s++){
const auto& p=qT[s];auto a=p.Qy;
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
double x=p.top.qr+c<=qj?p.top.val+link[p.top.za][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.za][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qU,u,q.qr+c};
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
hist.push_back({e->qU,e->za});e->qU=hist.size()-1;
}
}
qT.swap(zQ);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
qC qc;
for(int k=e.qU;k>=0;k=hist[k].qU)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QH(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qY(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qf<=qj;
if(smallProblem())return true;
qC qt=cover();
qC qd(n,-1),zo;
for(int u=0;u<n;++u){
if(qt[u]<0) zo.push_back(u);
else qd[qt[u]]=u;
}
if(zo.size()==1)return qa.qf<=qj;
if(zo.size()==3&&weave(zo,qd))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zo.size();
int qy=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zo,qd,z?qy:qy/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qC qN[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qd[u]) qN[s].push_back(u);
Qp(qN[0],qN[1],min(zJ*.65,qz()+.25),22);
}
if(q9)return false;
qC z6(n);
for(int k=0;k<n;++k) z6[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zJ*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z1[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z6[p]<z6[old]:z6[p]>z6[old])) old=p;
}
}
bool unique=false;
qC qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z6[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qf==qj&&unique)return true;
if(v.qf>qj){
qR(qY(qc,back,0));
qR(qY(qc,!back,0));
}
if(qa.qf<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zv(zg[x],zg[y])>0;});
qR(qY(ql,false,0));
qR(qY(ql,true,0));
return false;
}
bool Qm=false;
qC matching(double qm,double zY,double noise,double qb,const vector<qC>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qC& qd){
qC qc;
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
Link e=zp[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zq-e.qp/qm;
continue;
}
double w=rho*zp[u][v].zq-zp[u][v].qp/qm;
if(u<n&&v<n){
if(qW[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zY*max(0LL,-zv(zg[u],zg[v]))*zn;
}
qr(u,v)=w+noise*z7()/n;
}
vector<int> zT(m,-1),qd(m,-1),qU(m);
vector<double> zk(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zu=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zG=-1;
double QJ=0;
while (u!=-1){
double zf=u==QG?0:QJ-qr(u,qd[u])+zk[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qr(u,j)-zk[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qU[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zT[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zu+1e-12)return false;
QJ=qD[v];
done[v]=1;
zG=v;
u=zT[v];
}
for(int j=0;j<m;++j) if(done[j]) zk[j]+=qD[j]-QJ;
while (zG>=0){
u=qU[zG];
zT[zG]=u;
swap(qd[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qb)return{};
if(!augment(row))return{};
}
if(q9&&zY==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zq-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qz()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z4.qf*zn;
if(Q1<=qa.zc()+1e-12)return;
vector<int> cycle;
bitset<qs> Qh;
for(int i=0;i<m;++i) if(!Qh[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qh[u];u=qd[u]){
Qh.set(u);
++size;
if(!locked[qd[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qR(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zT;
auto oldPotential=zk;
int QM=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zT[v]=-1;
forbidden[u*m+v]=1;
double zu=qr(u,v)-zk[v]+Q1-qa.zc();
if(augment(u,zu)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zT=oldOwner;
zk=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q4&&leafBound<=qa.zc()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z5(m,-1);
int zl=0;
for(int i=0;i<m;++i) if(z5[i]<0){
for(int j=i;z5[j]<0;j=qd[j]) z5[j]=zl;
++zl;
}
priority_queue<Join> Q3;
auto qO=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qd[u],y=qd[v];
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zl>1){
if(qz()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z5[u]==z5[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qd[u],qd[v]);
--zl;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zK(double qb){
if(n<12)return;
vector<double> z6(n);
qC cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zs(min(n,120)));
int center=zs(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zp[u][v].qp/qm-rho*zp[u][v].zq);};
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
bitset<qs> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qC> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qR(matching(qm,0.,0.,min(qb,qz()+.014),QO));
}
}
struct Node{
zi zD,zW;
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
return qa.qf<=qj&&upperLog<=qa.zc()+1e-11;
}
void zh(vector<Node>& q1,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QL=[&](const qC& zB,zi=INF){
if(qM) qR(qC(zB.rbegin(),zB.rend()));
else qR(zB);
};
int end=q1.size()-1;
q1[end].zW=0;
for(int i=end-1;i>=0;--i){
Node& qE=q1[i];
int qR=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(q1[x.to].zW==INF)continue;
x.qH+=q1[x.to].zW;
qE.zW=min(qE.zW,x.qH);
qe[qR++]=x;
}
qE.end=qR;
for(int j=qE.begin;j<qE.end;++j) qe[j].qH-=qE.zW;
}
if(q1[0].zW>=INF)return;
const zi Qj=qj-zj-q1[0].zW;
qC qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q1[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qj);
if(Qj<0)return;
vector<zi> QF(q1.size(),INF);
QF[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qE=q1[i];
int begin=qE.begin;
qE.begin=z3;
if(QF[i]<=Qj) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zi qr=QF[i]+x.qH;
if(qr>Qj)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z3++]=x;
}
qE.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zi lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zF=[&](int u,int v){
if(qM) swap(u,v);
return zp[u][v].qp/qm-rho*zp[u][v].zq;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qE=q1[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=q1[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zF(x.u,qe[p].u));
x.value=qk-lambda*zn*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zi zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qE=q1[i];
int Ql=qE.begin;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zO+=x.qH;
qp+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zi left=Qj;
qc.clear();
int za=n;
for(int i=0;i!=end;){
const Node& qE=q1[i];
int Ql=-1;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zF(za,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qH;
za=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zn*(double(Qj)-qj-lambda*zO+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Qj&&(lambda==1||zO==Qj) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Qj){
lo=lambda; lowGain=qp; lowCost=zO;
} else{
hi=lambda; highGain=qp; highCost=zO;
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
if(lambda<=1||qz()>=qb||Qj==0||qm<=1)return;
const double q2=log(qm)-1.+Q/qm-(qj-Qj)*zn;
double zG=qa.zc()-q2;
struct Label{ double zF; zi money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qU,zi cash,double qK)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qK>zG+1e-12){
QL(qc);
zG=qa.zc()-q2;
}
return;
}
pair<double,int> z8[64];
int count=0;
for(int p=q1[qE].begin;p<q1[qE].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zF(qU,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zn<=zG+1e-12)continue;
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
double zH=qK+zF(qU,x.u)-x.qH*zn;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zF>=zH){dominated=true;break;}
if(z.money<=rest&&z.zF<=zH) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zH,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zH);
qc.pop_back();
}
};
explore(explore,0,n,Qj,0.);
}
void QA(double qb){
using Set=bitset<qs>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qy=0;
for(int u=0;u<n;++u) qy+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qy);
}
if(peak>32&&n>20){
qC qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qs];
uint64_t zw=913187;
for(int u=0;u<n;++u){
zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;
hashes[u]=zw;
}
vector<Prefix> qT(1),zQ;
vector<Node> q1(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qx(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qC qL;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zQ.clear();
int QS=q1.size();
for(const auto& p:qT){
if((zf&255)==0&&(qz()>qb||qe.size()>680000||q1.size()>240000))return;
q1[zf].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.z3[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(qW[u]&~p.z3).any())continue;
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
q1.push_back({q1[zf].zD+zg[u].zD,INF,0,0});
}
qe.push_back({u,QS+table[h],q1[zf].zD*zg[u].zY,0});
}
q1[zf].end=int(qe.size());
++zf;
}
if(zQ.empty())return;
qT.swap(zQ);
}
if(qz()<qb&&qT.size()==1) zh(q1,qe,qb,false,true);
}
struct zN{
int Q0,Q5,QK,end;
};
struct zM{
qC qG;
int zx[qs];
zy qS[qs];
Sol value;
double qw=0;
zi Qj;
explicit zM(qC zB):qG(move(zB)),value(eval(qG)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zx[u]=k;
qS[k+1]=qS[k]+zg[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q7(zN m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zx[v]>=b&&zx[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zx[v]>=b&&zx[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qG[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qG[k]])return false;
}
return true;
}
double test(zN m,double qn,Sol& q0,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zi Qe=0;
if(!q9){
zy left=qS[b]-qS[a],middle=qS[c]-qS[b],right=qS[d]-qS[c];
Qe=zv(left,middle+right)+zv(middle,right);
}
zi qf=value.qf+Qe;
if(qf>Qj)return qn;
int Qy=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zA=zp[Qy][u]+zp[y][tail]-zp[Qy][x]-zp[v][tail];
if(b==c) zA=zA+zp[v][x]-zp[y][u];
else{
int f=qG[b],l=qG[c-1];
zA=zA+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qe*zn+rho*zA.zq;
if(qf>qj||value.qf>qj)
charge+=qw*zn*(max(0LL,qf-qj)-max(0LL,value.qf-qj));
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
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
q0={qf,value.qe+zA};
return deltaScore;
}
void apply(zN m,Sol q0){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q0;
if(value.beats(qa)||value.qf<z4.qf) qR(qG);
}
void zX(double qb,int sweeps){
Qj=max(qj,value.qf);
qw=value.qf>qj?1e9:0;
qC anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zs(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qb)return;
double qn=1e-13;
Sol q0;
zN qk{};
auto consider=[&](zN m){
Sol zH;
double d=test(m,qn,zH);
if(d>qn){
qn=d;
qk=m;
q0=zH;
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
apply(qk,q0);
Qj=max(qj,value.qf);
}
}
}
}
};
vector<int> outE[qs],inE[qs];
void QQ(){learnEdge();
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qz()<1.14;
if(pr&&!q9&&qj>=z4.qf&&qj-z4.qf<=qj/82)
QW=clamp(.047*qj/(qj-z4.qf+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qf<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zv(zg[i],zg[j])>0;});
int loc[qs];
zy cum[qs];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zg[s[i]];}
static float ql[qs][qs];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zq-zp[i][j].qp/qm;
if(!q9){
zy p=zg[i]+zg[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zv(zg[s[k]],p)>0) l=k+1;
else h=k;
}
zi d=zv(zg[s[a]],cum[l]-cum[a+1])+zv(cum[b]-cum[l],zg[s[b]]);
if(loc[i]>loc[j])d+=zv(zg[j],zg[i]);
z+=d*zn*.95*QW;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return qW[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qW[j]).any()?0.:-double(ql[i][j]);},q9?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qW[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qW[j]).any())continue;
ranks.emplace_back(ql[i][j]-.028/n*advice[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zN propose(const zM& qc){
int i=zs(n),j=0;
unsigned kind=zs(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z6=min(zs(wanted.size()),zs(wanted.size()));
j=qc.zx[wanted[z6]];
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
int qB=min(n,kind<11?13:49);
j=i+zs(2*qB+1)-qB;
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
void QU(zM& r,double temp){
int i=zs(n);
int len=1;
if(zs(3)) len+=zs(min(n-i,zs(3)?4:14));
int e=i+len;
const qC& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zx[p]<i) lo=max(lo,r.zx[p]+1);
for(int s:z1[u]) if(r.zx[s]>=e) hi=min(hi,r.zx[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zP=[&](int a,int b){
return zp[a][b].qp*slope-zp[a][b].zq*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zy load=r.qS[e]-r.qS[i];
double zb[qs];
zi spare=r.Qj-r.value.qf;
zb[i]=insert(r.at(i-1),r.at(e));
double qk=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zi qr=zv(r.qS[i]-r.qS[j],load);
zb[j]=qr<=spare?insert(r.at(j-1),u)-qr*zn:-1e80;
qk=max(qk,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zi qr=zv(load,r.qS[j+len]-r.qS[e]);
zb[j]=qr<=spare?insert(u,r.at(j+len))-qr*zn:-1e80;
qk=max(qk,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qk) sum+=exp((zb[j]-qk)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z7()*sum)-zb;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol q0;
if(r.test(m,-1e50,q0,true)>-1e50) r.apply(m,q0);
}
void zE(qC a,qC b,bool qi,double qb){
if(a==b||qz()>=qb)return;
if(qi){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qs],ib[qs];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qT(1,{0,0}),qd;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(12*n);
qe.reserve(20*n);
q1.push_back({0,INF,0,0});
int index[qs]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int q2=q1.size();
qd.clear();
for(auto Q6:qT){
int x=Q6.x,y=Q6.y;
q1[at].begin=int(qe.size());
auto extend=[&](int u){
int zx=qi?n-1-k:k;
if(zx<Lo[u]||zx>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zy q5=zg[u];
if(qi) swap(q5.zD,q5.zY);
if(index[i]<q2){
index[i]=int(q1.size());
q1.push_back({q1[at].zD+q5.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q1[at].zD*q5.zY,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q1[at++].end=int(qe.size());
}
if(qd.empty())return;
qT.swap(qd);
}
zh(q1,qe,qb,qi);
}
void bridge(zM& r,double temp){
int k=zs(n),u=r.qG[k];
bool qi=zs(2);
const auto& adj=qi?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zs(adj.size()),zs(adj.size()))],j=r.zx[v];
if(qi) swap(k,j);
if(j==k+1)return;
zN qk{};
Sol pick;
double zJ=temp*log(z7());
auto qO=[&](zN m){
Sol val;
double d=r.test(m,zJ,val);
if(d>zJ){zJ=d;qk=m;pick=val;}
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
void Za(zM& qX,double qb,int qo){
double begin=qz();
if(qb<=begin)return;
bool qZ=!q9&&z4.qf>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(q9&&qh) heat*=.48;
if(!q9&&qh&&!qo) heat=.094/n;
if(!qZ&&!q9&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qX.qG;
qX.Qj=qZ&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qZ||q9?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qZ){
qC qa=ans;
zE(qa,qX.qG,qo&1,min(qb,qz()+.006));
zE(checkpoint,qX.qG,!(qo&1),min(qb,qz()+.006));
checkpoint=qX.qG;
nextJoin+=.16;
}
qX.qw=5+200*t*t*t;
if(t>.83&&qX.value.qf>qj) qX=zM(ans);
if(t>.83) qX.Qj=qj;
if(!qZ&&!q9){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qX,temp*.92);
}
for(int q5=0,zC=qZ||q9?1024:448;q5<zC;++q5){
zN move=propose(qX);
if(!move.end)continue;
Sol q0;
double zu=temp*log(z7());
if(qX.test(move,zu,q0)>zu) qX.apply(move,q0);
}
}
}
qC Qo(qC ref,int qB,int qy,bool qM,double zY,
double bias,double qb,bool zS=false){
using zL=uint64_t;
if(qz()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qs],rel[qs],Qb[qs];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qM?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qB,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zp[v][u]:zp[u][v];
return n*(e.qp/qm-rho*e.zq);
};
double row[qs]={},col[qs]={};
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
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
(qM?qW[v][u]:qW[u][v]))continue;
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
struct Ze{int u,ze;};
struct End{double qK;int u,ze;};
struct Group{zL qA;End qk,qu;};
vector<Ze> history;
history.reserve(2*qy*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zL(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qy*(4*qB+8)) size*=2;
vector<int> QZ(size,-1),qx(size,-1);
vector<zL> keys(size);
qd.reserve(qy*(qB+2));
vector<Node> q1;
vector<Edge> qe;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zU;
int Qc=0;
if(zS){
q1.reserve(n*qy+1);
q1.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qy*4));
list.reserve(qy*(qB+2));
zU.resize(qy*(qB+2)+1);
}
const double Zd=(qM?-1.:1.)*n*zY*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zL need[64]={},zm[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zm[max(0,Qb[u]-k)]|=zL(1)<<p;
for(int a:(qM?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zm[d]|=zm[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zL z0=full&~g.qA;
zL qv=z0&released;
if(!(g.qA&1)) qv&=1;
for(int d=0;d<qB&&qv;++d){
zL Qk=z0&zm[d];
if(__builtin_popcountll(Qk)>=d+1){qv&=Qk;break;}
}
if(!qv)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qu.u*(n+1)];
zy crossed;
while (qv){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zL bit=zL(1)<<p;
z0^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qA)){
double s=g.qk.qK+a[u],t=g.qu.qK+b[u];
double value=max(s,t)-Zd*zv(crossed,zg[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.ze:g.qu.ze};
zL zd=(g.qA|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&qd[QZ[h]].qA!=zd) h=(h+1)&(size-1);
if(qx[h]!=k){
qx[h]=k;
keys[h]=zd;
QZ[h]=int(qd.size());
qd.push_back({zd,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qK>e.qk.qK){e.qu=e.qk;e.qk=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zS) list.push_back({Qc+int(&g-qF.data()),u,QZ[h]});
}
}
crossed=crossed+zg[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qy){
nth_element(qd.begin(),qd.begin()+qy,qd.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zS){
zL Qd=(zL(1)<<qB)-1;
for(int i=qy;i<int(qd.size());++i) if(qd[i].qA==Qd){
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
zL key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qx[h]!=k)return{};
zU[QZ[h]]=q2+i;
}
int it=0;
for(int j=Qc;j<q2;++j){
Node& qE=q1[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zU[x.zd];
if(to<0)continue;
int u=x.u;
zy q5=zg[u];
if(qM) swap(q5.zD,q5.zY);
q1[to].zD=qE.zD+q5.zD;
qe.push_back({u,to,qE.zD*q5.zY,0});
}
qE.end=qe.size();
}
Qc=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.ze});
e.ze=int(history.size())-1;
};
save(g.qk);
if(g.qu.qK>-1e75) save(g.qu);
}
qF.swap(qd);
}
qC qc;
for(int i=qF[0].qk.ze;i>=0;i=history[i].ze) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qR(qc);
if(zS&&qz()<qb) zh(q1,qe,qb,qM);
return qc;
}
void bandSearch(qC zf,int w,double qb){
if(qz()>=qb||zf.empty())return;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(65536);
qe.reserve(230000);
q1.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qs],qI[qs];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qI[j-left]=qA;
}
int nextLayer=q1.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
q1[id].begin=qe.size();
zi zD=q1[id].zD;
unsigned q3=(qA&1)?qv&~qA:qv&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qI[j]&~qA)continue;
int u=zf[left+j],zd=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=q1.size();
q1.push_back({zD+zg[u].zD,INF,0,0});
qd.push_back(zd);
}
qe.push_back({u,lookup[zd],zD*zg[u].zY,0});
}
q1[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(q1,qe,qb);
}
void remix(const qC& qc,double qb,int Qt){
qC qN[2];
int run=1+zs(6),QR=0;
for(int u:qc){
if(!zs(run)) QR^=1;
qN[QR].push_back(u);
}
Qp(qN[0],qN[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qf>qj;++k){
bool back=k%2,unique;
auto& q1=back?pre:z1;
for(int u:topo){
auto& qe=q1[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zs(i+1)]);
}
qC qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qf>qj) qR(qY(qc,back,0));
}
for(int it=0;qa.qf>qj&&qz()<qb;++it){
if(!q7.empty()){
zM work(q7);
work.zX(min(qb,qz()+.08),12);
if(qa.qf>qj) bandSearch(q7,4,qb);
if(qa.qf>qj&&qz()<qb)
Qo(q7,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qf<=qj)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q7,qb,0);
}
if(qa.qf<=qj)return;
qC qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z1[u]:pre[u];
if(!q3.empty()) qt[u]=q3[zs(q3.size())];
}
qC qc=contract(qt,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qC q0=qY(qc,dir,0);
qR(q0);
if(qa.qf<=qj)return;
if(!q0.empty()&&qz()<qb){
zM repair(q0);
repair.zX(min(qb,qz()+.04),8);
}
}
}
}
qC bundles(const qC& Qd,double jitter,bool inverse){
struct Block{
qC qc;
int rel,Qb;
double center;
bitset<qs> in,qU,qd;
};
vector<Block> q8(n);
int zT[qs],Qq[qs];
for(int k=0;k<n;++k){
int u=Qd[k];
zT[u]=u;
Qq[u]=k;
auto& b=q8[u];
b.qc={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qU=qW[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zp[u][v].qp/max(1.,Q+88000.*(n-1))-zp[u][v].zq*rho);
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
double zA=qK-.5*(row+col);
double zI=zA+.27*qK+jitter*(z7()-.5);
zI-=.12*abs(Qq[u]-Qq[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zT[u],b=zT[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qU&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qU|y.qU)&~all;
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qc) zT[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qU=pre;x.qd=z1;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qb+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qC hint;
for(auto [t,a]:sorted){
auto& qc=q8[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qY(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qs][qs];
static int qx=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qs]={},in[qs]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qp*denom-z.zq*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qJ[0][i];
in[i]=.095*in[i]+1.81*qJ[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v)-.009/n*advice[u][v];};
int z2=0; for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
bool narrow=z2<n*100;
double qm=heat/n;
int Qh[qs]={},Zc=0;
qC qF=ans;
double qU=qa.zc();
static float qr[qs][qs];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qs][qs];
vector<pair<int,int>> touched;
auto zC=[&](const qC& a){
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
zM QD(ans);
double QB=0;
while(qz()<stop){
double rent=0;
if(QW>1){
qU=QD.value.zc()-QB;
rent=(QW-1)*zn*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zM r=QD;
double zZ=QB,z9=0;
qC branch;
double zR=-1e90;
double zz=qa.zc();
++tries;++qx;
int op=0;
double ticket=z7()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zs(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zs(2);
double zt=qm*(.3+z7())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zs(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zx[list[zs(min(7,int(list.size())))]];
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
if(QW>1||(!narrow&&zs(8))){
struct Q9{
zM r;
int Qk;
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
double QV=.81+.14*z7();
int Qi=4+zs(4);
static int Qa[qs][qs];
for(int z=0;z<min(Qv,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qn=qU-.24/n;
for(int j=0;j<int(qT.size());j++){
auto& qE=qT[j];auto& p=qE.r;
int k=qE.Qk;
Qa[p.at(k-1)][p.at(k)]=qx;
double zf=p.value.zc()-qE.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qx)return;
zi Qe=mode==0?0:zv(p.qS[b]-p.qS[a],p.qS[d]-p.qS[b]);
if(mode&&p.value.qf+Qe>qj)return;
double q=zf+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qe*zn;
double val=q+QV*loss(u,v)-rent*(p.value.qf+Qe-QD.value.qf);
if(val+.3*zt<=qn)return;
val+=.3*zt*z7();
if(val<=qn)return;
int zx=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zx=r;break;}
if(zx<num&&val<=top[zx].qK)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qf+Qe,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qw+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zx==num)num=min(num+1,Qi);
while(zx&&top[zx-1].qK<val){top[zx]=top[zx-1];zx--;}
top[zx]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qK;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qs> F,G;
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
add(p.zx[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
add(1+p.zx[v],false);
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
int i=p.zx[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
int i=p.zx[u]+1;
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
if(q9)enumerate(integral_constant<int,0>{});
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
double qK=p.v.zc()-p.tax-rent*(p.v.qf-QD.value.qf);
if(qK>max(zR,qU-.16/n)){zR=qK;branch=row.qG;z9=p.tax;}
}
if(qa.zc()>zz+1e-12)break;
qT.swap(QC);
}
}else
for(int t=0;t<Qv&&qz()<stop;t++){
zN qk{};
Sol q0;
double high=-1e9,zu=-(t?.62:.48)/n;
int qd=-1;
double ze=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zN QT{};
double bias=.019/n;
auto qO=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qx||ban[y][q]==qx)return;
double zA=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zA+=qr[z][x]-qr[y][u];
else zA+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zy X=r.qS[b]-r.qS[a],Y=r.qS[c]-r.qS[b],Z=r.qS[d]-r.qS[c];
zi dc=zv(X,Y+Z)+zv(Y,Z);
zi qf=r.value.qf+dc;
if(qf>r.Qj)return;
double qp=zA-zn*(dc+3*(max(0LL,qf-qj)-max(0LL,r.value.qf-qj)));
if(qp<=zu)return;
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
double ql=qp+min(floorGap,weak)*credit+zt*z7();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>ze){
third=qu;qu=ze;ze=ql;QT=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zs(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zc)return;
Qh[i]=Zc;ze=qu=third=-1e9;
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
if(ze>-1e8){
double merit=ze+min(bias,.23*(ze-qu+(close?0:ze-third)));
if(merit>high){
high=merit;qk=QT;q0=ins;qd=send;
zu=max(zu,high-bias-floorGap*credit-zt);
}
}
};
++Zc;
int rad=narrow?17:close?7:zs(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zx[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zx[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qx;
auto [a,b,c,d]=qk;
auto qw=[&](int k){return qq[r.at(k-1)][r.at(k)];};
zZ-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qk,q0);
zZ+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.zc()>zz+1e-12){break;}
if(t>=1&&r.value.qf<=qj&&r.value.zc()-zZ>zR&&r.value.zc()-zZ>qU-.175/n){
zR=r.value.zc()-zZ;z9=zZ;branch=r.qG;
}
if(r.value.zc()<zz-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zE(ans,r.qG,zs(2),stop);
bool win=qa.zc()>zz+1e-12;
if(win){zV=0;q6=max(6,q6-2);}
else if(++zV%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zR>qU?2:.28);
if(win||zV>=340){
if(zV>=340||touched.size()>30)reset();
zV=0;qF=ans;QD=zM(ans);QB=zC(ans);qU=qa.zc()-QB;
}else if(zR+z9>zz-.86/n&&zR>qU+drift*log(z7())){
qF=move(branch);qU=zR;QB=z9;QD=zM(qF);
}
if(zV&&zV%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zs(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QB=zC(qF);qU=QD.value.zc()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zJ-.015;
double qg=min(hard,max(qz()+.75,zJ*.35));
if(!qh) QA(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qg=hard-.02;
if(range>=n*95&&(qh||q9))qg=min(qg,qz()+.61);
if(qa.qf>qj) rescue(hard);
if(qa.qf>qj||qz()>=qg)return;
QQ();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qg*.28));
if(q9){
for(int t=0;t<3&&!Qm&&qz()<qg*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qg*.30,qz()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zM Zb(ans);
Zb.zX(min(qg,qz()+.14),16);
if(q9&&qh) zK(min(qg,qz()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zR=!qh&&z2<75*n;
qC Qg=q7;
if(!qh&&z4.qf<qj-qj/200){
for(int q5=0;q5<4&&qz()<qg*.13;++q5){
qC qc=bundles(q5<2?q7:ans,.02+q5*.019,q5%2);
if(eval(qc).qf>qj)continue;
zM zw(qc);
qR(qc);
zw.zX(min(qg,qz()+.023),5);
zE(ans,zw.qG,q5%2,min(qg,qz()+.012));
}
}
double QX=qa.zc();
int zV=0;
for(int qo=0;qz()<qg;++qo){
if(qa.zc()>QX+1e-8){QX=qa.zc();zV=0;}
else ++zV;
if(zV>=5&&qz()>.94&&(n<=68||z2<=9*n))break;
bool qZ=!q9&&z4.qf>=qj-qj/200;
if(zR&&!qZ&&qz()<qg){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qC zw=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qg,qz()+.50),true);
if(eval(zw).qf<=qj){
zM tune(zw);
tune.zX(min(qg,qz()+.03),5);
}
}
if(!qh&&qz()<qg){
int w=qZ?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qg,qz()+(qZ?.25:.12)));
}
if(qZ&&!qh&&qz()<qg){
int qB=qo%3==0?14:qo%3==1?21:10;
int qy=min(520,106000/n);
Qo(qo%3==0?q7:ans,qB,qy,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qg,qz()+.49),true);
}
if(qo&&!qh){
double qb=min(qg,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qZ?10:2);
}
if(q9&&qh&&qo) zK(min(qg,qz()+.15));
qC old=ans;
qC qc=ans;
if(qo%4==2&&(qZ||qh||qo>4)){
qC qu=(!qZ&&!qh)?
bundles(q7,.1,zs(2)):qY(q7,zs(2),.6+z7()*2.);
Sol v=eval(qu);
if(v.qf<=qj){
qR(qu);
qc=move(qu);
} else if(qZ) qc=q7;
}
if(qo&&qh&&qo%3==1){
qC qu=matching(max(1,Q+qa.qe.qp),q9?0.:5.,.02*z7(),min(qg,qz()+.12));
if(eval(qu).qf<=qj){
qR(qu);
qc=move(qu);
}
}
zM work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!q9&&!qZ) slice*=.62;
if(qZ) slice*=.83;
if(qZ&&!qh) slice*=.45;
if(zR&&!qZ) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qg-reserve,qz()+slice),qo);
if(!qh&&qz()<qg){
double qb=min(qg,qz()+.050);
zE(ans,work.qG,qo&1,qb);
zE(ans,Qg,!(qo&1),qb);
zE(ans,old,qo&1,qb);
Qg=work.qG;
}
if(qz()>=qg-reserve-.001&&reserve>0){
bandSearch(ans,4,qg);
break;
}
zM polish(ans);
polish.zX(min(qg,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qf<=qj)Zf(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
