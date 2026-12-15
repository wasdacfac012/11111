#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zj = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qs = 501;
constexpr zj INF = (1LL<<61);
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
size_t q3=0,size=0;
int qd(){
if(q3==size){
size=fread(buffer,1,sizeof buffer,stdin);
q3=0;
if(!size)return -1;
}
return buffer[q3++];
}
zj qV(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zj value=0;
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
} q1;
struct Link{
int qp=0,zr=0;
Link operator+(Link b) const{ return{qp+b.qp,zr+b.zr}; }
Link operator-(Link b) const{ return{qp-b.qp,zr-b.zr}; }
};
struct zy{
zj zD=0,zY=0;
zy operator+(zy b) const{ return{zD+b.zD,zY+b.zY}; }
zy operator-(zy b) const{ return{zD-b.zD,zY-b.zY}; }
};
zj zv(zy a,zy b){ return b.zD*a.zY-a.zD*b.zY; }
int n,Q,Lo[qs],Hi[qs];
zj qj,zk;
double zo;
zy zh[qs];
Link zq[qs][qs];
qC pre[qs],z1[qs],topo;
bitset<qs> qW[qs],succs[qs];
bool qh=true,za=true;
struct Sol{
zj qf=INF;
Link qe;
double zd() const{
return log(max(1e-100,double(Q+qe.qp))) - qf*zo - qe.zr*rho;
}
bool beats(const Sol& qu) const{
if(qf==INF)return false;
if(qf>qj||qu.qf>qj)return qf<qu.qf;
return zd()>qu.zd()+1e-13;
}
};
Sol qa,z4;
qC ans,q8;
bool readProblem(){
n=q1.qV();
if(n<1||n>=qs)return false;
zj Q4=q1.qV();
qj=q1.qV();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=q1.qV(true);
zh[i]={q1.qV(),q1.qV()};
zk+=Q4*zh[i].zY+q1.qV()*zh[i].zD;
if(zv(zh[i],zh[0])) za=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qp=q1.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zr=q1.qV(true);
int m=q1.qV();
qh=(m==0);
while (m--){
int u=q1.qV()-1,v=q1.qV()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qO(n);
for(int u=0;u<n;++u){
Lo[u]=q1.qV()-1;
Hi[u]=q1.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qO[u]=pre[u].size();
if(!qO[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qW[u].count()));
for(int v:z1[u]){
qW[v]|=qW[u];
qW[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qO[v]) topo.push_back(v);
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
Sol value{zk,{}};
zj context=0;
bitset<qs> Qh;
int zb=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qf+=context*zh[u].zY;
context+=zh[u].zD;
value.qe=value.qe+zq[zb][u];
zb=u;
}
return value;
}
void qP(const qC& qc){
Sol v=eval(qc);
if(v.qf<z4.qf){
z4=v;
q8=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qI(n),qv(n),q7(all+1);
vector<zj> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q7[qA]=q7[qA&(qA-1)]+zh[__builtin_ctz(qA)].zD;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qv[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q7[qA]*zh[u].zY);
}
}
qC zB;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qd]+q7[qA]*zh[u].zY){
zB.push_back(u);
qA=qd;
break;
}
}
}
qP(zB);
if(n>11)return false;
zB.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qU)->void{
if((++calls&4095)==0&&qz()>zJ*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qP(zB);
return;
}
for(int s=qv[zB.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qd=z3|(1<<u);
zj qf=cur.qf+q7[z3]*zh[u].zY;
if(qI[u]&~z3||qf+tail[qd]>qj)continue;
zB.push_back(u);
visit(visit,qd,{qf,cur.qe+zq[qU][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zk,{}},n);
return done;
}
qC qY(const qC& hint,bool qi,double focus){
vector<int> Qb(n),rel(n),QE(n),qO(n),z6(n);
for(int k=0;k<n;++k){
int u=hint[k];
z6[u]=qi?n-1-k:k;
rel[u]=qi?n-1-Hi[u]:Lo[u];
Qb[u]=qi?n-1-Lo[u]:Hi[u];
++QE[Qb[u]];
qO[u]=(qi?z1[u]:pre[u]).size();
}
for(int i=0,zC=0;i<n;++i){
zC+=QE[i];
QE[i]=i+1-zC;
}
qC result;
int zb=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qO[u]||rel[u]>i||Qb[u]>bound)continue;
Link zP=qi?zq[u][zb]:zq[zb][u];
double bid=-double(z6[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zr)+.04*z7());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qO[pick]=-1;
for(int v:(qi?pre[pick]:z1[pick])) --qO[v];
for(int j=i+1;j<Qb[pick];++j) --QE[j];
result.push_back(pick);
zb=pick;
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
vector<zy> size(zh,zh+n);
vector<qC> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qC qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zj zA=u<0?0:zv(size[u],size[v]);
if(u<0||(qi?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qX:q9[qt[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qi) reverse(qX.begin(),qX.end());
return qX;
}
void Qp(const qC& a,const qC& b,double zn,int Qt){
if(a.empty()||b.empty()||qz()>=zn)return;
const qC* qR[2]={&a,&b};
int QR[qs],where[qs],qI[qs]={};
int count[2]={int(a.size()),int(b.size())};
zj zD[2][qs]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*qR[s])[j];
QR[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zh[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zC=(count[0]+1)*stride;
struct Step{ zj qH; int u,to; };
struct Cell{
zj low=INF;
Step move[2];
int qO=0;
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
int u=(*qR[s])[index],to=at+(s?1:stride);
if(zx<Lo[u]||zx>Hi[u]||qI[u]>zx-index||grid[to].low==INF)continue;
zj qr=zh[u].zY*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qO++]={qr,u,to};
}
for(int k=0;k<state.qO;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zj Qu=qj-zk-grid[0].low;
qC qc;
for(int at=0;at!=zC-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qu<0)return;
vector<array<double,2>> value(zC);
double zI=1,low=1,high=0;
for(int it=0;it<Qt&&qz()<zn;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zq[u][v].qp/qm-zq[u][v].zr*rho; };
for(int at=zC-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qO;++k){
const Step& x=cell.move[k];
const auto& ze=grid[x.to];
double future=ze.qO ? -1e100:0.;
for(int h=0;h<ze.qO;++h)
future=max(future,zP(x.u,ze.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qH*zo;
}
}
int zb=n;
zj qL=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zC-1;){
auto& cell=grid[at];
int k=0;
if(cell.qO==2){
k=value[at][1]+zP(zb,cell.move[1].u)>value[at][0]+zP(zb,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
zb=x.u;
qc.push_back(zb);
at=x.to;
}
qP(qc);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qp==qm)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zp,const qC& qd){
int a[3][qs],l[3]={},id[qs],at[qs],need[qs][3]={};
zj sum[3][qs]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zp[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zh[u].zD;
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
zj t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zr*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zh[u].zD)*zh[u].zY*zo*zY;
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
Sol r=eval(q);qP(q);
if(r.qf>qj){zY*=10;continue;}
if(zY>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qs],QW=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double zb){
double QY[2][qs]={};
for(int h=0;h<Qt&&qz()<zb;h++){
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
qC qR=topo;
sort(qR.begin(),qR.end(),[](int u,int v){return zv(zh[u],zh[v])>0;});
zy qS[qs];
int zx[qs];
for(int i=0;i<n;i++)zx[qR[i]]=i,qS[i+1]=qS[i]+zh[qR[i]];
static float val[qs][qs],qf[qs][qs];
double d=max(1.,Q+86000.*(n-1)),r[qs][4]={},c[qs][4]={};
for(int u=0;u<n;u++)for(int v=0;v<n;v++){
val[u][v]=-1e7;
if(u==v||qW[u][v]||Hi[u]+1<Lo[v]||Lo[u]+1>Hi[v]||(succs[u]&qW[v]).any())continue;
int i=min(zx[u],zx[v]),j=max(zx[u],zx[v]),k=(i+j+1)/2;
double tax=za?0:n*zo*(zv(zh[qR[i]],qS[k]-qS[i+1])+zv(qS[j]-qS[k],zh[qR[j]])+max(0LL,-zv(zh[u],zh[v])));
qf[u][v]=min(1.,tax);
double a=val[u][v]=n*(zq[u][v].qp/d-rho*zq[u][v].zr)-.52*qf[u][v],b=a;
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
double F0[]={1,z,a+b,abs(a-b),max(0.,a)+max(0.,b),e+f,abs(e-f),t,sqrt(t),max(0.,e)+max(0.,f),p,w,s,s*s,w*(a+b),w*z,za?z:0.,za?a+b:0.,qh?t:0.,succs[u][v]?1.:0.};
consume(u,v,F0);
}
}
static float likelihood[qs][qs];
void forecast(){
static bool set=false;
if(set||n<50)return;
set=true;
const short weights[272]={354,-2721,-124,1014,-182,2392,-297,2161,2870,197,23,79,-122,-434,70,-1223,398,-578,-2184,441,697,-3528,-341,1718,-1636,1506,-96,2015,-2920,1587,1063,928,-15,34,738,-1584,1375,-1566,440,-72,238,2081,742,241,305,-1479,-808,-1268,4270,1030,1109,-1266,-5,-74,-300,-921,-1712,-299,147,655,858,-2718,1759,76,660,1193,-161,1155,-132,-2110,736,1147,107,-2216,-778,487,2289,-657,-1129,464,431,-1476,1122,706,3,999,735,813,600,1759,285,578,-1251,-281,-993,1109,540,755,-1727,329,-1235,-811,1946,156,-6,-862,-592,-608,4138,-109,-1201,1013,-13,-1363,-1102,1289,3519,-1821,1277,-186,-438,215,-46,-259,-1004,-1448,-1509,-1656,312,-5049,109,150,-43,-2458,450,396,614,-410,1982,-684,-593,2545,102,135,155,-1548,850,-92,1003,666,-388,-257,-617,2057,1173,-253,944,-1312,-586,126,-729,3365,-491,950,-551,-1067,-624,-3679,1637,-226,-202,-364,33,575,-448,-478,2785,-1726,252,-350,551,-2722,1545,-893,-690,612,369,-738,262,-777,731,1087,47,-456,-2011,1066,932,-840,577,475,-61,652,1453,-671,-1802,-569,-189,-2037,-1775,904,-853,1145,71,3158,180,1395,920,-1621,-1071,-632,-1108,52,1083,946,-673,286,929,-1185,2938,232,-561,863,162,782,-568,-329,3038,-1889,2708,-12,1450,2358,-2751,2192,768,-2445,-722,-763,-1688,1878,-2371,-1482,0,6908,3578,-786,-1602,1179,-1217,4327,990,-1932,-606,734,138,-473,284,-1133,-345,-668,-2526,285};
float W[272];for(int i=0;i<272;i++)W[i]=weights[i]/1024.f;
double row[qs]={},col[qs]={};
for(int i=0;i<n;i++)fill_n(likelihood[i],n,0.f);
predict([&](int u,int v,double* q1){
if(q1[2]<-.7&&q1[1]<.12)return;
float x[20];for(int j=0;j<20;j++)x[j]=q1[j];
float z=0;
for(int i=0;i<12;i++){
float g0=0,g1=0,g2=0,g3=0;
for(int j=0;j<20;j+=4){
g0+=x[j]*W[i*20+j];
g1+=x[j+1]*W[i*20+j+1];
g2+=x[j+2]*W[i*20+j+2];
g3+=x[j+3]*W[i*20+j+3];
}
float p=g0+g1+g2+g3;
z+=W[240+i]*p/(1+abs(p));
}
for(int i=0;i<20;i++)z+=W[252+i]*x[i];
float a=exp(clamp(z,-35.f,35.f));likelihood[u][v]=a;row[u]+=a;col[v]+=a;
});
for(int u=0;u<n;u++)for(int v=0;v<n;v++){
double w=likelihood[u][v];
likelihood[u][v]=w<=0?-4:clamp(log(w/sqrt(row[u]*col[v]))+2.25,-4.,2.25);
}
}
void braid(qC zp,const qC& qd,int qy,double zY,double qb,bool rev,double Q2){
int m=zp.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qs],id[qs],Qb[qs],Qn[qs],Qs[qs]={};
qC qR[96];
zy suf[qs];
for(int i=0;i<m;i++){
auto& l=qR[i];
for(int u=zp[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int zb=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=zb;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zy a=zh[u];if(rev)swap(a.zY,a.zD);
suf[u]=suf[zb]+a;Qs[u]=Qs[zb]+1;zb=u;
}
}
static zj D[qs][qs],qH[qs][qs];
static double link[qs][qs];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zj zg=zk;
for(int i=0;i<m;i++)for(int u:qR[i]){
zg+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].zY;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(qR[i].size())-1;a>=0;a--)for(int b=int(qR[j].size())-1;b>=0;b--){
int u=qR[i][a],v=qR[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qW[x])[y]||Qn[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].zY;
};
zj x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zg+=D[qR[i][0]][qR[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qp/qm-e.zr*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?qW[j][i]:qW[i][j])||Qn[i]+1>Qb[j]||Qn[j]>Qb[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qs][qs],Z[qs][qs],P[qs][qs];
bool efit=m>=5&&m<=25;
if(efit){
forecast();
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]+=.0065/n*(rev?likelihood[j][i]:likelihood[i][j]);
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zo*n*zY;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:qW[p])[q]||Qn[p]+1>Qb[q]||Qn[q]>Qb[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(qR[i].size())-1;a>=0;a--)for(int b=int(qR[j].size())-1;b>=0;b--){
int u=qR[i][a],v=qR[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qU,zb;zj qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qU,u;};
vector<Record> hist;hist.reserve(2*qy*n);
State first{};first.alt=nil;first.top={0,-1,n,zg};
for(int i=0;i<m;i++)first.Qy[i]=qR[i][0];
vector<State> qT(1,first),zQ;
int size=1;while(size<2*m*qy)size*=2;
vector<int> qx(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qy);
uint64_t QN[qs],zw=67438199;
for(int i=0;i<n;i++){zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;QN[i]=zw;}
double Zd=zY*zo;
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
zj c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.zb][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.zb][u]:-1e90;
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
hist.push_back({e->qU,e->zb});e->qU=hist.size()-1;
}
}
qT.swap(zQ);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
qC qc;
for(int k=e.qU;k>=0;k=hist[k].qU)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QH(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qY(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qf<=qj;
if(smallProblem())return true;
qC qt=cover();
qC qd(n,-1),zp;
for(int u=0;u<n;++u){
if(qt[u]<0) zp.push_back(u);
else qd[qt[u]]=u;
}
if(zp.size()==1)return qa.qf<=qj;
if(zp.size()==3&&weave(zp,qd))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zp.size()>=4&&int(zp.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zp.size();
int qy=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zp,qd,z?qy:qy/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zp.size()==2){
qC qR[2];
for(int s=0;s<2;++s)
for(int u=zp[s];u>=0;u=qd[u]) qR[s].push_back(u);
Qp(qR[0],qR[1],min(zJ*.65,qz()+.25),22);
}
if(za)return false;
qC z6(n);
for(int k=0;k<n;++k) z6[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zJ*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q4=back?z1[u]:pre[u];
for(int p:q4){
int& old=forest[u];
if(old<0||(back?z6[p]<z6[old]:z6[p]>z6[old])) old=p;
}
}
bool unique=false;
qC qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z6[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qf==qj&&unique)return true;
if(v.qf>qj){
qP(qY(qc,back,0));
qP(qY(qc,!back,0));
}
if(qa.qf<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zv(zh[x],zh[y])>0;});
qP(qY(ql,false,0));
qP(qY(ql,true,0));
return false;
}
bool Qm=false;
qC matching(double qm,double zY,double noise,double qb,const vector<qC>& pieces={}){
const bool q5=!pieces.empty();
int m=q5?int(pieces.size()):n+1;
auto expand=[&](const qC& qd){
qC qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q5) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q5){
Link e=zq[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zr-e.qp/qm;
continue;
}
double w=rho*zq[u][v].zr-zq[u][v].qp/qm;
if(u<n&&v<n){
if(qW[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zY*max(0LL,-zv(zh[u],zh[v]))*zo;
}
qr(u,v)=w+noise*z7()/n;
}
vector<int> zT(m,-1),qd(m,-1),qU(m);
vector<double> zl(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zu=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zG=-1;
double QJ=0;
while (u!=-1){
double zg=u==QG?0:QJ-qr(u,qd[u])+zl[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zg+qr(u,j)-zl[j];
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
for(int j=0;j<m;++j) if(done[j]) zl[j]+=qD[j]-QJ;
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
if(za&&zY==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q5) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zq[qc[i-1]][qc[i]];
internal+=rho*e.zr-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qz()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z4.qf*zo;
if(Q1<=qa.zd()+1e-12)return;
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
qP(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zT;
auto oldPotential=zl;
int QM=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zT[v]=-1;
forbidden[u*m+v]=1;
double zu=qr(u,v)-zl[v]+Q1-qa.zd();
if(augment(u,zu)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zT=oldOwner;
zl=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q5&&leafBound<=qa.zd()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z5(m,-1);
int zm=0;
for(int i=0;i<m;++i) if(z5[i]<0){
for(int j=i;z5[j]<0;j=qd[j]) z5[j]=zm;
++zm;
}
priority_queue<Join> Q3;
auto qN=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qd[u],y=qd[v];
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zm>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zm>1){
if(qz()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z5[u]==z5[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qd[u],qd[v]);
--zm;
for(int i=0;i<m;++i){ qN(u,i);qN(v,i); }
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
auto zP=[&](int u,int v){return n*(zq[u][v].qp/qm-rho*zq[u][v].zr);};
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
qP(matching(qm,0.,0.,min(qb,qz()+.014),QO));
}
}
struct Node{
zj zD,zW;
int begin,end;
};
struct Edge{
int u,to;
zj qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qf<=qj&&upperLog<=qa.zd()+1e-11;
}
void zi(vector<Node>& q2,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QL=[&](const qC& zB,zj=INF){
if(qM) qP(qC(zB.rbegin(),zB.rend()));
else qP(zB);
};
int end=q2.size()-1;
q2[end].zW=0;
for(int i=end-1;i>=0;--i){
Node& qE=q2[i];
int qP=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(q2[x.to].zW==INF)continue;
x.qH+=q2[x.to].zW;
qE.zW=min(qE.zW,x.qH);
qe[qP++]=x;
}
qE.end=qP;
for(int j=qE.begin;j<qE.end;++j) qe[j].qH-=qE.zW;
}
if(q2[0].zW>=INF)return;
const zj Qj=qj-zk-q2[0].zW;
qC qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q2[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qj);
if(Qj<0)return;
vector<zj> QF(q2.size(),INF);
QF[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qE=q2[i];
int begin=qE.begin;
qE.begin=z3;
if(QF[i]<=Qj) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zj qr=QF[i]+x.qH;
if(qr>Qj)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z3++]=x;
}
qE.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zj lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zF=[&](int u,int v){
if(qM) swap(u,v);
return zq[u][v].qp/qm-rho*zq[u][v].zr;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qE=q2[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=q2[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zF(x.u,qe[p].u));
x.value=qk-lambda*zo*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zj zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qE=q2[i];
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
zj left=Qj;
qc.clear();
int zb=n;
for(int i=0;i!=end;){
const Node& qE=q2[i];
int Ql=-1;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zF(zb,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qH;
zb=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zo*(double(Qj)-qj-lambda*zO+(lambda-1)*Qj);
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
const double q3=log(qm)-1.+Q/qm-(qj-Qj)*zo;
double zG=qa.zd()-q3;
struct Label{ double zF; zj money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qU,zj cash,double qK)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qK>zG+1e-12){
QL(qc);
zG=qa.zd()-q3;
}
return;
}
pair<double,int> z8[64];
int count=0;
for(int p=q2[qE].begin;p<q2[qE].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zF(qU,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zo<=zG+1e-12)continue;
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
zj rest=cash-x.qH;
double zH=qK+zF(qU,x.u)-x.qH*zo;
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
vector<Node> q2(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qx(65536,-1);
int zg=0;
for(int k=0;k<n;++k){
qC qL;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zQ.clear();
int QS=q2.size();
for(const auto& p:qT){
if((zg&255)==0&&(qz()>qb||qe.size()>680000||q2.size()>240000))return;
q2[zg].begin=int(qe.size());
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
q2.push_back({q2[zg].zD+zh[u].zD,INF,0,0});
}
qe.push_back({u,QS+table[h],q2[zg].zD*zh[u].zY,0});
}
q2[zg].end=int(qe.size());
++zg;
}
if(zQ.empty())return;
qT.swap(zQ);
}
if(qz()<qb&&qT.size()==1) zi(q2,qe,qb,false,true);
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
zj Qj;
explicit zM(qC zB):qG(move(zB)),value(eval(qG)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zx[u]=k;
qS[k+1]=qS[k]+zh[u];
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
zj Qe=0;
if(!za){
zy left=qS[b]-qS[a],middle=qS[c]-qS[b],right=qS[d]-qS[c];
Qe=zv(left,middle+right)+zv(middle,right);
}
zj qf=value.qf+Qe;
if(qf>Qj)return qn;
int Qy=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zA=zq[Qy][u]+zq[y][tail]-zq[Qy][x]-zq[v][tail];
if(b==c) zA=zA+zq[v][x]-zq[y][u];
else{
int f=qG[b],l=qG[c-1];
zA=zA+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qe*zo+rho*zA.zr;
if(qf>qj||value.qf>qj)
charge+=qw*zo*(max(0LL,qf-qj)-max(0LL,value.qf-qj));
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
if(value.beats(qa)||value.qf<z4.qf) qP(qG);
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
void QQ(){forecast();
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qz()<1.14;
if(pr&&!za&&qj>=z4.qf&&qj-z4.qf<=qj/82)
QW=clamp(.047*qj/(qj-z4.qf+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qf<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zv(zh[i],zh[j])>0;});
int loc[qs];
zy cum[qs];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zh[s[i]];}
static float ql[qs][qs];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zr-zq[i][j].qp/qm;
if(!za){
zy p=zh[i]+zh[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zv(zh[s[k]],p)>0) l=k+1;
else h=k;
}
zj d=zv(zh[s[a]],cum[l]-cum[a+1])+zv(cum[b]-cum[l],zh[s[b]]);
if(loc[i]>loc[j])d+=zv(zh[j],zh[i]);
z+=d*zo*.95*QW;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return qW[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qW[j]).any()?0.:-double(ql[i][j]);},za?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qW[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qW[j]).any())continue;
ranks.emplace_back(ql[i][j]-.024/n*likelihood[i][j],v);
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
return zq[a][b].qp*slope-zq[a][b].zr*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zy load=r.qS[e]-r.qS[i];
double zc[qs];
zj spare=r.Qj-r.value.qf;
zc[i]=insert(r.at(i-1),r.at(e));
double qk=zc[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zj qr=zv(r.qS[i]-r.qS[j],load);
zc[j]=qr<=spare?insert(r.at(j-1),u)-qr*zo:-1e80;
qk=max(qk,zc[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zj qr=zv(load,r.qS[j+len]-r.qS[e]);
zc[j]=qr<=spare?insert(u,r.at(j+len))-qr*zo:-1e80;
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
vector<Node> q2;
vector<Edge> qe;
q2.reserve(12*n);
qe.reserve(20*n);
q2.push_back({0,INF,0,0});
int index[qs]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int q3=q2.size();
qd.clear();
for(auto Q6:qT){
int x=Q6.x,y=Q6.y;
q2[at].begin=int(qe.size());
auto extend=[&](int u){
int zx=qi?n-1-k:k;
if(zx<Lo[u]||zx>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zy q6=zh[u];
if(qi) swap(q6.zD,q6.zY);
if(index[i]<q3){
index[i]=int(q2.size());
q2.push_back({q2[at].zD+q6.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q2[at].zD*q6.zY,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q2[at++].end=int(qe.size());
}
if(qd.empty())return;
qT.swap(qd);
}
zi(q2,qe,qb,qi);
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
auto qN=[&](zN m){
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
qN({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qN({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qN({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qN({j,k+1-h,k+1-h,k+1});
}
}
if(qk.end) r.apply(qk,pick);
}
void Za(zM& qX,double qb,int qo){
double begin=qz();
if(qb<=begin)return;
bool qZ=!za&&z4.qf>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(za&&qh) heat*=.48;
if(!za&&qh&&!qo) heat=.094/n;
if(!qZ&&!za&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qX.qG;
qX.Qj=qZ&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qZ||za?-4.35:qo?-1.55:-2.15)*t);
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
if(!qZ&&!za){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qX,temp*.92);
}
for(int q6=0,zC=qZ||za?1024:448;q6<zC;++q6){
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
const Link& e=qM?zq[v][u]:zq[u][v];
return n*(e.qp/qm-rho*e.zr);
};
double row[qs]={},col[qs]={};
for(int q6=0;q6<4&&bias>0;++q6){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qB-1);
int right=a==n?n:min(n,loc[a]+2*qB+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q6&1)?b:a,v=(q6&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
(qM?qW[v][u]:qW[u][v]))continue;
double z=worth(u,v)-((q6&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q6&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q5((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q5[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Ze{int u,zf;};
struct End{double qK;int u,zf;};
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
vector<Node> q2;
vector<Edge> qe;
struct Proposal{int from,u,ze;};
vector<Proposal> list;
vector<int> zU;
int Qc=0;
if(zS){
q2.reserve(n*qy+1);
q2.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qy*4));
list.reserve(qy*(qB+2));
zU.resize(qy*(qB+2)+1);
}
const double Zd=(qM?-1.:1.)*n*zY*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zL need[64]={},zn[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zn[max(0,Qb[u]-k)]|=zL(1)<<p;
for(int a:(qM?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zn[d]|=zn[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zL z0=full&~g.qA;
zL qv=z0&released;
if(!(g.qA&1)) qv&=1;
for(int d=0;d<qB&&qv;++d){
zL Qk=z0&zn[d];
if(__builtin_popcountll(Qk)>=d+1){qv&=Qk;break;}
}
if(!qv)continue;
const double* a=&q5[g.qk.u*(n+1)];
const double* b=&q5[g.qu.u*(n+1)];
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
double value=max(s,t)-Zd*zv(crossed,zh[u]);
if(k==n-1) value+=q5[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zf:g.qu.zf};
zL ze=(g.qA|bit)>>1;
int h=int((ze*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&qd[QZ[h]].qA!=ze) h=(h+1)&(size-1);
if(qx[h]!=k){
qx[h]=k;
keys[h]=ze;
QZ[h]=int(qd.size());
qd.push_back({ze,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qK>e.qk.qK){e.qu=e.qk;e.qk=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zS) list.push_back({Qc+int(&g-qF.data()),u,QZ[h]});
}
}
crossed=crossed+zh[u];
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
int q3=q2.size();
q2.resize(q3+qd.size(),{0,INF,0,0});
fill(zU.begin(),zU.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qx[h]!=k)return{};
zU[QZ[h]]=q3+i;
}
int it=0;
for(int j=Qc;j<q3;++j){
Node& qE=q2[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zU[x.ze];
if(to<0)continue;
int u=x.u;
zy q6=zh[u];
if(qM) swap(q6.zD,q6.zY);
q2[to].zD=qE.zD+q6.zD;
qe.push_back({u,to,qE.zD*q6.zY,0});
}
qE.end=qe.size();
}
Qc=q3;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zf});
e.zf=int(history.size())-1;
};
save(g.qk);
if(g.qu.qK>-1e75) save(g.qu);
}
qF.swap(qd);
}
qC qc;
for(int i=qF[0].qk.zf;i>=0;i=history[i].zf) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qP(qc);
if(zS&&qz()<qb) zi(q2,qe,qb,qM);
return qc;
}
void bandSearch(qC zg,int w,double qb){
if(qz()>=qb||zg.empty())return;
vector<Node> q2;
vector<Edge> qe;
q2.reserve(65536);
qe.reserve(230000);
q2.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qs],qI[qs];
for(int k=0;k<n;++k) where[zg[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zg[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qI[j-left]=qA;
}
int nextLayer=q2.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zg[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
q2[id].begin=qe.size();
zj zD=q2[id].zD;
unsigned q4=(qA&1)?qv&~qA:qv&1;
for(;q4;q4&=q4-1){
int j=__builtin_ctz(q4);
if(qI[j]&~qA)continue;
int u=zg[left+j],ze=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(ze)>>w)>(w==7?2:1))continue;
if(lookup[ze]<nextLayer){
lookup[ze]=q2.size();
q2.push_back({zD+zh[u].zD,INF,0,0});
qd.push_back(ze);
}
qe.push_back({u,lookup[ze],zD*zh[u].zY,0});
}
q2[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zi(q2,qe,qb);
}
void remix(const qC& qc,double qb,int Qt){
qC qR[2];
int run=1+zs(6),QR=0;
for(int u:qc){
if(!zs(run)) QR^=1;
qR[QR].push_back(u);
}
Qp(qR[0],qR[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qf>qj;++k){
bool back=k%2,unique;
auto& q2=back?pre:z1;
for(int u:topo){
auto& qe=q2[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zs(i+1)]);
}
qC qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qf>qj) qP(qY(qc,back,0));
}
for(int it=0;qa.qf>qj&&qz()<qb;++it){
if(!q8.empty()){
zM work(q8);
work.zX(min(qb,qz()+.08),12);
if(qa.qf>qj) bandSearch(q8,4,qb);
if(qa.qf>qj&&qz()<qb)
Qo(q8,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qf<=qj)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q8,qb,0);
}
if(qa.qf<=qj)return;
qC qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q4=back?z1[u]:pre[u];
if(!q4.empty()) qt[u]=q4[zs(q4.size())];
}
qC qc=contract(qt,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qC q0=qY(qc,dir,0);
qP(q0);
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
vector<Block> q9(n);
int zT[qs],Qq[qs];
for(int k=0;k<n;++k){
int u=Qd[k];
zT[u]=u;
Qq[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qU=qW[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zq[u][v].qp/max(1.,Q+88000.*(n-1))-zq[u][v].zr*rho);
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
auto& x=q9[a];auto& y=q9[b];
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
auto& b=q9[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qb+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qC hint;
for(auto [t,a]:sorted){
auto& qc=q9[a].qc;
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
Link z=zq[u][v];return z.qp*denom-z.zr*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qJ[0][i];
in[i]=.095*in[i]+1.81*qJ[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v)-.011/n*likelihood[u][v];};
int z2=0; for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
bool narrow=z2<n*100;
double qm=heat/n;
int Qh[qs]={},Zc=0;
qC qF=ans;
double qU=qa.zd();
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
int zV=0,q7=6;
zM QD(ans);
double QB=0;
while(qz()<stop){
double rent=0;
if(QW>1){
qU=QD.value.zd()-QB;
rent=(QW-1)*zo*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zM r=QD;
double zZ=QB,z9=0;
qC branch;
double zR=-1e90;
double zz=qa.zd();
++tries;++qx;
int op=0;
double ticket=z7()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zs(q7);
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
double zg=p.value.zd()-qE.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qx)return;
zj Qe=mode==0?0:zv(p.qS[b]-p.qS[a],p.qS[d]-p.qS[b]);
if(mode&&p.value.qf+Qe>qj)return;
double q=zg+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qe*zo;
double val=q+QV*loss(u,v)-rent*(p.value.qf+Qe-QD.value.qf);
if(val+.3*zt<=qn)return;
val+=.3*zt*z7();
if(val<=qn)return;
int zx=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zx=r;break;}
if(zx<num&&val<=top[zx].qK)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qf+Qe,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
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
if(za)enumerate(integral_constant<int,0>{});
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
double qK=p.v.zd()-p.tax-rent*(p.v.qf-QD.value.qf);
if(qK>max(zR,qU-.16/n)){zR=qK;branch=row.qG;z9=p.tax;}
}
if(qa.zd()>zz+1e-12)break;
qT.swap(QC);
}
}else
for(int t=0;t<Qv&&qz()<stop;t++){
zN qk{};
Sol q0;
double high=-1e9,zu=-(t?.62:.48)/n;
int qd=-1;
double zf=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zN QT{};
double bias=.019/n;
auto qN=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qx||ban[y][q]==qx)return;
double zA=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zA+=qr[z][x]-qr[y][u];
else zA+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zy X=r.qS[b]-r.qS[a],Y=r.qS[c]-r.qS[b],Z=r.qS[d]-r.qS[c];
zj dc=zv(X,Y+Z)+zv(Y,Z);
zj qf=r.value.qf+dc;
if(qf>r.Qj)return;
double qp=zA-zo*(dc+3*(max(0LL,qf-qj)-max(0LL,r.value.qf-qj)));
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
if(ql>zf){
third=qu;qu=zf;zf=ql;QT=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zs(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zc)return;
Qh[i]=Zc;zf=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qG[a-k]]<b-k)break;
qN({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qG[a+k]]>a)continue;
qN({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qG[b-k-1]]<b-1)continue;
qN({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qN({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qN({a,a+2,b,b+2});
if(!close){qN({a,a+1,b,b+2});qN({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qN({a,a+1,b,b+i});
qN({a,a+2,b,b+i});
if(b-a>i){qN({a,a+i,b,b+1});qN({a,a+i,b,b+i});}
}
}
}
}
if(zf>-1e8){
double merit=zf+min(bias,.23*(zf-qu+(close?0:zf-third)));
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
if(qa.zd()>zz+1e-12){break;}
if(t>=1&&r.value.qf<=qj&&r.value.zd()-zZ>zR&&r.value.zd()-zZ>qU-.175/n){
zR=r.value.zd()-zZ;z9=zZ;branch=r.qG;
}
if(r.value.zd()<zz-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zE(ans,r.qG,zs(2),stop);
bool win=qa.zd()>zz+1e-12;
if(win){zV=0;q7=max(6,q7-2);}
else if(++zV%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zR>qU?2:.28);
if(win||zV>=340){
if(zV>=340||touched.size()>30)reset();
zV=0;qF=ans;QD=zM(ans);QB=zC(ans);qU=qa.zd()-QB;
}else if(zR+z9>zz-.86/n&&zR>qU+drift*log(z7())){
qF=move(branch);qU=zR;QB=z9;QD=zM(qF);
}
if(zV&&zV%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zs(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QB=zC(qF);qU=QD.value.zd()-QB;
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
if(range>=n*95&&(qh||za))qg=min(qg,qz()+.61);
if(qa.qf>qj) rescue(hard);
if(qa.qf>qj||qz()>=qg)return;
QQ();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qg*.28));
if(za){
for(int t=0;t<3&&!Qm&&qz()<qg*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qP(matching(denom,0.,0.,min(qg*.30,qz()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zM Zb(ans);
Zb.zX(min(qg,qz()+.14),16);
if(za&&qh) zK(min(qg,qz()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zR=!qh&&z2<75*n;
qC Qg=q8;
if(!qh&&z4.qf<qj-qj/200){
for(int q6=0;q6<4&&qz()<qg*.13;++q6){
qC qc=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qc).qf>qj)continue;
zM zw(qc);
qP(qc);
zw.zX(min(qg,qz()+.023),5);
zE(ans,zw.qG,q6%2,min(qg,qz()+.012));
}
}
double QX=qa.zd();
int zV=0;
for(int qo=0;qz()<qg;++qo){
if(qa.zd()>QX+1e-8){QX=qa.zd();zV=0;}
else ++zV;
if(zV>=5&&qz()>.94&&(n<=68||z2<=9*n))break;
bool qZ=!za&&z4.qf>=qj-qj/200;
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
Qo(qo%3==0?q8:ans,qB,qy,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qg,qz()+.49),true);
}
if(qo&&!qh){
double qb=min(qg,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qZ?10:2);
}
if(za&&qh&&qo) zK(min(qg,qz()+.15));
qC old=ans;
qC qc=ans;
if(qo%4==2&&(qZ||qh||qo>4)){
qC qu=(!qZ&&!qh)?
bundles(q8,.1,zs(2)):qY(q8,zs(2),.6+z7()*2.);
Sol v=eval(qu);
if(v.qf<=qj){
qP(qu);
qc=move(qu);
} else if(qZ) qc=q8;
}
if(qo&&qh&&qo%3==1){
qC qu=matching(max(1,Q+qa.qe.qp),za?0.:5.,.02*z7(),min(qg,qz()+.12));
if(eval(qu).qf<=qj){
qP(qu);
qc=move(qu);
}
}
zM work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!za&&!qZ) slice*=.62;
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
