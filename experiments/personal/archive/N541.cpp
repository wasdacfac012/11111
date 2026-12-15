#include <bits/stdc++.h>
using namespace std;
namespace routing{
using ze = long long;
using qD = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qA = 501;
constexpr ze INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zJ = 4.30;
double qx(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zp(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t qO=0,size=0;
int qd(){
if(qO==size){
size=fread(buffer,1,sizeof buffer,stdin);
qO=0;
if(!size)return -1;
}
return buffer[qO++];
}
ze qU(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
ze value=0;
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
int qq=0,zw=0;
Link operator+(Link b) const{ return{qq+b.qq,zw+b.zw}; }
Link operator-(Link b) const{ return{qq-b.qq,zw-b.zw}; }
};
struct zu{
ze zD=0,zZ=0;
zu operator+(zu b) const{ return{zD+b.zD,zZ+b.zZ}; }
zu operator-(zu b) const{ return{zD-b.zD,zZ-b.zZ}; }
};
ze zA(zu a,zu b){ return b.zD*a.zZ-a.zD*b.zZ; }
int n,Q,Lo[qA],Hi[qA];
ze qk,zk;
double zh;
zu zs[qA];
Link zq[qA][qA];
qD pre[qA],z2[qA],topo;
bitset<qA> q0[qA],succs[qA];
bool qh=true,zg=true;
struct Sol{
ze qi=INF;
Link qe;
double q1() const{
return log(max(1e-100,double(Q+qe.qq))) - qi*zh - qe.zw*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qk||qu.qi>qk)return qi<qu.qi;
return q1()>qu.q1()+1e-13;
}
};
Sol qa,z5;
qD ans,q7;
bool readProblem(){
n=zr.qU();
if(n<1||n>=qA)return false;
ze Q4=zr.qU();
qk=zr.qU();
zh=1./qk;
for(int i=0;i<n;++i){
Q+=zr.qU(true);
zs[i]={zr.qU(),zr.qU()};
zk+=Q4*zs[i].zZ+zr.qU()*zs[i].zD;
if(zA(zs[i],zs[0])) zg=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qq=zr.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zw=zr.qU(true);
int m=zr.qU();
qh=(m==0);
while (m--){
int u=zr.qU()-1,v=zr.qU()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qS(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qU()-1;
Hi[u]=zr.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qS[u]=pre[u].size();
if(!qS[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q0[u].count()));
for(int v:z2[u]){
q0[v]|=q0[u];
q0[v].set(u);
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
Sol value{zk,{}};
ze context=0;
bitset<qA> Qh;
int q9=n;
for(int k=0;k<n;++k){
int u=qb[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zs[u].zZ;
context+=zs[u].zD;
value.qe=value.qe+zq[q9][u];
q9=u;
}
return value;
}
void qP(const qD& qb){
Sol v=eval(qb);
if(v.qi<z5.qi){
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
for(int qB=1;qB<=all;++qB)
q6[qB]=q6[qB&(qB-1)]+zs[__builtin_ctz(qB)].zD;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qv[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q6[qB]*zs[u].zZ);
}
}
qD zC;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qI[u]&~qB)&&tail[qB]==tail[qd]+q6[qB]*zs[u].zZ){
zC.push_back(u);
qB=qd;
break;
}
}
}
qP(zC);
if(n>11)return false;
zC.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qM)->void{
if((++calls&4095)==0&&qx()>zJ*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qP(zC);
return;
}
for(int s=qv[zC.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
ze qi=cur.qi+q6[z4]*zs[u].zZ;
if(qI[u]&~z4||qi+tail[qd]>qk)continue;
zC.push_back(u);
visit(visit,qd,{qi,cur.qe+zq[qM][u]},u);
zC.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zk,{}},n);
return done;
}
qD qW(const qD& hint,bool qg,double focus){
vector<int> Qb(n),rel(n),QE(n),qS(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qb[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qb[u]];
qS[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zd=0;i<n;++i){
zd+=QE[i];
QE[i]=i+1-zd;
}
qD result;
int q9=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qj=-1e100;
for(int u=0;u<n;++u){
if(qS[u]||rel[u]>i||Qb[u]>bound)continue;
Link zQ=qg?zq[u][q9]:zq[q9][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qq/qn-rho*zQ.zw)+.04*z8());
if(bid>qj){qj=bid;pick=u;}
}
if(pick<0)return{};
qS[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qS[v];
for(int j=i+1;j<Qb[pick];++j) --QE[j];
result.push_back(pick);
q9=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qD cover(bool qg=false){
qD qt(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qa[v]!=qy){
Qa[v]=qy;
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
vector<zu> size(zs,zs+n);
vector<qD> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qD qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
ze zz=u<0?0:zA(size[u],size[v]);
if(u<0||(qg?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qV:q8[qt[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qg) reverse(qV.begin(),qV.end());
return qV;
}
void Qp(const qD& a,const qD& b,double zn,int Qt){
if(a.empty()||b.empty()||qx()>=zn)return;
const qD* zi[2]={&a,&b};
int QR[qA],where[qA],qI[qA]={};
int count[2]={int(a.size()),int(b.size())};
ze zD[2][qA]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zi[s])[j];
QR[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zs[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zd=(count[0]+1)*stride;
struct Step{ ze qH; int u,to; };
struct Cell{
ze low=INF;
Step move[2];
int qS=0;
};
vector<Cell> grid(zd);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zN=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zi[s])[index],to=at+(s?1:stride);
if(zN<Lo[u]||zN>Hi[u]||qI[u]>zN-index||grid[to].low==INF)continue;
ze qm=zs[u].zZ*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qm);
state.move[state.qS++]={qm,u,to};
}
for(int k=0;k<state.qS;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
ze Qu=qk-zk-grid[0].low;
qD qb;
for(int at=0;at!=zd-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qb.push_back(move.u);
at=move.to;
}
qP(qb);
if(Qu<0)return;
vector<array<double,2>> value(zd);
double zI=1,low=1,high=0;
for(int it=0;it<Qt&&qx()<zn;++it){
double qn=max(1,Q+qa.qe.qq);
auto zQ=[&](int u,int v){ return zq[u][v].qq/qn-zq[u][v].zw*rho; };
for(int at=zd-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qS;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qS ? -1e100:0.;
for(int h=0;h<zb.qS;++h)
future=max(future,zQ(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qH*zh;
}
}
int q9=n;
ze qL=Qu;
qb.clear();
bool constrained=false;
for(int at=0;at!=zd-1;){
auto& cell=grid[at];
int k=0;
if(cell.qS==2){
k=value[at][1]+zQ(q9,cell.move[1].u)>value[at][0]+zQ(q9,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
q9=x.u;
qb.push_back(q9);
at=x.to;
}
qP(qb);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qq==qn)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qD zo,const qD& qd){
int a[3][qA],l[3]={},id[qA],at[qA],need[qA][3]={};
ze sum[3][qA]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zs[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zZ=1;
for(int pass=0;pass<9&&qx()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zJ*.65)return false;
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
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qn-e.zw*rho;
if(d>qj){qj=d;from[z][i]=j;}
}
qj-=(t-zs[u].zD)*zs[u].zZ*zh*zZ;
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
if(r.qi>qk){zZ*=10;continue;}
if(zZ>1)return false;
if(qn==Q+r.qe.qq)return true;
qn=max(1,Q+r.qe.qq);
}
return false;
}
double qJ[2][qA],QW=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double q9){
double QY[2][qA]={};
for(int h=0;h<Qt&&qx()<q9;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qj[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QY[1-a][j];
if(q<=qj[9])continue;
int k=9;
while(k&&q>qj[k-1])qj[k]=qj[k-1],k--;
qj[k]=q;
}
double v=qj[9];
for(int k=8;k>=0;k--)v+=(qj[k]-v)*Qw;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qJ,QY,sizeof QY);
}
void braid(qD zo,const qD& qd,int qz,double zZ,double qc,bool rev,double Q2){
int m=zo.size();
if(m<2||m>96||qx()>=qc)return;
int nx[qA],id[qA],Qb[qA],Qn[qA],Qs[qA]={};
qD zi[96];
zu suf[qA];
for(int i=0;i<m;i++){
auto& l=zi[i];
for(int u=zo[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q9=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q9;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zu a=zs[u];if(rev)swap(a.zZ,a.zD);
suf[u]=suf[q9]+a;Qs[u]=Qs[q9]+1;q9=u;
}
}
static ze D[qA][qA],qH[qA][qA];
static double link[qA][qA];
double qn=max(1,Q+max(qa.qe.qq,60000*(n-1)));
ze zf=zk;
for(int i=0;i<m;i++)for(int u:zi[i]){
zf+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].zZ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zi[i].size())-1;a>=0;a--)for(int b=int(zi[j].size())-1;b>=0;b--){
int u=zi[i][a],v=zi[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q0[x])[y]||Qn[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].zZ;
};
ze x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zf+=D[zi[i][0]][zi[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qq/qn-e.zw*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?q0[j][i]:q0[i][j])||Qn[i]+1>Qb[j]||Qn[j]>Qb[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qA][qA],Z[qA][qA],P[qA][qA];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zh*n*zZ;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q0[p])[q]||Qn[p]+1>Qb[q]||Qn[q]>Qb[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zi[i].size())-1;a>=0;a--)for(int b=int(zi[j].size())-1;b>=0;b--){
int u=zi[i][a],v=zi[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qM,q9;ze qm;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qM,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qy[i]=zi[i][0];
vector<State> qT(1,first),zR;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qz);
uint64_t QN[qA],zx=67438199;
for(int i=0;i<n;i++){zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;QN[i]=zx;}
double Ze=zZ*zh;
double bias[qA];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qx()>qc)return;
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
for(int v:(rev?z2[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
ze c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qm+c<=qk?p.top.val+link[p.top.q9][u]:-1e90;
double y=p.alt.qm+c<=qk?p.alt.val+link[p.alt.q9][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qM,u,q.qm+c};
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
t=qT[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qM,e->q9});e->qM=hist.size()-1;
}
}
qT.swap(zR);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
qD qb;
for(int k=e.qM;k>=0;k=hist[k].qM)qb.push_back(hist[k].u);
if(!rev)reverse(qb.begin(),qb.end());
qP(qb);
}
}
bool QH(){
qD ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qW(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qk;
if(smallProblem())return true;
qD qt=cover();
qD qd(n,-1),zo;
for(int u=0;u<n;++u){
if(qt[u]<0) zo.push_back(u);
else qd[qt[u]]=u;
}
if(zo.size()==1)return qa.qi<=qk;
if(zo.size()==3&&weave(zo,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zo.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qx()<1.6;z++){
braid(zo,qd,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qD zi[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qd[u]) zi[s].push_back(u);
Qp(zi[0],zi[1],min(zJ*.65,qx()+.25),22);
}
if(zg)return false;
qD z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zJ*.25;++mode){
bool back=mode%2;
qD forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z2[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qD qb=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qb[i]]=i;
Sol v=eval(qb);
qP(qb);
if(v.qi==qk&&unique)return true;
if(v.qi>qk){
qP(qW(qb,back,0));
qP(qW(qb,!back,0));
}
if(qa.qi<=qk&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zA(zs[x],zs[y])>0;});
qP(qW(ql,false,0));
qP(qW(ql,true,0));
return false;
}
bool Qm=false;
qD matching(double qn,double zZ,double noise,double qc,const vector<qD>& pieces={}){
const bool q3=!pieces.empty();
int m=q3?int(pieces.size()):n+1;
auto expand=[&](const qD& qd){
qD qb;
qb.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q3) qb.push_back(u);
else qb.insert(qb.end(),pieces[u].begin(),pieces[u].end());
}
return qb;
};
vector<double> costs(m*m);
auto qm=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qm(u,v)=1e10;continue;}
if(q3){
Link e=zq[pieces[u].back()][pieces[v].front()];
qm(u,v)=rho*e.zw-e.qq/qn;
continue;
}
double w=rho*zq[u][v].zw-zq[u][v].qq/qn;
if(u<n&&v<n){
if(q0[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zZ*max(0LL,-zA(zs[u],zs[v]))*zh;
}
qm(u,v)=w+noise*z8()/n;
}
vector<int> zU(m,-1),qd(m,-1),qM(m);
vector<double> zl(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zv=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zG=-1;
double QJ=0;
while (u!=-1){
double zf=u==QG?0:QJ-qm(u,qd[u])+zl[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qm(u,j)-zl[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qM[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zU[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zv+1e-12)return false;
QJ=qE[v];
done[v]=1;
zG=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zl[j]+=qE[j]-QJ;
while (zG>=0){
u=qM[zG];
zU[zG]=u;
swap(qd[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qc)return{};
if(!augment(row))return{};
}
if(zg&&zZ==0&&noise==0&&qn==Q+qa.qe.qq){
double internal=0;
if(q3) for(auto& qb:pieces) for(int i=1;i<int(qb.size());++i){
Link e=zq[qb[i-1]][qb[i]];
internal+=rho*e.zw-e.qq/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qv)->void{
if(qx()>=qc||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qm(i,qd[i]);
double Q1=log(qn)-1.+Q/qn-sum-z5.qi*zh;
if(Q1<=qa.q1()+1e-12)return;
vector<int> cycle;
bitset<qA> Qh;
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
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zl;
int QM=0;
for(int u:cycle){
if(qx()>=qc||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zv=qm(u,v)-zl[v]+Q1-qa.q1();
if(augment(u,zv)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zl=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q3&&leafBound<=qa.q1()+1e-11)
Qm=true;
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
priority_queue<Join> Q3;
auto qR=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q3.push({qm(u,y)+qm(v,x)-qm(u,x)-qm(v,y),u,v,x,y});
};
if(zm>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qR(u,v);
while (zm>1){
if(qx()>=qc||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zm;
for(int i=0;i<m;++i){ qR(u,i);qR(v,i); }
}
return expand(qd);
}
void zK(double qc){
if(n<12)return;
vector<double> z7(n);
qD cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qc;++iter){
double qn=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zp(min(n,120)));
int center=zp(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zq[u][v].qq/qn-rho*zq[u][v].zw);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z8();
switch (iter%4){
case 0: z+=3.*zQ(u,v);break;
case 1: z-=2.*max({zQ(u,pivot),zQ(pivot,u),zQ(v,pivot),zQ(pivot,v)});break;
case 2: z+=zQ(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qA> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qD> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qP(matching(qn,0.,0.,min(qc,qx()+.014),QO));
}
}
struct Node{
ze zD,zX;
int begin,end;
};
struct Edge{
int u,to;
ze qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qk&&upperLog<=qa.q1()+1e-11;
}
void zj(vector<Node>& qZ,vector<Edge>& qe,double qc,bool qN=false,bool full=false){
auto QL=[&](const qD& zC,ze=INF){
if(qN) qP(qD(zC.rbegin(),zC.rend()));
else qP(zC);
};
int end=qZ.size()-1;
qZ[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qF=qZ[i];
int qP=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(qZ[x.to].zX==INF)continue;
x.qH+=qZ[x.to].zX;
qF.zX=min(qF.zX,x.qH);
qe[qP++]=x;
}
qF.end=qP;
for(int j=qF.begin;j<qF.end;++j) qe[j].qH-=qF.zX;
}
if(qZ[0].zX>=INF)return;
const ze Qj=qk-zk-qZ[0].zX;
qD qb;
qb.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qH) ++e;
qb.push_back(qe[e].u);
i=qe[e].to;
}
QL(qb,qk-Qj);
if(Qj<0)return;
vector<ze> QF(qZ.size(),INF);
QF[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qF=qZ[i];
int begin=qF.begin;
qF.begin=z4;
if(QF[i]<=Qj) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
ze qm=QF[i]+x.qH;
if(qm>Qj)continue;
QF[x.to]=min(QF[x.to],qm);
qe[z4++]=x;
}
qF.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
ze lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qq);
auto zF=[&](int u,int v){
if(qN) swap(u,v);
return zq[u][v].qq/qn-rho*zq[u][v].zw;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qx()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qx()>=qc)return;
const auto& qF=qZ[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qj=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qj=max(qj,qe[p].value+zF(x.u,qe[p].u));
x.value=qj-lambda*zh*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
ze zP=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qF=qZ[i];
int Ql=qF.begin;
double qj=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qj){qj=d;Ql=p;}
}
const auto& x=qe[Ql];
zP+=x.qH;
qq+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
ze left=Qj;
qb.clear();
int q9=n;
for(int i=0;i!=end;){
const Node& qF=qZ[i];
int Ql=-1;
double qj=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(q9,qe[p].u);
if(d>qj&&qe[p].qH<=left){
qj=d;
Ql=p;
}
}
auto& x=qe[Ql];
qb.push_back(x.u);
left-=x.qH;
q9=x.u;
i=x.to;
}
QL(qb,qk-left);
if(full){
double bound=log(qn)-1.+Q/qn+qq
+zh*(double(Qj)-qk-lambda*zP+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Qj&&(lambda==1||zP==Qj) &&
qn!=max(1,Q+qa.qe.qq)&&pass<4){
qn=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Qj){
lo=lambda; lowGain=qq; lowCost=zP;
} else{
hi=lambda; highGain=qq; highCost=zP;
if(lambda==1||zP==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qx()>=qc||Qj==0||qn<=1)return;
const double qO=log(qn)-1.+Q/qn-(qk-Qj)*zh;
double zG=qa.q1()-qO;
struct Label{ double zF; ze money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qb.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qM,ze cash,double qK)->void{
if((++calls&2047)==0&&(qx()>=qc||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qK>zG+1e-12){
QL(qb);
zG=qa.q1()-qO;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qZ[qF].begin;p<qZ[qF].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zF(qM,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zh<=zG+1e-12)continue;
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
ze rest=cash-x.qH;
double zH=qK+zF(qM,x.u)-x.qH*zh;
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
qb.push_back(x.u);
go(go,x.to,x.u,rest,zH);
qb.pop_back();
}
};
explore(explore,0,n,Qj,0.);
}
void QA(double qc){
using Set=bitset<qA>;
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
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qA];
uint64_t zx=913187;
for(int u=0;u<n;++u){
zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;
hashes[u]=zx;
}
vector<Prefix> qT(1),zR;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qD qL;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QS=qZ.size();
for(const auto& p:qT){
if((zf&255)==0&&(qx()>qc||qe.size()>680000||qZ.size()>240000))return;
qZ[zf].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.z4[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q0[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zR[table[h]].z4!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zR.size()>=25000)return;
qy[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
qZ.push_back({qZ[zf].zD+zs[u].zD,INF,0,0});
}
qe.push_back({u,QS+table[h],qZ[zf].zD*zs[u].zZ,0});
}
qZ[zf].end=int(qe.size());
++zf;
}
if(zR.empty())return;
qT.swap(zR);
}
if(qx()<qc&&qT.size()==1) zj(qZ,qe,qc,false,true);
}
struct zO{
int Q0,Q5,QK,end;
};
struct zM{
qD qG;
int zN[qA];
zu q4[qA];
Sol value;
double qw=0;
ze Qj;
explicit zM(qD zC):qG(move(zC)),value(eval(qG)),Qj(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zN[u]=k;
q4[k+1]=q4[k]+zs[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q8(zO m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zN[v]>=b&&zN[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zN[v]>=b&&zN[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qG[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qG[k]])return false;
}
return true;
}
double test(zO m,double qo,Sol& qY,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qo;
ze Qe=0;
if(!zg){
zu left=q4[b]-q4[a],middle=q4[c]-q4[b],right=q4[d]-q4[c];
Qe=zA(left,middle+right)+zA(middle,right);
}
ze qi=value.qi+Qe;
if(qi>Qj)return qo;
int Qy=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zz=zq[Qy][u]+zq[y][tail]-zq[Qy][x]-zq[v][tail];
if(b==c) zz=zz+zq[v][x]-zq[y][u];
else{
int f=qG[b],l=qG[c-1];
zz=zz+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qe*zh+rho*zz.zw;
if(qi>qk||value.qi>qk)
charge+=qw*zh*(max(0LL,qi-qk)-max(0LL,value.qi-qk));
int zf=Q+value.qe.qq;
double gainChange=0;
if(zz.qq){
if(zf>0&&zf+zz.qq>0){
double r=double(zz.qq)/zf;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zz.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QI&&!Q8(m)))return qo;
qY={qi,value.qe+zz};
return deltaScore;
}
void apply(zO m,Sol qY){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qY;
if(value.beats(qa)||value.qi<z5.qi) qP(qG);
}
void zY(double qc,int sweeps){
Qj=max(qk,value.qi);
qw=value.qi>qk?1e9:0;
qD anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zp(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qc)return;
double qo=1e-13;
Sol qY;
zO qj{};
auto consider=[&](zO m){
Sol zH;
double d=test(m,qo,zH);
if(d>qo){
qo=d;
qj=m;
qY=zH;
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
if(qj.end){
apply(qj,qY);
Qj=max(qk,value.qi);
}
}
}
}
};
vector<int> outE[qA],inE[qA];
void QQ(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qx()<1.14;
if(pr&&!zg&&qk>=z5.qi&&qk-z5.qi<=qk/82)
QW=clamp(.047*qk/(qk-z5.qi+.001*qk),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qk)qn=max(qn*.8,double(Q+qa.qe.qq));
qD s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zA(zs[i],zs[j])>0;});
int loc[qA];
zu cum[qA];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zs[s[i]];}
static float ql[qA][qA];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zw-zq[i][j].qq/qn;
if(!zg){
zu p=zs[i]+zs[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zA(zs[s[k]],p)>0) l=k+1;
else h=k;
}
ze d=zA(zs[s[a]],cum[l]-cum[a+1])+zA(cum[b]-cum[l],zs[s[b]]);
if(loc[i]>loc[j])d+=zA(zs[j],zs[i]);
z+=d*zh*.95*QW;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return q0[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q0[j]).any()?0.:-double(ql[i][j]);},zg?.34:.64,15,qx()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q0[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q0[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zO propose(const zM& qb){
int i=zp(n),j=0;
unsigned kind=zp(16);
if(kind<8){
int u=qb.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zp(wanted.size()),zp(wanted.size()));
j=qb.zN[wanted[z7]];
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
int qC=min(n,kind<11?13:49);
j=i+zp(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zp(min(z3/2,8));
int right=zp(2)?left:1+zp(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zp(min(z3-1,12));
int k=zp(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zM& r,double temp){
int i=zp(n);
int len=1;
if(zp(3)) len+=zp(min(n-i,zp(3)?4:14));
int e=i+len;
const qD& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zN[p]<i) lo=max(lo,r.zN[p]+1);
for(int s:z2[u]) if(r.zN[s]>=e) hi=min(hi,r.zN[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zQ=[&](int a,int b){
return zq[a][b].qq*slope-zq[a][b].zw*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zu load=r.q4[e]-r.q4[i];
double za[qA];
ze spare=r.Qj-r.value.qi;
za[i]=insert(r.at(i-1),r.at(e));
double qj=za[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
ze qm=zA(r.q4[i]-r.q4[j],load);
za[j]=qm<=spare?insert(r.at(j-1),u)-qm*zh:-1e80;
qj=max(qj,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
ze qm=zA(load,r.q4[j+len]-r.q4[e]);
za[j]=qm<=spare?insert(u,r.at(j+len))-qm*zh:-1e80;
qj=max(qj,za[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(za[j]+9*temp>qj) sum+=exp((za[j]-qj)/temp);
za[j]=sum;
}
int j=lower_bound(za+lo,za+hi+1,z8()*sum)-za;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zE(qD a,qD b,bool qg,double qc){
if(a==b||qx()>=qc)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qA],ib[qA];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qT(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qA]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qc)return;
int qO=qZ.size();
qd.clear();
for(auto Q7:qT){
int x=Q7.x,y=Q7.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zN=qg?n-1-k:k;
if(zN<Lo[u]||zN>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zu q5=zs[u];
if(qg) swap(q5.zD,q5.zZ);
if(index[i]<qO){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zD+q5.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zD*q5.zZ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qT.swap(qd);
}
zj(qZ,qe,qc,qg);
}
void bridge(zM& r,double temp){
int k=zp(n),u=r.qG[k];
bool qg=zp(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zp(adj.size()),zp(adj.size()))],j=r.zN[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO qj{};
Sol pick;
double zJ=temp*log(z8());
auto qR=[&](zO m){
Sol val;
double d=r.test(m,zJ,val);
if(d>zJ){zJ=d;qj=m;pick=val;}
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
if(qj.end) r.apply(qj,pick);
}
void Zb(zM& qV,double qc,int qp){
double begin=qx();
if(qc<=begin)return;
bool qX=!zg&&z5.qi>=qk-qk/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zg&&qh) heat*=.48;
if(!zg&&qh&&!qp) heat=.094/n;
if(!qX&&!zg&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qD checkpoint=qV.qG;
qV.Qj=qX&&qp%3!=0?qk+qk/500:qk;
for(;;){
double t=(qx()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zg?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qX){
qD qa=ans;
zE(qa,qV.qG,qp&1,min(qc,qx()+.006));
zE(checkpoint,qV.qG,!(qp&1),min(qc,qx()+.006));
checkpoint=qV.qG;
nextJoin+=.16;
}
qV.qw=5+200*t*t*t;
if(t>.83&&qV.value.qi>qk) qV=zM(ans);
if(t>.83) qV.Qj=qk;
if(!qX&&!zg){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qV,temp*.92);
}
for(int q5=0,zd=qX||zg?1024:448;q5<zd;++q5){
zO move=propose(qV);
if(!move.end)continue;
Sol qY;
double zv=temp*log(z8());
if(qV.test(move,zv,qY)>zv) qV.apply(move,qY);
}
}
}
qD Qo(qD ref,int qC,int qz,bool qN,double zZ,
double bias,double qc,bool zT=false){
using zL=uint64_t;
if(qx()>=qc||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qA],rel[qA],Qb[qA];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qN?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qC,qN?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qN?zq[v][u]:zq[u][v];
return n*(e.qq/qn-rho*e.zw);
};
double row[qA]={},col[qA]={};
for(int q5=0;q5<4&&bias>0;++q5){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q5&1)?b:a,v=(q5&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
(qN?q0[v][u]:q0[u][v]))continue;
double z=worth(u,v)-((q5&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q5&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q3((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q3[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,zc;};
struct End{double qK;int u,zc;};
struct Group{zL qB;End qj,qu;};
vector<Zf> history;
history.reserve(2*qz*n);
vector<Group> qr,qd;
const End empty{-1e80,n,-1};
qr.push_back({(zL(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qC+8)) size*=2;
vector<int> QZ(size,-1),qy(size,-1);
vector<zL> keys(size);
qd.reserve(qz*(qC+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zV;
int Qc=0;
if(zT){
qZ.reserve(n*qz+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qC+2));
zV.resize(qz*(qC+2)+1);
}
const double Ze=(qN?-1.:1.)*n*zZ*zh;
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qc)return{};
int left=k-qC,right=min(n-1,k+qC);
zL need[64]={},zn[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zn[max(0,Qb[u]-k)]|=zL(1)<<p;
for(int a:(qN?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zn[d]|=zn[d-1];
qd.clear();
list.clear();
for(const Group& g:qr){
zL z1=full&~g.qB;
zL qv=z1&released;
if(!(g.qB&1)) qv&=1;
for(int d=0;d<qC&&qv;++d){
zL Qk=z1&zn[d];
if(__builtin_popcountll(Qk)>=d+1){qv&=Qk;break;}
}
if(!qv)continue;
const double* a=&q3[g.qj.u*(n+1)];
const double* b=&q3[g.qu.u*(n+1)];
zu crossed;
while (qv){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zL bit=zL(1)<<p;
z1^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qB)){
double s=g.qj.qK+a[u],t=g.qu.qK+b[u];
double value=max(s,t)-Ze*zA(crossed,zs[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qj.zc:g.qu.zc};
zL zb=(g.qB|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[QZ[h]].qB!=zb) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zb;
QZ[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qK>e.qj.qK){e.qu=e.qj;e.qj=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zT) list.push_back({Qc+int(&g-qr.data()),u,QZ[h]});
}
}
crossed=crossed+zs[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.qj.qK>b.qj.qK;});
if(zT){
zL Qd=(zL(1)<<qC)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qB==Qd){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zT){
int qO=qZ.size();
qZ.resize(qO+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zV[QZ[h]]=qO+i;
}
int it=0;
for(int j=Qc;j<qO;++j){
Node& qF=qZ[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zb];
if(to<0)continue;
int u=x.u;
zu q5=zs[u];
if(qN) swap(q5.zD,q5.zZ);
qZ[to].zD=qF.zD+q5.zD;
qe.push_back({u,to,qF.zD*q5.zZ,0});
}
qF.end=qe.size();
}
Qc=qO;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qj);
if(g.qu.qK>-1e75) save(g.qu);
}
qr.swap(qd);
}
qD qb;
for(int i=qr[0].qj.zc;i>=0;i=history[i].zc) qb.push_back(history[i].u);
if(!qN) reverse(qb.begin(),qb.end());
qP(qb);
if(zT&&qx()<qc) zj(qZ,qe,qc,qN);
return qb;
}
void bandSearch(qD zf,int w,double qc){
if(qx()>=qc||zf.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qA],qI[qA];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qx()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qI[j-left]=qB;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
ze zD=qZ[id].zD;
unsigned q2=(qB&1)?qv&~qB:qv&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qI[j]&~qB)continue;
int u=zf[left+j],zb=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=qZ.size();
qZ.push_back({zD+zs[u].zD,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zD*zs[u].zZ,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zj(qZ,qe,qc);
}
void remix(const qD& qb,double qc,int Qt){
qD zi[2];
int run=1+zp(6),QR=0;
for(int u:qb){
if(!zp(run)) QR^=1;
zi[QR].push_back(u);
}
Qp(zi[0],zi[1],qc,Qt);
}
void rescue(double qc){
for(int k=0;k<90&&qx()<qc&&qa.qi>qk;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z2;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zp(i+1)]);
}
qD qb=contract(cover(back),back,unique);
qP(qb);
if(qa.qi>qk) qP(qW(qb,back,0));
}
for(int it=0;qa.qi>qk&&qx()<qc;++it){
if(!q7.empty()){
zM work(q7);
work.zY(min(qc,qx()+.08),12);
if(qa.qi>qk) bandSearch(q7,4,qc);
if(qa.qi>qk&&qx()<qc)
Qo(q7,14+it%3*5,160,it%2,1e11,0.,min(qc,qx()+.25),true);
if(qa.qi<=qk)return;
for(int t=0;t<4&&qx()<qc;++t) remix(q7,qc,0);
}
if(qa.qi<=qk)return;
qD qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z2[u]:pre[u];
if(!q2.empty()) qt[u]=q2[zp(q2.size())];
}
qD qb=contract(qt,back,unique);
qP(qb);
for(int dir=0;dir<2;++dir){
qD qY=qW(qb,dir,0);
qP(qY);
if(qa.qi<=qk)return;
if(!qY.empty()&&qx()<qc){
zM repair(qY);
repair.zY(min(qc,qx()+.04),8);
}
}
}
}
qD bundles(const qD& Qd,double jitter,bool inverse){
struct Block{
qD qb;
int rel,Qb;
double center;
bitset<qA> in,qM,qd;
};
vector<Block> q8(n);
int zU[qA],Qq[qA];
for(int k=0;k<n;++k){
int u=Qd[k];
zU[u]=u;
Qq[u]=k;
auto& b=q8[u];
b.qb={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qM=q0[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zq[u][v].qq/max(1.,Q+88000.*(n-1))-zq[u][v].zw*rho);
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
double zI=zz+.27*qK+jitter*(z8()-.5);
zI-=.12*abs(Qq[u]-Qq[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qb.size(),sz=len+y.qb.size();
if(sz>30||x.qb.back()!=u||y.qb.front()!=v||(x.qM&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qM|y.qM)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qb) zU[z]=a;
x.qb.insert(x.qb.end(),y.qb.begin(),y.qb.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qM=pre;x.qd=z2;
x.center+=y.center;
y.qb.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qb.empty())continue;
double k=b.center/b.qb.size();
double place=.75*k+.25*(b.rel+b.Qb+b.qb.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qD hint;
for(auto [t,a]:sorted){
auto& qb=q8[a].qb;
hint.insert(hint.end(),qb.begin(),qb.end());
}
return qW(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qA][qA];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qA]={},in[qA]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qq*denom-z.zw*rho;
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
double qn=heat/n;
int Qh[qA]={},Zd=0;
qD qr=ans;
double qM=qa.q1();
static float qm[qA][qA];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qm[i][j]=w(i,j);
static float qs[qA][qA];
vector<pair<int,int>> touched;
auto zd=[&](const qD& a){
double p=0;for(int j=1;j<n;j++)p+=qs[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qs[u][v]=0;qm[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qr[k-1],v=qr[k];
if(!qs[u][v])touched.push_back({u,v});
qs[u][v]+=.064/n;qm[u][v]=w(u,v)-qs[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q6=6;
zM QD(ans);
double QB=0;
while(qx()<stop){
double rent=0;
if(QW>1){
qM=QD.value.q1()-QB;
rent=(QW-1)*zh*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zM r=QD;
double z0=QB,zS=0;
qD branch;
double zB=-1e90;
double zy=qa.q1();
++tries;++qy;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zp(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zp(2);
double zt=qn*(.3+z8())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zp(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zN[list[zp(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zp(n+1-l);
if(zp(2))cut+=l;
}
for(int z=op==1?2+zp(14):0;z>0;--z){
int k=1+zp(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qk+qk/800;
r.qw=3;
if(n>62&&tries%67==11&&qx()+.006<stop){
auto rowswap=[&](){
int d=clamp(cut,12,n-13),l=max(0,d-18-zp(30)),b=min(n,d+19+zp(30));
int H=d-l,W=b-d-1;
struct Entry{
double q;
int qM,i,j;
zu qO;
};
Entry list[2500]={};
int peak[50][50]={},cnt=0;
vector<pair<double,int>> candidates;
auto Q6=[&](int x,int y,int u,int v){
return qm[u][v]+qm[x][y]-qm[u][y]-qm[x][v];
};
for(int a=0;a<H;a++)for(int c=0;c<W;c++){
int i=l+a,j=d+1+c;
int u=qr[i],v=qr[j];
Entry& t=list[++cnt];
t.q=-1e80;
int& qj=peak[a+1][c+1];
qj=peak[a][c+1];
if(list[peak[a+1][c]].q>list[qj].q)qj=peak[a+1][c];
if(j>Hi[u]||i<Lo[v]||q0[v][u])continue;
zu X=zs[u],Y=zs[v],mid=r.q4[j]-r.q4[i+1];
ze dc=zg?0:zA(X,mid+Y)+zA(mid,Y);
double plus=qm[r.at(i-1)][v]+qm[v][r.at(i+1)]-qm[r.at(i-1)][u]-qm[u][r.at(i+1)]
+qm[r.at(j-1)][u]+qm[u][r.at(j+1)]-qm[r.at(j-1)][v]-qm[v][r.at(j+1)]-dc*(zh+rent);
auto jump=[&](int k){
auto& z=list[k];if(z.q<-1e60)return;
double val=plus+z.q;
if(k){
if(!zg)val-=zA(X-Y,z.qO)*(zh+rent);
int x=qr[z.i],y=qr[z.j];
if(z.i==i-1)val+=Q6(x,u,y,v);
if(z.j==j-1)val+=Q6(y,v,x,u);
}
if(val>t.q)t={val,k,i,j,z.qO+X-Y};
};
jump(0);
if(a&&c){
jump(peak[a-1][c-1]);
for(int y=0;y<c;y++)jump(1+(a-1)*W+y);
for(int x=0;x<a-1;x++)jump(1+x*W+c-1);
}
if(t.q>list[qj].q)qj=cnt;
if(t.qM&&t.q>-.14/n)candidates.push_back({t.q,cnt});
}
int take=min(18,int(candidates.size()));
partial_sort(candidates.begin(),candidates.begin()+take,candidates.end(),greater<>());
for(int i=0;i<take;i++){
qD qb=qr;
for(int k=candidates[i].second;k;k=list[k].qM)swap(qb[list[k].i],qb[list[k].j]);
Sol v=eval(qb);
if(v.qi<=qk&&v.q1()-zd(qb)>max(zB,qM-.099/n)){
qP(qb);zB=v.q1()-zd(qb);zS=zd(qb);branch=move(qb);
}
}
};
rowswap();
}
if(QW>1||(!narrow&&zp(8))){
struct Za{
zM r;
int Qk;
double qw;
};
struct Pick{
zO m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Za> qT,QC;
qT.reserve(10);QC.reserve(10);
qT.push_back({QD,cut,QB});
double QV=.81+.14*z8();
int Qi=4+zp(4);
static int Qa[qA][qA];
for(int z=0;z<min(Qv,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qo=qM-.24/n;
for(int j=0;j<int(qT.size());j++){
auto& qF=qT[j];auto& p=qF.r;
int k=qF.Qk;
Qa[p.at(k-1)][p.at(k)]=qy;
double zf=p.value.q1()-qF.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qy)return;
ze Qe=mode==0?0:zA(p.q4[b]-p.q4[a],p.q4[d]-p.q4[b]);
if(mode&&p.value.qi+Qe>qk)return;
double q=zf+qm[l][y]+qm[m][t]+qm[h][x]-qm[l][x]-qm[m][y]-qm[h][t]-Qe*zh;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qe-QD.value.qi);
if(val+.3*zt<=qo)return;
val+=.3*zt*z8();
if(val<=qo)return;
int zN=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zN=r;break;}
if(zN<num&&val<=top[zN].qK)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qi+Qe,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qw+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t];
if(zN==num)num=min(num+1,Qi);
while(zN&&top[zN-1].qK<val){top[zN]=top[zN-1];zN--;}
top[zN]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qo=top[num-1].qK;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qA> F,G;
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
add(p.zN[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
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
for(int u:outE[p.qG[k-1]]){
int i=p.zN[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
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
if(zg)enumerate(integral_constant<int,0>{});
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
double qK=p.v.q1()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qK>max(zB,qM-.16/n)){zB=qK;branch=row.qG;zS=p.tax;}
}
if(qa.q1()>zy+1e-12)break;
qT.swap(QC);
}
}else
for(int t=0;t<Qv&&qx()<stop;t++){
zO qj{};
Sol qY;
double high=-1e9,zv=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zO QT{};
double bias=.019/n;
auto qR=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zz=qm[l][u]+qm[y][q]-qm[l][x]-qm[z][q];
if(b==c)zz+=qm[z][x]-qm[y][u];
else zz+=qm[z][r.qG[b]]+qm[r.qG[c-1]][x]-qm[y][r.qG[b]]-qm[r.qG[c-1]][u];
zu X=r.q4[b]-r.q4[a],Y=r.q4[c]-r.q4[b],Z=r.q4[d]-r.q4[c];
ze dc=zA(X,Y+Z)+zA(Y,Z);
ze qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qq=zz-zh*(dc+3*(max(0LL,qi-qk)-max(0LL,r.value.qi-qk)));
if(qq<=zv)return;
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
double ql=qq+min(floorGap,weak)*credit+zt*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qu;qu=zc;zc=ql;QT=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zp(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zd)return;
Qh[i]=Zd;zc=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qR({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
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
if(zc>-1e8){
double merit=zc+min(bias,.23*(zc-qu+(close?0:zc-third)));
if(merit>high){
high=merit;qj=QT;qY=ins;qd=send;
zv=max(zv,high-bias-floorGap*credit-zt);
}
}
};
++Zd;
int rad=narrow?17:close?7:zp(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zN[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zN[v]+1);if(!--cnt)break;}}
if(!qj.end)break;
for(int k:{qj.Q0,qj.Q5,qj.QK,qj.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qj;
auto qw=[&](int k){return qs[r.at(k-1)][r.at(k)];};
z0-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qj,qY);
z0+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.q1()>zy+1e-12){break;}
if(t>=1&&r.value.qi<=qk&&r.value.q1()-z0>zB&&r.value.q1()-z0>qM-.175/n){
zB=r.value.q1()-z0;zS=z0;branch=r.qG;
}
if(r.value.q1()<zy-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zE(ans,r.qG,zp(2),stop);
bool win=qa.q1()>zy+1e-12;
if(win){zW=0;q6=max(6,q6-2);}
else if(++zW%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zB>qM?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qr=ans;QD=zM(ans);QB=zd(ans);qM=qa.q1()-QB;
}else if(zB+zS>zy-.86/n&&zB>qM+drift*log(z8())){
qr=move(branch);qM=zB;QB=zS;QD=zM(qr);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qj=-1e9;
for(int x=0;x<25;x++){
int j=1+zp(n-1),u=qr[j-1],v=qr[j];
double s=(.04/n+loss(u,v))/(1+30*n*qs[u][v]);
if(s>qj){qj=s;k=j;}
}
bump(k);
}
QB=zd(qr);qM=QD.value.q1()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qx()+.75,zJ*.35));
if(!qh) QA(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zg))qf=min(qf,qx()+.61);
if(qa.qi>qk) rescue(hard);
if(qa.qi>qk||qx()>=qf)return;
QQ();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zg){
for(int t=0;t<3&&!Qm&&qx()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qP(matching(denom,0.,0.,min(qf*.30,qx()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qm)return;
zM Zc(ans);
Zc.zY(min(qf,qx()+.14),16);
if(zg&&qh) zK(min(qf,qx()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zB=!qh&&z3<75*n;
qD Qg=q7;
if(!qh&&z5.qi<qk-qk/200){
for(int q5=0;q5<4&&qx()<qf*.13;++q5){
qD qb=bundles(q5<2?q7:ans,.02+q5*.019,q5%2);
if(eval(qb).qi>qk)continue;
zM zx(qb);
qP(qb);
zx.zY(min(qf,qx()+.023),5);
zE(ans,zx.qG,q5%2,min(qf,qx()+.012));
}
}
double QX=qa.q1();
int zW=0;
for(int qp=0;qx()<qf;++qp){
if(qa.q1()>QX+1e-8){QX=qa.q1();zW=0;}
else ++zW;
if(zW>=5&&qx()>.94&&(n<=68||z3<=9*n))break;
bool qX=!zg&&z5.qi>=qk-qk/200;
if(zB&&!qX&&qx()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qi=min(qp%3==0?620:470,148000/n);
qD zx=Qo(ans,w,Qi,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qx()+.50),true);
if(eval(zx).qi<=qk){
zM tune(zx);
tune.zY(min(qf,qx()+.03),5);
}
}
if(!qh&&qx()<qf){
int w=qX?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qx()+(qX?.25:.12)));
}
if(qX&&!qh&&qx()<qf){
int qC=qp%3==0?14:qp%3==1?21:10;
int qz=min(520,106000/n);
Qo(qp%3==0?q7:ans,qC,qz,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qx()+.49),true);
}
if(qp&&!qh){
double qc=min(qf,qx()+.035);
for(int k=0;k<3&&qx()<qc;++k) remix(ans,qc,qX?10:2);
}
if(zg&&qh&&qp) zK(min(qf,qx()+.15));
qD old=ans;
qD qb=ans;
if(qp%4==2&&(qX||qh||qp>4)){
qD qu=(!qX&&!qh)?
bundles(q7,.1,zp(2)):qW(q7,zp(2),.6+z8()*2.);
Sol v=eval(qu);
if(v.qi<=qk){
qP(qu);
qb=move(qu);
} else if(qX) qb=q7;
}
if(qp&&qh&&qp%3==1){
qD qu=matching(max(1,Q+qa.qe.qq),zg?0.:5.,.02*z8(),min(qf,qx()+.12));
if(eval(qu).qi<=qk){
qP(qu);
qb=move(qu);
}
}
zM work(move(qb));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zg&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qh) slice*=.45;
if(zB&&!qX) slice*=.68;
double reserve=qh?0.:.10;
Zb(work,min(qf-reserve,qx()+slice),qp);
if(!qh&&qx()<qf){
double qc=min(qf,qx()+.050);
zE(ans,work.qG,qp&1,qc);
zE(ans,Qg,!(qp&1),qc);
zE(ans,old,qp&1,qc);
Qg=work.qG;
}
if(qx()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.zY(min(qf,qx()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qk)Zg(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
