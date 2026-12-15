#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qD = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qx = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto QH = Clock::now();
double zJ = 4.30;
double qw(){ return chrono::duration<double>(Clock::now()-QH).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zq(int count){ return (uint64_t(rng())*count)>>32; }
double zU(){ return (rng()+0.5)/4294967296.; }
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
zg qU(bool QO=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zg value=0;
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
} zp;
struct Link{
int qn=0,zt=0;
Link operator+(Link b) const{ return{qn+b.qn,zt+b.zt}; }
Link operator-(Link b) const{ return{qn-b.qn,zt-b.zt}; }
};
struct zB{
zg zA=0,zZ=0;
zB operator+(zB b) const{ return{zA+b.zA,zZ+b.zZ}; }
zB operator-(zB b) const{ return{zA-b.zA,zZ-b.zZ}; }
};
zg zP(zB a,zB b){ return b.zA*a.zZ-a.zA*b.zZ; }
int n,Q,Lo[qx],Hi[qx];
zg qj,zh;
double zn;
zB zv[qx];
Link zo[qx][qx];
qD pre[qx],z2[qx],topo;
bitset<qx> q3[qx],succs[qx];
bool qh=true,zm=true;
struct Sol{
zg qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qn))) - qi*zn - qe.zt*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return za()>qv.za()+1e-13;
}
};
Sol qa,z5;
qD ans,q6;
bool readProblem(){
n=zp.qU();
if(n<1||n>=qx)return false;
zg Q4=zp.qU();
qj=zp.qU();
zn=1./qj;
for(int i=0;i<n;++i){
Q+=zp.qU(true);
zv[i]={zp.qU(),zp.qU()};
zh+=Q4*zv[i].zZ+zp.qU()*zv[i].zA;
if(zP(zv[i],zv[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].qn=zp.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].zt=zp.qU(true);
int m=zp.qU();
qh=(m==0);
while (m--){
int u=zp.qU()-1,v=zp.qU()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zp.qU()-1;
Hi[u]=zp.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:z2[u]){
q3[v]|=q3[u];
q3[v].set(u);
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
Sol eval(const qD& qc){
if(int(qc.size())!=n)return{};
Sol value{zh,{}};
zg context=0;
bitset<qx> Qh;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zv[u].zZ;
context+=zv[u].zA;
value.qe=value.qe+zo[q8][u];
q8=u;
}
return value;
}
void qR(const qD& qc){
Sol v=eval(qc);
if(v.qi<z5.qi){
z5=v;
q6=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qI(n),qy(n),q5(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qy[i]|=1<<u;
}
for(int qu=1;qu<=all;++qu)
q5[qu]=q5[qu&(qu-1)]+zv[__builtin_ctz(qu)].zA;
tail[all]=0;
for(int qu=all-1;qu>=0;--qu){
for(int s=qy[__builtin_popcount(qu)]&~qu;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qu))
tail[qu]=min(tail[qu],tail[qu|(1<<u)]+q5[qu]*zv[u].zZ);
}
}
qD zy;
int qu=0;
for(int k=0;k<n;++k){
for(int s=qy[k]&~qu;s;s&=s-1){
int u=__builtin_ctz(s),qd=qu|(1<<u);
if(!(qI[u]&~qu)&&tail[qu]==tail[qd]+q5[qu]*zv[u].zZ){
zy.push_back(u);
qu=qd;
break;
}
}
}
qR(zy);
if(n>11)return false;
zy.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qT)->void{
if((++calls&4095)==0&&qw()>zJ*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qR(zy);
return;
}
for(int s=qy[zy.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zg qi=cur.qi+q5[z4]*zv[u].zZ;
if(qI[u]&~z4||qi+tail[qd]>qj)continue;
zy.push_back(u);
visit(visit,qd,{qi,cur.qe+zo[qT][u]},u);
zy.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qD qW(const qD& hint,bool qg,double focus){
vector<int> Qb(n),rel(n),QF(n),qP(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qb[u]=qg?n-1-Lo[u]:Hi[u];
++QF[Qb[u]];
qP[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zz=0;i<n;++i){
zz+=QF[i];
QF[i]=i+1-zz;
}
qD result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qb[u]>bound)continue;
Link zO=qg?zo[u][q8]:zo[q8][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zO.qn/qm-rho*zO.zt)+.04*zU());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qP[v];
for(int j=i+1;j<Qb[pick];++j) --QF[j];
result.push_back(pick);
q8=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qD cover(bool qg=false){
qD qs(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qa[v]!=qA){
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
qD contract(qD qs,bool qg,bool& unique){
vector<zB> size(zv,zv+n);
vector<qD> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qD qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zg zx=u<0?0:zP(size[u],size[v]);
if(u<0||(qg?zx>0:zx<0)){
u=v;
tie=false;
} else if(!zx) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qV:q7[qs[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qV.begin(),qV.end());
return qV;
}
void Qq(const qD& a,const qD& b,double zk,int Qu){
if(a.empty()||b.empty()||qw()>=zk)return;
const qD* zd[2]={&a,&b};
int QT[qx],where[qx],qI[qx]={};
int count[2]={int(a.size()),int(b.size())};
zg zA[2][qx]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zd[s])[j];
QT[u]=s;
where[u]=j;
zA[s][j+1]=zA[s][j]+zv[u].zA;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zz=(count[0]+1)*stride;
struct Step{ zg qH; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qP=0;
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
int u=(*zd[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qI[u]>zM-index||grid[to].low==INF)continue;
zg qr=zv[u].zZ*(zA[0][i]+zA[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qv=qj-zh-grid[0].low;
qD qc;
for(int at=0;at!=zz-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qv<0)return;
vector<array<double,2>> value(zz);
double zI=1,low=1,high=0;
for(int it=0;it<Qu&&qw()<zk;++it){
double qm=max(1,Q+qa.qe.qn);
auto zO=[&](int u,int v){ return zo[u][v].qn/qm-zo[u][v].zt*rho; };
for(int at=zz-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qP ? -1e100:0.;
for(int h=0;h<zb.qP;++h)
future=max(future,zO(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qH*zn;
}
}
int q8=n;
zg qL=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zz-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zO(q8,cell.move[1].u)>value[at][0]+zO(q8,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
q8=x.u;
qc.push_back(q8);
at=x.to;
}
qR(qc);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qn==qm)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qD zl,const qD& qd){
int a[3][qx],l[3]={},id[qx],at[qx],need[qx][3]={};
zg sum[3][qx]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zl[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zv[u].zA;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zZ=1;
for(int pass=0;pass<9&&qw()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qw()>zJ*.65)return false;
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
double d=(!k?0:p[j])+e.qn/qm-e.zt*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zv[u].zA)*zv[u].zZ*zn*zZ;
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
Sol r=eval(q);qR(q);
if(r.qi>qj){zZ*=10;continue;}
if(zZ>1)return false;
if(qm==Q+r.qe.qn)return true;
qm=max(1,Q+r.qe.qn);
}
return false;
}
double qJ[2][qx],QX=1;
bool pr;
template<class F>void QB(F c,double Qx,int Qu,double q8){
double QZ[2][qx]={};
for(int h=0;h<Qu&&qw()<q8;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qx;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qJ,QZ,sizeof QZ);
}
void braid(qD zl,const qD& qd,int qB,double zZ,double qb,bool rev,double Q2){
int m=zl.size();
if(m<2||m>96||qw()>=qb)return;
int nx[qx],id[qx],Qb[qx],Qo[qx],Qt[qx]={};
qD zd[96];
zB suf[qx];
for(int i=0;i<m;i++){
auto& l=zd[i];
for(int u=zl[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zB a=zv[u];if(rev)swap(a.zZ,a.zA);
suf[u]=suf[q8]+a;Qt[u]=Qt[q8]+1;q8=u;
}
}
static zg D[qx][qx],qH[qx][qx];
static double link[qx][qx];
double qm=max(1,Q+max(qa.qe.qn,60000*(n-1)));
zg q2=zh;
for(int i=0;i<m;i++)for(int u:zd[i]){
q2+=(suf[u].zA-suf[nx[u]].zA)*suf[nx[u]].zZ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qo[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zA-suf[nx[x]].zA)*suf[y].zZ;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
q2+=D[zd[i][0]][zd[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zo[v][u]:zo[u][v];
link[u][v]=e.qn/qm-e.zt*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qo[i]+1>Qb[j]||Qo[j]>Qb[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qx][qx],Z[qx][qx],P[qx][qx];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zn*n*zZ;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||Qo[p]+1>Qb[q]||Qo[q]>Qb[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,q8;zg qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qB*n);
State first{};first.alt=nil;first.top={0,-1,n,q2};
for(int i=0;i<m;i++)first.Qz[i]=zd[i][0];
vector<State> qS(1,first),zQ;
int size=1;while(size<2*m*qB)size*=2;
vector<int> qA(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qB);
uint64_t QP[qx],zu=67438199;
for(int i=0;i<n;i++){zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;QP[i]=zu;}
double Zd=zZ*zn;
double bias[qx];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q2/n;
for(int k=0;k<n;k++){
if(qw()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qz;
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
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qT,u,q.qr+c};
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
zQ.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zQ[j];
t=qS[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->q8});e->qT=hist.size()-1;
}
}
qS.swap(zQ);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qD qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QJ(){
qD ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qW(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qD qs=cover();
qD qd(n,-1),zl;
for(int u=0;u<n;++u){
if(qs[u]<0) zl.push_back(u);
else qd[qs[u]]=u;
}
if(zl.size()==1)return qa.qi<=qj;
if(zl.size()==3&&weave(zl,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zl.size()>=4&&int(zl.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zl.size();
int qB=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qw()<1.6;z++){
braid(zl,qd,z?qB:qB/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zl.size()==2){
qD zd[2];
for(int s=0;s<2;++s)
for(int u=zl[s];u>=0;u=qd[u]) zd[s].push_back(u);
Qq(zd[0],zd[1],min(zJ*.65,qw()+.25),22);
}
if(zm)return false;
qD z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qw()<zJ*.25;++mode){
bool back=mode%2;
qD forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q0=back?z2[u]:pre[u];
for(int p:q0){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qD qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qW(qc,back,0));
qR(qW(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zP(zv[x],zv[y])>0;});
qR(qW(ql,false,0));
qR(qW(ql,true,0));
return false;
}
bool Qn=false;
qD matching(double qm,double zZ,double noise,double qb,const vector<qD>& pieces={}){
const bool q1=!pieces.empty();
int m=q1?int(pieces.size()):n+1;
auto expand=[&](const qD& qd){
qD qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q1) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q1){
Link e=zo[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zt-e.qn/qm;
continue;
}
double w=rho*zo[u][v].zt-zo[u][v].qn/qm;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zZ*max(0LL,-zP(zv[u],zv[v]))*zn;
}
qr(u,v)=w+noise*zU()/n;
}
vector<int> zT(m,-1),qd(m,-1),qT(m);
vector<double> zi(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zs=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zG=-1;
double QL=0;
while (u!=-1){
double q2=u==QI?0:QL-qr(u,qd[u])+zi[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=q2+qr(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qT[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zT[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zs+1e-12)return false;
QL=qE[v];
done[v]=1;
zG=v;
u=zT[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qE[j]-QL;
while (zG>=0){
u=qT[zG];
zT[zG]=u;
swap(qd[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qw()>=qb)return{};
if(!augment(row))return{};
}
if(zm&&zZ==0&&noise==0&&qm==Q+qa.qe.qn){
double internal=0;
if(q1) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zo[qc[i-1]][qc[i]];
internal+=rho*e.zt-e.qn/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qw)->void{
if(qw()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z5.qi*zn;
if(Q1<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qx> Qh;
for(int i=0;i<m;++i) if(!Qh[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qh[u];u=qd[u]){
Qh.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qR(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zT;
auto oldPotential=zi;
int QO=0;
for(int u:cycle){
if(qw()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zT[v]=-1;
forbidden[u*m+v]=1;
double zs=qr(u,v)-zi[v]+Q1-qa.za();
if(augment(u,zs)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zT=oldOwner;
zi=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q1&&leafBound<=qa.za()+1e-11)
Qn=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z6(m,-1);
int zj=0;
for(int i=0;i<m;++i) if(z6[i]<0){
for(int j=i;z6[j]<0;j=qd[j]) z6[j]=zj;
++zj;
}
priority_queue<Join> Q3;
auto qO=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zj>1){
if(qw()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zj;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zK(double qb){
if(n<12)return;
vector<double> z7(n);
qD cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qw()<qb;++iter){
double qm=max(1,Q+qa.qe.qn);
int size=min(n-1,25+zq(min(n,120)));
int center=zq(n),pivot=ans[center];
auto zO=[&](int u,int v){return n*(zo[u][v].qn/qm-rho*zo[u][v].zt);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=zU();
switch (iter%4){
case 0: z+=3.*zO(u,v);break;
case 1: z-=2.*max({zO(u,pivot),zO(pivot,u),zO(v,pivot),zO(pivot,v)});break;
case 2: z+=zO(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qx> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qD> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qR(matching(qm,0.,0.,min(qb,qw()+.014),QQ));
}
}
struct Node{
zg zA,zX;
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
void zf(vector<Node>& qY,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QN=[&](const qD& zy,zg=INF){
if(qM) qR(qD(zy.rbegin(),zy.rend()));
else qR(zy);
};
int end=qY.size()-1;
qY[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qF=qY[i];
int qR=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(qY[x.to].zX==INF)continue;
x.qH+=qY[x.to].zX;
qF.zX=min(qF.zX,x.qH);
qe[qR++]=x;
}
qF.end=qR;
for(int j=qF.begin;j<qF.end;++j) qe[j].qH-=qF.zX;
}
if(qY[0].zX>=INF)return;
const zg Qj=qj-zh-qY[0].zX;
qD qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QN(qc,qj-Qj);
if(Qj<0)return;
vector<zg> QG(qY.size(),INF);
QG[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qF=qY[i];
int begin=qF.begin;
qF.begin=z4;
if(QG[i]<=Qj) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zg qr=QG[i]+x.qH;
if(qr>Qj)continue;
QG[x.to]=min(QG[x.to],qr);
qe[z4++]=x;
}
qF.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qn);
auto zF=[&](int u,int v){
if(qM) swap(u,v);
return zo[u][v].qn/qm-rho*zo[u][v].zt;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qw()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qw()>=qb)return;
const auto& qF=qY[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=qY[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zF(x.u,qe[p].u));
x.value=qk-lambda*zn*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zN=0;
double qn=0;
for(int i=0;i!=end;){
const Node& qF=qY[i];
int Ql=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zN+=x.qH;
qn+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Qj;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qF=qY[i];
int Ql=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(q8,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qH;
q8=x.u;
i=x.to;
}
QN(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qn
+zn*(double(Qj)-qj-lambda*zN+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zN<=Qj&&(lambda==1||zN==Qj) &&
qm!=max(1,Q+qa.qe.qn)&&pass<4){
qm=max(1,Q+qa.qe.qn);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zN>Qj){
lo=lambda; lowGain=qn; lowCost=zN;
} else{
hi=lambda; highGain=qn; highCost=zN;
if(lambda==1||zN==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qw()>=qb||Qj==0||qm<=1)return;
const double qZ=log(qm)-1.+Q/qm-(qj-Qj)*zn;
double zG=qa.za()-qZ;
struct Label{ double zF; zg money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qT,zg cash,double qK)->void{
if((++calls&2047)==0&&(qw()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qK>zG+1e-12){
QN(qc);
zG=qa.za()-qZ;
}
return;
}
pair<double,int> z8[64];
int count=0;
for(int p=qY[qF].begin;p<qY[qF].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zF(qT,x.u)+x.value;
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
zg rest=cash-x.qH;
double zH=qK+zF(qT,x.u)-x.qH*zn;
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
qD qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qx];
uint64_t zu=913187;
for(int u=0;u<n;++u){
zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;
hashes[u]=zu;
}
vector<Prefix> qS(1),zQ;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int q2=0;
for(int k=0;k<n;++k){
qD qL;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zQ.clear();
int QU=qY.size();
for(const auto& p:qS){
if((q2&255)==0&&(qw()>qb||qe.size()>680000||qY.size()>240000))return;
qY[q2].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.z4[qL[j]]){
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
while (qA[h]==k&&zQ[table[h]].z4!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zQ.size()>=25000)return;
qA[h]=k;
table[h]=int(zQ.size());
zQ.push_back({add,key});
qY.push_back({qY[q2].zA+zv[u].zA,INF,0,0});
}
qe.push_back({u,QU+table[h],qY[q2].zA*zv[u].zZ,0});
}
qY[q2].end=int(qe.size());
++q2;
}
if(zQ.empty())return;
qS.swap(zQ);
}
if(qw()<qb&&qS.size()==1) zf(qY,qe,qb,false,true);
}
struct zC{
int QH,Q5,QM,end;
};
struct zD{
qD qG;
int zM[qx];
zB ze[qx];
Sol value;
double qz=0;
zg Qj;
explicit zD(qD zy):qG(move(zy)),value(eval(qG)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zM[u]=k;
ze[k+1]=ze[k]+zv[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q7(zC m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qG[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qG[k]])return false;
}
return true;
}
double test(zC m,double qo,Sol& qN,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qo;
zg Qe=0;
if(!zm){
zB left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qe=zP(left,middle+right)+zP(middle,right);
}
zg qi=value.qi+Qe;
if(qi>Qj)return qo;
int Qz=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zx=zo[Qz][u]+zo[y][tail]-zo[Qz][x]-zo[v][tail];
if(b==c) zx=zx+zo[v][x]-zo[y][u];
else{
int f=qG[b],l=qG[c-1];
zx=zx+zo[v][f]+zo[l][x]-zo[y][f]-zo[l][u];
}
double charge=Qe*zn+rho*zx.zt;
if(qi>qj||value.qi>qj)
charge+=qz*zn*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int q2=Q+value.qe.qn;
double gainChange=0;
if(zx.qn){
if(q2>0&&q2+zx.qn>0){
double r=double(zx.qn)/q2;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zx.qn>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QK&&!Q7(m)))return qo;
qN={qi,value.qe+zx};
return deltaScore;
}
void apply(zC m,Sol qN){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qN;
if(value.beats(qa)||value.qi<z5.qi) qR(qG);
}
void zY(double qb,int sweeps){
Qj=max(qj,value.qi);
qz=value.qi>qj?1e9:0;
qD anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qw()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zq(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qw()>=qb)return;
double qo=1e-13;
Sol qN;
zC qk{};
auto consider=[&](zC m){
Sol zH;
double d=test(m,qo,zH);
if(d>qo){
qo=d;
qk=m;
qN=zH;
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
apply(qk,qN);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qx],inE[qx];
void QS(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qw()<1.14;
if(pr&&!zm&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QX=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qn));
qD s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zP(zv[i],zv[j])>0;});
int loc[qx];
zB cum[qx];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zv[s[i]];}
static float ql[qx][qx];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zo[i][j].zt-zo[i][j].qn/qm;
if(!zm){
zB p=zv[i]+zv[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zP(zv[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zP(zv[s[a]],cum[l]-cum[a+1])+zP(cum[b]-cum[l],zv[s[b]]);
if(loc[i]>loc[j])d+=zP(zv[j],zv[i]);
z+=d*zn*.95*QX;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},zm?.34:.64,15,qw()+.062);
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
zC propose(const zD& qc){
int i=zq(n),j=0;
unsigned kind=zq(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zq(wanted.size()),zq(wanted.size()));
j=qc.zM[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zq(kind>=6?min(33,n):7);
if(zq(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zq(n);
else{
int qC=min(n,kind<11?13:49);
j=i+zq(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zq(min(z3/2,8));
int right=zq(2)?left:1+zq(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zq(min(z3-1,12));
int k=zq(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zD& r,double temp){
int i=zq(n);
int len=1;
if(zq(3)) len+=zq(min(n-i,zq(3)?4:14));
int e=i+len;
const qD& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:z2[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qn);
auto zO=[&](int a,int b){
return zo[a][b].qn*slope-zo[a][b].zt*rho;
};
auto insert=[&](int a,int b){
return zO(a,x)+zO(y,b)-zO(a,b);
};
zB load=r.ze[e]-r.ze[i];
double q9[qx];
zg spare=r.Qj-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qr=zP(r.ze[i]-r.ze[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zn:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qr=zP(load,r.ze[j+len]-r.ze[e]);
q9[j]=qr<=spare?insert(u,r.at(j+len))-qr*zn:-1e80;
qk=max(qk,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qk) sum+=exp((q9[j]-qk)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,zU()*sum)-q9;
if(j==i||j>hi)return;
zC m=j<i?zC{j,i,i,e}:zC{i,e,e,j+len};
Sol qN;
if(r.test(m,-1e50,qN,true)>-1e50) r.apply(m,qN);
}
void zE(qD a,qD b,bool qg,double qb){
if(a==b||qw()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qx],ib[qx];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qx]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qw()>=qb)return;
int qZ=qY.size();
qd.clear();
for(auto Q6:qS){
int x=Q6.x,y=Q6.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zB q4=zv[u];
if(qg) swap(q4.zA,q4.zZ);
if(index[i]<qZ){
index[i]=int(qY.size());
qY.push_back({qY[at].zA+q4.zA,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zA*q4.zZ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zf(qY,qe,qb,qg);
}
void bridge(zD& r,double temp){
int k=zq(n),u=r.qG[k];
bool qg=zq(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zq(adj.size()),zq(adj.size()))],j=r.zM[v];
if(qg) swap(k,j);
if(j==k+1)return;
zC qk{};
Sol pick;
double zJ=temp*log(zU());
auto qO=[&](zC m){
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
void Za(zD& qV,double qb,int qp){
double begin=qw();
if(qb<=begin)return;
bool qX=!zm&&z5.qi>=qj-qj/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zm&&qh) heat*=.48;
if(!zm&&qh&&!qp) heat=.094/n;
if(!qX&&!zm&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qD checkpoint=qV.qG;
qV.Qj=qX&&qp%3!=0?qj+qj/500:qj;
for(;;){
double t=(qw()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zm?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qX){
qD qa=ans;
zE(qa,qV.qG,qp&1,min(qb,qw()+.006));
zE(checkpoint,qV.qG,!(qp&1),min(qb,qw()+.006));
checkpoint=qV.qG;
nextJoin+=.16;
}
qV.qz=5+200*t*t*t;
if(t>.83&&qV.value.qi>qj) qV=zD(ans);
if(t>.83) qV.Qj=qj;
if(!qX&&!zm){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QV(qV,temp*.92);
}
for(int q4=0,zz=qX||zm?1024:448;q4<zz;++q4){
zC move=propose(qV);
if(!move.end)continue;
Sol qN;
double zs=temp*log(zU());
if(qV.test(move,zs,qN)>zs) qV.apply(move,qN);
}
}
}
qD Qp(qD ref,int qC,int qB,bool qM,double zZ,
double bias,double qb,bool zS=false){
using zL=uint64_t;
if(qw()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qx],rel[qx],Qb[qx];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qM?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qC,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qn);
auto worth=[&](int u,int v){
const Link& e=qM?zo[v][u]:zo[u][v];
return n*(e.qn/qm-rho*e.zt);
};
double row[qx]={},col[qx]={};
for(int q4=0;q4<4&&bias>0;++q4){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q4&1)?b:a,v=(q4&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
(qM?q3[v][u]:q3[u][v]))continue;
double z=worth(u,v)-((q4&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q4&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q1((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q1[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Ze{int u,zc;};
struct End{double qK;int u,zc;};
struct Group{zL qu;End qk,qv;};
vector<Ze> history;
history.reserve(2*qB*n);
vector<Group> qt,qd;
const End empty{-1e80,n,-1};
qt.push_back({(zL(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qB*(4*qC+8)) size*=2;
vector<int> Q0(size,-1),qA(size,-1);
vector<zL> keys(size);
qd.reserve(qB*(qC+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zV;
int Qc=0;
if(zS){
qY.reserve(n*qB+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qB*4));
list.reserve(qB*(qC+2));
zV.resize(qB*(qC+2)+1);
}
const double Zd=(qM?-1.:1.)*n*zZ*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qw()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zL need[64]={},zk[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zk[max(0,Qb[u]-k)]|=zL(1)<<p;
for(int a:(qM?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zk[d]|=zk[d-1];
qd.clear();
list.clear();
for(const Group& g:qt){
zL z1=full&~g.qu;
zL qy=z1&released;
if(!(g.qu&1)) qy&=1;
for(int d=0;d<qC&&qy;++d){
zL Qk=z1&zk[d];
if(__builtin_popcountll(Qk)>=d+1){qy&=Qk;break;}
}
if(!qy)continue;
const double* a=&q1[g.qk.u*(n+1)];
const double* b=&q1[g.qv.u*(n+1)];
zB crossed;
while (qy){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zL bit=zL(1)<<p;
z1^=bit;
if(qy&bit){
qy^=bit;
if(!(need[p]&~g.qu)){
double s=g.qk.qK+a[u],t=g.qv.qK+b[u];
double value=max(s,t)-Zd*zP(crossed,zv[u]);
if(k==n-1) value+=q1[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qv.zc};
zL zb=(g.qu|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qd[Q0[h]].qu!=zb) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zb;
Q0[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qK>e.qk.qK){e.qv=e.qk;e.qk=end;}
else if(end.qK>e.qv.qK) e.qv=end;
}
if(zS) list.push_back({Qc+int(&g-qt.data()),u,Q0[h]});
}
}
crossed=crossed+zv[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qB){
nth_element(qd.begin(),qd.begin()+qB,qd.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zS){
zL Qd=(zL(1)<<qC)-1;
for(int i=qB;i<int(qd.size());++i) if(qd[i].qu==Qd){
swap(qd[i],qd[qB-1]);
break;
}
}
qd.resize(qB);
}
if(zS){
int qZ=qY.size();
qY.resize(qZ+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qu;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zV[Q0[h]]=qZ+i;
}
int it=0;
for(int j=Qc;j<qZ;++j){
Node& qF=qY[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zb];
if(to<0)continue;
int u=x.u;
zB q4=zv[u];
if(qM) swap(q4.zA,q4.zZ);
qY[to].zA=qF.zA+q4.zA;
qe.push_back({u,to,qF.zA*q4.zZ,0});
}
qF.end=qe.size();
}
Qc=qZ;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qv.qK>-1e75) save(g.qv);
}
qt.swap(qd);
}
qD qc;
for(int i=qt[0].qk.zc;i>=0;i=history[i].zc) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qR(qc);
if(zS&&qw()<qb) zf(qY,qe,qb,qM);
return qc;
}
void bandSearch(qD q2,int w,double qb){
if(qw()>=qb||q2.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qx],qI[qx];
for(int k=0;k<n;++k) where[q2[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qw()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=q2[j];
int qu=0;
for(int p:pre[u]) if(where[p]>=left) qu|=1<<(where[p]-left);
qI[j-left]=qu;
}
int nextLayer=qY.size();
qd.clear();
unsigned qy=0;
for(int i=max(0,left);i<=right;++i){
int u=q2[i];
if(Lo[u]<=k&&k<=Hi[u]) qy|=1u<<(i-left);
}
for(int qu:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zg zA=qY[id].zA;
unsigned q0=(qu&1)?qy&~qu:qy&1;
for(;q0;q0&=q0-1){
int j=__builtin_ctz(q0);
if(qI[j]&~qu)continue;
int u=q2[left+j],zb=(qu|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=qY.size();
qY.push_back({zA+zv[u].zA,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zA*zv[u].zZ,0});
}
qY[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zf(qY,qe,qb);
}
void remix(const qD& qc,double qb,int Qu){
qD zd[2];
int run=1+zq(6),QT=0;
for(int u:qc){
if(!zq(run)) QT^=1;
zd[QT].push_back(u);
}
Qq(zd[0],zd[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qw()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qY=back?pre:z2;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zq(i+1)]);
}
qD qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qW(qc,back,0));
}
for(int it=0;qa.qi>qj&&qw()<qb;++it){
if(!q6.empty()){
zD work(q6);
work.zY(min(qb,qw()+.08),12);
if(qa.qi>qj) bandSearch(q6,4,qb);
if(qa.qi>qj&&qw()<qb)
Qp(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qw()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qw()<qb;++t) remix(q6,qb,0);
}
if(qa.qi<=qj)return;
qD qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q0=back?z2[u]:pre[u];
if(!q0.empty()) qs[u]=q0[zq(q0.size())];
}
qD qc=contract(qs,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qD qN=qW(qc,dir,0);
qR(qN);
if(qa.qi<=qj)return;
if(!qN.empty()&&qw()<qb){
zD repair(qN);
repair.zY(min(qb,qw()+.04),8);
}
}
}
}
qD bundles(const qD& Qd,double jitter,bool inverse){
struct Block{
qD qc;
int rel,Qb;
double center;
bitset<qx> in,qT,qd;
};
vector<Block> q7(n);
int zT[qx],Qr[qx];
for(int k=0;k<n;++k){
int u=Qd[k];
zT[u]=u;
Qr[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qT=q3[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zo[u][v].qn/max(1.,Q+88000.*(n-1))-zo[u][v].zt*rho);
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
double zx=qK-.5*(row+col);
double zI=zx+.27*qK+jitter*(zU()-.5);
zI-=.12*abs(Qr[u]-Qr[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zT[u],b=zT[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zT[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qT=pre;x.qd=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q7[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qb+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qD hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qW(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qw()>=stop)return;
double begin=qw();
int tries=0;
static int ban[qx][qx];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qn);
double out[qx]={},in[qx]={};
auto w=[&](int u,int v){
Link z=zo[u][v];return z.qn*denom-z.zt*rho;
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
int Qh[qx]={},Zc=0;
qD qt=ans;
double qT=qa.za();
static float qr[qx][qx];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qx][qx];
vector<pair<int,int>> touched;
auto zz=[&](const qD& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qt[k-1],v=qt[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q5=6;static int ordering[16][qx];int sampled=0;
zD QA(ans);
double QD=0;
while(qw()<stop){
double rent=0;
if(QX>1){
qT=QA.value.za()-QD;
rent=(QX-1)*zn*clamp(6.2*(stop-qw())/(stop-begin)-.54,0.,1.);
}
zD r=QA;
double z0=QD,z9=0;
qD branch;
double zR=-1e90;
double zw=qa.za();
++tries;++qA;
int op=0;
double ticket=zU()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zq(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zq(2);
double zr=qm*(.3+zU())*(1.25-.82*(qw()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zq(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zq(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zq(n+1-l);
if(zq(2))cut+=l;
}
for(int z=op==1?2+zq(14):0;z>0;--z){
int k=1+zq(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qz=3;
if(tries%13==0){
int k=sampled++%16;
for(int j=0;j<n;j++)ordering[k][qt[j]]=j;
}
if(n>=48&&tries%281==126&&qw()+.032<stop){
auto compress=[&](){
double qb=min(stop,qw()+.024);
zD work(QA);
int count=min(16,sampled);
double dp[qx]={};int split[qx];
double q2=.34+.42*zU();
for(int j=1;j<=n;j++){
dp[j]=-1e80;
int qu=(1<<count)-1;
double weak=0;
for(int i=j-1;i>=max(j-16,0);i--){
if(i<j-1){
int x=qt[i],y=qt[i+1];
for(int a=qu;a;a&=a-1){
int q=__builtin_ctz(a);
if(ordering[q][y]!=ordering[q][x]+1)qu^=1<<q;
}
weak+=max(0.,loss(x,y)*n);
}
int len=j-i;
double value=dp[i]-q2-.006*len*len+.26*__builtin_popcount(qu)*(len-1)/max(1,count)-weak*.36+.08*zU();
if(value>dp[j]){split[j]=i;dp[j]=value;}
}
}
qD len,b;
for(int j=n;j;j=split[j])len.push_back(j-split[j]);
reverse(len.begin(),len.end());int m=len.size();
if(m<5)return;
int u=-1,v=-1,back=0;
for(int loop=0;loop<8&&qw()<qb;loop++){
b.assign(1,0);for(int a:len)b.push_back(b.back()+a);
double qn=back?1.e-13:-.63/n;zC pick{};Sol Qm;
int A=0,B=0,D=0;
for(int a=0;a<m-1;a++){
if(qw()>=qb)return;
int l=work.at(b[a]-1);
for(int c=a+1;c<m;c++){
if(Lo[work.at(b[c])]>b[a])continue;
int x=work.at(b[c]);
if(x==v&&l==u)continue;
for(int d=c+1;d<=m;d++){
if(b[a]+b[d]-b[c]>Hi[work.qG[b[a]]])break;
zC qN{b[a],b[c],b[c],b[d]};
Sol value;double g=work.test(qN,qn,value);
if(g<=qn)continue;
if((work.at(b[c]-1)==u&&work.at(b[d])==v)||(work.at(b[d]-1)==u&&work.at(b[a])==v))continue;
qn=g;pick=qN;Qm=value;A=a;B=c;D=d;
}
}
}
if(!pick.end)break;
if(qn<=0)back++;
u=work.at(pick.QH-1);v=work.at(pick.QH);
work.apply(pick,Qm);rotate(len.begin()+A,len.begin()+B,len.begin()+D);
}
};
compress();
}
if(QX>1||(!narrow&&zq(8))){
struct Q9{
zD r;
int Qk;
double qz;
};
struct Pick{
zC m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Q9> qS,QE;
qS.reserve(10);QE.reserve(10);
qS.push_back({QA,cut,QD});
double QW=.81+.14*zU();
int Qi=4+zq(4);
static int Qa[qx][qx];
for(int z=0;z<min(Qw,17)&&qw()<stop;z++){
Pick top[10];int num=0;
double qo=qT-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qF=qS[j];auto& p=qF.r;
int k=qF.Qk;
Qa[p.at(k-1)][p.at(k)]=qA;
double q2=p.value.za()-qF.qz;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qA)return;
zg Qe=mode==0?0:zP(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qi+Qe>qj)return;
double q=q2+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qe*zn;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qe-QA.value.qi);
if(val+.3*zr<=qo)return;
val+=.3*zr*zU();
if(val<=qo)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qK)return;
zC mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qe,p.value.qe+zo[l][y]+zo[m][t]+zo[h][x]-zo[l][x]-zo[m][y]-zo[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qz+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zM==num)num=min(num+1,Qi);
while(zM&&top[zM-1].qK<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qo=top[num-1].qK;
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
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qK=p.v.za()-p.tax-rent*(p.v.qi-QA.value.qi);
if(qK>max(zR,qT-.16/n)){zR=qK;branch=row.qG;z9=p.tax;}
}
if(qa.za()>zw+1e-12)break;
qS.swap(QE);
}
}else
for(int t=0;t<Qw&&qw()<stop;t++){
zC qk{};
Sol qN;
double high=-1e9,zs=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zC Qm{};
double bias=.019/n;
auto qO=[&](zC m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zx=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zx+=qr[z][x]-qr[y][u];
else zx+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zB X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zP(X,Y+Z)+zP(Y,Z);
zg qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qn=zx-zn*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qn<=zs)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qA)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qG[b]]==qA||ban[r.qG[c-1]][x]==qA)return;
check(z,r.qG[b],a+d-c);check(r.qG[c-1],x,a+d-b);
}
double ql=qn+min(floorGap,weak)*credit+zr*zU();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qv;qv=zc;zc=ql;Qm=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zq(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zc)return;
Qh[i]=Zc;zc=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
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
double merit=zc+min(bias,.23*(zc-qv+(close?0:zc-third)));
if(merit>high){
high=merit;qk=Qm;qN=ins;qd=send;
zs=max(zs,high-bias-floorGap*credit-zr);
}
}
};
++Zc;
int rad=narrow?17:close?7:zq(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.QH,qk.Q5,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qk;
auto qz=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z0-=qz(a)+qz(b)+qz(d)+(b==c?0:qz(c));
r.apply(qk,qN);
z0+=qz(a)+qz(a+d-c)+qz(d)+(b==c?0:qz(a+d-b));
if(qa.za()>zw+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-z0>zR&&r.value.za()-z0>qT-.175/n){
zR=r.value.za()-z0;z9=z0;branch=r.qG;
}
if(r.value.za()<zw-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zE(ans,r.qG,zq(2),stop);
bool win=qa.za()>zw+1e-12;
if(win){zW=0;q5=max(6,q5-2);}
else if(++zW%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zR>qT?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qt=ans;QA=zD(ans);QD=zz(ans);qT=qa.za()-QD;
}else if(zR+z9>zw-.86/n&&zR>qT+drift*log(zU())){
qt=move(branch);qT=zR;QD=z9;QA=zD(qt);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zq(n-1),u=qt[j-1],v=qt[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QD=zz(qt);qT=QA.value.za()-QD;
}
}
reset();
}
void search(){
if(QJ()){Qn=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qw()+.75,zJ*.35));
if(!qh) QC(min(hard*.2,qw()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zm))qf=min(qf,qw()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qw()>=qf)return;
QS();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zm){
for(int t=0;t<3&&!Qn&&qw()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qn);
qR(matching(denom,0.,0.,min(qf*.30,qw()+.29)));
if(Q+qa.qe.qn==denom)break;
}
}
}
if(Qn)return;
zD Zb(ans);
Zb.zY(min(qf,qw()+.14),16);
if(zm&&qh) zK(min(qf,qw()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zR=!qh&&z3<75*n;
qD Qg=q6;
if(!qh&&z5.qi<qj-qj/200){
for(int q4=0;q4<4&&qw()<qf*.13;++q4){
qD qc=bundles(q4<2?q6:ans,.02+q4*.019,q4%2);
if(eval(qc).qi>qj)continue;
zD zu(qc);
qR(qc);
zu.zY(min(qf,qw()+.023),5);
zE(ans,zu.qG,q4%2,min(qf,qw()+.012));
}
}
double QY=qa.za();
int zW=0;
for(int qp=0;qw()<qf;++qp){
if(qa.za()>QY+1e-8){QY=qa.za();zW=0;}
else ++zW;
if(zW>=5&&qw()>.94&&(n<=68||z3<=9*n))break;
bool qX=!zm&&z5.qi>=qj-qj/200;
if(zR&&!qX&&qw()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qi=min(qp%3==0?620:470,148000/n);
qD zu=Qp(ans,w,Qi,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qw()+.50),true);
if(eval(zu).qi<=qj){
zD tune(zu);
tune.zY(min(qf,qw()+.03),5);
}
}
if(!qh&&qw()<qf){
int w=qX?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qw()+(qX?.25:.12)));
}
if(qX&&!qh&&qw()<qf){
int qC=qp%3==0?14:qp%3==1?21:10;
int qB=min(520,106000/n);
Qp(qp%3==0?q6:ans,qC,qB,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qw()+.49),true);
}
if(qp&&!qh){
double qb=min(qf,qw()+.035);
for(int k=0;k<3&&qw()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zm&&qh&&qp) zK(min(qf,qw()+.15));
qD old=ans;
qD qc=ans;
if(qp%4==2&&(qX||qh||qp>4)){
qD qv=(!qX&&!qh)?
bundles(q6,.1,zq(2)):qW(q6,zq(2),.6+zU()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qR(qv);
qc=move(qv);
} else if(qX) qc=q6;
}
if(qp&&qh&&qp%3==1){
qD qv=matching(max(1,Q+qa.qe.qn),zm?0.:5.,.02*zU(),min(qf,qw()+.12));
if(eval(qv).qi<=qj){
qR(qv);
qc=move(qv);
}
}
zD work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qh) slice*=.45;
if(zR&&!qX) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qw()+slice),qp);
if(!qh&&qw()<qf){
double qb=min(qf,qw()+.050);
zE(ans,work.qG,qp&1,qb);
zE(ans,Qg,!(qp&1),qb);
zE(ans,old,qp&1,qb);
Qg=work.qG;
}
if(qw()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zD polish(ans);
polish.zY(min(qf,qw()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qi<=qj)Zf(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
