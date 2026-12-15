#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zf = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qA = 501;
constexpr zf INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Qd = Clock::now();
double zJ = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Qd).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zk(int count){ return (uint64_t(rng())*count)>>32; }
double z9(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q1=0,size=0;
int qc(){
if(q1==size){
size=fread(buffer,1,sizeof buffer,stdin);
q1=0;
if(!size)return -1;
}
return buffer[q1++];
}
zf qV(bool QO=false){
int c=qc();
while (c>=0&&c<=' ') c=qc();
zf value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qc();
}
if(!QO)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qc(); c>='0'&&c<='9'; c=qc(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zt;
struct Link{
int qt=0,zx=0;
Link operator+(Link b) const{ return{qt+b.qt,zx+b.zx}; }
Link operator-(Link b) const{ return{qt-b.qt,zx-b.zx}; }
};
struct zr{
zf zz=0,zO=0;
zr operator+(zr b) const{ return{zz+b.zz,zO+b.zO}; }
zr operator-(zr b) const{ return{zz-b.zz,zO-b.zO}; }
};
zf zP(zr a,zr b){ return b.zz*a.zO-a.zz*b.zO; }
int n,Q,Lo[qA],Hi[qA];
zf qj,zi;
double zp;
zr zu[qA];
Link zs[qA][qA];
qE pre[qA],zX[qA],topo;
bitset<qA> q5[qA],succs[qA];
bool qh=true,zo=true;
struct Sol{
zf qi=INF;
Link qe;
double zb() const{
return log(max(1e-100,double(Q+qe.qt))) - qi*zp - qe.zx*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return zb()>qv.zb()+1e-13;
}
};
Sol qa,z6;
qE ans,q7;
bool readProblem(){
n=zt.qV();
if(n<1||n>=qA)return false;
zf Q5=zt.qV();
qj=zt.qV();
zp=1./qj;
for(int i=0;i<n;++i){
Q+=zt.qV(true);
zu[i]={zt.qV(),zt.qV()};
zi+=Q5*zu[i].zO+zt.qV()*zu[i].zz;
if(zP(zu[i],zu[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zs[i][j].qt=zt.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zs[i][j].zx=zt.qV(true);
int m=zt.qV();
qh=(m==0);
while (m--){
int u=zt.qV()-1,v=zt.qV()-1;
zX[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qT(n);
for(int u=0;u<n;++u){
Lo[u]=zt.qV()-1;
Hi[u]=zt.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qT[u]=pre[u].size();
if(!qT[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q5[u].count()));
for(int v:zX[u]){
q5[v]|=q5[u];
q5[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qT[v]) topo.push_back(v);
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
Sol eval(const qE& qd){
if(int(qd.size())!=n)return{};
Sol value{zi,{}};
zf context=0;
bitset<qA> Ql;
int q9=n;
for(int k=0;k<n;++k){
int u=qd[k];
if(u<0||u>=n||Ql[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Ql[v])return{};
Ql.set(u);
value.qi+=context*zu[u].zO;
context+=zu[u].zz;
value.qe=value.qe+zs[q9][u];
q9=u;
}
return value;
}
void qR(const qE& qd){
Sol v=eval(qd);
if(v.qi<z6.qi){
z6=v;
q7=qd;
}
if(v.beats(qa)){
qa=v;
ans=qd;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qx(n),q6(all+1);
vector<zf> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qx[i]|=1<<u;
}
for(int qw=1;qw<=all;++qw)
q6[qw]=q6[qw&(qw-1)]+zu[__builtin_ctz(qw)].zz;
tail[all]=0;
for(int qw=all-1;qw>=0;--qw){
for(int s=qx[__builtin_popcount(qw)]&~qw;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qw))
tail[qw]=min(tail[qw],tail[qw|(1<<u)]+q6[qw]*zu[u].zO);
}
}
qE zC;
int qw=0;
for(int k=0;k<n;++k){
for(int s=qx[k]&~qw;s;s&=s-1){
int u=__builtin_ctz(s),qc=qw|(1<<u);
if(!(qK[u]&~qw)&&tail[qw]==tail[qc]+q6[qw]*zu[u].zO){
zC.push_back(u);
qw=qc;
break;
}
}
}
qR(zC);
if(n>11)return false;
zC.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z5,Sol cur,int qJ)->void{
if((++calls&4095)==0&&qz()>zJ*.55) done=false;
if(!done)return;
if(z5==all){
if(cur.beats(qa)) qR(zC);
return;
}
for(int s=qx[zC.size()]&~z5;s;s&=s-1){
int u=__builtin_ctz(s),qc=z5|(1<<u);
zf qi=cur.qi+q6[z5]*zu[u].zO;
if(qK[u]&~z5||qi+tail[qc]>qj)continue;
zC.push_back(u);
visit(visit,qc,{qi,cur.qe+zs[qJ][u]},u);
zC.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qX(const qE& hint,bool qg,double focus){
vector<int> Qf(n),rel(n),QH(n),qT(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qf[u]=qg?n-1-Lo[u]:Hi[u];
++QH[Qf[u]];
qT[u]=(qg?zX[u]:pre[u]).size();
}
for(int i=0,ze=0;i<n;++i){
ze+=QH[i];
QH[i]=i+1-ze;
}
qE result;
int q9=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QH[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qT[u]||rel[u]>i||Qf[u]>bound)continue;
Link zS=qg?zs[u][q9]:zs[q9][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zS.qt/qm-rho*zS.zx)+.04*z9());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qT[pick]=-1;
for(int v:(qg?pre[pick]:zX[pick])) --qT[v];
for(int j=i+1;j<Qf[pick];++j) --QH[j];
result.push_back(pick);
q9=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qr(n,-1),Qe(n,-1);
auto augment=[&](auto&& self,int u,int qB)->bool{
for(int v:(qg?pre[u]:zX[u])) if(Qe[v]!=qB){
Qe[v]=qB;
if(qr[v]<0||self(self,qr[v],qB)){
qr[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qr;
}
qE contract(qE qr,bool qg,bool& unique){
vector<zr> size(zu,zu+n);
vector<qE> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qE qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
zf zB=u<0?0:zP(size[u],size[v]);
if(u<0||(qg?zB>0:zB<0)){
u=v;
tie=false;
} else if(!zB) tie=true;
}
if(tie) unique=false;
auto& dest=qr[u]<0?qW:q8[qr[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qr[u]>=0) size[qr[u]]=size[qr[u]]+size[u];
for(int& p:qr) if(p==u) p=qr[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qt(const qE& a,const qE& b,double zm,int Qx){
if(a.empty()||b.empty()||qz()>=zm)return;
const qE* zg[2]={&a,&b};
int QU[qA],where[qA],qK[qA]={};
int count[2]={int(a.size()),int(b.size())};
zf zz[2][qA]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zg[s])[j];
QU[u]=s;
where[u]=j;
zz[s][j+1]=zz[s][j]+zu[u].zz;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QU[u]!=QU[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,ze=(count[0]+1)*stride;
struct Step{ zf qI; int u,to; };
struct Cell{
zf low=INF;
Step move[2];
int qT=0;
};
vector<Cell> grid(ze);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zK=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zg[s])[index],to=at+(s?1:stride);
if(zK<Lo[u]||zK>Hi[u]||qK[u]>zK-index||grid[to].low==INF)continue;
zf qs=zu[u].zO*(zz[0][i]+zz[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qT++]={qs,u,to};
}
for(int k=0;k<state.qT;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zf Qy=qj-zi-grid[0].low;
qE qd;
for(int at=0;at!=ze-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qd.push_back(move.u);
at=move.to;
}
qR(qd);
if(Qy<0)return;
vector<array<double,2>> value(ze);
double zI=1,low=1,high=0;
for(int it=0;it<Qx&&qz()<zm;++it){
double qm=max(1,Q+qa.qe.qt);
auto zS=[&](int u,int v){ return zs[u][v].qt/qm-zs[u][v].zx*rho; };
for(int at=ze-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qT;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qT ? -1e100:0.;
for(int h=0;h<zc.qT;++h)
future=max(future,zS(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qI*zp;
}
}
int q9=n;
zf qN=Qy;
qd.clear();
bool constrained=false;
for(int at=0;at!=ze-1;){
auto& cell=grid[at];
int k=0;
if(cell.qT==2){
k=value[at][1]+zS(q9,cell.move[1].u)>value[at][0]+zS(q9,cell.move[0].u);
if(cell.move[k].qI>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qI;
q9=x.u;
qd.push_back(q9);
at=x.to;
}
qR(qd);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qt==qm)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zq,const qE& qc){
int a[3][qA],l[3]={},id[qA],at[qA],need[qA][3]={};
zf sum[3][qA]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zq[j];u>=0;u=qc[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zu[u].zz;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zO=1;
for(int pass=0;pass<9&&qz()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zJ*.65)return false;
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
Link e=zs[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qt/qm-e.zx*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zu[u].zz)*zu[u].zO*zp*zO;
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
Sol r=eval(q);qR(q);
if(r.qi>qj){zO*=10;continue;}
if(zO>1)return false;
if(qm==Q+r.qe.qt)return true;
qm=max(1,Q+r.qe.qt);
}
return false;
}
double qL[2][qA],QT=1;
bool pr;
template<class F>void QD(F c,double QA,int Qx,double q9){
double Qa[2][qA]={};
for(int h=0;h<Qx&&qz()<q9;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qk[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Qa[1-a][j];
if(q<=qk[9])continue;
int k=9;
while(k&&q>qk[k-1])qk[k]=qk[k-1],k--;
qk[k]=q;
}
double v=qk[9];
for(int k=8;k>=0;k--)v+=(qk[k]-v)*QA;
Qa[a][i]+=(v-Qa[a][i])*.76;
}
}
memcpy(qL,Qa,sizeof Qa);
}
void braid(qE zq,const qE& qc,int qC,double zO,double qb,bool rev,double Q3){
int m=zq.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qA],id[qA],Qf[qA],Qr[qA],Qw[qA]={};
qE zg[96];
zr suf[qA];
for(int i=0;i<m;i++){
auto& l=zg[i];
for(int u=zq[i];u>=0;u=qc[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q9=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q9;id[u]=i;
Qf[u]=rev?n-1-Lo[u]:Hi[u];
Qr[u]=rev?n-1-Hi[u]:Lo[u];
zr a=zu[u];if(rev)swap(a.zO,a.zz);
suf[u]=suf[q9]+a;Qw[u]=Qw[q9]+1;q9=u;
}
}
static zf D[qA][qA],qI[qA][qA];
static double link[qA][qA];
double qm=max(1,Q+max(qa.qe.qt,60000*(n-1)));
zf qZ=zi;
for(int i=0;i<m;i++)for(int u:zg[i]){
qZ+=(suf[u].zz-suf[nx[u]].zz)*suf[nx[u]].zO;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q5[x])[y]||Qr[x]>=Qf[y])return INF;
return D[nx[x]][y]+(suf[x].zz-suf[nx[x]].zz)*suf[y].zO;
};
zf x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
qZ+=D[zg[i][0]][zg[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zs[v][u]:zs[u][v];
link[u][v]=e.qt/qm-e.zx*rho;
}
if(m>=5&&m<=25){
QD([&](int i,int j){
return (rev?q5[j][i]:q5[i][j])||Qr[i]+1>Qf[j]||Qr[j]>Qf[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qA][qA],Z[qA][qA],P[qA][qA];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zp*n*zO;};
auto QA=[&](int p,int q){
if((rev?succs[p]:q5[p])[q]||Qr[p]+1>Qf[q]||Qr[q]>Qf[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(QA(u,v),QA(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qJ,q9;zf qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QC[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qJ,u;};
vector<Record> hist;hist.reserve(2*qC*n);
State first{};first.alt=nil;first.top={0,-1,n,qZ};
for(int i=0;i<m;i++)first.QC[i]=zg[i][0];
vector<State> qU(1,first),zT;
int size=1;while(size<2*m*qC)size*=2;
vector<int> qB(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qC);
uint64_t QP[qA],zy=67438199;
for(int i=0;i<n;i++){zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;QP[i]=zy;}
double QW=zO*zp;
double bias[qA];
for(int u=0;u<n;u++)bias[u]=log(Qw[u])*Q3/n;
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qU.size());s++){
const auto& p=qU[s];auto a=p.QC;
int Qj=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qf[a[i]]<=k){
if(Qj!=-1||Qf[a[i]]<k){Qj=-2;break;}
Qj=i;
}
if(Qj==-2)continue;
for(int i=Qj<0?0:Qj;i<(Qj<0?m:Qj+1);i++){
int u=a[i];if(u==n||Qr[u]>k)continue;
bool ok=true;
for(int v:(rev?zX[u]:pre[u]))if(Qw[a[id[v]]]>=Qw[v]){ok=false;break;}
if(!ok)continue;
zf c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qj?p.top.val+link[p.top.q9][u]:-1e90;
double y=p.alt.qs+c<=qj?p.alt.val+link[p.alt.q9][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*QW+bias[u]-hold,q.qJ,u,q.qs+c};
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
t=qU[b.src];t.key=b.key;t.QC[b.i]=nx[t.QC[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qJ,e->q9});e->qJ=hist.size()-1;
}
}
qU.swap(zT);
}
for(auto e:{qU[0].top,qU[0].alt})if(e.val>-1e80){
qE qd;
for(int k=e.qJ;k>=0;k=hist[k].qJ)qd.push_back(hist[k].u);
if(!rev)reverse(qd.begin(),qd.end());
qR(qd);
}
}
bool QK(){
qE ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qX(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qE qr=cover();
qE qc(n,-1),zq;
for(int u=0;u<n;++u){
if(qr[u]<0) zq.push_back(u);
else qc[qr[u]]=u;
}
if(zq.size()==1)return qa.qi<=qj;
if(zq.size()==3&&weave(zq,qc))return true;
int z4=0;
for(int u=0;u<n;u++)z4+=Hi[u]-Lo[u];
if(zq.size()>=4&&int(zq.size())<=min(96,max(24,n/6))&&z4>60*n){
int m=zq.size();
int qC=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zq,qc,z?qC:qC/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zq.size()==2){
qE zg[2];
for(int s=0;s<2;++s)
for(int u=zq[s];u>=0;u=qc[u]) zg[s].push_back(u);
Qt(zg[0],zg[1],min(zJ*.65,qz()+.25),22);
}
if(zo)return false;
qE z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zJ*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qr;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?zX[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qE qd=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qd[i]]=i;
Sol v=eval(qd);
qR(qd);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qX(qd,back,0));
qR(qX(qd,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zP(zu[x],zu[y])>0;});
qR(qX(ql,false,0));
qR(qX(ql,true,0));
return false;
}
bool Qq=false;
qE matching(double qm,double zO,double noise,double qb,const vector<qE>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qE& qc){
qE qd;
qd.reserve(n);
for(int u=qc[m-1];u!=m-1;u=qc[u]){
if(!q4) qd.push_back(u);
else qd.insert(qd.end(),pieces[u].begin(),pieces[u].end());
}
return qd;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q4){
Link e=zs[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zx-e.qt/qm;
continue;
}
double w=rho*zs[u][v].zx-zs[u][v].qt/qm;
if(u<n&&v<n){
if(q5[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zO*max(0LL,-zP(zu[u],zu[v]))*zp;
}
qs(u,v)=w+noise*z9()/n;
}
vector<int> zW(m,-1),qc(m,-1),qJ(m);
vector<double> zj(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QJ,double zw=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QJ,zG=-1;
double zE=0;
while (u!=-1){
double qZ=u==QJ?0:zE-qs(u,qc[u])+zj[qc[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=qZ+qs(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qJ[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zW[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zw+1e-12)return false;
zE=qF[v];
done[v]=1;
zG=v;
u=zW[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qF[j]-zE;
while (zG>=0){
u=qJ[zG];
zW[zG]=u;
swap(qc[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qb)return{};
if(!augment(row))return{};
}
if(zo&&zO==0&&noise==0&&qm==Q+qa.qe.qt){
double internal=0;
if(q4) for(auto& qd:pieces) for(int i=1;i<int(qd.size());++i){
Link e=zs[qd[i-1]][qd[i]];
internal+=rho*e.zx-e.qt/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qz)->void{
if(qz()>=qb||Qz>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qc[i]);
double Q2=log(qm)-1.+Q/qm-sum-z6.qi*zp;
if(Q2<=qa.zb()+1e-12)return;
vector<int> cycle;
bitset<qA> Ql;
for(int i=0;i<m;++i) if(!Ql[i]){
int size=0;
vector<int> QB;
for(int u=i;!Ql[u];u=qc[u]){
Ql.set(u);
++size;
if(!locked[qc[u]]) QB.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qR(expand(qc));
return;
}
if(QB.empty())return;
if(cycle.empty()||QB.size()<cycle.size()) cycle=move(QB);
}
auto oldNext=qc,oldOwner=zW;
auto oldPotential=zj;
int QO=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qc[u];
qc[u]=zW[v]=-1;
forbidden[u*m+v]=1;
double zw=qs(u,v)-zj[v]+Q2-qa.zb();
if(augment(u,zw)) dfs(dfs,Qz+1);
forbidden[u*m+v]=0;
qc=oldNext;
zW=oldOwner;
zj=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qc[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q4&&leafBound<=qa.zb()+1e-11)
Qq=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z7(m,-1);
int zl=0;
for(int i=0;i<m;++i) if(z7[i]<0){
for(int j=i;z7[j]<0;j=qc[j]) z7[j]=zl;
++zl;
}
priority_queue<Join> Q4;
auto qS=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qc[u],y=qc[v];
Q4.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qS(u,v);
while (zl>1){
if(qz()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z7[u]==z7[v]||qc[u]!=x||qc[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qc[u],qc[v]);
--zl;
for(int i=0;i<m;++i){ qS(u,i);qS(v,i); }
}
return expand(qc);
}
void zL(double qb){
if(n<12)return;
vector<double> z8(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qb;++iter){
double qm=max(1,Q+qa.qe.qt);
int size=min(n-1,25+zk(min(n,120)));
int center=zk(n),pivot=ans[center];
auto zS=[&](int u,int v){return n*(zs[u][v].qt/qm-rho*zs[u][v].zx);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z9();
switch (iter%4){
case 0: z+=3.*zS(u,v);break;
case 1: z-=2.*max({zS(u,pivot),zS(pivot,u),zS(v,pivot),zS(pivot,v)});break;
case 2: z+=zS(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z8[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z8[a]<z8[b];});
bitset<qA> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qR(matching(qm,0.,0.,min(qb,qz()+.014),QQ));
}
}
struct Node{
zf zz,z0;
int begin,end;
};
struct Edge{
int u,to;
zf qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.zb()+1e-11;
}
void zh(vector<Node>& q0,vector<Edge>& qe,double qb,bool qO=false,bool full=false){
auto QN=[&](const qE& zC,zf=INF){
if(qO) qR(qE(zC.rbegin(),zC.rend()));
else qR(zC);
};
int end=q0.size()-1;
q0[end].z0=0;
for(int i=end-1;i>=0;--i){
Node& qG=q0[i];
int qR=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qe[j];
if(q0[x.to].z0==INF)continue;
x.qI+=q0[x.to].z0;
qG.z0=min(qG.z0,x.qI);
qe[qR++]=x;
}
qG.end=qR;
for(int j=qG.begin;j<qG.end;++j) qe[j].qI-=qG.z0;
}
if(q0[0].z0>=INF)return;
const zf Qn=qj-zi-q0[0].z0;
qE qd;
qd.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qI) ++e;
qd.push_back(qe[e].u);
i=qe[e].to;
}
QN(qd,qj-Qn);
if(Qn<0)return;
vector<zf> QI(q0.size(),INF);
QI[0]=0;
int z5=0;
for(int i=0;i<end;++i){
auto& qG=q0[i];
int begin=qG.begin;
qG.begin=z5;
if(QI[i]<=Qn) for(int j=begin;j<qG.end;++j){
Edge x=qe[j];
zf qs=QI[i]+x.qI;
if(qs>Qn)continue;
QI[x.to]=min(QI[x.to],qs);
qe[z5++]=x;
}
qG.end=z5;
}
qe.resize(z5);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zf lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qt);
auto zF=[&](int u,int v){
if(qO) swap(u,v);
return zs[u][v].qt/qm-rho*zs[u][v].zx;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qG=q0[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zF(x.u,qe[p].u));
x.value=qk-lambda*zp*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zf zR=0;
double qt=0;
for(int i=0;i!=end;){
const Node& qG=q0[i];
int Qp=qG.begin;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qk){qk=d;Qp=p;}
}
const auto& x=qe[Qp];
zR+=x.qI;
qt+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zf left=Qn;
qd.clear();
int q9=n;
for(int i=0;i!=end;){
const Node& qG=q0[i];
int Qp=-1;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zF(q9,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
Qp=p;
}
}
auto& x=qe[Qp];
qd.push_back(x.u);
left-=x.qI;
q9=x.u;
i=x.to;
}
QN(qd,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qt
+zp*(double(Qn)-qj-lambda*zR+(lambda-1)*Qn);
upperLog=min(upperLog,bound);
if(settled())return;
if(zR<=Qn&&(lambda==1||zR==Qn) &&
qm!=max(1,Q+qa.qe.qt)&&pass<4){
qm=max(1,Q+qa.qe.qt);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zR>Qn){
lo=lambda; lowGain=qt; lowCost=zR;
} else{
hi=lambda; highGain=qt; highCost=zR;
if(lambda==1||zR==Qn)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qb||Qn==0||qm<=1)return;
const double q1=log(qm)-1.+Q/qm-(qj-Qn)*zp;
double zG=qa.zb()-q1;
struct Label{ double zF; zf money; int qc; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qd.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qJ,zf cash,double qq)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qq>zG+1e-12){
QN(qd);
zG=qa.zb()-q1;
}
return;
}
pair<double,int> Qb[64];
int count=0;
for(int p=q0[qG].begin;p<q0[qG].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zF(qJ,x.u)+x.value;
if(qq+value+(lambda-1)*cash*zp<=zG+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&Qb[j-1].first<value){
Qb[j]=Qb[j-1];
--j;
}
Qb[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=Qb[k].second;
const Edge& x=qe[p];
zf rest=cash-x.qI;
double zH=qq+zF(qJ,x.u)-x.qI*zp;
bool dominated=false;
int *link=&first[p],Ql=0;
while (*link>=0&&Ql++<32){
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
explore(explore,0,n,Qn,0.);
}
void QE(double qb){
using Set=bitset<qA>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qC=0;
for(int u=0;u<n;++u) qC+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qC);
}
if(peak>32&&n>20){
qE qr=cover();
if(count(qr.begin(),qr.end(),-1)>4)return;
}
struct Prefix{ Set z5; uint64_t key; };
uint64_t hashes[qA];
uint64_t zy=913187;
for(int u=0;u<n;++u){
zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;
hashes[u]=zy;
}
vector<Prefix> qU(1),zT;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qB(65536,-1);
int qZ=0;
for(int k=0;k<n;++k){
qE qN;
int Qf=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++Qf;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QV=q0.size();
for(const auto& p:qU){
if((qZ&255)==0&&(qz()>qb||qe.size()>680000||q0.size()>240000))return;
q0[qZ].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qf;++j) if(!p.z5[qN[j]]){
if(forced>=0){ forced=-2;break; }
forced=qN[j];
}
int branches=0;
if(forced!=-2) for(int u:qN){
if(forced>=0&&Hi[u]>k)break;
if(p.z5[u]||(q5[u]&~p.z5).any())continue;
if(++branches>30)return;
Set add=p.z5;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qB[h]==k&&zT[table[h]].z5!=add) h=(h+1)&65535;
if(qB[h]!=k){
if(zT.size()>=25000)return;
qB[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
q0.push_back({q0[qZ].zz+zu[u].zz,INF,0,0});
}
qe.push_back({u,QV+table[h],q0[qZ].zz*zu[u].zO,0});
}
q0[qZ].end=int(qe.size());
++qZ;
}
if(zT.empty())return;
qU.swap(zT);
}
if(qz()<qb&&qU.size()==1) zh(q0,qe,qb,false,true);
}
struct zQ{
int Qd,Q6,QM,end;
};
struct zN{
qE qH;
int zK[qA];
zr q2[qA];
Sol value;
double qy=0;
zf Qn;
explicit zN(qE zC):qH(move(zC)),value(eval(qH)),Qn(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zK[u]=k;
q2[k+1]=q2[k]+zu[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q8(zQ m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:zX[u]) if(zK[v]>=b&&zK[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zK[v]>=b&&zK[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qH[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qH[k]])return false;
}
return true;
}
double test(zQ m,double qn,Sol& qP,bool QL=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zf zn=0;
if(!zo){
zr left=q2[b]-q2[a],middle=q2[c]-q2[b],right=q2[d]-q2[c];
zn=zP(left,middle+right)+zP(middle,right);
}
zf qi=value.qi+zn;
if(qi>Qn)return qn;
int QC=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zB=zs[QC][u]+zs[y][tail]-zs[QC][x]-zs[v][tail];
if(b==c) zB=zB+zs[v][x]-zs[y][u];
else{
int f=qH[b],l=qH[c-1];
zB=zB+zs[v][f]+zs[l][x]-zs[y][f]-zs[l][u];
}
double charge=zn*zp+rho*zB.zx;
if(qi>qj||value.qi>qj)
charge+=qy*zp*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int qZ=Q+value.qe.qt;
double gainChange=0;
if(zB.qt){
if(qZ>0&&qZ+zB.qt>0){
double r=double(zB.qt)/qZ;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zB.qt>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QL&&!Q8(m)))return qn;
qP={qi,value.qe+zB};
return deltaScore;
}
void apply(zQ m,Sol qP){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qP;
if(value.beats(qa)||value.qi<z6.qi) qR(qH);
}
void z1(double qb,int sweeps){
Qn=max(qj,value.qi);
qy=value.qi>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zk(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qb)return;
double qn=1e-13;
Sol qP;
zQ qk{};
auto consider=[&](zQ m){
Sol zH;
double d=test(m,qn,zH);
if(d>qn){
qn=d;
qk=m;
qP=zH;
}
};
int lo=Lo[qH[i]],hi=Hi[qH[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qH[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qH[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qH[j]]<=i) consider({i,end,j,j+len});
}
if(qk.end){
apply(qk,qP);
Qn=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qA],inE[qA];
void QS(){
int z4=0;for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
pr=z4>=70*n&&n>50&&qz()<1.14;
if(pr&&!zo&&qj>=z6.qi&&qj-z6.qi<=qj/82)
QT=clamp(.047*qj/(qj-z6.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qt));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zP(zu[i],zu[j])>0;});
int loc[qA];
zr cum[qA];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zu[s[i]];}
static float ql[qA][qA];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zs[i][j].zx-zs[i][j].qt/qm;
if(!zo){
zr p=zu[i]+zu[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zP(zu[s[k]],p)>0) l=k+1;
else h=k;
}
zf d=zP(zu[s[a]],cum[l]-cum[a+1])+zP(cum[b]-cum[l],zu[s[b]]);
if(loc[i]>loc[j])d+=zP(zu[j],zu[i]);
z+=d*zp*.95*QT;
}
ql[i][j]=z;
}
if(pr){
QD([&](int i,int j){
return q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any()?0.:-double(ql[i][j]);},zo?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zQ propose(const zN& qd){
int i=zk(n),j=0;
unsigned kind=zk(16);
if(kind<8){
int u=qd.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zk(wanted.size()),zk(wanted.size()));
j=qd.zK[wanted[z8]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zk(kind>=6?min(33,n):7);
if(zk(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zk(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zk(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z4=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zk(min(z4/2,8));
int right=zk(2)?left:1+zk(min(z4-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zk(min(z4-1,12));
int k=zk(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QY(zN& r,double temp){
int i=zk(n);
int len=1;
if(zk(3)) len+=zk(min(n-i,zk(3)?4:14));
int e=i+len;
const qE& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zK[p]<i) lo=max(lo,r.zK[p]+1);
for(int s:zX[u]) if(r.zK[s]>=e) hi=min(hi,r.zK[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qt);
auto zS=[&](int a,int b){
return zs[a][b].qt*slope-zs[a][b].zx*rho;
};
auto insert=[&](int a,int b){
return zS(a,x)+zS(y,b)-zS(a,b);
};
zr load=r.q2[e]-r.q2[i];
double za[qA];
zf spare=r.Qn-r.value.qi;
za[i]=insert(r.at(i-1),r.at(e));
double qk=za[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zf qs=zP(r.q2[i]-r.q2[j],load);
za[j]=qs<=spare?insert(r.at(j-1),u)-qs*zp:-1e80;
qk=max(qk,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zf qs=zP(load,r.q2[j+len]-r.q2[e]);
za[j]=qs<=spare?insert(u,r.at(j+len))-qs*zp:-1e80;
qk=max(qk,za[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(za[j]+9*temp>qk) sum+=exp((za[j]-qk)/temp);
za[j]=sum;
}
int j=lower_bound(za+lo,za+hi+1,z9()*sum)-za;
if(j==i||j>hi)return;
zQ m=j<i?zQ{j,i,i,e}:zQ{i,e,e,j+len};
Sol qP;
if(r.test(m,-1e50,qP,true)>-1e50) r.apply(m,qP);
}
void zD(qE a,qE b,bool qg,double qb){
if(a==b||qz()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qA],ib[qA];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qU(1,{0,0}),qc;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qA]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int q1=q0.size();
qc.clear();
for(auto Q7:qU){
int x=Q7.x,y=Q7.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zK=qg?n-1-k:k;
if(zK<Lo[u]||zK>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zr qM=zu[u];
if(qg) swap(qM.zz,qM.zO);
if(index[i]<q1){
index[i]=int(q0.size());
q0.push_back({q0[at].zz+qM.zz,INF,0,0});
qc.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zz*qM.zO,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qc.empty())return;
qU.swap(qc);
}
zh(q0,qe,qb,qg);
}
void bridge(zN& r,double temp){
int k=zk(n),u=r.qH[k];
bool qg=zk(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zk(adj.size()),zk(adj.size()))],j=r.zK[v];
if(qg) swap(k,j);
if(j==k+1)return;
zQ qk{};
Sol pick;
double zJ=temp*log(z9());
auto qS=[&](zQ m){
Sol val;
double d=r.test(m,zJ,val);
if(d>zJ){zJ=d;qk=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qH[i]]-i);
if(Lo[r.qH[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qH[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qH[i]])continue;
qS({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qS({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qS({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qS({j,k+1-h,k+1-h,k+1});
}
}
if(qk.end) r.apply(qk,pick);
}
void Zb(zN& qW,double qb,int qo){
double begin=qz();
if(qb<=begin)return;
bool qY=!zo&&z6.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zo&&qh) heat*=.48;
if(!zo&&qh&&!qo) heat=.094/n;
if(!qY&&!zo&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qW.qH;
qW.Qn=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zo?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qE qa=ans;
zD(qa,qW.qH,qo&1,min(qb,qz()+.006));
zD(checkpoint,qW.qH,!(qo&1),min(qb,qz()+.006));
checkpoint=qW.qH;
nextJoin+=.16;
}
qW.qy=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zN(ans);
if(t>.83) qW.Qn=qj;
if(!qY&&!zo){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QY(qW,temp*.92);
}
for(int qM=0,ze=qY||zo?1024:448;qM<ze;++qM){
zQ move=propose(qW);
if(!move.end)continue;
Sol qP;
double zw=temp*log(z9());
if(qW.test(move,zw,qP)>zw) qW.apply(move,qP);
}
}
}
qE Qs(qE ref,int qD,int qC,bool qO,double zO,
double bias,double qb,bool zV=false){
using zM=uint64_t;
if(qz()>=qb||int(ref.size())!=n)return{};
if(qO) reverse(ref.begin(),ref.end());
int loc[qA],rel[qA],Qf[qA];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qO?n-1-Hi[u]:Lo[u]);
Qf[u]=min(i+qD,qO?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qt);
auto worth=[&](int u,int v){
const Link& e=qO?zs[v][u]:zs[u][v];
return n*(e.qt/qm-rho*e.zx);
};
double row[qA]={},col[qA]={};
for(int qM=0;qM<4&&bias>0;++qM){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(qM&1)?b:a,v=(qM&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qf[u]<n-1)continue; }
else if(rel[u]+1>Qf[v]||Qf[u]+1<rel[v] ||
(qO?q5[v][u]:q5[u][v]))continue;
double z=worth(u,v)-((qM&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (qM&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Ze{int u,zd;};
struct End{double qq;int u,zd;};
struct Group{zM qw;End qk,qv;};
vector<Ze> history;
history.reserve(2*qC*n);
vector<Group> qp,qc;
const End empty{-1e80,n,-1};
qp.push_back({(zM(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qC*(4*qD+8)) size*=2;
vector<int> Q1(size,-1),qB(size,-1);
vector<zM> keys(size);
qc.reserve(qC*(qD+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zY;
int Qg=0;
if(zV){
q0.reserve(n*qC+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qC*4));
list.reserve(qC*(qD+2));
zY.resize(qC*(qD+2)+1);
}
const double QW=(qO?-1.:1.)*n*zO*zp;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zM need[64]={},zm[64]={},released=0;
zM full=(zM(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zM(1)<<p;
zm[max(0,Qf[u]-k)]|=zM(1)<<p;
for(int a:(qO?zX[u]:pre[u]))
if(loc[a]>=left) need[p]|=zM(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zm[d]|=zm[d-1];
qc.clear();
list.clear();
for(const Group& g:qp){
zM z3=full&~g.qw;
zM qx=z3&released;
if(!(g.qw&1)) qx&=1;
for(int d=0;d<qD&&qx;++d){
zM Qo=z3&zm[d];
if(__builtin_popcountll(Qo)>=d+1){qx&=Qo;break;}
}
if(!qx)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qv.u*(n+1)];
zr crossed;
while (qx){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zM bit=zM(1)<<p;
z3^=bit;
if(qx&bit){
qx^=bit;
if(!(need[p]&~g.qw)){
double s=g.qk.qq+a[u],t=g.qv.qq+b[u];
double value=max(s,t)-QW*zP(crossed,zu[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zd:g.qv.zd};
zM zc=(g.qw|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qB[h]==k&&qc[Q1[h]].qw!=zc) h=(h+1)&(size-1);
if(qB[h]!=k){
qB[h]=k;
keys[h]=zc;
Q1[h]=int(qc.size());
qc.push_back({zc,end,empty});
} else{
auto& e=qc[Q1[h]];
if(end.qq>e.qk.qq){e.qv=e.qk;e.qk=end;}
else if(end.qq>e.qv.qq) e.qv=end;
}
if(zV) list.push_back({Qg+int(&g-qp.data()),u,Q1[h]});
}
}
crossed=crossed+zu[u];
}
}
if(qc.empty())return{};
if(int(qc.size())>qC){
nth_element(qc.begin(),qc.begin()+qC,qc.end(),
[](const Group& a,const Group& b){return a.qk.qq>b.qk.qq;});
if(zV){
zM Qh=(zM(1)<<qD)-1;
for(int i=qC;i<int(qc.size());++i) if(qc[i].qw==Qh){
swap(qc[i],qc[qC-1]);
break;
}
}
qc.resize(qC);
}
if(zV){
int q1=q0.size();
q0.resize(q1+qc.size(),{0,INF,0,0});
fill(zY.begin(),zY.end(),-1);
for(int i=0;i<int(qc.size());++i){
zM key=qc[i].qw;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qB[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qB[h]!=k)return{};
zY[Q1[h]]=q1+i;
}
int it=0;
for(int j=Qg;j<q1;++j){
Node& qG=q0[j];
qG.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zY[x.zc];
if(to<0)continue;
int u=x.u;
zr qM=zu[u];
if(qO) swap(qM.zz,qM.zO);
q0[to].zz=qG.zz+qM.zz;
qe.push_back({u,to,qG.zz*qM.zO,0});
}
qG.end=qe.size();
}
Qg=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qc){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.qk);
if(g.qv.qq>-1e75) save(g.qv);
}
qp.swap(qc);
}
qE qd;
for(int i=qp[0].qk.zd;i>=0;i=history[i].zd) qd.push_back(history[i].u);
if(!qO) reverse(qd.begin(),qd.end());
qR(qd);
if(zV&&qz()<qb) zh(q0,qe,qb,qO);
return qd;
}
void bandSearch(qE qZ,int w,double qb){
if(qz()>=qb||qZ.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qc;
vector<int> lookup(1<<(2*w),-1);
int where[qA],qK[qA];
for(int k=0;k<n;++k) where[qZ[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=qZ[j];
int qw=0;
for(int p:pre[u]) if(where[p]>=left) qw|=1<<(where[p]-left);
qK[j-left]=qw;
}
int nextLayer=q0.size();
qc.clear();
unsigned qx=0;
for(int i=max(0,left);i<=right;++i){
int u=qZ[i];
if(Lo[u]<=k&&k<=Hi[u]) qx|=1u<<(i-left);
}
for(int qw:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zf zz=q0[id].zz;
unsigned q3=(qw&1)?qx&~qw:qx&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qK[j]&~qw)continue;
int u=qZ[left+j],zc=(qw|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=q0.size();
q0.push_back({zz+zu[u].zz,INF,0,0});
qc.push_back(zc);
}
qe.push_back({u,lookup[zc],zz*zu[u].zO,0});
}
q0[id].end=qe.size();
}
masks.swap(qc);
if(qe.size()>800000||masks.empty())return;
}
zh(q0,qe,qb);
}
void remix(const qE& qd,double qb,int Qx){
qE zg[2];
int run=1+zk(6),QU=0;
for(int u:qd){
if(!zk(run)) QU^=1;
zg[QU].push_back(u);
}
Qt(zg[0],zg[1],qb,Qx);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:zX;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zk(i+1)]);
}
qE qd=contract(cover(back),back,unique);
qR(qd);
if(qa.qi>qj) qR(qX(qd,back,0));
}
for(int it=0;qa.qi>qj&&qz()<qb;++it){
if(!q7.empty()){
zN work(q7);
work.z1(min(qb,qz()+.08),12);
if(qa.qi>qj) bandSearch(q7,4,qb);
if(qa.qi>qj&&qz()<qb)
Qs(q7,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q7,qb,0);
}
if(qa.qi<=qj)return;
qE qr(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?zX[u]:pre[u];
if(!q3.empty()) qr[u]=q3[zk(q3.size())];
}
qE qd=contract(qr,back,unique);
qR(qd);
for(int dir=0;dir<2;++dir){
qE qP=qX(qd,dir,0);
qR(qP);
if(qa.qi<=qj)return;
if(!qP.empty()&&qz()<qb){
zN repair(qP);
repair.z1(min(qb,qz()+.04),8);
}
}
}
}
qE bundles(const qE& Qh,double jitter,bool inverse){
struct Block{
qE qd;
int rel,Qf;
double center;
bitset<qA> in,qJ,qc;
};
vector<Block> q8(n);
int zW[qA],Qu[qA];
for(int k=0;k<n;++k){
int u=Qh[k];
zW[u]=u;
Qu[u]=k;
auto& b=q8[u];
b.qd={u};
b.rel=Lo[u];b.Qf=Hi[u];
b.qJ=q5[u]; b.qc=succs[u];b.in.set(u);
b.center=k;
}
auto Qv=[&](int u,int v){
return n*(zs[u][v].qt/max(1.,Q+88000.*(n-1))-zs[u][v].zx*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qq=Qv(u,v);
double row=out[0]==v&&out.size()>1?Qv(u,out[1]):Qv(u,out[0]);
double col=in[0]==u&&in.size()>1?Qv(in[1],v):Qv(in[0],v);
double zB=qq-.5*(row+col);
double zI=zB+.27*qq+jitter*(z9()-.5);
zI-=.12*abs(Qu[u]-Qu[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zW[u],b=zW[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qd.size(),sz=len+y.qd.size();
if(sz>30||x.qd.back()!=u||y.qd.front()!=v||(x.qJ&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qJ|y.qJ)&~all;
auto zX=(x.qc|y.qc)&~all;
if((pre&zX).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qf,y.Qf-len,n-sz-int(zX.count())});
if(lo>hi)continue;
for(int z:y.qd) zW[z]=a;
x.qd.insert(x.qd.end(),y.qd.begin(),y.qd.end());
x.rel=lo;x.Qf=hi;x.in=all;x.qJ=pre;x.qc=zX;
x.center+=y.center;
y.qd.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qd.empty())continue;
double k=b.center/b.qd.size();
double place=.75*k+.25*(b.rel+b.Qf+b.qd.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qd=q8[a].qd;
hint.insert(hint.end(),qd.begin(),qd.end());
}
return qX(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qA][qA];
static int qB=0;
double denom=1./max(1,Q+qa.qe.qt);
double out[qA]={},in[qA]={};
auto w=[&](int u,int v){
Link z=zs[u][v];return z.qt*denom-z.zx*rho;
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
int z4=0; for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
bool narrow=z4<n*100;
double qm=heat/n;
int Ql[qA]={},Zd=0;
qE qp=ans;
double qJ=qa.zb();
static float qs[qA][qA];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qu[qA][qA];
vector<pair<int,int>> touched;
auto ze=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qu[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qu[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qp[k-1],v=qp[k];
if(!qu[u][v])touched.push_back({u,v});
qu[u][v]+=.064/n;qs[u][v]=w(u,v)-qu[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zZ=0,q6=6;
zN Qi(ans);
double QF=0;
while(qz()<stop){
double rent=0;
if(QT>1){
qJ=Qi.value.zb()-QF;
rent=(QT-1)*zp*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zN r=Qi;
double z2=QF,Qc=0;
qE branch;
double zU=-1e90;
double zA=qa.zb();
++tries;++qB;
int op=0;
double ticket=z9()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qz=4+zk(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zk(2);
double zv=qm*(.3+z9())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zk(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zK[list[zk(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qz);
cut=zk(n+1-l);
if(zk(2))cut+=l;
}
for(int z=op==1?2+zk(14):0;z>0;--z){
int k=1+zk(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qn=qj+qj/800;
r.qy=3;
if(tries%97==9&&n>=74&&qz()+.02<stop){
auto strips=[&](){
int Qa=6+zk(5),qM=min((n-2)/Qa,4+zk(23));
int zE=qM-1;
if(zE<2)return;
int Qd=clamp(cut-zk(Qa)*qM-zk(zE),1,n-Qa*qM);
int low[qA],high[qA];
for(int u=0;u<n;u++){
low[u]=Lo[u];high[u]=Hi[u];
for(int v:pre[u])low[u]=max(low[u],Qi.zK[v]+1);
for(int v:zX[u])high[u]=min(high[u],Qi.zK[v]-1);
}
struct State{int item[10],qw;zr cumul[10];double qq;};
State A[92],B[92];int cnt=1;
A[0].qq=0;A[0].qw=0;
for(int i=0;i<Qa;i++)A[0].item[i]=qp[Qd+i*qM-1];
int qr[28][92],moved[28][92];
double QW=zp*QT;
auto dest=[&](int h,int j){
return j+((h>>j)&1)-(j&&((h>>(j-1))&1));
};
for(int z=0;z<zE;z++){
if(qz()>=stop)return;
int num=0;
for(int h=0;h<(1<<(Qa-1));h++){
if(h&(h<<1))continue;
State &v=B[num];zr zn[10],sum{};
double qZ=0;bool ok=true;
for(int j=0;j<Qa;j++){
int k=Qd+j*qM+z;
int u=v.item[j]=qp[Qd+dest(h,j)*qM+z];
if(low[u]>k||high[u]<k){ok=false;break;}
if(z+1==zE)qZ+=w(u,qp[k+1]);
zn[j]=zu[u]-zu[qp[k]];
qZ-=QW*((Qi.q2[k].zz+sum.zz)*zn[j].zO+(Qi.q2[n].zO-Qi.q2[k+1].zO)*zn[j].zz);
sum=sum+zn[j];
}
if(!ok)continue;
int pick=0;double qk=-1.e80;
for(int qJ=0;qJ<cnt;qJ++){
auto& t=A[qJ];
double qq=t.qq;
zf qs=0;
for(int j=0;j<Qa;j++){
qq+=w(t.item[j],v.item[j]);
if(!zo)qs+=zP(zn[j],t.cumul[j]);
}
qq-=QW*qs;
if(qq>qk)qk=qq,pick=qJ;
}
v.qq=qk+qZ;v.qw=h;
zr Zg{};
for(int j=0;j<Qa;j++){Zg=Zg+zn[j];v.cumul[j]=A[pick].cumul[j]+Zg;}
qr[z][num]=pick;moved[z][num]=h;num++;
}
if(!num)return;
cnt=num;copy_n(B,num,A);
}
qE index(cnt);iota(index.begin(),index.end(),0);
int ze=min(8,cnt);
partial_sort(index.begin(),index.begin()+ze,index.end(),[&](int i,int j){return A[i].qq>A[j].qq;});
for(int t=0;t<ze;t++){
qE qP=qp;int qc=index[t];
for(int z=zE-1;z>=0;z--){
int h=moved[z][qc];
for(int j=0;j<Qa;j++)qP[Qd+j*qM+z]=qp[Qd+dest(h,j)*qM+z];
qc=qr[z][qc];
}
qR(qP);
}
};
strips();
}
if(QT>1||(!narrow&&zk(8))){
struct Za{
zN r;
int Qo;
double qy;
};
struct Pick{
zQ m;Sol v;
int qc,who,u,vv;
double qq,tax;
};
vector<Za> qU,QG;
qU.reserve(10);QG.reserve(10);
qU.push_back({Qi,cut,QF});
double QZ=.81+.14*z9();
int Qm=4+zk(4);
static int Qe[qA][qA];
for(int z=0;z<min(Qz,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qn=qJ-.24/n;
for(int j=0;j<int(qU.size());j++){
auto& qG=qU[j];auto& p=qG.r;
int k=qG.Qo;
Qe[p.at(k-1)][p.at(k)]=qB;
double qZ=p.value.zb()-qG.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qe[u][v]==qB)return;
zf zn=mode==0?0:zP(p.q2[b]-p.q2[a],p.q2[d]-p.q2[b]);
if(mode&&p.value.qi+zn>qj)return;
double q=qZ+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-zn*zp;
double val=q+QZ*loss(u,v)-rent*(p.value.qi+zn-Qi.value.qi);
if(val+.3*zv<=qn)return;
val+=.3*zv*z9();
if(val<=qn)return;
int zK=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zK=r;break;}
if(zK<num&&val<=top[zK].qq)return;
zQ mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qi+zn,p.value.qe+zs[l][y]+zs[m][t]+zs[h][x]-zs[l][x]-zs[m][y]-zs[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qy+qu[l][y]+qu[m][t]+qu[h][x]-qu[l][x]-qu[m][y]-qu[h][t];
if(zK==num)num=min(num+1,Qm);
while(zK&&top[zK-1].qq<val){top[zK]=top[zK-1];zK--;}
top[zK]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qm)qn=top[num-1].qq;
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
if(k)for(int v:outE[p.qH[k-1]]){
add(p.zK[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zK[v],false);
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
for(int u:outE[p.qH[k-1]]){
int i=p.zK[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zK[u]+1;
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
QG.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QG.push_back({qU[p.who].r,p.qc,p.tax});
auto& row=QG.back().r;
row.apply(p.m,p.v);
double qq=p.v.zb()-p.tax-rent*(p.v.qi-Qi.value.qi);
if(qq>max(zU,qJ-.16/n)){zU=qq;branch=row.qH;Qc=p.tax;}
}
if(qa.zb()>zA+1e-12)break;
qU.swap(QG);
}
}else
for(int t=0;t<Qz&&qz()<stop;t++){
zQ qk{};
Sol qP;
double high=-1e9,zw=-(t?.62:.48)/n;
int qc=-1;
double zd=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zQ QX{};
double bias=.019/n;
auto qS=[&](zQ m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qB||ban[y][q]==qB)return;
double zB=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zB+=qs[z][x]-qs[y][u];
else zB+=qs[z][r.qH[b]]+qs[r.qH[c-1]][x]-qs[y][r.qH[b]]-qs[r.qH[c-1]][u];
zr X=r.q2[b]-r.q2[a],Y=r.q2[c]-r.q2[b],Z=r.q2[d]-r.q2[c];
zf dc=zP(X,Y+Z)+zP(Y,Z);
zf qi=r.value.qi+dc;
if(qi>r.Qn)return;
double qt=zB-zp*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qt<=zw)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qB)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qB||ban[r.qH[c-1]][x]==qB)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qt+min(floorGap,weak)*credit+zv*z9();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zd){
third=qv;qv=zd;zd=ql;QX=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zk(3)?4:9;
auto scan=[&](int i){
if(i==cut||Ql[i]==Zd)return;
Ql[i]=Zd;zd=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QC=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qS({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QC]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qH[a-k]]<b-k)break;
qS({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qH[a+k]]>a)continue;
qS({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qH[b-k-1]]<b-1)continue;
qS({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qS({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qS({a,a+2,b,b+2});
if(!close){qS({a,a+1,b,b+2});qS({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qS({a,a+1,b,b+i});
qS({a,a+2,b,b+i});
if(b-a>i){qS({a,a+i,b,b+1});qS({a,a+i,b,b+i});}
}
}
}
}
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qv+(close?0:zd-third)));
if(merit>high){
high=merit;qk=QX;qP=ins;qc=send;
zw=max(zw,high-bias-floorGap*credit-zv);
}
}
};
++Zd;
int rad=narrow?17:close?7:zk(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zK[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zK[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Qd,qk.Q6,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qB;
auto [a,b,c,d]=qk;
auto qy=[&](int k){return qu[r.at(k-1)][r.at(k)];};
z2-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(qk,qP);
z2+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.zb()>zA+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.zb()-z2>zU&&r.value.zb()-z2>qJ-.175/n){
zU=r.value.zb()-z2;Qc=z2;branch=r.qH;
}
if(r.value.zb()<zA-1./n)break;
cut=qc;
}
if(!qh&&tries%87==0)zD(ans,r.qH,zk(2),stop);
bool win=qa.zb()>zA+1e-12;
if(win){zZ=0;q6=max(6,q6-2);}
else if(++zZ%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zU>qJ?2:.28);
if(win||zZ>=340){
if(zZ>=340||touched.size()>30)reset();
zZ=0;qp=ans;Qi=zN(ans);QF=ze(ans);qJ=qa.zb()-QF;
}else if(zU+Qc>zA-.86/n&&zU>qJ+drift*log(z9())){
qp=move(branch);qJ=zU;QF=Qc;Qi=zN(qp);
}
if(zZ&&zZ%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zk(n-1),u=qp[j-1],v=qp[j];
double s=(.04/n+loss(u,v))/(1+30*n*qu[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QF=ze(qp);qJ=Qi.value.zb()-QF;
}
}
reset();
}
void search(){
if(QK()){Qq=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qz()+.75,zJ*.35));
if(!qh) QE(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zo))qf=min(qf,qz()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qz()>=qf)return;
QS();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zo){
for(int t=0;t<3&&!Qq&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qt);
qR(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qt==denom)break;
}
}
}
if(Qq)return;
zN Zc(ans);
Zc.z1(min(qf,qz()+.14),16);
if(zo&&qh) zL(min(qf,qz()+.65));
int z4=0;
for(int u=0;u<n;++u) z4+=Hi[u]-Lo[u];
bool zU=!qh&&z4<75*n;
qE Qk=q7;
if(!qh&&z6.qi<qj-qj/200){
for(int qM=0;qM<4&&qz()<qf*.13;++qM){
qE qd=bundles(qM<2?q7:ans,.02+qM*.019,qM%2);
if(eval(qd).qi>qj)continue;
zN zy(qd);
qR(qd);
zy.z1(min(qf,qz()+.023),5);
zD(ans,zy.qH,qM%2,min(qf,qz()+.012));
}
}
double Q0=qa.zb();
int zZ=0;
for(int qo=0;qz()<qf;++qo){
if(qa.zb()>Q0+1e-8){Q0=qa.zb();zZ=0;}
else ++zZ;
if(zZ>=5&&qz()>.94&&(n<=68||z4<=9*n))break;
bool qY=!zo&&z6.qi>=qj-qj/200;
if(zU&&!qY&&qz()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qm=min(qo%3==0?620:470,148000/n);
qE zy=Qs(ans,w,Qm,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zy).qi<=qj){
zN tune(zy);
tune.z1(min(qf,qz()+.03),5);
}
}
if(!qh&&qz()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qY?.25:.12)));
}
if(qY&&!qh&&qz()<qf){
int qD=qo%3==0?14:qo%3==1?21:10;
int qC=min(520,106000/n);
Qs(qo%3==0?q7:ans,qD,qC,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zo&&qh&&qo) zL(min(qf,qz()+.15));
qE old=ans;
qE qd=ans;
if(qo%4==2&&(qY||qh||qo>4)){
qE qv=(!qY&&!qh)?
bundles(q7,.1,zk(2)):qX(q7,zk(2),.6+z9()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qR(qv);
qd=move(qv);
} else if(qY) qd=q7;
}
if(qo&&qh&&qo%3==1){
qE qv=matching(max(1,Q+qa.qe.qt),zo?0.:5.,.02*z9(),min(qf,qz()+.12));
if(eval(qv).qi<=qj){
qR(qv);
qd=move(qv);
}
}
zN work(move(qd));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zU&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Zb(work,min(qf-reserve,qz()+slice),qo);
if(!qh&&qz()<qf){
double qb=min(qf,qz()+.050);
zD(ans,work.qH,qo&1,qb);
zD(ans,Qk,!(qo&1),qb);
zD(ans,old,qo&1,qb);
Qk=work.qH;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zN polish(ans);
polish.z1(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qq&&!settled()&&qa.qi<=qj)Zf(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
