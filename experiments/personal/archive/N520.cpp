#include <bits/stdc++.h>
using namespace std;
namespace routing{
using ze = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qz = 501;
constexpr ze INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zL = 4.30;
double qA(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zh(int count){ return (uint64_t(rng())*count)>>32; }
double z2(){ return (rng()+0.5)/4294967296.; }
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
ze qV(bool QM=false){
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
} zt;
struct Link{
int qr=0,zz=0;
Link operator+(Link b) const{ return{qr+b.qr,zz+b.zz}; }
Link operator-(Link b) const{ return{qr-b.qr,zz-b.zz}; }
};
struct zq{
ze zD=0,zS=0;
zq operator+(zq b) const{ return{zD+b.zD,zS+b.zS}; }
zq operator-(zq b) const{ return{zD-b.zD,zS-b.zS}; }
};
ze zG(zq a,zq b){ return b.zD*a.zS-a.zD*b.zS; }
int n,Q,Lo[qz],Hi[qz];
ze qj,q1;
double zo;
zq zu[qz];
Link zr[qz][qz];
qE pre[qz],z1[qz],topo;
bitset<qz> q6[qz],succs[qz];
bool qh=true,zs=true;
struct Sol{
ze qi=INF;
Link qe;
double q8() const{
return log(max(1e-100,double(Q+qe.qr))) - qi*zo - qe.zz*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return q8()>qv.q8()+1e-13;
}
};
Sol qa,z5;
qE ans,q9;
bool readProblem(){
n=zt.qV();
if(n<1||n>=qz)return false;
ze Q4=zt.qV();
qj=zt.qV();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=zt.qV(true);
zu[i]={zt.qV(),zt.qV()};
q1+=Q4*zu[i].zS+zt.qV()*zu[i].zD;
if(zG(zu[i],zu[0])) zs=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].qr=zt.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].zz=zt.qV(true);
int m=zt.qV();
qh=(m==0);
while (m--){
int u=zt.qV()-1,v=zt.qV()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qS(n);
for(int u=0;u<n;++u){
Lo[u]=zt.qV()-1;
Hi[u]=zt.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qS[u]=pre[u].size();
if(!qS[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q6[u].count()));
for(int v:z1[u]){
q6[v]|=q6[u];
q6[v].set(u);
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
Sol eval(const qE& qc){
if(int(qc.size())!=n)return{};
Sol value{q1,{}};
ze context=0;
bitset<qz> z8;
int zc=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||z8[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!z8[v])return{};
z8.set(u);
value.qi+=context*zu[u].zS;
context+=zu[u].zD;
value.qe=value.qe+zr[zc][u];
zc=u;
}
return value;
}
void qO(const qE& qc){
Sol v=eval(qc);
if(v.qi<z5.qi){
z5=v;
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
vector<int> qJ(n),qx(n),qR(all+1);
vector<ze> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qx[i]|=1<<u;
}
for(int qs=1;qs<=all;++qs)
qR[qs]=qR[qs&(qs-1)]+zu[__builtin_ctz(qs)].zD;
tail[all]=0;
for(int qs=all-1;qs>=0;--qs){
for(int s=qx[__builtin_popcount(qs)]&~qs;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qs))
tail[qs]=min(tail[qs],tail[qs|(1<<u)]+qR[qs]*zu[u].zS);
}
}
qE zC;
int qs=0;
for(int k=0;k<n;++k){
for(int s=qx[k]&~qs;s;s&=s-1){
int u=__builtin_ctz(s),qd=qs|(1<<u);
if(!(qJ[u]&~qs)&&tail[qs]==tail[qd]+qR[qs]*zu[u].zS){
zC.push_back(u);
qs=qd;
break;
}
}
}
qO(zC);
if(n>11)return false;
zC.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qM)->void{
if((++calls&4095)==0&&qA()>zL*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qO(zC);
return;
}
for(int s=qx[zC.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
ze qi=cur.qi+qR[z4]*zu[u].zS;
if(qJ[u]&~z4||qi+tail[qd]>qj)continue;
zC.push_back(u);
visit(visit,qd,{qi,cur.qe+zr[qM][u]},u);
zC.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{q1,{}},n);
return done;
}
qE qX(const qE& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QC(n),qS(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QC[Qc[u]];
qS[u]=(qg?z1[u]:pre[u]).size();
}
for(int i=0,zx=0;i<n;++i){
zx+=QC[i];
QC[i]=i+1-zx;
}
qE result;
int zc=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QC[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qS[u]||rel[u]>i||Qc[u]>bound)continue;
Link zR=qg?zr[u][zc]:zr[zc][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qr/qn-rho*zR.zz)+.04*z2());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qS[pick]=-1;
for(int v:(qg?pre[pick]:z1[pick])) --qS[v];
for(int j=i+1;j<Qc[pick];++j) --QC[j];
result.push_back(pick);
zc=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qu(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qB)->bool{
for(int v:(qg?pre[u]:z1[u])) if(Qb[v]!=qB){
Qb[v]=qB;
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
qE contract(qE qu,bool qg,bool& unique){
vector<zq> size(zu,zu+n);
vector<qE> za(n);
for(int i=0;i<n;++i) za[i]={i};
qE qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!za[v].empty()){
ze zb=u<0?0:zG(size[u],size[v]);
if(u<0||(qg?zb>0:zb<0)){
u=v;
tie=false;
} else if(!zb) tie=true;
}
if(tie) unique=false;
auto& dest=qu[u]<0?qW:za[qu[u]];
dest.insert(dest.end(),za[u].begin(),za[u].end());
za[u].clear();
if(qu[u]>=0) size[qu[u]]=size[qu[u]]+size[u];
for(int& p:qu) if(p==u) p=qu[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qp(const qE& a,const qE& b,double zn,int Qt){
if(a.empty()||b.empty()||qA()>=zn)return;
const qE* zj[2]={&a,&b};
int QR[qz],where[qz],qJ[qz]={};
int count[2]={int(a.size()),int(b.size())};
ze zD[2][qz]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zj[s])[j];
QR[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zu[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zx=(count[0]+1)*stride;
struct Step{ ze qI; int u,to; };
struct Cell{
ze low=INF;
Step move[2];
int qS=0;
};
vector<Cell> grid(zx);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zO=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zj[s])[index],to=at+(s?1:stride);
if(zO<Lo[u]||zO>Hi[u]||qJ[u]>zO-index||grid[to].low==INF)continue;
ze qq=zu[u].zS*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qq);
state.move[state.qS++]={qq,u,to};
}
for(int k=0;k<state.qS;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
ze Qu=qj-q1-grid[0].low;
qE qc;
for(int at=0;at!=zx-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qc.push_back(move.u);
at=move.to;
}
qO(qc);
if(Qu<0)return;
vector<array<double,2>> value(zx);
double zK=1,low=1,high=0;
for(int it=0;it<Qt&&qA()<zn;++it){
double qn=max(1,Q+qa.qe.qr);
auto zR=[&](int u,int v){ return zr[u][v].qr/qn-zr[u][v].zz*rho; };
for(int at=zx-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qS;++k){
const Step& x=cell.move[k];
const auto& zf=grid[x.to];
double future=zf.qS ? -1e100:0.;
for(int h=0;h<zf.qS;++h)
future=max(future,zR(x.u,zf.move[h].u)+value[x.to][h]);
value[at][k]=future-zK*x.qI*zo;
}
}
int zc=n;
ze qL=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zx-1;){
auto& cell=grid[at];
int k=0;
if(cell.qS==2){
k=value[at][1]+zR(zc,cell.move[1].u)>value[at][0]+zR(zc,cell.move[0].u);
if(cell.move[k].qI>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qI;
zc=x.u;
qc.push_back(zc);
at=x.to;
}
qO(qc);
if(constrained) low=zK;
else if(zK>1) high=zK;
else if(Q+qa.qe.qr==qn)break;
else continue;
zK=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zp,const qE& qd){
int a[3][qz],l[3]={},id[qz],at[qz],need[qz][3]={};
ze sum[3][qz]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zp[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zu[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zS=1;
for(int pass=0;pass<9&&qA()<zL*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qA()>zL*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
ze t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zr[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qr/qn-e.zz*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zu[u].zD)*zu[u].zS*zo*zS;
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
if(r.qi>qj){zS*=10;continue;}
if(zS>1)return false;
if(qn==Q+r.qe.qr)return true;
qn=max(1,Q+r.qe.qr);
}
return false;
}
double qK[2][qz],QW=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double zc){
double QY[2][qz]={};
for(int h=0;h<Qt&&qA()<zc;h++){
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
memcpy(qK,QY,sizeof QY);
}
void braid(qE zp,const qE& qd,int qC,double zS,double qb,bool rev,double Q2){
int m=zp.size();
if(m<2||m>96||qA()>=qb)return;
int nx[qz],id[qz],Qc[qz],Qn[qz],Qs[qz]={};
qE zj[96];
zq suf[qz];
for(int i=0;i<m;i++){
auto& l=zj[i];
for(int u=zp[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int zc=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=zc;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zq a=zu[u];if(rev)swap(a.zS,a.zD);
suf[u]=suf[zc]+a;Qs[u]=Qs[zc]+1;zc=u;
}
}
static ze D[qz][qz],qI[qz][qz];
static double link[qz][qz];
double qn=max(1,Q+max(qa.qe.qr,60000*(n-1)));
ze zi=q1;
for(int i=0;i<m;i++)for(int u:zj[i]){
zi+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].zS;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zj[i].size())-1;a>=0;a--)for(int b=int(zj[j].size())-1;b>=0;b--){
int u=zj[i][a],v=zj[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q6[x])[y]||Qn[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].zS;
};
ze x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zi+=D[zj[i][0]][zj[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zr[v][u]:zr[u][v];
link[u][v]=e.qr/qn-e.zz*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?q6[j][i]:q6[i][j])||Qn[i]+1>Qc[j]||Qn[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qz][qz],Z[qz][qz],P[qz][qz];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zo*n*zS;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q6[p])[q]||Qn[p]+1>Qc[q]||Qn[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zj[i].size())-1;a>=0;a--)for(int b=int(zj[j].size())-1;b>=0;b--){
int u=zj[i][a],v=zj[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qM,zc;ze qq;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qM,u;};
vector<Record> hist;hist.reserve(2*qC*n);
State first{};first.alt=nil;first.top={0,-1,n,zi};
for(int i=0;i<m;i++)first.Qy[i]=zj[i][0];
vector<State> qT(1,first),zT;
int size=1;while(size<2*m*qC)size*=2;
vector<int> qB(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qC);
uint64_t QN[qz],zA=67438199;
for(int i=0;i<n;i++){zA^=zA<<13;zA^=zA>>7;zA^=zA<<17;QN[i]=zA;}
double Ze=zS*zo;
double bias[qz];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qA()>qb)return;
buf.clear();
for(int s=0;s<int(qT.size());s++){
const auto& p=qT[s];auto a=p.Qy;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qg!=-1||Qc[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
ze c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qq+c<=qj?p.top.val+link[p.top.zc][u]:-1e90;
double y=p.alt.qq+c<=qj?p.alt.val+link[p.alt.zc][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qM,u,q.qq+c};
uint64_t key=p.key^QN[u];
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
t=qT[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qM,e->zc});e->qM=hist.size()-1;
}
}
qT.swap(zT);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qM;k>=0;k=hist[k].qM)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qO(qc);
}
}
bool QF(){
qE qm=topo;
stable_sort(qm.begin(),qm.end(),[](int x,int y){return Hi[x]<Hi[y];});
qO(qX(qm,false,0));
qO(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qE qu=cover();
qE qd(n,-1),zp;
for(int u=0;u<n;++u){
if(qu[u]<0) zp.push_back(u);
else qd[qu[u]]=u;
}
if(zp.size()==1)return qa.qi<=qj;
if(zp.size()==3&&weave(zp,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zp.size()>=4&&int(zp.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zp.size();
int qC=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qA()<1.6;z++){
braid(zp,qd,z?qC:qC/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zp.size()==2){
qE zj[2];
for(int s=0;s<2;++s)
for(int u=zp[s];u>=0;u=qd[u]) zj[s].push_back(u);
Qp(zj[0],zj[1],min(zL*.65,qA()+.25),22);
}
if(zs)return false;
qE z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qA()<zL*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qu;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z1[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qO(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qO(qX(qc,back,0));
qO(qX(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(qm.begin(),qm.end(),[](int x,int y){return zG(zu[x],zu[y])>0;});
qO(qX(qm,false,0));
qO(qX(qm,true,0));
return false;
}
bool Qm=false;
qE matching(double qn,double zS,double noise,double qb,const vector<qE>& pieces={}){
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
auto qq=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qq(u,v)=1e10;continue;}
if(q4){
Link e=zr[pieces[u].back()][pieces[v].front()];
qq(u,v)=rho*e.zz-e.qr/qn;
continue;
}
double w=rho*zr[u][v].zz-zr[u][v].qr/qn;
if(u<n&&v<n){
if(q6[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zS*max(0LL,-zG(zu[u],zu[v]))*zo;
}
qq(u,v)=w+noise*z2()/n;
}
vector<int> q5(m,-1),qd(m,-1),qM(m);
vector<double> zl(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QE,double zy=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QE,zI=-1;
double QH=0;
while (u!=-1){
double zi=u==QE?0:QH-qq(u,qd[u])+zl[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zi+qq(u,j)-zl[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qM[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&q5[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zy+1e-12)return false;
QH=qF[v];
done[v]=1;
zI=v;
u=q5[v];
}
for(int j=0;j<m;++j) if(done[j]) zl[j]+=qF[j]-QH;
while (zI>=0){
u=qM[zI];
q5[zI]=u;
swap(qd[u],zI);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qA()>=qb)return{};
if(!augment(row))return{};
}
if(zs&&zS==0&&noise==0&&qn==Q+qa.qe.qr){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zr[qc[i-1]][qc[i]];
internal+=rho*e.zz-e.qr/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qA()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qq(i,qd[i]);
double Q1=log(qn)-1.+Q/qn-sum-z5.qi*zo;
if(Q1<=qa.q8()+1e-12)return;
vector<int> cycle;
bitset<qz> z8;
for(int i=0;i<m;++i) if(!z8[i]){
int size=0;
vector<int> Qx;
for(int u=i;!z8[u];u=qd[u]){
z8.set(u);
++size;
if(!locked[qd[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qO(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=q5;
auto oldPotential=zl;
int QM=0;
for(int u:cycle){
if(qA()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=q5[v]=-1;
forbidden[u*m+v]=1;
double zy=qq(u,v)-zl[v]+Q1-qa.q8();
if(augment(u,zy)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
q5=oldOwner;
zl=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q4&&leafBound<=qa.q8()+1e-11)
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
auto qP=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q3.push({qq(u,y)+qq(v,x)-qq(u,x)-qq(v,y),u,v,x,y});
};
if(zm>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zm>1){
if(qA()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zm;
for(int i=0;i<m;++i){ qP(u,i);qP(v,i); }
}
return expand(qd);
}
void zM(double qb){
if(n<12)return;
vector<double> z7(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qA()<qb;++iter){
double qn=max(1,Q+qa.qe.qr);
int size=min(n-1,25+zh(min(n,120)));
int center=zh(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zr[u][v].qr/qn-rho*zr[u][v].zz);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z2();
switch (iter%4){
case 0: z+=3.*zR(u,v);break;
case 1: z-=2.*max({zR(u,pivot),zR(pivot,u),zR(v,pivot),zR(pivot,v)});break;
case 2: z+=zR(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qz> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qO(matching(qn,0.,0.,min(qb,qA()+.014),QO));
}
}
struct Node{
ze zD,zY;
int begin,end;
};
struct Edge{
int u,to;
ze qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.q8()+1e-11;
}
void zk(vector<Node>& q0,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QL=[&](const qE& zC,ze=INF){
if(qN) qO(qE(zC.rbegin(),zC.rend()));
else qO(zC);
};
int end=q0.size()-1;
q0[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qG=q0[i];
int qO=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qe[j];
if(q0[x.to].zY==INF)continue;
x.qI+=q0[x.to].zY;
qG.zY=min(qG.zY,x.qI);
qe[qO++]=x;
}
qG.end=qO;
for(int j=qG.begin;j<qG.end;++j) qe[j].qI-=qG.zY;
}
if(q0[0].zY>=INF)return;
const ze Qj=qj-q1-q0[0].zY;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qI) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qj);
if(Qj<0)return;
vector<ze> QD(q0.size(),INF);
QD[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qG=q0[i];
int begin=qG.begin;
qG.begin=z4;
if(QD[i]<=Qj) for(int j=begin;j<qG.end;++j){
Edge x=qe[j];
ze qq=QD[i]+x.qI;
if(qq>Qj)continue;
QD[x.to]=min(QD[x.to],qq);
qe[z4++]=x;
}
qG.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
ze lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qr);
auto zH=[&](int u,int v){
if(qN) swap(u,v);
return zr[u][v].qr/qn-rho*zr[u][v].zz;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qA()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qA()>=qb)return;
const auto& qG=q0[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zH(x.u,qe[p].u));
x.value=qk-lambda*zo*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
ze zQ=0;
double qr=0;
for(int i=0;i!=end;){
const Node& qG=q0[i];
int Ql=qG.begin;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zH(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zQ+=x.qI;
qr+=zH(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
ze left=Qj;
qc.clear();
int zc=n;
for(int i=0;i!=end;){
const Node& qG=q0[i];
int Ql=-1;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zH(zc,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qI;
zc=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+qr
+zo*(double(Qj)-qj-lambda*zQ+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qj&&(lambda==1||zQ==Qj) &&
qn!=max(1,Q+qa.qe.qr)&&pass<4){
qn=max(1,Q+qa.qe.qr);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Qj){
lo=lambda; lowGain=qr; lowCost=zQ;
} else{
hi=lambda; highGain=qr; highCost=zQ;
if(lambda==1||zQ==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qA()>=qb||Qj==0||qn<=1)return;
const double q2=log(qn)-1.+Q/qn-(qj-Qj)*zo;
double zI=qa.q8()-q2;
struct Label{ double zH; ze money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qM,ze cash,double qw)->void{
if((++calls&2047)==0&&(qA()>=qb||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qw>zI+1e-12){
QL(qc);
zI=qa.q8()-q2;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q0[qG].begin;p<q0[qG].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zH(qM,x.u)+x.value;
if(qw+value+(lambda-1)*cash*zo<=zI+1e-12)continue;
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
ze rest=cash-x.qI;
double zJ=qw+zH(qM,x.u)-x.qI*zo;
bool dominated=false;
int *link=&first[p],z8=0;
while (*link>=0&&z8++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zH>=zJ){dominated=true;break;}
if(z.money<=rest&&z.zH<=zJ) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zJ,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zJ);
qc.pop_back();
}
};
explore(explore,0,n,Qj,0.);
}
void QA(double qb){
using Set=bitset<qz>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qC=0;
for(int u=0;u<n;++u) qC+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qC);
}
if(peak>32&&n>20){
qE qu=cover();
if(count(qu.begin(),qu.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qz];
uint64_t zA=913187;
for(int u=0;u<n;++u){
zA^=zA<<13;zA^=zA>>7;zA^=zA<<17;
hashes[u]=zA;
}
vector<Prefix> qT(1),zT;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qB(65536,-1);
int zi=0;
for(int k=0;k<n;++k){
qE qL;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QS=q0.size();
for(const auto& p:qT){
if((zi&255)==0&&(qA()>qb||qe.size()>680000||q0.size()>240000))return;
q0[zi].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z4[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q6[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qB[h]==k&&zT[table[h]].z4!=add) h=(h+1)&65535;
if(qB[h]!=k){
if(zT.size()>=25000)return;
qB[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
q0.push_back({q0[zi].zD+zu[u].zD,INF,0,0});
}
qe.push_back({u,QS+table[h],q0[zi].zD*zu[u].zS,0});
}
q0[zi].end=int(qe.size());
++zi;
}
if(zT.empty())return;
qT.swap(zT);
}
if(qA()<qb&&qT.size()==1) zk(q0,qe,qb,false,true);
}
struct zP{
int Q0,Q5,QJ,end;
};
struct zE{
qE qH;
int zO[qz];
zq qU[qz];
Sol value;
double qy=0;
ze Qj;
explicit zE(qE zC):qH(move(zC)),value(eval(qH)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zO[u]=k;
qU[k+1]=qU[k]+zu[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q7(zP m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zO[v]>=b&&zO[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zO[v]>=b&&zO[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qH[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qH[k]])return false;
}
return true;
}
double test(zP m,double qo,Sol& qZ,bool QG=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qo;
ze Qf=0;
if(!zs){
zq left=qU[b]-qU[a],middle=qU[c]-qU[b],right=qU[d]-qU[c];
Qf=zG(left,middle+right)+zG(middle,right);
}
ze qi=value.qi+Qf;
if(qi>Qj)return qo;
int Qy=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zb=zr[Qy][u]+zr[y][tail]-zr[Qy][x]-zr[v][tail];
if(b==c) zb=zb+zr[v][x]-zr[y][u];
else{
int f=qH[b],l=qH[c-1];
zb=zb+zr[v][f]+zr[l][x]-zr[y][f]-zr[l][u];
}
double charge=Qf*zo+rho*zb.zz;
if(qi>qj||value.qi>qj)
charge+=qy*zo*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zi=Q+value.qe.qr;
double gainChange=0;
if(zb.qr){
if(zi>0&&zi+zb.qr>0){
double r=double(zb.qr)/zi;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zb.qr>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QG&&!Q7(m)))return qo;
qZ={qi,value.qe+zb};
return deltaScore;
}
void apply(zP m,Sol qZ){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qZ;
if(value.beats(qa)||value.qi<z5.qi) qO(qH);
}
void zZ(double qb,int sweeps){
Qj=max(qj,value.qi);
qy=value.qi>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qA()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zh(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qA()>=qb)return;
double qo=1e-13;
Sol qZ;
zP qk{};
auto consider=[&](zP m){
Sol zJ;
double d=test(m,qo,zJ);
if(d>qo){
qo=d;
qk=m;
qZ=zJ;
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
apply(qk,qZ);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qz],inE[qz];
void QQ(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qA()<1.14;
if(pr&&!zs&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QW=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qn=max(qn*.8,double(Q+qa.qe.qr));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zG(zu[i],zu[j])>0;});
int loc[qz];
zq cum[qz];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zu[s[i]];}
static float qm[qz][qz];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zr[i][j].zz-zr[i][j].qr/qn;
if(!zs){
zq p=zu[i]+zu[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zG(zu[s[k]],p)>0) l=k+1;
else h=k;
}
ze d=zG(zu[s[a]],cum[l]-cum[a+1])+zG(cum[b]-cum[l],zu[s[b]]);
if(loc[i]>loc[j])d+=zG(zu[j],zu[i]);
z+=d*zo*.95*QW;
}
qm[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return q6[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q6[j]).any()?0.:-double(qm[i][j]);},zs?.34:.64,15,qA()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qm[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q6[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q6[j]).any())continue;
ranks.emplace_back(qm[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zP propose(const zE& qc){
int i=zh(n),j=0;
unsigned kind=zh(16);
if(kind<8){
int u=qc.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zh(wanted.size()),zh(wanted.size()));
j=qc.zO[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zh(kind>=6?min(33,n):7);
if(zh(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zh(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zh(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zh(min(z3/2,8));
int right=zh(2)?left:1+zh(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zh(min(z3-1,12));
int k=zh(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zE& r,double temp){
int i=zh(n);
int len=1;
if(zh(3)) len+=zh(min(n-i,zh(3)?4:14));
int e=i+len;
const qE& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zO[p]<i) lo=max(lo,r.zO[p]+1);
for(int s:z1[u]) if(r.zO[s]>=e) hi=min(hi,r.zO[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qr);
auto zR=[&](int a,int b){
return zr[a][b].qr*slope-zr[a][b].zz*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zq load=r.qU[e]-r.qU[i];
double zd[qz];
ze spare=r.Qj-r.value.qi;
zd[i]=insert(r.at(i-1),r.at(e));
double qk=zd[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
ze qq=zG(r.qU[i]-r.qU[j],load);
zd[j]=qq<=spare?insert(r.at(j-1),u)-qq*zo:-1e80;
qk=max(qk,zd[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
ze qq=zG(load,r.qU[j+len]-r.qU[e]);
zd[j]=qq<=spare?insert(u,r.at(j+len))-qq*zo:-1e80;
qk=max(qk,zd[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zd[j]+9*temp>qk) sum+=exp((zd[j]-qk)/temp);
zd[j]=sum;
}
int j=lower_bound(zd+lo,zd+hi+1,z2()*sum)-zd;
if(j==i||j>hi)return;
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zF(qE a,qE b,bool qg,double qb){
if(a==b||qA()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qz],ib[qz];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qT(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qz]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qA()>=qb)return;
int q2=q0.size();
qd.clear();
for(auto Q6:qT){
int x=Q6.x,y=Q6.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zO=qg?n-1-k:k;
if(zO<Lo[u]||zO>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zq q7=zu[u];
if(qg) swap(q7.zD,q7.zS);
if(index[i]<q2){
index[i]=int(q0.size());
q0.push_back({q0[at].zD+q7.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zD*q7.zS,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qd.empty())return;
qT.swap(qd);
}
zk(q0,qe,qb,qg);
}
void bridge(zE& r,double temp){
int k=zh(n),u=r.qH[k];
bool qg=zh(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zh(adj.size()),zh(adj.size()))],j=r.zO[v];
if(qg) swap(k,j);
if(j==k+1)return;
zP qk{};
Sol pick;
double zL=temp*log(z2());
auto qP=[&](zP m){
Sol val;
double d=r.test(m,zL,val);
if(d>zL){zL=d;qk=m;pick=val;}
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
void Zb(zE& qW,double qb,int qp){
double begin=qA();
if(qb<=begin)return;
bool qY=!zs&&z5.qi>=qj-qj/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zs&&qh) heat*=.48;
if(!zs&&qh&&!qp) heat=.094/n;
if(!qY&&!zs&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qW.qH;
qW.Qj=qY&&qp%3!=0?qj+qj/500:qj;
for(;;){
double t=(qA()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zs?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qE qa=ans;
zF(qa,qW.qH,qp&1,min(qb,qA()+.006));
zF(checkpoint,qW.qH,!(qp&1),min(qb,qA()+.006));
checkpoint=qW.qH;
nextJoin+=.16;
}
qW.qy=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zE(ans);
if(t>.83) qW.Qj=qj;
if(!qY&&!zs){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qW,temp*.92);
}
for(int q7=0,zx=qY||zs?1024:448;q7<zx;++q7){
zP move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zy=temp*log(z2());
if(qW.test(move,zy,qZ)>zy) qW.apply(move,qZ);
}
}
}
qE Qo(qE ref,int qD,int qC,bool qN,double zS,
double bias,double qb,bool zV=false){
using zN=uint64_t;
if(qA()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qz],rel[qz],Qc[qz];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qN?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qD,qN?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qr);
auto worth=[&](int u,int v){
const Link& e=qN?zr[v][u]:zr[u][v];
return n*(e.qr/qn-rho*e.zz);
};
double row[qz]={},col[qz]={};
for(int q7=0;q7<4&&bias>0;++q7){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q7&1)?b:a,v=(q7&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qN?q6[v][u]:q6[u][v]))continue;
double z=worth(u,v)-((q7&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q7&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,zg;};
struct End{double qw;int u,zg;};
struct Group{zN qs;End qk,qv;};
vector<Zf> history;
history.reserve(2*qC*n);
vector<Group> ql,qd;
const End empty{-1e80,n,-1};
ql.push_back({(zN(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qC*(4*qD+8)) size*=2;
vector<int> QZ(size,-1),qB(size,-1);
vector<zN> keys(size);
qd.reserve(qC*(qD+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zf;};
vector<Proposal> list;
vector<int> zW;
int Qd=0;
if(zV){
q0.reserve(n*qC+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qC*4));
list.reserve(qC*(qD+2));
zW.resize(qC*(qD+2)+1);
}
const double Ze=(qN?-1.:1.)*n*zS*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qA()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zN need[64]={},zn[64]={},released=0;
zN full=(zN(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zN(1)<<p;
zn[max(0,Qc[u]-k)]|=zN(1)<<p;
for(int a:(qN?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zN(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zn[d]|=zn[d-1];
qd.clear();
list.clear();
for(const Group& g:ql){
zN z0=full&~g.qs;
zN qx=z0&released;
if(!(g.qs&1)) qx&=1;
for(int d=0;d<qD&&qx;++d){
zN Qk=z0&zn[d];
if(__builtin_popcountll(Qk)>=d+1){qx&=Qk;break;}
}
if(!qx)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qv.u*(n+1)];
zq crossed;
while (qx){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zN bit=zN(1)<<p;
z0^=bit;
if(qx&bit){
qx^=bit;
if(!(need[p]&~g.qs)){
double s=g.qk.qw+a[u],t=g.qv.qw+b[u];
double value=max(s,t)-Ze*zG(crossed,zu[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zg:g.qv.zg};
zN zf=(g.qs|bit)>>1;
int h=int((zf*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qB[h]==k&&qd[QZ[h]].qs!=zf) h=(h+1)&(size-1);
if(qB[h]!=k){
qB[h]=k;
keys[h]=zf;
QZ[h]=int(qd.size());
qd.push_back({zf,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qw>e.qk.qw){e.qv=e.qk;e.qk=end;}
else if(end.qw>e.qv.qw) e.qv=end;
}
if(zV) list.push_back({Qd+int(&g-ql.data()),u,QZ[h]});
}
}
crossed=crossed+zu[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qC){
nth_element(qd.begin(),qd.begin()+qC,qd.end(),
[](const Group& a,const Group& b){return a.qk.qw>b.qk.qw;});
if(zV){
zN Qe=(zN(1)<<qD)-1;
for(int i=qC;i<int(qd.size());++i) if(qd[i].qs==Qe){
swap(qd[i],qd[qC-1]);
break;
}
}
qd.resize(qC);
}
if(zV){
int q2=q0.size();
q0.resize(q2+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zN key=qd[i].qs;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qB[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qB[h]!=k)return{};
zW[QZ[h]]=q2+i;
}
int it=0;
for(int j=Qd;j<q2;++j){
Node& qG=q0[j];
qG.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zf];
if(to<0)continue;
int u=x.u;
zq q7=zu[u];
if(qN) swap(q7.zD,q7.zS);
q0[to].zD=qG.zD+q7.zD;
qe.push_back({u,to,qG.zD*q7.zS,0});
}
qG.end=qe.size();
}
Qd=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zg});
e.zg=int(history.size())-1;
};
save(g.qk);
if(g.qv.qw>-1e75) save(g.qv);
}
ql.swap(qd);
}
qE qc;
for(int i=ql[0].qk.zg;i>=0;i=history[i].zg) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qO(qc);
if(zV&&qA()<qb) zk(q0,qe,qb,qN);
return qc;
}
void bandSearch(qE zi,int w,double qb){
if(qA()>=qb||zi.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qz],qJ[qz];
for(int k=0;k<n;++k) where[zi[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qA()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zi[j];
int qs=0;
for(int p:pre[u]) if(where[p]>=left) qs|=1<<(where[p]-left);
qJ[j-left]=qs;
}
int nextLayer=q0.size();
qd.clear();
unsigned qx=0;
for(int i=max(0,left);i<=right;++i){
int u=zi[i];
if(Lo[u]<=k&&k<=Hi[u]) qx|=1u<<(i-left);
}
for(int qs:masks){
int id=startLayer++;
q0[id].begin=qe.size();
ze zD=q0[id].zD;
unsigned q3=(qs&1)?qx&~qs:qx&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qJ[j]&~qs)continue;
int u=zi[left+j],zf=(qs|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zf)>>w)>(w==7?2:1))continue;
if(lookup[zf]<nextLayer){
lookup[zf]=q0.size();
q0.push_back({zD+zu[u].zD,INF,0,0});
qd.push_back(zf);
}
qe.push_back({u,lookup[zf],zD*zu[u].zS,0});
}
q0[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zk(q0,qe,qb);
}
void remix(const qE& qc,double qb,int Qt){
qE zj[2];
int run=1+zh(6),QR=0;
for(int u:qc){
if(!zh(run)) QR^=1;
zj[QR].push_back(u);
}
Qp(zj[0],zj[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qA()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z1;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zh(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qO(qc);
if(qa.qi>qj) qO(qX(qc,back,0));
}
for(int it=0;qa.qi>qj&&qA()<qb;++it){
if(!q9.empty()){
zE work(q9);
work.zZ(min(qb,qA()+.08),12);
if(qa.qi>qj) bandSearch(q9,4,qb);
if(qa.qi>qj&&qA()<qb)
Qo(q9,14+it%3*5,160,it%2,1e11,0.,min(qb,qA()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qA()<qb;++t) remix(q9,qb,0);
}
if(qa.qi<=qj)return;
qE qu(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z1[u]:pre[u];
if(!q3.empty()) qu[u]=q3[zh(q3.size())];
}
qE qc=contract(qu,back,unique);
qO(qc);
for(int dir=0;dir<2;++dir){
qE qZ=qX(qc,dir,0);
qO(qZ);
if(qa.qi<=qj)return;
if(!qZ.empty()&&qA()<qb){
zE repair(qZ);
repair.zZ(min(qb,qA()+.04),8);
}
}
}
}
qE bundles(const qE& Qe,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qc;
double center;
bitset<qz> in,qM,qd;
};
vector<Block> za(n);
int q5[qz],Qq[qz];
for(int k=0;k<n;++k){
int u=Qe[k];
q5[u]=u;
Qq[u]=k;
auto& b=za[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qM=q6[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zr[u][v].qr/max(1.,Q+88000.*(n-1))-zr[u][v].zz*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qw=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zb=qw-.5*(row+col);
double zK=zb+.27*qw+jitter*(z2()-.5);
zK-=.12*abs(Qq[u]-Qq[v])/n;
if(zK>.034) bids.emplace_back(-zK,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=q5[u],b=q5[v];
if(a==b)continue;
auto& x=za[a];auto& y=za[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qM&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qM|y.qM)&~all;
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qc) q5[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qM=pre;x.qd=z1;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=za[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=za[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qX(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qA()>=stop)return;
double begin=qA();
int tries=0;
static int ban[qz][qz];
static int qB=0;
double denom=1./max(1,Q+qa.qe.qr);
double out[qz]={},in[qz]={};
auto w=[&](int u,int v){
Link z=zr[u][v];return z.qr*denom-z.zz*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qK[0][i];
in[i]=.095*in[i]+1.81*qK[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qn=heat/n;
int z8[qz]={},Zd=0;
qE ql=ans;
double qM=qa.q8();
static float qq[qz][qz];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qq[i][j]=w(i,j);
static float qt[qz][qz];
vector<pair<int,int>> touched;
auto zx=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qt[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qt[u][v]=0;qq[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=ql[k-1],v=ql[k];
if(!qt[u][v])touched.push_back({u,v});
qt[u][v]+=.064/n;qq[u][v]=w(u,v)-qt[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,qR=6;
zE QK(ans);
double QI=0;
while(qA()<stop){
double rent=0;
if(QW>1){
qM=QK.value.q8()-QI;
rent=(QW-1)*zo*clamp(6.2*(stop-qA())/(stop-begin)-.54,0.,1.);
}
zE r=QK;
double zv=QI,Qa=0;
qE branch;
double zU=-1e90;
double zB=qa.q8();
++tries;++qB;
int op=0;
double ticket=z2()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zh(qR);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zh(2);
double zw=qn*(.3+z2())*(1.25-.82*(qA()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zh(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zO[list[zh(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zh(n+1-l);
if(zh(2))cut+=l;
}
for(int z=op==1?2+zh(14):0;z>0;--z){
int k=1+zh(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qy=3;
if(n>=48&&tries%131==25&&qA()+.019<stop){
auto optimizePairs=[&](){
int q5[qz]={};
qE alt=ql,marks;
auto open=[&](int k,int len){
if(k<0||k+len>n)return false;
for(int i=k;i<k+len;i++)if(q5[i])return false;
return true;
};
auto may=[&](int i,int j){
if(i<0||j>=n)return 0.;
return max({double(qq[ql[i]][ql[j]]),double(qq[alt[i]][ql[j]]),double(qq[ql[i]][alt[j]]),double(qq[alt[i]][alt[j]])});
};
int count=0;
for(int attempt=0;attempt<75&&count<14;attempt++){
int len=1+zh(4),x=attempt==0?cut:zh(n);
if(!marks.empty()&&zh(5))x=marks[zh(marks.size())]-(zh(2)?len:0);
if(!open(x,len))continue;
int pick=-1;double qk=-1e90;
for(int y=0;y+len<=n;y++){
if(abs(y-x)<=len||!open(y,len))continue;
bool Q9=true;
for(int j=0;j<len;j++){
int u=ql[x+j],v=ql[y+j];
if(Lo[u]>y+j||Hi[u]<y+j||Lo[v]>x+j||Hi[v]<x+j){Q9=false;break;}
}
if(!Q9)continue;
double qw=may(x-1,y)+may(y+len-1,x+len)+may(y-1,x)+may(x+len-1,y+len)
-qq[r.at(y-1)][ql[y]]-qq[ql[y+len-1]][r.at(y+len)];
zq a=r.qU[min(x,y)+len]-r.qU[min(x,y)];
zq c=r.qU[max(x,y)+len]-r.qU[max(x,y)];
zq b=r.qU[max(x,y)]-r.qU[min(x,y)+len];
qw-=(zG(a,b+c)+zG(b,c))*zo;
qw+=.12/n*z2();
if(qw>qk)qk=qw,pick=y;
}
if(pick<0)continue;
for(int j=0;j<len;j++){
q5[x+j]=q5[pick+j]=1<<count;
swap(alt[x+j],alt[pick+j]);
}
for(int p:{x,x+len,pick,pick+len})marks.push_back(p);
count++;
}
if(count<3)return;
struct Gain{
ze charge;Link qe;int violations;
Gain operator+(Gain b)const{return {charge+b.charge,qe+b.qe,violations+b.violations};}
Gain operator-(Gain b)const{return {charge-b.charge,qe-b.qe,violations-b.violations};}
};
auto assess=[&](int qs){
bitset<qz> z8;
Gain s{q1,{},0};int qM=n;
ze qR=0;
for(int i=0;i<n;i++){
int u=(q5[i]&qs)?alt[i]:ql[i];
for(int v:pre[u])s.violations+=!z8[v];
s.charge+=qR*zu[u].zS;qR+=zu[u].zD;
s.qe=s.qe+zr[qM][u];z8[u]=1;qM=u;
}
return s;
};
static Gain val[1<<14];
Gain zb[14],inter[14][14];
val[0]=assess(0);
for(int i=0;i<count;i++){
zb[i]=assess(1<<i)-val[0];
for(int j=0;j<i;j++)inter[j][i]=assess((1<<i)|(1<<j))-val[0]-zb[i]-zb[j];
}
int pick=0;double qk=qM-.12/n;
for(int qs=1;qs<(1<<count);qs++){
int i=__builtin_ctz(qs),rest=qs&(qs-1);
Gain z=val[rest]+zb[i];
for(int b=rest;b;b&=b-1)z=z+inter[i][__builtin_ctz(b)];
val[qs]=z;
if(z.violations||z.charge>qj)continue;
Sol s{z.charge,z.qe};
double u=s.q8();
if(u>qk)qk=u,pick=qs;
}
if(pick){
qE q=ql;
for(int i=0;i<n;i++)if(q5[i]&pick)q[i]=alt[i];
Sol t=eval(q);
if(t.qi<=qj){
qO(q);r=zE(q);zv=zx(q);
cut=marks[zh(marks.size())];
}
}
};
optimizePairs();
}
if(QW>1||(!narrow&&zh(8))){
struct Za{
zE r;
int Qk;
double qy;
};
struct Pick{
zP m;Sol v;
int qd,who,u,vv;
double qw,tax;
};
vector<Za> qT,QB;
qT.reserve(10);QB.reserve(10);
qT.push_back({r,cut,zv});
double QV=.81+.14*z2();
int Qi=4+zh(4);
static int Qb[qz][qz];
for(int z=0;z<min(Qv,17)&&qA()<stop;z++){
Pick top[10];int num=0;
double qo=qM-.24/n;
for(int j=0;j<int(qT.size());j++){
auto& qG=qT[j];auto& p=qG.r;
int k=qG.Qk;
Qb[p.at(k-1)][p.at(k)]=qB;
double zi=p.value.q8()-qG.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qB)return;
ze Qf=mode==0?0:zG(p.qU[b]-p.qU[a],p.qU[d]-p.qU[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=zi+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t]-Qf*zo;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qf-QK.value.qi);
if(val+.3*zw<=qo)return;
val+=.3*zw*z2();
if(val<=qo)return;
int zO=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zO=r;break;}
if(zO<num&&val<=top[zO].qw)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zr[l][y]+zr[m][t]+zr[h][x]-zr[l][x]-zr[m][y]-zr[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qy+qt[l][y]+qt[m][t]+qt[h][x]-qt[l][x]-qt[m][y]-qt[h][t];
if(zO==num)num=min(num+1,Qi);
while(zO&&top[zO-1].qw<val){top[zO]=top[zO-1];zO--;}
top[zO]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qo=top[num-1].qw;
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
if(k)for(int v:outE[p.qH[k-1]]){
add(p.zO[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zO[v],false);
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
int i=p.zO[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zO[u]+1;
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
if(zs)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QB.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QB.push_back({qT[p.who].r,p.qd,p.tax});
auto& row=QB.back().r;
row.apply(p.m,p.v);
double qw=p.v.q8()-p.tax-rent*(p.v.qi-QK.value.qi);
if(qw>max(zU,qM-.16/n)){zU=qw;branch=row.qH;Qa=p.tax;}
}
if(qa.q8()>zB+1e-12)break;
qT.swap(QB);
}
}else
for(int t=0;t<Qv&&qA()<stop;t++){
zP qk{};
Sol qZ;
double high=-1e9,zy=-(t?.62:.48)/n;
int qd=-1;
double zg=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zP QT{};
double bias=.019/n;
auto qP=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qB||ban[y][q]==qB)return;
double zb=qq[l][u]+qq[y][q]-qq[l][x]-qq[z][q];
if(b==c)zb+=qq[z][x]-qq[y][u];
else zb+=qq[z][r.qH[b]]+qq[r.qH[c-1]][x]-qq[y][r.qH[b]]-qq[r.qH[c-1]][u];
zq X=r.qU[b]-r.qU[a],Y=r.qU[c]-r.qU[b],Z=r.qU[d]-r.qU[c];
ze dc=zG(X,Y+Z)+zG(Y,Z);
ze qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qr=zb-zo*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qr<=zy)return;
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
double qm=qr+min(floorGap,weak)*credit+zw*z2();
Sol v;
if(qm+bias<high||qm<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qm>zg){
third=qv;qv=zg;zg=qm;QT=m;ins=v;send=carry;
}else if(qm>qv){third=qv;qv=qm;}
else third=qm;
};
const int H=close?2:zh(3)?4:9;
auto scan=[&](int i){
if(i==cut||z8[i]==Zd)return;
z8[i]=Zd;zg=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qH[a-k]]<b-k)break;
qP({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qH[a+k]]>a)continue;
qP({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qH[b-k-1]]<b-1)continue;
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
if(zg>-1e8){
double merit=zg+min(bias,.23*(zg-qv+(close?0:zg-third)));
if(merit>high){
high=merit;qk=QT;qZ=ins;qd=send;
zy=max(zy,high-bias-floorGap*credit-zw);
}
}
};
++Zd;
int rad=narrow?17:close?7:zh(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zO[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zO[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QJ,qk.end})ban[r.at(k-1)][r.at(k)]=qB;
auto [a,b,c,d]=qk;
auto qy=[&](int k){return qt[r.at(k-1)][r.at(k)];};
zv-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(qk,qZ);
zv+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.q8()>zB+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.q8()-zv>zU&&r.value.q8()-zv>qM-.175/n){
zU=r.value.q8()-zv;Qa=zv;branch=r.qH;
}
if(r.value.q8()<zB-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zF(ans,r.qH,zh(2),stop);
bool win=qa.q8()>zB+1e-12;
if(win){zX=0;qR=max(6,qR-2);}
else if(++zX%84==0)qR=min(19,qR+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zU>qM?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;ql=ans;QK=zE(ans);QI=zx(ans);qM=qa.q8()-QI;
}else if(zU+Qa>zB-.86/n&&zU>qM+drift*log(z2())){
ql=move(branch);qM=zU;QI=Qa;QK=zE(ql);
}
if(zX&&zX%21==0){
for(int z=0;z<1+qR/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zh(n-1),u=ql[j-1],v=ql[j];
double s=(.04/n+loss(u,v))/(1+30*n*qt[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QI=zx(ql);qM=QK.value.q8()-QI;
}
}
reset();
}
void search(){
if(QF()){Qm=true;return;}
const double hard=zL-.015;
double qf=min(hard,max(qA()+.75,zL*.35));
if(!qh) QA(min(hard*.2,qA()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zs))qf=min(qf,qA()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qA()>=qf)return;
QQ();
if(qh){
qO(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zs){
for(int t=0;t<3&&!Qm&&qA()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qr);
qO(matching(denom,0.,0.,min(qf*.30,qA()+.29)));
if(Q+qa.qe.qr==denom)break;
}
}
}
if(Qm)return;
zE Zc(ans);
Zc.zZ(min(qf,qA()+.14),16);
if(zs&&qh) zM(min(qf,qA()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zU=!qh&&z3<75*n;
qE Qh=q9;
if(!qh&&z5.qi<qj-qj/200){
for(int q7=0;q7<4&&qA()<qf*.13;++q7){
qE qc=bundles(q7<2?q9:ans,.02+q7*.019,q7%2);
if(eval(qc).qi>qj)continue;
zE zA(qc);
qO(qc);
zA.zZ(min(qf,qA()+.023),5);
zF(ans,zA.qH,q7%2,min(qf,qA()+.012));
}
}
double QX=qa.q8();
int zX=0;
for(int qp=0;qA()<qf;++qp){
if(qa.q8()>QX+1e-8){QX=qa.q8();zX=0;}
else ++zX;
if(zX>=5&&qA()>.94&&(n<=68||z3<=9*n))break;
bool qY=!zs&&z5.qi>=qj-qj/200;
if(zU&&!qY&&qA()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qi=min(qp%3==0?620:470,148000/n);
qE zA=Qo(ans,w,Qi,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qA()+.50),true);
if(eval(zA).qi<=qj){
zE tune(zA);
tune.zZ(min(qf,qA()+.03),5);
}
}
if(!qh&&qA()<qf){
int w=qY?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qA()+(qY?.25:.12)));
}
if(qY&&!qh&&qA()<qf){
int qD=qp%3==0?14:qp%3==1?21:10;
int qC=min(520,106000/n);
Qo(qp%3==0?q9:ans,qD,qC,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qA()+.49),true);
}
if(qp&&!qh){
double qb=min(qf,qA()+.035);
for(int k=0;k<3&&qA()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zs&&qh&&qp) zM(min(qf,qA()+.15));
qE old=ans;
qE qc=ans;
if(qp%4==2&&(qY||qh||qp>4)){
qE qv=(!qY&&!qh)?
bundles(q9,.1,zh(2)):qX(q9,zh(2),.6+z2()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qO(qv);
qc=move(qv);
} else if(qY) qc=q9;
}
if(qp&&qh&&qp%3==1){
qE qv=matching(max(1,Q+qa.qe.qr),zs?0.:5.,.02*z2(),min(qf,qA()+.12));
if(eval(qv).qi<=qj){
qO(qv);
qc=move(qv);
}
}
zE work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zs&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zU&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Zb(work,min(qf-reserve,qA()+slice),qp);
if(!qh&&qA()<qf){
double qb=min(qf,qA()+.050);
zF(ans,work.qH,qp&1,qb);
zF(ans,Qh,!(qp&1),qb);
zF(ans,old,qp&1,qb);
Qh=work.qH;
}
if(qA()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zE polish(ans);
polish.zZ(min(qf,qA()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zg(zL-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
