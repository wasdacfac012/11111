#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qt = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q2 = Clock::now();
double zJ = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q2).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zf(int count){ return (uint64_t(rng())*count)>>32; }
double z2(){ return (rng()+0.5)/4294967296.; }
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
zh qW(bool QO=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zh value=0;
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
} zq;
struct Link{
int qp=0,zv=0;
Link operator+(Link b) const{ return{qp+b.qp,zv+b.zv}; }
Link operator-(Link b) const{ return{qp-b.qp,zv-b.zv}; }
};
struct zs{
zh zC=0,zY=0;
zs operator+(zs b) const{ return{zC+b.zC,zY+b.zY}; }
zs operator-(zs b) const{ return{zC-b.zC,zY-b.zY}; }
};
zh zE(zs a,zs b){ return b.zC*a.zY-a.zC*b.zY; }
int n,Q,Lo[qt],Hi[qt];
zh qk,zi;
double zm;
zs zu[qt];
Link zp[qt][qt];
qE pre[qt],z1[qt],topo;
bitset<qt> qU[qt],succs[qt];
bool qi=true,zo=true;
struct Sol{
zh qj=INF;
Link qe;
double zc() const{
return log(max(1e-100,double(Q+qe.qp))) - qj*zm - qe.zv*rho;
}
bool beats(const Sol& qv) const{
if(qj==INF)return false;
if(qj>qk||qv.qj>qk)return qj<qv.qj;
return zc()>qv.zc()+1e-13;
}
};
Sol qa,z5;
qE ans,q8;
bool readProblem(){
n=zq.qW();
if(n<1||n>=qt)return false;
zh Q6=zq.qW();
qk=zq.qW();
zm=1./qk;
for(int i=0;i<n;++i){
Q+=zq.qW(true);
zu[i]={zq.qW(),zq.qW()};
zi+=Q6*zu[i].zY+zq.qW()*zu[i].zC;
if(zE(zu[i],zu[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qp=zq.qW(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zv=zq.qW(true);
int m=zq.qW();
qi=(m==0);
while (m--){
int u=zq.qW()-1,v=zq.qW()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qW()-1;
Hi[u]=zq.qW()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qU[u].count()));
for(int v:z1[u]){
qU[v]|=qU[u];
qU[v].set(u);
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
Sol eval(const qE& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
zh context=0;
bitset<qt> Qk;
int za=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qk[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qk[v])return{};
Qk.set(u);
value.qj+=context*zu[u].zY;
context+=zu[u].zC;
value.qe=value.qe+zp[za][u];
za=u;
}
return value;
}
void qS(const qE& qc){
Sol v=eval(qc);
if(v.qj<z5.qj){
z5=v;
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
vector<int> qJ(n),qw(n),q7(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q7[qC]=q7[qC&(qC-1)]+zu[__builtin_ctz(qC)].zC;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qw[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q7[qC]*zu[u].zY);
}
}
qE zz;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qd=qC|(1<<u);
if(!(qJ[u]&~qC)&&tail[qC]==tail[qd]+q7[qC]*zu[u].zY){
zz.push_back(u);
qC=qd;
break;
}
}
}
qS(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qV)->void{
if((++calls&4095)==0&&qz()>zJ*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qS(zz);
return;
}
for(int s=qw[zz.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zh qj=cur.qj+q7[z4]*zu[u].zY;
if(qJ[u]&~z4||qj+tail[qd]>qk)continue;
zz.push_back(u);
visit(visit,qd,{qj,cur.qe+zp[qV][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qY(const qE& hint,bool qh,double focus){
vector<int> Qd(n),rel(n),QG(n),qR(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qd[u]=qh?n-1-Lo[u]:Hi[u];
++QG[Qd[u]];
qR[u]=(qh?z1[u]:pre[u]).size();
}
for(int i=0,zB=0;i<n;++i){
zB+=QG[i];
QG[i]=i+1-zB;
}
qE result;
int za=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qg=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||Qd[u]>bound)continue;
Link zP=qh?zp[u][za]:zp[za][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zv)+.04*z2());
if(bid>qg){qg=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qh?pre[pick]:z1[pick])) --qR[v];
for(int j=i+1;j<Qd[pick];++j) --QG[j];
result.push_back(pick);
za=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qh=false){
qE qs(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qu)->bool{
for(int v:(qh?pre[u]:z1[u])) if(Qc[v]!=qu){
Qc[v]=qu;
if(qs[v]<0||self(self,qs[v],qu)){
qs[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qs;
}
qE contract(qE qs,bool qh,bool& unique){
vector<zs> size(zu,zu+n);
vector<qE> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qE qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zh zy=u<0?0:zE(size[u],size[v]);
if(u<0||(qh?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qX:q9[qs[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qh) reverse(qX.begin(),qX.end());
return qX;
}
void z7(const qE& a,const qE& b,double zl,int Qv){
if(a.empty()||b.empty()||qz()>=zl)return;
const qE* qB[2]={&a,&b};
int QU[qt],where[qt],qJ[qt]={};
int count[2]={int(a.size()),int(b.size())};
zh zC[2][qt]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*qB[s])[j];
QU[u]=s;
where[u]=j;
zC[s][j+1]=zC[s][j]+zu[u].zC;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QU[u]!=QU[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zB=(count[0]+1)*stride;
struct Step{ zh qI; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(zB);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zA=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*qB[s])[index],to=at+(s?1:stride);
if(zA<Lo[u]||zA>Hi[u]||qJ[u]>zA-index||grid[to].low==INF)continue;
zh qr=zu[u].zY*(zC[0][i]+zC[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qR++]={qr,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qw=qk-zi-grid[0].low;
qE qc;
for(int at=0;at!=zB-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qc.push_back(move.u);
at=move.to;
}
qS(qc);
if(Qw<0)return;
vector<array<double,2>> value(zB);
double zI=1,low=1,high=0;
for(int it=0;it<Qv&&qz()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zp[u][v].qp/qm-zp[u][v].zv*rho; };
for(int at=zB-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qR ? -1e100:0.;
for(int h=0;h<zd.qR;++h)
future=max(future,zP(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qI*zm;
}
}
int za=n;
zh qM=Qw;
qc.clear();
bool constrained=false;
for(int at=0;at!=zB-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zP(za,cell.move[1].u)>value[at][0]+zP(za,cell.move[0].u);
if(cell.move[k].qI>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qI;
za=x.u;
qc.push_back(za);
at=x.to;
}
qS(qc);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qp==qm)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zn,const qE& qd){
int a[3][qt],l[3]={},id[qt],at[qt],need[qt][3]={};
zh sum[3][qt]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zu[u].zC;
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
zh t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qg=dp[z%M][i];qg=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zv*rho;
if(d>qg){qg=d;from[z][i]=j;}
}
qg-=(t-zu[u].zC)*zu[u].zY*zm*zY;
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
Sol r=eval(q);qS(q);
if(r.qj>qk){zY*=10;continue;}
if(zY>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qK[2][qt],QT=1;
bool pr;
template<class F>void QC(F c,double Qz,int Qv,double za){
double Q0[2][qt]={};
for(int h=0;h<Qv&&qz()<za;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qg[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q0[1-a][j];
if(q<=qg[9])continue;
int k=9;
while(k&&q>qg[k-1])qg[k]=qg[k-1],k--;
qg[k]=q;
}
double v=qg[9];
for(int k=8;k>=0;k--)v+=(qg[k]-v)*Qz;
Q0[a][i]+=(v-Q0[a][i])*.76;
}
}
memcpy(qK,Q0,sizeof Q0);
}
void braid(qE zn,const qE& qd,int qA,double zY,double qb,bool rev,double Q4){
int m=zn.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qt],id[qt],Qd[qt],Qq[qt],Qu[qt]={};
qE qB[96];
zs suf[qt];
for(int i=0;i<m;i++){
auto& l=qB[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int za=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=za;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qq[u]=rev?n-1-Hi[u]:Lo[u];
zs a=zu[u];if(rev)swap(a.zY,a.zC);
suf[u]=suf[za]+a;Qu[u]=Qu[za]+1;za=u;
}
}
static zh D[qt][qt],qI[qt][qt];
static double link[qt][qt];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zh q2=zi;
for(int i=0;i<m;i++)for(int u:qB[i]){
q2+=(suf[u].zC-suf[nx[u]].zC)*suf[nx[u]].zY;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(qB[i].size())-1;a>=0;a--)for(int b=int(qB[j].size())-1;b>=0;b--){
int u=qB[i][a],v=qB[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qU[x])[y]||Qq[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zC-suf[nx[x]].zC)*suf[y].zY;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
q2+=D[qB[i][0]][qB[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qp/qm-e.zv*rho;
}
if(m>=5&&m<=25){
QC([&](int i,int j){
return (rev?qU[j][i]:qU[i][j])||Qq[i]+1>Qd[j]||Qq[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qt][qt],Z[qt][qt],P[qt][qt];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zm*n*zY;};
auto Qz=[&](int p,int q){
if((rev?succs[p]:qU[p])[q]||Qq[p]+1>Qd[q]||Qq[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(qB[i].size())-1;a>=0;a--)for(int b=int(qB[j].size())-1;b>=0;b--){
int u=qB[i][a],v=qB[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qz(u,v),Qz(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qV,za;zh qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QB[96];uint64_t key;End top,alt;};
struct Zc{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qV,u;};
vector<Record> hist;hist.reserve(2*qA*n);
State first{};first.alt=nil;first.top={0,-1,n,q2};
for(int i=0;i<m;i++)first.QB[i]=qB[i][0];
vector<State> qT(1,first),zQ;
int size=1;while(size<2*m*qA)size*=2;
vector<int> qu(size,-1),who(size);
vector<Zc> buf;buf.reserve(m*qA);
uint64_t QP[qt],zw=67438199;
for(int i=0;i<n;i++){zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;QP[i]=zw;}
double Zg=zY*zm;
double bias[qt];
for(int u=0;u<n;u++)bias[u]=log(Qu[u])*Q4/n;
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qT.size());s++){
const auto& p=qT[s];auto a=p.QB;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qh!=-1||Qd[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qq[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qu[a[id[v]]]>=Qu[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qk?p.top.val+link[p.top.za][u]:-1e90;
double y=p.alt.qr+c<=qk?p.alt.val+link[p.alt.za][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zg+bias[u]-hold,q.qV,u,q.qr+c};
uint64_t key=p.key^QP[u];
int h=key&(size-1);
while(qu[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qu[h]!=k){
qu[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qA){
nth_element(buf.begin(),buf.begin()+qA,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qA);
}
zQ.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zQ[j];
t=qT[b.src];t.key=b.key;t.QB[b.i]=nx[t.QB[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qV,e->za});e->qV=hist.size()-1;
}
}
qT.swap(zQ);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qV;k>=0;k=hist[k].qV)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qS(qc);
}
}
bool QJ(){
qE ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qS(qY(ql,false,0));
qS(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qj<=qk;
if(smallProblem())return true;
qE qs=cover();
qE qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qs[u]<0) zn.push_back(u);
else qd[qs[u]]=u;
}
if(zn.size()==1)return qa.qj<=qk;
if(zn.size()==3&&weave(zn,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zn.size();
int qA=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zn,qd,z?qA:qA/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qE qB[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) qB[s].push_back(u);
z7(qB[0],qB[1],min(zJ*.65,qz()+.25),22);
}
if(zo)return false;
qE z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zJ*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q4=back?z1[u]:pre[u];
for(int p:q4){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qc[i]]=i;
Sol v=eval(qc);
qS(qc);
if(v.qj==qk&&unique)return true;
if(v.qj>qk){
qS(qY(qc,back,0));
qS(qY(qc,!back,0));
}
if(qa.qj<=qk&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zE(zu[x],zu[y])>0;});
qS(qY(ql,false,0));
qS(qY(ql,true,0));
return false;
}
bool Qp=false;
qE matching(double qm,double zY,double noise,double qb,const vector<qE>& pieces={}){
const bool q5=!pieces.empty();
int m=q5?int(pieces.size()):n+1;
auto expand=[&](const qE& qd){
qE qc;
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
Link e=zp[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zv-e.qp/qm;
continue;
}
double w=rho*zp[u][v].zv-zp[u][v].qp/qm;
if(u<n&&v<n){
if(qU[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zY*max(0LL,-zE(zu[u],zu[v]))*zm;
}
qr(u,v)=w+noise*z2()/n;
}
vector<int> zT(m,-1),qd(m,-1),qV(m);
vector<double> zj(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zt=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zG=-1;
double QL=0;
while (u!=-1){
double q2=u==QI?0:QL-qr(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=q2+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qV[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zT[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zt+1e-12)return false;
QL=qF[v];
done[v]=1;
zG=v;
u=zT[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qF[j]-QL;
while (zG>=0){
u=qV[zG];
zT[zG]=u;
swap(qd[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qb)return{};
if(!augment(row))return{};
}
if(zo&&zY==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q5) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zv-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Zb=[&](auto&& dfs,int Qx)->void{
if(qz()>=qb||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q3=log(qm)-1.+Q/qm-sum-z5.qj*zm;
if(Q3<=qa.zc()+1e-12)return;
vector<int> cycle;
bitset<qt> Qk;
for(int i=0;i<m;++i) if(!Qk[i]){
int size=0;
vector<int> QA;
for(int u=i;!Qk[u];u=qd[u]){
Qk.set(u);
++size;
if(!locked[qd[u]]) QA.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qS(expand(qd));
return;
}
if(QA.empty())return;
if(cycle.empty()||QA.size()<cycle.size()) cycle=move(QA);
}
auto oldNext=qd,oldOwner=zT;
auto oldPotential=zj;
int QO=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zT[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zj[v]+Q3-qa.zc();
if(augment(u,zt)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qd=oldNext;
zT=oldOwner;
zj=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qd[cycle[k]]]=0;
};
Zb(Zb,0);
if(complete&&!q5&&leafBound<=qa.zc()+1e-11)
Qp=true;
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
if(qz()>=qb||Q5.empty())return{};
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
void zK(double qb){
if(n<12)return;
vector<double> z8(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zf(min(n,120)));
int center=zf(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zp[u][v].qp/qm-rho*zp[u][v].zv);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z2();
switch (iter%4){
case 0: z+=3.*zP(u,v);break;
case 1: z-=2.*max({zP(u,pivot),zP(pivot,u),zP(v,pivot),zP(pivot,v)});break;
case 2: z+=zP(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z8[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z8[a]<z8[b];});
bitset<qt> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qS(matching(qm,0.,0.,min(qb,qz()+.014),QQ));
}
}
struct Node{
zh zC,zW;
int begin,end;
};
struct Edge{
int u,to;
zh qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qj<=qk&&upperLog<=qa.zc()+1e-11;
}
void zg(vector<Node>& q1,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QN=[&](const qE& zz,zh=INF){
if(qN) qS(qE(zz.rbegin(),zz.rend()));
else qS(zz);
};
int end=q1.size()-1;
q1[end].zW=0;
for(int i=end-1;i>=0;--i){
Node& qG=q1[i];
int qS=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qe[j];
if(q1[x.to].zW==INF)continue;
x.qI+=q1[x.to].zW;
qG.zW=min(qG.zW,x.qI);
qe[qS++]=x;
}
qG.end=qS;
for(int j=qG.begin;j<qG.end;++j) qe[j].qI-=qG.zW;
}
if(q1[0].zW>=INF)return;
const zh Qm=qk-zi-q1[0].zW;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q1[i].begin;
while (qe[e].qI) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QN(qc,qk-Qm);
if(Qm<0)return;
vector<zh> QH(q1.size(),INF);
QH[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qG=q1[i];
int begin=qG.begin;
qG.begin=z4;
if(QH[i]<=Qm) for(int j=begin;j<qG.end;++j){
Edge x=qe[j];
zh qr=QH[i]+x.qI;
if(qr>Qm)continue;
QH[x.to]=min(QH[x.to],qr);
qe[z4++]=x;
}
qG.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zF=[&](int u,int v){
if(qN) swap(u,v);
return zp[u][v].qp/qm-rho*zp[u][v].zv;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qG=q1[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qe[j];
const auto& dest=q1[x.to];
double qg=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qg=max(qg,qe[p].value+zF(x.u,qe[p].u));
x.value=qg-lambda*zm*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qG=q1[i];
int Qo=qG.begin;
double qg=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qg){qg=d;Qo=p;}
}
const auto& x=qe[Qo];
zO+=x.qI;
qp+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Qm;
qc.clear();
int za=n;
for(int i=0;i!=end;){
const Node& qG=q1[i];
int Qo=-1;
double qg=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zF(za,qe[p].u);
if(d>qg&&qe[p].qI<=left){
qg=d;
Qo=p;
}
}
auto& x=qe[Qo];
qc.push_back(x.u);
left-=x.qI;
za=x.u;
i=x.to;
}
QN(qc,qk-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zm*(double(Qm)-qk-lambda*zO+(lambda-1)*Qm);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Qm&&(lambda==1||zO==Qm) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Qm){
lo=lambda; lowGain=qp; lowCost=zO;
} else{
hi=lambda; highGain=qp; highCost=zO;
if(lambda==1||zO==Qm)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qb||Qm==0||qm<=1)return;
const double q3=log(qm)-1.+Q/qm-(qk-Qm)*zm;
double zG=qa.zc()-q3;
struct Label{ double zF; zh money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qV,zh cash,double qL)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qL>zG+1e-12){
QN(qc);
zG=qa.zc()-q3;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q1[qG].begin;p<q1[qG].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zF(qV,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zm<=zG+1e-12)continue;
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
zh rest=cash-x.qI;
double zH=qL+zF(qV,x.u)-x.qI*zm;
bool dominated=false;
int *link=&first[p],Qk=0;
while (*link>=0&&Qk++<32){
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
explore(explore,0,n,Qm,0.);
}
void QD(double qb){
using Set=bitset<qt>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qA=0;
for(int u=0;u<n;++u) qA+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qA);
}
if(peak>32&&n>20){
qE qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qt];
uint64_t zw=913187;
for(int u=0;u<n;++u){
zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;
hashes[u]=zw;
}
vector<Prefix> qT(1),zQ;
vector<Node> q1(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qu(65536,-1);
int q2=0;
for(int k=0;k<n;++k){
qE qM;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zQ.clear();
int QV=q1.size();
for(const auto& p:qT){
if((q2&255)==0&&(qz()>qb||qe.size()>680000||q1.size()>240000))return;
q1[q2].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z4[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(qU[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qu[h]==k&&zQ[table[h]].z4!=add) h=(h+1)&65535;
if(qu[h]!=k){
if(zQ.size()>=25000)return;
qu[h]=k;
table[h]=int(zQ.size());
zQ.push_back({add,key});
q1.push_back({q1[q2].zC+zu[u].zC,INF,0,0});
}
qe.push_back({u,QV+table[h],q1[q2].zC*zu[u].zY,0});
}
q1[q2].end=int(qe.size());
++q2;
}
if(zQ.empty())return;
qT.swap(zQ);
}
if(qz()<qb&&qT.size()==1) zg(q1,qe,qb,false,true);
}
struct zN{
int Q2,Q7,QM,end;
};
struct zM{
qE qH;
int zA[qt];
zs qO[qt];
Sol value;
double qy=0;
zh Qm;
explicit zM(qE zz):qH(move(zz)),value(eval(qH)),Qm(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zA[u]=k;
qO[k+1]=qO[k]+zu[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q9(zN m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zA[v]>=b&&zA[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zA[v]>=b&&zA[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qH[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qH[k]])return false;
}
return true;
}
double test(zN m,double qn,Sol& q0,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qi&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zh Qg=0;
if(!zo){
zs left=qO[b]-qO[a],middle=qO[c]-qO[b],right=qO[d]-qO[c];
Qg=zE(left,middle+right)+zE(middle,right);
}
zh qj=value.qj+Qg;
if(qj>Qm)return qn;
int QB=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zy=zp[QB][u]+zp[y][tail]-zp[QB][x]-zp[v][tail];
if(b==c) zy=zy+zp[v][x]-zp[y][u];
else{
int f=qH[b],l=qH[c-1];
zy=zy+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qg*zm+rho*zy.zv;
if(qj>qk||value.qj>qk)
charge+=qy*zm*(max(0LL,qj-qk)-max(0LL,value.qj-qk));
int q2=Q+value.qe.qp;
double gainChange=0;
if(zy.qp){
if(q2>0&&q2+zy.qp>0){
double r=double(zy.qp)/q2;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zy.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QK&&!Q9(m)))return qn;
q0={qj,value.qe+zy};
return deltaScore;
}
void apply(zN m,Sol q0){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q0;
if(value.beats(qa)||value.qj<z5.qj) qS(qH);
}
void zX(double qb,int sweeps){
Qm=max(qk,value.qj);
qy=value.qj>qk?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zf(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qb)return;
double qn=1e-13;
Sol q0;
zN qg{};
auto consider=[&](zN m){
Sol zH;
double d=test(m,qn,zH);
if(d>qn){
qn=d;
qg=m;
q0=zH;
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
if(qg.end){
apply(qg,q0);
Qm=max(qk,value.qj);
}
}
}
}
};
vector<int> outE[qt],inE[qt];
void QS(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qz()<1.14;
if(pr&&!zo&&qk>=z5.qj&&qk-z5.qj<=qk/82)
QT=clamp(.047*qk/(qk-z5.qj+.001*qk),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qj<=qk)qm=max(qm*.8,double(Q+qa.qe.qp));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zE(zu[i],zu[j])>0;});
int loc[qt];
zs cum[qt];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zu[s[i]];}
static float ql[qt][qt];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zv-zp[i][j].qp/qm;
if(!zo){
zs p=zu[i]+zu[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zE(zu[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zE(zu[s[a]],cum[l]-cum[a+1])+zE(cum[b]-cum[l],zu[s[b]]);
if(loc[i]>loc[j])d+=zE(zu[j],zu[i]);
z+=d*zm*.95*QT;
}
ql[i][j]=z;
}
if(pr){
QC([&](int i,int j){
return qU[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qU[j]).any()?0.:-double(ql[i][j]);},zo?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qU[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qU[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zN propose(const zM& qc){
int i=zf(n),j=0;
unsigned kind=zf(16);
if(kind<8){
int u=qc.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zf(wanted.size()),zf(wanted.size()));
j=qc.zA[wanted[z8]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zf(kind>=6?min(33,n):7);
if(zf(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zf(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zf(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zf(min(z3/2,8));
int right=zf(2)?left:1+zf(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zf(min(z3-1,12));
int k=zf(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QX(zM& r,double temp){
int i=zf(n);
int len=1;
if(zf(3)) len+=zf(min(n-i,zf(3)?4:14));
int e=i+len;
const qE& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zA[p]<i) lo=max(lo,r.zA[p]+1);
for(int s:z1[u]) if(r.zA[s]>=e) hi=min(hi,r.zA[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zP=[&](int a,int b){
return zp[a][b].qp*slope-zp[a][b].zv*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zs load=r.qO[e]-r.qO[i];
double zb[qt];
zh spare=r.Qm-r.value.qj;
zb[i]=insert(r.at(i-1),r.at(e));
double qg=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qr=zE(r.qO[i]-r.qO[j],load);
zb[j]=qr<=spare?insert(r.at(j-1),u)-qr*zm:-1e80;
qg=max(qg,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qr=zE(load,r.qO[j+len]-r.qO[e]);
zb[j]=qr<=spare?insert(u,r.at(j+len))-qr*zm:-1e80;
qg=max(qg,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qg) sum+=exp((zb[j]-qg)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z2()*sum)-zb;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol q0;
if(r.test(m,-1e50,q0,true)>-1e50) r.apply(m,q0);
}
void zD(qE a,qE b,bool qh,double qb){
if(a==b||qz()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qt],ib[qt];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qT(1,{0,0}),qd;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(12*n);
qe.reserve(20*n);
q1.push_back({0,INF,0,0});
int index[qt]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int q3=q1.size();
qd.clear();
for(auto Q8:qT){
int x=Q8.x,y=Q8.y;
q1[at].begin=int(qe.size());
auto extend=[&](int u){
int zA=qh?n-1-k:k;
if(zA<Lo[u]||zA>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zs q6=zu[u];
if(qh) swap(q6.zC,q6.zY);
if(index[i]<q3){
index[i]=int(q1.size());
q1.push_back({q1[at].zC+q6.zC,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q1[at].zC*q6.zY,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q1[at++].end=int(qe.size());
}
if(qd.empty())return;
qT.swap(qd);
}
zg(q1,qe,qb,qh);
}
void bridge(zM& r,double temp){
int k=zf(n),u=r.qH[k];
bool qh=zf(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zf(adj.size()),zf(adj.size()))],j=r.zA[v];
if(qh) swap(k,j);
if(j==k+1)return;
zN qg{};
Sol pick;
double zJ=temp*log(z2());
auto qP=[&](zN m){
Sol val;
double d=r.test(m,zJ,val);
if(d>zJ){zJ=d;qg=m;pick=val;}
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
if(qg.end) r.apply(qg,pick);
}
void Zd(zM& qX,double qb,int qo){
double begin=qz();
if(qb<=begin)return;
bool qZ=!zo&&z5.qj>=qk-qk/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zo&&qi) heat*=.48;
if(!zo&&qi&&!qo) heat=.094/n;
if(!qZ&&!zo&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qX.qH;
qX.Qm=qZ&&qo%3!=0?qk+qk/500:qk;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qZ||zo?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qZ){
qE qa=ans;
zD(qa,qX.qH,qo&1,min(qb,qz()+.006));
zD(checkpoint,qX.qH,!(qo&1),min(qb,qz()+.006));
checkpoint=qX.qH;
nextJoin+=.16;
}
qX.qy=5+200*t*t*t;
if(t>.83&&qX.value.qj>qk) qX=zM(ans);
if(t>.83) qX.Qm=qk;
if(!qZ&&!zo){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QX(qX,temp*.92);
}
for(int q6=0,zB=qZ||zo?1024:448;q6<zB;++q6){
zN move=propose(qX);
if(!move.end)continue;
Sol q0;
double zt=temp*log(z2());
if(qX.test(move,zt,q0)>zt) qX.apply(move,q0);
}
}
}
qE Qr(qE ref,int qD,int qA,bool qN,double zY,
double bias,double qb,bool zS=false){
using zL=uint64_t;
if(qz()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qt],rel[qt],Qd[qt];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qN?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qD,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zp[v][u]:zp[u][v];
return n*(e.qp/qm-rho*e.zv);
};
double row[qt]={},col[qt]={};
for(int q6=0;q6<4&&bias>0;++q6){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q6&1)?b:a,v=(q6&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qN?qU[v][u]:qU[u][v]))continue;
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
struct Zi{int u,ze;};
struct End{double qL;int u,ze;};
struct Group{zL qC;End qg,qv;};
vector<Zi> history;
history.reserve(2*qA*n);
vector<Group> qx,qd;
const End empty{-1e80,n,-1};
qx.push_back({(zL(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qA*(4*qD+8)) size*=2;
vector<int> Q1(size,-1),qu(size,-1);
vector<zL> keys(size);
qd.reserve(qA*(qD+2));
vector<Node> q1;
vector<Edge> qe;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zU;
int Qe=0;
if(zS){
q1.reserve(n*qA+1);
q1.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qA*4));
list.reserve(qA*(qD+2));
zU.resize(qA*(qD+2)+1);
}
const double Zg=(qN?-1.:1.)*n*zY*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zL need[64]={},zl[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zl[max(0,Qd[u]-k)]|=zL(1)<<p;
for(int a:(qN?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qx){
zL z0=full&~g.qC;
zL qw=z0&released;
if(!(g.qC&1)) qw&=1;
for(int d=0;d<qD&&qw;++d){
zL Qn=z0&zl[d];
if(__builtin_popcountll(Qn)>=d+1){qw&=Qn;break;}
}
if(!qw)continue;
const double* a=&q5[g.qg.u*(n+1)];
const double* b=&q5[g.qv.u*(n+1)];
zs crossed;
while (qw){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zL bit=zL(1)<<p;
z0^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qC)){
double s=g.qg.qL+a[u],t=g.qv.qL+b[u];
double value=max(s,t)-Zg*zE(crossed,zu[u]);
if(k==n-1) value+=q5[u*(n+1)+n];
End end{value,u,s>=t?g.qg.ze:g.qv.ze};
zL zd=(g.qC|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qu[h]==k&&qd[Q1[h]].qC!=zd) h=(h+1)&(size-1);
if(qu[h]!=k){
qu[h]=k;
keys[h]=zd;
Q1[h]=int(qd.size());
qd.push_back({zd,end,empty});
} else{
auto& e=qd[Q1[h]];
if(end.qL>e.qg.qL){e.qv=e.qg;e.qg=end;}
else if(end.qL>e.qv.qL) e.qv=end;
}
if(zS) list.push_back({Qe+int(&g-qx.data()),u,Q1[h]});
}
}
crossed=crossed+zu[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qA){
nth_element(qd.begin(),qd.begin()+qA,qd.end(),
[](const Group& a,const Group& b){return a.qg.qL>b.qg.qL;});
if(zS){
zL Qf=(zL(1)<<qD)-1;
for(int i=qA;i<int(qd.size());++i) if(qd[i].qC==Qf){
swap(qd[i],qd[qA-1]);
break;
}
}
qd.resize(qA);
}
if(zS){
int q3=q1.size();
q1.resize(q3+qd.size(),{0,INF,0,0});
fill(zU.begin(),zU.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qu[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qu[h]!=k)return{};
zU[Q1[h]]=q3+i;
}
int it=0;
for(int j=Qe;j<q3;++j){
Node& qG=q1[j];
qG.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zU[x.zd];
if(to<0)continue;
int u=x.u;
zs q6=zu[u];
if(qN) swap(q6.zC,q6.zY);
q1[to].zC=qG.zC+q6.zC;
qe.push_back({u,to,qG.zC*q6.zY,0});
}
qG.end=qe.size();
}
Qe=q3;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.ze});
e.ze=int(history.size())-1;
};
save(g.qg);
if(g.qv.qL>-1e75) save(g.qv);
}
qx.swap(qd);
}
qE qc;
for(int i=qx[0].qg.ze;i>=0;i=history[i].ze) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qS(qc);
if(zS&&qz()<qb) zg(q1,qe,qb,qN);
return qc;
}
void bandSearch(qE q2,int w,double qb){
if(qz()>=qb||q2.empty())return;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(65536);
qe.reserve(230000);
q1.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qt],qJ[qt];
for(int k=0;k<n;++k) where[q2[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=q2[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qJ[j-left]=qC;
}
int nextLayer=q1.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=q2[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
q1[id].begin=qe.size();
zh zC=q1[id].zC;
unsigned q4=(qC&1)?qw&~qC:qw&1;
for(;q4;q4&=q4-1){
int j=__builtin_ctz(q4);
if(qJ[j]&~qC)continue;
int u=q2[left+j],zd=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=q1.size();
q1.push_back({zC+zu[u].zC,INF,0,0});
qd.push_back(zd);
}
qe.push_back({u,lookup[zd],zC*zu[u].zY,0});
}
q1[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(q1,qe,qb);
}
void remix(const qE& qc,double qb,int Qv){
qE qB[2];
int run=1+zf(6),QU=0;
for(int u:qc){
if(!zf(run)) QU^=1;
qB[QU].push_back(u);
}
z7(qB[0],qB[1],qb,Qv);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qj>qk;++k){
bool back=k%2,unique;
auto& q1=back?pre:z1;
for(int u:topo){
auto& qe=q1[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zf(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qS(qc);
if(qa.qj>qk) qS(qY(qc,back,0));
}
for(int it=0;qa.qj>qk&&qz()<qb;++it){
if(!q8.empty()){
zM work(q8);
work.zX(min(qb,qz()+.08),12);
if(qa.qj>qk) bandSearch(q8,4,qb);
if(qa.qj>qk&&qz()<qb)
Qr(q8,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qj<=qk)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q8,qb,0);
}
if(qa.qj<=qk)return;
qE qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q4=back?z1[u]:pre[u];
if(!q4.empty()) qs[u]=q4[zf(q4.size())];
}
qE qc=contract(qs,back,unique);
qS(qc);
for(int dir=0;dir<2;++dir){
qE q0=qY(qc,dir,0);
qS(q0);
if(qa.qj<=qk)return;
if(!q0.empty()&&qz()<qb){
zM repair(q0);
repair.zX(min(qb,qz()+.04),8);
}
}
}
}
qE bundles(const qE& Qf,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qd;
double center;
bitset<qt> in,qV,qd;
};
vector<Block> q9(n);
int zT[qt],Qs[qt];
for(int k=0;k<n;++k){
int u=Qf[k];
zT[u]=u;
Qs[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qV=qU[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zp[u][v].qp/max(1.,Q+88000.*(n-1))-zp[u][v].zv*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qL=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zy=qL-.5*(row+col);
double zI=zy+.27*qL+jitter*(z2()-.5);
zI-=.12*abs(Qs[u]-Qs[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zT[u],b=zT[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qV&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qV|y.qV)&~all;
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qc) zT[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qV=pre;x.qd=z1;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q9[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qY(hint,inverse,0);
}
void Zj(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qt][qt];
static int qu=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qt]={},in[qt]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qp*denom-z.zv*rho;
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
double qm=heat/n;
int Qk[qt]={},Zf=0;
qE qx=ans;
double qV=qa.zc();
static float qr[qt][qt];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qt][qt];
vector<pair<int,int>> touched;
auto zB=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qx[k-1],v=qx[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zV=0,q7=6;
zM Qj(ans);
double QE=0;
while(qz()<stop){
double rent=0;
if(QT>1){
qV=Qj.value.zc()-QE;
rent=(QT-1)*zm*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zM r=Qj;
double zZ=QE,Qb=0;
qE branch;
double zR=-1e90;
double zx=qa.zc();
++tries;++qu;
int op=0;
double ticket=z2()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zf(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zf(2);
double zr=qm*(.3+z2())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zf(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zA[list[zf(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zf(n+1-l);
if(zf(2))cut+=l;
}
for(int z=op==1?2+zf(14):0;z>0;--z){
int k=1+zf(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qm=qk+qk/800;
r.qy=3;
if(n>=50&&tries%81==33&&qz()+.022<stop){
auto incomplete=[&](){
int count=min(n/5,8+zf(16));
qE Qy,qB,centers;
bool Qa[qt]={};
for(int j=0;j<count;j++){
int q=zf(n);double qg=-1e9;
for(int t=0;t<8;t++){
int k=t?zf(n):clamp(cut+j/2-(j%2)*j,0,n-1);
if(Qa[k])continue;
int a=Qj.at(k-1),u=qx[k],b=Qj.at(k+1);
double val=loss(a,u)+loss(u,b)-.36*loss(a,b)+.095*z2()/n;
if(val>qg)qg=val,q=k;
}
Qa[q]=true;
}
double Za[qt]={};
for(int i=0;i<n;i++){
int u=qx[i];
if(Qa[i]){
Qy.push_back(u);
Za[u]=max(.5*(in[u]+out[u]),.5*(w(Qj.at(i-1),u)+w(u,Qj.at(i+1))));
}else{
if((i&&Qa[i-1])||(i+1<n&&Qa[i+1]))centers.push_back(u);
qB.push_back(u);
}
}
if(Qy.empty()||centers.empty())return;
int m=qB.size();
static double value[qt][qt];static int stamp2[qt][qt];
auto Zh=[&](int a,int b){
if(stamp2[a][b]==qu)return value[a][b];
stamp2[a][b]=qu;
double q2=w(a,b),qg=q2;
for(int u:Qy){
if((a!=n&&qU[a][u])||(b!=n&&qU[u][b]))continue;
qg=max(qg,w(a,u)+w(u,b)-Za[u]);
}
return value[a][b]=.24*q2+.76*qg;
};
auto get=[&](int x){return x<0||x>=m?n:qB[x];};
int loc[qt];zs qO[qt];
for(int t=0;t<min(28,int(centers.size())+5)&&qz()<stop;t++){
for(int j=0;j<m;j++){loc[qB[j]]=j;qO[j+1]=qO[j]+zu[qB[j]];}
int i=t<int(centers.size())?loc[centers[t]]:zf(m);
int h=min(1+zf(4),m-i);
if(zf(2))i=max(0,i-h+1);
int l=get(i-1),a=get(i),x=get(i+h-1),b=get(i+h);
double old=Zh(l,b)-Zh(l,a)-Zh(x,b);
double qg=.0001/n;int j0=-1;
for(int j=0;j<=m;j++){
if(i<=j&&j<=i+h)continue;
int zA=j<i?j:j-h;
if(Lo[a]>zA+int(Qy.size())||Hi[a]<zA)continue;
int u=get(j-1),v=get(j);
double qp=old+Zh(u,a)+Zh(x,v)-Zh(u,v);
zs A=qO[i+h]-qO[i];
qp-=zm*QT*(j<i?zE(qO[i]-qO[j],A):zE(A,qO[j]-qO[i+h]));
if(qp<=qg)continue;
bool ok=true;
for(int k=0;k<h&&ok;k++){
int y=qB[i+k];
if(Lo[y]>zA+k+int(Qy.size())||Hi[y]<zA+k)ok=false;
if(j<i){
for(int p=j;p<i;p++)if(qU[y][qB[p]]){ok=false;break;}
}else{
for(int p=i+h;p<j;p++)if(succs[y][qB[p]]){ok=false;break;}
}
}
if(ok){j0=j;qg=qp;}
}
if(j0>=0){
if(j0<i)rotate(qB.begin()+j0,qB.begin()+i,qB.begin()+i+h);
else rotate(qB.begin()+i,qB.begin()+i+h,qB.begin()+j0);
}
}
z7(qB,Qy,stop,4);
};
incomplete();
}
if(QT>1||(!narrow&&zf(8))){
struct Zc{
zM r;
int Qn;
double qy;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qL,tax;
};
vector<Zc> qT,QF;
qT.reserve(10);QF.reserve(10);
qT.push_back({Qj,cut,QE});
double QY=.81+.14*z2();
int Ql=4+zf(4);
static int Qc[qt][qt];
for(int z=0;z<min(Qx,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qn=qV-.24/n;
for(int j=0;j<int(qT.size());j++){
auto& qG=qT[j];auto& p=qG.r;
int k=qG.Qn;
Qc[p.at(k-1)][p.at(k)]=qu;
double q2=p.value.zc()-qG.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qu)return;
zh Qg=mode==0?0:zE(p.qO[b]-p.qO[a],p.qO[d]-p.qO[b]);
if(mode&&p.value.qj+Qg>qk)return;
double q=q2+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qg*zm;
double val=q+QY*loss(u,v)-rent*(p.value.qj+Qg-Qj.value.qj);
if(val+.3*zr<=qn)return;
val+=.3*zr*z2();
if(val<=qn)return;
int zA=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zA=r;break;}
if(zA<num&&val<=top[zA].qL)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qj+Qg,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qy+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zA==num)num=min(num+1,Ql);
while(zA&&top[zA-1].qL<val){top[zA]=top[zA-1];zA--;}
top[zA]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Ql)qn=top[num-1].qL;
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
if(k)for(int v:outE[p.qH[k-1]]){
add(p.zA[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zA[v],false);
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
int i=p.zA[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zA[u]+1;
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
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QF.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QF.push_back({qT[p.who].r,p.qd,p.tax});
auto& row=QF.back().r;
row.apply(p.m,p.v);
double qL=p.v.zc()-p.tax-rent*(p.v.qj-Qj.value.qj);
if(qL>max(zR,qV-.16/n)){zR=qL;branch=row.qH;Qb=p.tax;}
}
if(qa.zc()>zx+1e-12)break;
qT.swap(QF);
}
}else
for(int t=0;t<Qx&&qz()<stop;t++){
zN qg{};
Sol q0;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double ze=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zN QW{};
double bias=.019/n;
auto qP=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qu||ban[y][q]==qu)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qH[b]]+qr[r.qH[c-1]][x]-qr[y][r.qH[b]]-qr[r.qH[c-1]][u];
zs X=r.qO[b]-r.qO[a],Y=r.qO[c]-r.qO[b],Z=r.qO[d]-r.qO[c];
zh dc=zE(X,Y+Z)+zE(Y,Z);
zh qj=r.value.qj+dc;
if(qj>r.Qm)return;
double qp=zy-zm*(dc+3*(max(0LL,qj-qk)-max(0LL,r.value.qj-qk)));
if(qp<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qu)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qu||ban[r.qH[c-1]][x]==qu)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zr*z2();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>ze){
third=qv;qv=ze;ze=ql;QW=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zf(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qk[i]==Zf)return;
Qk[i]=Zf;ze=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QB=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QB]){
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
if(ze>-1e8){
double merit=ze+min(bias,.23*(ze-qv+(close?0:ze-third)));
if(merit>high){
high=merit;qg=QW;q0=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zr);
}
}
};
++Zf;
int rad=narrow?17:close?7:zf(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zA[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zA[v]+1);if(!--cnt)break;}}
if(!qg.end)break;
for(int k:{qg.Q2,qg.Q7,qg.QM,qg.end})ban[r.at(k-1)][r.at(k)]=qu;
auto [a,b,c,d]=qg;
auto qy=[&](int k){return qq[r.at(k-1)][r.at(k)];};
zZ-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(qg,q0);
zZ+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.zc()>zx+1e-12){break;}
if(t>=1&&r.value.qj<=qk&&r.value.zc()-zZ>zR&&r.value.zc()-zZ>qV-.175/n){
zR=r.value.zc()-zZ;Qb=zZ;branch=r.qH;
}
if(r.value.zc()<zx-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zD(ans,r.qH,zf(2),stop);
bool win=qa.zc()>zx+1e-12;
if(win){zV=0;q7=max(6,q7-2);}
else if(++zV%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zR>qV?2:.28);
if(win||zV>=340){
if(zV>=340||touched.size()>30)reset();
zV=0;qx=ans;Qj=zM(ans);QE=zB(ans);qV=qa.zc()-QE;
}else if(zR+Qb>zx-.86/n&&zR>qV+drift*log(z2())){
qx=move(branch);qV=zR;QE=Qb;Qj=zM(qx);
}
if(zV&&zV%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qg=-1e9;
for(int x=0;x<25;x++){
int j=1+zf(n-1),u=qx[j-1],v=qx[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qg){qg=s;k=j;}
}
bump(k);
}
QE=zB(qx);qV=Qj.value.zc()-QE;
}
}
reset();
}
void search(){
if(QJ()){Qp=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qz()+.75,zJ*.35));
if(!qi) QD(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=hard-.02;
if(range>=n*95&&(qi||zo))qf=min(qf,qz()+.61);
if(qa.qj>qk) rescue(hard);
if(qa.qj>qk||qz()>=qf)return;
QS();
if(qi){
qS(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zo){
for(int t=0;t<3&&!Qp&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qS(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qp)return;
zM Ze(ans);
Ze.zX(min(qf,qz()+.14),16);
if(zo&&qi) zK(min(qf,qz()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zR=!qi&&z3<75*n;
qE Qi=q8;
if(!qi&&z5.qj<qk-qk/200){
for(int q6=0;q6<4&&qz()<qf*.13;++q6){
qE qc=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qc).qj>qk)continue;
zM zw(qc);
qS(qc);
zw.zX(min(qf,qz()+.023),5);
zD(ans,zw.qH,q6%2,min(qf,qz()+.012));
}
}
double QZ=qa.zc();
int zV=0;
for(int qo=0;qz()<qf;++qo){
if(qa.zc()>QZ+1e-8){QZ=qa.zc();zV=0;}
else ++zV;
if(zV>=5&&qz()>.94&&(n<=68||z3<=9*n))break;
bool qZ=!zo&&z5.qj>=qk-qk/200;
if(zR&&!qZ&&qz()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Ql=min(qo%3==0?620:470,148000/n);
qE zw=Qr(ans,w,Ql,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zw).qj<=qk){
zM tune(zw);
tune.zX(min(qf,qz()+.03),5);
}
}
if(!qi&&qz()<qf){
int w=qZ?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qZ?.25:.12)));
}
if(qZ&&!qi&&qz()<qf){
int qD=qo%3==0?14:qo%3==1?21:10;
int qA=min(520,106000/n);
Qr(qo%3==0?q8:ans,qD,qA,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qo&&!qi){
double qb=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qZ?10:2);
}
if(zo&&qi&&qo) zK(min(qf,qz()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qZ||qi||qo>4)){
qE qv=(!qZ&&!qi)?
bundles(q8,.1,zf(2)):qY(q8,zf(2),.6+z2()*2.);
Sol v=eval(qv);
if(v.qj<=qk){
qS(qv);
qc=move(qv);
} else if(qZ) qc=q8;
}
if(qo&&qi&&qo%3==1){
qE qv=matching(max(1,Q+qa.qe.qp),zo?0.:5.,.02*z2(),min(qf,qz()+.12));
if(eval(qv).qj<=qk){
qS(qv);
qc=move(qv);
}
}
zM work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qZ) slice*=.62;
if(qZ) slice*=.83;
if(qZ&&!qi) slice*=.45;
if(zR&&!qZ) slice*=.68;
double reserve=qi?0.:.10;
Zd(work,min(qf-reserve,qz()+slice),qo);
if(!qi&&qz()<qf){
double qb=min(qf,qz()+.050);
zD(ans,work.qH,qo&1,qb);
zD(ans,Qi,!(qo&1),qb);
zD(ans,old,qo&1,qb);
Qi=work.qH;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.zX(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qp&&!settled()&&qa.qj<=qk)Zj(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
