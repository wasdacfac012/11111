#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zj = long long;
using qB = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qy = 501;
constexpr zj INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zJ = 4.30;
double qu(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zn(int count){ return (uint64_t(rng())*count)>>32; }
double z3(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t qU=0,size=0;
int qb(){
if(qU==size){
size=fread(buffer,1,sizeof buffer,stdin);
qU=0;
if(!size)return -1;
}
return buffer[qU++];
}
zj qW(bool QM=false){
int c=qb();
while (c>=0&&c<=' ') c=qb();
zj value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qb();
}
if(!QM)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qb(); c>='0'&&c<='9'; c=qb(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zt;
struct Link{
int qp=0,zx=0;
Link operator+(Link b) const{ return{qp+b.qp,zx+b.zx}; }
Link operator-(Link b) const{ return{qp-b.qp,zx-b.zx}; }
};
struct zD{
zj zv=0,zN=0;
zD operator+(zD b) const{ return{zv+b.zv,zN+b.zN}; }
zD operator-(zD b) const{ return{zv-b.zv,zN-b.zN}; }
};
zj zR(zD a,zD b){ return b.zv*a.zN-a.zv*b.zN; }
int n,Q,Lo[qy],Hi[qy];
zj qj,zk;
double zr;
zD zp[qy];
Link zs[qy][qy];
qB pre[qy],zW[qy],topo;
bitset<qy> q5[qy],succs[qy];
bool qh=true,zq=true;
struct Sol{
zj qi=INF;
Link qe;
double zc() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zr - qe.zx*rho;
}
bool beats(const Sol& qt) const{
if(qi==INF)return false;
if(qi>qj||qt.qi>qj)return qi<qt.qi;
return zc()>qt.zc()+1e-13;
}
};
Sol qa,z6;
qB ans,q8;
bool readProblem(){
n=zt.qW();
if(n<1||n>=qy)return false;
zj Q4=zt.qW();
qj=zt.qW();
zr=1./qj;
for(int i=0;i<n;++i){
Q+=zt.qW(true);
zp[i]={zt.qW(),zt.qW()};
zk+=Q4*zp[i].zN+zt.qW()*zp[i].zv;
if(zR(zp[i],zp[0])) zq=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zs[i][j].qp=zt.qW(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zs[i][j].zx=zt.qW(true);
int m=zt.qW();
qh=(m==0);
while (m--){
int u=zt.qW()-1,v=zt.qW()-1;
zW[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qS(n);
for(int u=0;u<n;++u){
Lo[u]=zt.qW()-1;
Hi[u]=zt.qW()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qS[u]=pre[u].size();
if(!qS[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q5[u].count()));
for(int v:zW[u]){
q5[v]|=q5[u];
q5[v].set(u);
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
Sol eval(const qB& qd){
if(int(qd.size())!=n)return{};
Sol value{zk,{}};
zj context=0;
bitset<qy> Qh;
int za=n;
for(int k=0;k<n;++k){
int u=qd[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zp[u].zN;
context+=zp[u].zv;
value.qe=value.qe+zs[za][u];
za=u;
}
return value;
}
void qT(const qB& qd){
Sol v=eval(qd);
if(v.qi<z6.qi){
z6=v;
q8=qd;
}
if(v.beats(qa)){
qa=v;
ans=qd;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qv(n),q7(all+1);
vector<zj> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q7[qC]=q7[qC&(qC-1)]+zp[__builtin_ctz(qC)].zv;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qv[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q7[qC]*zp[u].zN);
}
}
qB ze;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qb=qC|(1<<u);
if(!(qK[u]&~qC)&&tail[qC]==tail[qb]+q7[qC]*zp[u].zN){
ze.push_back(u);
qC=qb;
break;
}
}
}
qT(ze);
if(n>11)return false;
ze.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z5,Sol cur,int qV)->void{
if((++calls&4095)==0&&qu()>zJ*.55) done=false;
if(!done)return;
if(z5==all){
if(cur.beats(qa)) qT(ze);
return;
}
for(int s=qv[ze.size()]&~z5;s;s&=s-1){
int u=__builtin_ctz(s),qb=z5|(1<<u);
zj qi=cur.qi+q7[z5]*zp[u].zN;
if(qK[u]&~z5||qi+tail[qb]>qj)continue;
ze.push_back(u);
visit(visit,qb,{qi,cur.qe+zs[qV][u]},u);
ze.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zk,{}},n);
return done;
}
qB qY(const qB& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QE(n),qS(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qS[u]=(qg?zW[u]:pre[u]).size();
}
for(int i=0,zC=0;i<n;++i){
zC+=QE[i];
QE[i]=i+1-zC;
}
qB result;
int za=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qS[u]||rel[u]>i||Qc[u]>bound)continue;
Link zQ=qg?zs[u][za]:zs[za][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qp/qm-rho*zQ.zx)+.04*z3());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qS[pick]=-1;
for(int v:(qg?pre[pick]:zW[pick])) --qS[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
za=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qB cover(bool qg=false){
qB qs(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qz)->bool{
for(int v:(qg?pre[u]:zW[u])) if(Qb[v]!=qz){
Qb[v]=qz;
if(qs[v]<0||self(self,qs[v],qz)){
qs[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qs;
}
qB contract(qB qs,bool qg,bool& unique){
vector<zD> size(zp,zp+n);
vector<qB> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qB qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zj zB=u<0?0:zR(size[u],size[v]);
if(u<0||(qg?zB>0:zB<0)){
u=v;
tie=false;
} else if(!zB) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qX:q9[qs[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qX.begin(),qX.end());
return qX;
}
void Qp(const qB& a,const qB& b,double qI,int Qt){
if(a.empty()||b.empty()||qu()>=qI)return;
const qB* zh[2]={&a,&b};
int QR[qy],where[qy],qK[qy]={};
int count[2]={int(a.size()),int(b.size())};
zj zv[2][qy]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zh[s])[j];
QR[u]=s;
where[u]=j;
zv[s][j+1]=zv[s][j]+zp[u].zv;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zC=(count[0]+1)*stride;
struct Step{ zj qJ; int u,to; };
struct Cell{
zj low=INF;
Step move[2];
int qS=0;
};
vector<Cell> grid(zC);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zz=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zh[s])[index],to=at+(s?1:stride);
if(zz<Lo[u]||zz>Hi[u]||qK[u]>zz-index||grid[to].low==INF)continue;
zj qr=zp[u].zN*(zv[0][i]+zv[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qS++]={qr,u,to};
}
for(int k=0;k<state.qS;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zj Qu=qj-zk-grid[0].low;
qB qd;
for(int at=0;at!=zC-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qd.push_back(move.u);
at=move.to;
}
qT(qd);
if(Qu<0)return;
vector<array<double,2>> value(zC);
double zI=1,low=1,high=0;
for(int it=0;it<Qt&&qu()<qI;++it){
double qm=max(1,Q+qa.qe.qp);
auto zQ=[&](int u,int v){ return zs[u][v].qp/qm-zs[u][v].zx*rho; };
for(int at=zC-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qS;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qS ? -1e100:0.;
for(int h=0;h<zd.qS;++h)
future=max(future,zQ(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qJ*zr;
}
}
int za=n;
zj qN=Qu;
qd.clear();
bool constrained=false;
for(int at=0;at!=zC-1;){
auto& cell=grid[at];
int k=0;
if(cell.qS==2){
k=value[at][1]+zQ(za,cell.move[1].u)>value[at][0]+zQ(za,cell.move[0].u);
if(cell.move[k].qJ>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qJ;
za=x.u;
qd.push_back(za);
at=x.to;
}
qT(qd);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qp==qm)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qB zo,const qB& qb){
int a[3][qy],l[3]={},id[qy],at[qy],need[qy][3]={};
zj sum[3][qy]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qb[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zp[u].zv;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zN=1;
for(int pass=0;pass<9&&qu()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qu()>zJ*.65)return false;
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
Link e=zs[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zx*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zp[u].zv)*zp[u].zN*zr*zN;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qB q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qT(q);
if(r.qi>qj){zN*=10;continue;}
if(zN>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qL[2][qy],QW=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double za){
double QY[2][qy]={};
for(int h=0;h<Qt&&qu()<za;h++){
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
memcpy(qL,QY,sizeof QY);
}
void braid(qB zo,const qB& qb,int qA,double zN,double qc,bool rev,double Q2){
int m=zo.size();
if(m<2||m>96||qu()>=qc)return;
int nx[qy],id[qy],Qc[qy],Qn[qy],Qs[qy]={};
qB zh[96];
zD suf[qy];
for(int i=0;i<m;i++){
auto& l=zh[i];
for(int u=zo[i];u>=0;u=qb[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int za=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=za;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zD a=zp[u];if(rev)swap(a.zN,a.zv);
suf[u]=suf[za]+a;Qs[u]=Qs[za]+1;za=u;
}
}
static zj D[qy][qy],qJ[qy][qy];
static double link[qy][qy];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zj zg=zk;
for(int i=0;i<m;i++)for(int u:zh[i]){
zg+=(suf[u].zv-suf[nx[u]].zv)*suf[nx[u]].zN;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q5[x])[y]||Qn[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zv-suf[nx[x]].zv)*suf[y].zN;
};
zj x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zg+=D[zh[i][0]][zh[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zs[v][u]:zs[u][v];
link[u][v]=e.qp/qm-e.zx*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?q5[j][i]:q5[i][j])||Qn[i]+1>Qc[j]||Qn[j]>Qc[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qy][qy],Z[qy][qy],P[qy][qy];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zr*n*zN;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q5[p])[q]||Qn[p]+1>Qc[q]||Qn[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qV,za;zj qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qV,u;};
vector<Record> hist;hist.reserve(2*qA*n);
State first{};first.alt=nil;first.top={0,-1,n,zg};
for(int i=0;i<m;i++)first.Qy[i]=zh[i][0];
vector<State> qG(1,first),zS;
int size=1;while(size<2*m*qA)size*=2;
vector<int> qz(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qA);
uint64_t QN[qy],zy=67438199;
for(int i=0;i<n;i++){zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;QN[i]=zy;}
double Zd=zN*zr;
double bias[qy];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qu()>qc)return;
buf.clear();
for(int s=0;s<int(qG.size());s++){
const auto& p=qG[s];auto a=p.Qy;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qf!=-1||Qc[a[i]]<k){Qf=-2;break;}
Qf=i;
}
if(Qf==-2)continue;
for(int i=Qf<0?0:Qf;i<(Qf<0?m:Qf+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?zW[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zj c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.za][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.za][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qV,u,q.qr+c};
uint64_t key=p.key^QN[u];
int h=key&(size-1);
while(qz[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;who[h]=buf.size();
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
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qG[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qV,e->za});e->qV=hist.size()-1;
}
}
qG.swap(zS);
}
for(auto e:{qG[0].top,qG[0].alt})if(e.val>-1e80){
qB qd;
for(int k=e.qV;k>=0;k=hist[k].qV)qd.push_back(hist[k].u);
if(!rev)reverse(qd.begin(),qd.end());
qT(qd);
}
}
bool QH(){
qB ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qT(qY(ql,false,0));
qT(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qB qs=cover();
qB qb(n,-1),zo;
for(int u=0;u<n;++u){
if(qs[u]<0) zo.push_back(u);
else qb[qs[u]]=u;
}
if(zo.size()==1)return qa.qi<=qj;
if(zo.size()==3&&weave(zo,qb))return true;
int z4=0;
for(int u=0;u<n;u++)z4+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z4>60*n){
int m=zo.size();
int qA=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qu()<1.6;z++){
braid(zo,qb,z?qA:qA/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qB zh[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qb[u]) zh[s].push_back(u);
Qp(zh[0],zh[1],min(zJ*.65,qu()+.25),22);
}
if(zq)return false;
qB z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qu()<zJ*.25;++mode){
bool back=mode%2;
qB forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?zW[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qB qd=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qd[i]]=i;
Sol v=eval(qd);
qT(qd);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qT(qY(qd,back,0));
qT(qY(qd,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zR(zp[x],zp[y])>0;});
qT(qY(ql,false,0));
qT(qY(ql,true,0));
return false;
}
bool Qm=false;
qB matching(double qm,double zN,double noise,double qc,const vector<qB>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qB& qb){
qB qd;
qd.reserve(n);
for(int u=qb[m-1];u!=m-1;u=qb[u]){
if(!q4) qd.push_back(u);
else qd.insert(qd.end(),pieces[u].begin(),pieces[u].end());
}
return qd;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q4){
Link e=zs[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zx-e.qp/qm;
continue;
}
double w=rho*zs[u][v].zx-zs[u][v].qp/qm;
if(u<n&&v<n){
if(q5[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zN*max(0LL,-zR(zp[u],zp[v]))*zr;
}
qr(u,v)=w+noise*z3()/n;
}
vector<int> zV(m,-1),qb(m,-1),qV(m);
vector<double> zl(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zw=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zG=-1;
double QJ=0;
while (u!=-1){
double zg=u==QG?0:QJ-qr(u,qb[u])+zl[qb[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zg+qr(u,j)-zl[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qV[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zV[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zw+1e-12)return false;
QJ=qE[v];
done[v]=1;
zG=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zl[j]+=qE[j]-QJ;
while (zG>=0){
u=qV[zG];
zV[zG]=u;
swap(qb[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qu()>=qc)return{};
if(!augment(row))return{};
}
if(zq&&zN==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q4) for(auto& qd:pieces) for(int i=1;i<int(qd.size());++i){
Link e=zs[qd[i-1]][qd[i]];
internal+=rho*e.zx-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qu()>=qc||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qb[i]);
double Q1=log(qm)-1.+Q/qm-sum-z6.qi*zr;
if(Q1<=qa.zc()+1e-12)return;
vector<int> cycle;
bitset<qy> Qh;
for(int i=0;i<m;++i) if(!Qh[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qh[u];u=qb[u]){
Qh.set(u);
++size;
if(!locked[qb[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qT(expand(qb));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qb,oldOwner=zV;
auto oldPotential=zl;
int QM=0;
for(int u:cycle){
if(qu()>=qc||explored>40000){complete=false;break;}
int v=qb[u];
qb[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zw=qr(u,v)-zl[v]+Q1-qa.zc();
if(augment(u,zw)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qb=oldNext;
zV=oldOwner;
zl=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qb[cycle[k]]]=0;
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
vector<int> z7(m,-1);
int zm=0;
for(int i=0;i<m;++i) if(z7[i]<0){
for(int j=i;z7[j]<0;j=qb[j]) z7[j]=zm;
++zm;
}
priority_queue<Join> Q3;
auto qR=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qb[u],y=qb[v];
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zm>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qR(u,v);
while (zm>1){
if(qu()>=qc||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z7[u]==z7[v]||qb[u]!=x||qb[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qb[u],qb[v]);
--zm;
for(int i=0;i<m;++i){ qR(u,i);qR(v,i); }
}
return expand(qb);
}
void zK(double qc){
if(n<12)return;
vector<double> z8(n);
qB cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qu()<qc;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zn(min(n,120)));
int center=zn(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zs[u][v].qp/qm-rho*zs[u][v].zx);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z3();
switch (iter%4){
case 0: z+=3.*zQ(u,v);break;
case 1: z-=2.*max({zQ(u,pivot),zQ(pivot,u),zQ(v,pivot),zQ(pivot,v)});break;
case 2: z+=zQ(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z8[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z8[a]<z8[b];});
bitset<qy> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qB> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qT(matching(qm,0.,0.,min(qc,qu()+.014),QO));
}
}
struct Node{
zj zv,zZ;
int begin,end;
};
struct Edge{
int u,to;
zj qJ;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.zc()+1e-11;
}
void qZ(vector<Node>& qP,vector<Edge>& qe,double qc,bool qO=false,bool full=false){
auto QL=[&](const qB& ze,zj=INF){
if(qO) qT(qB(ze.rbegin(),ze.rend()));
else qT(ze);
};
int end=qP.size()-1;
qP[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qF=qP[i];
int qT=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(qP[x.to].zZ==INF)continue;
x.qJ+=qP[x.to].zZ;
qF.zZ=min(qF.zZ,x.qJ);
qe[qT++]=x;
}
qF.end=qT;
for(int j=qF.begin;j<qF.end;++j) qe[j].qJ-=qF.zZ;
}
if(qP[0].zZ>=INF)return;
const zj Qj=qj-zk-qP[0].zZ;
qB qd;
qd.reserve(n);
for(int i=0;i!=end;){
int e=qP[i].begin;
while (qe[e].qJ) ++e;
qd.push_back(qe[e].u);
i=qe[e].to;
}
QL(qd,qj-Qj);
if(Qj<0)return;
vector<zj> QF(qP.size(),INF);
QF[0]=0;
int z5=0;
for(int i=0;i<end;++i){
auto& qF=qP[i];
int begin=qF.begin;
qF.begin=z5;
if(QF[i]<=Qj) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zj qr=QF[i]+x.qJ;
if(qr>Qj)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z5++]=x;
}
qF.end=z5;
}
qe.resize(z5);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zj lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zF=[&](int u,int v){
if(qO) swap(u,v);
return zs[u][v].qp/qm-rho*zs[u][v].zx;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qu()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qu()>=qc)return;
const auto& qF=qP[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=qP[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zF(x.u,qe[p].u));
x.value=qk-lambda*zr*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zj zP=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qF=qP[i];
int Ql=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zP+=x.qJ;
qp+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zj left=Qj;
qd.clear();
int za=n;
for(int i=0;i!=end;){
const Node& qF=qP[i];
int Ql=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(za,qe[p].u);
if(d>qk&&qe[p].qJ<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qd.push_back(x.u);
left-=x.qJ;
za=x.u;
i=x.to;
}
QL(qd,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zr*(double(Qj)-qj-lambda*zP+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Qj&&(lambda==1||zP==Qj) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Qj){
lo=lambda; lowGain=qp; lowCost=zP;
} else{
hi=lambda; highGain=qp; highCost=zP;
if(lambda==1||zP==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qu()>=qc||Qj==0||qm<=1)return;
const double qU=log(qm)-1.+Q/qm-(qj-Qj)*zr;
double zG=qa.zc()-qU;
struct Label{ double zF; zj money; int qb; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qd.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qV,zj cash,double qM)->void{
if((++calls&2047)==0&&(qu()>=qc||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qM>zG+1e-12){
QL(qd);
zG=qa.zc()-qU;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qP[qF].begin;p<qP[qF].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zF(qV,x.u)+x.value;
if(qM+value+(lambda-1)*cash*zr<=zG+1e-12)continue;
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
zj rest=cash-x.qJ;
double zH=qM+zF(qV,x.u)-x.qJ*zr;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zF>=zH){dominated=true;break;}
if(z.money<=rest&&z.zF<=zH) *link=z.qb;
else link=&z.qb;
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
void QA(double qc){
using Set=bitset<qy>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qA=0;
for(int u=0;u<n;++u) qA+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qA);
}
if(peak>32&&n>20){
qB qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z5; uint64_t key; };
uint64_t hashes[qy];
uint64_t zy=913187;
for(int u=0;u<n;++u){
zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;
hashes[u]=zy;
}
vector<Prefix> qG(1),zS;
vector<Node> qP(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qz(65536,-1);
int zg=0;
for(int k=0;k<n;++k){
qB qN;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QS=qP.size();
for(const auto& p:qG){
if((zg&255)==0&&(qu()>qc||qe.size()>680000||qP.size()>240000))return;
qP[zg].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z5[qN[j]]){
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
while (qz[h]==k&&zS[table[h]].z5!=add) h=(h+1)&65535;
if(qz[h]!=k){
if(zS.size()>=25000)return;
qz[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
qP.push_back({qP[zg].zv+zp[u].zv,INF,0,0});
}
qe.push_back({u,QS+table[h],qP[zg].zv*zp[u].zN,0});
}
qP[zg].end=int(qe.size());
++zg;
}
if(zS.empty())return;
qG.swap(zS);
}
if(qu()<qc&&qG.size()==1) qZ(qP,qe,qc,false,true);
}
struct zO{
int Q0,Q5,QK,end;
};
struct zM{
qB qH;
int zz[qy];
zD zi[qy];
Sol value;
double qx=0;
zj Qj;
explicit zM(qB ze):qH(move(ze)),value(eval(qH)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zz[u]=k;
zi[k+1]=zi[k]+zp[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q7(zO m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:zW[u]) if(zz[v]>=b&&zz[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zz[v]>=b&&zz[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qH[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qH[k]])return false;
}
return true;
}
double test(zO m,double qn,Sol& q1,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zj Qe=0;
if(!zq){
zD left=zi[b]-zi[a],middle=zi[c]-zi[b],right=zi[d]-zi[c];
Qe=zR(left,middle+right)+zR(middle,right);
}
zj qi=value.qi+Qe;
if(qi>Qj)return qn;
int Qy=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zB=zs[Qy][u]+zs[y][tail]-zs[Qy][x]-zs[v][tail];
if(b==c) zB=zB+zs[v][x]-zs[y][u];
else{
int f=qH[b],l=qH[c-1];
zB=zB+zs[v][f]+zs[l][x]-zs[y][f]-zs[l][u];
}
double charge=Qe*zr+rho*zB.zx;
if(qi>qj||value.qi>qj)
charge+=qx*zr*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zg=Q+value.qe.qp;
double gainChange=0;
if(zB.qp){
if(zg>0&&zg+zB.qp>0){
double r=double(zB.qp)/zg;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zB.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
q1={qi,value.qe+zB};
return deltaScore;
}
void apply(zO m,Sol q1){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q1;
if(value.beats(qa)||value.qi<z6.qi) qT(qH);
}
void z0(double qc,int sweeps){
Qj=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qB anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qu()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zn(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qu()>=qc)return;
double qn=1e-13;
Sol q1;
zO qk{};
auto consider=[&](zO m){
Sol zH;
double d=test(m,qn,zH);
if(d>qn){
qn=d;
qk=m;
q1=zH;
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
apply(qk,q1);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qy],inE[qy];
void QQ(){
int z4=0;for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
pr=z4>=70*n&&n>50&&qu()<1.14;
if(pr&&!zq&&qj>=z6.qi&&qj-z6.qi<=qj/82)
QW=clamp(.047*qj/(qj-z6.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qB s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zR(zp[i],zp[j])>0;});
int loc[qy];
zD cum[qy];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zp[s[i]];}
static float ql[qy][qy];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zs[i][j].zx-zs[i][j].qp/qm;
if(!zq){
zD p=zp[i]+zp[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zR(zp[s[k]],p)>0) l=k+1;
else h=k;
}
zj d=zR(zp[s[a]],cum[l]-cum[a+1])+zR(cum[b]-cum[l],zp[s[b]]);
if(loc[i]>loc[j])d+=zR(zp[j],zp[i]);
z+=d*zr*.95*QW;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any()?0.:-double(ql[i][j]);},zq?.34:.64,15,qu()+.062);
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
zO propose(const zM& qd){
int i=zn(n),j=0;
unsigned kind=zn(16);
if(kind<8){
int u=qd.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zn(wanted.size()),zn(wanted.size()));
j=qd.zz[wanted[z8]];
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
int z4=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zn(min(z4/2,8));
int right=zn(2)?left:1+zn(min(z4-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zn(min(z4-1,12));
int k=zn(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zM& r,double temp){
int i=zn(n);
int len=1;
if(zn(3)) len+=zn(min(n-i,zn(3)?4:14));
int e=i+len;
const qB& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zz[p]<i) lo=max(lo,r.zz[p]+1);
for(int s:zW[u]) if(r.zz[s]>=e) hi=min(hi,r.zz[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zQ=[&](int a,int b){
return zs[a][b].qp*slope-zs[a][b].zx*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zD load=r.zi[e]-r.zi[i];
double zb[qy];
zj spare=r.Qj-r.value.qi;
zb[i]=insert(r.at(i-1),r.at(e));
double qk=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zj qr=zR(r.zi[i]-r.zi[j],load);
zb[j]=qr<=spare?insert(r.at(j-1),u)-qr*zr:-1e80;
qk=max(qk,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zj qr=zR(load,r.zi[j+len]-r.zi[e]);
zb[j]=qr<=spare?insert(u,r.at(j+len))-qr*zr:-1e80;
qk=max(qk,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qk) sum+=exp((zb[j]-qk)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z3()*sum)-zb;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol q1;
if(r.test(m,-1e50,q1,true)>-1e50) r.apply(m,q1);
}
void zE(qB a,qB b,bool qg,double qc){
if(a==b||qu()>=qc)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qy],ib[qy];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qG(1,{0,0}),qb;
vector<Node> qP;
vector<Edge> qe;
qP.reserve(12*n);
qe.reserve(20*n);
qP.push_back({0,INF,0,0});
int index[qy]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qu()>=qc)return;
int qU=qP.size();
qb.clear();
for(auto Q6:qG){
int x=Q6.x,y=Q6.y;
qP[at].begin=int(qe.size());
auto extend=[&](int u){
int zz=qg?n-1-k:k;
if(zz<Lo[u]||zz>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zD q6=zp[u];
if(qg) swap(q6.zv,q6.zN);
if(index[i]<qU){
index[i]=int(qP.size());
qP.push_back({qP[at].zv+q6.zv,INF,0,0});
qb.push_back({i,j});
}
qe.push_back({u,index[i],qP[at].zv*q6.zN,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qP[at++].end=int(qe.size());
}
if(qb.empty())return;
qG.swap(qb);
}
qZ(qP,qe,qc,qg);
}
void bridge(zM& r,double temp){
int k=zn(n),u=r.qH[k];
bool qg=zn(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zn(adj.size()),zn(adj.size()))],j=r.zz[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO qk{};
Sol pick;
double zJ=temp*log(z3());
auto qR=[&](zO m){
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
if(qk.end) r.apply(qk,pick);
}
void Za(zM& qX,double qc,int qo){
double begin=qu();
if(qc<=begin)return;
bool q0=!zq&&z6.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zq&&qh) heat*=.48;
if(!zq&&qh&&!qo) heat=.094/n;
if(!q0&&!zq&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qB checkpoint=qX.qH;
qX.Qj=q0&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qu()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((q0||zq?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!q0){
qB qa=ans;
zE(qa,qX.qH,qo&1,min(qc,qu()+.006));
zE(checkpoint,qX.qH,!(qo&1),min(qc,qu()+.006));
checkpoint=qX.qH;
nextJoin+=.16;
}
qX.qx=5+200*t*t*t;
if(t>.83&&qX.value.qi>qj) qX=zM(ans);
if(t>.83) qX.Qj=qj;
if(!q0&&!zq){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qX,temp*.92);
}
for(int q6=0,zC=q0||zq?1024:448;q6<zC;++q6){
zO move=propose(qX);
if(!move.end)continue;
Sol q1;
double zw=temp*log(z3());
if(qX.test(move,zw,q1)>zw) qX.apply(move,q1);
}
}
}
qB Qo(qB ref,int qD,int qA,bool qO,double zN,
double bias,double qc,bool zU=false){
using zL=uint64_t;
if(qu()>=qc||int(ref.size())!=n)return{};
if(qO) reverse(ref.begin(),ref.end());
int loc[qy],rel[qy],Qc[qy];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qO?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qD,qO?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qO?zs[v][u]:zs[u][v];
return n*(e.qp/qm-rho*e.zx);
};
double row[qy]={},col[qy]={};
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
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qO?q5[v][u]:q5[u][v]))continue;
double z=worth(u,v)-((q6&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q6&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Ze{int u,zf;};
struct End{double qM;int u,zf;};
struct Group{zL qC;End qk,qt;};
vector<Ze> history;
history.reserve(2*qA*n);
vector<Group> qw,qb;
const End empty{-1e80,n,-1};
qw.push_back({(zL(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qA*(4*qD+8)) size*=2;
vector<int> QZ(size,-1),qz(size,-1);
vector<zL> keys(size);
qb.reserve(qA*(qD+2));
vector<Node> qP;
vector<Edge> qe;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zX;
int Qd=0;
if(zU){
qP.reserve(n*qA+1);
qP.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qA*4));
list.reserve(qA*(qD+2));
zX.resize(qA*(qD+2)+1);
}
const double Zd=(qO?-1.:1.)*n*zN*zr;
for(int k=0;k<n;++k){
if((k&3)==0&&qu()>=qc)return{};
int left=k-qD,right=min(n-1,k+qD);
zL need[64]={},qI[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
qI[max(0,Qc[u]-k)]|=zL(1)<<p;
for(int a:(qO?zW[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) qI[d]|=qI[d-1];
qb.clear();
list.clear();
for(const Group& g:qw){
zL z2=full&~g.qC;
zL qv=z2&released;
if(!(g.qC&1)) qv&=1;
for(int d=0;d<qD&&qv;++d){
zL Qk=z2&qI[d];
if(__builtin_popcountll(Qk)>=d+1){qv&=Qk;break;}
}
if(!qv)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qt.u*(n+1)];
zD crossed;
while (qv){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zL bit=zL(1)<<p;
z2^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qC)){
double s=g.qk.qM+a[u],t=g.qt.qM+b[u];
double value=max(s,t)-Zd*zR(crossed,zp[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zf:g.qt.zf};
zL zd=(g.qC|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&qb[QZ[h]].qC!=zd) h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;
keys[h]=zd;
QZ[h]=int(qb.size());
qb.push_back({zd,end,empty});
} else{
auto& e=qb[QZ[h]];
if(end.qM>e.qk.qM){e.qt=e.qk;e.qk=end;}
else if(end.qM>e.qt.qM) e.qt=end;
}
if(zU) list.push_back({Qd+int(&g-qw.data()),u,QZ[h]});
}
}
crossed=crossed+zp[u];
}
}
if(qb.empty())return{};
if(int(qb.size())>qA){
nth_element(qb.begin(),qb.begin()+qA,qb.end(),
[](const Group& a,const Group& b){return a.qk.qM>b.qk.qM;});
if(zU){
zL q2=(zL(1)<<qD)-1;
for(int i=qA;i<int(qb.size());++i) if(qb[i].qC==q2){
swap(qb[i],qb[qA-1]);
break;
}
}
qb.resize(qA);
}
if(zU){
int qU=qP.size();
qP.resize(qU+qb.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qb.size());++i){
zL key=qb[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qz[h]!=k)return{};
zX[QZ[h]]=qU+i;
}
int it=0;
for(int j=Qd;j<qU;++j){
Node& qF=qP[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.zd];
if(to<0)continue;
int u=x.u;
zD q6=zp[u];
if(qO) swap(q6.zv,q6.zN);
qP[to].zv=qF.zv+q6.zv;
qe.push_back({u,to,qF.zv*q6.zN,0});
}
qF.end=qe.size();
}
Qd=qU;
if(qe.size()>850000)return{};
}
for(auto& g:qb){
auto save=[&](End& e){
history.push_back({e.u,e.zf});
e.zf=int(history.size())-1;
};
save(g.qk);
if(g.qt.qM>-1e75) save(g.qt);
}
qw.swap(qb);
}
qB qd;
for(int i=qw[0].qk.zf;i>=0;i=history[i].zf) qd.push_back(history[i].u);
if(!qO) reverse(qd.begin(),qd.end());
qT(qd);
if(zU&&qu()<qc) qZ(qP,qe,qc,qO);
return qd;
}
void bandSearch(qB zg,int w,double qc){
if(qu()>=qc||zg.empty())return;
vector<Node> qP;
vector<Edge> qe;
qP.reserve(65536);
qe.reserve(230000);
qP.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qb;
vector<int> lookup(1<<(2*w),-1);
int where[qy],qK[qy];
for(int k=0;k<n;++k) where[zg[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qu()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zg[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qK[j-left]=qC;
}
int nextLayer=qP.size();
qb.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zg[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
qP[id].begin=qe.size();
zj zv=qP[id].zv;
unsigned q3=(qC&1)?qv&~qC:qv&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qK[j]&~qC)continue;
int u=zg[left+j],zd=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=qP.size();
qP.push_back({zv+zp[u].zv,INF,0,0});
qb.push_back(zd);
}
qe.push_back({u,lookup[zd],zv*zp[u].zN,0});
}
qP[id].end=qe.size();
}
masks.swap(qb);
if(qe.size()>800000||masks.empty())return;
}
qZ(qP,qe,qc);
}
void remix(const qB& qd,double qc,int Qt){
qB zh[2];
int run=1+zn(6),QR=0;
for(int u:qd){
if(!zn(run)) QR^=1;
zh[QR].push_back(u);
}
Qp(zh[0],zh[1],qc,Qt);
}
void rescue(double qc){
for(int k=0;k<90&&qu()<qc&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qP=back?pre:zW;
for(int u:topo){
auto& qe=qP[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zn(i+1)]);
}
qB qd=contract(cover(back),back,unique);
qT(qd);
if(qa.qi>qj) qT(qY(qd,back,0));
}
for(int it=0;qa.qi>qj&&qu()<qc;++it){
if(!q8.empty()){
zM work(q8);
work.z0(min(qc,qu()+.08),12);
if(qa.qi>qj) bandSearch(q8,4,qc);
if(qa.qi>qj&&qu()<qc)
Qo(q8,14+it%3*5,160,it%2,1e11,0.,min(qc,qu()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qu()<qc;++t) remix(q8,qc,0);
}
if(qa.qi<=qj)return;
qB qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?zW[u]:pre[u];
if(!q3.empty()) qs[u]=q3[zn(q3.size())];
}
qB qd=contract(qs,back,unique);
qT(qd);
for(int dir=0;dir<2;++dir){
qB q1=qY(qd,dir,0);
qT(q1);
if(qa.qi<=qj)return;
if(!q1.empty()&&qu()<qc){
zM repair(q1);
repair.z0(min(qc,qu()+.04),8);
}
}
}
}
qB bundles(const qB& q2,double jitter,bool inverse){
struct Block{
qB qd;
int rel,Qc;
double center;
bitset<qy> in,qV,qb;
};
vector<Block> q9(n);
int zV[qy],Qq[qy];
for(int k=0;k<n;++k){
int u=q2[k];
zV[u]=u;
Qq[u]=k;
auto& b=q9[u];
b.qd={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qV=q5[u]; b.qb=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zs[u][v].qp/max(1.,Q+88000.*(n-1))-zs[u][v].zx*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qM=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zB=qM-.5*(row+col);
double zI=zB+.27*qM+jitter*(z3()-.5);
zI-=.12*abs(Qq[u]-Qq[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qd.size(),sz=len+y.qd.size();
if(sz>30||x.qd.back()!=u||y.qd.front()!=v||(x.qV&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qV|y.qV)&~all;
auto zW=(x.qb|y.qb)&~all;
if((pre&zW).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(zW.count())});
if(lo>hi)continue;
for(int z:y.qd) zV[z]=a;
x.qd.insert(x.qd.end(),y.qd.begin(),y.qd.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qV=pre;x.qb=zW;
x.center+=y.center;
y.qd.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qd.empty())continue;
double k=b.center/b.qd.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qd.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qB hint;
for(auto [t,a]:sorted){
auto& qd=q9[a].qd;
hint.insert(hint.end(),qd.begin(),qd.end());
}
return qY(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qu()>=stop)return;
double begin=qu();
int tries=0;
static int ban[qy][qy];
static int qz=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qy]={},in[qy]={};
auto w=[&](int u,int v){
Link z=zs[u][v];return z.qp*denom-z.zx*rho;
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
int Qh[qy]={},Zc=0;
qB qw=ans;
double qV=qa.zc();
static float qr[qy][qy];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qy][qy];
vector<pair<int,int>> touched;
auto zC=[&](const qB& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qw[k-1],v=qw[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zY=0,q7=6;
zM QD(ans);
double QB=0;
while(qu()<stop){
double rent=0;
if(QW>1){
qV=QD.value.zc()-QB;
rent=(QW-1)*zr*clamp(6.2*(stop-qu())/(stop-begin)-.54,0.,1.);
}
zM r=QD;
double z1=QB,Qa=0;
qB branch;
double zT=-1e90;
double zA=qa.zc();
++tries;++qz;
int op=0;
double ticket=z3()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zn(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zn(2);
double zu=qm*(.3+z3())*(1.25-.82*(qu()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zn(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zz[list[zn(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zn(n+1-l);
if(zn(2))cut+=l;
}
for(int z=op==1?2+zn(14):0;z>0;--z){
int k=1+zn(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qx=3;
if(n>=40&&tries%243==39&&qu()+.05<stop){
auto roam=[&](double qI){
int w=zn(3)?2:3,cnt=w==2?3:2;
bool rev=zn(2);
qB q2=qw,core,pool;
if(rev)reverse(q2.begin(),q2.end());
int ze[qy],freeId[qy];
fill_n(freeId,n,-1);
for(int t=0;t<cnt;t++){
int pick=-1;
double qk=-1e90;
for(int j=0;j<22;j++){
int i=j==0&&t==0?min(n-1,cut):zn(n);
int u=qw[i];
if(freeId[u]>=0)continue;
double z=loss(r.at(i-1),u)+loss(u,r.at(i+1))+.22/n*z3();
if(z>qk)qk=z,pick=u;
}
if(pick<0)return;
freeId[pick]=t;pool.push_back(pick);
}
for(int u:q2)if(freeId[u]<0){ze[u]=core.size();core.push_back(u);}
int m=core.size(),all=(1<<(2*w))-1;
qB qG={(1<<w)-1},qb;
vector<Node> qP={{0,INF,0,0}};
vector<Edge> qe;
qP.reserve(n*80+1);qe.reserve(n*320);
int zz=0;qB table(1<<(2*w+cnt),-1);
for(int k=0;k<n;k++){
if(k%8==0&&qu()>=qI)return;
qb.clear();int qU=qP.size();
for(int key:qG){
int perm=key>>(2*w),bits=key&all,p=k-__builtin_popcount(unsigned(perm)),l=p-w;
qP[zz].begin=qe.size();
auto push=[&](int u,int id){
int t=rev?n-1-k:k;
if(t<Lo[u]||t>Hi[u])return;
for(int v:(rev?zW[u]:pre[u])){
if(freeId[v]>=0){
if(!(perm>>freeId[v]&1))return;
}else{
int x=ze[v]-l;
if(x>=0&&(x>=2*w||!(bits>>x&1)))return;
}
}
if(table[id]<qU){
table[id]=qP.size();
qb.push_back(id);
qP.push_back({qP[zz].zv+(rev?zp[u].zN:zp[u].zv),INF,0,0});
}
qe.push_back({u,table[id],qP[zz].zv*(rev?zp[u].zv:zp[u].zN),0});
};
for(int j=0;j<cnt;j++)if(!(perm>>j&1))push(pool[j],key|(1<<(2*w+j)));
if(p<m){
for(int x=0;x<=2*w&&l+x<m;x++){
if(!(bits>>x&1)&&l+x>=0)push(core[l+x],(perm<<(2*w))|((bits|(1<<x))>>1));
if(!(bits&1))break;
}
}
qP[zz].end=qe.size();zz++;
}
if(qb.empty())return;
qG.swap(qb);
}
if(qG.size()==1&&qu()<qI){
double save=marginal;
qZ(qP,qe,qI,rev);
marginal=save;
}
};
roam(min(stop,qu()+.042));
}
if(QW>1||(!narrow&&zn(8))){
struct Q9{
zM r;
int Qk;
double qx;
};
struct Pick{
zO m;Sol v;
int qb,who,u,vv;
double qM,tax;
};
vector<Q9> qG,QC;
qG.reserve(10);QC.reserve(10);
qG.push_back({QD,cut,QB});
double QV=.81+.14*z3();
int Qi=4+zn(4);
static int Qb[qy][qy];
for(int z=0;z<min(Qv,17)&&qu()<stop;z++){
Pick top[10];int num=0;
double qn=qV-.24/n;
for(int j=0;j<int(qG.size());j++){
auto& qF=qG[j];auto& p=qF.r;
int k=qF.Qk;
Qb[p.at(k-1)][p.at(k)]=qz;
double zg=p.value.zc()-qF.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qz)return;
zj Qe=mode==0?0:zR(p.zi[b]-p.zi[a],p.zi[d]-p.zi[b]);
if(mode&&p.value.qi+Qe>qj)return;
double q=zg+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qe*zr;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qe-QD.value.qi);
if(val+.3*zu<=qn)return;
val+=.3*zu*z3();
if(val<=qn)return;
int zz=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zz=r;break;}
if(zz<num&&val<=top[zz].qM)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qe,p.value.qe+zs[l][y]+zs[m][t]+zs[h][x]-zs[l][x]-zs[m][y]-zs[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qx+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zz==num)num=min(num+1,Qi);
while(zz&&top[zz-1].qM<val){top[zz]=top[zz-1];zz--;}
top[zz]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qM;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qy> F,G;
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
add(p.zz[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zz[v],false);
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
int i=p.zz[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zz[u]+1;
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
if(zq)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qG[p.who].r,p.qb,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qM=p.v.zc()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qM>max(zT,qV-.16/n)){zT=qM;branch=row.qH;Qa=p.tax;}
}
if(qa.zc()>zA+1e-12)break;
qG.swap(QC);
}
}else
for(int t=0;t<Qv&&qu()<stop;t++){
zO qk{};
Sol q1;
double high=-1e9,zw=-(t?.62:.48)/n;
int qb=-1;
double zf=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zO QT{};
double bias=.019/n;
auto qR=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qz||ban[y][q]==qz)return;
double zB=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zB+=qr[z][x]-qr[y][u];
else zB+=qr[z][r.qH[b]]+qr[r.qH[c-1]][x]-qr[y][r.qH[b]]-qr[r.qH[c-1]][u];
zD X=r.zi[b]-r.zi[a],Y=r.zi[c]-r.zi[b],Z=r.zi[d]-r.zi[c];
zj dc=zR(X,Y+Z)+zR(Y,Z);
zj qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qp=zB-zr*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zw)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qz)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qz||ban[r.qH[c-1]][x]==qz)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zu*z3();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zf){
third=qt;qt=zf;zf=ql;QT=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zn(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zc)return;
Qh[i]=Zc;zf=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qR({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qH[a-k]]<b-k)break;
qR({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qH[a+k]]>a)continue;
qR({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qH[b-k-1]]<b-1)continue;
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
if(zf>-1e8){
double merit=zf+min(bias,.23*(zf-qt+(close?0:zf-third)));
if(merit>high){
high=merit;qk=QT;q1=ins;qb=send;
zw=max(zw,high-bias-floorGap*credit-zu);
}
}
};
++Zc;
int rad=narrow?17:close?7:zn(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zz[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zz[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qz;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z1-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,q1);
z1+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.zc()>zA+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.zc()-z1>zT&&r.value.zc()-z1>qV-.175/n){
zT=r.value.zc()-z1;Qa=z1;branch=r.qH;
}
if(r.value.zc()<zA-1./n)break;
cut=qb;
}
if(!qh&&tries%87==0)zE(ans,r.qH,zn(2),stop);
bool win=qa.zc()>zA+1e-12;
if(win){zY=0;q7=max(6,q7-2);}
else if(++zY%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zT>qV?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qw=ans;QD=zM(ans);QB=zC(ans);qV=qa.zc()-QB;
}else if(zT+Qa>zA-.86/n&&zT>qV+drift*log(z3())){
qw=move(branch);qV=zT;QB=Qa;QD=zM(qw);
}
if(zY&&zY%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zn(n-1),u=qw[j-1],v=qw[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QB=zC(qw);qV=QD.value.zc()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qu()+.75,zJ*.35));
if(!qh) QA(min(hard*.2,qu()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zq))qf=min(qf,qu()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qu()>=qf)return;
QQ();
if(qh){
qT(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zq){
for(int t=0;t<3&&!Qm&&qu()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qT(matching(denom,0.,0.,min(qf*.30,qu()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zM Zb(ans);
Zb.z0(min(qf,qu()+.14),16);
if(zq&&qh) zK(min(qf,qu()+.65));
int z4=0;
for(int u=0;u<n;++u) z4+=Hi[u]-Lo[u];
bool zT=!qh&&z4<75*n;
qB Qg=q8;
if(!qh&&z6.qi<qj-qj/200){
for(int q6=0;q6<4&&qu()<qf*.13;++q6){
qB qd=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qd).qi>qj)continue;
zM zy(qd);
qT(qd);
zy.z0(min(qf,qu()+.023),5);
zE(ans,zy.qH,q6%2,min(qf,qu()+.012));
}
}
double QX=qa.zc();
int zY=0;
for(int qo=0;qu()<qf;++qo){
if(qa.zc()>QX+1e-8){QX=qa.zc();zY=0;}
else ++zY;
if(zY>=5&&qu()>.94&&(n<=68||z4<=9*n))break;
bool q0=!zq&&z6.qi>=qj-qj/200;
if(zT&&!q0&&qu()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qB zy=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qu()+.50),true);
if(eval(zy).qi<=qj){
zM tune(zy);
tune.z0(min(qf,qu()+.03),5);
}
}
if(!qh&&qu()<qf){
int w=q0?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qu()+(q0?.25:.12)));
}
if(q0&&!qh&&qu()<qf){
int qD=qo%3==0?14:qo%3==1?21:10;
int qA=min(520,106000/n);
Qo(qo%3==0?q8:ans,qD,qA,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qu()+.49),true);
}
if(qo&&!qh){
double qc=min(qf,qu()+.035);
for(int k=0;k<3&&qu()<qc;++k) remix(ans,qc,q0?10:2);
}
if(zq&&qh&&qo) zK(min(qf,qu()+.15));
qB old=ans;
qB qd=ans;
if(qo%4==2&&(q0||qh||qo>4)){
qB qt=(!q0&&!qh)?
bundles(q8,.1,zn(2)):qY(q8,zn(2),.6+z3()*2.);
Sol v=eval(qt);
if(v.qi<=qj){
qT(qt);
qd=move(qt);
} else if(q0) qd=q8;
}
if(qo&&qh&&qo%3==1){
qB qt=matching(max(1,Q+qa.qe.qp),zq?0.:5.,.02*z3(),min(qf,qu()+.12));
if(eval(qt).qi<=qj){
qT(qt);
qd=move(qt);
}
}
zM work(move(qd));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zq&&!q0) slice*=.62;
if(q0) slice*=.83;
if(q0&&!qh) slice*=.45;
if(zT&&!q0) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qu()+slice),qo);
if(!qh&&qu()<qf){
double qc=min(qf,qu()+.050);
zE(ans,work.qH,qo&1,qc);
zE(ans,Qg,!(qo&1),qc);
zE(ans,old,qo&1,qc);
Qg=work.qH;
}
if(qu()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.z0(min(qf,qu()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zf(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
