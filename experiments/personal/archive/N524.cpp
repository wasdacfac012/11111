#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zj = long long;
using qD = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qr = 501;
constexpr zj INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zI = 4.30;
double qy(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zu(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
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
zj qU(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zj value=0;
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
int qp=0,zx=0;
Link operator+(Link b) const{ return{qp+b.qp,zx+b.zx}; }
Link operator-(Link b) const{ return{qp-b.qp,zx-b.zx}; }
};
struct zz{
zj zD=0,zN=0;
zz operator+(zz b) const{ return{zD+b.zD,zN+b.zN}; }
zz operator-(zz b) const{ return{zD-b.zD,zN-b.zN}; }
};
zj zM(zz a,zz b){ return b.zD*a.zN-a.zD*b.zN; }
int n,Q,Lo[qr],Hi[qr];
zj qj,zk;
double zq;
zz zt[qr];
Link zr[qr][qr];
qD pre[qr],z2[qr],topo;
bitset<qr> qV[qr],succs[qr];
bool qh=true,zp=true;
struct Sol{
zj qi=INF;
Link qe;
double zc() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zq - qe.zx*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qj||qu.qi>qj)return qi<qu.qi;
return zc()>qu.zc()+1e-13;
}
};
Sol qa,z5;
qD ans,q8;
bool readProblem(){
n=zs.qU();
if(n<1||n>=qr)return false;
zj Q5=zs.qU();
qj=zs.qU();
zq=1./qj;
for(int i=0;i<n;++i){
Q+=zs.qU(true);
zt[i]={zs.qU(),zs.qU()};
zk+=Q5*zt[i].zN+zs.qU()*zt[i].zD;
if(zM(zt[i],zt[0])) zp=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].qp=zs.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].zx=zs.qU(true);
int m=zs.qU();
qh=(m==0);
while (m--){
int u=zs.qU()-1,v=zs.qU()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zs.qU()-1;
Hi[u]=zs.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qV[u].count()));
for(int v:z2[u]){
qV[v]|=qV[u];
qV[v].set(u);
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
Sol value{zk,{}};
zj context=0;
bitset<qr> Qi;
int za=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qi+=context*zt[u].zN;
context+=zt[u].zD;
value.qe=value.qe+zr[za][u];
za=u;
}
return value;
}
void qR(const qD& qc){
Sol v=eval(qc);
if(v.qi<z5.qi){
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
vector<int> qK(n),qw(n),q7(all+1);
vector<zj> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q7[qC]=q7[qC&(qC-1)]+zt[__builtin_ctz(qC)].zD;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qw[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q7[qC]*zt[u].zN);
}
}
qD zC;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qd=qC|(1<<u);
if(!(qK[u]&~qC)&&tail[qC]==tail[qd]+q7[qC]*zt[u].zN){
zC.push_back(u);
qC=qd;
break;
}
}
}
qR(zC);
if(n>11)return false;
zC.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qT)->void{
if((++calls&4095)==0&&qy()>zI*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qR(zC);
return;
}
for(int s=qw[zC.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zj qi=cur.qi+q7[z4]*zt[u].zN;
if(qK[u]&~z4||qi+tail[qd]>qj)continue;
zC.push_back(u);
visit(visit,qd,{qi,cur.qe+zr[qT][u]},u);
zC.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zk,{}},n);
return done;
}
qD qX(const qD& hint,bool qg,double focus){
vector<int> Qa(n),rel(n),QF(n),qP(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qa[u]=qg?n-1-Lo[u]:Hi[u];
++QF[Qa[u]];
qP[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,qZ=0;i<n;++i){
qZ+=QF[i];
QF[i]=i+1-qZ;
}
qD result;
int za=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qa[u]>bound)continue;
Link zS=qg?zr[u][za]:zr[za][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zS.qp/qm-rho*zS.zx)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qP[v];
for(int j=i+1;j<Qa[pick];++j) --QF[j];
result.push_back(pick);
za=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qD cover(bool qg=false){
qD qt(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qc[v]!=qA){
Qc[v]=qA;
if(qt[v]<0||self(self,qt[v],qA)){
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
vector<zz> size(zt,zt+n);
vector<qD> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qD qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zj zB=u<0?0:zM(size[u],size[v]);
if(u<0||(qg?zB>0:zB<0)){
u=v;
tie=false;
} else if(!zB) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qW:q9[qt[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qq(const qD& a,const qD& b,double zm,int Qu){
if(a.empty()||b.empty()||qy()>=zm)return;
const qD* zg[2]={&a,&b};
int QS[qr],where[qr],qK[qr]={};
int count[2]={int(a.size()),int(b.size())};
zj zD[2][qr]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zg[s])[j];
QS[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zt[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,qZ=(count[0]+1)*stride;
struct Step{ zj qJ; int u,to; };
struct Cell{
zj low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(qZ);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zO=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zg[s])[index],to=at+(s?1:stride);
if(zO<Lo[u]||zO>Hi[u]||qK[u]>zO-index||grid[to].low==INF)continue;
zj qs=zt[u].zN*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qP++]={qs,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zj Qv=qj-zk-grid[0].low;
qD qc;
for(int at=0;at!=qZ-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qv<0)return;
vector<array<double,2>> value(qZ);
double q3=1,low=1,high=0;
for(int it=0;it<Qu&&qy()<zm;++it){
double qm=max(1,Q+qa.qe.qp);
auto zS=[&](int u,int v){ return zr[u][v].qp/qm-zr[u][v].zx*rho; };
for(int at=qZ-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qP ? -1e100:0.;
for(int h=0;h<zd.qP;++h)
future=max(future,zS(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-q3*x.qJ*zq;
}
}
int za=n;
zj qN=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=qZ-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zS(za,cell.move[1].u)>value[at][0]+zS(za,cell.move[0].u);
if(cell.move[k].qJ>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qJ;
za=x.u;
qc.push_back(za);
at=x.to;
}
qR(qc);
if(constrained) low=q3;
else if(q3>1) high=q3;
else if(Q+qa.qe.qp==qm)break;
else continue;
q3=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qD zo,const qD& qd){
int a[3][qr],l[3]={},id[qr],at[qr],need[qr][3]={};
zj sum[3][qr]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zt[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zN=1;
for(int pass=0;pass<9&&qy()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qy()>zI*.65)return false;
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
Link e=zr[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zx*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zt[u].zD)*zt[u].zN*zq*zN;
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
if(r.qi>qj){zN*=10;continue;}
if(zN>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qL[2][qr],QX=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double za){
double QZ[2][qr]={};
for(int h=0;h<Qu&&qy()<za;h++){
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
memcpy(qL,QZ,sizeof QZ);
}
void braid(qD zo,const qD& qd,int qB,double zN,double qb,bool rev,double Q3){
int m=zo.size();
if(m<2||m>96||qy()>=qb)return;
int nx[qr],id[qr],Qa[qr],Qo[qr],Qt[qr]={};
qD zg[96];
zz suf[qr];
for(int i=0;i<m;i++){
auto& l=zg[i];
for(int u=zo[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int za=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=za;id[u]=i;
Qa[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zz a=zt[u];if(rev)swap(a.zN,a.zD);
suf[u]=suf[za]+a;Qt[u]=Qt[za]+1;za=u;
}
}
static zj D[qr][qr],qJ[qr][qr];
static double link[qr][qr];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zj zf=zk;
for(int i=0;i<m;i++)for(int u:zg[i]){
zf+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].zN;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qV[x])[y]||Qo[x]>=Qa[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].zN;
};
zj x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zf+=D[zg[i][0]][zg[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zr[v][u]:zr[u][v];
link[u][v]=e.qp/qm-e.zx*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?qV[j][i]:qV[i][j])||Qo[i]+1>Qa[j]||Qo[j]>Qa[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qr][qr],Z[qr][qr],P[qr][qr];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zq*n*zN;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:qV[p])[q]||Qo[p]+1>Qa[q]||Qo[q]>Qa[p]+1)return -1e7;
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
struct End{double val;int qT,za;zj qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qB*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qz[i]=zg[i][0];
vector<State> qS(1,first),zT;
int size=1;while(size<2*m*qB)size*=2;
vector<int> qA(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qB);
uint64_t QO[qr],zy=67438199;
for(int i=0;i<n;i++){zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;QO[i]=zy;}
double Q7=zN*zq;
double bias[qr];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q3/n;
for(int k=0;k<n;k++){
if(qy()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qz;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qa[a[i]]<=k){
if(Qg!=-1||Qa[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zj c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qj?p.top.val+link[p.top.za][u]:-1e90;
double y=p.alt.qs+c<=qj?p.alt.val+link[p.alt.za][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Q7+bias[u]-hold,q.qT,u,q.qs+c};
uint64_t key=p.key^QO[u];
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
zT.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zT[j];
t=qS[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->za});e->qT=hist.size()-1;
}
}
qS.swap(zT);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qD qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QI(){
qD ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qX(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qD qt=cover();
qD qd(n,-1),zo;
for(int u=0;u<n;++u){
if(qt[u]<0) zo.push_back(u);
else qd[qt[u]]=u;
}
if(zo.size()==1)return qa.qi<=qj;
if(zo.size()==3&&weave(zo,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zo.size();
int qB=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qy()<1.6;z++){
braid(zo,qd,z?qB:qB/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qD zg[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qd[u]) zg[s].push_back(u);
Qq(zg[0],zg[1],min(zI*.65,qy()+.25),22);
}
if(zp)return false;
qD z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qy()<zI*.25;++mode){
bool back=mode%2;
qD forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q4=back?z2[u]:pre[u];
for(int p:q4){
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
qR(qX(qc,back,0));
qR(qX(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zM(zt[x],zt[y])>0;});
qR(qX(ql,false,0));
qR(qX(ql,true,0));
return false;
}
bool Qn=false;
qD matching(double qm,double zN,double noise,double qb,const vector<qD>& pieces={}){
const bool q5=!pieces.empty();
int m=q5?int(pieces.size()):n+1;
auto expand=[&](const qD& qd){
qD qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q5) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q5){
Link e=zr[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zx-e.qp/qm;
continue;
}
double w=rho*zr[u][v].zx-zr[u][v].qp/qm;
if(u<n&&v<n){
if(qV[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zN*max(0LL,-zM(zt[u],zt[v]))*zq;
}
qs(u,v)=w+noise*z8()/n;
}
vector<int> zV(m,-1),qd(m,-1),qT(m);
vector<double> qz(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zw=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zG=-1;
double QK=0;
while (u!=-1){
double zf=u==QH?0:QK-qs(u,qd[u])+qz[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qs(u,j)-qz[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qT[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zV[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zw+1e-12)return false;
QK=qE[v];
done[v]=1;
zG=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) qz[j]+=qE[j]-QK;
while (zG>=0){
u=qT[zG];
zV[zG]=u;
swap(qd[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qy()>=qb)return{};
if(!augment(row))return{};
}
if(zp&&zN==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q5) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zr[qc[i-1]][qc[i]];
internal+=rho*e.zx-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qw)->void{
if(qy()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qd[i]);
double Q2=log(qm)-1.+Q/qm-sum-z5.qi*zq;
if(Q2<=qa.zc()+1e-12)return;
vector<int> cycle;
bitset<qr> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qi[u];u=qd[u]){
Qi.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qR(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zV;
auto oldPotential=qz;
int QN=0;
for(int u:cycle){
if(qy()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zw=qs(u,v)-qz[v]+Q2-qa.zc();
if(augment(u,zw)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
qz=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q5&&leafBound<=qa.zc()+1e-11)
Qn=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z6(m,-1);
int zl=0;
for(int i=0;i<m;++i) if(z6[i]<0){
for(int j=i;z6[j]<0;j=qd[j]) z6[j]=zl;
++zl;
}
priority_queue<Join> Q4;
auto qO=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q4.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zl>1){
if(qy()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zl;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zJ(double qb){
if(n<12)return;
vector<double> z7(n);
qD cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qy()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zu(min(n,120)));
int center=zu(n),pivot=ans[center];
auto zS=[&](int u,int v){return n*(zr[u][v].qp/qm-rho*zr[u][v].zx);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z8();
switch (iter%4){
case 0: z+=3.*zS(u,v);break;
case 1: z-=2.*max({zS(u,pivot),zS(pivot,u),zS(v,pivot),zS(pivot,v)});break;
case 2: z+=zS(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qr> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qD> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qR(matching(qm,0.,0.,min(qb,qy()+.014),QP));
}
}
struct Node{
zj zD,zY;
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
void zi(vector<Node>& q1,vector<Edge>& qe,double qb,bool qH=false,bool full=false){
auto QM=[&](const qD& zC,zj=INF){
if(qH) qR(qD(zC.rbegin(),zC.rend()));
else qR(zC);
};
int end=q1.size()-1;
q1[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qF=q1[i];
int qR=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(q1[x.to].zY==INF)continue;
x.qJ+=q1[x.to].zY;
qF.zY=min(qF.zY,x.qJ);
qe[qR++]=x;
}
qF.end=qR;
for(int j=qF.begin;j<qF.end;++j) qe[j].qJ-=qF.zY;
}
if(q1[0].zY>=INF)return;
const zj Qk=qj-zk-q1[0].zY;
qD qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q1[i].begin;
while (qe[e].qJ) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QM(qc,qj-Qk);
if(Qk<0)return;
vector<zj> QG(q1.size(),INF);
QG[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qF=q1[i];
int begin=qF.begin;
qF.begin=z4;
if(QG[i]<=Qk) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zj qs=QG[i]+x.qJ;
if(qs>Qk)continue;
QG[x.to]=min(QG[x.to],qs);
qe[z4++]=x;
}
qF.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zj lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zF=[&](int u,int v){
if(qH) swap(u,v);
return zr[u][v].qp/qm-rho*zr[u][v].zx;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qy()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qy()>=qb)return;
const auto& qF=q1[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=q1[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zF(x.u,qe[p].u));
x.value=qk-lambda*zq*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zj zR=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qF=q1[i];
int Qm=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zR+=x.qJ;
qp+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zj left=Qk;
qc.clear();
int za=n;
for(int i=0;i!=end;){
const Node& qF=q1[i];
int Qm=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(za,qe[p].u);
if(d>qk&&qe[p].qJ<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qc.push_back(x.u);
left-=x.qJ;
za=x.u;
i=x.to;
}
QM(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zq*(double(Qk)-qj-lambda*zR+(lambda-1)*Qk);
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
if(lambda<=1||qy()>=qb||Qk==0||qm<=1)return;
const double q2=log(qm)-1.+Q/qm-(qj-Qk)*zq;
double zG=qa.zc()-q2;
struct Label{ double zF; zj money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qT,zj cash,double qM)->void{
if((++calls&2047)==0&&(qy()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qM>zG+1e-12){
QM(qc);
zG=qa.zc()-q2;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q1[qF].begin;p<q1[qF].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zF(qT,x.u)+x.value;
if(qM+value+(lambda-1)*cash*zq<=zG+1e-12)continue;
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
double zH=qM+zF(qT,x.u)-x.qJ*zq;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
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
explore(explore,0,n,Qk,0.);
}
void QB(double qb){
using Set=bitset<qr>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qB=0;
for(int u=0;u<n;++u) qB+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qB);
}
if(peak>32&&n>20){
qD qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qr];
uint64_t zy=913187;
for(int u=0;u<n;++u){
zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;
hashes[u]=zy;
}
vector<Prefix> qS(1),zT;
vector<Node> q1(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qD qN;
int Qa=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++Qa;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QT=q1.size();
for(const auto& p:qS){
if((zf&255)==0&&(qy()>qb||qe.size()>680000||q1.size()>240000))return;
q1[zf].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qa;++j) if(!p.z4[qN[j]]){
if(forced>=0){ forced=-2;break; }
forced=qN[j];
}
int branches=0;
if(forced!=-2) for(int u:qN){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(qV[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&zT[table[h]].z4!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zT.size()>=25000)return;
qA[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
q1.push_back({q1[zf].zD+zt[u].zD,INF,0,0});
}
qe.push_back({u,QT+table[h],q1[zf].zD*zt[u].zN,0});
}
q1[zf].end=int(qe.size());
++zf;
}
if(zT.empty())return;
qS.swap(zT);
}
if(qy()<qb&&qS.size()==1) zi(q1,qe,qb,false,true);
}
struct zP{
int Q1,Q6,QL,end;
};
struct zL{
qD qI;
int zO[qr];
zz zh[qr];
Sol value;
double qx=0;
zj Qk;
explicit zL(qD zC):qI(move(zC)),value(eval(qI)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zO[u]=k;
zh[k+1]=zh[k]+zt[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q9(zP m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zO[v]>=b&&zO[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zO[v]>=b&&zO[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qI[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qI[k]])return false;
}
return true;
}
double test(zP m,double qn,Sol& q0,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qn;
zj Qf=0;
if(!zp){
zz left=zh[b]-zh[a],middle=zh[c]-zh[b],right=zh[d]-zh[c];
Qf=zM(left,middle+right)+zM(middle,right);
}
zj qi=value.qi+Qf;
if(qi>Qk)return qn;
int Qz=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zB=zr[Qz][u]+zr[y][tail]-zr[Qz][x]-zr[v][tail];
if(b==c) zB=zB+zr[v][x]-zr[y][u];
else{
int f=qI[b],l=qI[c-1];
zB=zB+zr[v][f]+zr[l][x]-zr[y][f]-zr[l][u];
}
double charge=Qf*zq+rho*zB.zx;
if(qi>qj||value.qi>qj)
charge+=qx*zq*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zf=Q+value.qe.qp;
double gainChange=0;
if(zB.qp){
if(zf>0&&zf+zB.qp>0){
double r=double(zB.qp)/zf;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zB.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QJ&&!Q9(m)))return qn;
q0={qi,value.qe+zB};
return deltaScore;
}
void apply(zP m,Sol q0){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q0;
if(value.beats(qa)||value.qi<z5.qi) qR(qI);
}
void zZ(double qb,int sweeps){
Qk=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qD anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qy()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zu(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qy()>=qb)return;
double qn=1e-13;
Sol q0;
zP qk{};
auto consider=[&](zP m){
Sol zH;
double d=test(m,qn,zH);
if(d>qn){
qn=d;
qk=m;
q0=zH;
}
};
int lo=Lo[qI[i]],hi=Hi[qI[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qI[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qI[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qI[j]]<=i) consider({i,end,j,j+len});
}
if(qk.end){
apply(qk,q0);
Qk=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qr],inE[qr];
void QR(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qy()<1.14;
if(pr&&!zp&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QX=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qD s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zM(zt[i],zt[j])>0;});
int loc[qr];
zz cum[qr];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zt[s[i]];}
static float ql[qr][qr];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zr[i][j].zx-zr[i][j].qp/qm;
if(!zp){
zz p=zt[i]+zt[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zM(zt[s[k]],p)>0) l=k+1;
else h=k;
}
zj d=zM(zt[s[a]],cum[l]-cum[a+1])+zM(cum[b]-cum[l],zt[s[b]]);
if(loc[i]>loc[j])d+=zM(zt[j],zt[i]);
z+=d*zq*.95*QX;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return qV[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qV[j]).any()?0.:-double(ql[i][j]);},zp?.34:.64,15,qy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qV[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qV[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zP propose(const zL& qc){
int i=zu(n),j=0;
unsigned kind=zu(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zu(wanted.size()),zu(wanted.size()));
j=qc.zO[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zu(kind>=6?min(33,n):7);
if(zu(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zu(n);
else{
int qv=min(n,kind<11?13:49);
j=i+zu(2*qv+1)-qv;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zu(min(z3/2,8));
int right=zu(2)?left:1+zu(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zu(min(z3-1,12));
int k=zu(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zL& r,double temp){
int i=zu(n);
int len=1;
if(zu(3)) len+=zu(min(n-i,zu(3)?4:14));
int e=i+len;
const qD& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zO[p]<i) lo=max(lo,r.zO[p]+1);
for(int s:z2[u]) if(r.zO[s]>=e) hi=min(hi,r.zO[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zS=[&](int a,int b){
return zr[a][b].qp*slope-zr[a][b].zx*rho;
};
auto insert=[&](int a,int b){
return zS(a,x)+zS(y,b)-zS(a,b);
};
zz load=r.zh[e]-r.zh[i];
double zb[qr];
zj spare=r.Qk-r.value.qi;
zb[i]=insert(r.at(i-1),r.at(e));
double qk=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zj qs=zM(r.zh[i]-r.zh[j],load);
zb[j]=qs<=spare?insert(r.at(j-1),u)-qs*zq:-1e80;
qk=max(qk,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zj qs=zM(load,r.zh[j+len]-r.zh[e]);
zb[j]=qs<=spare?insert(u,r.at(j+len))-qs*zq:-1e80;
qk=max(qk,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qk) sum+=exp((zb[j]-qk)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z8()*sum)-zb;
if(j==i||j>hi)return;
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol q0;
if(r.test(m,-1e50,q0,true)>-1e50) r.apply(m,q0);
}
void zE(qD a,qD b,bool qg,double qb){
if(a==b||qy()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qr],ib[qr];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(12*n);
qe.reserve(20*n);
q1.push_back({0,INF,0,0});
int index[qr]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qy()>=qb)return;
int q2=q1.size();
qd.clear();
for(auto Q8:qS){
int x=Q8.x,y=Q8.y;
q1[at].begin=int(qe.size());
auto extend=[&](int u){
int zO=qg?n-1-k:k;
if(zO<Lo[u]||zO>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zz q6=zt[u];
if(qg) swap(q6.zD,q6.zN);
if(index[i]<q2){
index[i]=int(q1.size());
q1.push_back({q1[at].zD+q6.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q1[at].zD*q6.zN,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q1[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zi(q1,qe,qb,qg);
}
void bridge(zL& r,double temp){
int k=zu(n),u=r.qI[k];
bool qg=zu(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zu(adj.size()),zu(adj.size()))],j=r.zO[v];
if(qg) swap(k,j);
if(j==k+1)return;
zP qk{};
Sol pick;
double zI=temp*log(z8());
auto qO=[&](zP m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;qk=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qI[i]]-i);
if(Lo[r.qI[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qI[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qI[i]])continue;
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
void Zc(zL& qW,double qb,int qo){
double begin=qy();
if(qb<=begin)return;
bool qY=!zp&&z5.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zp&&qh) heat*=.48;
if(!zp&&qh&&!qo) heat=.094/n;
if(!qY&&!zp&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qD checkpoint=qW.qI;
qW.Qk=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qy()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zp?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qD qa=ans;
zE(qa,qW.qI,qo&1,min(qb,qy()+.006));
zE(checkpoint,qW.qI,!(qo&1),min(qb,qy()+.006));
checkpoint=qW.qI;
nextJoin+=.16;
}
qW.qx=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zL(ans);
if(t>.83) qW.Qk=qj;
if(!qY&&!zp){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QV(qW,temp*.92);
}
for(int q6=0,qZ=qY||zp?1024:448;q6<qZ;++q6){
zP move=propose(qW);
if(!move.end)continue;
Sol q0;
double zw=temp*log(z8());
if(qW.test(move,zw,q0)>zw) qW.apply(move,q0);
}
}
}
qD Qp(qD ref,int qv,int qB,bool qH,double zN,
double bias,double qb,bool zU=false){
using zK=uint64_t;
if(qy()>=qb||int(ref.size())!=n)return{};
if(qH) reverse(ref.begin(),ref.end());
int loc[qr],rel[qr],Qa[qr];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qv,qH?n-1-Hi[u]:Lo[u]);
Qa[u]=min(i+qv,qH?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qH?zr[v][u]:zr[u][v];
return n*(e.qp/qm-rho*e.zx);
};
double row[qr]={},col[qr]={};
for(int q6=0;q6<4&&bias>0;++q6){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qv-1);
int right=a==n?n:min(n,loc[a]+2*qv+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q6&1)?b:a,v=(q6&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qa[u]<n-1)continue; }
else if(rel[u]+1>Qa[v]||Qa[u]+1<rel[v] ||
(qH?qV[v][u]:qV[u][v]))continue;
double z=worth(u,v)-((q6&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q6&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q5((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q5[u*(n+1)+v]=worth(u,v)-(zN<25&&bias>.1?.43:1.)*bias*(row[u]+col[v]);
struct Zf{int u,ze;};
struct End{double qM;int u,ze;};
struct Group{zK qC;End qk,qu;};
vector<Zf> history;
history.reserve(2*qB*n);
vector<Group> qG,qd;
const End empty{-1e80,n,-1};
qG.push_back({(zK(1)<<qv)-1,{0,n,-1},empty});
int size=1;
while (size<qB*(4*qv+8)) size*=2;
vector<int> Q0(size,-1),qA(size,-1);
vector<zK> keys(size);
qd.reserve(qB*(qv+2));
vector<Node> q1;
vector<Edge> qe;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zW;
int Qd=0;
if(zU){
q1.reserve(n*qB+1);
q1.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qB*4));
list.reserve(qB*(qv+2));
zW.resize(qB*(qv+2)+1);
}
const double Q7=(qH?-1.:1.)*n*zN*zq;static double qz[qr][qr];
double charge[qr]={};
bool smooth=zN<25&&bias>.1&&qy()+.052<qb;
if(smooth){
static double edgeW[qr][qr],X[qr][qr],Y[qr][qr],zn[qr][qr];
qD zQ[qr];
double T=.041;
zz Zh[qr];
for(int i=0;i<n;i++)Zh[i+1]=Zh[i]+zt[ref[i]];
for(int i=0;i<n;i++){
for(int j=max(0,loc[i]-2*qv-1);j<=min(n-1,loc[i]+2*qv+1);j++){
int u=ref[j];
bool bad=i==u||(qH?qV[u][i]:qV[i][u]);
edgeW[i][u]=bad?0.:exp(clamp(worth(i,u)/T,-20.,20.));
}
for(int j=rel[i];j<=Qa[i];j++){
zQ[j].push_back(i);
double d=.55*Q7*zM(zt[i],Zh[j]-Zh[loc[i]]);
zn[j][i]=exp(clamp(-d/T,-20.,20.));
}
}
for(int pass=0;pass<8;pass++){
if(pass&&qy()+.02>qb)break;
double q3[qr],cnt[qr]={};
for(int i=0;i<n;i++)q3[i]=exp(clamp(charge[i]/T,-16.,16.));
for(int k=0;k<n;k++){
double qZ=0;
for(int v:zQ[k]){
double z=!k;
if(k)for(int u:zQ[k-1])z+=X[k-1][u]*edgeW[u][v];
qZ+=X[k][v]=z*zn[k][v]*q3[v];
}
for(int v:zQ[k])X[k][v]/=max(1e-100,qZ);
}
for(int k=n-1;k>=0;k--){
double qZ=0,h=0;
for(int u:zQ[k]){
double z=k==n-1;
if(k+1<n)for(int v:zQ[k+1])z+=Y[k+1][v]*zn[k+1][v]*q3[v]*edgeW[u][v];
qZ+=Y[k][u]=z;h+=z*X[k][u];
}
for(int u:zQ[k]){
cnt[u]+=X[k][u]*Y[k][u]/max(h,1e-100);
Y[k][u]/=max(1e-100,qZ);
qz[k][u]=T*log(max(1e-7,Y[k][u]*zQ[k].size()));
}
}
if(pass<7)for(int u=0;u<n;u++)charge[u]=clamp(charge[u]-.46*T*log(max(1.e-5,cnt[u])),-.55,.55);
}
}
for(int k=0;k<n;++k){
if((k&3)==0&&qy()>=qb)return{};
int left=k-qv,right=min(n-1,k+qv);
zK need[64]={},zm[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zm[max(0,Qa[u]-k)]|=zK(1)<<p;
for(int a:(qH?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qv;++d) zm[d]|=zm[d-1];
qd.clear();
list.clear();
for(const Group& g:qG){
zK z1=full&~g.qC;
zK qw=z1&released;
if(!(g.qC&1)) qw&=1;
for(int d=0;d<qv&&qw;++d){
zK Ql=z1&zm[d];
if(__builtin_popcountll(Ql)>=d+1){qw&=Ql;break;}
}
if(!qw)continue;
const double* a=&q5[g.qk.u*(n+1)];
const double* b=&q5[g.qu.u*(n+1)];
zz crossed;
while (qw){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zK bit=zK(1)<<p;
z1^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qC)){
double s=g.qk.qM+a[u],t=g.qu.qM+b[u];
if(smooth){
double x=.54*(charge[u]+qz[k][u]);
s+=x-(k?.54*qz[k-1][g.qk.u]:0.);
t+=x-(k?.54*qz[k-1][g.qu.u]:0.);
}
double value=max(s,t)-Q7*zM(crossed,zt[u]);
if(k==n-1) value+=q5[u*(n+1)+n];
End end{value,u,s>=t?g.qk.ze:g.qu.ze};
zK zd=(g.qC|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qd[Q0[h]].qC!=zd) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zd;
Q0[h]=int(qd.size());
qd.push_back({zd,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qM>e.qk.qM){e.qu=e.qk;e.qk=end;}
else if(end.qM>e.qu.qM) e.qu=end;
}
if(zU) list.push_back({Qd+int(&g-qG.data()),u,Q0[h]});
}
}
crossed=crossed+zt[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qB){
nth_element(qd.begin(),qd.begin()+qB,qd.end(),
[](const Group& a,const Group& b){return a.qk.qM>b.qk.qM;});
if(zU){
zK Qe=(zK(1)<<qv)-1;
for(int i=qB;i<int(qd.size());++i) if(qd[i].qC==Qe){
swap(qd[i],qd[qB-1]);
break;
}
}
qd.resize(qB);
}
if(zU){
int q2=q1.size();
q1.resize(q2+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zW[Q0[h]]=q2+i;
}
int it=0;
for(int j=Qd;j<q2;++j){
Node& qF=q1[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zd];
if(to<0)continue;
int u=x.u;
zz q6=zt[u];
if(qH) swap(q6.zD,q6.zN);
q1[to].zD=qF.zD+q6.zD;
qe.push_back({u,to,qF.zD*q6.zN,0});
}
qF.end=qe.size();
}
Qd=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.ze});
e.ze=int(history.size())-1;
};
save(g.qk);
if(g.qu.qM>-1e75) save(g.qu);
}
qG.swap(qd);
}
qD qc;
for(int i=qG[0].qk.ze;i>=0;i=history[i].ze) qc.push_back(history[i].u);
if(!qH) reverse(qc.begin(),qc.end());
qR(qc);
if(zU&&qy()<qb) zi(q1,qe,qb,qH);
return qc;
}
void bandSearch(qD zf,int w,double qb){
if(qy()>=qb||zf.empty())return;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(65536);
qe.reserve(230000);
q1.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qr],qK[qr];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qy()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qK[j-left]=qC;
}
int nextLayer=q1.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
q1[id].begin=qe.size();
zj zD=q1[id].zD;
unsigned q4=(qC&1)?qw&~qC:qw&1;
for(;q4;q4&=q4-1){
int j=__builtin_ctz(q4);
if(qK[j]&~qC)continue;
int u=zf[left+j],zd=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=q1.size();
q1.push_back({zD+zt[u].zD,INF,0,0});
qd.push_back(zd);
}
qe.push_back({u,lookup[zd],zD*zt[u].zN,0});
}
q1[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zi(q1,qe,qb);
}
void remix(const qD& qc,double qb,int Qu){
qD zg[2];
int run=1+zu(6),QS=0;
for(int u:qc){
if(!zu(run)) QS^=1;
zg[QS].push_back(u);
}
Qq(zg[0],zg[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qy()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q1=back?pre:z2;
for(int u:topo){
auto& qe=q1[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zu(i+1)]);
}
qD qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qX(qc,back,0));
}
for(int it=0;qa.qi>qj&&qy()<qb;++it){
if(!q8.empty()){
zL work(q8);
work.zZ(min(qb,qy()+.08),12);
if(qa.qi>qj) bandSearch(q8,4,qb);
if(qa.qi>qj&&qy()<qb)
Qp(q8,14+it%3*5,160,it%2,1e11,0.,min(qb,qy()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qy()<qb;++t) remix(q8,qb,0);
}
if(qa.qi<=qj)return;
qD qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q4=back?z2[u]:pre[u];
if(!q4.empty()) qt[u]=q4[zu(q4.size())];
}
qD qc=contract(qt,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qD q0=qX(qc,dir,0);
qR(q0);
if(qa.qi<=qj)return;
if(!q0.empty()&&qy()<qb){
zL repair(q0);
repair.zZ(min(qb,qy()+.04),8);
}
}
}
}
qD bundles(const qD& Qe,double jitter,bool inverse){
struct Block{
qD qc;
int rel,Qa;
double center;
bitset<qr> in,qT,qd;
};
vector<Block> q9(n);
int zV[qr],Qr[qr];
for(int k=0;k<n;++k){
int u=Qe[k];
zV[u]=u;
Qr[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qa=Hi[u];
b.qT=qV[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zr[u][v].qp/max(1.,Q+88000.*(n-1))-zr[u][v].zx*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qM=Qs(u,v);
double row=out[0]==v&&out.size()>1?Qs(u,out[1]):Qs(u,out[0]);
double col=in[0]==u&&in.size()>1?Qs(in[1],v):Qs(in[0],v);
double zB=qM-.5*(row+col);
double q3=zB+.27*qM+jitter*(z8()-.5);
q3-=.12*abs(Qr[u]-Qr[v])/n;
if(q3>.034) bids.emplace_back(-q3,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qa,y.Qa-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qa=hi;x.in=all;x.qT=pre;x.qd=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qa+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qD hint;
for(auto [t,a]:sorted){
auto& qc=q9[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qX(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qy()>=stop)return;
double begin=qy();
int tries=0;
static int ban[qr][qr];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qr]={},in[qr]={};
auto w=[&](int u,int v){
Link z=zr[u][v];return z.qp*denom-z.zx*rho;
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
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qm=heat/n;
int Qi[qr]={},Ze=0;
qD qG=ans;
double qT=qa.zc();
static float qs[qr][qr];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qq[qr][qr];
vector<pair<int,int>> touched;
auto qZ=[&](const qD& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qG[k-1],v=qG[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qs[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q7=6;
zL QE(ans);
double QC=0;
while(qy()<stop){
double rent=0;
if(QX>1){
qT=QE.value.zc()-QC;
rent=(QX-1)*zq*clamp(6.2*(stop-qy())/(stop-begin)-.54,0.,1.);
}
zL r=QE;
double z0=QC,Qb=0;
qD branch;
double zn=-1e90;
double zA=qa.zc();
++tries;++qA;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zu(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zu(2);
double zv=qm*(.3+z8())*(1.25-.82*(qy()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zu(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zO[list[zu(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zu(n+1-l);
if(zu(2))cut+=l;
}
for(int z=op==1?2+zu(14):0;z>0;--z){
int k=1+zu(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qj+qj/800;
r.qx=3;
if(QX>1||(!narrow&&zu(8))){
struct Zb{
zL r;
int Ql;
double qx;
};
struct Pick{
zP m;Sol v;
int qd,who,u,vv;
double qM,tax;
};
vector<Zb> qS,QD;
qS.reserve(10);QD.reserve(10);
qS.push_back({QE,cut,QC});
double QW=.81+.14*z8();
int Qj=4+zu(4);
static int Qc[qr][qr];
for(int z=0;z<min(Qw,17)&&qy()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qF=qS[j];auto& p=qF.r;
int k=qF.Ql;
Qc[p.at(k-1)][p.at(k)]=qA;
double zf=p.value.zc()-qF.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qA)return;
zj Qf=mode==0?0:zM(p.zh[b]-p.zh[a],p.zh[d]-p.zh[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=zf+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qf*zq;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qf-QE.value.qi);
if(val+.3*zv<=qn)return;
val+=.3*zv*z8();
if(val<=qn)return;
int zO=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zO=r;break;}
if(zO<num&&val<=top[zO].qM)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zr[l][y]+zr[m][t]+zr[h][x]-zr[l][x]-zr[m][y]-zr[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qx+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zO==num)num=min(num+1,Qj);
while(zO&&top[zO-1].qM<val){top[zO]=top[zO-1];zO--;}
top[zO]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qM;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qr> F,G;
F.set(k);G.set(k);
auto add=[&](int i,bool left){
if(i<0||i>n)return;
if(left&&!F[i])a[A++]=i,F.set(i);
if(!left&&!G[i])b[B++]=i,G.set(i);
};
int h=z?4:7;
for(int s=-h;s<=h;s++)add(k+s,true),add(k+s,false);
int l=A,r=B;
if(k)for(int v:outE[p.qI[k-1]]){
add(p.zO[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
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
for(int u:outE[p.qI[k-1]]){
int i=p.zO[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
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
if(zp)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qM=p.v.zc()-p.tax-rent*(p.v.qi-QE.value.qi);
if(qM>max(zn,qT-.16/n)){zn=qM;branch=row.qI;Qb=p.tax;}
}
if(qa.zc()>zA+1e-12)break;
qS.swap(QD);
}
}else
for(int t=0;t<Qw&&qy()<stop;t++){
zP qk{};
Sol q0;
double high=-1e9,zw=-(t?.62:.48)/n;
int qd=-1;
double ze=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zP QU{};
double bias=.019/n;
auto qO=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zB=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zB+=qs[z][x]-qs[y][u];
else zB+=qs[z][r.qI[b]]+qs[r.qI[c-1]][x]-qs[y][r.qI[b]]-qs[r.qI[c-1]][u];
zz X=r.zh[b]-r.zh[a],Y=r.zh[c]-r.zh[b],Z=r.zh[d]-r.zh[c];
zj dc=zM(X,Y+Z)+zM(Y,Z);
zj qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qp=zB-zq*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zw)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qA)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qI[b]]==qA||ban[r.qI[c-1]][x]==qA)return;
check(z,r.qI[b],a+d-c);check(r.qI[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zv*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>ze){
third=qu;qu=ze;ze=ql;QU=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zu(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Ze)return;
Qi[i]=Ze;ze=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qO({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qO({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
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
high=merit;qk=QU;q0=ins;qd=send;
zw=max(zw,high-bias-floorGap*credit-zv);
}
}
};
++Ze;
int rad=narrow?17:close?7:zu(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zO[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zO[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QL,qk.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z0-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,q0);
z0+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.zc()>zA+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.zc()-z0>zn&&r.value.zc()-z0>qT-.175/n){
zn=r.value.zc()-z0;Qb=z0;branch=r.qI;
}
if(r.value.zc()<zA-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zE(ans,r.qI,zu(2),stop);
bool win=qa.zc()>zA+1e-12;
if(win){zX=0;q7=max(6,q7-2);}
else if(++zX%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zn>qT?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qG=ans;QE=zL(ans);QC=qZ(ans);qT=qa.zc()-QC;
}else if(zn+Qb>zA-.86/n&&zn>qT+drift*log(z8())){
qG=move(branch);qT=zn;QC=Qb;QE=zL(qG);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zu(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=qZ(qG);qT=QE.value.zc()-QC;
}
}
reset();
}
void search(){
if(QI()){Qn=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qy()+.75,zI*.35));
if(!qh) QB(min(hard*.2,qy()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zp))qf=min(qf,qy()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qy()>=qf)return;
QR();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zp){
for(int t=0;t<3&&!Qn&&qy()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qf*.30,qy()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qn)return;
zL Zd(ans);
Zd.zZ(min(qf,qy()+.14),16);
if(zp&&qh) zJ(min(qf,qy()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zn=!qh&&z3<75*n;
qD Qh=q8;
if(!qh&&z5.qi<qj-qj/200){
for(int q6=0;q6<4&&qy()<qf*.13;++q6){
qD qc=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qc).qi>qj)continue;
zL zy(qc);
qR(qc);
zy.zZ(min(qf,qy()+.023),5);
zE(ans,zy.qI,q6%2,min(qf,qy()+.012));
}
}
double QY=qa.zc();
int zX=0;
for(int qo=0;qy()<qf;++qo){
if(qa.zc()>QY+1e-8){QY=qa.zc();zX=0;}
else ++zX;
if(zX>=5&&qy()>.94&&(n<=68||z3<=9*n))break;
bool qY=!zp&&z5.qi>=qj-qj/200;
if(zn&&!qY&&qy()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qD zy=Qp(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qy()+.50),true);
if(eval(zy).qi<=qj){
zL tune(zy);
tune.zZ(min(qf,qy()+.03),5);
}
}
if(!qh&&qy()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qy()+(qY?.25:.12)));
}
if(qY&&!qh&&qy()<qf){
int qv=qo%3==0?14:qo%3==1?21:10;
int qB=min(520,106000/n);
Qp(qo%3==0?q8:ans,qv,qB,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qy()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qy()+.035);
for(int k=0;k<3&&qy()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zp&&qh&&qo) zJ(min(qf,qy()+.15));
qD old=ans;
qD qc=ans;
if(qo%4==2&&(qY||qh||qo>4)){
qD qu=(!qY&&!qh)?
bundles(q8,.1,zu(2)):qX(q8,zu(2),.6+z8()*2.);
Sol v=eval(qu);
if(v.qi<=qj){
qR(qu);
qc=move(qu);
} else if(qY) qc=q8;
}
if(qo&&qh&&qo%3==1){
qD qu=matching(max(1,Q+qa.qe.qp),zp?0.:5.,.02*z8(),min(qf,qy()+.12));
if(eval(qu).qi<=qj){
qR(qu);
qc=move(qu);
}
}
zL work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zp&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zn&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qf-reserve,qy()+slice),qo);
if(!qh&&qy()<qf){
double qb=min(qf,qy()+.050);
zE(ans,work.qI,qo&1,qb);
zE(ans,Qh,!(qo&1),qb);
zE(ans,old,qo&1,qb);
Qh=work.qI;
}
if(qy()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zL polish(ans);
polish.zZ(min(qf,qy()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qi<=qj)Zg(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
