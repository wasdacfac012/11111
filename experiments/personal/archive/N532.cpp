#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qD = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qx = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zK = 4.30;
double qy(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zo(int count){ return (uint64_t(rng())*count)>>32; }
double zW(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q0=0,size=0;
int qd(){
if(q0==size){
size=fread(buffer,1,sizeof buffer,stdin);
q0=0;
if(!size)return -1;
}
return buffer[q0++];
}
zh qU(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zh value=0;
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
int qq=0,zu=0;
Link operator+(Link b) const{ return{qq+b.qq,zu+b.zu}; }
Link operator-(Link b) const{ return{qq-b.qq,zu-b.zu}; }
};
struct zE{
zh zD=0,z1=0;
zE operator+(zE b) const{ return{zD+b.zD,z1+b.z1}; }
zE operator-(zE b) const{ return{zD-b.zD,z1-b.z1}; }
};
zh zS(zE a,zE b){ return b.zD*a.z1-a.zD*b.z1; }
int n,Q,Lo[qx],Hi[qx];
zh qj,zi;
double zp;
zE zx[qx];
Link zq[qx][qx];
qD pre[qx],z4[qx],topo;
bitset<qx> qV[qx],succs[qx];
bool qg=true,zd=true;
struct Sol{
zh qi=INF;
Link qe;
double q1() const{
return log(max(1e-100,double(Q+qe.qq))) - qi*zp - qe.zu*rho;
}
bool beats(const Sol& qt) const{
if(qi==INF)return false;
if(qi>qj||qt.qi>qj)return qi<qt.qi;
return q1()>qt.q1()+1e-13;
}
};
Sol qa,z6;
qD ans,q6;
bool readProblem(){
n=zr.qU();
if(n<1||n>=qx)return false;
zh Q4=zr.qU();
qj=zr.qU();
zp=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qU(true);
zx[i]={zr.qU(),zr.qU()};
zi+=Q4*zx[i].z1+zr.qU()*zx[i].zD;
if(zS(zx[i],zx[0])) zd=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qq=zr.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zu=zr.qU(true);
int m=zr.qU();
qg=(m==0);
while (m--){
int u=zr.qU()-1,v=zr.qU()-1;
z4[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qU()-1;
Hi[u]=zr.qU()-1;
qg &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qV[u].count()));
for(int v:z4[u]){
qV[v]|=qV[u];
qV[v].set(u);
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
Sol eval(const qD& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
zh context=0;
bitset<qx> Qh;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zx[u].z1;
context+=zx[u].zD;
value.qe=value.qe+zq[q8][u];
q8=u;
}
return value;
}
void qO(const qD& qc){
Sol v=eval(qc);
if(v.qi<z6.qi){
z6=v;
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
vector<int> qI(n),qu(n),q5(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qu[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q5[qB]=q5[qB&(qB-1)]+zx[__builtin_ctz(qB)].zD;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qu[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q5[qB]*zx[u].z1);
}
}
qD zC;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qu[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qI[u]&~qB)&&tail[qB]==tail[qd]+q5[qB]*zx[u].z1){
zC.push_back(u);
qB=qd;
break;
}
}
}
qO(zC);
if(n>11)return false;
zC.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int zw,Sol cur,int qS)->void{
if((++calls&4095)==0&&qy()>zK*.55) done=false;
if(!done)return;
if(zw==all){
if(cur.beats(qa)) qO(zC);
return;
}
for(int s=qu[zC.size()]&~zw;s;s&=s-1){
int u=__builtin_ctz(s),qd=zw|(1<<u);
zh qi=cur.qi+q5[zw]*zx[u].z1;
if(qI[u]&~zw||qi+tail[qd]>qj)continue;
zC.push_back(u);
visit(visit,qd,{qi,cur.qe+zq[qS][u]},u);
zC.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qD qX(const qD& hint,bool qh,double focus){
vector<int> Qb(n),rel(n),QE(n),qR(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qb[u]=qh?n-1-Lo[u]:Hi[u];
++QE[Qb[u]];
qR[u]=(qh?z4[u]:pre[u]).size();
}
for(int i=0,zn=0;i<n;++i){
zn+=QE[i];
QE[i]=i+1-zn;
}
qD result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||Qb[u]>bound)continue;
Link zR=qh?zq[u][q8]:zq[q8][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qq/qm-rho*zR.zu)+.04*zW());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qh?pre[pick]:z4[pick])) --qR[v];
for(int j=i+1;j<Qb[pick];++j) --QE[j];
result.push_back(pick);
q8=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qD cover(bool qh=false){
qD qs(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qz)->bool{
for(int v:(qh?pre[u]:z4[u])) if(Qa[v]!=qz){
Qa[v]=qz;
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
qD contract(qD qs,bool qh,bool& unique){
vector<zE> size(zx,zx+n);
vector<qD> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qD qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zh zz=u<0?0:zS(size[u],size[v]);
if(u<0||(qh?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qW:q7[qs[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qh) reverse(qW.begin(),qW.end());
return qW;
}
void Qp(const qD& a,const qD& b,double zl,int Qt){
if(a.empty()||b.empty()||qy()>=zl)return;
const qD* ze[2]={&a,&b};
int QR[qx],where[qx],qI[qx]={};
int count[2]={int(a.size()),int(b.size())};
zh zD[2][qx]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QR[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zx[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zn=(count[0]+1)*stride;
struct Step{ zh qH; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(zn);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zO=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*ze[s])[index],to=at+(s?1:stride);
if(zO<Lo[u]||zO>Hi[u]||qI[u]>zO-index||grid[to].low==INF)continue;
zh qp=zx[u].z1*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qp);
state.move[state.qR++]={qp,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qu=qj-zi-grid[0].low;
qD qc;
for(int at=0;at!=zn-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qO(qc);
if(Qu<0)return;
vector<array<double,2>> value(zn);
double zJ=1,low=1,high=0;
for(int it=0;it<Qt&&qy()<zl;++it){
double qm=max(1,Q+qa.qe.qq);
auto zR=[&](int u,int v){ return zq[u][v].qq/qm-zq[u][v].zu*rho; };
for(int at=zn-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& za=grid[x.to];
double future=za.qR ? -1e100:0.;
for(int h=0;h<za.qR;++h)
future=max(future,zR(x.u,za.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qH*zp;
}
}
int q8=n;
zh qL=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zn-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zR(q8,cell.move[1].u)>value[at][0]+zR(q8,cell.move[0].u);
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
qO(qc);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qe.qq==qm)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qD zm,const qD& qd){
int a[3][qx],l[3]={},id[qx],at[qx],need[qx][3]={};
zh sum[3][qx]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zm[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zx[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z1=1;
for(int pass=0;pass<9&&qy()<zK*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qy()>zK*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zh t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qm-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zx[u].zD)*zx[u].z1*zp*z1;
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
Sol r=eval(q);qO(q);
if(r.qi>qj){z1*=10;continue;}
if(z1>1)return false;
if(qm==Q+r.qe.qq)return true;
qm=max(1,Q+r.qe.qq);
}
return false;
}
double qJ[2][qx],QW=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double q8){
double QY[2][qx]={};
for(int h=0;h<Qt&&qy()<q8;h++){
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
void braid(qD zm,const qD& qd,int qA,double z1,double qb,bool rev,double Q2){
int m=zm.size();
if(m<2||m>96||qy()>=qb)return;
int nx[qx],id[qx],Qb[qx],Qn[qx],Qs[qx]={};
qD ze[96];
zE suf[qx];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zm[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zE a=zx[u];if(rev)swap(a.z1,a.zD);
suf[u]=suf[q8]+a;Qs[u]=Qs[q8]+1;q8=u;
}
}
static zh D[qx][qx],qH[qx][qx];
static double link[qx][qx];
double qm=max(1,Q+max(qa.qe.qq,60000*(n-1)));
zh zc=zi;
for(int i=0;i<m;i++)for(int u:ze[i]){
zc+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].z1;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qV[x])[y]||Qn[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].z1;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zc+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qq/qm-e.zu*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?qV[j][i]:qV[i][j])||Qn[i]+1>Qb[j]||Qn[j]>Qb[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qx][qx],Z[qx][qx],P[qx][qx];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zp*n*z1;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:qV[p])[q]||Qn[p]+1>Qb[q]||Qn[q]>Qb[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qS,q8;zh qp;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qA*n);
State first{};first.alt=nil;first.top={0,-1,n,zc};
for(int i=0;i<m;i++)first.Qy[i]=ze[i][0];
vector<State> qT(1,first),zT;
int size=1;while(size<2*m*qA)size*=2;
vector<int> qz(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qA);
uint64_t QN[qx],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QN[i]=zv;}
double Zd=z1*zp;
double bias[qx];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qy()>qb)return;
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
for(int v:(rev?z4[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qp+c<=qj?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qp+c<=qj?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qS,u,q.qp+c};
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
zT.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zT[j];
t=qT[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q8});e->qS=hist.size()-1;
}
}
qT.swap(zT);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
qD qc;
for(int k=e.qS;k>=0;k=hist[k].qS)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qO(qc);
}
}
bool QH(){
qD ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qO(qX(ql,false,0));
qO(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qD qs=cover();
qD qd(n,-1),zm;
for(int u=0;u<n;++u){
if(qs[u]<0) zm.push_back(u);
else qd[qs[u]]=u;
}
if(zm.size()==1)return qa.qi<=qj;
if(zm.size()==3&&weave(zm,qd))return true;
int z5=0;
for(int u=0;u<n;u++)z5+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z5>60*n){
int m=zm.size();
int qA=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qy()<1.6;z++){
braid(zm,qd,z?qA:qA/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qD ze[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qd[u]) ze[s].push_back(u);
Qp(ze[0],ze[1],min(zK*.65,qy()+.25),22);
}
if(zd)return false;
qD z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qy()<zK*.25;++mode){
bool back=mode%2;
qD forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z4[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qD qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qc[i]]=i;
Sol v=eval(qc);
qO(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qO(qX(qc,back,0));
qO(qX(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zS(zx[x],zx[y])>0;});
qO(qX(ql,false,0));
qO(qX(ql,true,0));
return false;
}
bool Qm=false;
qD matching(double qm,double z1,double noise,double qb,const vector<qD>& pieces={}){
const bool q3=!pieces.empty();
int m=q3?int(pieces.size()):n+1;
auto expand=[&](const qD& qd){
qD qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q3) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qp=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qp(u,v)=1e10;continue;}
if(q3){
Link e=zq[pieces[u].back()][pieces[v].front()];
qp(u,v)=rho*e.zu-e.qq/qm;
continue;
}
double w=rho*zq[u][v].zu-zq[u][v].qq/qm;
if(u<n&&v<n){
if(qV[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z1*max(0LL,-zS(zx[u],zx[v]))*zp;
}
qp(u,v)=w+noise*zW()/n;
}
vector<int> zV(m,-1),qd(m,-1),qS(m);
vector<double> zj(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zt=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zH=-1;
double QJ=0;
while (u!=-1){
double zc=u==QG?0:QJ-qp(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zc+qp(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qS[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zV[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zt+1e-12)return false;
QJ=qE[v];
done[v]=1;
zH=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qE[j]-QJ;
while (zH>=0){
u=qS[zH];
zV[zH]=u;
swap(qd[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qy()>=qb)return{};
if(!augment(row))return{};
}
if(zd&&z1==0&&noise==0&&qm==Q+qa.qe.qq){
double internal=0;
if(q3) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zq[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qq/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qy()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qp(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z6.qi*zp;
if(Q1<=qa.q1()+1e-12)return;
vector<int> cycle;
bitset<qx> Qh;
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
qO(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qy()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zt=qp(u,v)-zj[v]+Q1-qa.q1();
if(augment(u,zt)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zj=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q3&&leafBound<=qa.q1()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z7(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(z7[i]<0){
for(int j=i;z7[j]<0;j=qd[j]) z7[j]=zk;
++zk;
}
priority_queue<Join> Q3;
auto qP=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qd[u],y=qd[v];
Q3.push({qp(u,y)+qp(v,x)-qp(u,x)-qp(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zk>1){
if(qy()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z7[u]==z7[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qP(u,i);qP(v,i); }
}
return expand(qd);
}
void zL(double qb){
if(n<12)return;
vector<double> z8(n);
qD cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qy()<qb;++iter){
double qm=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zo(min(n,120)));
int center=zo(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zq[u][v].qq/qm-rho*zq[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=zW();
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
bitset<qx> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qD> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qO(matching(qm,0.,0.,min(qb,qy()+.014),QO));
}
}
struct Node{
zh zD,zZ;
int begin,end;
};
struct Edge{
int u,to;
zh qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.q1()+1e-11;
}
void zg(vector<Node>& qN,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QL=[&](const qD& zC,zh=INF){
if(qM) qO(qD(zC.rbegin(),zC.rend()));
else qO(zC);
};
int end=qN.size()-1;
qN[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qF=qN[i];
int qO=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(qN[x.to].zZ==INF)continue;
x.qH+=qN[x.to].zZ;
qF.zZ=min(qF.zZ,x.qH);
qe[qO++]=x;
}
qF.end=qO;
for(int j=qF.begin;j<qF.end;++j) qe[j].qH-=qF.zZ;
}
if(qN[0].zZ>=INF)return;
const zh Qj=qj-zi-qN[0].zZ;
qD qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qN[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qj);
if(Qj<0)return;
vector<zh> QF(qN.size(),INF);
QF[0]=0;
int zw=0;
for(int i=0;i<end;++i){
auto& qF=qN[i];
int begin=qF.begin;
qF.begin=zw;
if(QF[i]<=Qj) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zh qp=QF[i]+x.qH;
if(qp>Qj)continue;
QF[x.to]=min(QF[x.to],qp);
qe[zw++]=x;
}
qF.end=zw;
}
qe.resize(zw);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qq);
auto zG=[&](int u,int v){
if(qM) swap(u,v);
return zq[u][v].qq/qm-rho*zq[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qy()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qy()>=qb)return;
const auto& qF=qN[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=qN[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zG(x.u,qe[p].u));
x.value=qk-lambda*zp*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zQ=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qF=qN[i];
int Ql=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zG(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zQ+=x.qH;
qq+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Qj;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qF=qN[i];
int Ql=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zG(q8,qe[p].u);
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
QL(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qq
+zp*(double(Qj)-qj-lambda*zQ+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qj&&(lambda==1||zQ==Qj) &&
qm!=max(1,Q+qa.qe.qq)&&pass<4){
qm=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Qj){
lo=lambda; lowGain=qq; lowCost=zQ;
} else{
hi=lambda; highGain=qq; highCost=zQ;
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
if(lambda<=1||qy()>=qb||Qj==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qj-Qj)*zp;
double zH=qa.q1()-q0;
struct Label{ double zG; zh money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qS,zh cash,double qK)->void{
if((++calls&2047)==0&&(qy()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qK>zH+1e-12){
QL(qc);
zH=qa.q1()-q0;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qN[qF].begin;p<qN[qF].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zG(qS,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zp<=zH+1e-12)continue;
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
zh rest=cash-x.qH;
double zI=qK+zG(qS,x.u)-x.qH*zp;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zG>=zI){dominated=true;break;}
if(z.money<=rest&&z.zG<=zI) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zI,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zI);
qc.pop_back();
}
};
explore(explore,0,n,Qj,0.);
}
void QA(double qb){
using Set=bitset<qx>;
if(qg&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qA=0;
for(int u=0;u<n;++u) qA+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qA);
}
if(peak>32&&n>20){
qD qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set zw; uint64_t key; };
uint64_t hashes[qx];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qT(1),zT;
vector<Node> qN(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qz(65536,-1);
int zc=0;
for(int k=0;k<n;++k){
qD qL;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QS=qN.size();
for(const auto& p:qT){
if((zc&255)==0&&(qy()>qb||qe.size()>680000||qN.size()>240000))return;
qN[zc].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.zw[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.zw[u]||(qV[u]&~p.zw).any())continue;
if(++branches>30)return;
Set add=p.zw;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qz[h]==k&&zT[table[h]].zw!=add) h=(h+1)&65535;
if(qz[h]!=k){
if(zT.size()>=25000)return;
qz[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
qN.push_back({qN[zc].zD+zx[u].zD,INF,0,0});
}
qe.push_back({u,QS+table[h],qN[zc].zD*zx[u].z1,0});
}
qN[zc].end=int(qe.size());
++zc;
}
if(zT.empty())return;
qT.swap(zT);
}
if(qy()<qb&&qT.size()==1) zg(qN,qe,qb,false,true);
}
struct zP{
int Q0,Q5,QK,end;
};
struct zN{
qD qG;
int zO[qx];
zE zf[qx];
Sol value;
double qw=0;
zh Qj;
explicit zN(qD zC):qG(move(zC)),value(eval(qG)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zO[u]=k;
zf[k+1]=zf[k]+zx[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q7(zP m) const{
if(qg)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z4[u]) if(zO[v]>=b&&zO[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zO[v]>=b&&zO[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qG[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qG[k]])return false;
}
return true;
}
double test(zP m,double qn,Sol& qZ,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qg&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zh Qe=0;
if(!zd){
zE left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qe=zS(left,middle+right)+zS(middle,right);
}
zh qi=value.qi+Qe;
if(qi>Qj)return qn;
int Qy=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zz=zq[Qy][u]+zq[y][tail]-zq[Qy][x]-zq[v][tail];
if(b==c) zz=zz+zq[v][x]-zq[y][u];
else{
int f=qG[b],l=qG[c-1];
zz=zz+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qe*zp+rho*zz.zu;
if(qi>qj||value.qi>qj)
charge+=qw*zp*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zc=Q+value.qe.qq;
double gainChange=0;
if(zz.qq){
if(zc>0&&zc+zz.qq>0){
double r=double(zz.qq)/zc;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zz.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
qZ={qi,value.qe+zz};
return deltaScore;
}
void apply(zP m,Sol qZ){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qZ;
if(value.beats(qa)||value.qi<z6.qi) qO(qG);
}
void z0(double qb,int sweeps){
Qj=max(qj,value.qi);
qw=value.qi>qj?1e9:0;
qD anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qy()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zo(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qy()>=qb)return;
double qn=1e-13;
Sol qZ;
zP qk{};
auto consider=[&](zP m){
Sol zI;
double d=test(m,qn,zI);
if(d>qn){
qn=d;
qk=m;
qZ=zI;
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
apply(qk,qZ);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qx],inE[qx];
void QQ(){
int z5=0;for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
pr=z5>=70*n&&n>50&&qy()<1.14;
if(pr&&!zd&&qj>=z6.qi&&qj-z6.qi<=qj/82)
QW=clamp(.047*qj/(qj-z6.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qq));
qD s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zS(zx[i],zx[j])>0;});
int loc[qx];
zE cum[qx];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zx[s[i]];}
static float ql[qx][qx];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zu-zq[i][j].qq/qm;
if(!zd){
zE p=zx[i]+zx[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zS(zx[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zS(zx[s[a]],cum[l]-cum[a+1])+zS(cum[b]-cum[l],zx[s[b]]);
if(loc[i]>loc[j])d+=zS(zx[j],zx[i]);
z+=d*zp*.95*QW;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return qV[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qV[j]).any()?0.:-double(ql[i][j]);},zd?.34:.64,15,qy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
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
zP propose(const zN& qc){
int i=zo(n),j=0;
unsigned kind=zo(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zo(wanted.size()),zo(wanted.size()));
j=qc.zO[wanted[z8]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zo(kind>=6?min(33,n):7);
if(zo(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zo(n);
else{
int qC=min(n,kind<11?13:49);
j=i+zo(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z5=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zo(min(z5/2,8));
int right=zo(2)?left:1+zo(min(z5-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zo(min(z5-1,12));
int k=zo(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zN& r,double temp){
int i=zo(n);
int len=1;
if(zo(3)) len+=zo(min(n-i,zo(3)?4:14));
int e=i+len;
const qD& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zO[p]<i) lo=max(lo,r.zO[p]+1);
for(int s:z4[u]) if(r.zO[s]>=e) hi=min(hi,r.zO[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zR=[&](int a,int b){
return zq[a][b].qq*slope-zq[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zE load=r.zf[e]-r.zf[i];
double q9[qx];
zh spare=r.Qj-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qp=zS(r.zf[i]-r.zf[j],load);
q9[j]=qp<=spare?insert(r.at(j-1),u)-qp*zp:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qp=zS(load,r.zf[j+len]-r.zf[e]);
q9[j]=qp<=spare?insert(u,r.at(j+len))-qp*zp:-1e80;
qk=max(qk,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qk) sum+=exp((q9[j]-qk)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,zW()*sum)-q9;
if(j==i||j>hi)return;
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zF(qD a,qD b,bool qh,double qb){
if(a==b||qy()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qx],ib[qx];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qT(1,{0,0}),qd;
vector<Node> qN;
vector<Edge> qe;
qN.reserve(12*n);
qe.reserve(20*n);
qN.push_back({0,INF,0,0});
int index[qx]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qy()>=qb)return;
int q0=qN.size();
qd.clear();
for(auto Q6:qT){
int x=Q6.x,y=Q6.y;
qN[at].begin=int(qe.size());
auto extend=[&](int u){
int zO=qh?n-1-k:k;
if(zO<Lo[u]||zO>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zE q4=zx[u];
if(qh) swap(q4.zD,q4.z1);
if(index[i]<q0){
index[i]=int(qN.size());
qN.push_back({qN[at].zD+q4.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qN[at].zD*q4.z1,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qN[at++].end=int(qe.size());
}
if(qd.empty())return;
qT.swap(qd);
}
zg(qN,qe,qb,qh);
}
void bridge(zN& r,double temp){
int k=zo(n),u=r.qG[k];
bool qh=zo(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zo(adj.size()),zo(adj.size()))],j=r.zO[v];
if(qh) swap(k,j);
if(j==k+1)return;
zP qk{};
Sol pick;
double zK=temp*log(zW());
auto qP=[&](zP m){
Sol val;
double d=r.test(m,zK,val);
if(d>zK){zK=d;qk=m;pick=val;}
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
void Za(zN& qW,double qb,int qo){
double begin=qy();
if(qb<=begin)return;
bool qY=!zd&&z6.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zd&&qg) heat*=.48;
if(!zd&&qg&&!qo) heat=.094/n;
if(!qY&&!zd&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qD checkpoint=qW.qG;
qW.Qj=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qy()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zd?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qg&&!qY){
qD qa=ans;
zF(qa,qW.qG,qo&1,min(qb,qy()+.006));
zF(checkpoint,qW.qG,!(qo&1),min(qb,qy()+.006));
checkpoint=qW.qG;
nextJoin+=.16;
}
qW.qw=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zN(ans);
if(t>.83) qW.Qj=qj;
if(!qY&&!zd){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qg?10:52;
for(int k=0;k<moves;++k) QU(qW,temp*.92);
}
for(int q4=0,zn=qY||zd?1024:448;q4<zn;++q4){
zP move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zt=temp*log(zW());
if(qW.test(move,zt,qZ)>zt) qW.apply(move,qZ);
}
}
}
qD Qo(qD ref,int qC,int qA,bool qM,double z1,
double bias,double qb,bool zU=false){
using zM=uint64_t;
if(qy()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qx],rel[qx],Qb[qx];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qM?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qC,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qM?zq[v][u]:zq[u][v];
return n*(e.qq/qm-rho*e.zu);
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
(qM?qV[v][u]:qV[u][v]))continue;
double z=worth(u,v)-((q4&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q4&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q3((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q3[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Ze{int u,zb;};
struct End{double qK;int u,zb;};
struct Group{zM qB;End qk,qt;};
vector<Ze> history;
history.reserve(2*qA*n);
vector<Group> qv,qd;
const End empty{-1e80,n,-1};
qv.push_back({(zM(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qA*(4*qC+8)) size*=2;
vector<int> QZ(size,-1),qz(size,-1);
vector<zM> keys(size);
qd.reserve(qA*(qC+2));
vector<Node> qN;
vector<Edge> qe;
struct Proposal{int from,u,za;};
vector<Proposal> list;
vector<int> zX;
int Qc=0;
if(zU){
qN.reserve(n*qA+1);
qN.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qA*4));
list.reserve(qA*(qC+2));
zX.resize(qA*(qC+2)+1);
}
const double Zd=(qM?-1.:1.)*n*z1*zp;
for(int k=0;k<n;++k){
if((k&3)==0&&qy()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zM need[64]={},zl[64]={},released=0;
zM full=(zM(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zM(1)<<p;
zl[max(0,Qb[u]-k)]|=zM(1)<<p;
for(int a:(qM?z4[u]:pre[u]))
if(loc[a]>=left) need[p]|=zM(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qv){
zM z3=full&~g.qB;
zM qu=z3&released;
if(!(g.qB&1)) qu&=1;
for(int d=0;d<qC&&qu;++d){
zM Qk=z3&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qu&=Qk;break;}
}
if(!qu)continue;
const double* a=&q3[g.qk.u*(n+1)];
const double* b=&q3[g.qt.u*(n+1)];
zE crossed;
while (qu){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zM bit=zM(1)<<p;
z3^=bit;
if(qu&bit){
qu^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qK+a[u],t=g.qt.qK+b[u];
double value=max(s,t)-Zd*zS(crossed,zx[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zb:g.qt.zb};
zM za=(g.qB|bit)>>1;
int h=int((za*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&qd[QZ[h]].qB!=za) h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;
keys[h]=za;
QZ[h]=int(qd.size());
qd.push_back({za,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qK>e.qk.qK){e.qt=e.qk;e.qk=end;}
else if(end.qK>e.qt.qK) e.qt=end;
}
if(zU) list.push_back({Qc+int(&g-qv.data()),u,QZ[h]});
}
}
crossed=crossed+zx[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qA){
nth_element(qd.begin(),qd.begin()+qA,qd.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zU){
zM Qd=(zM(1)<<qC)-1;
for(int i=qA;i<int(qd.size());++i) if(qd[i].qB==Qd){
swap(qd[i],qd[qA-1]);
break;
}
}
qd.resize(qA);
}
if(zU){
int q0=qN.size();
qN.resize(q0+qd.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qd.size());++i){
zM key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qz[h]!=k)return{};
zX[QZ[h]]=q0+i;
}
int it=0;
for(int j=Qc;j<q0;++j){
Node& qF=qN[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.za];
if(to<0)continue;
int u=x.u;
zE q4=zx[u];
if(qM) swap(q4.zD,q4.z1);
qN[to].zD=qF.zD+q4.zD;
qe.push_back({u,to,qF.zD*q4.z1,0});
}
qF.end=qe.size();
}
Qc=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zb});
e.zb=int(history.size())-1;
};
save(g.qk);
if(g.qt.qK>-1e75) save(g.qt);
}
qv.swap(qd);
}
qD qc;
for(int i=qv[0].qk.zb;i>=0;i=history[i].zb) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qO(qc);
if(zU&&qy()<qb) zg(qN,qe,qb,qM);
return qc;
}
void bandSearch(qD zc,int w,double qb){
if(qy()>=qb||zc.empty())return;
vector<Node> qN;
vector<Edge> qe;
qN.reserve(65536);
qe.reserve(230000);
qN.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qx],qI[qx];
for(int k=0;k<n;++k) where[zc[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qy()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zc[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qI[j-left]=qB;
}
int nextLayer=qN.size();
qd.clear();
unsigned qu=0;
for(int i=max(0,left);i<=right;++i){
int u=zc[i];
if(Lo[u]<=k&&k<=Hi[u]) qu|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qN[id].begin=qe.size();
zh zD=qN[id].zD;
unsigned q2=(qB&1)?qu&~qB:qu&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qI[j]&~qB)continue;
int u=zc[left+j],za=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(za)>>w)>(w==7?2:1))continue;
if(lookup[za]<nextLayer){
lookup[za]=qN.size();
qN.push_back({zD+zx[u].zD,INF,0,0});
qd.push_back(za);
}
qe.push_back({u,lookup[za],zD*zx[u].z1,0});
}
qN[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(qN,qe,qb);
}
void remix(const qD& qc,double qb,int Qt){
qD ze[2];
int run=1+zo(6),QR=0;
for(int u:qc){
if(!zo(run)) QR^=1;
ze[QR].push_back(u);
}
Qp(ze[0],ze[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qy()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qN=back?pre:z4;
for(int u:topo){
auto& qe=qN[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zo(i+1)]);
}
qD qc=contract(cover(back),back,unique);
qO(qc);
if(qa.qi>qj) qO(qX(qc,back,0));
}
for(int it=0;qa.qi>qj&&qy()<qb;++it){
if(!q6.empty()){
zN work(q6);
work.z0(min(qb,qy()+.08),12);
if(qa.qi>qj) bandSearch(q6,4,qb);
if(qa.qi>qj&&qy()<qb)
Qo(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qy()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qy()<qb;++t) remix(q6,qb,0);
}
if(qa.qi<=qj)return;
qD qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z4[u]:pre[u];
if(!q2.empty()) qs[u]=q2[zo(q2.size())];
}
qD qc=contract(qs,back,unique);
qO(qc);
for(int dir=0;dir<2;++dir){
qD qZ=qX(qc,dir,0);
qO(qZ);
if(qa.qi<=qj)return;
if(!qZ.empty()&&qy()<qb){
zN repair(qZ);
repair.z0(min(qb,qy()+.04),8);
}
}
}
}
qD bundles(const qD& Qd,double jitter,bool inverse){
struct Block{
qD qc;
int rel,Qb;
double center;
bitset<qx> in,qS,qd;
};
vector<Block> q7(n);
int zV[qx],Qq[qx];
for(int k=0;k<n;++k){
int u=Qd[k];
zV[u]=u;
Qq[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qS=qV[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zq[u][v].qq/max(1.,Q+88000.*(n-1))-zq[u][v].zu*rho);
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
double zJ=zz+.27*qK+jitter*(zW()-.5);
zJ-=.12*abs(Qq[u]-Qq[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto z4=(x.qd|y.qd)&~all;
if((pre&z4).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z4.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qS=pre;x.qd=z4;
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
return qX(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qy()>=stop)return;
double begin=qy();
int tries=0;
static int ban[qx][qx];
static int qz=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qx]={},in[qx]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qq*denom-z.zu*rho;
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
int z5=0; for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
bool narrow=z5<n*100;
double qm=heat/n;
int Qh[qx]={},Zc=0;
qD qv=ans;
double qS=qa.q1();
static float qp[qx][qx];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qp[i][j]=w(i,j);
static float qr[qx][qx];
vector<pair<int,int>> touched;
auto zn=[&](const qD& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qp[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qv[k-1],v=qv[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qp[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zY=0,q5=6;
zN QD(ans);
double QB=0;
while(qy()<stop){
double rent=0;
if(QW>1){
qS=QD.value.q1()-QB;
rent=(QW-1)*zp*clamp(6.2*(stop-qy())/(stop-begin)-.54,0.,1.);
}
zN r=QD;
double z2=QB,zB=0;
qD branch;
double zA=-1e90;
double zy=qa.q1();
++tries;++qz;
int op=0;
double ticket=zW()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zo(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zo(2);
double zs=qm*(.3+zW())*(1.25-.82*(qy()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zo(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zO[list[zo(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zo(n+1-l);
if(zo(2))cut+=l;
}
for(int z=op==1?2+zo(14):0;z>0;--z){
int k=1+zo(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qw=3;
if((zd||qg)&&n>=60&&tries%51==25&&qy()+.012<stop){
auto switchPairs=[&](){
struct Ch{int i,j;double qN,bid;};
vector<Ch> opt,pool;
int len=min(n,32+zo(min(156,n-30)));
int a=clamp(cut-zo(len),0,n-len);
int b=a+len;
double noise=(zW()*.18+.045)/n;
for(int i=a;i<b;i++){
int u=r.at(i-1),v=r.at(i);
for(int j=i+2;j<=b;j++){
int x=r.at(j-1),y=r.at(j);
double qN=qp[u][y]+qp[x][v]-qp[u][v]-qp[x][y];
if(qN<-.36/n)continue;
if(u!=n&&y!=n&&(qV[u][y]||Lo[u]+1>Hi[y]||Lo[y]>Hi[u]+1))continue;
if(qV[x][v]||Lo[x]+1>Hi[v]||Lo[v]>Hi[x]+1)continue;
pool.push_back({i,j,qN,qN+noise*zW()});
}
}
sort(pool.begin(),pool.end(),[](auto x,auto y){return x.bid>y.bid;});
bitset<qx> zw;
int mate[qx];iota(mate,mate+n+1,0);
for(auto e:pool)if(!zw[e.i]&&!zw[e.j]){
opt.push_back(e);zw[e.i]=zw[e.j]=true;
if(opt.size()==16)break;
}
int m=opt.size();if(m<2)return;
int cross[16]={};
for(int i=0;i<m;i++)for(int j=0;j<m;j++)if(i!=j){
int x=opt[i].i,y=opt[i].j;
if((x<opt[j].i&&opt[j].i<y)!=(x<opt[j].j&&opt[j].j<y))cross[i]|=1<<j;
}
static unsigned char good[65536];good[0]=1;
static double qN[65536];qN[0]=0;
vector<pair<double,int>> cand;
for(int s=1;s<(1<<m);s++){
int i=__builtin_ctz(s),u=s&(s-1);
qN[s]=qN[u]+opt[i].qN;
good[s]=0;
if(__builtin_parity(s))continue;
for(int r=u&cross[i];r;r&=r-1)good[s]^=good[u^(r&-r)];
if(good[s]&&qN[s]>-(zd?.085:.24)/n)cand.emplace_back(qN[s],s);
}
if(cand.size()>80){nth_element(cand.begin(),cand.begin()+80,cand.end(),greater<>());cand.resize(80);}
for(auto [qq,s]:cand){
for(int i=0;i<m;i++)if(s>>i&1)swap(mate[opt[i].i],mate[opt[i].j]);
qD q=qv;
int j=mate[a];for(int k=a;k<b&&j<b;k++,j=mate[j+1])q[k]=qv[j];
for(int i=0;i<m;i++)if(s>>i&1)swap(mate[opt[i].i],mate[opt[i].j]);
Sol e=eval(q);
if(e.qi<=qj&&e.q1()-zn(q)>max(zA,qS-.105/n)){
qO(q);zB=zn(q);zA=e.q1()-zB;branch=move(q);
}
}
};
switchPairs();
}
if(QW>1||(!narrow&&zo(8))){
struct Q9{
zN r;
int Qk;
double qw;
};
struct Pick{
zP m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Q9> qT,QC;
qT.reserve(10);QC.reserve(10);
qT.push_back({QD,cut,QB});
double QV=.81+.14*zW();
int Qi=4+zo(4);
static int Qa[qx][qx];
for(int z=0;z<min(Qv,17)&&qy()<stop;z++){
Pick top[10];int num=0;
double qn=qS-.24/n;
for(int j=0;j<int(qT.size());j++){
auto& qF=qT[j];auto& p=qF.r;
int k=qF.Qk;
Qa[p.at(k-1)][p.at(k)]=qz;
double zc=p.value.q1()-qF.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qz)return;
zh Qe=mode==0?0:zS(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qi+Qe>qj)return;
double q=zc+qp[l][y]+qp[m][t]+qp[h][x]-qp[l][x]-qp[m][y]-qp[h][t]-Qe*zp;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qe-QD.value.qi);
if(val+.3*zs<=qn)return;
val+=.3*zs*zW();
if(val<=qn)return;
int zO=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zO=r;break;}
if(zO<num&&val<=top[zO].qK)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qe,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qw+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zO==num)num=min(num+1,Qi);
while(zO&&top[zO-1].qK<val){top[zO]=top[zO-1];zO--;}
top[zO]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qK;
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
add(p.zO[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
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
for(int u:outE[p.qG[k-1]]){
int i=p.zO[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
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
if(zd)enumerate(integral_constant<int,0>{});
else if(qg)enumerate(integral_constant<int,1>{});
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
if(qK>max(zA,qS-.16/n)){zA=qK;branch=row.qG;zB=p.tax;}
}
if(qa.q1()>zy+1e-12)break;
qT.swap(QC);
}
}else
for(int t=0;t<Qv&&qy()<stop;t++){
zP qk{};
Sol qZ;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zb=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zP QT{};
double bias=.019/n;
auto qP=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qz||ban[y][q]==qz)return;
double zz=qp[l][u]+qp[y][q]-qp[l][x]-qp[z][q];
if(b==c)zz+=qp[z][x]-qp[y][u];
else zz+=qp[z][r.qG[b]]+qp[r.qG[c-1]][x]-qp[y][r.qG[b]]-qp[r.qG[c-1]][u];
zE X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zh dc=zS(X,Y+Z)+zS(Y,Z);
zh qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qq=zz-zp*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qq<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qz)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qG[b]]==qz||ban[r.qG[c-1]][x]==qz)return;
check(z,r.qG[b],a+d-c);check(r.qG[c-1],x,a+d-b);
}
double ql=qq+min(floorGap,weak)*credit+zs*zW();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zb){
third=qt;qt=zb;zb=ql;QT=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zo(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zc)return;
Qh[i]=Zc;zb=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qG[a-k]]<b-k)break;
qP({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qG[a+k]]>a)continue;
qP({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qG[b-k-1]]<b-1)continue;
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
if(zb>-1e8){
double merit=zb+min(bias,.23*(zb-qt+(close?0:zb-third)));
if(merit>high){
high=merit;qk=QT;qZ=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Zc;
int rad=narrow?17:close?7:zo(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zO[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zO[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qz;
auto [a,b,c,d]=qk;
auto qw=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z2-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qk,qZ);
z2+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.q1()>zy+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.q1()-z2>zA&&r.value.q1()-z2>qS-.175/n){
zA=r.value.q1()-z2;zB=z2;branch=r.qG;
}
if(r.value.q1()<zy-1./n)break;
cut=qd;
}
if(!qg&&tries%87==0)zF(ans,r.qG,zo(2),stop);
bool win=qa.q1()>zy+1e-12;
if(win){zY=0;q5=max(6,q5-2);}
else if(++zY%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zA>qS?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qv=ans;QD=zN(ans);QB=zn(ans);qS=qa.q1()-QB;
}else if(zA+zB>zy-.86/n&&zA>qS+drift*log(zW())){
qv=move(branch);qS=zA;QB=zB;QD=zN(qv);
}
if(zY&&zY%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zo(n-1),u=qv[j-1],v=qv[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QB=zn(qv);qS=QD.value.q1()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zK-.015;
double qf=min(hard,max(qy()+.75,zK*.35));
if(!qg) QA(min(hard*.2,qy()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qg)qf=hard-.02;
if(range>=n*95&&(qg||zd))qf=min(qf,qy()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qy()>=qf)return;
QQ();
if(qg){
qO(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zd){
for(int t=0;t<3&&!Qm&&qy()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qO(matching(denom,0.,0.,min(qf*.30,qy()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qm)return;
zN Zb(ans);
Zb.z0(min(qf,qy()+.14),16);
if(zd&&qg) zL(min(qf,qy()+.65));
int z5=0;
for(int u=0;u<n;++u) z5+=Hi[u]-Lo[u];
bool zA=!qg&&z5<75*n;
qD Qg=q6;
if(!qg&&z6.qi<qj-qj/200){
for(int q4=0;q4<4&&qy()<qf*.13;++q4){
qD qc=bundles(q4<2?q6:ans,.02+q4*.019,q4%2);
if(eval(qc).qi>qj)continue;
zN zv(qc);
qO(qc);
zv.z0(min(qf,qy()+.023),5);
zF(ans,zv.qG,q4%2,min(qf,qy()+.012));
}
}
double QX=qa.q1();
int zY=0;
for(int qo=0;qy()<qf;++qo){
if(qa.q1()>QX+1e-8){QX=qa.q1();zY=0;}
else ++zY;
if(zY>=5&&qy()>.94&&(n<=68||z5<=9*n))break;
bool qY=!zd&&z6.qi>=qj-qj/200;
if(zA&&!qY&&qy()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qD zv=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qy()+.50),true);
if(eval(zv).qi<=qj){
zN tune(zv);
tune.z0(min(qf,qy()+.03),5);
}
}
if(!qg&&qy()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qy()+(qY?.25:.12)));
}
if(qY&&!qg&&qy()<qf){
int qC=qo%3==0?14:qo%3==1?21:10;
int qA=min(520,106000/n);
Qo(qo%3==0?q6:ans,qC,qA,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qy()+.49),true);
}
if(qo&&!qg){
double qb=min(qf,qy()+.035);
for(int k=0;k<3&&qy()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zd&&qg&&qo) zL(min(qf,qy()+.15));
qD old=ans;
qD qc=ans;
if(qo%4==2&&(qY||qg||qo>4)){
qD qt=(!qY&&!qg)?
bundles(q6,.1,zo(2)):qX(q6,zo(2),.6+zW()*2.);
Sol v=eval(qt);
if(v.qi<=qj){
qO(qt);
qc=move(qt);
} else if(qY) qc=q6;
}
if(qo&&qg&&qo%3==1){
qD qt=matching(max(1,Q+qa.qe.qq),zd?0.:5.,.02*zW(),min(qf,qy()+.12));
if(eval(qt).qi<=qj){
qO(qt);
qc=move(qt);
}
}
zN work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zd&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qg) slice*=.45;
if(zA&&!qY) slice*=.68;
double reserve=qg?0.:.10;
Za(work,min(qf-reserve,qy()+slice),qo);
if(!qg&&qy()<qf){
double qb=min(qf,qy()+.050);
zF(ans,work.qG,qo&1,qb);
zF(ans,Qg,!(qo&1),qb);
zF(ans,old,qo&1,qb);
Qg=work.qG;
}
if(qy()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zN polish(ans);
polish.z0(min(qf,qy()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zf(zK-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
