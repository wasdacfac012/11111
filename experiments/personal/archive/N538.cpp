#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qD = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qu = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q2 = Clock::now();
double zJ = 4.30;
double qw(){ return chrono::duration<double>(Clock::now()-Q2).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zr(int count){ return (uint64_t(rng())*count)>>32; }
double z9(){ return (rng()+0.5)/4294967296.; }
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
zh qT(bool QQ=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zh value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qd();
}
if(!QQ)return value;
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
int qq=0,zu=0;
Link operator+(Link b) const{ return{qq+b.qq,zu+b.zu}; }
Link operator-(Link b) const{ return{qq-b.qq,zu-b.zu}; }
};
struct zC{
zh zB=0,z0=0;
zC operator+(zC b) const{ return{zB+b.zB,z0+b.z0}; }
zC operator-(zC b) const{ return{zB-b.zB,z0-b.z0}; }
};
zh zQ(zC a,zC b){ return b.zB*a.z0-a.zB*b.z0; }
int n,Q,Lo[qu],Hi[qu];
zh qi,zi;
double zo;
zC zw[qu];
Link zp[qu][qu];
qD pre[qu],zV[qu],topo;
bitset<qu> q3[qu],succs[qu];
bool qh=true,zn=true;
struct Sol{
zh qj=INF;
Link qe;
double zb() const{
return log(max(1e-100,double(Q+qe.qq))) - qj*zo - qe.zu*rho;
}
bool beats(const Sol& qv) const{
if(qj==INF)return false;
if(qj>qi||qv.qj>qi)return qj<qv.qj;
return zb()>qv.zb()+1e-13;
}
};
Sol qa,z5;
qD ans,q6;
bool readProblem(){
n=zq.qT();
if(n<1||n>=qu)return false;
zh zE=zq.qT();
qi=zq.qT();
zo=1./qi;
for(int i=0;i<n;++i){
Q+=zq.qT(true);
zw[i]={zq.qT(),zq.qT()};
zi+=zE*zw[i].z0+zq.qT()*zw[i].zB;
if(zQ(zw[i],zw[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qq=zq.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zu=zq.qT(true);
int m=zq.qT();
qh=(m==0);
while (m--){
int u=zq.qT()-1,v=zq.qT()-1;
zV[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qT()-1;
Hi[u]=zq.qT()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:zV[u]){
q3[v]|=q3[u];
q3[v].set(u);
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
bitset<qu> Qm;
int q9=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qm[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qm[v])return{};
Qm.set(u);
value.qj+=context*zw[u].z0;
context+=zw[u].zB;
value.qe=value.qe+zp[q9][u];
q9=u;
}
return value;
}
void qO(const qD& qc){
Sol v=eval(qc);
if(v.qj<z5.qj){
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
vector<int> qJ(n),qy(n),q5(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qy[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q5[qB]=q5[qB&(qB-1)]+zw[__builtin_ctz(qB)].zB;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qy[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q5[qB]*zw[u].z0);
}
}
qD qZ;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qy[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qJ[u]&~qB)&&tail[qB]==tail[qd]+q5[qB]*zw[u].z0){
qZ.push_back(u);
qB=qd;
break;
}
}
}
qO(qZ);
if(n>11)return false;
qZ.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qG)->void{
if((++calls&4095)==0&&qw()>zJ*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qO(qZ);
return;
}
for(int s=qy[qZ.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zh qj=cur.qj+q5[z4]*zw[u].z0;
if(qJ[u]&~z4||qj+tail[qd]>qi)continue;
qZ.push_back(u);
visit(visit,qd,{qj,cur.qe+zp[qG][u]},u);
qZ.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qD qV(const qD& hint,bool qg,double focus){
vector<int> Qa(n),rel(n),QI(n),qR(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qa[u]=qg?n-1-Lo[u]:Hi[u];
++QI[Qa[u]];
qR[u]=(qg?zV[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QI[i];
QI[i]=i+1-zA;
}
qD result;
int q9=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QI[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||Qa[u]>bound)continue;
Link zP=qg?zp[u][q9]:zp[q9][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qq/qm-rho*zP.zu)+.04*z9());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qg?pre[pick]:zV[pick])) --qR[v];
for(int j=i+1;j<Qa[pick];++j) --QI[j];
result.push_back(pick);
q9=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qD cover(bool qg=false){
qD qp(n,-1),Qe(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qg?pre[u]:zV[u])) if(Qe[v]!=qA){
Qe[v]=qA;
if(qp[v]<0||self(self,qp[v],qA)){
qp[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qp;
}
qD contract(qD qp,bool qg,bool& unique){
vector<zC> size(zw,zw+n);
vector<qD> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qD qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
zh zz=u<0?0:zQ(size[u],size[v]);
if(u<0||(qg?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qp[u]<0?qU:q8[qp[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qp[u]>=0) size[qp[u]]=size[qp[u]]+size[u];
for(int& p:qp) if(p==u) p=qp[u];
}
if(qg) reverse(qU.begin(),qU.end());
return qU;
}
void Qt(const qD& a,const qD& b,double zl,int Qw){
if(a.empty()||b.empty()||qw()>=zl)return;
const qD* ze[2]={&a,&b};
int QU[qu],where[qu],qJ[qu]={};
int count[2]={int(a.size()),int(b.size())};
zh zB[2][qu]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QU[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zw[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QU[u]!=QU[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zh qH; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(zA);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zx=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*ze[s])[index],to=at+(s?1:stride);
if(zx<Lo[u]||zx>Hi[u]||qJ[u]>zx-index||grid[to].low==INF)continue;
zh qs=zw[u].z0*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qR++]={qs,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qx=qi-zi-grid[0].low;
qD qc;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qO(qc);
if(Qx<0)return;
vector<array<double,2>> value(zA);
double zI=1,low=1,high=0;
for(int it=0;it<Qw&&qw()<zl;++it){
double qm=max(1,Q+qa.qe.qq);
auto zP=[&](int u,int v){ return zp[u][v].qq/qm-zp[u][v].zu*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qR ? -1e100:0.;
for(int h=0;h<zc.qR;++h)
future=max(future,zP(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qH*zo;
}
}
int q9=n;
zh qM=Qx;
qc.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zP(q9,cell.move[1].u)>value[at][0]+zP(q9,cell.move[0].u);
if(cell.move[k].qH>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qH;
q9=x.u;
qc.push_back(q9);
at=x.to;
}
qO(qc);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qq==qm)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qD zm,const qD& qd){
int a[3][qu],l[3]={},id[qu],at[qu],need[qu][3]={};
zh sum[3][qu]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zm[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z0=1;
for(int pass=0;pass<9&&qw()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qw()>zJ*.65)return false;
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
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qm-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zw[u].zB)*zw[u].z0*zo*z0;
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
if(r.qj>qi){z0*=10;continue;}
if(z0>1)return false;
if(qm==Q+r.qe.qq)return true;
qm=max(1,Q+r.qe.qq);
}
return false;
}
double qK[2][qu],QZ=1;
bool pr;
template<class F>void QD(F c,double QA,int Qw,double q9){
double Q1[2][qu]={};
for(int h=0;h<Qw&&qw()<q9;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qk[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q1[1-a][j];
if(q<=qk[9])continue;
int k=9;
while(k&&q>qk[k-1])qk[k]=qk[k-1],k--;
qk[k]=q;
}
double v=qk[9];
for(int k=8;k>=0;k--)v+=(qk[k]-v)*QA;
Q1[a][i]+=(v-Q1[a][i])*.76;
}
}
memcpy(qK,Q1,sizeof Q1);
}
void braid(qD zm,const qD& qd,int qx,double z0,double qb,bool rev,double Q4){
int m=zm.size();
if(m<2||m>96||qw()>=qb)return;
int nx[qu],id[qu],Qa[qu],Qi[qu],z8[qu]={};
qD ze[96];
zC suf[qu];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zm[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q9=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q9;id[u]=i;
Qa[u]=rev?n-1-Lo[u]:Hi[u];
Qi[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zw[u];if(rev)swap(a.z0,a.zB);
suf[u]=suf[q9]+a;z8[u]=z8[q9]+1;q9=u;
}
}
static zh D[qu][qu],qH[qu][qu];
static double link[qu][qu];
double qm=max(1,Q+max(qa.qe.qq,60000*(n-1)));
zh q7=zi;
for(int i=0;i<m;i++)for(int u:ze[i]){
q7+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].z0;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qi[x]>=Qa[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].z0;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
q7+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qq/qm-e.zu*rho;
}
if(m>=5&&m<=25){
QD([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qi[i]+1>Qa[j]||Qi[j]>Qa[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qu][qu],Z[qu][qu],P[qu][qu];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zo*n*z0;};
auto QA=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||Qi[p]+1>Qa[q]||Qi[q]>Qa[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(QA(u,v),QA(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qG,q9;zh qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Ql[96];uint64_t key;End top,alt;};
struct Zc{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qG,u;};
vector<Record> hist;hist.reserve(2*qx*n);
State first{};first.alt=nil;first.top={0,-1,n,q7};
for(int i=0;i<m;i++)first.Ql[i]=ze[i][0];
vector<State> qS(1,first),zR;
int size=1;while(size<2*m*qx)size*=2;
vector<int> qA(size,-1),who(size);
vector<Zc> buf;buf.reserve(m*qx);
uint64_t QC[qu],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QC[i]=zv;}
double Q8=z0*zo;
double bias[qu];
for(int u=0;u<n;u++)bias[u]=log(z8[u])*Q4/n;
if(efit&&m<=16&&qi-q7>=qi/28){
struct Beam{uint64_t key;int ptr;unsigned short zx[16];float Zi[16];};
struct Linker{float w;int u,Qz;};
struct Bid{uint64_t key;Linker x,y;int par,num;};
static float D0[qu][qu],Diff[qu][qu];
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
D0[u][v]=u==n||v==n||id[u]==id[v]?0.f:float((P[u][v]+min(qi,qH[u][v])*Q8)*n);
}
for(int u=0;u<n;u++)for(int v=0;v<=n;v++)Diff[u][v]=D0[v][nx[u]]-D0[v][u];
int Qb=min(qx*3,9000);
int h=1;while(h<Qb*3)h*=2;
vector<Beam> qG(1),work;
Beam& zE=qG[0];
zE.key=zE.ptr=0;
for(int i=0;i<m;i++){
zE.zx[i]=first.Ql[i];zE.Zi[i]=0;
for(int j=0;j<m;j++)zE.Zi[i]+=D0[first.Ql[i]][first.Ql[j]];
}
Linker blank{-1e20f,n,-1};
vector<array<Linker,2>> qt(1,array<Linker,2>{{{0,n,-1},blank}}),later;
vector<Bid> board(h);
vector<int> Q7(h,-1),open;
qD guard[qu];
for(int i=0;i<n;i++)for(int u:(rev?zV[i]:pre[i]))if(id[i]!=id[u])guard[i].push_back(u);
double st=qw(),eff=0;
int goal=Qb;
for(int k=0;k<n;k++){
if(qw()>=qb)return;
if(k>=14&&k%7==0)goal=clamp(int(min(double(Qb),.94*max(0.,qb-qw())*eff/((qw()-st)*(n-k)))),64,Qb);
eff+=qG.size();open.clear();
for(int z=0;z<int(qG.size());z++){
auto &qp=qG[z];auto &a=qp.zx;
auto [x,y]=qt[z];
int urgent=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qa[a[i]]<=k){
if(urgent>=0||Qa[a[i]]<k){urgent=-2;break;}urgent=i;
}
if(urgent==-2)continue;
for(int i=urgent>=0?urgent:0;i<(urgent>=0?urgent+1:m);i++){
int u=a[i];if(u==n||Qi[u]>k)continue;
uint64_t key=qp.key^QC[u];
int Qn=key&(h-1);Bid& b=board[Qn];
float p=x.w+float(n*link[x.u][u]),q=y.w+float(n*link[y.u][u]);
float s=max(p,q)+float(n*bias[u])-qp.Zi[i];
if(Q7[Qn]==k&&s<=(key==b.key?b.y.w:b.x.w))continue;
bool ok=true;
for(int v:guard[u])if(z8[a[id[v]]]>=z8[v]){ok=false;break;}
if(!ok)continue;
Linker e{s,u,p>=q?x.Qz:y.Qz};
if(Q7[Qn]!=k||b.key!=key){
if(Q7[Qn]!=k)open.push_back(Qn);
Q7[Qn]=k;b={key,e,blank,z,i};
}else if(s>b.x.w)b.y=b.x,b.x=e;else b.y=e;
}
}
if(open.empty())return;
if(int(open.size())>goal){
nth_element(open.begin(),open.begin()+goal,open.end(),[&](int i,int j){return board[i].x.w>board[j].x.w;});
open.resize(goal);
}
work.resize(open.size());later.resize(open.size());
for(int z=0;z<int(open.size());z++){
auto &b=board[open[z]];auto &u=work[z];
u=qG[b.par];u.key=b.key;
int old=u.zx[b.num],v=nx[old];
u.zx[b.num]=v;
float g=0;
for(int j=0;j<m;j++){
int r=u.zx[j];u.Zi[j]+=Diff[old][r];g+=D0[v][r];
}
u.Zi[b.num]=g;
later[z]={b.x,b.y};
for(auto& x:later[z])if(x.w>-1e15f){
hist.push_back({x.Qz,x.u});x.Qz=hist.size()-1;
}
}
work.swap(qG);later.swap(qt);
}
for(auto a:qt[0])if(a.Qz>=0){
qD qZ;
for(int j=a.Qz;j>=0;j=hist[j].qG)qZ.push_back(hist[j].u);
if(!rev)reverse(qZ.begin(),qZ.end());
qO(qZ);
}
return;
}
for(int k=0;k<n;k++){
if(qw()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Ql;
int Qj=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qa[a[i]]<=k){
if(Qj!=-1||Qa[a[i]]<k){Qj=-2;break;}
Qj=i;
}
if(Qj==-2)continue;
for(int i=Qj<0?0:Qj;i<(Qj<0?m:Qj+1);i++){
int u=a[i];if(u==n||Qi[u]>k)continue;
bool ok=true;
for(int v:(rev?zV[u]:pre[u]))if(z8[a[id[v]]]>=z8[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qi?p.top.val+link[p.top.q9][u]:-1e90;
double y=p.alt.qs+c<=qi?p.alt.val+link[p.alt.q9][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Q8+bias[u]-hold,q.qG,u,q.qs+c};
uint64_t key=p.key^QC[u];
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
if(int(buf.size())>qx){
nth_element(buf.begin(),buf.begin()+qx,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qx);
}
zR.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zR[j];
t=qS[b.src];t.key=b.key;t.Ql[b.i]=nx[t.Ql[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qG,e->q9});e->qG=hist.size()-1;
}
}
qS.swap(zR);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qD qc;
for(int k=e.qG;k>=0;k=hist[k].qG)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qO(qc);
}
}
bool QL(){
qD ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qO(qV(ql,false,0));
qO(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qj<=qi;
if(smallProblem())return true;
qD qp=cover();
qD qd(n,-1),zm;
for(int u=0;u<n;++u){
if(qp[u]<0) zm.push_back(u);
else qd[qp[u]]=u;
}
if(zm.size()==1)return qa.qj<=qi;
if(zm.size()==3&&weave(zm,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zm.size();
int qx=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qw()<1.6;z++){
braid(zm,qd,z?qx:qx/3,z==2?1.1:1.,m<=16&&m>=5?(z?3.01:1.12):2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qD ze[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qd[u]) ze[s].push_back(u);
Qt(ze[0],ze[1],min(zJ*.65,qw()+.25),22);
}
if(zn)return false;
qD z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qw()<zJ*.25;++mode){
bool back=mode%2;
qD forest(n,-1);
if(mode==0) forest=qp;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?zV[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qD qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qO(qc);
if(v.qj==qi&&unique)return true;
if(v.qj>qi){
qO(qV(qc,back,0));
qO(qV(qc,!back,0));
}
if(qa.qj<=qi&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zw[x],zw[y])>0;});
qO(qV(ql,false,0));
qO(qV(ql,true,0));
return false;
}
bool Qr=false;
qD matching(double qm,double z0,double noise,double qb,const vector<qD>& pieces={}){
const bool q2=!pieces.empty();
int m=q2?int(pieces.size()):n+1;
auto expand=[&](const qD& qd){
qD qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q2) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q2){
Link e=zp[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zu-e.qq/qm;
continue;
}
double w=rho*zp[u][v].zu-zp[u][v].qq/qm;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z0*max(0LL,-zQ(zw[u],zw[v]))*zo;
}
qs(u,v)=w+noise*z9()/n;
}
vector<int> zU(m,-1),qd(m,-1),qG(m);
vector<double> zj(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QK,double zt=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QK,zG=-1;
double QN=0;
while (u!=-1){
double q7=u==QK?0:QN-qs(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=q7+qs(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qG[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zU[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zt+1e-12)return false;
QN=qE[v];
done[v]=1;
zG=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qE[j]-QN;
while (zG>=0){
u=qG[zG];
zU[zG]=u;
swap(qd[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qw()>=qb)return{};
if(!augment(row))return{};
}
if(zn&&z0==0&&noise==0&&qm==Q+qa.qe.qq){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qq/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Zb=[&](auto&& dfs,int Qy)->void{
if(qw()>=qb||Qy>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qd[i]);
double Q3=log(qm)-1.+Q/qm-sum-z5.qj*zo;
if(Q3<=qa.zb()+1e-12)return;
vector<int> cycle;
bitset<qu> Qm;
for(int i=0;i<m;++i) if(!Qm[i]){
int size=0;
vector<int> QB;
for(int u=i;!Qm[u];u=qd[u]){
Qm.set(u);
++size;
if(!locked[qd[u]]) QB.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qO(expand(qd));
return;
}
if(QB.empty())return;
if(cycle.empty()||QB.size()<cycle.size()) cycle=move(QB);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zj;
int QQ=0;
for(int u:cycle){
if(qw()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zt=qs(u,v)-zj[v]+Q3-qa.zb();
if(augment(u,zt)) dfs(dfs,Qy+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zj=oldPotential;
locked[v]=1;
++QQ;
}
for(int k=0;k<QQ;++k) locked[qd[cycle[k]]]=0;
};
Zb(Zb,0);
if(complete&&!q2&&leafBound<=qa.zb()+1e-11)
Qr=true;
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
Q5.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zk>1){
if(qw()>=qb||Q5.empty())return{};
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
vector<double> z7(n);
qD cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qw()<qb;++iter){
double qm=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zp[u][v].qq/qm-rho*zp[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z9();
switch (iter%4){
case 0: z+=3.*zP(u,v);break;
case 1: z-=2.*max({zP(u,pivot),zP(pivot,u),zP(v,pivot),zP(pivot,v)});break;
case 2: z+=zP(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qu> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qD> QR(1);
for(int i=0;i<n;++i){
if(split[i]) QR.emplace_back();
QR.back().push_back(ans[i]);
}
QR.push_back({n});
qO(matching(qm,0.,0.,min(qb,qw()+.014),QR));
}
}
struct Node{
zh zB,zY;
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
return qa.qj<=qi&&upperLog<=qa.zb()+1e-11;
}
void zg(vector<Node>& qY,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QP=[&](const qD& qZ,zh=INF){
if(qN) qO(qD(qZ.rbegin(),qZ.rend()));
else qO(qZ);
};
int end=qY.size()-1;
qY[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qF=qY[i];
int qO=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(qY[x.to].zY==INF)continue;
x.qH+=qY[x.to].zY;
qF.zY=min(qF.zY,x.qH);
qe[qO++]=x;
}
qF.end=qO;
for(int j=qF.begin;j<qF.end;++j) qe[j].qH-=qF.zY;
}
if(qY[0].zY>=INF)return;
const zh Qb=qi-zi-qY[0].zY;
qD qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QP(qc,qi-Qb);
if(Qb<0)return;
vector<zh> QJ(qY.size(),INF);
QJ[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qF=qY[i];
int begin=qF.begin;
qF.begin=z4;
if(QJ[i]<=Qb) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zh qs=QJ[i]+x.qH;
if(qs>Qb)continue;
QJ[x.to]=min(QJ[x.to],qs);
qe[z4++]=x;
}
qF.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qq);
auto zF=[&](int u,int v){
if(qN) swap(u,v);
return zp[u][v].qq/qm-rho*zp[u][v].zu;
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
x.value=qk-lambda*zo*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zO=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qF=qY[i];
int Qq=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qk){qk=d;Qq=p;}
}
const auto& x=qe[Qq];
zO+=x.qH;
qq+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Qb;
qc.clear();
int q9=n;
for(int i=0;i!=end;){
const Node& qF=qY[i];
int Qq=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(q9,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Qq=p;
}
}
auto& x=qe[Qq];
qc.push_back(x.u);
left-=x.qH;
q9=x.u;
i=x.to;
}
QP(qc,qi-left);
if(full){
double bound=log(qm)-1.+Q/qm+qq
+zo*(double(Qb)-qi-lambda*zO+(lambda-1)*Qb);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Qb&&(lambda==1||zO==Qb) &&
qm!=max(1,Q+qa.qe.qq)&&pass<4){
qm=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Qb){
lo=lambda; lowGain=qq; lowCost=zO;
} else{
hi=lambda; highGain=qq; highCost=zO;
if(lambda==1||zO==Qb)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qi/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qw()>=qb||Qb==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qi-Qb)*zo;
double zG=qa.zb()-q0;
struct Label{ double zF; zh money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qG,zh cash,double qL)->void{
if((++calls&2047)==0&&(qw()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qL>zG+1e-12){
QP(qc);
zG=qa.zb()-q0;
}
return;
}
pair<double,int> Qc[64];
int count=0;
for(int p=qY[qF].begin;p<qY[qF].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zF(qG,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zo<=zG+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&Qc[j-1].first<value){
Qc[j]=Qc[j-1];
--j;
}
Qc[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=Qc[k].second;
const Edge& x=qe[p];
zh rest=cash-x.qH;
double zH=qL+zF(qG,x.u)-x.qH*zo;
bool dominated=false;
int *link=&first[p],Qm=0;
while (*link>=0&&Qm++<32){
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
explore(explore,0,n,Qb,0.);
}
void QE(double qb){
using Set=bitset<qu>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qx=0;
for(int u=0;u<n;++u) qx+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qx);
}
if(peak>32&&n>20){
qD qp=cover();
if(count(qp.begin(),qp.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qu];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qS(1),zR;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int q7=0;
for(int k=0;k<n;++k){
qD qM;
int Qa=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qa;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QV=qY.size();
for(const auto& p:qS){
if((q7&255)==0&&(qw()>qb||qe.size()>680000||qY.size()>240000))return;
qY[q7].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qa;++j) if(!p.z4[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q3[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&zR[table[h]].z4!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zR.size()>=25000)return;
qA[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
qY.push_back({qY[q7].zB+zw[u].zB,INF,0,0});
}
qe.push_back({u,QV+table[h],qY[q7].zB*zw[u].z0,0});
}
qY[q7].end=int(qe.size());
++q7;
}
if(zR.empty())return;
qS.swap(zR);
}
if(qw()<qb&&qS.size()==1) zg(qY,qe,qb,false,true);
}
struct zN{
int Q2,Q6,QO,end;
};
struct zM{
qD qI;
int zx[qu];
zC zf[qu];
Sol value;
double qz=0;
zh Qb;
explicit zM(qD qZ):qI(move(qZ)),value(eval(qI)),Qb(qi){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zx[u]=k;
zf[k+1]=zf[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Za(zN m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:zV[u]) if(zx[v]>=b&&zx[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zx[v]>=b&&zx[v]<c)return false;
}
int QS=(d-c)-(b-a);
if(QS>0){
for(int k=b;k<c;++k) if(k+QS>Hi[qI[k]])return false;
} else if(QS<0){
for(int k=b;k<c;++k) if(k+QS<Lo[qI[k]])return false;
}
return true;
}
double test(zN m,double qn,Sol& qX,bool QM=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qn;
zh Qh=0;
if(!zn){
zC left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qh=zQ(left,middle+right)+zQ(middle,right);
}
zh qj=value.qj+Qh;
if(qj>Qb)return qn;
int Ql=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zz=zp[Ql][u]+zp[y][tail]-zp[Ql][x]-zp[v][tail];
if(b==c) zz=zz+zp[v][x]-zp[y][u];
else{
int f=qI[b],l=qI[c-1];
zz=zz+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qh*zo+rho*zz.zu;
if(qj>qi||value.qj>qi)
charge+=qz*zo*(max(0LL,qj-qi)-max(0LL,value.qj-qi));
int q7=Q+value.qe.qq;
double gainChange=0;
if(zz.qq){
if(q7>0&&q7+zz.qq>0){
double r=double(zz.qq)/q7;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zz.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QM&&!Za(m)))return qn;
qX={qj,value.qe+zz};
return deltaScore;
}
void apply(zN m,Sol qX){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qX;
if(value.beats(qa)||value.qj<z5.qj) qO(qI);
}
void zZ(double qb,int sweeps){
Qb=max(qi,value.qj);
qz=value.qj>qi?1e9:0;
qD anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qw()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qw()>=qb)return;
double qn=1e-13;
Sol qX;
zN qk{};
auto consider=[&](zN m){
Sol zH;
double d=test(m,qn,zH);
if(d>qn){
qn=d;
qk=m;
qX=zH;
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
apply(qk,qX);
Qb=max(qi,value.qj);
}
}
}
}
};
vector<int> outE[qu],inE[qu];
void QT(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qw()<1.14;
if(pr&&!zn&&qi>=z5.qj&&qi-z5.qj<=qi/82)
QZ=clamp(.047*qi/(qi-z5.qj+.001*qi),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qj<=qi)qm=max(qm*.8,double(Q+qa.qe.qq));
qD s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zw[i],zw[j])>0;});
int loc[qu];
zC cum[qu];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qu][qu];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zu-zp[i][j].qq/qm;
if(!zn){
zC p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zQ(zw[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zQ(zw[j],zw[i]);
z+=d*zo*.95*QZ;
}
ql[i][j]=z;
}
if(pr){
QD([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qw()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qK[0][i]+qK[1][j]);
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
zN propose(const zM& qc){
int i=zr(n),j=0;
unsigned kind=zr(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zr(wanted.size()),zr(wanted.size()));
j=qc.zx[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zr(kind>=6?min(33,n):7);
if(zr(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zr(n);
else{
int qC=min(n,kind<11?13:49);
j=i+zr(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zr(min(z3/2,8));
int right=zr(2)?left:1+zr(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zr(min(z3-1,12));
int k=zr(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QX(zM& r,double temp){
int i=zr(n);
int len=1;
if(zr(3)) len+=zr(min(n-i,zr(3)?4:14));
int e=i+len;
const qD& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zx[p]<i) lo=max(lo,r.zx[p]+1);
for(int s:zV[u]) if(r.zx[s]>=e) hi=min(hi,r.zx[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zP=[&](int a,int b){
return zp[a][b].qq*slope-zp[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zC load=r.zf[e]-r.zf[i];
double za[qu];
zh spare=r.Qb-r.value.qj;
za[i]=insert(r.at(i-1),r.at(e));
double qk=za[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qs=zQ(r.zf[i]-r.zf[j],load);
za[j]=qs<=spare?insert(r.at(j-1),u)-qs*zo:-1e80;
qk=max(qk,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qs=zQ(load,r.zf[j+len]-r.zf[e]);
za[j]=qs<=spare?insert(u,r.at(j+len))-qs*zo:-1e80;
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
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zD(qD a,qD b,bool qg,double qb){
if(a==b||qw()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qu],ib[qu];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qu]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qw()>=qb)return;
int q0=qY.size();
qd.clear();
for(auto Q9:qS){
int x=Q9.x,y=Q9.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zx=qg?n-1-k:k;
if(zx<Lo[u]||zx>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q4=zw[u];
if(qg) swap(q4.zB,q4.z0);
if(index[i]<q0){
index[i]=int(qY.size());
qY.push_back({qY[at].zB+q4.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zB*q4.z0,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zg(qY,qe,qb,qg);
}
void bridge(zM& r,double temp){
int k=zr(n),u=r.qI[k];
bool qg=zr(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zx[v];
if(qg) swap(k,j);
if(j==k+1)return;
zN qk{};
Sol pick;
double zJ=temp*log(z9());
auto qP=[&](zN m){
Sol val;
double d=r.test(m,zJ,val);
if(d>zJ){zJ=d;qk=m;pick=val;}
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
void Zd(zM& qU,double qb,int qo){
double begin=qw();
if(qb<=begin)return;
bool qW=!zn&&z5.qj>=qi-qi/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zn&&qh) heat*=.48;
if(!zn&&qh&&!qo) heat=.094/n;
if(!qW&&!zn&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qD checkpoint=qU.qI;
qU.Qb=qW&&qo%3!=0?qi+qi/500:qi;
for(;;){
double t=(qw()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zn?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qW){
qD qa=ans;
zD(qa,qU.qI,qo&1,min(qb,qw()+.006));
zD(checkpoint,qU.qI,!(qo&1),min(qb,qw()+.006));
checkpoint=qU.qI;
nextJoin+=.16;
}
qU.qz=5+200*t*t*t;
if(t>.83&&qU.value.qj>qi) qU=zM(ans);
if(t>.83) qU.Qb=qi;
if(!qW&&!zn){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QX(qU,temp*.92);
}
for(int q4=0,zA=qW||zn?1024:448;q4<zA;++q4){
zN move=propose(qU);
if(!move.end)continue;
Sol qX;
double zt=temp*log(z9());
if(qU.test(move,zt,qX)>zt) qU.apply(move,qX);
}
}
}
qD Qs(qD ref,int qC,int qx,bool qN,double z0,
double bias,double qb,bool zT=false){
using zL=uint64_t;
if(qw()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qu],rel[qu],Qa[qu];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qN?n-1-Hi[u]:Lo[u]);
Qa[u]=min(i+qC,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qN?zp[v][u]:zp[u][v];
return n*(e.qq/qm-rho*e.zu);
};
double row[qu]={},col[qu]={};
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
else if(v==n){ if(Qa[u]<n-1)continue; }
else if(rel[u]+1>Qa[v]||Qa[u]+1<rel[v] ||
(qN?q3[v][u]:q3[u][v]))continue;
double z=worth(u,v)-((q4&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q4&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q2((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q2[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zg{int u,zd;};
struct End{double qL;int u,zd;};
struct Group{zL qB;End qk,qv;};
vector<Zg> history;
history.reserve(2*qx*n);
vector<Group> qt,qd;
const End empty{-1e80,n,-1};
qt.push_back({(zL(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qx*(4*qC+8)) size*=2;
vector<int> Qn(size,-1),qA(size,-1);
vector<zL> keys(size);
qd.reserve(qx*(qC+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zW;
int Qf=0;
if(zT){
qY.reserve(n*qx+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qx*4));
list.reserve(qx*(qC+2));
zW.resize(qx*(qC+2)+1);
}
const double Q8=(qN?-1.:1.)*n*z0*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qw()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zL need[64]={},zl[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zl[max(0,Qa[u]-k)]|=zL(1)<<p;
for(int a:(qN?zV[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qt){
zL z2=full&~g.qB;
zL qy=z2&released;
if(!(g.qB&1)) qy&=1;
for(int d=0;d<qC&&qy;++d){
zL Qp=z2&zl[d];
if(__builtin_popcountll(Qp)>=d+1){qy&=Qp;break;}
}
if(!qy)continue;
const double* a=&q2[g.qk.u*(n+1)];
const double* b=&q2[g.qv.u*(n+1)];
zC crossed;
while (qy){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zL bit=zL(1)<<p;
z2^=bit;
if(qy&bit){
qy^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qL+a[u],t=g.qv.qL+b[u];
double value=max(s,t)-Q8*zQ(crossed,zw[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zd:g.qv.zd};
zL zc=(g.qB|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qd[Qn[h]].qB!=zc) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zc;
Qn[h]=int(qd.size());
qd.push_back({zc,end,empty});
} else{
auto& e=qd[Qn[h]];
if(end.qL>e.qk.qL){e.qv=e.qk;e.qk=end;}
else if(end.qL>e.qv.qL) e.qv=end;
}
if(zT) list.push_back({Qf+int(&g-qt.data()),u,Qn[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qx){
nth_element(qd.begin(),qd.begin()+qx,qd.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zT){
zL Qg=(zL(1)<<qC)-1;
for(int i=qx;i<int(qd.size());++i) if(qd[i].qB==Qg){
swap(qd[i],qd[qx-1]);
break;
}
}
qd.resize(qx);
}
if(zT){
int q0=qY.size();
qY.resize(q0+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zW[Qn[h]]=q0+i;
}
int it=0;
for(int j=Qf;j<q0;++j){
Node& qF=qY[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zc];
if(to<0)continue;
int u=x.u;
zC q4=zw[u];
if(qN) swap(q4.zB,q4.z0);
qY[to].zB=qF.zB+q4.zB;
qe.push_back({u,to,qF.zB*q4.z0,0});
}
qF.end=qe.size();
}
Qf=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.qk);
if(g.qv.qL>-1e75) save(g.qv);
}
qt.swap(qd);
}
qD qc;
for(int i=qt[0].qk.zd;i>=0;i=history[i].zd) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qO(qc);
if(zT&&qw()<qb) zg(qY,qe,qb,qN);
return qc;
}
void bandSearch(qD q7,int w,double qb){
if(qw()>=qb||q7.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qu],qJ[qu];
for(int k=0;k<n;++k) where[q7[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qw()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=q7[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qJ[j-left]=qB;
}
int nextLayer=qY.size();
qd.clear();
unsigned qy=0;
for(int i=max(0,left);i<=right;++i){
int u=q7[i];
if(Lo[u]<=k&&k<=Hi[u]) qy|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zh zB=qY[id].zB;
unsigned q1=(qB&1)?qy&~qB:qy&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qJ[j]&~qB)continue;
int u=q7[left+j],zc=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=qY.size();
qY.push_back({zB+zw[u].zB,INF,0,0});
qd.push_back(zc);
}
qe.push_back({u,lookup[zc],zB*zw[u].z0,0});
}
qY[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(qY,qe,qb);
}
void remix(const qD& qc,double qb,int Qw){
qD ze[2];
int run=1+zr(6),QU=0;
for(int u:qc){
if(!zr(run)) QU^=1;
ze[QU].push_back(u);
}
Qt(ze[0],ze[1],qb,Qw);
}
void rescue(double qb){
for(int k=0;k<90&&qw()<qb&&qa.qj>qi;++k){
bool back=k%2,unique;
auto& qY=back?pre:zV;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qD qc=contract(cover(back),back,unique);
qO(qc);
if(qa.qj>qi) qO(qV(qc,back,0));
}
for(int it=0;qa.qj>qi&&qw()<qb;++it){
if(!q6.empty()){
zM work(q6);
work.zZ(min(qb,qw()+.08),12);
if(qa.qj>qi) bandSearch(q6,4,qb);
if(qa.qj>qi&&qw()<qb)
Qs(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qw()+.25),true);
if(qa.qj<=qi)return;
for(int t=0;t<4&&qw()<qb;++t) remix(q6,qb,0);
}
if(qa.qj<=qi)return;
qD qp(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?zV[u]:pre[u];
if(!q1.empty()) qp[u]=q1[zr(q1.size())];
}
qD qc=contract(qp,back,unique);
qO(qc);
for(int dir=0;dir<2;++dir){
qD qX=qV(qc,dir,0);
qO(qX);
if(qa.qj<=qi)return;
if(!qX.empty()&&qw()<qb){
zM repair(qX);
repair.zZ(min(qb,qw()+.04),8);
}
}
}
}
qD bundles(const qD& Qg,double jitter,bool inverse){
struct Block{
qD qc;
int rel,Qa;
double center;
bitset<qu> in,qG,qd;
};
vector<Block> q8(n);
int zU[qu],Qu[qu];
for(int k=0;k<n;++k){
int u=Qg[k];
zU[u]=u;
Qu[u]=k;
auto& b=q8[u];
b.qc={u};
b.rel=Lo[u];b.Qa=Hi[u];
b.qG=q3[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qv=[&](int u,int v){
return n*(zp[u][v].qq/max(1.,Q+88000.*(n-1))-zp[u][v].zu*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qL=Qv(u,v);
double row=out[0]==v&&out.size()>1?Qv(u,out[1]):Qv(u,out[0]);
double col=in[0]==u&&in.size()>1?Qv(in[1],v):Qv(in[0],v);
double zz=qL-.5*(row+col);
double zI=zz+.27*qL+jitter*(z9()-.5);
zI-=.12*abs(Qu[u]-Qu[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qG&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qG|y.qG)&~all;
auto zV=(x.qd|y.qd)&~all;
if((pre&zV).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qa,y.Qa-len,n-sz-int(zV.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qa=hi;x.in=all;x.qG=pre;x.qd=zV;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qa+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qD hint;
for(auto [t,a]:sorted){
auto& qc=q8[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qV(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qw()>=stop)return;
double begin=qw();
int tries=0;
static int ban[qu][qu];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qu]={},in[qu]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qq*denom-z.zu*rho;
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
int Qm[qu]={},Zf=0;
qD qt=ans;
double qG=qa.zb();
static float qs[qu][qu];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qu][qu];
vector<pair<int,int>> touched;
auto zA=[&](const qD& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qt[k-1],v=qt[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qs[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q5=6;
zM QH(ans);
double QF=0;
while(qw()<stop){
double rent=0;
if(QZ>1){
qG=QH.value.zb()-QF;
rent=(QZ-1)*zo*clamp(6.2*(stop-qw())/(stop-begin)-.54,0.,1.);
}
zM r=QH;
double z1=QF,Qd=0;
qD branch;
double zS=-1e90;
double zy=qa.zb();
++tries;++qA;
int op=0;
double ticket=z9()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qy=4+zr(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qm*(.3+z9())*(1.25-.82*(qw()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zr(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zx[list[zr(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qy);
cut=zr(n+1-l);
if(zr(2))cut+=l;
}
for(int z=op==1?2+zr(14):0;z>0;--z){
int k=1+zr(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qb=qi+qi/800;
r.qz=3;
if(QZ>1||(!narrow&&zr(8))){
struct Zc{
zM r;
int Qp;
double qz;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qL,tax;
};
vector<Zc> qS,QG;
qS.reserve(10);QG.reserve(10);
qS.push_back({QH,cut,QF});
double QY=.81+.14*z9();
int Qo=4+zr(4);
static int Qe[qu][qu];
for(int z=0;z<min(Qy,17)&&qw()<stop;z++){
Pick top[10];int num=0;
double qn=qG-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qF=qS[j];auto& p=qF.r;
int k=qF.Qp;
Qe[p.at(k-1)][p.at(k)]=qA;
double q7=p.value.zb()-qF.qz;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qe[u][v]==qA)return;
zh Qh=mode==0?0:zQ(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qj+Qh>qi)return;
double q=q7+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qh*zo;
double val=q+QY*loss(u,v)-rent*(p.value.qj+Qh-QH.value.qj);
if(val+.3*zs<=qn)return;
val+=.3*zs*z9();
if(val<=qn)return;
int zx=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zx=r;break;}
if(zx<num&&val<=top[zx].qL)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Za(mv))return;
tsol={p.value.qj+Qh,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qz+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zx==num)num=min(num+1,Qo);
while(zx&&top[zx-1].qL<val){top[zx]=top[zx-1];zx--;}
top[zx]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qo)qn=top[num-1].qL;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qu> F,G;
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
add(p.zx[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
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
for(int u:outE[p.qI[k-1]]){
int i=p.zx[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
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
if(zn)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QG.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QG.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QG.back().r;
row.apply(p.m,p.v);
double qL=p.v.zb()-p.tax-rent*(p.v.qj-QH.value.qj);
if(qL>max(zS,qG-.16/n)){zS=qL;branch=row.qI;Qd=p.tax;}
}
if(qa.zb()>zy+1e-12)break;
qS.swap(QG);
}
}else
for(int t=0;t<Qy&&qw()<stop;t++){
zN qk{};
Sol qX;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zd=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zN QW{};
double bias=.019/n;
auto qP=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zz=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zz+=qs[z][x]-qs[y][u];
else zz+=qs[z][r.qI[b]]+qs[r.qI[c-1]][x]-qs[y][r.qI[b]]-qs[r.qI[c-1]][u];
zC X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zh dc=zQ(X,Y+Z)+zQ(Y,Z);
zh qj=r.value.qj+dc;
if(qj>r.Qb)return;
double qq=zz-zo*(dc+3*(max(0LL,qj-qi)-max(0LL,r.value.qj-qi)));
if(qq<=zt)return;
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
double ql=qq+min(floorGap,weak)*credit+zs*z9();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zd){
third=qv;qv=zd;zd=ql;QW=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qm[i]==Zf)return;
Qm[i]=Zf;zd=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Ql=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Ql]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qP({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qP({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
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
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qv+(close?0:zd-third)));
if(merit>high){
high=merit;qk=QW;qX=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Zf;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zx[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zx[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q2,qk.Q6,qk.QO,qk.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qk;
auto qz=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z1-=qz(a)+qz(b)+qz(d)+(b==c?0:qz(c));
r.apply(qk,qX);
z1+=qz(a)+qz(a+d-c)+qz(d)+(b==c?0:qz(a+d-b));
if(qa.zb()>zy+1e-12){break;}
if(t>=1&&r.value.qj<=qi&&r.value.zb()-z1>zS&&r.value.zb()-z1>qG-.175/n){
zS=r.value.zb()-z1;Qd=z1;branch=r.qI;
}
if(r.value.zb()<zy-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zD(ans,r.qI,zr(2),stop);
bool win=qa.zb()>zy+1e-12;
if(win){zX=0;q5=max(6,q5-2);}
else if(++zX%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qG?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qt=ans;QH=zM(ans);QF=zA(ans);qG=qa.zb()-QF;
}else if(zS+Qd>zy-.86/n&&zS>qG+drift*log(z9())){
qt=move(branch);qG=zS;QF=Qd;QH=zM(qt);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qt[j-1],v=qt[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QF=zA(qt);qG=QH.value.zb()-QF;
}
}
reset();
}
void search(){
if(QL()){Qr=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qw()+.75,zJ*.35));
if(!qh) QE(min(hard*.2,qw()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zn))qf=min(qf,qw()+.61);
if(qa.qj>qi) rescue(hard);
if(qa.qj>qi||qw()>=qf)return;
QT();
if(qh){
qO(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qr&&qw()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qO(matching(denom,0.,0.,min(qf*.30,qw()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qr)return;
zM Ze(ans);
Ze.zZ(min(qf,qw()+.14),16);
if(zn&&qh) zK(min(qf,qw()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zS=!qh&&z3<75*n;
qD Qk=q6;
if(!qh&&z5.qj<qi-qi/200){
for(int q4=0;q4<4&&qw()<qf*.13;++q4){
qD qc=bundles(q4<2?q6:ans,.02+q4*.019,q4%2);
if(eval(qc).qj>qi)continue;
zM zv(qc);
qO(qc);
zv.zZ(min(qf,qw()+.023),5);
zD(ans,zv.qI,q4%2,min(qf,qw()+.012));
}
}
double Q0=qa.zb();
int zX=0;
for(int qo=0;qw()<qf;++qo){
if(qa.zb()>Q0+1e-8){Q0=qa.zb();zX=0;}
else ++zX;
if(zX>=5&&qw()>.94&&(n<=68||z3<=9*n))break;
bool qW=!zn&&z5.qj>=qi-qi/200;
if(zS&&!qW&&qw()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qo=min(qo%3==0?620:470,148000/n);
qD zv=Qs(ans,w,Qo,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qw()+.50),true);
if(eval(zv).qj<=qi){
zM tune(zv);
tune.zZ(min(qf,qw()+.03),5);
}
}
if(!qh&&qw()<qf){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qw()+(qW?.25:.12)));
}
if(qW&&!qh&&qw()<qf){
int qC=qo%3==0?14:qo%3==1?21:10;
int qx=min(520,106000/n);
Qs(qo%3==0?q6:ans,qC,qx,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qw()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qw()+.035);
for(int k=0;k<3&&qw()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zn&&qh&&qo) zK(min(qf,qw()+.15));
qD old=ans;
qD qc=ans;
if(qo%4==2&&(qW||qh||qo>4)){
qD qv=(!qW&&!qh)?
bundles(q6,.1,zr(2)):qV(q6,zr(2),.6+z9()*2.);
Sol v=eval(qv);
if(v.qj<=qi){
qO(qv);
qc=move(qv);
} else if(qW) qc=q6;
}
if(qo&&qh&&qo%3==1){
qD qv=matching(max(1,Q+qa.qe.qq),zn?0.:5.,.02*z9(),min(qf,qw()+.12));
if(eval(qv).qj<=qi){
qO(qv);
qc=move(qv);
}
}
zM work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qh) slice*=.45;
if(zS&&!qW) slice*=.68;
double reserve=qh?0.:.10;
Zd(work,min(qf-reserve,qw()+slice),qo);
if(!qh&&qw()<qf){
double qb=min(qf,qw()+.050);
zD(ans,work.qI,qo&1,qb);
zD(ans,Qk,!(qo&1),qb);
zD(ans,old,qo&1,qb);
Qk=work.qI;
}
if(qw()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.zZ(min(qf,qw()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qr&&!settled()&&qa.qj<=qi)Zh(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
