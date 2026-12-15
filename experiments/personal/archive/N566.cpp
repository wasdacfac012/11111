#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qy = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q2 = Clock::now();
double zJ = 4.30;
double qB(){ return chrono::duration<double>(Clock::now()-Q2).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zo(int count){ return (uint64_t(rng())*count)>>32; }
double zN(){ return (rng()+0.5)/4294967296.; }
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
} zq;
struct Link{
int qr=0,zv=0;
Link operator+(Link b) const{ return{qr+b.qr,zv+b.zv}; }
Link operator-(Link b) const{ return{qr-b.qr,zv-b.zv}; }
};
struct zC{
zg zB=0,z1=0;
zC operator+(zC b) const{ return{zB+b.zB,z1+b.z1}; }
zC operator-(zC b) const{ return{zB-b.zB,z1-b.z1}; }
};
zg zT(zC a,zC b){ return b.zB*a.z1-a.zB*b.z1; }
int n,Q,Lo[qy],Hi[qy];
zg qk,zh;
double zn;
zC zx[qy];
Link zp[qy][qy];
qE pre[qy],z4[qy],topo;
bitset<qy> q3[qy],succs[qy];
bool qh=true,zm=true;
struct Sol{
zg qj=INF;
Link qe;
double qH() const{
return log(max(1e-100,double(Q+qe.qr))) - qj*zn - qe.zv*rho;
}
bool beats(const Sol& qv) const{
if(qj==INF)return false;
if(qj>qk||qv.qj>qk)return qj<qv.qj;
return qH()>qv.qH()+1e-13;
}
};
Sol qa,z7;
qE ans,q6;
bool readProblem(){
n=zq.qU();
if(n<1||n>=qy)return false;
zg Q6=zq.qU();
qk=zq.qU();
zn=1./qk;
for(int i=0;i<n;++i){
Q+=zq.qU(true);
zx[i]={zq.qU(),zq.qU()};
zh+=Q6*zx[i].z1+zq.qU()*zx[i].zB;
if(zT(zx[i],zx[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qr=zq.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zv=zq.qU(true);
int m=zq.qU();
qh=(m==0);
while (m--){
int u=zq.qU()-1,v=zq.qU()-1;
z4[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qU()-1;
Hi[u]=zq.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:z4[u]){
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
Sol eval(const qE& qc){
if(int(qc.size())!=n)return{};
Sol value{zh,{}};
zg context=0;
bitset<qy> Qj;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qj+=context*zx[u].z1;
context+=zx[u].zB;
value.qe=value.qe+zp[q8][u];
q8=u;
}
return value;
}
void qR(const qE& qc){
Sol v=eval(qc);
if(v.qj<z7.qj){
z7=v;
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
vector<int> qK(n),qw(n),q5(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q5[qC]=q5[qC&(qC-1)]+zx[__builtin_ctz(qC)].zB;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qw[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q5[qC]*zx[u].z1);
}
}
qE zA;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qd=qC|(1<<u);
if(!(qK[u]&~qC)&&tail[qC]==tail[qd]+q5[qC]*zx[u].z1){
zA.push_back(u);
qC=qd;
break;
}
}
}
qR(zA);
if(n>11)return false;
zA.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z6,Sol cur,int qS)->void{
if((++calls&4095)==0&&qB()>zJ*.55) done=false;
if(!done)return;
if(z6==all){
if(cur.beats(qa)) qR(zA);
return;
}
for(int s=qw[zA.size()]&~z6;s;s&=s-1){
int u=__builtin_ctz(s),qd=z6|(1<<u);
zg qj=cur.qj+q5[z6]*zx[u].z1;
if(qK[u]&~z6||qj+tail[qd]>qk)continue;
zA.push_back(u);
visit(visit,qd,{qj,cur.qe+zp[qS][u]},u);
zA.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qE qW(const qE& hint,bool qg,double focus){
vector<int> Qd(n),rel(n),QG(n),qP(n),z9(n);
for(int k=0;k<n;++k){
int u=hint[k];
z9[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qd[u]=qg?n-1-Lo[u]:Hi[u];
++QG[Qd[u]];
qP[u]=(qg?z4[u]:pre[u]).size();
}
for(int i=0,zs=0;i<n;++i){
zs+=QG[i];
QG[i]=i+1-zs;
}
qE result;
int q8=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qi=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qd[u]>bound)continue;
Link zS=qg?zp[u][q8]:zp[q8][u];
double bid=-double(z9[u])/n;
if(focus>0)
bid+=focus*(n*(zS.qr/qn-rho*zS.zv)+.04*zN());
if(bid>qi){qi=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z4[pick])) --qP[v];
for(int j=i+1;j<Qd[pick];++j) --QG[j];
result.push_back(pick);
q8=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qu(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qz)->bool{
for(int v:(qg?pre[u]:z4[u])) if(Qc[v]!=qz){
Qc[v]=qz;
if(qu[v]<0||self(self,qu[v],qz)){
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
vector<zC> size(zx,zx+n);
vector<qE> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qE qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zg zz=u<0?0:zT(size[u],size[v]);
if(u<0||(qg?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qu[u]<0?qV:q7[qu[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qu[u]>=0) size[qu[u]]=size[qu[u]]+size[u];
for(int& p:qu) if(p==u) p=qu[u];
}
if(qg) reverse(qV.begin(),qV.end());
return qV;
}
void Qr(const qE& a,const qE& b,double zk,int Qv){
if(a.empty()||b.empty()||qB()>=zk)return;
const qE* zd[2]={&a,&b};
int QT[qy],where[qy],qK[qy]={};
int count[2]={int(a.size()),int(b.size())};
zg zB[2][qy]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zd[s])[j];
QT[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zx[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zs=(count[0]+1)*stride;
struct Step{ zg qJ; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zs);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zP=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zd[s])[index],to=at+(s?1:stride);
if(zP<Lo[u]||zP>Hi[u]||qK[u]>zP-index||grid[to].low==INF)continue;
zg qt=zx[u].z1*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qt);
state.move[state.qP++]={qt,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qx=qk-zh-grid[0].low;
qE qc;
for(int at=0;at!=zs-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qx<0)return;
vector<array<double,2>> value(zs);
double zI=1,low=1,high=0;
for(int it=0;it<Qv&&qB()<zk;++it){
double qn=max(1,Q+qa.qe.qr);
auto zS=[&](int u,int v){ return zp[u][v].qr/qn-zp[u][v].zv*rho; };
for(int at=zs-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& za=grid[x.to];
double future=za.qP ? -1e100:0.;
for(int h=0;h<za.qP;++h)
future=max(future,zS(x.u,za.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qJ*zn;
}
}
int q8=n;
zg qM=Qx;
qc.clear();
bool constrained=false;
for(int at=0;at!=zs-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zS(q8,cell.move[1].u)>value[at][0]+zS(q8,cell.move[0].u);
if(cell.move[k].qJ>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qJ;
q8=x.u;
qc.push_back(q8);
at=x.to;
}
qR(qc);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qr==qn)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zl,const qE& qd){
int a[3][qy],l[3]={},id[qy],at[qy],need[qy][3]={};
zg sum[3][qy]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zl[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zx[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),z1=1;
for(int pass=0;pass<9&&qB()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qB()>zJ*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zg t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qi=dp[z%M][i];qi=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qr/qn-e.zv*rho;
if(d>qi){qi=d;from[z][i]=j;}
}
qi-=(t-zx[u].zB)*zx[u].z1*zn*z1;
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
if(r.qj>qk){z1*=10;continue;}
if(z1>1)return false;
if(qn==Q+r.qe.qr)return true;
qn=max(1,Q+r.qe.qr);
}
return false;
}
double qL[2][qy],QY=1;
bool pr;
template<class F>void QD(F c,double Qz,int Qv,double q8){
double Q0[2][qy]={};
for(int h=0;h<Qv&&qB()<q8;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qi[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q0[1-a][j];
if(q<=qi[9])continue;
int k=9;
while(k&&q>qi[k-1])qi[k]=qi[k-1],k--;
qi[k]=q;
}
double v=qi[9];
for(int k=8;k>=0;k--)v+=(qi[k]-v)*Qz;
Q0[a][i]+=(v-Q0[a][i])*.76;
}
}
memcpy(qL,Q0,sizeof Q0);
}
void braid(qE zl,const qE& qd,int qA,double z1,double qb,bool rev,double Q4){
int m=zl.size();
if(m<2||m>96||qB()>=qb)return;
int nx[qy],id[qy],Qd[qy],Qp[qy],Qu[qy]={};
qE zd[96];
zC suf[qy];
for(int i=0;i<m;i++){
auto& l=zd[i];
for(int u=zl[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zx[u];if(rev)swap(a.z1,a.zB);
suf[u]=suf[q8]+a;Qu[u]=Qu[q8]+1;q8=u;
}
}
static zg D[qy][qy],qJ[qy][qy];
static double link[qy][qy];
double qn=max(1,Q+max(qa.qe.qr,60000*(n-1)));
zg zc=zh;
for(int i=0;i<m;i++)for(int u:zd[i]){
zc+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].z1;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qp[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].z1;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zc+=D[zd[i][0]][zd[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qr/qn-e.zv*rho;
}
if(m>=5&&m<=25){
QD([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qp[i]+1>Qd[j]||Qp[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qy][qy],Z[qy][qy],P[qy][qy];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zn*n*z1;};
auto Qz=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||Qp[p]+1>Qd[q]||Qp[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qz(u,v),Qz(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qS,q8;zg qt;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QB[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qA*n);
State first{};first.alt=nil;first.top={0,-1,n,zc};
for(int i=0;i<m;i++)first.QB[i]=zd[i][0];
vector<State> qT(1,first),zU;
int size=1;while(size<2*m*qA)size*=2;
vector<int> qz(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qA);
uint64_t QP[qy],zw=67438199;
for(int i=0;i<n;i++){zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;QP[i]=zw;}
double Zf=z1*zn;
double bias[qy];
for(int u=0;u<n;u++)bias[u]=log(Qu[u])*Q4/n;
for(int k=0;k<n;k++){
if(qB()>qb)return;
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
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?z4[u]:pre[u]))if(Qu[a[id[v]]]>=Qu[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qt+c<=qk?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qt+c<=qk?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zf+bias[u]-hold,q.qS,u,q.qt+c};
uint64_t key=p.key^QP[u];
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
zU.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zU[j];
t=qT[b.src];t.key=b.key;t.QB[b.i]=nx[t.QB[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q8});e->qS=hist.size()-1;
}
}
qT.swap(zU);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qS;k>=0;k=hist[k].qS)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QJ(){
qE qm=topo;
stable_sort(qm.begin(),qm.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qW(qm,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qj<=qk;
if(smallProblem())return true;
qE qu=cover();
qE qd(n,-1),zl;
for(int u=0;u<n;++u){
if(qu[u]<0) zl.push_back(u);
else qd[qu[u]]=u;
}
if(zl.size()==1)return qa.qj<=qk;
if(zl.size()==3&&weave(zl,qd))return true;
int z5=0;
for(int u=0;u<n;u++)z5+=Hi[u]-Lo[u];
if(zl.size()>=4&&int(zl.size())<=min(96,max(24,n/6))&&z5>60*n){
int m=zl.size();
int qA=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qB()<1.6;z++){
braid(zl,qd,z?qA:qA/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zl.size()==2){
qE zd[2];
for(int s=0;s<2;++s)
for(int u=zl[s];u>=0;u=qd[u]) zd[s].push_back(u);
Qr(zd[0],zd[1],min(zJ*.65,qB()+.25),22);
}
if(zm)return false;
qE z9(n);
for(int k=0;k<n;++k) z9[topo[k]]=k;
for(int mode=0;mode<14&&qB()<zJ*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qu;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?z4[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z9[p]<z9[old]:z9[p]>z9[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z9[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qj==qk&&unique)return true;
if(v.qj>qk){
qR(qW(qc,back,0));
qR(qW(qc,!back,0));
}
if(qa.qj<=qk&&mode>=2)break;
}
stable_sort(qm.begin(),qm.end(),[](int x,int y){return zT(zx[x],zx[y])>0;});
qR(qW(qm,false,0));
qR(qW(qm,true,0));
return false;
}
bool Qo=false;
qE matching(double qn,double z1,double noise,double qb,const vector<qE>& pieces={}){
const bool q2=!pieces.empty();
int m=q2?int(pieces.size()):n+1;
auto expand=[&](const qE& qd){
qE qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q2) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qt=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qt(u,v)=1e10;continue;}
if(q2){
Link e=zp[pieces[u].back()][pieces[v].front()];
qt(u,v)=rho*e.zv-e.qr/qn;
continue;
}
double w=rho*zp[u][v].zv-zp[u][v].qr/qn;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z1*max(0LL,-zT(zx[u],zx[v]))*zn;
}
qt(u,v)=w+noise*zN()/n;
}
vector<int> zX(m,-1),qd(m,-1),qS(m);
vector<double> zi(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zu=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zG=-1;
double QL=0;
while (u!=-1){
double zc=u==QI?0:QL-qt(u,qd[u])+zi[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zc+qt(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qS[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zX[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zu+1e-12)return false;
QL=qF[v];
done[v]=1;
zG=v;
u=zX[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qF[j]-QL;
while (zG>=0){
u=qS[zG];
zX[zG]=u;
swap(qd[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qB()>=qb)return{};
if(!augment(row))return{};
}
if(zm&&z1==0&&noise==0&&qn==Q+qa.qe.qr){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zv-e.qr/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qy)->void{
if(qB()>=qb||Qy>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qt(i,qd[i]);
double Q3=log(qn)-1.+Q/qn-sum-z7.qj*zn;
if(Q3<=qa.qH()+1e-12)return;
vector<int> cycle;
bitset<qy> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> QA;
for(int u=i;!Qj[u];u=qd[u]){
Qj.set(u);
++size;
if(!locked[qd[u]]) QA.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qR(expand(qd));
return;
}
if(QA.empty())return;
if(cycle.empty()||QA.size()<cycle.size()) cycle=move(QA);
}
auto oldNext=qd,oldOwner=zX;
auto oldPotential=zi;
int QO=0;
for(int u:cycle){
if(qB()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zX[v]=-1;
forbidden[u*m+v]=1;
double zu=qt(u,v)-zi[v]+Q3-qa.qH();
if(augment(u,zu)) dfs(dfs,Qy+1);
forbidden[u*m+v]=0;
qd=oldNext;
zX=oldOwner;
zi=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qd[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q2&&leafBound<=qa.qH()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z8(m,-1);
int zj=0;
for(int i=0;i<m;++i) if(z8[i]<0){
for(int j=i;z8[j]<0;j=qd[j]) z8[j]=zj;
++zj;
}
priority_queue<Join> Q5;
auto qO=[&](int u,int v){
if(z8[u]==z8[v])return;
int x=qd[u],y=qd[v];
Q5.push({qt(u,y)+qt(v,x)-qt(u,x)-qt(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zj>1){
if(qB()>=qb||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z8[u]==z8[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z8[v];
for(int& id:z8) if(id==old) id=z8[u];
swap(qd[u],qd[v]);
--zj;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zK(double qb){
if(n<12)return;
vector<double> z9(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qB()<qb;++iter){
double qn=max(1,Q+qa.qe.qr);
int size=min(n-1,25+zo(min(n,120)));
int center=zo(n),pivot=ans[center];
auto zS=[&](int u,int v){return n*(zp[u][v].qr/qn-rho*zp[u][v].zv);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=zN();
switch (iter%4){
case 0: z+=3.*zS(u,v);break;
case 1: z-=2.*max({zS(u,pivot),zS(pivot,u),zS(v,pivot),zS(pivot,v)});break;
case 2: z+=zS(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z9[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z9[a]<z9[b];});
bitset<qy> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qR(matching(qn,0.,0.,min(qb,qB()+.014),QQ));
}
}
struct Node{
zg zB,zZ;
int begin,end;
};
struct Edge{
int u,to;
zg qJ;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qj<=qk&&upperLog<=qa.qH()+1e-11;
}
void zf(vector<Node>& qZ,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QN=[&](const qE& zA,zg=INF){
if(qN) qR(qE(zA.rbegin(),zA.rend()));
else qR(zA);
};
int end=qZ.size()-1;
qZ[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qG=qZ[i];
int qR=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qe[j];
if(qZ[x.to].zZ==INF)continue;
x.qJ+=qZ[x.to].zZ;
qG.zZ=min(qG.zZ,x.qJ);
qe[qR++]=x;
}
qG.end=qR;
for(int j=qG.begin;j<qG.end;++j) qe[j].qJ-=qG.zZ;
}
if(qZ[0].zZ>=INF)return;
const zg Ql=qk-zh-qZ[0].zZ;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qJ) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QN(qc,qk-Ql);
if(Ql<0)return;
vector<zg> QH(qZ.size(),INF);
QH[0]=0;
int z6=0;
for(int i=0;i<end;++i){
auto& qG=qZ[i];
int begin=qG.begin;
qG.begin=z6;
if(QH[i]<=Ql) for(int j=begin;j<qG.end;++j){
Edge x=qe[j];
zg qt=QH[i]+x.qJ;
if(qt>Ql)continue;
QH[x.to]=min(QH[x.to],qt);
qe[z6++]=x;
}
qG.end=z6;
}
qe.resize(z6);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qr);
auto zF=[&](int u,int v){
if(qN) swap(u,v);
return zp[u][v].qr/qn-rho*zp[u][v].zv;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qB()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qB()>=qb)return;
const auto& qG=qZ[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qi=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qi=max(qi,qe[p].value+zF(x.u,qe[p].u));
x.value=qi-lambda*zn*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zR=0;
double qr=0;
for(int i=0;i!=end;){
const Node& qG=qZ[i];
int Qn=qG.begin;
double qi=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qi){qi=d;Qn=p;}
}
const auto& x=qe[Qn];
zR+=x.qJ;
qr+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Ql;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qG=qZ[i];
int Qn=-1;
double qi=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zF(q8,qe[p].u);
if(d>qi&&qe[p].qJ<=left){
qi=d;
Qn=p;
}
}
auto& x=qe[Qn];
qc.push_back(x.u);
left-=x.qJ;
q8=x.u;
i=x.to;
}
QN(qc,qk-left);
if(full){
double bound=log(qn)-1.+Q/qn+qr
+zn*(double(Ql)-qk-lambda*zR+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zR<=Ql&&(lambda==1||zR==Ql) &&
qn!=max(1,Q+qa.qe.qr)&&pass<4){
qn=max(1,Q+qa.qe.qr);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zR>Ql){
lo=lambda; lowGain=qr; lowCost=zR;
} else{
hi=lambda; highGain=qr; highCost=zR;
if(lambda==1||zR==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qB()>=qb||Ql==0||qn<=1)return;
const double q0=log(qn)-1.+Q/qn-(qk-Ql)*zn;
double zG=qa.qH()-q0;
struct Label{ double zF; zg money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qS,zg cash,double qs)->void{
if((++calls&2047)==0&&(qB()>=qb||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qs>zG+1e-12){
QN(qc);
zG=qa.qH()-q0;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=qZ[qG].begin;p<qZ[qG].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zF(qS,x.u)+x.value;
if(qs+value+(lambda-1)*cash*zn<=zG+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&Qa[j-1].first<value){
Qa[j]=Qa[j-1];
--j;
}
Qa[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=Qa[k].second;
const Edge& x=qe[p];
zg rest=cash-x.qJ;
double zH=qs+zF(qS,x.u)-x.qJ*zn;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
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
explore(explore,0,n,Ql,0.);
}
void QE(double qb){
using Set=bitset<qy>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qA=0;
for(int u=0;u<n;++u) qA+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qA);
}
if(peak>32&&n>20){
qE qu=cover();
if(count(qu.begin(),qu.end(),-1)>4)return;
}
struct Prefix{ Set z6; uint64_t key; };
uint64_t hashes[qy];
uint64_t zw=913187;
for(int u=0;u<n;++u){
zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;
hashes[u]=zw;
}
vector<Prefix> qT(1),zU;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qz(65536,-1);
int zc=0;
for(int k=0;k<n;++k){
qE qM;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zU.clear();
int QU=qZ.size();
for(const auto& p:qT){
if((zc&255)==0&&(qB()>qb||qe.size()>680000||qZ.size()>240000))return;
qZ[zc].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z6[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z6[u]||(q3[u]&~p.z6).any())continue;
if(++branches>30)return;
Set add=p.z6;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qz[h]==k&&zU[table[h]].z6!=add) h=(h+1)&65535;
if(qz[h]!=k){
if(zU.size()>=25000)return;
qz[h]=k;
table[h]=int(zU.size());
zU.push_back({add,key});
qZ.push_back({qZ[zc].zB+zx[u].zB,INF,0,0});
}
qe.push_back({u,QU+table[h],qZ[zc].zB*zx[u].z1,0});
}
qZ[zc].end=int(qe.size());
++zc;
}
if(zU.empty())return;
qT.swap(zU);
}
if(qB()<qb&&qT.size()==1) zf(qZ,qe,qb,false,true);
}
struct zQ{
int Q2,Q7,QM,end;
};
struct zD{
qE qI;
int zP[qy];
zC ze[qy];
Sol value;
double qx=0;
zg Ql;
explicit zD(qE zA):qI(move(zA)),value(eval(qI)),Ql(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zP[u]=k;
ze[k+1]=ze[k]+zx[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q9(zQ m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z4[u]) if(zP[v]>=b&&zP[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zP[v]>=b&&zP[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qI[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qI[k]])return false;
}
return true;
}
double test(zQ m,double qp,Sol& qY,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qp;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qp;
zg Qg=0;
if(!zm){
zC left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qg=zT(left,middle+right)+zT(middle,right);
}
zg qj=value.qj+Qg;
if(qj>Ql)return qp;
int QB=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zz=zp[QB][u]+zp[y][tail]-zp[QB][x]-zp[v][tail];
if(b==c) zz=zz+zp[v][x]-zp[y][u];
else{
int f=qI[b],l=qI[c-1];
zz=zz+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qg*zn+rho*zz.zv;
if(qj>qk||value.qj>qk)
charge+=qx*zn*(max(0LL,qj-qk)-max(0LL,value.qj-qk));
int zc=Q+value.qe.qr;
double gainChange=0;
if(zz.qr){
if(zc>0&&zc+zz.qr>0){
double r=double(zz.qr)/zc;
if(r-charge<=qp)return qp;
gainChange=log1p(r);
} else gainChange=zz.qr>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qp||(!QK&&!Q9(m)))return qp;
qY={qj,value.qe+zz};
return deltaScore;
}
void apply(zQ m,Sol qY){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qY;
if(value.beats(qa)||value.qj<z7.qj) qR(qI);
}
void z0(double qb,int sweeps){
Ql=max(qk,value.qj);
qx=value.qj>qk?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qB()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zo(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qB()>=qb)return;
double qp=1e-13;
Sol qY;
zQ qi{};
auto consider=[&](zQ m){
Sol zH;
double d=test(m,qp,zH);
if(d>qp){
qp=d;
qi=m;
qY=zH;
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
if(qi.end){
apply(qi,qY);
Ql=max(qk,value.qj);
}
}
}
}
};
vector<int> outE[qy],inE[qy];
void QS(){
int z5=0;for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
pr=z5>=70*n&&n>50&&qB()<1.14;
if(pr&&!zm&&qk>=z7.qj&&qk-z7.qj<=qk/82)
QY=clamp(.047*qk/(qk-z7.qj+.001*qk),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qj<=qk)qn=max(qn*.8,double(Q+qa.qe.qr));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zT(zx[i],zx[j])>0;});
int loc[qy];
zC cum[qy];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zx[s[i]];}
static float qm[qy][qy];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zv-zp[i][j].qr/qn;
if(!zm){
zC p=zx[i]+zx[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zT(zx[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zT(zx[s[a]],cum[l]-cum[a+1])+zT(cum[b]-cum[l],zx[s[b]]);
if(loc[i]>loc[j])d+=zT(zx[j],zx[i]);
z+=d*zn*.95*QY;
}
qm[i][j]=z;
}
if(pr){
QD([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(qm[i][j]);},zm?.34:.64,15,qB()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qm[i][j]+=.82*(qL[0][i]+qL[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any())continue;
ranks.emplace_back(qm[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zQ propose(const zD& qc){
int i=zo(n),j=0;
unsigned kind=zo(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z9=min(zo(wanted.size()),zo(wanted.size()));
j=qc.zP[wanted[z9]];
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
int qD=min(n,kind<11?13:49);
j=i+zo(2*qD+1)-qD;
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
void QW(zD& r,double temp){
int i=zo(n);
int len=1;
if(zo(3)) len+=zo(min(n-i,zo(3)?4:14));
int e=i+len;
const qE& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zP[p]<i) lo=max(lo,r.zP[p]+1);
for(int s:z4[u]) if(r.zP[s]>=e) hi=min(hi,r.zP[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qr);
auto zS=[&](int a,int b){
return zp[a][b].qr*slope-zp[a][b].zv*rho;
};
auto insert=[&](int a,int b){
return zS(a,x)+zS(y,b)-zS(a,b);
};
zC load=r.ze[e]-r.ze[i];
double q9[qy];
zg spare=r.Ql-r.value.qj;
q9[i]=insert(r.at(i-1),r.at(e));
double qi=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qt=zT(r.ze[i]-r.ze[j],load);
q9[j]=qt<=spare?insert(r.at(j-1),u)-qt*zn:-1e80;
qi=max(qi,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qt=zT(load,r.ze[j+len]-r.ze[e]);
q9[j]=qt<=spare?insert(u,r.at(j+len))-qt*zn:-1e80;
qi=max(qi,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qi) sum+=exp((q9[j]-qi)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,zN()*sum)-q9;
if(j==i||j>hi)return;
zQ m=j<i?zQ{j,i,i,e}:zQ{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zE(qE a,qE b,bool qg,double qb){
if(a==b||qB()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qy],ib[qy];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qT(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qy]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qB()>=qb)return;
int q0=qZ.size();
qd.clear();
for(auto Q8:qT){
int x=Q8.x,y=Q8.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zP=qg?n-1-k:k;
if(zP<Lo[u]||zP>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q4=zx[u];
if(qg) swap(q4.zB,q4.z1);
if(index[i]<q0){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zB+q4.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zB*q4.z1,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qT.swap(qd);
}
zf(qZ,qe,qb,qg);
}
void bridge(zD& r,double temp){
int k=zo(n),u=r.qI[k];
bool qg=zo(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zo(adj.size()),zo(adj.size()))],j=r.zP[v];
if(qg) swap(k,j);
if(j==k+1)return;
zQ qi{};
Sol pick;
double zJ=temp*log(zN());
auto qO=[&](zQ m){
Sol val;
double d=r.test(m,zJ,val);
if(d>zJ){zJ=d;qi=m;pick=val;}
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
if(qi.end) r.apply(qi,pick);
}
void Zc(zD& qV,double qb,int qq){
double begin=qB();
if(qb<=begin)return;
bool qX=!zm&&z7.qj>=qk-qk/200;
double heat=(qq%3==0?.15:qq%3==1?.075:.24)/n;
if(zm&&qh) heat*=.48;
if(!zm&&qh&&!qq) heat=.094/n;
if(!qX&&!zm&&qq) heat=(qq%3==1?.054:qq%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qV.qI;
qV.Ql=qX&&qq%3!=0?qk+qk/500:qk;
for(;;){
double t=(qB()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zm?-4.35:qq?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qX){
qE qa=ans;
zE(qa,qV.qI,qq&1,min(qb,qB()+.006));
zE(checkpoint,qV.qI,!(qq&1),min(qb,qB()+.006));
checkpoint=qV.qI;
nextJoin+=.16;
}
qV.qx=5+200*t*t*t;
if(t>.83&&qV.value.qj>qk) qV=zD(ans);
if(t>.83) qV.Ql=qk;
if(!qX&&!zm){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QW(qV,temp*.92);
}
for(int q4=0,zs=qX||zm?1024:448;q4<zs;++q4){
zQ move=propose(qV);
if(!move.end)continue;
Sol qY;
double zu=temp*log(zN());
if(qV.test(move,zu,qY)>zu) qV.apply(move,qY);
}
}
}
qE Qq(qE ref,int qD,int qA,bool qN,double z1,
double bias,double qb,bool zW=false){
using zM=uint64_t;
if(qB()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qy],rel[qy],Qd[qy];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qN?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qD,qN?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qr);
auto worth=[&](int u,int v){
const Link& e=qN?zp[v][u]:zp[u][v];
return n*(e.qr/qn-rho*e.zv);
};
double row[qy]={},col[qy]={};
for(int q4=0;q4<4&&bias>0;++q4){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q4&1)?b:a,v=(q4&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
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
struct Zg{int u,zb;};
struct End{double qs;int u,zb;};
struct Group{zM qC;End qi,qv;};
vector<Zg> history;
history.reserve(2*qA*n);
vector<Group> ql,qd;
const End empty{-1e80,n,-1};
ql.push_back({(zM(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qA*(4*qD+8)) size*=2;
vector<int> Q1(size,-1),qz(size,-1);
vector<zM> keys(size);
qd.reserve(qA*(qD+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,za;};
vector<Proposal> list;
vector<int> zY;
int Qe=0;
if(zW){
qZ.reserve(n*qA+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qA*4));
list.reserve(qA*(qD+2));
zY.resize(qA*(qD+2)+1);
}
const double Zf=(qN?-1.:1.)*n*z1*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qB()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zM need[64]={},zk[64]={},released=0;
zM full=(zM(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zM(1)<<p;
zk[max(0,Qd[u]-k)]|=zM(1)<<p;
for(int a:(qN?z4[u]:pre[u]))
if(loc[a]>=left) need[p]|=zM(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zk[d]|=zk[d-1];
qd.clear();
list.clear();
for(const Group& g:ql){
zM z3=full&~g.qC;
zM qw=z3&released;
if(!(g.qC&1)) qw&=1;
for(int d=0;d<qD&&qw;++d){
zM Qm=z3&zk[d];
if(__builtin_popcountll(Qm)>=d+1){qw&=Qm;break;}
}
if(!qw)continue;
const double* a=&q2[g.qi.u*(n+1)];
const double* b=&q2[g.qv.u*(n+1)];
zC crossed;
while (qw){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zM bit=zM(1)<<p;
z3^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qC)){
double s=g.qi.qs+a[u],t=g.qv.qs+b[u];
double value=max(s,t)-Zf*zT(crossed,zx[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qi.zb:g.qv.zb};
zM za=(g.qC|bit)>>1;
int h=int((za*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&qd[Q1[h]].qC!=za) h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;
keys[h]=za;
Q1[h]=int(qd.size());
qd.push_back({za,end,empty});
} else{
auto& e=qd[Q1[h]];
if(end.qs>e.qi.qs){e.qv=e.qi;e.qi=end;}
else if(end.qs>e.qv.qs) e.qv=end;
}
if(zW) list.push_back({Qe+int(&g-ql.data()),u,Q1[h]});
}
}
crossed=crossed+zx[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qA){
nth_element(qd.begin(),qd.begin()+qA,qd.end(),
[](const Group& a,const Group& b){return a.qi.qs>b.qi.qs;});
if(zW){
zM Qf=(zM(1)<<qD)-1;
for(int i=qA;i<int(qd.size());++i) if(qd[i].qC==Qf){
swap(qd[i],qd[qA-1]);
break;
}
}
qd.resize(qA);
}
if(zW){
int q0=qZ.size();
qZ.resize(q0+qd.size(),{0,INF,0,0});
fill(zY.begin(),zY.end(),-1);
for(int i=0;i<int(qd.size());++i){
zM key=qd[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qz[h]!=k)return{};
zY[Q1[h]]=q0+i;
}
int it=0;
for(int j=Qe;j<q0;++j){
Node& qG=qZ[j];
qG.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zY[x.za];
if(to<0)continue;
int u=x.u;
zC q4=zx[u];
if(qN) swap(q4.zB,q4.z1);
qZ[to].zB=qG.zB+q4.zB;
qe.push_back({u,to,qG.zB*q4.z1,0});
}
qG.end=qe.size();
}
Qe=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zb});
e.zb=int(history.size())-1;
};
save(g.qi);
if(g.qv.qs>-1e75) save(g.qv);
}
ql.swap(qd);
}
qE qc;
for(int i=ql[0].qi.zb;i>=0;i=history[i].zb) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qR(qc);
if(zW&&qB()<qb) zf(qZ,qe,qb,qN);
return qc;
}
void bandSearch(qE zc,int w,double qb){
if(qB()>=qb||zc.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qy],qK[qy];
for(int k=0;k<n;++k) where[zc[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qB()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zc[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qK[j-left]=qC;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zc[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
zg zB=qZ[id].zB;
unsigned q1=(qC&1)?qw&~qC:qw&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qK[j]&~qC)continue;
int u=zc[left+j],za=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(za)>>w)>(w==7?2:1))continue;
if(lookup[za]<nextLayer){
lookup[za]=qZ.size();
qZ.push_back({zB+zx[u].zB,INF,0,0});
qd.push_back(za);
}
qe.push_back({u,lookup[za],zB*zx[u].z1,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zf(qZ,qe,qb);
}
void remix(const qE& qc,double qb,int Qv){
qE zd[2];
int run=1+zo(6),QT=0;
for(int u:qc){
if(!zo(run)) QT^=1;
zd[QT].push_back(u);
}
Qr(zd[0],zd[1],qb,Qv);
}
void rescue(double qb){
for(int k=0;k<90&&qB()<qb&&qa.qj>qk;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z4;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zo(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qj>qk) qR(qW(qc,back,0));
}
for(int it=0;qa.qj>qk&&qB()<qb;++it){
if(!q6.empty()){
zD work(q6);
work.z0(min(qb,qB()+.08),12);
if(qa.qj>qk) bandSearch(q6,4,qb);
if(qa.qj>qk&&qB()<qb)
Qq(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qB()+.25),true);
if(qa.qj<=qk)return;
for(int t=0;t<4&&qB()<qb;++t) remix(q6,qb,0);
}
if(qa.qj<=qk)return;
qE qu(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?z4[u]:pre[u];
if(!q1.empty()) qu[u]=q1[zo(q1.size())];
}
qE qc=contract(qu,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qE qY=qW(qc,dir,0);
qR(qY);
if(qa.qj<=qk)return;
if(!qY.empty()&&qB()<qb){
zD repair(qY);
repair.z0(min(qb,qB()+.04),8);
}
}
}
}
qE bundles(const qE& Qf,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qd;
double center;
bitset<qy> in,qS,qd;
};
vector<Block> q7(n);
int zX[qy],Qs[qy];
for(int k=0;k<n;++k){
int u=Qf[k];
zX[u]=u;
Qs[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qS=q3[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zp[u][v].qr/max(1.,Q+88000.*(n-1))-zp[u][v].zv*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qs=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zz=qs-.5*(row+col);
double zI=zz+.27*qs+jitter*(zN()-.5);
zI-=.12*abs(Qs[u]-Qs[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zX[u],b=zX[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto z4=(x.qd|y.qd)&~all;
if((pre&z4).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z4.count())});
if(lo>hi)continue;
for(int z:y.qc) zX[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qS=pre;x.qd=z4;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q7[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qW(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qB()>=stop)return;
double begin=qB();
int tries=0;
static int ban[qy][qy];
static int qz=0;
double denom=1./max(1,Q+qa.qe.qr);
double out[qy]={},in[qy]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qr*denom-z.zv*rho;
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
int z5=0; for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
bool narrow=z5<n*100;
double qn=heat/n;
int Qj[qy]={},Ze=0;
qE ql=ans;
double qS=qa.qH();
static float qt[qy][qy];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qt[i][j]=w(i,j);
static float qo[qy][qy];
vector<pair<int,int>> touched;
auto zs=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qo[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qo[u][v]=0;qt[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=ql[k-1],v=ql[k];
if(!qo[u][v])touched.push_back({u,v});
qo[u][v]+=.064/n;qt[u][v]=w(u,v)-qo[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zL=0,q5=6;
zD zO(ans);
double Qw=0;
struct Particle{
qE ql,qi;
double qs=-1e90;
vector<pair<int,int>> velocity;
};
Particle swarm[4];int zt=0;
for(auto& t:swarm){t.ql=t.qi=ans;t.qs=qa.qH();}
while(qB()<stop){if(tries>0&&tries%58==0){
auto &old=swarm[zt];
old.ql=ql;
if(zO.value.qH()>old.qs){old.qs=zO.value.qH();old.qi=ql;}
if(old.qs<qa.qH()-.7/n)old.qi=ans,old.qs=qa.qH();
zt=(zt+1)%4;auto &p=swarm[zt];reset();
ql=p.ql;
if(eval(ql).qH()<qa.qH()-1.1/n)ql=ans;
zO=zD(ql);
int follow[qy],QC[qy];
for(int k=0;k<=n;k++){
int i=zO.at(k-1),j=zO.at(k);
follow[i]=j;QC[j]=i;
}
vector<pair<int,int>> velocity;
auto exchange=[&](int x,int y){
if(x==y||velocity.size()>=58)return;
velocity.emplace_back(x,y);swap(follow[x],follow[y]);
QC[follow[x]]=x;QC[follow[y]]=y;
};
for(auto [x,y]:p.velocity)if(zN()<.36)exchange(x,y);
auto attract=[&](const qE& a,double f){
int off=zo(n+1);
for(int k=0;k<=n;k++){
int h=(k+off)%(n+1),x=h?a[h-1]:n,v=h<n?a[h]:n;
if(follow[x]!=v&&zN()<f)exchange(x,QC[v]);
}
};
attract(p.qi,.44);attract(ans,.39+.11*zt);
velocity.swap(p.velocity);
for(int k=0;k<=n;k++){
int i=zO.at(k-1),j=follow[i];
if(j==zO.at(k)||i==n||j==n||i==j)continue;
touched.emplace_back(i,j);
qo[i][j]=-(.027+.056*zN())/n;
qt[i][j]=w(i,j)-qo[i][j];
}
zL=0;Qw=zs(ql);qS=zO.value.qH()-Qw;
}
double rent=0;
if(QY>1){
qS=zO.value.qH()-Qw;
rent=(QY-1)*zn*clamp(6.2*(stop-qB())/(stop-begin)-.54,0.,1.);
}
zD r=zO;
double z2=Qw,Qb=0;
qE branch;
double zV=-1e90;
double zy=qa.qH();
++tries;++qz;
int op=0;
double ticket=zN()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qy=4+zo(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zo(2);
double zr=qn*(.3+zN())*(1.25-.82*(qB()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zo(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zP[list[zo(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qy);
cut=zo(n+1-l);
if(zo(2))cut+=l;
}
for(int z=op==1?2+zo(14):0;z>0;--z){
int k=1+zo(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qk+qk/800;
r.qx=3;
if(QY>1||(!narrow&&zo(8))){
struct Zb{
zD r;
int Qm;
double qx;
};
struct Pick{
zQ m;Sol v;
int qd,who,u,vv;
double qs,tax;
};
vector<Zb> qT,QF;
qT.reserve(10);QF.reserve(10);
qT.push_back({zO,cut,Qw});
double QX=.81+.14*zN();
int Qk=4+zo(4);
static int Qc[qy][qy];
for(int z=0;z<min(Qy,17)&&qB()<stop;z++){
Pick top[10];int num=0;
double qp=qS-.24/n;
for(int j=0;j<int(qT.size());j++){
auto& qG=qT[j];auto& p=qG.r;
int k=qG.Qm;
Qc[p.at(k-1)][p.at(k)]=qz;
double zc=p.value.qH()-qG.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qz)return;
zg Qg=mode==0?0:zT(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qj+Qg>qk)return;
double q=zc+qt[l][y]+qt[m][t]+qt[h][x]-qt[l][x]-qt[m][y]-qt[h][t]-Qg*zn;
double val=q+QX*loss(u,v)-rent*(p.value.qj+Qg-zO.value.qj);
if(val+.3*zr<=qp)return;
val+=.3*zr*zN();
if(val<=qp)return;
int zP=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zP=r;break;}
if(zP<num&&val<=top[zP].qs)return;
zQ mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qj+Qg,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qx+qo[l][y]+qo[m][t]+qo[h][x]-qo[l][x]-qo[m][y]-qo[h][t];
if(zP==num)num=min(num+1,Qk);
while(zP&&top[zP-1].qs<val){top[zP]=top[zP-1];zP--;}
top[zP]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qp=top[num-1].qs;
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
if(k)for(int v:outE[p.qI[k-1]]){
add(p.zP[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
add(1+p.zP[v],false);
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
int i=p.zP[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
int i=p.zP[u]+1;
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
QF.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QF.push_back({qT[p.who].r,p.qd,p.tax});
auto& row=QF.back().r;
row.apply(p.m,p.v);
double qs=p.v.qH()-p.tax-rent*(p.v.qj-zO.value.qj);
if(qs>max(zV,qS-.16/n)){zV=qs;branch=row.qI;Qb=p.tax;}
}
if(qa.qH()>zy+1e-12)break;
qT.swap(QF);
}
}else
for(int t=0;t<Qy&&qB()<stop;t++){
zQ qi{};
Sol qY;
double high=-1e9,zu=-(t?.62:.48)/n;
int qd=-1;
double zb=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zQ QV{};
double bias=.019/n;
auto qO=[&](zQ m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qz||ban[y][q]==qz)return;
double zz=qt[l][u]+qt[y][q]-qt[l][x]-qt[z][q];
if(b==c)zz+=qt[z][x]-qt[y][u];
else zz+=qt[z][r.qI[b]]+qt[r.qI[c-1]][x]-qt[y][r.qI[b]]-qt[r.qI[c-1]][u];
zC X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zT(X,Y+Z)+zT(Y,Z);
zg qj=r.value.qj+dc;
if(qj>r.Ql)return;
double qr=zz-zn*(dc+3*(max(0LL,qj-qk)-max(0LL,r.value.qj-qk)));
if(qr<=zu)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qz)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qI[b]]==qz||ban[r.qI[c-1]][x]==qz)return;
check(z,r.qI[b],a+d-c);check(r.qI[c-1],x,a+d-b);
}
double qm=qr+min(floorGap,weak)*credit+zr*zN();
Sol v;
if(qm+bias<high||qm<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qm>zb){
third=qv;qv=zb;zb=qm;QV=m;ins=v;send=carry;
}else if(qm>qv){third=qv;qv=qm;}
else third=qm;
};
const int H=close?2:zo(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Ze)return;
Qj[i]=Ze;zb=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QB=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QB]){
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
if(zb>-1e8){
double merit=zb+min(bias,.23*(zb-qv+(close?0:zb-third)));
if(merit>high){
high=merit;qi=QV;qY=ins;qd=send;
zu=max(zu,high-bias-floorGap*credit-zr);
}
}
};
++Ze;
int rad=narrow?17:close?7:zo(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zP[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zP[v]+1);if(!--cnt)break;}}
if(!qi.end)break;
for(int k:{qi.Q2,qi.Q7,qi.QM,qi.end})ban[r.at(k-1)][r.at(k)]=qz;
auto [a,b,c,d]=qi;
auto qx=[&](int k){return qo[r.at(k-1)][r.at(k)];};
z2-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qi,qY);
z2+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.qH()>zy+1e-12){break;}
if(t>=1&&r.value.qj<=qk&&r.value.qH()-z2>zV&&r.value.qH()-z2>qS-.175/n){
zV=r.value.qH()-z2;Qb=z2;branch=r.qI;
}
if(r.value.qH()<zy-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zE(ans,r.qI,zo(2),stop);
bool win=qa.qH()>zy+1e-12;
if(zO.value.qH()>swarm[zt].qs){swarm[zt].qs=zO.value.qH();swarm[zt].qi=ql;}
if(win){swarm[zt].qs=qa.qH();swarm[zt].qi=ans;zL=0;q5=max(6,q5-2);}
else if(++zL%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zV>qS?2:.28);
if(win||zL>=340){
if(zL>=340||touched.size()>30)reset();
zL=0;ql=ans;zO=zD(ans);Qw=zs(ans);qS=qa.qH()-Qw;
}else if(zV+Qb>zy-.86/n&&zV>qS+drift*log(zN())){
ql=move(branch);qS=zV;Qw=Qb;zO=zD(ql);
}
if(zL&&zL%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qi=-1e9;
for(int x=0;x<25;x++){
int j=1+zo(n-1),u=ql[j-1],v=ql[j];
double s=(.04/n+loss(u,v))/(1+30*n*max(0.f,qo[u][v]));
if(s>qi){qi=s;k=j;}
}
bump(k);
}
Qw=zs(ql);qS=zO.value.qH()-Qw;
}
}
reset();
}
void search(){
if(QJ()){Qo=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qB()+.75,zJ*.35));
if(!qh) QE(min(hard*.2,qB()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zm))qf=min(qf,qB()+.61);
if(qa.qj>qk) rescue(hard);
if(qa.qj>qk||qB()>=qf)return;
QS();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zm){
for(int t=0;t<3&&!Qo&&qB()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qr);
qR(matching(denom,0.,0.,min(qf*.30,qB()+.29)));
if(Q+qa.qe.qr==denom)break;
}
}
}
if(Qo)return;
zD Zd(ans);
Zd.z0(min(qf,qB()+.14),16);
if(zm&&qh) zK(min(qf,qB()+.65));
int z5=0;
for(int u=0;u<n;++u) z5+=Hi[u]-Lo[u];
bool zV=!qh&&z5<75*n;
qE Qi=q6;
if(!qh&&z7.qj<qk-qk/200){
for(int q4=0;q4<4&&qB()<qf*.13;++q4){
qE qc=bundles(q4<2?q6:ans,.02+q4*.019,q4%2);
if(eval(qc).qj>qk)continue;
zD zw(qc);
qR(qc);
zw.z0(min(qf,qB()+.023),5);
zE(ans,zw.qI,q4%2,min(qf,qB()+.012));
}
}
double QZ=qa.qH();
int zL=0;
for(int qq=0;qB()<qf;++qq){
if(qa.qH()>QZ+1e-8){QZ=qa.qH();zL=0;}
else ++zL;
if(zL>=5&&qB()>.94&&(n<=68||z5<=9*n))break;
bool qX=!zm&&z7.qj>=qk-qk/200;
if(zV&&!qX&&qB()<qf){
int w=qq%3==0?15:qq%3==1?10:22;
int Qk=min(qq%3==0?620:470,148000/n);
qE zw=Qq(ans,w,Qk,qq%2,qq%3==1?.72:1.,qq%3==1?.2:.78,
min(qf,qB()+.50),true);
if(eval(zw).qj<=qk){
zD tune(zw);
tune.z0(min(qf,qB()+.03),5);
}
}
if(!qh&&qB()<qf){
int w=qX?5:(qq%3==0?4:qq%3==1?7:9);
bandSearch(ans,w,min(qf,qB()+(qX?.25:.12)));
}
if(qX&&!qh&&qB()<qf){
int qD=qq%3==0?14:qq%3==1?21:10;
int qA=min(520,106000/n);
Qq(qq%3==0?q6:ans,qD,qA,qq%2,
max(1.,marginal*(qq%2?.90:1.04)),qq%3==0?.0:.35,
min(qf,qB()+.49),true);
}
if(qq&&!qh){
double qb=min(qf,qB()+.035);
for(int k=0;k<3&&qB()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zm&&qh&&qq) zK(min(qf,qB()+.15));
qE old=ans;
qE qc=ans;
if(qq%4==2&&(qX||qh||qq>4)){
qE qv=(!qX&&!qh)?
bundles(q6,.1,zo(2)):qW(q6,zo(2),.6+zN()*2.);
Sol v=eval(qv);
if(v.qj<=qk){
qR(qv);
qc=move(qv);
} else if(qX) qc=q6;
}
if(qq&&qh&&qq%3==1){
qE qv=matching(max(1,Q+qa.qe.qr),zm?0.:5.,.02*zN(),min(qf,qB()+.12));
if(eval(qv).qj<=qk){
qR(qv);
qc=move(qv);
}
}
zD work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qh) slice*=.45;
if(zV&&!qX) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qf-reserve,qB()+slice),qq);
if(!qh&&qB()<qf){
double qb=min(qf,qB()+.050);
zE(ans,work.qI,qq&1,qb);
zE(ans,Qi,!(qq&1),qb);
zE(ans,old,qq&1,qb);
Qi=work.qI;
}
if(qB()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zD polish(ans);
polish.z0(min(qf,qB()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qj<=qk)Zh(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
