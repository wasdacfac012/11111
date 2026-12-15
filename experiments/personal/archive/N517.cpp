#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qA = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q3 = Clock::now();
double zK = 4.30;
double qv(){ return chrono::duration<double>(Clock::now()-Q3).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zf(int count){ return (uint64_t(rng())*count)>>32; }
double zV(){ return (rng()+0.5)/4294967296.; }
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
zh qT(bool QP=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zh value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qd();
}
if(!QP)return value;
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
int qp=0,zt=0;
Link operator+(Link b) const{ return{qp+b.qp,zt+b.zt}; }
Link operator-(Link b) const{ return{qp-b.qp,zt-b.zt}; }
};
struct zB{
zh zA=0,z0=0;
zB operator+(zB b) const{ return{zA+b.zA,z0+b.z0}; }
zB operator-(zB b) const{ return{zA-b.zA,z0-b.z0}; }
};
zh zQ(zB a,zB b){ return b.zA*a.z0-a.zA*b.z0; }
int n,Q,Lo[qA],Hi[qA];
zh qj,zi;
double zo;
zB zv[qA];
Link zp[qA][qA];
qE pre[qA],z3[qA],topo;
bitset<qA> q4[qA],succs[qA];
bool qg=true,zm=true;
struct Sol{
zh qi=INF;
Link qe;
double q1() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zo - qe.zt*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qj||qu.qi>qj)return qi<qu.qi;
return q1()>qu.q1()+1e-13;
}
};
Sol qa,z5;
qE ans,q6;
bool readProblem(){
n=zq.qT();
if(n<1||n>=qA)return false;
zh Q7=zq.qT();
qj=zq.qT();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qT(true);
zv[i]={zq.qT(),zq.qT()};
zi+=Q7*zv[i].z0+zq.qT()*zv[i].zA;
if(zQ(zv[i],zv[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qp=zq.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zt=zq.qT(true);
int m=zq.qT();
qg=(m==0);
while (m--){
int u=zq.qT()-1,v=zq.qT()-1;
z3[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qT()-1;
Hi[u]=zq.qT()-1;
qg &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q4[u].count()));
for(int v:z3[u]){
q4[v]|=q4[u];
q4[v].set(u);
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
Sol value{zi,{}};
zh context=0;
bitset<qA> Qj;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qi+=context*zv[u].z0;
context+=zv[u].zA;
value.qe=value.qe+zp[q8][u];
q8=u;
}
return value;
}
void qR(const qE& qc){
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
vector<int> qK(n),qw(n),q5(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q5[qB]=q5[qB&(qB-1)]+zv[__builtin_ctz(qB)].zA;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qw[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q5[qB]*zv[u].z0);
}
}
qE zy;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qK[u]&~qB)&&tail[qB]==tail[qd]+q5[qB]*zv[u].z0){
zy.push_back(u);
qB=qd;
break;
}
}
}
qR(zy);
if(n>11)return false;
zy.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qC)->void{
if((++calls&4095)==0&&qv()>zK*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qR(zy);
return;
}
for(int s=qw[zy.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zh qi=cur.qi+q5[z4]*zv[u].z0;
if(qK[u]&~z4||qi+tail[qd]>qj)continue;
zy.push_back(u);
visit(visit,qd,{qi,cur.qe+zp[qC][u]},u);
zy.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qV(const qE& hint,bool qh,double focus){
vector<int> Qc(n),rel(n),QG(n),qP(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qc[u]=qh?n-1-Lo[u]:Hi[u];
++QG[Qc[u]];
qP[u]=(qh?z3[u]:pre[u]).size();
}
for(int i=0,zz=0;i<n;++i){
zz+=QG[i];
QG[i]=i+1-zz;
}
qE result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qc[u]>bound)continue;
Link zP=qh?zp[u][q8]:zp[q8][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zt)+.04*zV());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qh?pre[pick]:z3[pick])) --qP[v];
for(int j=i+1;j<Qc[pick];++j) --QG[j];
result.push_back(pick);
q8=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qh=false){
qE qs(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qh?pre[u]:z3[u])) if(Qb[v]!=qy){
Qb[v]=qy;
if(qs[v]<0||self(self,qs[v],qy)){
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
vector<zB> size(zv,zv+n);
vector<qE> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qE qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zh zx=u<0?0:zQ(size[u],size[v]);
if(u<0||(qh?zx>0:zx<0)){
u=v;
tie=false;
} else if(!zx) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qU:q7[qs[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qh) reverse(qU.begin(),qU.end());
return qU;
}
void Qr(const qE& a,const qE& b,double zl,int Qv){
if(a.empty()||b.empty()||qv()>=zl)return;
const qE* zd[2]={&a,&b};
int QU[qA],where[qA],qK[qA]={};
int count[2]={int(a.size()),int(b.size())};
zh zA[2][qA]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zd[s])[j];
QU[u]=s;
where[u]=j;
zA[s][j+1]=zA[s][j]+zv[u].zA;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QU[u]!=QU[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zz=(count[0]+1)*stride;
struct Step{ zh qJ; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zz);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zL=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zd[s])[index],to=at+(s?1:stride);
if(zL<Lo[u]||zL>Hi[u]||qK[u]>zL-index||grid[to].low==INF)continue;
zh qr=zv[u].z0*(zA[0][i]+zA[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qw=qj-zi-grid[0].low;
qE qc;
for(int at=0;at!=zz-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qw<0)return;
vector<array<double,2>> value(zz);
double zJ=1,low=1,high=0;
for(int it=0;it<Qv&&qv()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zp[u][v].qp/qm-zp[u][v].zt*rho; };
for(int at=zz-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& za=grid[x.to];
double future=za.qP ? -1e100:0.;
for(int h=0;h<za.qP;++h)
future=max(future,zP(x.u,za.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qJ*zo;
}
}
int q8=n;
zh qM=Qw;
qc.clear();
bool constrained=false;
for(int at=0;at!=zz-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zP(q8,cell.move[1].u)>value[at][0]+zP(q8,cell.move[0].u);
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
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qe.qp==qm)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zn,const qE& qd){
int a[3][qA],l[3]={},id[qA],at[qA],need[qA][3]={};
zh sum[3][qA]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zv[u].zA;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z0=1;
for(int pass=0;pass<9&&qv()<zK*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qv()>zK*.65)return false;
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
double d=(!k?0:p[j])+e.qp/qm-e.zt*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zv[u].zA)*zv[u].z0*zo*z0;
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
if(r.qi>qj){z0*=10;continue;}
if(z0>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qL[2][qA],QZ=1;
bool pr;
template<class F>void QB(F c,double Qy,int Qv,double q8){
double Q1[2][qA]={};
for(int h=0;h<Qv&&qv()<q8;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qy;
Q1[a][i]+=(v-Q1[a][i])*.76;
}
}
memcpy(qL,Q1,sizeof Q1);
}
void braid(qE zn,const qE& qd,int qz,double z0,double qb,bool rev,double Q5){
int m=zn.size();
if(m<2||m>96||qv()>=qb)return;
int nx[qA],id[qA],Qc[qA],Qp[qA],Qu[qA]={};
qE zd[96];
zB suf[qA];
for(int i=0;i<m;i++){
auto& l=zd[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zB a=zv[u];if(rev)swap(a.z0,a.zA);
suf[u]=suf[q8]+a;Qu[u]=Qu[q8]+1;q8=u;
}
}
static zh D[qA][qA],qJ[qA][qA];
static double link[qA][qA];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zh zc=zi;
for(int i=0;i<m;i++)for(int u:zd[i]){
zc+=(suf[u].zA-suf[nx[u]].zA)*suf[nx[u]].z0;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q4[x])[y]||Qp[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zA-suf[nx[x]].zA)*suf[y].z0;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zc+=D[zd[i][0]][zd[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qp/qm-e.zt*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q4[j][i]:q4[i][j])||Qp[i]+1>Qc[j]||Qp[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qA][qA],Z[qA][qA],P[qA][qA];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zo*n*z0;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q4[p])[q]||Qp[p]+1>Qc[q]||Qp[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qC,q8;zh qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Zc{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qC,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,zc};
for(int i=0;i<m;i++)first.QA[i]=zd[i][0];
vector<State> qS(1,first),zR;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Zc> buf;buf.reserve(m*qz);
uint64_t QQ[qA],zu=67438199;
for(int i=0;i<n;i++){zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;QQ[i]=zu;}
double Zg=z0*zo;
double bias[qA];
for(int u=0;u<n;u++)bias[u]=log(Qu[u])*Q5/n;
for(int k=0;k<n;k++){
if(qv()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.QA;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qh!=-1||Qc[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?z3[u]:pre[u]))if(Qu[a[id[v]]]>=Qu[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zg+bias[u]-hold,q.qC,u,q.qr+c};
uint64_t key=p.key^QQ[u];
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
t=qS[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qC,e->q8});e->qC=hist.size()-1;
}
}
qS.swap(zR);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qC;k>=0;k=hist[k].qC)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QJ(){
qE ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qV(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qE qs=cover();
qE qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qs[u]<0) zn.push_back(u);
else qd[qs[u]]=u;
}
if(zn.size()==1)return qa.qi<=qj;
if(zn.size()==3&&weave(zn,qd))return true;
int zG=0;
for(int u=0;u<n;u++)zG+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&zG>60*n){
int m=zn.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qv()<1.6;z++){
braid(zn,qd,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qE zd[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) zd[s].push_back(u);
Qr(zd[0],zd[1],min(zK*.65,qv()+.25),22);
}
if(zm)return false;
qE z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qv()<zK*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z3[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qV(qc,back,0));
qR(qV(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zv[x],zv[y])>0;});
qR(qV(ql,false,0));
qR(qV(ql,true,0));
return false;
}
bool Qo=false;
qE matching(double qm,double z0,double noise,double qb,const vector<qE>& pieces={}){
const bool q3=!pieces.empty();
int m=q3?int(pieces.size()):n+1;
auto expand=[&](const qE& qd){
qE qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q3) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q3){
Link e=zp[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zt-e.qp/qm;
continue;
}
double w=rho*zp[u][v].zt-zp[u][v].qp/qm;
if(u<n&&v<n){
if(q4[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z0*max(0LL,-zQ(zv[u],zv[v]))*zo;
}
qr(u,v)=w+noise*zV()/n;
}
vector<int> zU(m,-1),qd(m,-1),qC(m);
vector<double> zj(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zs=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zH=-1;
double QL=0;
while (u!=-1){
double zc=u==QI?0:QL-qr(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zc+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qC[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zU[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zs+1e-12)return false;
QL=qF[v];
done[v]=1;
zH=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qF[j]-QL;
while (zH>=0){
u=qC[zH];
zU[zH]=u;
swap(qd[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qv()>=qb)return{};
if(!augment(row))return{};
}
if(zm&&z0==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q3) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zt-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Zb=[&](auto&& dfs,int Qx)->void{
if(qv()>=qb||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q4=log(qm)-1.+Q/qm-sum-z5.qi*zo;
if(Q4<=qa.q1()+1e-12)return;
vector<int> cycle;
bitset<qA> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> Qz;
for(int u=i;!Qj[u];u=qd[u]){
Qj.set(u);
++size;
if(!locked[qd[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q4);
qR(expand(qd));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zj;
int QP=0;
for(int u:cycle){
if(qv()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zs=qr(u,v)-zj[v]+Q4-qa.q1();
if(augment(u,zs)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zj=oldPotential;
locked[v]=1;
++QP;
}
for(int k=0;k<QP;++k) locked[qd[cycle[k]]]=0;
};
Zb(Zb,0);
if(complete&&!q3&&leafBound<=qa.q1()+1e-11)
Qo=true;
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
priority_queue<Join> Q6;
auto qO=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q6.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qv()>=qb||Q6.empty())return{};
auto [loss,u,v,x,y]=Q6.top();
Q6.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zM(double qb){
if(n<12)return;
vector<double> z8(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qv()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zf(min(n,120)));
int center=zf(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zp[u][v].qp/qm-rho*zp[u][v].zt);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=zV();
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
bitset<qA> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QR(1);
for(int i=0;i<n;++i){
if(split[i]) QR.emplace_back();
QR.back().push_back(ans[i]);
}
QR.push_back({n});
qR(matching(qm,0.,0.,min(qb,qv()+.014),QR));
}
}
struct Node{
zh zA,zY;
int begin,end;
};
struct Edge{
int u,to;
zh qJ;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.q1()+1e-11;
}
void zg(vector<Node>& qZ,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QN=[&](const qE& zy,zh=INF){
if(qN) qR(qE(zy.rbegin(),zy.rend()));
else qR(zy);
};
int end=qZ.size()-1;
qZ[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qG=qZ[i];
int qR=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qe[j];
if(qZ[x.to].zY==INF)continue;
x.qJ+=qZ[x.to].zY;
qG.zY=min(qG.zY,x.qJ);
qe[qR++]=x;
}
qG.end=qR;
for(int j=qG.begin;j<qG.end;++j) qe[j].qJ-=qG.zY;
}
if(qZ[0].zY>=INF)return;
const zh Ql=qj-zi-qZ[0].zY;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qJ) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QN(qc,qj-Ql);
if(Ql<0)return;
vector<zh> QH(qZ.size(),INF);
QH[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qG=qZ[i];
int begin=qG.begin;
qG.begin=z4;
if(QH[i]<=Ql) for(int j=begin;j<qG.end;++j){
Edge x=qe[j];
zh qr=QH[i]+x.qJ;
if(qr>Ql)continue;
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
return zp[u][v].qp/qm-rho*zp[u][v].zt;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qv()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qv()>=qb)return;
const auto& qG=qZ[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zF(x.u,qe[p].u));
x.value=qk-lambda*zo*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qG=qZ[i];
int Qn=qG.begin;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qk){qk=d;Qn=p;}
}
const auto& x=qe[Qn];
zO+=x.qJ;
qp+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Ql;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qG=qZ[i];
int Qn=-1;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zF(q8,qe[p].u);
if(d>qk&&qe[p].qJ<=left){
qk=d;
Qn=p;
}
}
auto& x=qe[Qn];
qc.push_back(x.u);
left-=x.qJ;
q8=x.u;
i=x.to;
}
QN(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zo*(double(Ql)-qj-lambda*zO+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Ql&&(lambda==1||zO==Ql) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Ql){
lo=lambda; lowGain=qp; lowCost=zO;
} else{
hi=lambda; highGain=qp; highCost=zO;
if(lambda==1||zO==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qv()>=qb||Ql==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qj-Ql)*zo;
double zH=qa.q1()-q0;
struct Label{ double zF; zh money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qC,zh cash,double qt)->void{
if((++calls&2047)==0&&(qv()>=qb||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qt>zH+1e-12){
QN(qc);
zH=qa.q1()-q0;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qZ[qG].begin;p<qZ[qG].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zF(qC,x.u)+x.value;
if(qt+value+(lambda-1)*cash*zo<=zH+1e-12)continue;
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
zh rest=cash-x.qJ;
double zI=qt+zF(qC,x.u)-x.qJ*zo;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zF>=zI){dominated=true;break;}
if(z.money<=rest&&z.zF<=zI) *link=z.qd;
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
explore(explore,0,n,Ql,0.);
}
void QC(double qb){
using Set=bitset<qA>;
if(qg&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qz=0;
for(int u=0;u<n;++u) qz+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qz);
}
if(peak>32&&n>20){
qE qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qA];
uint64_t zu=913187;
for(int u=0;u<n;++u){
zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;
hashes[u]=zu;
}
vector<Prefix> qS(1),zR;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int zc=0;
for(int k=0;k<n;++k){
qE qM;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QV=qZ.size();
for(const auto& p:qS){
if((zc&255)==0&&(qv()>qb||qe.size()>680000||qZ.size()>240000))return;
qZ[zc].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z4[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q4[u]&~p.z4).any())continue;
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
qZ.push_back({qZ[zc].zA+zv[u].zA,INF,0,0});
}
qe.push_back({u,QV+table[h],qZ[zc].zA*zv[u].z0,0});
}
qZ[zc].end=int(qe.size());
++zc;
}
if(zR.empty())return;
qS.swap(zR);
}
if(qv()<qb&&qS.size()==1) zg(qZ,qe,qb,false,true);
}
struct zC{
int Q3,Q8,QM,end;
};
struct zD{
qE qH;
int zL[qA];
zB ze[qA];
Sol value;
double qx=0;
zh Ql;
explicit zD(qE zy):qH(move(zy)),value(eval(qH)),Ql(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zL[u]=k;
ze[k+1]=ze[k]+zv[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Za(zC m) const{
if(qg)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z3[u]) if(zL[v]>=b&&zL[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zL[v]>=b&&zL[v]<c)return false;
}
int QS=(d-c)-(b-a);
if(QS>0){
for(int k=b;k<c;++k) if(k+QS>Hi[qH[k]])return false;
} else if(QS<0){
for(int k=b;k<c;++k) if(k+QS<Lo[qH[k]])return false;
}
return true;
}
double test(zC m,double qn,Sol& qY,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qg&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zh Qg=0;
if(!zm){
zB left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qg=zQ(left,middle+right)+zQ(middle,right);
}
zh qi=value.qi+Qg;
if(qi>Ql)return qn;
int QA=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zx=zp[QA][u]+zp[y][tail]-zp[QA][x]-zp[v][tail];
if(b==c) zx=zx+zp[v][x]-zp[y][u];
else{
int f=qH[b],l=qH[c-1];
zx=zx+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qg*zo+rho*zx.zt;
if(qi>qj||value.qi>qj)
charge+=qx*zo*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zc=Q+value.qe.qp;
double gainChange=0;
if(zx.qp){
if(zc>0&&zc+zx.qp>0){
double r=double(zx.qp)/zc;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zx.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QK&&!Za(m)))return qn;
qY={qi,value.qe+zx};
return deltaScore;
}
void apply(zC m,Sol qY){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qY;
if(value.beats(qa)||value.qi<z5.qi) qR(qH);
}
void zZ(double qb,int sweeps){
Ql=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qv()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zf(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qv()>=qb)return;
double qn=1e-13;
Sol qY;
zC qk{};
auto consider=[&](zC m){
Sol zI;
double d=test(m,qn,zI);
if(d>qn){
qn=d;
qk=m;
qY=zI;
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
apply(qk,qY);
Ql=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qA],inE[qA];
void QT(){
int zG=0;for(int i=0;i<n;i++)zG+=Hi[i]-Lo[i];
pr=zG>=70*n&&n>50&&qv()<1.14;
if(pr&&!zm&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QZ=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zv[i],zv[j])>0;});
int loc[qA];
zB cum[qA];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zv[s[i]];}
static float ql[qA][qA];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zt-zp[i][j].qp/qm;
if(!zm){
zB p=zv[i]+zv[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zv[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zQ(zv[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zv[s[b]]);
if(loc[i]>loc[j])d+=zQ(zv[j],zv[i]);
z+=d*zo*.95*QZ;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any()?0.:-double(ql[i][j]);},zm?.34:.64,15,qv()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any())continue;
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
int i=zf(n),j=0;
unsigned kind=zf(16);
if(kind<8){
int u=qc.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zf(wanted.size()),zf(wanted.size()));
j=qc.zL[wanted[z8]];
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
int zG=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zf(min(zG/2,8));
int right=zf(2)?left:1+zf(min(zG-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zf(min(zG-1,12));
int k=zf(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QX(zD& r,double temp){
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
for(int p:pre[u]) if(r.zL[p]<i) lo=max(lo,r.zL[p]+1);
for(int s:z3[u]) if(r.zL[s]>=e) hi=min(hi,r.zL[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zP=[&](int a,int b){
return zp[a][b].qp*slope-zp[a][b].zt*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zB load=r.ze[e]-r.ze[i];
double q9[qA];
zh spare=r.Ql-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qr=zQ(r.ze[i]-r.ze[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zo:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qr=zQ(load,r.ze[j+len]-r.ze[e]);
q9[j]=qr<=spare?insert(u,r.at(j+len))-qr*zo:-1e80;
qk=max(qk,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qk) sum+=exp((q9[j]-qk)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,zV()*sum)-q9;
if(j==i||j>hi)return;
zC m=j<i?zC{j,i,i,e}:zC{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zE(qE a,qE b,bool qh,double qb){
if(a==b||qv()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qA],ib[qA];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qA]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qv()>=qb)return;
int q0=qZ.size();
qd.clear();
for(auto Q9:qS){
int x=Q9.x,y=Q9.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zL=qh?n-1-k:k;
if(zL<Lo[u]||zL>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zB qW=zv[u];
if(qh) swap(qW.zA,qW.z0);
if(index[i]<q0){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zA+qW.zA,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zA*qW.z0,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zg(qZ,qe,qb,qh);
}
void bridge(zD& r,double temp){
int k=zf(n),u=r.qH[k];
bool qh=zf(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zf(adj.size()),zf(adj.size()))],j=r.zL[v];
if(qh) swap(k,j);
if(j==k+1)return;
zC qk{};
Sol pick;
double zK=temp*log(zV());
auto qO=[&](zC m){
Sol val;
double d=r.test(m,zK,val);
if(d>zK){zK=d;qk=m;pick=val;}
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
void Zd(zD& qU,double qb,int qo){
double begin=qv();
if(qb<=begin)return;
bool qX=!zm&&z5.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zm&&qg) heat*=.48;
if(!zm&&qg&&!qo) heat=.094/n;
if(!qX&&!zm&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qU.qH;
qU.Ql=qX&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qv()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zm?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qg&&!qX){
qE qa=ans;
zE(qa,qU.qH,qo&1,min(qb,qv()+.006));
zE(checkpoint,qU.qH,!(qo&1),min(qb,qv()+.006));
checkpoint=qU.qH;
nextJoin+=.16;
}
qU.qx=5+200*t*t*t;
if(t>.83&&qU.value.qi>qj) qU=zD(ans);
if(t>.83) qU.Ql=qj;
if(!qX&&!zm){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qg?10:52;
for(int k=0;k<moves;++k) QX(qU,temp*.92);
}
for(int qW=0,zz=qX||zm?1024:448;qW<zz;++qW){
zC move=propose(qU);
if(!move.end)continue;
Sol qY;
double zs=temp*log(zV());
if(qU.test(move,zs,qY)>zs) qU.apply(move,qY);
}
}
}
qE Qq(qE ref,int qD,int qz,bool qN,double z0,
double bias,double qb,bool zT=false){
using zN=uint64_t;
if(qv()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qA],rel[qA],Qc[qA];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qN?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qD,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zp[v][u]:zp[u][v];
return n*(e.qp/qm-rho*e.zt);
};
double row[qA]={},col[qA]={};
for(int qW=0;qW<4&&bias>0;++qW){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(qW&1)?b:a,v=(qW&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qN?q4[v][u]:q4[u][v]))continue;
double z=worth(u,v)-((qW&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (qW&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q3((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q3[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zh{int u,zb;};
struct End{double qt;int u,zb;};
struct Group{zN qB;End qk,qu;};
vector<Zh> history;
history.reserve(2*qz*n);
vector<Group> qI,qd;
const End empty{-1e80,n,-1};
qI.push_back({(zN(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qD+8)) size*=2;
vector<int> Q2(size,-1),qy(size,-1);
vector<zN> keys(size);
qd.reserve(qz*(qD+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,za;};
vector<Proposal> list;
vector<int> zW;
int Qd=0;
if(zT){
qZ.reserve(n*qz+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qD+2));
zW.resize(qz*(qD+2)+1);
}
const double Zg=(qN?-1.:1.)*n*z0*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qv()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zN need[64]={},zl[64]={},released=0;
zN full=(zN(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zN(1)<<p;
zl[max(0,Qc[u]-k)]|=zN(1)<<p;
for(int a:(qN?z3[u]:pre[u]))
if(loc[a]>=left) need[p]|=zN(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qI){
zN z2=full&~g.qB;
zN qw=z2&released;
if(!(g.qB&1)) qw&=1;
for(int d=0;d<qD&&qw;++d){
zN Qm=z2&zl[d];
if(__builtin_popcountll(Qm)>=d+1){qw&=Qm;break;}
}
if(!qw)continue;
const double* a=&q3[g.qk.u*(n+1)];
const double* b=&q3[g.qu.u*(n+1)];
zB crossed;
while (qw){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zN bit=zN(1)<<p;
z2^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qt+a[u],t=g.qu.qt+b[u];
double value=max(s,t)-Zg*zQ(crossed,zv[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zb:g.qu.zb};
zN za=(g.qB|bit)>>1;
int h=int((za*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[Q2[h]].qB!=za) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=za;
Q2[h]=int(qd.size());
qd.push_back({za,end,empty});
} else{
auto& e=qd[Q2[h]];
if(end.qt>e.qk.qt){e.qu=e.qk;e.qk=end;}
else if(end.qt>e.qu.qt) e.qu=end;
}
if(zT) list.push_back({Qd+int(&g-qI.data()),u,Q2[h]});
}
}
crossed=crossed+zv[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.qk.qt>b.qk.qt;});
if(zT){
zN Qf=(zN(1)<<qD)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qB==Qf){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zT){
int q0=qZ.size();
qZ.resize(q0+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zN key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zW[Q2[h]]=q0+i;
}
int it=0;
for(int j=Qd;j<q0;++j){
Node& qG=qZ[j];
qG.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.za];
if(to<0)continue;
int u=x.u;
zB qW=zv[u];
if(qN) swap(qW.zA,qW.z0);
qZ[to].zA=qG.zA+qW.zA;
qe.push_back({u,to,qG.zA*qW.z0,0});
}
qG.end=qe.size();
}
Qd=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zb});
e.zb=int(history.size())-1;
};
save(g.qk);
if(g.qu.qt>-1e75) save(g.qu);
}
qI.swap(qd);
}
qE qc;
for(int i=qI[0].qk.zb;i>=0;i=history[i].zb) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qR(qc);
if(zT&&qv()<qb) zg(qZ,qe,qb,qN);
return qc;
}
void bandSearch(qE zc,int w,double qb){
if(qv()>=qb||zc.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qA],qK[qA];
for(int k=0;k<n;++k) where[zc[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qv()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zc[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qK[j-left]=qB;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zc[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
zh zA=qZ[id].zA;
unsigned q2=(qB&1)?qw&~qB:qw&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qK[j]&~qB)continue;
int u=zc[left+j],za=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(za)>>w)>(w==7?2:1))continue;
if(lookup[za]<nextLayer){
lookup[za]=qZ.size();
qZ.push_back({zA+zv[u].zA,INF,0,0});
qd.push_back(za);
}
qe.push_back({u,lookup[za],zA*zv[u].z0,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(qZ,qe,qb);
}
void remix(const qE& qc,double qb,int Qv){
qE zd[2];
int run=1+zf(6),QU=0;
for(int u:qc){
if(!zf(run)) QU^=1;
zd[QU].push_back(u);
}
Qr(zd[0],zd[1],qb,Qv);
}
void rescue(double qb){
for(int k=0;k<90&&qv()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z3;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zf(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qV(qc,back,0));
}
for(int it=0;qa.qi>qj&&qv()<qb;++it){
if(!q6.empty()){
zD work(q6);
work.zZ(min(qb,qv()+.08),12);
if(qa.qi>qj) bandSearch(q6,4,qb);
if(qa.qi>qj&&qv()<qb)
Qq(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qv()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qv()<qb;++t) remix(q6,qb,0);
}
if(qa.qi<=qj)return;
qE qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z3[u]:pre[u];
if(!q2.empty()) qs[u]=q2[zf(q2.size())];
}
qE qc=contract(qs,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qE qY=qV(qc,dir,0);
qR(qY);
if(qa.qi<=qj)return;
if(!qY.empty()&&qv()<qb){
zD repair(qY);
repair.zZ(min(qb,qv()+.04),8);
}
}
}
}
qE bundles(const qE& Qf,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qc;
double center;
bitset<qA> in,qC,qd;
};
vector<Block> q7(n);
int zU[qA],Qs[qA];
for(int k=0;k<n;++k){
int u=Qf[k];
zU[u]=u;
Qs[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qC=q4[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zp[u][v].qp/max(1.,Q+88000.*(n-1))-zp[u][v].zt*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qt=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zx=qt-.5*(row+col);
double zJ=zx+.27*qt+jitter*(zV()-.5);
zJ-=.12*abs(Qs[u]-Qs[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qC&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qC|y.qC)&~all;
auto z3=(x.qd|y.qd)&~all;
if((pre&z3).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z3.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qC=pre;x.qd=z3;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q7[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qV(hint,inverse,0);
}
void QO(double stop,double heat){
if(n<6||qv()>=stop)return;
double begin=qv();
int tries=0;
static int ban[qA][qA];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qA]={},in[qA]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qp*denom-z.zt*rho;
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
int zG=0; for(int i=0;i<n;i++)zG+=Hi[i]-Lo[i];
bool narrow=zG<n*100;
double qm=heat/n;
int Qj[qA]={},Zf=0;
qE qI=ans;
double qC=qa.q1();
static float qr[qA][qA];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qA][qA];
vector<pair<int,int>> touched;
auto zz=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qI[k-1],v=qI[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q5=6;
zD QF(ans);
double QD=0;
while(qv()<stop){
double rent=0;
if(QZ>1){
qC=QF.value.q1()-QD;
rent=(QZ-1)*zo*clamp(6.2*(stop-qv())/(stop-begin)-.54,0.,1.);
}
zD r=QF;
double z1=QD,Qa=0;
qE branch;
double zS=-1e90;
double zw=qa.q1();
++tries;++qy;
int op=0;
double ticket=zV()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zf(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zf(2);
double zr=qm*(.3+zV())*(1.25-.82*(qv()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zf(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zL[list[zf(min(7,int(list.size())))]];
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
r.Ql=qj+qj/800;
r.qx=3;
if(QZ>1||(!narrow&&zf(8))){
struct Zc{
zD r;
int Qm;
double qx;
};
struct Pick{
zC m;Sol v;
int qd,who,u,vv;
double qt,tax;
};
vector<Zc> qS,QE;
qS.reserve(10);QE.reserve(10);
qS.push_back({QF,cut,QD});
double QY=.81+.14*zV();
int Qk=4+zf(4);
static int Qb[qA][qA];
for(int z=0;z<min(Qx,17)&&qv()<stop;z++){
Pick top[10];int num=0;
double qn=qC-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qG=qS[j];auto& p=qG.r;
int k=qG.Qm;
Qb[p.at(k-1)][p.at(k)]=qy;
double zc=p.value.q1()-qG.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qy)return;
zh Qg=mode==0?0:zQ(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qi+Qg>qj)return;
double q=zc+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qg*zo;
double val=q+QY*loss(u,v)-rent*(p.value.qi+Qg-QF.value.qi);
if(val+.3*zr<=qn)return;
val+=.3*zr*zV();
if(val<=qn)return;
int zL=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zL=r;break;}
if(zL<num&&val<=top[zL].qt)return;
zC mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Za(mv))return;
tsol={p.value.qi+Qg,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qx+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zL==num)num=min(num+1,Qk);
while(zL&&top[zL-1].qt<val){top[zL]=top[zL-1];zL--;}
top[zL]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qn=top[num-1].qt;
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
add(p.zL[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zL[v],false);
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
int i=p.zL[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zL[u]+1;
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
else if(qg)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qt=p.v.q1()-p.tax-rent*(p.v.qi-QF.value.qi);
if(qt>max(zS,qC-.16/n)){zS=qt;branch=row.qH;Qa=p.tax;}
}
if(qa.q1()>zw+1e-12)break;
qS.swap(QE);
}
}else
for(int t=0;t<Qx&&qv()<stop;t++){
zC qk{};
Sol qY;
double high=-1e9,zs=-(t?.62:.48)/n;
int qd=-1;
double zb=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zC QW{};
double bias=.019/n;
auto qO=[&](zC m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zx=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zx+=qr[z][x]-qr[y][u];
else zx+=qr[z][r.qH[b]]+qr[r.qH[c-1]][x]-qr[y][r.qH[b]]-qr[r.qH[c-1]][u];
zB X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zh dc=zQ(X,Y+Z)+zQ(Y,Z);
zh qi=r.value.qi+dc;
if(qi>r.Ql)return;
double qp=zx-zo*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zs)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qy)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qy||ban[r.qH[c-1]][x]==qy)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zr*zV();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zb){
third=qu;qu=zb;zb=ql;QW=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zf(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zf)return;
Qj[i]=Zf;zb=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qH[a-k]]<b-k)break;
qO({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qH[a+k]]>a)continue;
qO({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qH[b-k-1]]<b-1)continue;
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
double merit=zb+min(bias,.23*(zb-qu+(close?0:zb-third)));
if(merit>high){
high=merit;qk=QW;qY=ins;qd=send;
zs=max(zs,high-bias-floorGap*credit-zr);
}
}
};
++Zf;
int rad=narrow?17:close?7:zf(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zL[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zL[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q3,qk.Q8,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z1-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,qY);
z1+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.q1()>zw+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.q1()-z1>zS&&r.value.q1()-z1>qC-.175/n){
zS=r.value.q1()-z1;Qa=z1;branch=r.qH;
}
if(r.value.q1()<zw-1./n)break;
cut=qd;
}
if(!qg&&tries%87==0)zE(ans,r.qH,zf(2),stop);
bool win=qa.q1()>zw+1e-12;
if(win){zX=0;q5=max(6,q5-2);}
else if(++zX%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qC?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qI=ans;QF=zD(ans);QD=zz(ans);qC=qa.q1()-QD;
}else if(zS+Qa>zw-.86/n&&zS>qC+drift*log(zV())){
qI=move(branch);qC=zS;QD=Qa;QF=zD(qI);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zf(n-1),u=qI[j-1],v=qI[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QD=zz(qI);qC=QF.value.q1()-QD;
}
}
reset();
}
void diversify(double stop){
double begin=qv(),zG=stop-begin;
if(zG<.7||n<90||(!zm&&!qg)){QO(stop,.089);return;}
QO(begin+.36*zG,.089);
Sol z7=qa;
qE Qe=ans,here=ans;
int power=4,failed=0;
int qC[qA];
for(int pass=0;qv()+.16<stop;pass++){
double qb=min(stop,qv()+.114+.016*power);
zD p(here);
for(int i=0;i<=n;i++)qC[p.at(i-1)]=p.at(i);
int broken=0;
for(int qW=0;qW<2*power&&broken<power*3&&qv()<qb-.05;qW++){
double qk=-1e20;
zC win{};Sol value;
int loss=0;
for(int h=0;h<240;h++){
int a=zf(n+1),b=zf(n+1),c=zf(n+1);
if(a&&a<n){
int i=p.qH[a-1],j=p.qH[a];
if(h%5<4&&!outE[i].empty()){
auto& list=outE[i];
b=p.zL[list[zf(min(int(list.size()),8))]];
}
if(h%5<3&&!inE[j].empty()){
auto& list=inE[j];
c=1+p.zL[list[zf(min(int(list.size()),9))]];
}
}
if(!((a<b&&b<c)||(b<c&&c<a)||(c<a&&a<b)))continue;
if(b<a&&b<c)swap(a,b),swap(b,c);
else if(c<a)swap(a,c),swap(b,c);
if(a>=b||b>=c)continue;
int l=p.at(a-1),x=p.at(a),m=p.at(b-1),y=p.at(b),r=p.at(c-1),z=p.at(c);
int d=(qC[l]==x)+(qC[m]==y)+(qC[r]==z)
-(qC[l]==y)-(qC[m]==z)-(qC[r]==x);
if(d<2)continue;
zC op{a,b,b,c};Sol Zi;
double qt=p.test(op,-1.75/n,Zi);
if(qt<=-1.75/n)continue;
qt=qt*n+.061*d+.18*zV();
if(qt>qk)win=op,value=Zi,qk=qt,loss=d;
}
if(!win.end)break;
p.apply(win,value);broken+=loss;
}
if(qa.beats(z7)){z7=qa;Qe=ans;}
if(broken<3){here=Qe;power=max(3,power-1);if(pass>0)break;continue;}
ans=p.qH;qa=p.value;
QO(qb,.067+.059*zV());
int dist=0;
for(int i=0;i<n;i++)dist+=qC[i?ans[i-1]:n]!=ans[i];
if(qa.beats(z7)){
z7=qa;here=Qe=ans;power=max(3,power-2);failed=0;
}else{
failed++;
if(dist<power||failed%3==0)power=min(15,power+2);
else if(dist>power*6)power=max(3,power-1);
if(qa.q1()>z7.q1()-.29/n&&failed%4!=0)here=ans;
else here=Qe;
}
qa=z7;ans=Qe;
}
qa=z7;ans=Qe;
QO(stop,.076);
}
void search(){
if(QJ()){Qo=true;return;}
const double hard=zK-.015;
double qf=min(hard,max(qv()+.75,zK*.35));
if(!qg) QC(min(hard*.2,qv()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qg)qf=hard-.02;
if(range>=n*95&&(qg||zm))qf=min(qf,qv()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qv()>=qf)return;
QT();
if(qg){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zm){
for(int t=0;t<3&&!Qo&&qv()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qf*.30,qv()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qo)return;
zD Ze(ans);
Ze.zZ(min(qf,qv()+.14),16);
if(zm&&qg) zM(min(qf,qv()+.65));
int zG=0;
for(int u=0;u<n;++u) zG+=Hi[u]-Lo[u];
bool zS=!qg&&zG<75*n;
qE Qi=q6;
if(!qg&&z5.qi<qj-qj/200){
for(int qW=0;qW<4&&qv()<qf*.13;++qW){
qE qc=bundles(qW<2?q6:ans,.02+qW*.019,qW%2);
if(eval(qc).qi>qj)continue;
zD zu(qc);
qR(qc);
zu.zZ(min(qf,qv()+.023),5);
zE(ans,zu.qH,qW%2,min(qf,qv()+.012));
}
}
double Q0=qa.q1();
int zX=0;
for(int qo=0;qv()<qf;++qo){
if(qa.q1()>Q0+1e-8){Q0=qa.q1();zX=0;}
else ++zX;
if(zX>=5&&qv()>.94&&(n<=68||zG<=9*n))break;
bool qX=!zm&&z5.qi>=qj-qj/200;
if(zS&&!qX&&qv()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qk=min(qo%3==0?620:470,148000/n);
qE zu=Qq(ans,w,Qk,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qv()+.50),true);
if(eval(zu).qi<=qj){
zD tune(zu);
tune.zZ(min(qf,qv()+.03),5);
}
}
if(!qg&&qv()<qf){
int w=qX?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qv()+(qX?.25:.12)));
}
if(qX&&!qg&&qv()<qf){
int qD=qo%3==0?14:qo%3==1?21:10;
int qz=min(520,106000/n);
Qq(qo%3==0?q6:ans,qD,qz,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qv()+.49),true);
}
if(qo&&!qg){
double qb=min(qf,qv()+.035);
for(int k=0;k<3&&qv()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zm&&qg&&qo) zM(min(qf,qv()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qX||qg||qo>4)){
qE qu=(!qX&&!qg)?
bundles(q6,.1,zf(2)):qV(q6,zf(2),.6+zV()*2.);
Sol v=eval(qu);
if(v.qi<=qj){
qR(qu);
qc=move(qu);
} else if(qX) qc=q6;
}
if(qo&&qg&&qo%3==1){
qE qu=matching(max(1,Q+qa.qe.qp),zm?0.:5.,.02*zV(),min(qf,qv()+.12));
if(eval(qu).qi<=qj){
qR(qu);
qc=move(qu);
}
}
zD work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qg) slice*=.45;
if(zS&&!qX) slice*=.68;
double reserve=qg?0.:.10;
Zd(work,min(qf-reserve,qv()+slice),qo);
if(!qg&&qv()<qf){
double qb=min(qf,qv()+.050);
zE(ans,work.qH,qo&1,qb);
zE(ans,Qi,!(qo&1),qb);
zE(ans,old,qo&1,qb);
Qi=work.qH;
}
if(qv()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zD polish(ans);
polish.zZ(min(qf,qv()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qi<=qj)diversify(zK-.016);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
