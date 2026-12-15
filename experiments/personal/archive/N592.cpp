#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zf = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qy = 501;
constexpr zf INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto QT = Clock::now();
double zL = 4.30;
double qx(){ return chrono::duration<double>(Clock::now()-QT).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int q6(int count){ return (uint64_t(rng())*count)>>32; }
double zX(){ return (rng()+0.5)/4294967296.; }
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
zf qV(bool QO=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zf value=0;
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
} zr;
struct Link{
int qp=0,zu=0;
Link operator+(Link b) const{ return{qp+b.qp,zu+b.zu}; }
Link operator-(Link b) const{ return{qp-b.qp,zu-b.zu}; }
};
struct zE{
zf zD=0,z0=0;
zE operator+(zE b) const{ return{zD+b.zD,z0+b.z0}; }
zE operator-(zE b) const{ return{zD-b.zD,z0-b.z0}; }
};
zf zP(zE a,zE b){ return b.zD*a.z0-a.zD*b.z0; }
int n,Q,Lo[qy],Hi[qy];
zf qj,zj;
double zo;
zE zw[qy];
Link zq[qy][qy];
qF pre[qy],z3[qy],topo;
bitset<qy> q7[qy],succs[qy];
bool qh=true,zn=true;
struct Sol{
zf qi=INF;
Link qe;
double q0() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zo - qe.zu*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qj||qu.qi>qj)return qi<qu.qi;
return q0()>qu.q0()+1e-13;
}
};
Sol qa,z6;
qF ans,q9;
bool readProblem(){
n=zr.qV();
if(n<1||n>=qy)return false;
zf Q6=zr.qV();
qj=zr.qV();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qV(true);
zw[i]={zr.qV(),zr.qV()};
zj+=Q6*zw[i].z0+zr.qV()*zw[i].zD;
if(zP(zw[i],zw[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qp=zr.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zu=zr.qV(true);
int m=zr.qV();
qh=(m==0);
while (m--){
int u=zr.qV()-1,v=zr.qV()-1;
z3[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qV()-1;
Hi[u]=zr.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q7[u].count()));
for(int v:z3[u]){
q7[v]|=q7[u];
q7[v].set(u);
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
Sol eval(const qF& qc){
if(int(qc.size())!=n)return{};
Sol value{zj,{}};
zf context=0;
bitset<qy> Qi;
int zb=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qi+=context*zw[u].z0;
context+=zw[u].zD;
value.qe=value.qe+zq[zb][u];
zb=u;
}
return value;
}
void qR(const qF& qc){
Sol v=eval(qc);
if(v.qi<z6.qi){
z6=v;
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
vector<int> qK(n),qv(n),q8(all+1);
vector<zf> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qD=1;qD<=all;++qD)
q8[qD]=q8[qD&(qD-1)]+zw[__builtin_ctz(qD)].zD;
tail[all]=0;
for(int qD=all-1;qD>=0;--qD){
for(int s=qv[__builtin_popcount(qD)]&~qD;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qD))
tail[qD]=min(tail[qD],tail[qD|(1<<u)]+q8[qD]*zw[u].z0);
}
}
qF zA;
int qD=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qD;s;s&=s-1){
int u=__builtin_ctz(s),qd=qD|(1<<u);
if(!(qK[u]&~qD)&&tail[qD]==tail[qd]+q8[qD]*zw[u].z0){
zA.push_back(u);
qD=qd;
break;
}
}
}
qR(zA);
if(n>11)return false;
zA.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z5,Sol cur,int qS)->void{
if((++calls&4095)==0&&qx()>zL*.55) done=false;
if(!done)return;
if(z5==all){
if(cur.beats(qa)) qR(zA);
return;
}
for(int s=qv[zA.size()]&~z5;s;s&=s-1){
int u=__builtin_ctz(s),qd=z5|(1<<u);
zf qi=cur.qi+q8[z5]*zw[u].z0;
if(qK[u]&~z5||qi+tail[qd]>qj)continue;
zA.push_back(u);
visit(visit,qd,{qi,cur.qe+zq[qS][u]},u);
zA.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zj,{}},n);
return done;
}
qF qX(const qF& hint,bool qg,double focus){
vector<int> Qd(n),rel(n),QG(n),qP(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qd[u]=qg?n-1-Lo[u]:Hi[u];
++QG[Qd[u]];
qP[u]=(qg?z3[u]:pre[u]).size();
}
for(int i=0,zC=0;i<n;++i){
zC+=QG[i];
QG[i]=i+1-zC;
}
qF result;
int zb=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qd[u]>bound)continue;
Link zS=qg?zq[u][zb]:zq[zb][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zS.qp/qm-rho*zS.zu)+.04*zX());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z3[pick])) --qP[v];
for(int j=i+1;j<Qd[pick];++j) --QG[j];
result.push_back(pick);
zb=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qg=false){
qF qs(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qz)->bool{
for(int v:(qg?pre[u]:z3[u])) if(Qc[v]!=qz){
Qc[v]=qz;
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
qF contract(qF qs,bool qg,bool& unique){
vector<zE> size(zw,zw+n);
vector<qF> za(n);
for(int i=0;i<n;++i) za[i]={i};
qF qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!za[v].empty()){
zf zz=u<0?0:zP(size[u],size[v]);
if(u<0||(qg?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qW:za[qs[u]];
dest.insert(dest.end(),za[u].begin(),za[u].end());
za[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qr(const qF& a,const qF& b,double zm,int Qw){
if(a.empty()||b.empty()||qx()>=zm)return;
const qF* zh[2]={&a,&b};
int QV[qy],where[qy],qK[qy]={};
int count[2]={int(a.size()),int(b.size())};
zf zD[2][qy]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zh[s])[j];
QV[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zw[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QV[u]!=QV[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zC=(count[0]+1)*stride;
struct Step{ zf qJ; int u,to; };
struct Cell{
zf low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zC);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zM=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zh[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qK[u]>zM-index||grid[to].low==INF)continue;
zf qr=zw[u].z0*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zf Qx=qj-zj-grid[0].low;
qF qc;
for(int at=0;at!=zC-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qx<0)return;
vector<array<double,2>> value(zC);
double zK=1,low=1,high=0;
for(int it=0;it<Qw&&qx()<zm;++it){
double qm=max(1,Q+qa.qe.qp);
auto zS=[&](int u,int v){ return zq[u][v].qp/qm-zq[u][v].zu*rho; };
for(int at=zC-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qP ? -1e100:0.;
for(int h=0;h<zd.qP;++h)
future=max(future,zS(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-zK*x.qJ*zo;
}
}
int zb=n;
zf qM=Qx;
qc.clear();
bool constrained=false;
for(int at=0;at!=zC-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zS(zb,cell.move[1].u)>value[at][0]+zS(zb,cell.move[0].u);
if(cell.move[k].qJ>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qJ;
zb=x.u;
qc.push_back(zb);
at=x.to;
}
qR(qc);
if(constrained) low=zK;
else if(zK>1) high=zK;
else if(Q+qa.qe.qp==qm)break;
else continue;
zK=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zp,const qF& qd){
int a[3][qy],l[3]={},id[qy],at[qy],need[qy][3]={};
zf sum[3][qy]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zp[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z0=1;
for(int pass=0;pass<9&&qx()<zL*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zL*.65)return false;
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
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zw[u].zD)*zw[u].z0*zo*z0;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qF q(n);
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
double qL[2][qy],QZ=1;
bool pr;
template<class F>void QD(F c,double Qz,int Qw,double zb){
double Q1[2][qy]={};
for(int h=0;h<Qw&&qx()<zb;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qz;
Q1[a][i]+=(v-Q1[a][i])*.76;
}
}
memcpy(qL,Q1,sizeof Q1);
}
void braid(qF zp,const qF& qd,int qA,double z0,double qb,bool rev,double Q4){
int m=zp.size();
if(m<2||m>96||qx()>=qb)return;
int nx[qy],id[qy],Qd[qy],Qp[qy],Qu[qy]={};
qF zh[96];
zE suf[qy];
for(int i=0;i<m;i++){
auto& l=zh[i];
for(int u=zp[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int zb=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=zb;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zE a=zw[u];if(rev)swap(a.z0,a.zD);
suf[u]=suf[zb]+a;Qu[u]=Qu[zb]+1;zb=u;
}
}
static zf D[qy][qy],qJ[qy][qy];
static double link[qy][qy];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zf zg=zj;
for(int i=0;i<m;i++)for(int u:zh[i]){
zg+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].z0;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q7[x])[y]||Qp[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].z0;
};
zf x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zg+=D[zh[i][0]][zh[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qp/qm-e.zu*rho;
}
if(m>=5&&m<=25){
QD([&](int i,int j){
return (rev?q7[j][i]:q7[i][j])||Qp[i]+1>Qd[j]||Qp[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qy][qy],Z[qy][qy],P[qy][qy];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zo*n*z0;};
auto Qz=[&](int p,int q){
if((rev?succs[p]:q7[p])[q]||Qp[p]+1>Qd[q]||Qp[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qz(u,v),Qz(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qS,zb;zf qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QB[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qA*n);
State first{};first.alt=nil;first.top={0,-1,n,zg};
for(int i=0;i<m;i++)first.QB[i]=zh[i][0];
vector<State> qU(1,first),zT;
int size=1;while(size<2*m*qA)size*=2;
vector<int> qz(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qA);
uint64_t QP[qy],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QP[i]=zv;}
double Ze=z0*zo;
double bias[qy];
for(int u=0;u<n;u++)bias[u]=log(Qu[u])*Q4/n;
for(int k=0;k<n;k++){
if(qx()>qb)return;
buf.clear();
for(int s=0;s<int(qU.size());s++){
const auto& p=qU[s];auto a=p.QB;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qg!=-1||Qd[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?z3[u]:pre[u]))if(Qu[a[id[v]]]>=Qu[v]){ok=false;break;}
if(!ok)continue;
zf c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.zb][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.zb][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qS,u,q.qr+c};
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
zT.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zT[j];
t=qU[b.src];t.key=b.key;t.QB[b.i]=nx[t.QB[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->zb});e->qS=hist.size()-1;
}
}
qU.swap(zT);
}
for(auto e:{qU[0].top,qU[0].alt})if(e.val>-1e80){
qF qc;
for(int k=e.qS;k>=0;k=hist[k].qS)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QJ(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qX(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qF qs=cover();
qF qd(n,-1),zp;
for(int u=0;u<n;++u){
if(qs[u]<0) zp.push_back(u);
else qd[qs[u]]=u;
}
if(zp.size()==1)return qa.qi<=qj;
if(zp.size()==3&&weave(zp,qd))return true;
int z4=0;
for(int u=0;u<n;u++)z4+=Hi[u]-Lo[u];
if(zp.size()>=4&&int(zp.size())<=min(96,max(24,n/6))&&z4>60*n){
int m=zp.size();
int qA=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qx()<1.6;z++){
braid(zp,qd,z?qA:qA/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zp.size()==2){
qF zh[2];
for(int s=0;s<2;++s)
for(int u=zp[s];u>=0;u=qd[u]) zh[s].push_back(u);
Qr(zh[0],zh[1],min(zL*.65,qx()+.25),22);
}
if(zn)return false;
qF z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zL*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q4=back?z3[u]:pre[u];
for(int p:q4){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qF qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qX(qc,back,0));
qR(qX(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zP(zw[x],zw[y])>0;});
qR(qX(ql,false,0));
qR(qX(ql,true,0));
return false;
}
bool Qo=false;
qF matching(double qm,double z0,double noise,double qb,const vector<qF>& pieces={}){
const bool q5=!pieces.empty();
int m=q5?int(pieces.size()):n+1;
auto expand=[&](const qF& qd){
qF qc;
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
Link e=zq[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zu-e.qp/qm;
continue;
}
double w=rho*zq[u][v].zu-zq[u][v].qp/qm;
if(u<n&&v<n){
if(q7[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z0*max(0LL,-zP(zw[u],zw[v]))*zo;
}
qr(u,v)=w+noise*zX()/n;
}
vector<int> zW(m,-1),qd(m,-1),qS(m);
vector<double> zk(m),qG(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zt=1e70)->bool{
fill(qG.begin(),qG.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zI=-1;
double QL=0;
while (u!=-1){
double zg=u==QI?0:QL-qr(u,qd[u])+zk[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zg+qr(u,j)-zk[j];
if(!forbidden[u*m+j]&&d<qG[j]){
qG[j]=d;
qS[j]=u;
}
if(v<0||qG[j]<qG[v]||(qG[j]==qG[v]&&zW[j]<0)) v=j;
}
if(v<0||qG[v]>1e60||qG[v]>zt+1e-12)return false;
QL=qG[v];
done[v]=1;
zI=v;
u=zW[v];
}
for(int j=0;j<m;++j) if(done[j]) zk[j]+=qG[j]-QL;
while (zI>=0){
u=qS[zI];
zW[zI]=u;
swap(qd[u],zI);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qb)return{};
if(!augment(row))return{};
}
if(zn&&z0==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q5) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zq[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qy)->void{
if(qx()>=qb||Qy>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q3=log(qm)-1.+Q/qm-sum-z6.qi*zo;
if(Q3<=qa.q0()+1e-12)return;
vector<int> cycle;
bitset<qy> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> QA;
for(int u=i;!Qi[u];u=qd[u]){
Qi.set(u);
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
auto oldNext=qd,oldOwner=zW;
auto oldPotential=zk;
int QO=0;
for(int u:cycle){
if(qx()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zW[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zk[v]+Q3-qa.q0();
if(augment(u,zt)) dfs(dfs,Qy+1);
forbidden[u*m+v]=0;
qd=oldNext;
zW=oldOwner;
zk=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qd[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q5&&leafBound<=qa.q0()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z7(m,-1);
int zl=0;
for(int i=0;i<m;++i) if(z7[i]<0){
for(int j=i;z7[j]<0;j=qd[j]) z7[j]=zl;
++zl;
}
priority_queue<Join> Q5;
auto qB=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qd[u],y=qd[v];
Q5.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qB(u,v);
while (zl>1){
if(qx()>=qb||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z7[u]==z7[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qd[u],qd[v]);
--zl;
for(int i=0;i<m;++i){ qB(u,i);qB(v,i); }
}
return expand(qd);
}
void zN(double qb){
if(n<12)return;
vector<double> z8(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+q6(min(n,120)));
int center=q6(n),pivot=ans[center];
auto zS=[&](int u,int v){return n*(zq[u][v].qp/qm-rho*zq[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=zX();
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
bitset<qy> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QR(1);
for(int i=0;i<n;++i){
if(split[i]) QR.emplace_back();
QR.back().push_back(ans[i]);
}
QR.push_back({n});
qR(matching(qm,0.,0.,min(qb,qx()+.014),QR));
}
}
struct Node{
zf zD,zY;
int begin,end;
};
struct Edge{
int u,to;
zf qJ;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.q0()+1e-11;
}
void zi(vector<Node>& q2,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QN=[&](const qF& zA,zf=INF){
if(qN) qR(qF(zA.rbegin(),zA.rend()));
else qR(zA);
};
int end=q2.size()-1;
q2[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qH=q2[i];
int qR=qH.begin;
for(int j=qH.begin;j<qH.end;++j){
Edge x=qe[j];
if(q2[x.to].zY==INF)continue;
x.qJ+=q2[x.to].zY;
qH.zY=min(qH.zY,x.qJ);
qe[qR++]=x;
}
qH.end=qR;
for(int j=qH.begin;j<qH.end;++j) qe[j].qJ-=qH.zY;
}
if(q2[0].zY>=INF)return;
const zf Qk=qj-zj-q2[0].zY;
qF qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q2[i].begin;
while (qe[e].qJ) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QN(qc,qj-Qk);
if(Qk<0)return;
vector<zf> QH(q2.size(),INF);
QH[0]=0;
int z5=0;
for(int i=0;i<end;++i){
auto& qH=q2[i];
int begin=qH.begin;
qH.begin=z5;
if(QH[i]<=Qk) for(int j=begin;j<qH.end;++j){
Edge x=qe[j];
zf qr=QH[i]+x.qJ;
if(qr>Qk)continue;
QH[x.to]=min(QH[x.to],qr);
qe[z5++]=x;
}
qH.end=z5;
}
qe.resize(z5);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zf lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zH=[&](int u,int v){
if(qN) swap(u,v);
return zq[u][v].qp/qm-rho*zq[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qx()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qx()>=qb)return;
const auto& qH=q2[i];
for(int j=qH.begin;j<qH.end;++j){
Edge& x=qe[j];
const auto& dest=q2[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zH(x.u,qe[p].u));
x.value=qk-lambda*zo*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zf zR=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qH=q2[i];
int Qm=qH.begin;
double qk=-1e80;
for(int p=qH.begin;p<qH.end;++p){
double d=qe[p].value+zH(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zR+=x.qJ;
qp+=zH(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zf left=Qk;
qc.clear();
int zb=n;
for(int i=0;i!=end;){
const Node& qH=q2[i];
int Qm=-1;
double qk=-1e80;
for(int p=qH.begin;p<qH.end;++p){
double d=qe[p].value+zH(zb,qe[p].u);
if(d>qk&&qe[p].qJ<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qc.push_back(x.u);
left-=x.qJ;
zb=x.u;
i=x.to;
}
QN(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zo*(double(Qk)-qj-lambda*zR+(lambda-1)*Qk);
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
if(lambda<=1||qx()>=qb||Qk==0||qm<=1)return;
const double q3=log(qm)-1.+Q/qm-(qj-Qk)*zo;
double zI=qa.q0()-q3;
struct Label{ double zH; zf money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qH,int qS,zf cash,double qC)->void{
if((++calls&2047)==0&&(qx()>=qb||calls>=350000)){
stop=true;
return;
}
if(qH==end){
if(qC>zI+1e-12){
QN(qc);
zI=qa.q0()-q3;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=q2[qH].begin;p<q2[qH].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zH(qS,x.u)+x.value;
if(qC+value+(lambda-1)*cash*zo<=zI+1e-12)continue;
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
zf rest=cash-x.qJ;
double zJ=qC+zH(qS,x.u)-x.qJ*zo;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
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
explore(explore,0,n,Qk,0.);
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
qF qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z5; uint64_t key; };
uint64_t hashes[qy];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qU(1),zT;
vector<Node> q2(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qz(65536,-1);
int zg=0;
for(int k=0;k<n;++k){
qF qM;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QW=q2.size();
for(const auto& p:qU){
if((zg&255)==0&&(qx()>qb||qe.size()>680000||q2.size()>240000))return;
q2[zg].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z5[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z5[u]||(q7[u]&~p.z5).any())continue;
if(++branches>30)return;
Set add=p.z5;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qz[h]==k&&zT[table[h]].z5!=add) h=(h+1)&65535;
if(qz[h]!=k){
if(zT.size()>=25000)return;
qz[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
q2.push_back({q2[zg].zD+zw[u].zD,INF,0,0});
}
qe.push_back({u,QW+table[h],q2[zg].zD*zw[u].z0,0});
}
q2[zg].end=int(qe.size());
++zg;
}
if(zT.empty())return;
qU.swap(zT);
}
if(qx()<qb&&qU.size()==1) zi(q2,qe,qb,false,true);
}
struct zF{
int QT,QQ,QM,end;
};
struct zx{
qF qI;
int zM[qy];
zE q1[qy];
Sol value;
double qw=0;
zf Qk;
explicit zx(qF zA):qI(move(zA)),value(eval(qI)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zM[u]=k;
q1[k+1]=q1[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q8(zF m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z3[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QS=(d-c)-(b-a);
if(QS>0){
for(int k=b;k<c;++k) if(k+QS>Hi[qI[k]])return false;
} else if(QS<0){
for(int k=b;k<c;++k) if(k+QS<Lo[qI[k]])return false;
}
return true;
}
double test(zF m,double qn,Sol& qZ,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qn;
zf zQ=0;
if(!zn){
zE left=q1[b]-q1[a],middle=q1[c]-q1[b],right=q1[d]-q1[c];
zQ=zP(left,middle+right)+zP(middle,right);
}
zf qi=value.qi+zQ;
if(qi>Qk)return qn;
int QB=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zz=zq[QB][u]+zq[y][tail]-zq[QB][x]-zq[v][tail];
if(b==c) zz=zz+zq[v][x]-zq[y][u];
else{
int f=qI[b],l=qI[c-1];
zz=zz+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=zQ*zo+rho*zz.zu;
if(qi>qj||value.qi>qj)
charge+=qw*zo*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zg=Q+value.qe.qp;
double gainChange=0;
if(zz.qp){
if(zg>0&&zg+zz.qp>0){
double r=double(zz.qp)/zg;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zz.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QK&&!Q8(m)))return qn;
qZ={qi,value.qe+zz};
return deltaScore;
}
void apply(zF m,Sol qZ){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qZ;
if(value.beats(qa)||value.qi<z6.qi) qR(qI);
}
void zZ(double qb,int sweeps){
Qk=max(qj,value.qi);
qw=value.qi>qj?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[q6(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qb)return;
double qn=1e-13;
Sol qZ;
zF qk{};
auto consider=[&](zF m){
Sol zJ;
double d=test(m,qn,zJ);
if(d>qn){
qn=d;
qk=m;
qZ=zJ;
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
apply(qk,qZ);
Qk=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qy],inE[qy];
void QU(){
int z4=0;for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
pr=z4>=70*n&&n>50&&qx()<1.14;
if(pr&&!zn&&qj>=z6.qi&&qj-z6.qi<=qj/82)
QZ=clamp(.047*qj/(qj-z6.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zP(zw[i],zw[j])>0;});
int loc[qy];
zE cum[qy];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qy][qy];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zu-zq[i][j].qp/qm;
if(!zn){
zE p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zP(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zf d=zP(zw[s[a]],cum[l]-cum[a+1])+zP(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zP(zw[j],zw[i]);
z+=d*zo*.95*QZ;
}
ql[i][j]=z;
}
if(pr){
QD([&](int i,int j){
return q7[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q7[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qx()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q7[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q7[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zF propose(const zx& qc){
int i=q6(n),j=0;
unsigned kind=q6(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(q6(wanted.size()),q6(wanted.size()));
j=qc.zM[wanted[z8]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=q6(kind>=6?min(33,n):7);
if(q6(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=q6(n);
else{
int qE=min(n,kind<11?13:49);
j=i+q6(2*qE+1)-qE;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z4=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+q6(min(z4/2,8));
int right=q6(2)?left:1+q6(min(z4-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+q6(min(z4-1,12));
int k=q6(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QX(zx& r,double temp){
int i=q6(n);
int len=1;
if(q6(3)) len+=q6(min(n-i,q6(3)?4:14));
int e=i+len;
const qF& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:z3[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zS=[&](int a,int b){
return zq[a][b].qp*slope-zq[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zS(a,x)+zS(y,b)-zS(a,b);
};
zE load=r.q1[e]-r.q1[i];
double zc[qy];
zf spare=r.Qk-r.value.qi;
zc[i]=insert(r.at(i-1),r.at(e));
double qk=zc[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zf qr=zP(r.q1[i]-r.q1[j],load);
zc[j]=qr<=spare?insert(r.at(j-1),u)-qr*zo:-1e80;
qk=max(qk,zc[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zf qr=zP(load,r.q1[j+len]-r.q1[e]);
zc[j]=qr<=spare?insert(u,r.at(j+len))-qr*zo:-1e80;
qk=max(qk,zc[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zc[j]+9*temp>qk) sum+=exp((zc[j]-qk)/temp);
zc[j]=sum;
}
int j=lower_bound(zc+lo,zc+hi+1,zX()*sum)-zc;
if(j==i||j>hi)return;
zF m=j<i?zF{j,i,i,e}:zF{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zG(qF a,qF b,bool qg,double qb){
if(a==b||qx()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qy],ib[qy];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qU(1,{0,0}),qd;
vector<Node> q2;
vector<Edge> qe;
q2.reserve(12*n);
qe.reserve(20*n);
q2.push_back({0,INF,0,0});
int index[qy]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qb)return;
int q3=q2.size();
qd.clear();
for(auto Q7:qU){
int x=Q7.x,y=Q7.y;
q2[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zE qT=zw[u];
if(qg) swap(qT.zD,qT.z0);
if(index[i]<q3){
index[i]=int(q2.size());
q2.push_back({q2[at].zD+qT.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q2[at].zD*qT.z0,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q2[at++].end=int(qe.size());
}
if(qd.empty())return;
qU.swap(qd);
}
zi(q2,qe,qb,qg);
}
void bridge(zx& r,double temp){
int k=q6(n),u=r.qI[k];
bool qg=q6(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(q6(adj.size()),q6(adj.size()))],j=r.zM[v];
if(qg) swap(k,j);
if(j==k+1)return;
zF qk{};
Sol pick;
double zL=temp*log(zX());
auto qB=[&](zF m){
Sol val;
double d=r.test(m,zL,val);
if(d>zL){zL=d;qk=m;pick=val;}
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
qB({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qB({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qB({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qB({j,k+1-h,k+1-h,k+1});
}
}
if(qk.end) r.apply(qk,pick);
}
void Zb(zx& qW,double qb,int qo){
double begin=qx();
if(qb<=begin)return;
bool qY=!zn&&z6.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zn&&qh) heat*=.48;
if(!zn&&qh&&!qo) heat=.094/n;
if(!qY&&!zn&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qW.qI;
qW.Qk=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qx()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zn?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qF qa=ans;
zG(qa,qW.qI,qo&1,min(qb,qx()+.006));
zG(checkpoint,qW.qI,!(qo&1),min(qb,qx()+.006));
checkpoint=qW.qI;
nextJoin+=.16;
}
qW.qw=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zx(ans);
if(t>.83) qW.Qk=qj;
if(!qY&&!zn){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QX(qW,temp*.92);
}
for(int qT=0,zC=qY||zn?1024:448;qT<zC;++qT){
zF move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zt=temp*log(zX());
if(qW.test(move,zt,qZ)>zt) qW.apply(move,qZ);
}
}
}
qF Qq(qF ref,int qE,int qA,bool qN,double z0,
double bias,double qb,bool zV=false){
using zO=uint64_t;
if(qx()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qy],rel[qy],Qd[qy];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qE,qN?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qE,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zq[v][u]:zq[u][v];
return n*(e.qp/qm-rho*e.zu);
};
double row[qy]={},col[qy]={};
for(int qT=0;qT<4&&bias>0;++qT){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qE-1);
int right=a==n?n:min(n,loc[a]+2*qE+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(qT&1)?b:a,v=(qT&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qN?q7[v][u]:q7[u][v]))continue;
double z=worth(u,v)-((qT&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (qT&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q5((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q5[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,ze;};
struct End{double qC;int u,ze;};
struct Group{zO qD;End qk,qu;};
vector<Zf> history;
history.reserve(2*qA*n);
vector<Group> qt,qd;
const End empty{-1e80,n,-1};
qt.push_back({(zO(1)<<qE)-1,{0,n,-1},empty});
int size=1;
while (size<qA*(4*qE+8)) size*=2;
vector<int> Q2(size,-1),qz(size,-1);
vector<zO> keys(size);
qd.reserve(qA*(qE+2));
vector<Node> q2;
vector<Edge> qe;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> qO;
int Qe=0;
if(zV){
q2.reserve(n*qA+1);
q2.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qA*4));
list.reserve(qA*(qE+2));
qO.resize(qA*(qE+2)+1);
}
const double Ze=(qN?-1.:1.)*n*z0*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qb)return{};
int left=k-qE,right=min(n-1,k+qE);
zO need[64]={},zm[64]={},released=0;
zO full=(zO(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zO(1)<<p;
zm[max(0,Qd[u]-k)]|=zO(1)<<p;
for(int a:(qN?z3[u]:pre[u]))
if(loc[a]>=left) need[p]|=zO(1)<<(loc[a]-left);
}
for(int d=1;d<=qE;++d) zm[d]|=zm[d-1];
qd.clear();
list.clear();
for(const Group& g:qt){
zO z2=full&~g.qD;
zO qv=z2&released;
if(!(g.qD&1)) qv&=1;
for(int d=0;d<qE&&qv;++d){
zO Ql=z2&zm[d];
if(__builtin_popcountll(Ql)>=d+1){qv&=Ql;break;}
}
if(!qv)continue;
const double* a=&q5[g.qk.u*(n+1)];
const double* b=&q5[g.qu.u*(n+1)];
zE crossed;
while (qv){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zO bit=zO(1)<<p;
z2^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qD)){
double s=g.qk.qC+a[u],t=g.qu.qC+b[u];
double value=max(s,t)-Ze*zP(crossed,zw[u]);
if(k==n-1) value+=q5[u*(n+1)+n];
End end{value,u,s>=t?g.qk.ze:g.qu.ze};
zO zd=(g.qD|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&qd[Q2[h]].qD!=zd) h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;
keys[h]=zd;
Q2[h]=int(qd.size());
qd.push_back({zd,end,empty});
} else{
auto& e=qd[Q2[h]];
if(end.qC>e.qk.qC){e.qu=e.qk;e.qk=end;}
else if(end.qC>e.qu.qC) e.qu=end;
}
if(zV) list.push_back({Qe+int(&g-qt.data()),u,Q2[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qA){
nth_element(qd.begin(),qd.begin()+qA,qd.end(),
[](const Group& a,const Group& b){return a.qk.qC>b.qk.qC;});
if(zV){
zO Qf=(zO(1)<<qE)-1;
for(int i=qA;i<int(qd.size());++i) if(qd[i].qD==Qf){
swap(qd[i],qd[qA-1]);
break;
}
}
qd.resize(qA);
}
if(zV){
int q3=q2.size();
q2.resize(q3+qd.size(),{0,INF,0,0});
fill(qO.begin(),qO.end(),-1);
for(int i=0;i<int(qd.size());++i){
zO key=qd[i].qD;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qz[h]!=k)return{};
qO[Q2[h]]=q3+i;
}
int it=0;
for(int j=Qe;j<q3;++j){
Node& qH=q2[j];
qH.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=qO[x.zd];
if(to<0)continue;
int u=x.u;
zE qT=zw[u];
if(qN) swap(qT.zD,qT.z0);
q2[to].zD=qH.zD+qT.zD;
qe.push_back({u,to,qH.zD*qT.z0,0});
}
qH.end=qe.size();
}
Qe=q3;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.ze});
e.ze=int(history.size())-1;
};
save(g.qk);
if(g.qu.qC>-1e75) save(g.qu);
}
qt.swap(qd);
}
qF qc;
for(int i=qt[0].qk.ze;i>=0;i=history[i].ze) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qR(qc);
if(zV&&qx()<qb) zi(q2,qe,qb,qN);
return qc;
}
void bandSearch(qF zg,int w,double qb){
if(qx()>=qb||zg.empty())return;
vector<Node> q2;
vector<Edge> qe;
q2.reserve(65536);
qe.reserve(230000);
q2.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qy],qK[qy];
for(int k=0;k<n;++k) where[zg[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qx()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zg[j];
int qD=0;
for(int p:pre[u]) if(where[p]>=left) qD|=1<<(where[p]-left);
qK[j-left]=qD;
}
int nextLayer=q2.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zg[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qD:masks){
int id=startLayer++;
q2[id].begin=qe.size();
zf zD=q2[id].zD;
unsigned q4=(qD&1)?qv&~qD:qv&1;
for(;q4;q4&=q4-1){
int j=__builtin_ctz(q4);
if(qK[j]&~qD)continue;
int u=zg[left+j],zd=(qD|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=q2.size();
q2.push_back({zD+zw[u].zD,INF,0,0});
qd.push_back(zd);
}
qe.push_back({u,lookup[zd],zD*zw[u].z0,0});
}
q2[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zi(q2,qe,qb);
}
void remix(const qF& qc,double qb,int Qw){
qF zh[2];
int run=1+q6(6),QV=0;
for(int u:qc){
if(!q6(run)) QV^=1;
zh[QV].push_back(u);
}
Qr(zh[0],zh[1],qb,Qw);
}
void rescue(double qb){
for(int k=0;k<90&&qx()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q2=back?pre:z3;
for(int u:topo){
auto& qe=q2[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[q6(i+1)]);
}
qF qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qX(qc,back,0));
}
for(int it=0;qa.qi>qj&&qx()<qb;++it){
if(!q9.empty()){
zx work(q9);
work.zZ(min(qb,qx()+.08),12);
if(qa.qi>qj) bandSearch(q9,4,qb);
if(qa.qi>qj&&qx()<qb)
Qq(q9,14+it%3*5,160,it%2,1e11,0.,min(qb,qx()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qx()<qb;++t) remix(q9,qb,0);
}
if(qa.qi<=qj)return;
qF qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q4=back?z3[u]:pre[u];
if(!q4.empty()) qs[u]=q4[q6(q4.size())];
}
qF qc=contract(qs,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qF qZ=qX(qc,dir,0);
qR(qZ);
if(qa.qi<=qj)return;
if(!qZ.empty()&&qx()<qb){
zx repair(qZ);
repair.zZ(min(qb,qx()+.04),8);
}
}
}
}
qF bundles(const qF& Qf,double jitter,bool inverse){
struct Block{
qF qc;
int rel,Qd;
double center;
bitset<qy> in,qS,qd;
};
vector<Block> za(n);
int zW[qy],Qs[qy];
for(int k=0;k<n;++k){
int u=Qf[k];
zW[u]=u;
Qs[u]=k;
auto& b=za[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qS=q7[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zq[u][v].qp/max(1.,Q+88000.*(n-1))-zq[u][v].zu*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qC=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zz=qC-.5*(row+col);
double zK=zz+.27*qC+jitter*(zX()-.5);
zK-=.12*abs(Qs[u]-Qs[v])/n;
if(zK>.034) bids.emplace_back(-zK,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zW[u],b=zW[v];
if(a==b)continue;
auto& x=za[a];auto& y=za[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto z3=(x.qd|y.qd)&~all;
if((pre&z3).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z3.count())});
if(lo>hi)continue;
for(int z:y.qc) zW[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qS=pre;x.qd=z3;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=za[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qF hint;
for(auto [t,a]:sorted){
auto& qc=za[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qX(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qy][qy];
static int qz=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qy]={},in[qy]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qp*denom-z.zu*rho;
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
int Qi[qy]={},Zd=0;
qF qt=ans;
double qS=qa.q0();
static float qr[qy][qy];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qy][qy];
vector<pair<int,int>> touched;
auto zC=[&](const qF& a){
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
int zB=0,q8=6;
zx Qv(ans);
double QC=0;
static int tabu[qy][qy],steps=1;
int volume=3;
uint64_t z9[32]={};int Q0=0;
auto breakout=[&](){
uint64_t key=49;
for(int x:qt)key=key*0x9e3779b97f4a7c15ULL+x+1;
if(find(z9,z9+32,key)!=z9+32)volume=min(14,volume+2);
else if(zX()<.35)volume=max(3,volume-1);
z9[Q0++%32]=key;
zx work(Qv);
bool directed=q6(5)!=0;
qF qO;
double qk=-1.e90;
for(int qT=0;qT<volume+7&&qx()<stop;qT++){
++steps;
double high=-1.e90;Sol Qn;zF pick{};
bool kick=qT<volume;
double noise=(kick?(directed?.018:.087):.002)/n;
for(int s=0;s<(kick?72:150);s++){
int pivot=q6(n+1);
if(q6(3))for(int j=0;j<5;j++){
int t=1+q6(n-1);
if(loss(work.at(t-1),work.at(t))>loss(work.at(pivot-1),work.at(pivot)))pivot=t;
}
int end=-1;
if(pivot&&q6(2)){
const auto& list=outE[work.at(pivot-1)];
if(!list.empty())end=work.zM[list[q6(list.size())]];
}else if(pivot<n){
const auto& list=inE[work.at(pivot)];
if(!list.empty())end=1+work.zM[list[q6(list.size())]];
}
if(end<0||end==pivot||q6(4)==0)end=clamp(pivot-23+q6(47),0,n);
if(end==pivot)continue;
int a=min(pivot,end),b=max(pivot,end);
auto qB=[&](int x,int y,int z){
if(x<0||z>n||x>=y||y>=z)return;
int l=work.at(x-1),p=work.at(x),m=work.at(y-1),q=work.at(y),h=work.at(z-1),t=work.at(z);
bool blocked=tabu[l][q]>=steps||tabu[m][t]>=steps||tabu[h][p]>=steps;
double qC=w(l,q)+w(m,t)+w(h,p)-w(l,p)-w(m,q)-w(h,t);
zf zQ=zn?0:zP(work.q1[y]-work.q1[x],work.q1[z]-work.q1[y]);
qC-=zQ*zo;
if(qC+noise<=high-.003/n||work.value.qi+zQ>qj)return;
zF mv{x,y,y,z};Sol v;
double qp=work.test(mv,-1e30,v);
if(qp<-1e29||(blocked&&!v.beats(qa)))return;
double val=qp+noise*zX();
if(val>high)high=val,pick=mv,Qn=v;
};
for(int j=1;j<=5;j++){qB(a-j,a,b);qB(a,b,b+j);qB(a,a+j,b);qB(a,b-j,b);}
}
if(!pick.end)break;
for(int a:{pick.QT,pick.QQ,pick.end})tabu[work.at(a-1)][work.at(a)]=steps+3+q6(volume+4);
work.apply(pick,Qn);
if(qT+1>=volume&&work.value.q0()>qk)qk=work.value.q0(),qO=work.qI;
}
if(qa.q0()>qk+1.12/n)qO=ans;
if(!qO.empty()){
reset();qt=qO;Qv=zx(qt);QC=0;qS=Qv.value.q0();
}
};
while(qx()<stop){
double rent=0;
if(QZ>1){
qS=Qv.value.q0()-QC;
rent=(QZ-1)*zo*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zx r=Qv;
double z1=QC,Qb=0;
qF branch;
double zU=-1e90;
double zy=qa.q0();
++tries;++qz;
int op=0;
double ticket=zX()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qy=4+q6(q8);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=q6(2);
double zs=qm*(.3+zX())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=q6(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[q6(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qy);
cut=q6(n+1-l);
if(q6(2))cut+=l;
}
for(int z=op==1?2+q6(14):0;z>0;--z){
int k=1+q6(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qj+qj/800;
r.qw=3;
if(QZ>1||(!narrow&&q6(8))){
struct Za{
zx r;
int Ql;
double qw;
};
struct Pick{
zF m;Sol v;
int qd,who,u,vv;
double qC,tax;
};
vector<Za> qU,QF;
qU.reserve(10);QF.reserve(10);
qU.push_back({Qv,cut,QC});
double QY=.81+.14*zX();
int Qj=4+q6(4);
static int Qc[qy][qy];
for(int z=0;z<min(Qy,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qn=qS-.24/n;
for(int j=0;j<int(qU.size());j++){
auto& qH=qU[j];auto& p=qH.r;
int k=qH.Ql;
Qc[p.at(k-1)][p.at(k)]=qz;
double zg=p.value.q0()-qH.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qz)return;
zf zQ=mode==0?0:zP(p.q1[b]-p.q1[a],p.q1[d]-p.q1[b]);
if(mode&&p.value.qi+zQ>qj)return;
double q=zg+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-zQ*zo;
double val=q+QY*loss(u,v)-rent*(p.value.qi+zQ-Qv.value.qi);
if(val+.3*zs<=qn)return;
val+=.3*zs*zX();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qC)return;
zF mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qi+zQ,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qH.qw+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zM==num)num=min(num+1,Qj);
while(zM&&top[zM-1].qC<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qC;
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
add(p.zM[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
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
for(int u:outE[p.qI[k-1]]){
int i=p.zM[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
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
if(zn)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QF.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QF.push_back({qU[p.who].r,p.qd,p.tax});
auto& row=QF.back().r;
row.apply(p.m,p.v);
double qC=p.v.q0()-p.tax-rent*(p.v.qi-Qv.value.qi);
if(qC>max(zU,qS-.16/n)){zU=qC;branch=row.qI;Qb=p.tax;}
}
if(qa.q0()>zy+1e-12)break;
qU.swap(QF);
}
}else
for(int t=0;t<Qy&&qx()<stop;t++){
zF qk{};
Sol qZ;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double ze=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zF Qn{};
double bias=.019/n;
auto qB=[&](zF m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qz||ban[y][q]==qz)return;
double zz=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zz+=qr[z][x]-qr[y][u];
else zz+=qr[z][r.qI[b]]+qr[r.qI[c-1]][x]-qr[y][r.qI[b]]-qr[r.qI[c-1]][u];
zE X=r.q1[b]-r.q1[a],Y=r.q1[c]-r.q1[b],Z=r.q1[d]-r.q1[c];
zf dc=zP(X,Y+Z)+zP(Y,Z);
zf qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qp=zz-zo*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zt)return;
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
double ql=qp+min(floorGap,weak)*credit+zs*zX();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>ze){
third=qu;qu=ze;ze=ql;Qn=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:q6(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zd)return;
Qi[i]=Zd;ze=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QB=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qB({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QB]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qB({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qB({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
qB({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qB({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qB({a,a+2,b,b+2});
if(!close){qB({a,a+1,b,b+2});qB({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qB({a,a+1,b,b+i});
qB({a,a+2,b,b+i});
if(b-a>i){qB({a,a+i,b,b+1});qB({a,a+i,b,b+i});}
}
}
}
}
if(ze>-1e8){
double merit=ze+min(bias,.23*(ze-qu+(close?0:ze-third)));
if(merit>high){
high=merit;qk=Qn;qZ=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Zd;
int rad=narrow?17:close?7:q6(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.QT,qk.QQ,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qz;
auto [a,b,c,d]=qk;
auto qw=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z1-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qk,qZ);
z1+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.q0()>zy+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.q0()-z1>zU&&r.value.q0()-z1>qS-.175/n){
zU=r.value.q0()-z1;Qb=z1;branch=r.qI;
}
if(r.value.q0()<zy-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zG(ans,r.qI,q6(2),stop);
bool win=qa.q0()>zy+1e-12;
if(win){zB=0;q8=max(6,q8-2);}
else if(++zB%84==0)q8=min(19,q8+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zU>qS?2:.28);
if(win||zB>=340){
if(zB>=340||touched.size()>30)reset();
zB=0;qt=ans;Qv=zx(ans);QC=zC(ans);qS=qa.q0()-QC;
}else if(zU+Qb>zy-.86/n&&zU>qS+drift*log(zX())){
qt=move(branch);qS=zU;QC=Qb;Qv=zx(qt);
}
if(zB&&zB%73==0&&qx()+.012<stop)breakout();
if(zB&&zB%21==0){
for(int z=0;z<1+q8/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+q6(n-1),u=qt[j-1],v=qt[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zC(qt);qS=Qv.value.q0()-QC;
}
}
reset();
}
void search(){
if(QJ()){Qo=true;return;}
const double hard=zL-.015;
double qf=min(hard,max(qx()+.75,zL*.35));
if(!qh) QE(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zn))qf=min(qf,qx()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qx()>=qf)return;
QU();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qo&&qx()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qf*.30,qx()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qo)return;
zx Zc(ans);
Zc.zZ(min(qf,qx()+.14),16);
if(zn&&qh) zN(min(qf,qx()+.65));
int z4=0;
for(int u=0;u<n;++u) z4+=Hi[u]-Lo[u];
bool zU=!qh&&z4<75*n;
qF Qh=q9;
if(!qh&&z6.qi<qj-qj/200){
for(int qT=0;qT<4&&qx()<qf*.13;++qT){
qF qc=bundles(qT<2?q9:ans,.02+qT*.019,qT%2);
if(eval(qc).qi>qj)continue;
zx zv(qc);
qR(qc);
zv.zZ(min(qf,qx()+.023),5);
zG(ans,zv.qI,qT%2,min(qf,qx()+.012));
}
}
double z9=qa.q0();
int zB=0;
for(int qo=0;qx()<qf;++qo){
if(qa.q0()>z9+1e-8){z9=qa.q0();zB=0;}
else ++zB;
if(zB>=5&&qx()>.94&&(n<=68||z4<=9*n))break;
bool qY=!zn&&z6.qi>=qj-qj/200;
if(zU&&!qY&&qx()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qF zv=Qq(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qx()+.50),true);
if(eval(zv).qi<=qj){
zx tune(zv);
tune.zZ(min(qf,qx()+.03),5);
}
}
if(!qh&&qx()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qx()+(qY?.25:.12)));
}
if(qY&&!qh&&qx()<qf){
int qE=qo%3==0?14:qo%3==1?21:10;
int qA=min(520,106000/n);
Qq(qo%3==0?q9:ans,qE,qA,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qx()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qx()+.035);
for(int k=0;k<3&&qx()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zn&&qh&&qo) zN(min(qf,qx()+.15));
qF old=ans;
qF qc=ans;
if(qo%4==2&&(qY||qh||qo>4)){
qF qu=(!qY&&!qh)?
bundles(q9,.1,q6(2)):qX(q9,q6(2),.6+zX()*2.);
Sol v=eval(qu);
if(v.qi<=qj){
qR(qu);
qc=move(qu);
} else if(qY) qc=q9;
}
if(qo&&qh&&qo%3==1){
qF qu=matching(max(1,Q+qa.qe.qp),zn?0.:5.,.02*zX(),min(qf,qx()+.12));
if(eval(qu).qi<=qj){
qR(qu);
qc=move(qu);
}
}
zx work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zU&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Zb(work,min(qf-reserve,qx()+slice),qo);
if(!qh&&qx()<qf){
double qb=min(qf,qx()+.050);
zG(ans,work.qI,qo&1,qb);
zG(ans,Qh,!(qo&1),qb);
zG(ans,old,qo&1,qb);
Qh=work.qI;
}
if(qx()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zx polish(ans);
polish.zZ(min(qf,qx()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qi<=qj)Zg(zL-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
