#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qv = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q2 = Clock::now();
double zK = 4.30;
double qx(){ return chrono::duration<double>(Clock::now()-Q2).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zn(int count){ return (uint64_t(rng())*count)>>32; }
double zW(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q2=0,size=0;
int qe(){
if(q2==size){
size=fread(buffer,1,sizeof buffer,stdin);
q2=0;
if(!size)return -1;
}
return buffer[q2++];
}
zh qU(bool QP=false){
int c=qe();
while (c>=0&&c<=' ') c=qe();
zh value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qe();
}
if(!QP)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qe(); c>='0'&&c<='9'; c=qe(),place/=10)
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
struct zD{
zh zC=0,z0=0;
zD operator+(zD b) const{ return{zC+b.zC,z0+b.z0}; }
zD operator-(zD b) const{ return{zC-b.zC,z0-b.z0}; }
};
zh zR(zD a,zD b){ return b.zC*a.z0-a.zC*b.z0; }
int n,Q,Lo[qv],Hi[qv];
zh qj,zi;
double zp;
zD zw[qv];
Link zq[qv][qv];
qC pre[qv],z3[qv],topo;
bitset<qv> q0[qv],succs[qv];
bool qh=true,zo=true;
struct Sol{
zh qi=INF;
Link qd;
double za() const{
return log(max(1e-100,double(Q+qd.qp))) - qi*zp - qd.zu*rho;
}
bool beats(const Sol& qw) const{
if(qi==INF)return false;
if(qi>qj||qw.qi>qj)return qi<qw.qi;
return za()>qw.za()+1e-13;
}
};
Sol qa,z6;
qC ans,q6;
bool readProblem(){
n=zr.qU();
if(n<1||n>=qv)return false;
zh Q6=zr.qU();
qj=zr.qU();
zp=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qU(true);
zw[i]={zr.qU(),zr.qU()};
zi+=Q6*zw[i].z0+zr.qU()*zw[i].zC;
if(zR(zw[i],zw[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qp=zr.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zu=zr.qU(true);
int m=zr.qU();
qh=(m==0);
while (m--){
int u=zr.qU()-1,v=zr.qU()-1;
z3[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qU()-1;
Hi[u]=zr.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q0[u].count()));
for(int v:z3[u]){
q0[v]|=q0[u];
q0[v].set(u);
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
Sol eval(const qC& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
zh context=0;
bitset<qv> Qk;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qk[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qk[v])return{};
Qk.set(u);
value.qi+=context*zw[u].z0;
context+=zw[u].zC;
value.qd=value.qd+zq[q8][u];
q8=u;
}
return value;
}
void qR(const qC& qc){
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
vector<int> qJ(n),qy(n),q1(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qy[i]|=1<<u;
}
for(int qD=1;qD<=all;++qD)
q1[qD]=q1[qD&(qD-1)]+zw[__builtin_ctz(qD)].zC;
tail[all]=0;
for(int qD=all-1;qD>=0;--qD){
for(int s=qy[__builtin_popcount(qD)]&~qD;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qD))
tail[qD]=min(tail[qD],tail[qD|(1<<u)]+q1[qD]*zw[u].z0);
}
}
qC zz;
int qD=0;
for(int k=0;k<n;++k){
for(int s=qy[k]&~qD;s;s&=s-1){
int u=__builtin_ctz(s),qe=qD|(1<<u);
if(!(qJ[u]&~qD)&&tail[qD]==tail[qe]+q1[qD]*zw[u].z0){
zz.push_back(u);
qD=qe;
break;
}
}
}
qR(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z5,Sol cur,int qT)->void{
if((++calls&4095)==0&&qx()>zK*.55) done=false;
if(!done)return;
if(z5==all){
if(cur.beats(qa)) qR(zz);
return;
}
for(int s=qy[zz.size()]&~z5;s;s&=s-1){
int u=__builtin_ctz(s),qe=z5|(1<<u);
zh qi=cur.qi+q1[z5]*zw[u].z0;
if(qJ[u]&~z5||qi+tail[qe]>qj)continue;
zz.push_back(u);
visit(visit,qe,{qi,cur.qd+zq[qT][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qC qW(const qC& hint,bool qg,double focus){
vector<int> Qd(n),rel(n),QG(n),qP(n),z9(n);
for(int k=0;k<n;++k){
int u=hint[k];
z9[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qd[u]=qg?n-1-Lo[u]:Hi[u];
++QG[Qd[u]];
qP[u]=(qg?z3[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QG[i];
QG[i]=i+1-zA;
}
qC result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qd[u]>bound)continue;
Link zQ=qg?zq[u][q8]:zq[q8][u];
double bid=-double(z9[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qp/qm-rho*zQ.zu)+.04*zW());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z3[pick])) --qP[v];
for(int j=i+1;j<Qd[pick];++j) --QG[j];
result.push_back(pick);
q8=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qC cover(bool qg=false){
qC qt(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qg?pre[u]:z3[u])) if(Qc[v]!=qA){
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
qC contract(qC qt,bool qg,bool& unique){
vector<zD> size(zw,zw+n);
vector<qC> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qC qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zh zy=u<0?0:zR(size[u],size[v]);
if(u<0||(qg?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qV:q7[qt[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qg) reverse(qV.begin(),qV.end());
return qV;
}
void zF(const qC& a,const qC& b,double zl,int Qv){
if(a.empty()||b.empty()||qx()>=zl)return;
const qC* ze[2]={&a,&b};
int QU[qv],where[qv],qJ[qv]={};
int count[2]={int(a.size()),int(b.size())};
zh zC[2][qv]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QU[u]=s;
where[u]=j;
zC[s][j+1]=zC[s][j]+zw[u].zC;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QU[u]!=QU[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zh qI; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zA);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zB=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*ze[s])[index],to=at+(s?1:stride);
if(zB<Lo[u]||zB>Hi[u]||qJ[u]>zB-index||grid[to].low==INF)continue;
zh qr=zw[u].z0*(zC[0][i]+zC[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qw=qj-zi-grid[0].low;
qC qc;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qw<0)return;
vector<array<double,2>> value(zA);
double zJ=1,low=1,high=0;
for(int it=0;it<Qv&&qx()<zl;++it){
double qm=max(1,Q+qa.qd.qp);
auto zQ=[&](int u,int v){ return zq[u][v].qp/qm-zq[u][v].zu*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qP ? -1e100:0.;
for(int h=0;h<zb.qP;++h)
future=max(future,zQ(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qI*zp;
}
}
int q8=n;
zh qM=Qw;
qc.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zQ(q8,cell.move[1].u)>value[at][0]+zQ(q8,cell.move[0].u);
if(cell.move[k].qI>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qI;
q8=x.u;
qc.push_back(q8);
at=x.to;
}
qR(qc);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qd.qp==qm)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zm,const qC& qe){
int a[3][qv],l[3]={},id[qv],at[qv],need[qv][3]={};
zh sum[3][qv]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zm[j];u>=0;u=qe[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zC;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z0=1;
for(int pass=0;pass<9&&qx()<zK*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zK*.65)return false;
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
double d=(!k?0:p[j])+e.qp/qm-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zw[u].zC)*zw[u].z0*zp*z0;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qC q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qR(q);
if(r.qi>qj){z0*=10;continue;}
if(z0>1)return false;
if(qm==Q+r.qd.qp)return true;
qm=max(1,Q+r.qd.qp);
}
return false;
}
double qK[2][qv],QM=1;
bool pr;
template<class F>void QB(F c,double Qy,int Qv,double q8){
double Q0[2][qv]={};
for(int h=0;h<Qv&&qx()<q8;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qk[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q0[1-a][j];
if(q<=qk[9])continue;
int k=9;
while(k&&q>qk[k-1])qk[k]=qk[k-1],k--;
qk[k]=q;
}
double v=qk[9];
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qy;
Q0[a][i]+=(v-Q0[a][i])*.76;
}
}
memcpy(qK,Q0,sizeof Q0);
}
void braid(qC zm,const qC& qe,int qB,double z0,double qb,bool rev,double Q4){
int m=zm.size();
if(m<2||m>96||qx()>=qb)return;
int nx[qv],id[qv],Qd[qv],Qq[qv],Qu[qv]={};
qC ze[96];
zD suf[qv];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zm[i];u>=0;u=qe[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qq[u]=rev?n-1-Hi[u]:Lo[u];
zD a=zw[u];if(rev)swap(a.z0,a.zC);
suf[u]=suf[q8]+a;Qu[u]=Qu[q8]+1;q8=u;
}
}
static zh D[qv][qv],qI[qv][qv];
static double link[qv][qv];
double qm=max(1,Q+max(qa.qd.qp,60000*(n-1)));
zh zd=zi;
for(int i=0;i<m;i++)for(int u:ze[i]){
zd+=(suf[u].zC-suf[nx[u]].zC)*suf[nx[u]].z0;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q0[x])[y]||Qq[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zC-suf[nx[x]].zC)*suf[y].z0;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zd+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qp/qm-e.zu*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q0[j][i]:q0[i][j])||Qq[i]+1>Qd[j]||Qq[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qv][qv],Z[qv][qv],P[qv][qv];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zp*n*z0;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q0[p])[q]||Qq[p]+1>Qd[q]||Qq[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,q8;zh qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qB*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.QA[i]=ze[i][0];
vector<State> qS(1,first),zS;
int size=1;while(size<2*m*qB)size*=2;
vector<int> qA(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qB);
uint64_t QQ[qv],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QQ[i]=zv;}
double Zf=z0*zp;
double bias[qv];
for(int u=0;u<n;u++)bias[u]=log(Qu[u])*Q4/n;
for(int k=0;k<n;k++){
if(qx()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.QA;
int Qi=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qi!=-1||Qd[a[i]]<k){Qi=-2;break;}
Qi=i;
}
if(Qi==-2)continue;
for(int i=Qi<0?0:Qi;i<(Qi<0?m:Qi+1);i++){
int u=a[i];if(u==n||Qq[u]>k)continue;
bool ok=true;
for(int v:(rev?z3[u]:pre[u]))if(Qu[a[id[v]]]>=Qu[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zf+bias[u]-hold,q.qT,u,q.qr+c};
uint64_t key=p.key^QQ[u];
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
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qS[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->q8});e->qT=hist.size()-1;
}
}
qS.swap(zS);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qC qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QJ(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qW(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qC qt=cover();
qC qe(n,-1),zm;
for(int u=0;u<n;++u){
if(qt[u]<0) zm.push_back(u);
else qe[qt[u]]=u;
}
if(zm.size()==1)return qa.qi<=qj;
if(zm.size()==3&&weave(zm,qe))return true;
int z4=0;
for(int u=0;u<n;u++)z4+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z4>60*n){
int m=zm.size();
int qB=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qx()<1.6;z++){
braid(zm,qe,z?qB:qB/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qC ze[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qe[u]) ze[s].push_back(u);
zF(ze[0],ze[1],min(zK*.65,qx()+.25),22);
}
if(zo)return false;
qC z9(n);
for(int k=0;k<n;++k) z9[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zK*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z3[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z9[p]<z9[old]:z9[p]>z9[old])) old=p;
}
}
bool unique=false;
qC qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z9[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qW(qc,back,0));
qR(qW(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zR(zw[x],zw[y])>0;});
qR(qW(ql,false,0));
qR(qW(ql,true,0));
return false;
}
bool Qp=false;
qC matching(double qm,double z0,double noise,double qb,const vector<qC>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qC& qe){
qC qc;
qc.reserve(n);
for(int u=qe[m-1];u!=m-1;u=qe[u]){
if(!q4) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q4){
Link e=zq[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zu-e.qp/qm;
continue;
}
double w=rho*zq[u][v].zu-zq[u][v].qp/qm;
if(u<n&&v<n){
if(q0[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z0*max(0LL,-zR(zw[u],zw[v]))*zp;
}
qr(u,v)=w+noise*zW()/n;
}
vector<int> zV(m,-1),qe(m,-1),qT(m);
vector<double> zj(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zt=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zH=-1;
double QL=0;
while (u!=-1){
double zd=u==QI?0:QL-qr(u,qe[u])+zj[qe[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qT[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zV[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zt+1e-12)return false;
QL=qF[v];
done[v]=1;
zH=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qF[j]-QL;
while (zH>=0){
u=qT[zH];
zV[zH]=u;
swap(qe[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qb)return{};
if(!augment(row))return{};
}
if(zo&&z0==0&&noise==0&&qm==Q+qa.qd.qp){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zq[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qx)->void{
if(qx()>=qb||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qe[i]);
double Q3=log(qm)-1.+Q/qm-sum-z6.qi*zp;
if(Q3<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qv> Qk;
for(int i=0;i<m;++i) if(!Qk[i]){
int size=0;
vector<int> Qz;
for(int u=i;!Qk[u];u=qe[u]){
Qk.set(u);
++size;
if(!locked[qe[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qR(expand(qe));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qe,oldOwner=zV;
auto oldPotential=zj;
int QP=0;
for(int u:cycle){
if(qx()>=qb||explored>40000){complete=false;break;}
int v=qe[u];
qe[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zj[v]+Q3-qa.za();
if(augment(u,zt)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qe=oldNext;
zV=oldOwner;
zj=oldPotential;
locked[v]=1;
++QP;
}
for(int k=0;k<QP;++k) locked[qe[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q4&&leafBound<=qa.za()+1e-11)
Qp=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z7(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(z7[i]<0){
for(int j=i;z7[j]<0;j=qe[j]) z7[j]=zk;
++zk;
}
priority_queue<Join> Q5;
auto qO=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qe[u],y=qe[v];
Q5.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qx()>=qb||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z7[u]==z7[v]||qe[u]!=x||qe[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qe[u],qe[v]);
--zk;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qe);
}
void zL(double qb){
if(n<12)return;
vector<double> z9(n);
qC cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qb;++iter){
double qm=max(1,Q+qa.qd.qp);
int size=min(n-1,25+zn(min(n,120)));
int center=zn(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zq[u][v].qp/qm-rho*zq[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=zW();
switch (iter%4){
case 0: z+=3.*zQ(u,v);break;
case 1: z-=2.*max({zQ(u,pivot),zQ(pivot,u),zQ(v,pivot),zQ(pivot,v)});break;
case 2: z+=zQ(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z9[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z9[a]<z9[b];});
bitset<qv> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qC> QR(1);
for(int i=0;i<n;++i){
if(split[i]) QR.emplace_back();
QR.back().push_back(ans[i]);
}
QR.push_back({n});
qR(matching(qm,0.,0.,min(qb,qx()+.014),QR));
}
}
struct Node{
zh zC,zY;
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
return qa.qi<=qj&&upperLog<=qa.za()+1e-11;
}
void zg(vector<Node>& qZ,vector<Edge>& qd,double qb,bool qN=false,bool full=false){
auto QO=[&](const qC& zz,zh=INF){
if(qN) qR(qC(zz.rbegin(),zz.rend()));
else qR(zz);
};
int end=qZ.size()-1;
qZ[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qG=qZ[i];
int qR=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qd[j];
if(qZ[x.to].zY==INF)continue;
x.qI+=qZ[x.to].zY;
qG.zY=min(qG.zY,x.qI);
qd[qR++]=x;
}
qG.end=qR;
for(int j=qG.begin;j<qG.end;++j) qd[j].qI-=qG.zY;
}
if(qZ[0].zY>=INF)return;
const zh Qm=qj-zi-qZ[0].zY;
qC qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qd[e].qI) ++e;
qc.push_back(qd[e].u);
i=qd[e].to;
}
QO(qc,qj-Qm);
if(Qm<0)return;
vector<zh> QH(qZ.size(),INF);
QH[0]=0;
int z5=0;
for(int i=0;i<end;++i){
auto& qG=qZ[i];
int begin=qG.begin;
qG.begin=z5;
if(QH[i]<=Qm) for(int j=begin;j<qG.end;++j){
Edge x=qd[j];
zh qr=QH[i]+x.qI;
if(qr>Qm)continue;
QH[x.to]=min(QH[x.to],qr);
qd[z5++]=x;
}
qG.end=z5;
}
qd.resize(z5);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qd.qp);
auto zG=[&](int u,int v){
if(qN) swap(u,v);
return zq[u][v].qp/qm-rho*zq[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qx()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qx()>=qb)return;
const auto& qG=qZ[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qd[j];
const auto& dest=qZ[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qd[p].value+zG(x.u,qd[p].u));
x.value=qk-lambda*zp*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zP=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qG=qZ[i];
int Qo=qG.begin;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qd[p].value+zG(prevJob,qd[p].u);
if(d>qk){qk=d;Qo=p;}
}
const auto& x=qd[Qo];
zP+=x.qI;
qp+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Qm;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qG=qZ[i];
int Qo=-1;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qd[p].value+zG(q8,qd[p].u);
if(d>qk&&qd[p].qI<=left){
qk=d;
Qo=p;
}
}
auto& x=qd[Qo];
qc.push_back(x.u);
left-=x.qI;
q8=x.u;
i=x.to;
}
QO(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zp*(double(Qm)-qj-lambda*zP+(lambda-1)*Qm);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Qm&&(lambda==1||zP==Qm) &&
qm!=max(1,Q+qa.qd.qp)&&pass<4){
qm=max(1,Q+qa.qd.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Qm){
lo=lambda; lowGain=qp; lowCost=zP;
} else{
hi=lambda; highGain=qp; highCost=zP;
if(lambda==1||zP==Qm)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qx()>=qb||Qm==0||qm<=1)return;
const double q2=log(qm)-1.+Q/qm-(qj-Qm)*zp;
double zH=qa.za()-q2;
struct Label{ double zG; zh money; int qe; };
vector<int> first(qd.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qT,zh cash,double qL)->void{
if((++calls&2047)==0&&(qx()>=qb||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qL>zH+1e-12){
QO(qc);
zH=qa.za()-q2;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=qZ[qG].begin;p<qZ[qG].end;++p){
const Edge& x=qd[p];
if(x.qI>cash)continue;
double value=zG(qT,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zp<=zH+1e-12)continue;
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
const Edge& x=qd[p];
zh rest=cash-x.qI;
double zI=qL+zG(qT,x.u)-x.qI*zp;
bool dominated=false;
int *link=&first[p],Qk=0;
while (*link>=0&&Qk++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zG>=zI){dominated=true;break;}
if(z.money<=rest&&z.zG<=zI) *link=z.qe;
else link=&z.qe;
}
if(dominated)continue;
labels.push_back({zI,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zI);
qc.pop_back();
}
};
explore(explore,0,n,Qm,0.);
}
void QC(double qb){
using Set=bitset<qv>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qB=0;
for(int u=0;u<n;++u) qB+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qB);
}
if(peak>32&&n>20){
qC qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z5; uint64_t key; };
uint64_t hashes[qv];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qS(1),zS;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qd;
vector<int> table(65536,-1),qA(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qC qM;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QV=qZ.size();
for(const auto& p:qS){
if((zd&255)==0&&(qx()>qb||qd.size()>680000||qZ.size()>240000))return;
qZ[zd].begin=int(qd.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z5[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z5[u]||(q0[u]&~p.z5).any())continue;
if(++branches>30)return;
Set add=p.z5;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&zS[table[h]].z5!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zS.size()>=25000)return;
qA[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
qZ.push_back({qZ[zd].zC+zw[u].zC,INF,0,0});
}
qd.push_back({u,QV+table[h],qZ[zd].zC*zw[u].z0,0});
}
qZ[zd].end=int(qd.size());
++zd;
}
if(zS.empty())return;
qS.swap(zS);
}
if(qx()<qb&&qS.size()==1) zg(qZ,qd,qb,false,true);
}
struct zO{
int Q2,Q7,QN,end;
};
struct zN{
qC qH;
int zB[qv];
zD zf[qv];
Sol value;
double qz=0;
zh Qm;
explicit zN(qC zz):qH(move(zz)),value(eval(qH)),Qm(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zB[u]=k;
zf[k+1]=zf[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q9(zO m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z3[u]) if(zB[v]>=b&&zB[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zB[v]>=b&&zB[v]<c)return false;
}
int QS=(d-c)-(b-a);
if(QS>0){
for(int k=b;k<c;++k) if(k+QS>Hi[qH[k]])return false;
} else if(QS<0){
for(int k=b;k<c;++k) if(k+QS<Lo[qH[k]])return false;
}
return true;
}
double test(zO m,double qn,Sol& qY,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zh Qh=0;
if(!zo){
zD left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qh=zR(left,middle+right)+zR(middle,right);
}
zh qi=value.qi+Qh;
if(qi>Qm)return qn;
int QA=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zy=zq[QA][u]+zq[y][tail]-zq[QA][x]-zq[v][tail];
if(b==c) zy=zy+zq[v][x]-zq[y][u];
else{
int f=qH[b],l=qH[c-1];
zy=zy+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qh*zp+rho*zy.zu;
if(qi>qj||value.qi>qj)
charge+=qz*zp*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zd=Q+value.qd.qp;
double gainChange=0;
if(zy.qp){
if(zd>0&&zd+zy.qp>0){
double r=double(zy.qp)/zd;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zy.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QK&&!Q9(m)))return qn;
qY={qi,value.qd+zy};
return deltaScore;
}
void apply(zO m,Sol qY){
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
if(value.beats(qa)||value.qi<z6.qi) qR(qH);
}
void zZ(double qb,int sweeps){
Qm=max(qj,value.qi);
qz=value.qi>qj?1e9:0;
qC anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zn(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qb)return;
double qn=1e-13;
Sol qY;
zO qk{};
auto consider=[&](zO m){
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
Qm=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qv],inE[qv];
void QT(){
int z4=0;for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
pr=z4>=70*n&&n>50&&qx()<1.14;
if(pr&&!zo&&qj>=z6.qi&&qj-z6.qi<=qj/82)
QM=clamp(.047*qj/(qj-z6.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qd.qp));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zR(zw[i],zw[j])>0;});
int loc[qv];
zD cum[qv];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qv][qv];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zu-zq[i][j].qp/qm;
if(!zo){
zD p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zR(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zR(zw[s[a]],cum[l]-cum[a+1])+zR(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zR(zw[j],zw[i]);
z+=d*zp*.95*QM;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q0[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q0[j]).any()?0.:-double(ql[i][j]);},zo?.34:.64,15,qx()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q0[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q0[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zO propose(const zN& qc){
int i=zn(n),j=0;
unsigned kind=zn(16);
if(kind<8){
int u=qc.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z9=min(zn(wanted.size()),zn(wanted.size()));
j=qc.zB[wanted[z9]];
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
int qE=min(n,kind<11?13:49);
j=i+zn(2*qE+1)-qE;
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
void QX(zN& r,double temp){
int i=zn(n);
int len=1;
if(zn(3)) len+=zn(min(n-i,zn(3)?4:14));
int e=i+len;
const qC& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zB[p]<i) lo=max(lo,r.zB[p]+1);
for(int s:z3[u]) if(r.zB[s]>=e) hi=min(hi,r.zB[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qd.qp);
auto zQ=[&](int a,int b){
return zq[a][b].qp*slope-zq[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zD load=r.zf[e]-r.zf[i];
double q9[qv];
zh spare=r.Qm-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qr=zR(r.zf[i]-r.zf[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zp:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qr=zR(load,r.zf[j+len]-r.zf[e]);
q9[j]=qr<=spare?insert(u,r.at(j+len))-qr*zp:-1e80;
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
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zE(qC a,qC b,bool qg,double qb){
if(a==b||qx()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qv],ib[qv];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qe;
vector<Node> qZ;
vector<Edge> qd;
qZ.reserve(12*n);
qd.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qv]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qb)return;
int q2=qZ.size();
qe.clear();
for(auto Q8:qS){
int x=Q8.x,y=Q8.y;
qZ[at].begin=int(qd.size());
auto extend=[&](int u){
int zB=qg?n-1-k:k;
if(zB<Lo[u]||zB>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zD q5=zw[u];
if(qg) swap(q5.zC,q5.z0);
if(index[i]<q2){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zC+q5.zC,INF,0,0});
qe.push_back({i,j});
}
qd.push_back({u,index[i],qZ[at].zC*q5.z0,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qd.size());
}
if(qe.empty())return;
qS.swap(qe);
}
zg(qZ,qd,qb,qg);
}
void bridge(zN& r,double temp){
int k=zn(n),u=r.qH[k];
bool qg=zn(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zn(adj.size()),zn(adj.size()))],j=r.zB[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO qk{};
Sol pick;
double zK=temp*log(zW());
auto qO=[&](zO m){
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
void Zc(zN& qV,double qb,int qo){
double begin=qx();
if(qb<=begin)return;
bool qX=!zo&&z6.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zo&&qh) heat*=.48;
if(!zo&&qh&&!qo) heat=.094/n;
if(!qX&&!zo&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qV.qH;
qV.Qm=qX&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qx()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zo?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qX){
qC qa=ans;
zE(qa,qV.qH,qo&1,min(qb,qx()+.006));
zE(checkpoint,qV.qH,!(qo&1),min(qb,qx()+.006));
checkpoint=qV.qH;
nextJoin+=.16;
}
qV.qz=5+200*t*t*t;
if(t>.83&&qV.value.qi>qj) qV=zN(ans);
if(t>.83) qV.Qm=qj;
if(!qX&&!zo){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QX(qV,temp*.92);
}
for(int q5=0,zA=qX||zo?1024:448;q5<zA;++q5){
zO move=propose(qV);
if(!move.end)continue;
Sol qY;
double zt=temp*log(zW());
if(qV.test(move,zt,qY)>zt) qV.apply(move,qY);
}
}
}
qC Qr(qC ref,int qE,int qB,bool qN,double z0,
double bias,double qb,bool zU=false){
using zM=uint64_t;
if(qx()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qv],rel[qv],Qd[qv];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qE,qN?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qE,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qd.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zq[v][u]:zq[u][v];
return n*(e.qp/qm-rho*e.zu);
};
double row[qv]={},col[qv]={};
for(int q5=0;q5<4&&bias>0;++q5){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qE-1);
int right=a==n?n:min(n,loc[a]+2*qE+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q5&1)?b:a,v=(q5&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qN?q0[v][u]:q0[u][v]))continue;
double z=worth(u,v)-((q5&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q5&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zg{int u,zc;};
struct End{double qL;int u,zc;};
struct Group{zM qD;End qk,qw;};
vector<Zg> history;
history.reserve(2*qB*n);
vector<Group> qq,qe;
const End empty{-1e80,n,-1};
qq.push_back({(zM(1)<<qE)-1,{0,n,-1},empty});
int size=1;
while (size<qB*(4*qE+8)) size*=2;
vector<int> Q1(size,-1),qA(size,-1);
vector<zM> keys(size);
qe.reserve(qB*(qE+2));
vector<Node> qZ;
vector<Edge> qd;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> qu;
int Qe=0;
if(zU){
qZ.reserve(n*qB+1);
qZ.push_back({0,INF,0,0});
qd.reserve(min(650000,n*qB*4));
list.reserve(qB*(qE+2));
qu.resize(qB*(qE+2)+1);
}
const double Zf=(qN?-1.:1.)*n*z0*zp;
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qb)return{};
int left=k-qE,right=min(n-1,k+qE);
zM need[64]={},zl[64]={},released=0;
zM full=(zM(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zM(1)<<p;
zl[max(0,Qd[u]-k)]|=zM(1)<<p;
for(int a:(qN?z3[u]:pre[u]))
if(loc[a]>=left) need[p]|=zM(1)<<(loc[a]-left);
}
for(int d=1;d<=qE;++d) zl[d]|=zl[d-1];
qe.clear();
list.clear();
for(const Group& g:qq){
zM z2=full&~g.qD;
zM qy=z2&released;
if(!(g.qD&1)) qy&=1;
for(int d=0;d<qE&&qy;++d){
zM Qn=z2&zl[d];
if(__builtin_popcountll(Qn)>=d+1){qy&=Qn;break;}
}
if(!qy)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qw.u*(n+1)];
zD crossed;
while (qy){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zM bit=zM(1)<<p;
z2^=bit;
if(qy&bit){
qy^=bit;
if(!(need[p]&~g.qD)){
double s=g.qk.qL+a[u],t=g.qw.qL+b[u];
double value=max(s,t)-Zf*zR(crossed,zw[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qw.zc};
zM zb=(g.qD|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qe[Q1[h]].qD!=zb) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zb;
Q1[h]=int(qe.size());
qe.push_back({zb,end,empty});
} else{
auto& e=qe[Q1[h]];
if(end.qL>e.qk.qL){e.qw=e.qk;e.qk=end;}
else if(end.qL>e.qw.qL) e.qw=end;
}
if(zU) list.push_back({Qe+int(&g-qq.data()),u,Q1[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qe.empty())return{};
if(int(qe.size())>qB){
nth_element(qe.begin(),qe.begin()+qB,qe.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zU){
zM Qf=(zM(1)<<qE)-1;
for(int i=qB;i<int(qe.size());++i) if(qe[i].qD==Qf){
swap(qe[i],qe[qB-1]);
break;
}
}
qe.resize(qB);
}
if(zU){
int q2=qZ.size();
qZ.resize(q2+qe.size(),{0,INF,0,0});
fill(qu.begin(),qu.end(),-1);
for(int i=0;i<int(qe.size());++i){
zM key=qe[i].qD;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
qu[Q1[h]]=q2+i;
}
int it=0;
for(int j=Qe;j<q2;++j){
Node& qG=qZ[j];
qG.begin=qd.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=qu[x.zb];
if(to<0)continue;
int u=x.u;
zD q5=zw[u];
if(qN) swap(q5.zC,q5.z0);
qZ[to].zC=qG.zC+q5.zC;
qd.push_back({u,to,qG.zC*q5.z0,0});
}
qG.end=qd.size();
}
Qe=q2;
if(qd.size()>850000)return{};
}
for(auto& g:qe){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qw.qL>-1e75) save(g.qw);
}
qq.swap(qe);
}
qC qc;
for(int i=qq[0].qk.zc;i>=0;i=history[i].zc) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qR(qc);
if(zU&&qx()<qb) zg(qZ,qd,qb,qN);
return qc;
}
void bandSearch(qC zd,int w,double qb){
if(qx()>=qb||zd.empty())return;
vector<Node> qZ;
vector<Edge> qd;
qZ.reserve(65536);
qd.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qe;
vector<int> lookup(1<<(2*w),-1);
int where[qv],qJ[qv];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qx()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qD=0;
for(int p:pre[u]) if(where[p]>=left) qD|=1<<(where[p]-left);
qJ[j-left]=qD;
}
int nextLayer=qZ.size();
qe.clear();
unsigned qy=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qy|=1u<<(i-left);
}
for(int qD:masks){
int id=startLayer++;
qZ[id].begin=qd.size();
zh zC=qZ[id].zC;
unsigned q3=(qD&1)?qy&~qD:qy&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qJ[j]&~qD)continue;
int u=zd[left+j],zb=(qD|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=qZ.size();
qZ.push_back({zC+zw[u].zC,INF,0,0});
qe.push_back(zb);
}
qd.push_back({u,lookup[zb],zC*zw[u].z0,0});
}
qZ[id].end=qd.size();
}
masks.swap(qe);
if(qd.size()>800000||masks.empty())return;
}
zg(qZ,qd,qb);
}
void remix(const qC& qc,double qb,int Qv){
qC ze[2];
int run=1+zn(6),QU=0;
for(int u:qc){
if(!zn(run)) QU^=1;
ze[QU].push_back(u);
}
zF(ze[0],ze[1],qb,Qv);
}
void rescue(double qb){
for(int k=0;k<90&&qx()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z3;
for(int u:topo){
auto& qd=qZ[u];
for(int i=int(qd.size())-1;i>0;--i) swap(qd[i],qd[zn(i+1)]);
}
qC qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qW(qc,back,0));
}
for(int it=0;qa.qi>qj&&qx()<qb;++it){
if(!q6.empty()){
zN work(q6);
work.zZ(min(qb,qx()+.08),12);
if(qa.qi>qj) bandSearch(q6,4,qb);
if(qa.qi>qj&&qx()<qb)
Qr(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qx()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qx()<qb;++t) remix(q6,qb,0);
}
if(qa.qi<=qj)return;
qC qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z3[u]:pre[u];
if(!q3.empty()) qt[u]=q3[zn(q3.size())];
}
qC qc=contract(qt,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qC qY=qW(qc,dir,0);
qR(qY);
if(qa.qi<=qj)return;
if(!qY.empty()&&qx()<qb){
zN repair(qY);
repair.zZ(min(qb,qx()+.04),8);
}
}
}
}
qC bundles(const qC& Qf,double jitter,bool inverse){
struct Block{
qC qc;
int rel,Qd;
double center;
bitset<qv> in,qT,qe;
};
vector<Block> q7(n);
int zV[qv],Qs[qv];
for(int k=0;k<n;++k){
int u=Qf[k];
zV[u]=u;
Qs[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qT=q0[u]; b.qe=succs[u];b.in.set(u);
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
double qL=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zy=qL-.5*(row+col);
double zJ=zy+.27*qL+jitter*(zW()-.5);
zJ-=.12*abs(Qs[u]-Qs[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z3=(x.qe|y.qe)&~all;
if((pre&z3).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z3.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qT=pre;x.qe=z3;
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
qC hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qW(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qv][qv];
static int qA=0;
double denom=1./max(1,Q+qa.qd.qp);
double out[qv]={},in[qv]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qp*denom-z.zu*rho;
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
int z4=0; for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
bool narrow=z4<n*100;
double qm=heat/n;
int Qk[qv]={},Ze=0;
qC qq=ans;
double qT=qa.za();
static float qr[qv][qv];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qs[qv][qv];
vector<pair<int,int>> touched;
auto zA=[&](const qC& a){
double p=0;for(int j=1;j<n;j++)p+=qs[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qs[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qq[k-1],v=qq[k];
if(!qs[u][v])touched.push_back({u,v});
qs[u][v]+=.064/n;qr[u][v]=w(u,v)-qs[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q1=6;
zN QF(ans);
double QD=0;
while(qx()<stop){
double rent=0;
if(QM>1){
qT=QF.value.za()-QD;
rent=(QM-1)*zp*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zN r=QF;
double z1=QD,Qb=0;
qC branch;
double zT=-1e90;
double zx=qa.za();
++tries;++qA;
int op=0;
double ticket=zW()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zn(q1);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zn(2);
double zs=qm*(.3+zW())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zn(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zB[list[zn(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zn(n+1-l);
if(zn(2))cut+=l;
}
for(int z=op==1?2+zn(14):0;z>0;--z){
int k=1+zn(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qm=qj+qj/800;
r.qz=3;
if(!narrow&&n>=80&&tries%159==71&&qx()+.017<stop){
auto separate=[&](){
struct Capacity{int x,y,w;};
int Qg=n,sink=n+1;
vector<Capacity> qd;
vector<int> adj[qv+1];int dist[qv+1],zB[qv+1];
auto add=[&](int u,int v,int w,int rev){
if(w<=0)return;
adj[u].push_back(qd.size());qd.push_back({u,v,w});
adj[v].push_back(qd.size());qd.push_back({v,u,rev});
};
int startPos=min(n-1,cut);
int z8=qq[startPos],partner=z8;
if(!outE[z8].empty())partner=outE[z8][zn(min(5,int(outE[z8].size())))];
int need=min(n/3,8+q1+int(zn(20)));
double preference[qv];
for(int i=0;i<n;i++){
int u=qq[i];
double x=n*loss(r.at(i-1),u),y=n*loss(u,r.at(i+1));
preference[u]=.28*(x+y)+.10*(zW()-.5)-.13*min(abs(i-startPos),abs(i-r.zB[partner]))/n;
if(i>0){
int value=clamp(int(125-420*x),12,200);
add(qq[i-1],u,value,value);
}
int h=0;
for(int v:outE[u]){
int w=h?16:32;
add(u,v,w,w);if(++h>=3)break;
}
}
add(Qg,z8,999999,0);if(partner!=z8)add(Qg,partner,999999,0);
vector<Capacity> old=qd;
int counts[qv+1];for(int i=0;i<=sink;i++)counts[i]=adj[i].size();
double lo=-.25,hi=.39;
qC qu;
int error=n;
for(int t=0;t<8&&qx()+.008<stop;t++){
double pen=(lo+hi)*.5;
qd=old;for(int i=0;i<=sink;i++)adj[i].resize(counts[i]);
for(int u=0;u<n;u++){
int d=round(1000*(preference[u]-pen));
if(d>0)add(Qg,u,d,0);else add(u,sink,-d,0);
}
for(;;){
fill_n(dist,n+2,-1);dist[Qg]=0;
int bfs[qv+1]={Qg},it=0,len=1;
while(it<len){
int u=bfs[it++];
for(int i:adj[u]){
auto& a=qd[i];if(a.w>0&&dist[a.y]<0)dist[a.y]=dist[u]+1,bfs[len++]=a.y;
}
}
if(dist[sink]<0)break;
fill_n(zB,n+2,0);
auto dfs=[&](auto&& dfs,int u,int flow)->int{
if(u==sink)return flow;
for(int &j=zB[u];j<int(adj[u].size());j++){
int idx=adj[u][j];auto& a=qd[idx];if(a.w<=0||dist[a.y]!=dist[u]+1)continue;
int d=dfs(dfs,a.y,min(flow,a.w));
if(d){a.w-=d;qd[idx^1].w+=d;return d;}
}
return 0;
};
while(dfs(dfs,Qg,999999)){}
}
qC q;for(int u:qq)if(dist[u]>=0)q.push_back(u);
if(abs(int(q.size())-need)<error){qu=q;error=abs(int(q.size())-need);}
if(int(q.size())>need)lo=pen;else hi=pen;
}
if(qu.size()<3||qu.size()>size_t(n/2))return;
bitset<qv> pool;qC rest;
for(int u:qu)pool[u]=1;
for(int u:qq)if(!pool[u])rest.push_back(u);
qC sub;
int u=n;
for(int k=0;k<int(qu.size());k++){
int v=-1;double qk=-1e60;
int idx=0;
for(int x:qu)if(pool[x]){
if((q0[x]&pool).any())continue;
double value=n*qr[u][x]-.036*idx+.075*zW();
if(u==z8&&x==partner)value+=.35;
if(value>qk)v=x,qk=value;
idx++;
}
if(v<0)return;
sub.push_back(v);pool[v]=0;u=v;
}
zF(sub,rest,min(stop,qx()+.006),QM>1?4:1);
if(qu!=sub)zF(qu,rest,min(stop,qx()+.005),QM>1?3:1);
};
separate();
}
if(QM>1||(!narrow&&zn(8))){
struct Zb{
zN r;
int Qn;
double qz;
};
struct Pick{
zO m;Sol v;
int qe,who,u,vv;
double qL,tax;
};
vector<Zb> qS,QE;
qS.reserve(10);QE.reserve(10);
qS.push_back({QF,cut,QD});
double QY=.81+.14*zW();
int Ql=4+zn(4);
static int Qc[qv][qv];
for(int z=0;z<min(Qx,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qG=qS[j];auto& p=qG.r;
int k=qG.Qn;
Qc[p.at(k-1)][p.at(k)]=qA;
double zd=p.value.za()-qG.qz;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qA)return;
zh Qh=mode==0?0:zR(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qi+Qh>qj)return;
double q=zd+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qh*zp;
double val=q+QY*loss(u,v)-rent*(p.value.qi+Qh-QF.value.qi);
if(val+.3*zs<=qn)return;
val+=.3*zs*zW();
if(val<=qn)return;
int zB=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zB=r;break;}
if(zB<num&&val<=top[zB].qL)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qi+Qh,p.value.qd+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qz+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t];
if(zB==num)num=min(num+1,Ql);
while(zB&&top[zB-1].qL<val){top[zB]=top[zB-1];zB--;}
top[zB]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Ql)qn=top[num-1].qL;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qv> F,G;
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
add(p.zB[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zB[v],false);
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
int i=p.zB[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zB[u]+1;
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
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qS[p.who].r,p.qe,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qL=p.v.za()-p.tax-rent*(p.v.qi-QF.value.qi);
if(qL>max(zT,qT-.16/n)){zT=qL;branch=row.qH;Qb=p.tax;}
}
if(qa.za()>zx+1e-12)break;
qS.swap(QE);
}
}else
for(int t=0;t<Qx&&qx()<stop;t++){
zO qk{};
Sol qY;
double high=-1e9,zt=-(t?.62:.48)/n;
int qe=-1;
double zc=-1e9,qw=-1e9,third=-1e9;
Sol ins;int send=0;zO QW{};
double bias=.019/n;
auto qO=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qH[b]]+qr[r.qH[c-1]][x]-qr[y][r.qH[b]]-qr[r.qH[c-1]][u];
zD X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zh dc=zR(X,Y+Z)+zR(Y,Z);
zh qi=r.value.qi+dc;
if(qi>r.Qm)return;
double qp=zy-zp*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qA)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qA||ban[r.qH[c-1]][x]==qA)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zs*zW();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qw;qw=zc;zc=ql;QW=m;ins=v;send=carry;
}else if(ql>qw){third=qw;qw=ql;}
else third=ql;
};
const int H=close?2:zn(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qk[i]==Ze)return;
Qk[i]=Ze;zc=qw=third=-1e9;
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
if(zc>-1e8){
double merit=zc+min(bias,.23*(zc-qw+(close?0:zc-third)));
if(merit>high){
high=merit;qk=QW;qY=ins;qe=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Ze;
int rad=narrow?17:close?7:zn(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zB[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zB[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q2,qk.Q7,qk.QN,qk.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qk;
auto qz=[&](int k){return qs[r.at(k-1)][r.at(k)];};
z1-=qz(a)+qz(b)+qz(d)+(b==c?0:qz(c));
r.apply(qk,qY);
z1+=qz(a)+qz(a+d-c)+qz(d)+(b==c?0:qz(a+d-b));
if(qa.za()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-z1>zT&&r.value.za()-z1>qT-.175/n){
zT=r.value.za()-z1;Qb=z1;branch=r.qH;
}
if(r.value.za()<zx-1./n)break;
cut=qe;
}
if(!qh&&tries%87==0)zE(ans,r.qH,zn(2),stop);
bool win=qa.za()>zx+1e-12;
if(win){zX=0;q1=max(6,q1-2);}
else if(++zX%84==0)q1=min(19,q1+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zT>qT?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qq=ans;QF=zN(ans);QD=zA(ans);qT=qa.za()-QD;
}else if(zT+Qb>zx-.86/n&&zT>qT+drift*log(zW())){
qq=move(branch);qT=zT;QD=Qb;QF=zN(qq);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q1/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zn(n-1),u=qq[j-1],v=qq[j];
double s=(.04/n+loss(u,v))/(1+30*n*qs[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QD=zA(qq);qT=QF.value.za()-QD;
}
}
reset();
}
void search(){
if(QJ()){Qp=true;return;}
const double hard=zK-.015;
double qf=min(hard,max(qx()+.75,zK*.35));
if(!qh) QC(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zo))qf=min(qf,qx()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qx()>=qf)return;
QT();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zo){
for(int t=0;t<3&&!Qp&&qx()<qf*.30;++t){
int denom=max(1,Q+qa.qd.qp);
qR(matching(denom,0.,0.,min(qf*.30,qx()+.29)));
if(Q+qa.qd.qp==denom)break;
}
}
}
if(Qp)return;
zN Zd(ans);
Zd.zZ(min(qf,qx()+.14),16);
if(zo&&qh) zL(min(qf,qx()+.65));
int z4=0;
for(int u=0;u<n;++u) z4+=Hi[u]-Lo[u];
bool zT=!qh&&z4<75*n;
qC Qj=q6;
if(!qh&&z6.qi<qj-qj/200){
for(int q5=0;q5<4&&qx()<qf*.13;++q5){
qC qc=bundles(q5<2?q6:ans,.02+q5*.019,q5%2);
if(eval(qc).qi>qj)continue;
zN zv(qc);
qR(qc);
zv.zZ(min(qf,qx()+.023),5);
zE(ans,zv.qH,q5%2,min(qf,qx()+.012));
}
}
double QZ=qa.za();
int zX=0;
for(int qo=0;qx()<qf;++qo){
if(qa.za()>QZ+1e-8){QZ=qa.za();zX=0;}
else ++zX;
if(zX>=5&&qx()>.94&&(n<=68||z4<=9*n))break;
bool qX=!zo&&z6.qi>=qj-qj/200;
if(zT&&!qX&&qx()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Ql=min(qo%3==0?620:470,148000/n);
qC zv=Qr(ans,w,Ql,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qx()+.50),true);
if(eval(zv).qi<=qj){
zN tune(zv);
tune.zZ(min(qf,qx()+.03),5);
}
}
if(!qh&&qx()<qf){
int w=qX?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qx()+(qX?.25:.12)));
}
if(qX&&!qh&&qx()<qf){
int qE=qo%3==0?14:qo%3==1?21:10;
int qB=min(520,106000/n);
Qr(qo%3==0?q6:ans,qE,qB,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qx()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qx()+.035);
for(int k=0;k<3&&qx()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zo&&qh&&qo) zL(min(qf,qx()+.15));
qC old=ans;
qC qc=ans;
if(qo%4==2&&(qX||qh||qo>4)){
qC qw=(!qX&&!qh)?
bundles(q6,.1,zn(2)):qW(q6,zn(2),.6+zW()*2.);
Sol v=eval(qw);
if(v.qi<=qj){
qR(qw);
qc=move(qw);
} else if(qX) qc=q6;
}
if(qo&&qh&&qo%3==1){
qC qw=matching(max(1,Q+qa.qd.qp),zo?0.:5.,.02*zW(),min(qf,qx()+.12));
if(eval(qw).qi<=qj){
qR(qw);
qc=move(qw);
}
}
zN work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qh) slice*=.45;
if(zT&&!qX) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qf-reserve,qx()+slice),qo);
if(!qh&&qx()<qf){
double qb=min(qf,qx()+.050);
zE(ans,work.qH,qo&1,qb);
zE(ans,Qj,!(qo&1),qb);
zE(ans,old,qo&1,qb);
Qj=work.qH;
}
if(qx()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zN polish(ans);
polish.zZ(min(qf,qx()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qp&&!settled()&&qa.qi<=qj)Zh(zK-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
