#include <bits/stdc++.h>
using namespace std;
namespace routing{
using ze = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qu = 501;
constexpr ze INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zL = 4.30;
double qy(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zo(int count){ return (uint64_t(rng())*count)>>32; }
double z9(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t qU=0,size=0;
int qd(){
if(qU==size){
size=fread(buffer,1,sizeof buffer,stdin);
qU=0;
if(!size)return -1;
}
return buffer[qU++];
}
ze qX(bool QM=false){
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
} zq;
struct Link{
int qm=0,zu=0;
Link operator+(Link b) const{ return{qm+b.qm,zu+b.zu}; }
Link operator-(Link b) const{ return{qm-b.qm,zu-b.zu}; }
};
struct zx{
ze zC=0,z0=0;
zx operator+(zx b) const{ return{zC+b.zC,z0+b.z0}; }
zx operator-(zx b) const{ return{zC-b.zC,z0-b.z0}; }
};
ze zP(zx a,zx b){ return b.zC*a.z0-a.zC*b.z0; }
int n,Q,Lo[qu],Hi[qu];
ze qj,zi;
double zm;
zx zw[qu];
Link zp[qu][qu];
qF pre[qu],z3[qu],topo;
bitset<qu> q3[qu],succs[qu];
bool qe=true,za=true;
struct Sol{
ze qh=INF;
Link qf;
double q6() const{
return log(max(1e-100,double(Q+qf.qm))) - qh*zm - qf.zu*rho;
}
bool beats(const Sol& qv) const{
if(qh==INF)return false;
if(qh>qj||qv.qh>qj)return qh<qv.qh;
return q6()>qv.q6()+1e-13;
}
};
Sol qa,z6;
qF ans,q8;
bool readProblem(){
n=zq.qX();
if(n<1||n>=qu)return false;
ze Q5=zq.qX();
qj=zq.qX();
zm=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qX(true);
zw[i]={zq.qX(),zq.qX()};
zi+=Q5*zw[i].z0+zq.qX()*zw[i].zC;
if(zP(zw[i],zw[0])) za=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qm=zq.qX(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zu=zq.qX(true);
int m=zq.qX();
qe=(m==0);
while (m--){
int u=zq.qX()-1,v=zq.qX()-1;
z3[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qX()-1;
Hi[u]=zq.qX()-1;
qe &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:z3[u]){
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
Sol eval(const qF& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
ze context=0;
bitset<qu> Qi;
int qT=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qh+=context*zw[u].z0;
context+=zw[u].zC;
value.qf=value.qf+zp[qT][u];
qT=u;
}
return value;
}
void qS(const qF& qc){
Sol v=eval(qc);
if(v.qh<z6.qh){
z6=v;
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
vector<int> qI(n),qw(n),q7(all+1);
vector<ze> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q7[qB]=q7[qB&(qB-1)]+zw[__builtin_ctz(qB)].zC;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qw[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q7[qB]*zw[u].z0);
}
}
qF zB;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qI[u]&~qB)&&tail[qB]==tail[qd]+q7[qB]*zw[u].z0){
zB.push_back(u);
qB=qd;
break;
}
}
}
qS(zB);
if(n>11)return false;
zB.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z5,Sol cur,int qW)->void{
if((++calls&4095)==0&&qy()>zL*.55) done=false;
if(!done)return;
if(z5==all){
if(cur.beats(qa)) qS(zB);
return;
}
for(int s=qw[zB.size()]&~z5;s;s&=s-1){
int u=__builtin_ctz(s),qd=z5|(1<<u);
ze qh=cur.qh+q7[z5]*zw[u].z0;
if(qI[u]&~z5||qh+tail[qd]>qj)continue;
zB.push_back(u);
visit(visit,qd,{qh,cur.qf+zp[qW][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qF qY(const qF& hint,bool qi,double focus){
vector<int> Qc(n),rel(n),QE(n),qR(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qi?n-1-k:k;
rel[u]=qi?n-1-Hi[u]:Lo[u];
Qc[u]=qi?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qR[u]=(qi?z3[u]:pre[u]).size();
}
for(int i=0,zs=0;i<n;++i){
zs+=QE[i];
QE[i]=i+1-zs;
}
qF result;
int qT=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||Qc[u]>bound)continue;
Link zS=qi?zp[u][qT]:zp[qT][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zS.qm/qn-rho*zS.zu)+.04*z9());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qi?pre[pick]:z3[pick])) --qR[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
qT=pick;
}
if(qi) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qi=false){
qF qt(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qz)->bool{
for(int v:(qi?pre[u]:z3[u])) if(Qb[v]!=qz){
Qb[v]=qz;
if(qt[v]<0||self(self,qt[v],qz)){
qt[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qt;
}
qF contract(qF qt,bool qi,bool& unique){
vector<zx> size(zw,zw+n);
vector<qF> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qF qK;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
ze zz=u<0?0:zP(size[u],size[v]);
if(u<0||(qi?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qK:q9[qt[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qi) reverse(qK.begin(),qK.end());
return qK;
}
void Qq(const qF& a,const qF& b,double zl,int Qu){
if(a.empty()||b.empty()||qy()>=zl)return;
const qF* zg[2]={&a,&b};
int QR[qu],where[qu],qI[qu]={};
int count[2]={int(a.size()),int(b.size())};
ze zC[2][qu]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zg[s])[j];
QR[u]=s;
where[u]=j;
zC[s][j+1]=zC[s][j]+zw[u].zC;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zs=(count[0]+1)*stride;
struct Step{ ze qH; int u,to; };
struct Cell{
ze low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(zs);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zQ=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zg[s])[index],to=at+(s?1:stride);
if(zQ<Lo[u]||zQ>Hi[u]||qI[u]>zQ-index||grid[to].low==INF)continue;
ze qq=zw[u].z0*(zC[0][i]+zC[1][j])+grid[to].low;
state.low=min(state.low,qq);
state.move[state.qR++]={qq,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
ze Qv=qj-zi-grid[0].low;
qF qc;
for(int at=0;at!=zs-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qS(qc);
if(Qv<0)return;
vector<array<double,2>> value(zs);
double zK=1,low=1,high=0;
for(int it=0;it<Qu&&qy()<zl;++it){
double qn=max(1,Q+qa.qf.qm);
auto zS=[&](int u,int v){ return zp[u][v].qm/qn-zp[u][v].zu*rho; };
for(int at=zs-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qR ? -1e100:0.;
for(int h=0;h<zc.qR;++h)
future=max(future,zS(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zK*x.qH*zm;
}
}
int qT=n;
ze qM=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zs-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zS(qT,cell.move[1].u)>value[at][0]+zS(qT,cell.move[0].u);
if(cell.move[k].qH>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qH;
qT=x.u;
qc.push_back(qT);
at=x.to;
}
qS(qc);
if(constrained) low=zK;
else if(zK>1) high=zK;
else if(Q+qa.qf.qm==qn)break;
else continue;
zK=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zn,const qF& qd){
int a[3][qu],l[3]={},id[qu],at[qu],need[qu][3]={};
ze sum[3][qu]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zC;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),z0=1;
for(int pass=0;pass<9&&qy()<zL*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qy()>zL*.65)return false;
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
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qm/qn-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zw[u].zC)*zw[u].z0*zm*z0;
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
Sol r=eval(q);qS(q);
if(r.qh>qj){z0*=10;continue;}
if(z0>1)return false;
if(qn==Q+r.qf.qm)return true;
qn=max(1,Q+r.qf.qm);
}
return false;
}
double qJ[2][qu],QX=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double qT){
double QZ[2][qu]={};
for(int h=0;h<Qu&&qy()<qT;h++){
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
memcpy(qJ,QZ,sizeof QZ);
}
void braid(qF zn,const qF& qd,int qA,double z0,double qb,bool rev,double Q3){
int m=zn.size();
if(m<2||m>96||qy()>=qb)return;
int nx[qu],id[qu],Qc[qu],Qo[qu],Qt[qu]={};
qF zg[96];
zx suf[qu];
for(int i=0;i<m;i++){
auto& l=zg[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qT=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qT;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zx a=zw[u];if(rev)swap(a.z0,a.zC);
suf[u]=suf[qT]+a;Qt[u]=Qt[qT]+1;qT=u;
}
}
static ze D[qu][qu],qH[qu][qu];
static double link[qu][qu];
double qn=max(1,Q+max(qa.qf.qm,60000*(n-1)));
ze zf=zi;
for(int i=0;i<m;i++)for(int u:zg[i]){
zf+=(suf[u].zC-suf[nx[u]].zC)*suf[nx[u]].z0;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qo[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zC-suf[nx[x]].zC)*suf[y].z0;
};
ze x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zf+=D[zg[i][0]][zg[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qm/qn-e.zu*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qo[i]+1>Qc[j]||Qo[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qu][qu],Z[qu][qu],P[qu][qu];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zm*n*z0;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||Qo[p]+1>Qc[q]||Qo[q]>Qc[p]+1)return -1e7;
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
struct End{double val;int qW,qT;ze qq;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qW,u;};
vector<Record> hist;hist.reserve(2*qA*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qz[i]=zg[i][0];
vector<State> qV(1,first),zT;
int size=1;while(size<2*m*qA)size*=2;
vector<int> qz(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qA);
uint64_t QN[qu],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QN[i]=zv;}
double Ze=z0*zm;
double bias[qu];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q3/n;
for(int k=0;k<n;k++){
if(qy()>qb)return;
buf.clear();
for(int s=0;s<int(qV.size());s++){
const auto& p=qV[s];auto a=p.Qz;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qg!=-1||Qc[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z3[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
ze c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qq+c<=qj?p.top.val+link[p.top.qT][u]:-1e90;
double y=p.alt.qq+c<=qj?p.alt.val+link[p.alt.qT][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qW,u,q.qq+c};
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
t=qV[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qW,e->qT});e->qW=hist.size()-1;
}
}
qV.swap(zT);
}
for(auto e:{qV[0].top,qV[0].alt})if(e.val>-1e80){
qF qc;
for(int k=e.qW;k>=0;k=hist[k].qW)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qS(qc);
}
}
bool QH(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qS(qY(ql,false,0));
qS(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qh<=qj;
if(smallProblem())return true;
qF qt=cover();
qF qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qt[u]<0) zn.push_back(u);
else qd[qt[u]]=u;
}
if(zn.size()==1)return qa.qh<=qj;
if(zn.size()==3&&weave(zn,qd))return true;
int z4=0;
for(int u=0;u<n;u++)z4+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z4>60*n){
int m=zn.size();
int qA=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qy()<1.6;z++){
braid(zn,qd,z?qA:qA/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qF zg[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) zg[s].push_back(u);
Qq(zg[0],zg[1],min(zL*.65,qy()+.25),22);
}
if(za)return false;
qF z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qy()<zL*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?z3[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qF qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qc[i]]=i;
Sol v=eval(qc);
qS(qc);
if(v.qh==qj&&unique)return true;
if(v.qh>qj){
qS(qY(qc,back,0));
qS(qY(qc,!back,0));
}
if(qa.qh<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zP(zw[x],zw[y])>0;});
qS(qY(ql,false,0));
qS(qY(ql,true,0));
return false;
}
bool Qn=false;
qF matching(double qn,double z0,double noise,double qb,const vector<qF>& pieces={}){
const bool q2=!pieces.empty();
int m=q2?int(pieces.size()):n+1;
auto expand=[&](const qF& qd){
qF qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q2) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qq=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qq(u,v)=1e10;continue;}
if(q2){
Link e=zp[pieces[u].back()][pieces[v].front()];
qq(u,v)=rho*e.zu-e.qm/qn;
continue;
}
double w=rho*zp[u][v].zu-zp[u][v].qm/qn;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z0*max(0LL,-zP(zw[u],zw[v]))*zm;
}
qq(u,v)=w+noise*z9()/n;
}
vector<int> zW(m,-1),qd(m,-1),qW(m);
vector<double> zj(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zt=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zI=-1;
double QJ=0;
while (u!=-1){
double zf=u==QG?0:QJ-qq(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qq(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qW[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zW[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zt+1e-12)return false;
QJ=qD[v];
done[v]=1;
zI=v;
u=zW[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qD[j]-QJ;
while (zI>=0){
u=qW[zI];
zW[zI]=u;
swap(qd[u],zI);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qy()>=qb)return{};
if(!augment(row))return{};
}
if(za&&z0==0&&noise==0&&qn==Q+qa.qf.qm){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qm/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qw)->void{
if(qy()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qq(i,qd[i]);
double Q2=log(qn)-1.+Q/qn-sum-z6.qh*zm;
if(Q2<=qa.q6()+1e-12)return;
vector<int> cycle;
bitset<qu> Qi;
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
qS(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zW;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qy()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zW[v]=-1;
forbidden[u*m+v]=1;
double zt=qq(u,v)-zj[v]+Q2-qa.q6();
if(augment(u,zt)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zW=oldOwner;
zj=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q2&&leafBound<=qa.q6()+1e-11)
Qn=true;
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
priority_queue<Join> Q4;
auto qP=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qd[u],y=qd[v];
Q4.push({qq(u,y)+qq(v,x)-qq(u,x)-qq(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zk>1){
if(qy()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z7[u]==z7[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qP(u,i);qP(v,i); }
}
return expand(qd);
}
void zM(double qb){
if(n<12)return;
vector<double> z8(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qy()<qb;++iter){
double qn=max(1,Q+qa.qf.qm);
int size=min(n-1,25+zo(min(n,120)));
int center=zo(n),pivot=ans[center];
auto zS=[&](int u,int v){return n*(zp[u][v].qm/qn-rho*zp[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z9();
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
bitset<qu> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qS(matching(qn,0.,0.,min(qb,qy()+.014),QO));
}
}
struct Node{
ze zC,zY;
int begin,end;
};
struct Edge{
int u,to;
ze qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qh<=qj&&upperLog<=qa.q6()+1e-11;
}
void zh(vector<Node>& q0,vector<Edge>& qf,double qb,bool qN=false,bool full=false){
auto QL=[&](const qF& zB,ze=INF){
if(qN) qS(qF(zB.rbegin(),zB.rend()));
else qS(zB);
};
int end=q0.size()-1;
q0[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qE=q0[i];
int qS=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qf[j];
if(q0[x.to].zY==INF)continue;
x.qH+=q0[x.to].zY;
qE.zY=min(qE.zY,x.qH);
qf[qS++]=x;
}
qE.end=qS;
for(int j=qE.begin;j<qE.end;++j) qf[j].qH-=qE.zY;
}
if(q0[0].zY>=INF)return;
const ze Qk=qj-zi-q0[0].zY;
qF qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qf[e].qH) ++e;
qc.push_back(qf[e].u);
i=qf[e].to;
}
QL(qc,qj-Qk);
if(Qk<0)return;
vector<ze> QF(q0.size(),INF);
QF[0]=0;
int z5=0;
for(int i=0;i<end;++i){
auto& qE=q0[i];
int begin=qE.begin;
qE.begin=z5;
if(QF[i]<=Qk) for(int j=begin;j<qE.end;++j){
Edge x=qf[j];
ze qq=QF[i]+x.qH;
if(qq>Qk)continue;
QF[x.to]=min(QF[x.to],qq);
qf[z5++]=x;
}
qE.end=z5;
}
qf.resize(z5);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
ze lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qf.qm);
auto zG=[&](int u,int v){
if(qN) swap(u,v);
return zp[u][v].qm/qn-rho*zp[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qy()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qy()>=qb)return;
const auto& qE=q0[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qf[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qf[p].value+zG(x.u,qf[p].u));
x.value=qk-lambda*zm*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
ze zR=0;
double qm=0;
for(int i=0;i!=end;){
const Node& qE=q0[i];
int Qm=qE.begin;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qf[p].value+zG(prevJob,qf[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qf[Qm];
zR+=x.qH;
qm+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
ze left=Qk;
qc.clear();
int qT=n;
for(int i=0;i!=end;){
const Node& qE=q0[i];
int Qm=-1;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qf[p].value+zG(qT,qf[p].u);
if(d>qk&&qf[p].qH<=left){
qk=d;
Qm=p;
}
}
auto& x=qf[Qm];
qc.push_back(x.u);
left-=x.qH;
qT=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+qm
+zm*(double(Qk)-qj-lambda*zR+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zR<=Qk&&(lambda==1||zR==Qk) &&
qn!=max(1,Q+qa.qf.qm)&&pass<4){
qn=max(1,Q+qa.qf.qm);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zR>Qk){
lo=lambda; lowGain=qm; lowCost=zR;
} else{
hi=lambda; highGain=qm; highCost=zR;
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
if(lambda<=1||qy()>=qb||Qk==0||qn<=1)return;
const double qU=log(qn)-1.+Q/qn-(qj-Qk)*zm;
double zI=qa.q6()-qU;
struct Label{ double zG; ze money; int qd; };
vector<int> first(qf.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qW,ze cash,double qL)->void{
if((++calls&2047)==0&&(qy()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qL>zI+1e-12){
QL(qc);
zI=qa.q6()-qU;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=q0[qE].begin;p<q0[qE].end;++p){
const Edge& x=qf[p];
if(x.qH>cash)continue;
double value=zG(qW,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zm<=zI+1e-12)continue;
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
const Edge& x=qf[p];
ze rest=cash-x.qH;
double zJ=qL+zG(qW,x.u)-x.qH*zm;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zG>=zJ){dominated=true;break;}
if(z.money<=rest&&z.zG<=zJ) *link=z.qd;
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
void QB(double qb){
using Set=bitset<qu>;
if(qe&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qA=0;
for(int u=0;u<n;++u) qA+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qA);
}
if(peak>32&&n>20){
qF qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z5; uint64_t key; };
uint64_t hashes[qu];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qV(1),zT;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qf;
vector<int> table(65536,-1),qz(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qF qM;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QS=q0.size();
for(const auto& p:qV){
if((zf&255)==0&&(qy()>qb||qf.size()>680000||q0.size()>240000))return;
q0[zf].begin=int(qf.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z5[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z5[u]||(q3[u]&~p.z5).any())continue;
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
q0.push_back({q0[zf].zC+zw[u].zC,INF,0,0});
}
qf.push_back({u,QS+table[h],q0[zf].zC*zw[u].z0,0});
}
q0[zf].end=int(qf.size());
++zf;
}
if(zT.empty())return;
qV.swap(zT);
}
if(qy()<qb&&qV.size()==1) zh(q0,qf,qb,false,true);
}
struct zD{
int Q1,Q6,QK,end;
};
struct zE{
qF qG;
int zQ[qu];
zx q4[qu];
Sol value;
double qx=0;
ze Qk;
explicit zE(qF zB):qG(move(zB)),value(eval(qG)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zQ[u]=k;
q4[k+1]=q4[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q8(zD m) const{
if(qe)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z3[u]) if(zQ[v]>=b&&zQ[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zQ[v]>=b&&zQ[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qG[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qG[k]])return false;
}
return true;
}
double test(zD m,double qo,Sol& qO,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qe&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qo;
ze Qf=0;
if(!za){
zx left=q4[b]-q4[a],middle=q4[c]-q4[b],right=q4[d]-q4[c];
Qf=zP(left,middle+right)+zP(middle,right);
}
ze qh=value.qh+Qf;
if(qh>Qk)return qo;
int Qz=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zz=zp[Qz][u]+zp[y][tail]-zp[Qz][x]-zp[v][tail];
if(b==c) zz=zz+zp[v][x]-zp[y][u];
else{
int f=qG[b],l=qG[c-1];
zz=zz+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qf*zm+rho*zz.zu;
if(qh>qj||value.qh>qj)
charge+=qx*zm*(max(0LL,qh-qj)-max(0LL,value.qh-qj));
int zf=Q+value.qf.qm;
double gainChange=0;
if(zz.qm){
if(zf>0&&zf+zz.qm>0){
double r=double(zz.qm)/zf;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zz.qm>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QI&&!Q8(m)))return qo;
qO={qh,value.qf+zz};
return deltaScore;
}
void apply(zD m,Sol qO){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qO;
if(value.beats(qa)||value.qh<z6.qh) qS(qG);
}
void zZ(double qb,int sweeps){
Qk=max(qj,value.qh);
qx=value.qh>qj?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qy()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zo(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qy()>=qb)return;
double qo=1e-13;
Sol qO;
zD qk{};
auto consider=[&](zD m){
Sol zJ;
double d=test(m,qo,zJ);
if(d>qo){
qo=d;
qk=m;
qO=zJ;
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
apply(qk,qO);
Qk=max(qj,value.qh);
}
}
}
}
};
vector<int> outE[qu],inE[qu];
void QQ(){
int z4=0;for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
pr=z4>=70*n&&n>50&&qy()<1.14;
if(pr&&!za&&qj>=z6.qh&&qj-z6.qh<=qj/82)
QX=clamp(.047*qj/(qj-z6.qh+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qh<=qj)qn=max(qn*.8,double(Q+qa.qf.qm));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zP(zw[i],zw[j])>0;});
int loc[qu];
zx cum[qu];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qu][qu];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zu-zp[i][j].qm/qn;
if(!za){
zx p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zP(zw[s[k]],p)>0) l=k+1;
else h=k;
}
ze d=zP(zw[s[a]],cum[l]-cum[a+1])+zP(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zP(zw[j],zw[i]);
z+=d*zm*.95*QX;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},za?.34:.64,15,qy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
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
zD propose(const zE& qc){
int i=zo(n),j=0;
unsigned kind=zo(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zo(wanted.size()),zo(wanted.size()));
j=qc.zQ[wanted[z8]];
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
int z4=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zo(min(z4/2,8));
int right=zo(2)?left:1+zo(min(z4-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zo(min(z4-1,12));
int k=zo(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zE& r,double temp){
int i=zo(n);
int len=1;
if(zo(3)) len+=zo(min(n-i,zo(3)?4:14));
int e=i+len;
const qF& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zQ[p]<i) lo=max(lo,r.zQ[p]+1);
for(int s:z3[u]) if(r.zQ[s]>=e) hi=min(hi,r.zQ[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qf.qm);
auto zS=[&](int a,int b){
return zp[a][b].qm*slope-zp[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zS(a,x)+zS(y,b)-zS(a,b);
};
zx load=r.q4[e]-r.q4[i];
double zb[qu];
ze spare=r.Qk-r.value.qh;
zb[i]=insert(r.at(i-1),r.at(e));
double qk=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
ze qq=zP(r.q4[i]-r.q4[j],load);
zb[j]=qq<=spare?insert(r.at(j-1),u)-qq*zm:-1e80;
qk=max(qk,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
ze qq=zP(load,r.q4[j+len]-r.q4[e]);
zb[j]=qq<=spare?insert(u,r.at(j+len))-qq*zm:-1e80;
qk=max(qk,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qk) sum+=exp((zb[j]-qk)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z9()*sum)-zb;
if(j==i||j>hi)return;
zD m=j<i?zD{j,i,i,e}:zD{i,e,e,j+len};
Sol qO;
if(r.test(m,-1e50,qO,true)>-1e50) r.apply(m,qO);
}
void zF(qF a,qF b,bool qi,double qb){
if(a==b||qy()>=qb)return;
if(qi){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qu],ib[qu];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qV(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qf;
q0.reserve(12*n);
qf.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qu]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qy()>=qb)return;
int qU=q0.size();
qd.clear();
for(auto Q7:qV){
int x=Q7.x,y=Q7.y;
q0[at].begin=int(qf.size());
auto extend=[&](int u){
int zQ=qi?n-1-k:k;
if(zQ<Lo[u]||zQ>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zx q5=zw[u];
if(qi) swap(q5.zC,q5.z0);
if(index[i]<qU){
index[i]=int(q0.size());
q0.push_back({q0[at].zC+q5.zC,INF,0,0});
qd.push_back({i,j});
}
qf.push_back({u,index[i],q0[at].zC*q5.z0,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qf.size());
}
if(qd.empty())return;
qV.swap(qd);
}
zh(q0,qf,qb,qi);
}
void bridge(zE& r,double temp){
int k=zo(n),u=r.qG[k];
bool qi=zo(2);
const auto& adj=qi?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zo(adj.size()),zo(adj.size()))],j=r.zQ[v];
if(qi) swap(k,j);
if(j==k+1)return;
zD qk{};
Sol pick;
double zL=temp*log(z9());
auto qP=[&](zD m){
Sol val;
double d=r.test(m,zL,val);
if(d>zL){zL=d;qk=m;pick=val;}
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
void Zb(zE& qK,double qb,int qp){
double begin=qy();
if(qb<=begin)return;
bool qZ=!za&&z6.qh>=qj-qj/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(za&&qe) heat*=.48;
if(!za&&qe&&!qp) heat=.094/n;
if(!qZ&&!za&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qK.qG;
qK.Qk=qZ&&qp%3!=0?qj+qj/500:qj;
for(;;){
double t=(qy()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qZ||za?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qe&&!qZ){
qF qa=ans;
zF(qa,qK.qG,qp&1,min(qb,qy()+.006));
zF(checkpoint,qK.qG,!(qp&1),min(qb,qy()+.006));
checkpoint=qK.qG;
nextJoin+=.16;
}
qK.qx=5+200*t*t*t;
if(t>.83&&qK.value.qh>qj) qK=zE(ans);
if(t>.83) qK.Qk=qj;
if(!qZ&&!za){
for(int k=0;k<100;++k) bridge(qK,temp*.87);
int moves=qe?10:52;
for(int k=0;k<moves;++k) QV(qK,temp*.92);
}
for(int q5=0,zs=qZ||za?1024:448;q5<zs;++q5){
zD move=propose(qK);
if(!move.end)continue;
Sol qO;
double zt=temp*log(z9());
if(qK.test(move,zt,qO)>zt) qK.apply(move,qO);
}
}
}
qF Qp(qF ref,int qC,int qA,bool qN,double z0,
double bias,double qb,bool zV=false){
using zO=uint64_t;
if(qy()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qu],rel[qu],Qc[qu];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qN?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qC,qN?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qf.qm);
auto worth=[&](int u,int v){
const Link& e=qN?zp[v][u]:zp[u][v];
return n*(e.qm/qn-rho*e.zu);
};
double row[qu]={},col[qu]={};
for(int q5=0;q5<4&&bias>0;++q5){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q5&1)?b:a,v=(q5&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qN?q3[v][u]:q3[u][v]))continue;
double z=worth(u,v)-((q5&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q5&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q2((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q2[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,zd;};
struct End{double qL;int u,zd;};
struct Group{zO qB;End qk,qv;};
vector<Zf> history;
history.reserve(2*qA*n);
vector<Group> qr,qd;
const End empty{-1e80,n,-1};
qr.push_back({(zO(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qA*(4*qC+8)) size*=2;
vector<int> Q0(size,-1),qz(size,-1);
vector<zO> keys(size);
qd.reserve(qA*(qC+2));
vector<Node> q0;
vector<Edge> qf;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zX;
int Qd=0;
if(zV){
q0.reserve(n*qA+1);
q0.push_back({0,INF,0,0});
qf.reserve(min(650000,n*qA*4));
list.reserve(qA*(qC+2));
zX.resize(qA*(qC+2)+1);
}
const double Ze=(qN?-1.:1.)*n*z0*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qy()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zO need[64]={},zl[64]={},released=0;
zO full=(zO(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zO(1)<<p;
zl[max(0,Qc[u]-k)]|=zO(1)<<p;
for(int a:(qN?z3[u]:pre[u]))
if(loc[a]>=left) need[p]|=zO(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qr){
zO z2=full&~g.qB;
zO qw=z2&released;
if(!(g.qB&1)) qw&=1;
for(int d=0;d<qC&&qw;++d){
zO Ql=z2&zl[d];
if(__builtin_popcountll(Ql)>=d+1){qw&=Ql;break;}
}
if(!qw)continue;
const double* a=&q2[g.qk.u*(n+1)];
const double* b=&q2[g.qv.u*(n+1)];
zx crossed;
while (qw){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zO bit=zO(1)<<p;
z2^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qL+a[u],t=g.qv.qL+b[u];
double value=max(s,t)-Ze*zP(crossed,zw[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zd:g.qv.zd};
zO zc=(g.qB|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&qd[Q0[h]].qB!=zc) h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;
keys[h]=zc;
Q0[h]=int(qd.size());
qd.push_back({zc,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qL>e.qk.qL){e.qv=e.qk;e.qk=end;}
else if(end.qL>e.qv.qL) e.qv=end;
}
if(zV) list.push_back({Qd+int(&g-qr.data()),u,Q0[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qA){
nth_element(qd.begin(),qd.begin()+qA,qd.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zV){
zO Qe=(zO(1)<<qC)-1;
for(int i=qA;i<int(qd.size());++i) if(qd[i].qB==Qe){
swap(qd[i],qd[qA-1]);
break;
}
}
qd.resize(qA);
}
if(zV){
int qU=q0.size();
q0.resize(qU+qd.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qd.size());++i){
zO key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qz[h]!=k)return{};
zX[Q0[h]]=qU+i;
}
int it=0;
for(int j=Qd;j<qU;++j){
Node& qE=q0[j];
qE.begin=qf.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.zc];
if(to<0)continue;
int u=x.u;
zx q5=zw[u];
if(qN) swap(q5.zC,q5.z0);
q0[to].zC=qE.zC+q5.zC;
qf.push_back({u,to,qE.zC*q5.z0,0});
}
qE.end=qf.size();
}
Qd=qU;
if(qf.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.qk);
if(g.qv.qL>-1e75) save(g.qv);
}
qr.swap(qd);
}
qF qc;
for(int i=qr[0].qk.zd;i>=0;i=history[i].zd) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qS(qc);
if(zV&&qy()<qb) zh(q0,qf,qb,qN);
return qc;
}
void bandSearch(qF zf,int w,double qb){
if(qy()>=qb||zf.empty())return;
vector<Node> q0;
vector<Edge> qf;
q0.reserve(65536);
qf.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qu],qI[qu];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qy()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qI[j-left]=qB;
}
int nextLayer=q0.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
q0[id].begin=qf.size();
ze zC=q0[id].zC;
unsigned q1=(qB&1)?qw&~qB:qw&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qI[j]&~qB)continue;
int u=zf[left+j],zc=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=q0.size();
q0.push_back({zC+zw[u].zC,INF,0,0});
qd.push_back(zc);
}
qf.push_back({u,lookup[zc],zC*zw[u].z0,0});
}
q0[id].end=qf.size();
}
masks.swap(qd);
if(qf.size()>800000||masks.empty())return;
}
zh(q0,qf,qb);
}
void remix(const qF& qc,double qb,int Qu){
qF zg[2];
int run=1+zo(6),QR=0;
for(int u:qc){
if(!zo(run)) QR^=1;
zg[QR].push_back(u);
}
Qq(zg[0],zg[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qy()<qb&&qa.qh>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z3;
for(int u:topo){
auto& qf=q0[u];
for(int i=int(qf.size())-1;i>0;--i) swap(qf[i],qf[zo(i+1)]);
}
qF qc=contract(cover(back),back,unique);
qS(qc);
if(qa.qh>qj) qS(qY(qc,back,0));
}
for(int it=0;qa.qh>qj&&qy()<qb;++it){
if(!q8.empty()){
zE work(q8);
work.zZ(min(qb,qy()+.08),12);
if(qa.qh>qj) bandSearch(q8,4,qb);
if(qa.qh>qj&&qy()<qb)
Qp(q8,14+it%3*5,160,it%2,1e11,0.,min(qb,qy()+.25),true);
if(qa.qh<=qj)return;
for(int t=0;t<4&&qy()<qb;++t) remix(q8,qb,0);
}
if(qa.qh<=qj)return;
qF qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?z3[u]:pre[u];
if(!q1.empty()) qt[u]=q1[zo(q1.size())];
}
qF qc=contract(qt,back,unique);
qS(qc);
for(int dir=0;dir<2;++dir){
qF qO=qY(qc,dir,0);
qS(qO);
if(qa.qh<=qj)return;
if(!qO.empty()&&qy()<qb){
zE repair(qO);
repair.zZ(min(qb,qy()+.04),8);
}
}
}
}
qF bundles(const qF& Qe,double jitter,bool inverse){
struct Block{
qF qc;
int rel,Qc;
double center;
bitset<qu> in,qW,qd;
};
vector<Block> q9(n);
int zW[qu],Qr[qu];
for(int k=0;k<n;++k){
int u=Qe[k];
zW[u]=u;
Qr[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qW=q3[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zp[u][v].qm/max(1.,Q+88000.*(n-1))-zp[u][v].zu*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qL=Qs(u,v);
double row=out[0]==v&&out.size()>1?Qs(u,out[1]):Qs(u,out[0]);
double col=in[0]==u&&in.size()>1?Qs(in[1],v):Qs(in[0],v);
double zz=qL-.5*(row+col);
double zK=zz+.27*qL+jitter*(z9()-.5);
zK-=.12*abs(Qr[u]-Qr[v])/n;
if(zK>.034) bids.emplace_back(-zK,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zW[u],b=zW[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qW&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qW|y.qW)&~all;
auto z3=(x.qd|y.qd)&~all;
if((pre&z3).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z3.count())});
if(lo>hi)continue;
for(int z:y.qc) zW[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qW=pre;x.qd=z3;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qF hint;
for(auto [t,a]:sorted){
auto& qc=q9[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qY(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qy()>=stop)return;
double begin=qy();
int tries=0;
static int ban[qu][qu];
static int qz=0;
double denom=1./max(1,Q+qa.qf.qm);
double out[qu]={},in[qu]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qm*denom-z.zu*rho;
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
int z4=0; for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
bool narrow=z4<n*100;
double qn=heat/n;
int Qi[qu]={},Zd=0;
qF qr=ans;
double qW=qa.q6();
static float qq[qu][qu];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qq[i][j]=w(i,j);
static float qs[qu][qu];
vector<pair<int,int>> touched;
auto zs=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qs[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qs[u][v]=0;qq[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qr[k-1],v=qr[k];
if(!qs[u][v])touched.push_back({u,v});
qs[u][v]+=.064/n;qq[u][v]=w(u,v)-qs[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zN=0,q7=6;
zE zH(ans);
double QC=0;
while(qy()<stop){
double rent=0;
if(QX>1){
qW=zH.value.q6()-QC;
rent=(QX-1)*zm*clamp(6.2*(stop-qy())/(stop-begin)-.54,0.,1.);
}
zE r=zH;
double z1=QC,zU=0;
qF branch;
double zA=-1e90;
double zy=qa.q6();
++tries;++qz;
int op=0;
double ticket=z9()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zo(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zo(2);
double zr=qn*(.3+z9())*(1.25-.82*(qy()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zo(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zQ[list[zo(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zo(n+1-l);
if(zo(2))cut+=l;
}
for(int z=op==1?2+zo(14):0;z>0;--z){
int k=1+zo(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qj+qj/800;
r.qx=3;
if(QX>1||(!narrow&&zo(8))){
struct Za{
zE r;
int Ql;
double qx;
};
struct Pick{
zD m;Sol v;
int qd,who,u,vv;
double qL,tax;
};
vector<Za> qV,QD;
qV.reserve(10);QD.reserve(10);
qV.push_back({zH,cut,QC});
double QW=.81+.14*z9();
int Qj=4+zo(4);
static int Qb[qu][qu];
for(int z=0;z<min(Qw,17)&&qy()<stop;z++){
Pick top[10];int num=0;
double qo=qW-.24/n;
for(int j=0;j<int(qV.size());j++){
auto& qE=qV[j];auto& p=qE.r;
int k=qE.Ql;
Qb[p.at(k-1)][p.at(k)]=qz;
double zf=p.value.q6()-qE.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qz)return;
ze Qf=mode==0?0:zP(p.q4[b]-p.q4[a],p.q4[d]-p.q4[b]);
if(mode&&p.value.qh+Qf>qj)return;
double q=zf+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t]-Qf*zm;
double val=q+QW*loss(u,v)-rent*(p.value.qh+Qf-zH.value.qh);
if(val+.3*zr<=qo)return;
val+=.3*zr*z9();
if(val<=qo)return;
int zQ=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zQ=r;break;}
if(zQ<num&&val<=top[zQ].qL)return;
zD mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qh+Qf,p.value.qf+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qx+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t];
if(zQ==num)num=min(num+1,Qj);
while(zQ&&top[zQ-1].qL<val){top[zQ]=top[zQ-1];zQ--;}
top[zQ]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qo=top[num-1].qL;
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
if(k)for(int v:outE[p.qG[k-1]]){
add(p.zQ[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
add(1+p.zQ[v],false);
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
int i=p.zQ[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
int i=p.zQ[u]+1;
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
if(za)enumerate(integral_constant<int,0>{});
else if(qe)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qV[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qL=p.v.q6()-p.tax-rent*(p.v.qh-zH.value.qh);
if(qL>max(zA,qW-.16/n)){zA=qL;branch=row.qG;zU=p.tax;}
}
if(qa.q6()>zy+1e-12)break;
qV.swap(QD);
}
}else
for(int t=0;t<Qw&&qy()<stop;t++){
zD qk{};
Sol qO;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zd=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zD QT{};
double bias=.019/n;
auto qP=[&](zD m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qz||ban[y][q]==qz)return;
double zz=qq[l][u]+qq[y][q]-qq[l][x]-qq[z][q];
if(b==c)zz+=qq[z][x]-qq[y][u];
else zz+=qq[z][r.qG[b]]+qq[r.qG[c-1]][x]-qq[y][r.qG[b]]-qq[r.qG[c-1]][u];
zx X=r.q4[b]-r.q4[a],Y=r.q4[c]-r.q4[b],Z=r.q4[d]-r.q4[c];
ze dc=zP(X,Y+Z)+zP(Y,Z);
ze qh=r.value.qh+dc;
if(qh>r.Qk)return;
double qm=zz-zm*(dc+3*(max(0LL,qh-qj)-max(0LL,r.value.qh-qj)));
if(qm<=zt)return;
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
double ql=qm+min(floorGap,weak)*credit+zr*z9();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zd){
third=qv;qv=zd;zd=ql;QT=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zo(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zd)return;
Qi[i]=Zd;zd=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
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
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qv+(close?0:zd-third)));
if(merit>high){
high=merit;qk=QT;qO=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zr);
}
}
};
++Zd;
int rad=narrow?17:close?7:zo(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zQ[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zQ[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qz;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qs[r.at(k-1)][r.at(k)];};
z1-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,qO);
z1+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.q6()>zy+1e-12){break;}
if(t>=1&&r.value.qh<=qj&&r.value.q6()-z1>zA&&r.value.q6()-z1>qW-.175/n){
zA=r.value.q6()-z1;zU=z1;branch=r.qG;
}
if(r.value.q6()<zy-1./n)break;
cut=qd;
}
if(!qe&&tries%87==0)zF(ans,r.qG,zo(2),stop);
if(n>45&&(za||qe||zN>25)&&tries%(qe?977:501)==19&&qy()+.044<stop){
auto diagonal=[&](){
zD pick{};Sol Zh;
double high=-.16/n;
int qU=zo(n-2);
for(int loop=0;loop<n-2;loop++){
int d=2+(loop+qU)%(n-2);
if(qy()>=stop)break;
int count=n-d,from[qu]={},qT[qu];
fill(qT,qT+count+1,count);
if(!qe){
int ok=0;
for(int i=0;i<count;i++){
if(i+d>Hi[qr[i]]||i<Lo[qr[i+d]])from[i+1]=i+1;
else ok++;
}
if(!ok)continue;
for(int y=0;y<n;y++)for(int u:pre[qr[y]]){
int x=zH.zQ[u];
int l=max(x+1,y-d+1),r=min(count,y);
for(int b=l;b<=r;b++)from[b]=max(from[b],x+1);
l=max(0,x-d+1);r=min(x,y-d);
for(int a=l;a<=r;a++)qT[a]=min(qT[a],y-d);
}
}
double qm[qu],bound[qu];
zx interval[qu];
for(int k=0;k<=count;k++){
int x=zH.at(k-1),y=zH.at(k),u=zH.at(k+d-1),v=zH.at(k+d);
qm[k]=w(x,v)+w(u,y)-w(x,y)-w(u,v);
interval[k]=zH.q4[k+d]-zH.q4[k];
if(k%12==0)bound[k/12]=qm[k];else bound[k/12]=max(bound[k/12],qm[k]);
}
int minLeft=0;
for(int b=1;b<=count;b++){
if(!qe&&(b-1+d>Hi[qr[b-1]]||b-1<Lo[qr[b-1+d]]))minLeft=b;
int l=max({from[b],minLeft,b-d+1,0});
for(int a=l;a<b;a++){
if(za&&a%12==0&&bound[a/12]+qm[b]<high-.002/n){a+=11;continue;}
if(qT[a]<b)continue;
ze dc=za?0:zP(interval[a],interval[b]);
double QU=qm[a]+qm[b]-zm*dc;
if(QU<high-.002/n||zH.value.qh+dc>qj)continue;
zD qO{a,b,a+d,b+d};Sol result;
double v=zH.test(qO,high,result);
if(v>high){high=v;pick=qO;Zh=result;}
}
}
}
if(pick.end){
zE qK=zH;qK.apply(pick,Zh);
double qq=zs(qK.qG),val=Zh.q6()-qq-rent*(Zh.qh-zH.value.qh);
if(val>zA){zA=val;branch=qK.qG;zU=qq;}
}
};
diagonal();
}
bool win=qa.q6()>zy+1e-12;
if(win){zN=0;q7=max(6,q7-2);}
else if(++zN%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zA>qW?2:.28);
if(win||zN>=340){
if(zN>=340||touched.size()>30)reset();
zN=0;qr=ans;zH=zE(ans);QC=zs(ans);qW=qa.q6()-QC;
}else if(zA+zU>zy-.86/n&&zA>qW+drift*log(z9())){
qr=move(branch);qW=zA;QC=zU;zH=zE(qr);
}
if(zN&&zN%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zo(n-1),u=qr[j-1],v=qr[j];
double s=(.04/n+loss(u,v))/(1+30*n*qs[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zs(qr);qW=zH.value.q6()-QC;
}
}
reset();
}
void search(){
if(QH()){Qn=true;return;}
const double hard=zL-.015;
double qg=min(hard,max(qy()+.75,zL*.35));
if(!qe) QB(min(hard*.2,qy()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qe)qg=hard-.02;
if(range>=n*95&&(qe||za))qg=min(qg,qy()+.61);
if(qa.qh>qj) rescue(hard);
if(qa.qh>qj||qy()>=qg)return;
QQ();
if(qe){
qS(matching(max(1.,Q+91000.*(n-1)),0.,0.,qg*.28));
if(za){
for(int t=0;t<3&&!Qn&&qy()<qg*.30;++t){
int denom=max(1,Q+qa.qf.qm);
qS(matching(denom,0.,0.,min(qg*.30,qy()+.29)));
if(Q+qa.qf.qm==denom)break;
}
}
}
if(Qn)return;
zE Zc(ans);
Zc.zZ(min(qg,qy()+.14),16);
if(za&&qe) zM(min(qg,qy()+.65));
int z4=0;
for(int u=0;u<n;++u) z4+=Hi[u]-Lo[u];
bool zA=!qe&&z4<75*n;
qF Qh=q8;
if(!qe&&z6.qh<qj-qj/200){
for(int q5=0;q5<4&&qy()<qg*.13;++q5){
qF qc=bundles(q5<2?q8:ans,.02+q5*.019,q5%2);
if(eval(qc).qh>qj)continue;
zE zv(qc);
qS(qc);
zv.zZ(min(qg,qy()+.023),5);
zF(ans,zv.qG,q5%2,min(qg,qy()+.012));
}
}
double QY=qa.q6();
int zN=0;
for(int qp=0;qy()<qg;++qp){
if(qa.q6()>QY+1e-8){QY=qa.q6();zN=0;}
else ++zN;
if(zN>=5&&qy()>.94&&(n<=68||z4<=9*n))break;
bool qZ=!za&&z6.qh>=qj-qj/200;
if(zA&&!qZ&&qy()<qg){
int w=qp%3==0?15:qp%3==1?10:22;
int Qj=min(qp%3==0?620:470,148000/n);
qF zv=Qp(ans,w,Qj,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qg,qy()+.50),true);
if(eval(zv).qh<=qj){
zE tune(zv);
tune.zZ(min(qg,qy()+.03),5);
}
}
if(!qe&&qy()<qg){
int w=qZ?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qg,qy()+(qZ?.25:.12)));
}
if(qZ&&!qe&&qy()<qg){
int qC=qp%3==0?14:qp%3==1?21:10;
int qA=min(520,106000/n);
Qp(qp%3==0?q8:ans,qC,qA,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qg,qy()+.49),true);
}
if(qp&&!qe){
double qb=min(qg,qy()+.035);
for(int k=0;k<3&&qy()<qb;++k) remix(ans,qb,qZ?10:2);
}
if(za&&qe&&qp) zM(min(qg,qy()+.15));
qF old=ans;
qF qc=ans;
if(qp%4==2&&(qZ||qe||qp>4)){
qF qv=(!qZ&&!qe)?
bundles(q8,.1,zo(2)):qY(q8,zo(2),.6+z9()*2.);
Sol v=eval(qv);
if(v.qh<=qj){
qS(qv);
qc=move(qv);
} else if(qZ) qc=q8;
}
if(qp&&qe&&qp%3==1){
qF qv=matching(max(1,Q+qa.qf.qm),za?0.:5.,.02*z9(),min(qg,qy()+.12));
if(eval(qv).qh<=qj){
qS(qv);
qc=move(qv);
}
}
zE work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!za&&!qZ) slice*=.62;
if(qZ) slice*=.83;
if(qZ&&!qe) slice*=.45;
if(zA&&!qZ) slice*=.68;
double reserve=qe?0.:.10;
Zb(work,min(qg-reserve,qy()+slice),qp);
if(!qe&&qy()<qg){
double qb=min(qg,qy()+.050);
zF(ans,work.qG,qp&1,qb);
zF(ans,Qh,!(qp&1),qb);
zF(ans,old,qp&1,qb);
Qh=work.qG;
}
if(qy()>=qg-reserve-.001&&reserve>0){
bandSearch(ans,4,qg);
break;
}
zE polish(ans);
polish.zZ(min(qg,qy()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qh<=qj)Zg(zL-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
