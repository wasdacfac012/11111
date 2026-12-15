#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zi = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qB = 501;
constexpr zi INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q2 = Clock::now();
double zK = 4.30;
double qA(){ return chrono::duration<double>(Clock::now()-Q2).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zb(int count){ return (uint64_t(rng())*count)>>32; }
double z5(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q1=0,size=0;
int qd(){
if(q1==size){
size=fread(buffer,1,sizeof buffer,stdin);
q1=0;
if(!size)return -1;
}
return buffer[q1++];
}
zi qV(bool QP=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zi value=0;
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
} zt;
struct Link{
int qr=0,zw=0;
Link operator+(Link b) const{ return{qr+b.qr,zw+b.zw}; }
Link operator-(Link b) const{ return{qr-b.qr,zw-b.zw}; }
};
struct zq{
zi zE=0,z1=0;
zq operator+(zq b) const{ return{zE+b.zE,z1+b.z1}; }
zq operator-(zq b) const{ return{zE-b.zE,z1-b.z1}; }
};
zi zP(zq a,zq b){ return b.zE*a.z1-a.zE*b.z1; }
int n,Q,Lo[qB],Hi[qB];
zi qk,zj;
double zn;
zq zy[qB];
Link zs[qB][qB];
qF pre[qB],z4[qB],topo;
bitset<qB> q5[qB],succs[qB];
bool qh=true,zr=true;
struct Sol{
zi qi=INF;
Link qe;
double q2() const{
return log(max(1e-100,double(Q+qe.qr))) - qi*zn - qe.zw*rho;
}
bool beats(const Sol& qx) const{
if(qi==INF)return false;
if(qi>qk||qx.qi>qk)return qi<qx.qi;
return q2()>qx.q2()+1e-13;
}
};
Sol qa,z8;
qF ans,q9;
bool readProblem(){
n=zt.qV();
if(n<1||n>=qB)return false;
zi Q6=zt.qV();
qk=zt.qV();
zn=1./qk;
for(int i=0;i<n;++i){
Q+=zt.qV(true);
zy[i]={zt.qV(),zt.qV()};
zj+=Q6*zy[i].z1+zt.qV()*zy[i].zE;
if(zP(zy[i],zy[0])) zr=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zs[i][j].qr=zt.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zs[i][j].zw=zt.qV(true);
int m=zt.qV();
qh=(m==0);
while (m--){
int u=zt.qV()-1,v=zt.qV()-1;
z4[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qS(n);
for(int u=0;u<n;++u){
Lo[u]=zt.qV()-1;
Hi[u]=zt.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qS[u]=pre[u].size();
if(!qS[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q5[u].count()));
for(int v:z4[u]){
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
Sol eval(const qF& qc){
if(int(qc.size())!=n)return{};
Sol value{zj,{}};
zi context=0;
bitset<qB> Qj;
int qU=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qi+=context*zy[u].z1;
context+=zy[u].zE;
value.qe=value.qe+zs[qU][u];
qU=u;
}
return value;
}
void qP(const qF& qc){
Sol v=eval(qc);
if(v.qi<z8.qi){
z8=v;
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
vector<int> qL(n),qy(n),q8(all+1);
vector<zi> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qL[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qy[i]|=1<<u;
}
for(int qu=1;qu<=all;++qu)
q8[qu]=q8[qu&(qu-1)]+zy[__builtin_ctz(qu)].zE;
tail[all]=0;
for(int qu=all-1;qu>=0;--qu){
for(int s=qy[__builtin_popcount(qu)]&~qu;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qL[u]&~qu))
tail[qu]=min(tail[qu],tail[qu|(1<<u)]+q8[qu]*zy[u].z1);
}
}
qF zD;
int qu=0;
for(int k=0;k<n;++k){
for(int s=qy[k]&~qu;s;s&=s-1){
int u=__builtin_ctz(s),qd=qu|(1<<u);
if(!(qL[u]&~qu)&&tail[qu]==tail[qd]+q8[qu]*zy[u].z1){
zD.push_back(u);
qu=qd;
break;
}
}
}
qP(zD);
if(n>11)return false;
zD.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z7,Sol cur,int qD)->void{
if((++calls&4095)==0&&qA()>zK*.55) done=false;
if(!done)return;
if(z7==all){
if(cur.beats(qa)) qP(zD);
return;
}
for(int s=qy[zD.size()]&~z7;s;s&=s-1){
int u=__builtin_ctz(s),qd=z7|(1<<u);
zi qi=cur.qi+q8[z7]*zy[u].z1;
if(qL[u]&~z7||qi+tail[qd]>qk)continue;
zD.push_back(u);
visit(visit,qd,{qi,cur.qe+zs[qD][u]},u);
zD.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zj,{}},n);
return done;
}
qF qX(const qF& hint,bool qg,double focus){
vector<int> Qd(n),rel(n),QI(n),qS(n),Qa(n);
for(int k=0;k<n;++k){
int u=hint[k];
Qa[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qd[u]=qg?n-1-Lo[u]:Hi[u];
++QI[Qd[u]];
qS[u]=(qg?z4[u]:pre[u]).size();
}
for(int i=0,ze=0;i<n;++i){
ze+=QI[i];
QI[i]=i+1-ze;
}
qF result;
int qU=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QI[bound]>0) ++bound;
int pick=-1;
double qj=-1e100;
for(int u=0;u<n;++u){
if(qS[u]||rel[u]>i||Qd[u]>bound)continue;
Link zS=qg?zs[u][qU]:zs[qU][u];
double bid=-double(Qa[u])/n;
if(focus>0)
bid+=focus*(n*(zS.qr/qn-rho*zS.zw)+.04*z5());
if(bid>qj){qj=bid;pick=u;}
}
if(pick<0)return{};
qS[pick]=-1;
for(int v:(qg?pre[pick]:z4[pick])) --qS[v];
for(int j=i+1;j<Qd[pick];++j) --QI[j];
result.push_back(pick);
qU=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qg=false){
qF qv(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qC)->bool{
for(int v:(qg?pre[u]:z4[u])) if(Qc[v]!=qC){
Qc[v]=qC;
if(qv[v]<0||self(self,qv[v],qC)){
qv[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qv;
}
qF contract(qF qv,bool qg,bool& unique){
vector<zq> size(zy,zy+n);
vector<qF> za(n);
for(int i=0;i<n;++i) za[i]={i};
qF qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!za[v].empty()){
zi zB=u<0?0:zP(size[u],size[v]);
if(u<0||(qg?zB>0:zB<0)){
u=v;
tie=false;
} else if(!zB) tie=true;
}
if(tie) unique=false;
auto& dest=qv[u]<0?qW:za[qv[u]];
dest.insert(dest.end(),za[u].begin(),za[u].end());
za[u].clear();
if(qv[u]>=0) size[qv[u]]=size[qv[u]]+size[u];
for(int& p:qv) if(p==u) p=qv[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qs(const qF& a,const qF& b,double zm,int Qw){
if(a.empty()||b.empty()||qA()>=zm)return;
const qF* zg[2]={&a,&b};
int Qk[qB],where[qB],qL[qB]={};
int count[2]={int(a.size()),int(b.size())};
zi zE[2][qB]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zg[s])[j];
Qk[u]=s;
where[u]=j;
zE[s][j+1]=zE[s][j]+zy[u].zE;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(Qk[u]!=Qk[p]) qL[u]=max(qL[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,ze=(count[0]+1)*stride;
struct Step{ zi qK; int u,to; };
struct Cell{
zi low=INF;
Step move[2];
int qS=0;
};
vector<Cell> grid(ze);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zL=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zg[s])[index],to=at+(s?1:stride);
if(zL<Lo[u]||zL>Hi[u]||qL[u]>zL-index||grid[to].low==INF)continue;
zi qs=zy[u].z1*(zE[0][i]+zE[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qS++]={qs,u,to};
}
for(int k=0;k<state.qS;++k) state.move[k].qK-=state.low;
}
}
if(grid[0].low==INF)return;
zi Qx=qk-zj-grid[0].low;
qF qc;
for(int at=0;at!=ze-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qK!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qx<0)return;
vector<array<double,2>> value(ze);
double zJ=1,low=1,high=0;
for(int it=0;it<Qw&&qA()<zm;++it){
double qn=max(1,Q+qa.qe.qr);
auto zS=[&](int u,int v){ return zs[u][v].qr/qn-zs[u][v].zw*rho; };
for(int at=ze-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qS;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qS ? -1e100:0.;
for(int h=0;h<zd.qS;++h)
future=max(future,zS(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qK*zn;
}
}
int qU=n;
zi qN=Qx;
qc.clear();
bool constrained=false;
for(int at=0;at!=ze-1;){
auto& cell=grid[at];
int k=0;
if(cell.qS==2){
k=value[at][1]+zS(qU,cell.move[1].u)>value[at][0]+zS(qU,cell.move[0].u);
if(cell.move[k].qK>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qK;
qU=x.u;
qc.push_back(qU);
at=x.to;
}
qP(qc);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qe.qr==qn)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zp,const qF& qd){
int a[3][qB],l[3]={},id[qB],at[qB],need[qB][3]={};
zi sum[3][qB]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zp[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zy[u].zE;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),z1=1;
for(int pass=0;pass<9&&qA()<zK*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qA()>zK*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zi t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qj=dp[z%M][i];qj=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zs[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qr/qn-e.zw*rho;
if(d>qj){qj=d;from[z][i]=j;}
}
qj-=(t-zy[u].zE)*zy[u].z1*zn*z1;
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
Sol r=eval(q);qP(q);
if(r.qi>qk){z1*=10;continue;}
if(z1>1)return false;
if(qn==Q+r.qe.qr)return true;
qn=max(1,Q+r.qe.qr);
}
return false;
}
double qM[2][qB],QU=1;
bool pr;
template<class F>void QC(F c,double Qy,int Qw,double qU){
double Q1[2][qB]={};
for(int h=0;h<Qw&&qA()<qU;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qj[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q1[1-a][j];
if(q<=qj[9])continue;
int k=9;
while(k&&q>qj[k-1])qj[k]=qj[k-1],k--;
qj[k]=q;
}
double v=qj[9];
for(int k=8;k>=0;k--)v+=(qj[k]-v)*Qy;
Q1[a][i]+=(v-Q1[a][i])*.76;
}
}
memcpy(qM,Q1,sizeof Q1);
}
void braid(qF zp,const qF& qd,int qq,double z1,double qb,bool rev,double Q4){
int m=zp.size();
if(m<2||m>96||qA()>=qb)return;
int nx[qB],id[qB],Qd[qB],Qq[qB],Qv[qB]={};
qF zg[96];
zq suf[qB];
for(int i=0;i<m;i++){
auto& l=zg[i];
for(int u=zp[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qU=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qU;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qq[u]=rev?n-1-Hi[u]:Lo[u];
zq a=zy[u];if(rev)swap(a.z1,a.zE);
suf[u]=suf[qU]+a;Qv[u]=Qv[qU]+1;qU=u;
}
}
static zi D[qB][qB],qK[qB][qB];
static double link[qB][qB];
double qn=max(1,Q+max(qa.qe.qr,60000*(n-1)));
zi zf=zj;
for(int i=0;i<m;i++)for(int u:zg[i]){
zf+=(suf[u].zE-suf[nx[u]].zE)*suf[nx[u]].z1;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q5[x])[y]||Qq[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zE-suf[nx[x]].zE)*suf[y].z1;
};
zi x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qK[u][v]=x-z;qK[v][u]=y-z;
}
zf+=D[zg[i][0]][zg[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zs[v][u]:zs[u][v];
link[u][v]=e.qr/qn-e.zw*rho;
}
if(m>=5&&m<=25){
QC([&](int i,int j){
return (rev?q5[j][i]:q5[i][j])||Qq[i]+1>Qd[j]||Qq[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qM[0][i]+qM[1][j]);
}
static double A[qB][qB],Z[qB][qB],P[qB][qB];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qK[x][y]*zn*n*z1;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q5[p])[q]||Qq[p]+1>Qd[q]||Qq[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qD,qU;zi qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qD,u;};
vector<Record> hist;hist.reserve(2*qq*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.QA[i]=zg[i][0];
vector<State> qH(1,first),zT;
int size=1;while(size<2*m*qq)size*=2;
vector<int> qC(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qq);
uint64_t QQ[qB],zx=67438199;
for(int i=0;i<n;i++){zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;QQ[i]=zx;}
double Zf=z1*zn;
double bias[qB];
for(int u=0;u<n;u++)bias[u]=log(Qv[u])*Q4/n;
for(int k=0;k<n;k++){
if(qA()>qb)return;
buf.clear();
for(int s=0;s<int(qH.size());s++){
const auto& p=qH[s];auto a=p.QA;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qh!=-1||Qd[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qq[u]>k)continue;
bool ok=true;
for(int v:(rev?z4[u]:pre[u]))if(Qv[a[id[v]]]>=Qv[v]){ok=false;break;}
if(!ok)continue;
zi c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qK[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qk?p.top.val+link[p.top.qU][u]:-1e90;
double y=p.alt.qs+c<=qk?p.alt.val+link[p.alt.qU][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zf+bias[u]-hold,q.qD,u,q.qs+c};
uint64_t key=p.key^QQ[u];
int h=key&(size-1);
while(qC[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qC[h]!=k){
qC[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qq){
nth_element(buf.begin(),buf.begin()+qq,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qq);
}
zT.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zT[j];
t=qH[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qD,e->qU});e->qD=hist.size()-1;
}
}
qH.swap(zT);
}
for(auto e:{qH[0].top,qH[0].alt})if(e.val>-1e80){
qF qc;
for(int k=e.qD;k>=0;k=hist[k].qD)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QL(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qX(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qk;
if(smallProblem())return true;
qF qv=cover();
qF qd(n,-1),zp;
for(int u=0;u<n;++u){
if(qv[u]<0) zp.push_back(u);
else qd[qv[u]]=u;
}
if(zp.size()==1)return qa.qi<=qk;
if(zp.size()==3&&weave(zp,qd))return true;
int z6=0;
for(int u=0;u<n;u++)z6+=Hi[u]-Lo[u];
if(zp.size()>=4&&int(zp.size())<=min(96,max(24,n/6))&&z6>60*n){
int m=zp.size();
int qq=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qA()<1.6;z++){
braid(zp,qd,z?qq:qq/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zp.size()==2){
qF zg[2];
for(int s=0;s<2;++s)
for(int u=zp[s];u>=0;u=qd[u]) zg[s].push_back(u);
Qs(zg[0],zg[1],min(zK*.65,qA()+.25),22);
}
if(zr)return false;
qF Qa(n);
for(int k=0;k<n;++k) Qa[topo[k]]=k;
for(int mode=0;mode<14&&qA()<zK*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qv;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z4[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?Qa[p]<Qa[old]:Qa[p]>Qa[old])) old=p;
}
}
bool unique=false;
qF qc=contract(forest,back,unique);
for(int i=0;i<n;++i) Qa[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qi==qk&&unique)return true;
if(v.qi>qk){
qP(qX(qc,back,0));
qP(qX(qc,!back,0));
}
if(qa.qi<=qk&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zP(zy[x],zy[y])>0;});
qP(qX(ql,false,0));
qP(qX(ql,true,0));
return false;
}
bool Qp=false;
qF matching(double qn,double z1,double noise,double qb,const vector<qF>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qF& qd){
qF qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q4) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q4){
Link e=zs[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zw-e.qr/qn;
continue;
}
double w=rho*zs[u][v].zw-zs[u][v].qr/qn;
if(u<n&&v<n){
if(q5[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z1*max(0LL,-zP(zy[u],zy[v]))*zn;
}
qs(u,v)=w+noise*z5()/n;
}
vector<int> zo(m,-1),qd(m,-1),qD(m);
vector<double> zk(m),qG(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QK,double zv=1e70)->bool{
fill(qG.begin(),qG.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QK,zH=-1;
double zU=0;
while (u!=-1){
double zf=u==QK?0:zU-qs(u,qd[u])+zk[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qs(u,j)-zk[j];
if(!forbidden[u*m+j]&&d<qG[j]){
qG[j]=d;
qD[j]=u;
}
if(v<0||qG[j]<qG[v]||(qG[j]==qG[v]&&zo[j]<0)) v=j;
}
if(v<0||qG[v]>1e60||qG[v]>zv+1e-12)return false;
zU=qG[v];
done[v]=1;
zH=v;
u=zo[v];
}
for(int j=0;j<m;++j) if(done[j]) zk[j]+=qG[j]-zU;
while (zH>=0){
u=qD[zH];
zo[zH]=u;
swap(qd[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qA()>=qb)return{};
if(!augment(row))return{};
}
if(zr&&z1==0&&noise==0&&qn==Q+qa.qe.qr){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zs[qc[i-1]][qc[i]];
internal+=rho*e.zw-e.qr/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int zA)->void{
if(qA()>=qb||zA>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qd[i]);
double Q3=log(qn)-1.+Q/qn-sum-z8.qi*zn;
if(Q3<=qa.q2()+1e-12)return;
vector<int> cycle;
bitset<qB> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> Qz;
for(int u=i;!Qj[u];u=qd[u]){
Qj.set(u);
++size;
if(!locked[qd[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qP(expand(qd));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qd,oldOwner=zo;
auto oldPotential=zk;
int QP=0;
for(int u:cycle){
if(qA()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zo[v]=-1;
forbidden[u*m+v]=1;
double zv=qs(u,v)-zk[v]+Q3-qa.q2();
if(augment(u,zv)) dfs(dfs,zA+1);
forbidden[u*m+v]=0;
qd=oldNext;
zo=oldOwner;
zk=oldPotential;
locked[v]=1;
++QP;
}
for(int k=0;k<QP;++k) locked[qd[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q4&&leafBound<=qa.q2()+1e-11)
Qp=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z9(m,-1);
int zl=0;
for(int i=0;i<m;++i) if(z9[i]<0){
for(int j=i;z9[j]<0;j=qd[j]) z9[j]=zl;
++zl;
}
priority_queue<Join> Q5;
auto qR=[&](int u,int v){
if(z9[u]==z9[v])return;
int x=qd[u],y=qd[v];
Q5.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qR(u,v);
while (zl>1){
if(qA()>=qb||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z9[u]==z9[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z9[v];
for(int& id:z9) if(id==old) id=z9[u];
swap(qd[u],qd[v]);
--zl;
for(int i=0;i<m;++i){ qR(u,i);qR(v,i); }
}
return expand(qd);
}
void zM(double qb){
if(n<12)return;
vector<double> Qa(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qA()<qb;++iter){
double qn=max(1,Q+qa.qe.qr);
int size=min(n-1,25+zb(min(n,120)));
int center=zb(n),pivot=ans[center];
auto zS=[&](int u,int v){return n*(zs[u][v].qr/qn-rho*zs[u][v].zw);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z5();
switch (iter%4){
case 0: z+=3.*zS(u,v);break;
case 1: z-=2.*max({zS(u,pivot),zS(pivot,u),zS(v,pivot),zS(pivot,v)});break;
case 2: z+=zS(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
Qa[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return Qa[a]<Qa[b];});
bitset<qB> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QR(1);
for(int i=0;i<n;++i){
if(split[i]) QR.emplace_back();
QR.back().push_back(ans[i]);
}
QR.push_back({n});
qP(matching(qn,0.,0.,min(qb,qA()+.014),QR));
}
}
struct Node{
zi zE,zZ;
int begin,end;
};
struct Edge{
int u,to;
zi qK;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qk&&upperLog<=qa.q2()+1e-11;
}
void zh(vector<Node>& q0,vector<Edge>& qe,double qb,bool qO=false,bool full=false){
auto QO=[&](const qF& zD,zi=INF){
if(qO) qP(qF(zD.rbegin(),zD.rend()));
else qP(zD);
};
int end=q0.size()-1;
q0[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qI=q0[i];
int qP=qI.begin;
for(int j=qI.begin;j<qI.end;++j){
Edge x=qe[j];
if(q0[x.to].zZ==INF)continue;
x.qK+=q0[x.to].zZ;
qI.zZ=min(qI.zZ,x.qK);
qe[qP++]=x;
}
qI.end=qP;
for(int j=qI.begin;j<qI.end;++j) qe[j].qK-=qI.zZ;
}
if(q0[0].zZ>=INF)return;
const zi Qm=qk-zj-q0[0].zZ;
qF qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qK) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QO(qc,qk-Qm);
if(Qm<0)return;
vector<zi> QJ(q0.size(),INF);
QJ[0]=0;
int z7=0;
for(int i=0;i<end;++i){
auto& qI=q0[i];
int begin=qI.begin;
qI.begin=z7;
if(QJ[i]<=Qm) for(int j=begin;j<qI.end;++j){
Edge x=qe[j];
zi qs=QJ[i]+x.qK;
if(qs>Qm)continue;
QJ[x.to]=min(QJ[x.to],qs);
qe[z7++]=x;
}
qI.end=z7;
}
qe.resize(z7);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zi lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qr);
auto zG=[&](int u,int v){
if(qO) swap(u,v);
return zs[u][v].qr/qn-rho*zs[u][v].zw;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qA()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qA()>=qb)return;
const auto& qI=q0[i];
for(int j=qI.begin;j<qI.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qj=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qj=max(qj,qe[p].value+zG(x.u,qe[p].u));
x.value=qj-lambda*zn*x.qK;
}
}
lambdaUsed=lambda;
int prevJob=n;
zi zR=0;
double qr=0;
for(int i=0;i!=end;){
const Node& qI=q0[i];
int Qo=qI.begin;
double qj=-1e80;
for(int p=qI.begin;p<qI.end;++p){
double d=qe[p].value+zG(prevJob,qe[p].u);
if(d>qj){qj=d;Qo=p;}
}
const auto& x=qe[Qo];
zR+=x.qK;
qr+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zi left=Qm;
qc.clear();
int qU=n;
for(int i=0;i!=end;){
const Node& qI=q0[i];
int Qo=-1;
double qj=-1e80;
for(int p=qI.begin;p<qI.end;++p){
double d=qe[p].value+zG(qU,qe[p].u);
if(d>qj&&qe[p].qK<=left){
qj=d;
Qo=p;
}
}
auto& x=qe[Qo];
qc.push_back(x.u);
left-=x.qK;
qU=x.u;
i=x.to;
}
QO(qc,qk-left);
if(full){
double bound=log(qn)-1.+Q/qn+qr
+zn*(double(Qm)-qk-lambda*zR+(lambda-1)*Qm);
upperLog=min(upperLog,bound);
if(settled())return;
if(zR<=Qm&&(lambda==1||zR==Qm) &&
qn!=max(1,Q+qa.qe.qr)&&pass<4){
qn=max(1,Q+qa.qe.qr);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zR>Qm){
lo=lambda; lowGain=qr; lowCost=zR;
} else{
hi=lambda; highGain=qr; highCost=zR;
if(lambda==1||zR==Qm)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qA()>=qb||Qm==0||qn<=1)return;
const double q1=log(qn)-1.+Q/qn-(qk-Qm)*zn;
double zH=qa.q2()-q1;
struct Label{ double zG; zi money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qI,int qD,zi cash,double qw)->void{
if((++calls&2047)==0&&(qA()>=qb||calls>=350000)){
stop=true;
return;
}
if(qI==end){
if(qw>zH+1e-12){
QO(qc);
zH=qa.q2()-q1;
}
return;
}
pair<double,int> Qb[64];
int count=0;
for(int p=q0[qI].begin;p<q0[qI].end;++p){
const Edge& x=qe[p];
if(x.qK>cash)continue;
double value=zG(qD,x.u)+x.value;
if(qw+value+(lambda-1)*cash*zn<=zH+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&Qb[j-1].first<value){
Qb[j]=Qb[j-1];
--j;
}
Qb[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=Qb[k].second;
const Edge& x=qe[p];
zi rest=cash-x.qK;
double zI=qw+zG(qD,x.u)-x.qK*zn;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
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
explore(explore,0,n,Qm,0.);
}
void QD(double qb){
using Set=bitset<qB>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qq=0;
for(int u=0;u<n;++u) qq+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qq);
}
if(peak>32&&n>20){
qF qv=cover();
if(count(qv.begin(),qv.end(),-1)>4)return;
}
struct Prefix{ Set z7; uint64_t key; };
uint64_t hashes[qB];
uint64_t zx=913187;
for(int u=0;u<n;++u){
zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;
hashes[u]=zx;
}
vector<Prefix> qH(1),zT;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qC(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qF qN;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QV=q0.size();
for(const auto& p:qH){
if((zf&255)==0&&(qA()>qb||qe.size()>680000||q0.size()>240000))return;
q0[zf].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z7[qN[j]]){
if(forced>=0){ forced=-2;break; }
forced=qN[j];
}
int branches=0;
if(forced!=-2) for(int u:qN){
if(forced>=0&&Hi[u]>k)break;
if(p.z7[u]||(q5[u]&~p.z7).any())continue;
if(++branches>30)return;
Set add=p.z7;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qC[h]==k&&zT[table[h]].z7!=add) h=(h+1)&65535;
if(qC[h]!=k){
if(zT.size()>=25000)return;
qC[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
q0.push_back({q0[zf].zE+zy[u].zE,INF,0,0});
}
qe.push_back({u,QV+table[h],q0[zf].zE*zy[u].z1,0});
}
q0[zf].end=int(qe.size());
++zf;
}
if(zT.empty())return;
qH.swap(zT);
}
if(qA()<qb&&qH.size()==1) zh(q0,qe,qb,false,true);
}
struct zQ{
int Q2,Q7,QN,end;
};
struct zO{
qF qJ;
int zL[qB];
zq q6[qB];
Sol value;
double qz=0;
zi Qm;
explicit zO(qF zD):qJ(move(zD)),value(eval(qJ)),Qm(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qJ[k];
zL[u]=k;
q6[k+1]=q6[k]+zy[u];
}
}
int at(int i) const{ return i>=0&&i<n?qJ[i]:n; }
bool Q9(zQ m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qJ[i];
if(i+d-b>Hi[u])return false;
for(int v:z4[u]) if(zL[v]>=b&&zL[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qJ[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zL[v]>=b&&zL[v]<c)return false;
}
int QS=(d-c)-(b-a);
if(QS>0){
for(int k=b;k<c;++k) if(k+QS>Hi[qJ[k]])return false;
} else if(QS<0){
for(int k=b;k<c;++k) if(k+QS<Lo[qJ[k]])return false;
}
return true;
}
double test(zQ m,double qo,Sol& qZ,bool QM=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qJ[a]]||a<Lo[qJ[c]]))return qo;
zi Qg=0;
if(!zr){
zq left=q6[b]-q6[a],middle=q6[c]-q6[b],right=q6[d]-q6[c];
Qg=zP(left,middle+right)+zP(middle,right);
}
zi qi=value.qi+Qg;
if(qi>Qm)return qo;
int QA=at(a-1),tail=at(d),x=qJ[a],y=qJ[b-1],u=qJ[c],v=qJ[d-1];
Link zB=zs[QA][u]+zs[y][tail]-zs[QA][x]-zs[v][tail];
if(b==c) zB=zB+zs[v][x]-zs[y][u];
else{
int f=qJ[b],l=qJ[c-1];
zB=zB+zs[v][f]+zs[l][x]-zs[y][f]-zs[l][u];
}
double charge=Qg*zn+rho*zB.zw;
if(qi>qk||value.qi>qk)
charge+=qz*zn*(max(0LL,qi-qk)-max(0LL,value.qi-qk));
int zf=Q+value.qe.qr;
double gainChange=0;
if(zB.qr){
if(zf>0&&zf+zB.qr>0){
double r=double(zB.qr)/zf;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zB.qr>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QM&&!Q9(m)))return qo;
qZ={qi,value.qe+zB};
return deltaScore;
}
void apply(zQ m,Sol qZ){
auto [a,b,c,d]=m;
auto begin=qJ.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qZ;
if(value.beats(qa)||value.qi<z8.qi) qP(qJ);
}
void z0(double qb,int sweeps){
Qm=max(qk,value.qi);
qz=value.qi>qk?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qA()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zb(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qA()>=qb)return;
double qo=1e-13;
Sol qZ;
zQ qj{};
auto consider=[&](zQ m){
Sol zI;
double d=test(m,qo,zI);
if(d>qo){
qo=d;
qj=m;
qZ=zI;
}
};
int lo=Lo[qJ[i]],hi=Hi[qJ[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qJ[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qJ[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qJ[j]]<=i) consider({i,end,j,j+len});
}
if(qj.end){
apply(qj,qZ);
Qm=max(qk,value.qi);
}
}
}
}
};
vector<int> outE[qB],inE[qB];
void QT(){
int z6=0;for(int i=0;i<n;i++)z6+=Hi[i]-Lo[i];
pr=z6>=70*n&&n>50&&qA()<1.14;
if(pr&&!zr&&qk>=z8.qi&&qk-z8.qi<=qk/82)
QU=clamp(.047*qk/(qk-z8.qi+.001*qk),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qk)qn=max(qn*.8,double(Q+qa.qe.qr));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zP(zy[i],zy[j])>0;});
int loc[qB];
zq cum[qB];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zy[s[i]];}
static float ql[qB][qB];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zs[i][j].zw-zs[i][j].qr/qn;
if(!zr){
zq p=zy[i]+zy[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zP(zy[s[k]],p)>0) l=k+1;
else h=k;
}
zi d=zP(zy[s[a]],cum[l]-cum[a+1])+zP(cum[b]-cum[l],zy[s[b]]);
if(loc[i]>loc[j])d+=zP(zy[j],zy[i]);
z+=d*zn*.95*QU;
}
ql[i][j]=z;
}
if(pr){
QC([&](int i,int j){
return q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any()?0.:-double(ql[i][j]);},zr?.34:.64,15,qA()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qM[0][i]+qM[1][j]);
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
zQ propose(const zO& qc){
int i=zb(n),j=0;
unsigned kind=zb(16);
if(kind<8){
int u=qc.qJ[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int Qa=min(zb(wanted.size()),zb(wanted.size()));
j=qc.zL[wanted[Qa]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zb(kind>=6?min(33,n):7);
if(zb(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zb(n);
else{
int qE=min(n,kind<11?13:49);
j=i+zb(2*qE+1)-qE;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z6=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zb(min(z6/2,8));
int right=zb(2)?left:1+zb(min(z6-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zb(min(z6-1,12));
int k=zb(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QY(zO& r,double temp){
int i=zb(n);
int len=1;
if(zb(3)) len+=zb(min(n-i,zb(3)?4:14));
int e=i+len;
const qF& qJ=r.qJ;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qJ[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zL[p]<i) lo=max(lo,r.zL[p]+1);
for(int s:z4[u]) if(r.zL[s]>=e) hi=min(hi,r.zL[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qJ[i],y=qJ[e-1];
const double slope=1./max(1,Q+r.value.qe.qr);
auto zS=[&](int a,int b){
return zs[a][b].qr*slope-zs[a][b].zw*rho;
};
auto insert=[&](int a,int b){
return zS(a,x)+zS(y,b)-zS(a,b);
};
zq load=r.q6[e]-r.q6[i];
double zc[qB];
zi spare=r.Qm-r.value.qi;
zc[i]=insert(r.at(i-1),r.at(e));
double qj=zc[i];
for(int j=i-1;j>=lo;--j){
int u=qJ[j];
if(Hi[u]<j+len){lo=j+1;break;}
zi qs=zP(r.q6[i]-r.q6[j],load);
zc[j]=qs<=spare?insert(r.at(j-1),u)-qs*zn:-1e80;
qj=max(qj,zc[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qJ[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zi qs=zP(load,r.q6[j+len]-r.q6[e]);
zc[j]=qs<=spare?insert(u,r.at(j+len))-qs*zn:-1e80;
qj=max(qj,zc[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zc[j]+9*temp>qj) sum+=exp((zc[j]-qj)/temp);
zc[j]=sum;
}
int j=lower_bound(zc+lo,zc+hi+1,z5()*sum)-zc;
if(j==i||j>hi)return;
zQ m=j<i?zQ{j,i,i,e}:zQ{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zF(qF a,qF b,bool qg,double qb){
if(a==b||qA()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qB],ib[qB];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qH(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qB]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qA()>=qb)return;
int q1=q0.size();
qd.clear();
for(auto Q8:qH){
int x=Q8.x,y=Q8.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zL=qg?n-1-k:k;
if(zL<Lo[u]||zL>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zq q7=zy[u];
if(qg) swap(q7.zE,q7.z1);
if(index[i]<q1){
index[i]=int(q0.size());
q0.push_back({q0[at].zE+q7.zE,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zE*q7.z1,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qd.empty())return;
qH.swap(qd);
}
zh(q0,qe,qb,qg);
}
void bridge(zO& r,double temp){
int k=zb(n),u=r.qJ[k];
bool qg=zb(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zb(adj.size()),zb(adj.size()))],j=r.zL[v];
if(qg) swap(k,j);
if(j==k+1)return;
zQ qj{};
Sol pick;
double zK=temp*log(z5());
auto qR=[&](zQ m){
Sol val;
double d=r.test(m,zK,val);
if(d>zK){zK=d;qj=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qJ[i]]-i);
if(Lo[r.qJ[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qJ[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qJ[i]])continue;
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
if(qj.end) r.apply(qj,pick);
}
void Zc(zO& qW,double qb,int qp){
double begin=qA();
if(qb<=begin)return;
bool qY=!zr&&z8.qi>=qk-qk/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zr&&qh) heat*=.48;
if(!zr&&qh&&!qp) heat=.094/n;
if(!qY&&!zr&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qW.qJ;
qW.Qm=qY&&qp%3!=0?qk+qk/500:qk;
for(;;){
double t=(qA()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zr?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qF qa=ans;
zF(qa,qW.qJ,qp&1,min(qb,qA()+.006));
zF(checkpoint,qW.qJ,!(qp&1),min(qb,qA()+.006));
checkpoint=qW.qJ;
nextJoin+=.16;
}
qW.qz=5+200*t*t*t;
if(t>.83&&qW.value.qi>qk) qW=zO(ans);
if(t>.83) qW.Qm=qk;
if(!qY&&!zr){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QY(qW,temp*.92);
}
for(int q7=0,ze=qY||zr?1024:448;q7<ze;++q7){
zQ move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zv=temp*log(z5());
if(qW.test(move,zv,qZ)>zv) qW.apply(move,qZ);
}
}
}
qF Qr(qF ref,int qE,int qq,bool qO,double z1,
double bias,double qb,bool zW=false){
using zN=uint64_t;
if(qA()>=qb||int(ref.size())!=n)return{};
if(qO) reverse(ref.begin(),ref.end());
int loc[qB],rel[qB],Qd[qB];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qE,qO?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qE,qO?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qr);
auto worth=[&](int u,int v){
const Link& e=qO?zs[v][u]:zs[u][v];
return n*(e.qr/qn-rho*e.zw);
};
double row[qB]={},col[qB]={};
for(int q7=0;q7<4&&bias>0;++q7){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qE-1);
int right=a==n?n:min(n,loc[a]+2*qE+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q7&1)?b:a,v=(q7&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qO?q5[v][u]:q5[u][v]))continue;
double z=worth(u,v)-((q7&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q7&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct QW{int u,qT;};
struct End{double qw;int u,qT;};
struct Group{zN qu;End qj,qx;};
vector<QW> history;
history.reserve(2*qq*n);
vector<Group> qm,qd;
const End empty{-1e80,n,-1};
qm.push_back({(zN(1)<<qE)-1,{0,n,-1},empty});
int size=1;
while (size<qq*(4*qE+8)) size*=2;
vector<int> QB(size,-1),qC(size,-1);
vector<zN> keys(size);
qd.reserve(qq*(qE+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zX;
int Qe=0;
if(zW){
q0.reserve(n*qq+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qq*4));
list.reserve(qq*(qE+2));
zX.resize(qq*(qE+2)+1);
}
const double Zf=(qO?-1.:1.)*n*z1*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qA()>=qb)return{};
int left=k-qE,right=min(n-1,k+qE);
zN need[64]={},zm[64]={},released=0;
zN full=(zN(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zN(1)<<p;
zm[max(0,Qd[u]-k)]|=zN(1)<<p;
for(int a:(qO?z4[u]:pre[u]))
if(loc[a]>=left) need[p]|=zN(1)<<(loc[a]-left);
}
for(int d=1;d<=qE;++d) zm[d]|=zm[d-1];
qd.clear();
list.clear();
for(const Group& g:qm){
zN z3=full&~g.qu;
zN qy=z3&released;
if(!(g.qu&1)) qy&=1;
for(int d=0;d<qE&&qy;++d){
zN Qn=z3&zm[d];
if(__builtin_popcountll(Qn)>=d+1){qy&=Qn;break;}
}
if(!qy)continue;
const double* a=&q4[g.qj.u*(n+1)];
const double* b=&q4[g.qx.u*(n+1)];
zq crossed;
while (qy){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zN bit=zN(1)<<p;
z3^=bit;
if(qy&bit){
qy^=bit;
if(!(need[p]&~g.qu)){
double s=g.qj.qw+a[u],t=g.qx.qw+b[u];
double value=max(s,t)-Zf*zP(crossed,zy[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qj.qT:g.qx.qT};
zN zd=(g.qu|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qC[h]==k&&qd[QB[h]].qu!=zd) h=(h+1)&(size-1);
if(qC[h]!=k){
qC[h]=k;
keys[h]=zd;
QB[h]=int(qd.size());
qd.push_back({zd,end,empty});
} else{
auto& e=qd[QB[h]];
if(end.qw>e.qj.qw){e.qx=e.qj;e.qj=end;}
else if(end.qw>e.qx.qw) e.qx=end;
}
if(zW) list.push_back({Qe+int(&g-qm.data()),u,QB[h]});
}
}
crossed=crossed+zy[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qq){
nth_element(qd.begin(),qd.begin()+qq,qd.end(),
[](const Group& a,const Group& b){return a.qj.qw>b.qj.qw;});
if(zW){
zN Qf=(zN(1)<<qE)-1;
for(int i=qq;i<int(qd.size());++i) if(qd[i].qu==Qf){
swap(qd[i],qd[qq-1]);
break;
}
}
qd.resize(qq);
}
if(zW){
int q1=q0.size();
q0.resize(q1+qd.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qd.size());++i){
zN key=qd[i].qu;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qC[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qC[h]!=k)return{};
zX[QB[h]]=q1+i;
}
int it=0;
for(int j=Qe;j<q1;++j){
Node& qI=q0[j];
qI.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.zd];
if(to<0)continue;
int u=x.u;
zq q7=zy[u];
if(qO) swap(q7.zE,q7.z1);
q0[to].zE=qI.zE+q7.zE;
qe.push_back({u,to,qI.zE*q7.z1,0});
}
qI.end=qe.size();
}
Qe=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.qT});
e.qT=int(history.size())-1;
};
save(g.qj);
if(g.qx.qw>-1e75) save(g.qx);
}
qm.swap(qd);
}
qF qc;
for(int i=qm[0].qj.qT;i>=0;i=history[i].qT) qc.push_back(history[i].u);
if(!qO) reverse(qc.begin(),qc.end());
qP(qc);
if(zW&&qA()<qb) zh(q0,qe,qb,qO);
return qc;
}
void bandSearch(qF zf,int w,double qb){
if(qA()>=qb||zf.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qB],qL[qB];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qA()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qu=0;
for(int p:pre[u]) if(where[p]>=left) qu|=1<<(where[p]-left);
qL[j-left]=qu;
}
int nextLayer=q0.size();
qd.clear();
unsigned qy=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qy|=1u<<(i-left);
}
for(int qu:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zi zE=q0[id].zE;
unsigned q3=(qu&1)?qy&~qu:qy&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qL[j]&~qu)continue;
int u=zf[left+j],zd=(qu|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=q0.size();
q0.push_back({zE+zy[u].zE,INF,0,0});
qd.push_back(zd);
}
qe.push_back({u,lookup[zd],zE*zy[u].z1,0});
}
q0[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(q0,qe,qb);
}
void remix(const qF& qc,double qb,int Qw){
qF zg[2];
int run=1+zb(6),Qk=0;
for(int u:qc){
if(!zb(run)) Qk^=1;
zg[Qk].push_back(u);
}
Qs(zg[0],zg[1],qb,Qw);
}
void rescue(double qb){
for(int k=0;k<90&&qA()<qb&&qa.qi>qk;++k){
bool back=k%2,unique;
auto& q0=back?pre:z4;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zb(i+1)]);
}
qF qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qi>qk) qP(qX(qc,back,0));
}
for(int it=0;qa.qi>qk&&qA()<qb;++it){
if(!q9.empty()){
zO work(q9);
work.z0(min(qb,qA()+.08),12);
if(qa.qi>qk) bandSearch(q9,4,qb);
if(qa.qi>qk&&qA()<qb)
Qr(q9,14+it%3*5,160,it%2,1e11,0.,min(qb,qA()+.25),true);
if(qa.qi<=qk)return;
for(int t=0;t<4&&qA()<qb;++t) remix(q9,qb,0);
}
if(qa.qi<=qk)return;
qF qv(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z4[u]:pre[u];
if(!q3.empty()) qv[u]=q3[zb(q3.size())];
}
qF qc=contract(qv,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qF qZ=qX(qc,dir,0);
qP(qZ);
if(qa.qi<=qk)return;
if(!qZ.empty()&&qA()<qb){
zO repair(qZ);
repair.z0(min(qb,qA()+.04),8);
}
}
}
}
qF bundles(const qF& Qf,double jitter,bool inverse){
struct Block{
qF qc;
int rel,Qd;
double center;
bitset<qB> in,qD,qd;
};
vector<Block> za(n);
int zo[qB],Qt[qB];
for(int k=0;k<n;++k){
int u=Qf[k];
zo[u]=u;
Qt[u]=k;
auto& b=za[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qD=q5[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qu=[&](int u,int v){
return n*(zs[u][v].qr/max(1.,Q+88000.*(n-1))-zs[u][v].zw*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qw=Qu(u,v);
double row=out[0]==v&&out.size()>1?Qu(u,out[1]):Qu(u,out[0]);
double col=in[0]==u&&in.size()>1?Qu(in[1],v):Qu(in[0],v);
double zB=qw-.5*(row+col);
double zJ=zB+.27*qw+jitter*(z5()-.5);
zJ-=.12*abs(Qt[u]-Qt[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zo[u],b=zo[v];
if(a==b)continue;
auto& x=za[a];auto& y=za[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qD&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qD|y.qD)&~all;
auto z4=(x.qd|y.qd)&~all;
if((pre&z4).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z4.count())});
if(lo>hi)continue;
for(int z:y.qc) zo[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qD=pre;x.qd=z4;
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
if(n<6||qA()>=stop)return;
double begin=qA();
int tries=0;
static int ban[qB][qB];
static int qC=0;
double denom=1./max(1,Q+qa.qe.qr);
double out[qB]={},in[qB]={};
auto w=[&](int u,int v){
Link z=zs[u][v];return z.qr*denom-z.zw*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qM[0][i];
in[i]=.095*in[i]+1.81*qM[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z6=0; for(int i=0;i<n;i++)z6+=Hi[i]-Lo[i];
bool narrow=z6<n*100;
double qn=heat/n;
int Qj[qB]={},Ze=0;
qF qm=ans;
double qD=qa.q2();
static float qs[qB][qB];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qt[qB][qB];
vector<pair<int,int>> touched;
auto ze=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qt[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qt[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qm[k-1],v=qm[k];
if(!qt[u][v])touched.push_back({u,v});
qt[u][v]+=.064/n;qs[u][v]=w(u,v)-qt[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zY=0,q8=6;
zO QH(ans);
double QE=0;
while(qA()<stop){
double rent=0;
if(QU>1){
qD=QH.value.q2()-QE;
rent=(QU-1)*zn*clamp(6.2*(stop-qA())/(stop-begin)-.54,0.,1.);
}
zO r=QH;
double z2=QE,zV=0;
qF branch;
double zC=-1e90;
double zz=qa.q2();
++tries;++qC;
int op=0;
double ticket=z5()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int zA=4+zb(q8);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zb(2);
double zu=qn*(.3+z5())*(1.25-.82*(qA()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zb(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zL[list[zb(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,zA);
cut=zb(n+1-l);
if(zb(2))cut+=l;
}
for(int z=op==1?2+zb(14):0;z>0;--z){
int k=1+zb(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qm=qk+qk/800;
r.qz=3;
if(n>=42&&tries%113==32&&qA()+.021<stop){
auto reorder=[&](){
using Mask=uint64_t;
int m=17+zb(16),zU=min(n,m*(2+zb(5)));
int L=clamp(cut-zb(zU),0,n-zU),R=L+zU;
int front[34],tail[34],low[34]={},high[34],zo[qB];
Mask need[34]={};
zq mass[34];
qF cuts={L,R};
bitset<qB> usedCut;usedCut[L]=usedCut[R]=1;
auto add=[&](int k){
if(k>L&&k<R&&!usedCut[k]&&int(cuts.size())<=m){
usedCut[k]=1;cuts.push_back(k);
}
};
add(cut);
for(int rep=0;rep<280&&int(cuts.size())<=m;rep++){
int qj=-1;double z=-1e90;
for(int j=0;j<6;j++){
int x=L+1+zb(zU-1);
if(usedCut[x])continue;
double q=loss(qm[x-1],qm[x])+.048/n*z5();
if(q>z)qj=x,z=q;
}
if(qj<0)continue;
add(qj);
if(zb(3)){
auto& a=outE[qm[qj-1]];
auto& b=inE[qm[qj]];
for(auto* list:{&a,&b})if(!list->empty()){
int j=zb(min(6,int(list->size())));
add(r.zL[(*list)[j]]+(list==&b));
}
}
}
if(int(cuts.size())!=m+1)return;
sort(cuts.begin(),cuts.end());
for(int i=0;i<m;i++){
int l=cuts[i],h=cuts[i+1];
front[i]=qm[l];tail[i]=qm[h-1];
high[i]=R-(h-l);low[i]=L;mass[i]=r.q6[h]-r.q6[l];
for(int j=l;j<h;j++){
int u=qm[j];zo[u]=i;
low[i]=max(low[i],Lo[u]+l-j);
high[i]=min(high[i],Hi[u]+l-j);
for(int v:pre[u])if(r.zL[v]>=L&&zo[v]!=i)need[i]|=Mask(1)<<zo[v];
}
}
double nextPay[34][34],QF[2][34]={};
int left=r.at(L-1),right=r.at(R);
for(int i=0;i<=m;i++)for(int j=0;j<=m;j++){
nextPay[i][j]=qs[i==m?left:tail[i]][j==m?right:front[j]];
}
for(int h=0;h<8;h++){
int Qk=h%2;
for(int x=0;x<=m;x++){
double first=-1.,second=-1.;
for(int y=0;y<=m;y++)if(x!=y){
int i=Qk?y:x,j=Qk?x:y;
if(i<m&&j<m){
int t=cuts[i+1]-cuts[i];
if(low[i]+t>high[j]||high[i]+t<low[j]||(need[i]>>j&1))continue;
}
if(i==m&&low[j]>L)continue;
if(j==m&&high[i]+cuts[i+1]-cuts[i]<R)continue;
double q=nextPay[i][j]-QF[1-Qk][y];
if(q>first)second=first,first=q;else second=max(second,q);
}
if(second<-0.5)second=first;
if(first>-.5)QF[Qk][x]+=.71*(.43*first+.57*second-QF[Qk][x]);
}
}
for(int i=0;i<=m;i++)for(int j=0;j<=m;j++)nextPay[i][j]-=.84*(QF[0][i]+QF[1][j]);
int qq=104+zb(160);
struct Label{double qw;int qU,qD;};
struct Row{Mask qu;int at;Label a,b;double merit;};
struct QW{int u,qD;};
Label nil{-1e90,m,-1};
vector<Row> qH={{0,L,{0,m,-1},nil,0}},buf;
vector<QW> history;
buf.reserve(qq*m);history.reserve(qq*m*2);
int size=1;while(size<m*qq*2)size*=2;
vector<int> QB(size),tag(size,-1);
Mask full=(Mask(1)<<m)-1;
for(int zA=0;zA<m;zA++){
if(qA()>=stop-.002)return;
buf.clear();
for(auto& row:qH){
zq qT;
Mask bits=full^row.qu;
while(bits){
int i=__builtin_ctzll(bits);bits&=bits-1;
zq before=qT;qT=qT+mass[i];
if(row.at<low[i]||row.at>high[i]||(need[i]&~row.qu))continue;
Mask key=row.qu|(Mask(1)<<i);
int j=(key*11400714819323198485ULL>>32)&(size-1);
while(tag[j]==zA&&buf[QB[j]].qu!=key)j=(j+1)&(size-1);
double a=row.a.qw+nextPay[row.a.qU][i],b=row.b.qw+nextPay[row.b.qU][i];
double value=max(a,b)-zP(before,mass[i])*zn*min(6.,QU);
if(key==full)value+=nextPay[i][m];
Label e{value,i,(a>=b?row.a:row.b).qD};
if(tag[j]!=zA){
tag[j]=zA;QB[j]=buf.size();
buf.push_back({key,row.at+cuts[i+1]-cuts[i],e,nil,value});
}else{
auto& v=buf[QB[j]];
if(value>v.a.qw)v.b=v.a,v.a=e,v.merit=value;
else if(value>v.b.qw)v.b=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qq){
Mask ref=(Mask(1)<<(zA+1))-1;
nth_element(buf.begin(),buf.begin()+qq,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
for(int i=qq;i<int(buf.size());i++)if(buf[i].qu==ref){swap(buf[i],buf[qq-1]);break;}
buf.resize(qq);
}
for(auto& q:buf)for(auto* z:{&q.a,&q.b})if(z->qw>-1e80){
history.push_back({z->qU,z->qD});z->qD=history.size()-1;
}
qH.swap(buf);
}
for(auto e:{qH[0].a,qH[0].b})if(e.qD>=0){
qF a=qm;int end=R;
for(int j=e.qD;j>=0;j=history[j].qD){
int i=history[j].u;
end-=cuts[i+1]-cuts[i];
copy(qm.begin()+cuts[i],qm.begin()+cuts[i+1],a.begin()+end);
}
Sol v=eval(a);
if(v.qi<=qk&&v.q2()-ze(a)>max(zC,qD-.08/n)){
qP(a);zC=v.q2()-ze(a);zV=ze(a);branch=move(a);
}
}
};
reorder();
}
if(QU>1||(!narrow&&zb(8))){
struct Zb{
zO r;
int Qn;
double qz;
};
struct Pick{
zQ m;Sol v;
int qd,who,u,vv;
double qw,tax;
};
vector<Zb> qH,QG;
qH.reserve(10);QG.reserve(10);
qH.push_back({QH,cut,QE});
double QZ=.81+.14*z5();
int Ql=4+zb(4);
static int Qc[qB][qB];
for(int z=0;z<min(zA,17)&&qA()<stop;z++){
Pick top[10];int num=0;
double qo=qD-.24/n;
for(int j=0;j<int(qH.size());j++){
auto& qI=qH[j];auto& p=qI.r;
int k=qI.Qn;
Qc[p.at(k-1)][p.at(k)]=qC;
double zf=p.value.q2()-qI.qz;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qJ[a]]||Lo[p.qJ[b]]>a)return;
int l=p.at(a-1),x=p.qJ[a],m=p.qJ[b-1],y=p.qJ[b],h=p.qJ[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qC)return;
zi Qg=mode==0?0:zP(p.q6[b]-p.q6[a],p.q6[d]-p.q6[b]);
if(mode&&p.value.qi+Qg>qk)return;
double q=zf+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qg*zn;
double val=q+QZ*loss(u,v)-rent*(p.value.qi+Qg-QH.value.qi);
if(val+.3*zu<=qo)return;
val+=.3*zu*z5();
if(val<=qo)return;
int zL=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zL=r;break;}
if(zL<num&&val<=top[zL].qw)return;
zQ mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qi+Qg,p.value.qe+zs[l][y]+zs[m][t]+zs[h][x]-zs[l][x]-zs[m][y]-zs[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qI.qz+qt[l][y]+qt[m][t]+qt[h][x]-qt[l][x]-qt[m][y]-qt[h][t];
if(zL==num)num=min(num+1,Ql);
while(zL&&top[zL-1].qw<val){top[zL]=top[zL-1];zL--;}
top[zL]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Ql)qo=top[num-1].qw;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qB> F,G;
F.set(k);G.set(k);
auto add=[&](int i,bool left){
if(i<0||i>n)return;
if(left&&!F[i])a[A++]=i,F.set(i);
if(!left&&!G[i])b[B++]=i,G.set(i);
};
int h=z?4:7;
for(int s=-h;s<=h;s++)add(k+s,true),add(k+s,false);
int l=A,r=B;
if(k)for(int v:outE[p.qJ[k-1]]){
add(p.zL[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qJ[k]]){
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
for(int u:outE[p.qJ[k-1]]){
int i=p.zL[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qJ[k]]){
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
if(zr)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QG.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QG.push_back({qH[p.who].r,p.qd,p.tax});
auto& row=QG.back().r;
row.apply(p.m,p.v);
double qw=p.v.q2()-p.tax-rent*(p.v.qi-QH.value.qi);
if(qw>max(zC,qD-.16/n)){zC=qw;branch=row.qJ;zV=p.tax;}
}
if(qa.q2()>zz+1e-12)break;
qH.swap(QG);
}
}else
for(int t=0;t<zA&&qA()<stop;t++){
zQ qj{};
Sol qZ;
double high=-1e9,zv=-(t?.62:.48)/n;
int qd=-1;
double qT=-1e9,qx=-1e9,third=-1e9;
Sol ins;int send=0;zQ QX{};
double bias=.019/n;
auto qR=[&](zQ m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qC||ban[y][q]==qC)return;
double zB=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zB+=qs[z][x]-qs[y][u];
else zB+=qs[z][r.qJ[b]]+qs[r.qJ[c-1]][x]-qs[y][r.qJ[b]]-qs[r.qJ[c-1]][u];
zq X=r.q6[b]-r.q6[a],Y=r.q6[c]-r.q6[b],Z=r.q6[d]-r.q6[c];
zi dc=zP(X,Y+Z)+zP(Y,Z);
zi qi=r.value.qi+dc;
if(qi>r.Qm)return;
double qr=zB-zn*(dc+3*(max(0LL,qi-qk)-max(0LL,r.value.qi-qk)));
if(qr<=zv)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qC)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qJ[b]]==qC||ban[r.qJ[c-1]][x]==qC)return;
check(z,r.qJ[b],a+d-c);check(r.qJ[c-1],x,a+d-b);
}
double ql=qr+min(floorGap,weak)*credit+zu*z5();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>qT){
third=qx;qx=qT;qT=ql;QX=m;ins=v;send=carry;
}else if(ql>qx){third=qx;qx=ql;}
else third=ql;
};
const int H=close?2:zb(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Ze)return;
Qj[i]=Ze;qT=qx=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qJ[a],y=r.qJ[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qJ[b+k-1]]>a+k-1)break;
qR({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qJ[a-k]]<b-k)break;
qR({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qJ[a+k]]>a)continue;
qR({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qJ[b-k-1]]<b-1)continue;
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
if(qT>-1e8){
double merit=qT+min(bias,.23*(qT-qx+(close?0:qT-third)));
if(merit>high){
high=merit;qj=QX;qZ=ins;qd=send;
zv=max(zv,high-bias-floorGap*credit-zu);
}
}
};
++Ze;
int rad=narrow?17:close?7:zb(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qJ[cut-1]]){scan(r.zL[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qJ[cut]]){scan(r.zL[v]+1);if(!--cnt)break;}}
if(!qj.end)break;
for(int k:{qj.Q2,qj.Q7,qj.QN,qj.end})ban[r.at(k-1)][r.at(k)]=qC;
auto [a,b,c,d]=qj;
auto qz=[&](int k){return qt[r.at(k-1)][r.at(k)];};
z2-=qz(a)+qz(b)+qz(d)+(b==c?0:qz(c));
r.apply(qj,qZ);
z2+=qz(a)+qz(a+d-c)+qz(d)+(b==c?0:qz(a+d-b));
if(qa.q2()>zz+1e-12){break;}
if(t>=1&&r.value.qi<=qk&&r.value.q2()-z2>zC&&r.value.q2()-z2>qD-.175/n){
zC=r.value.q2()-z2;zV=z2;branch=r.qJ;
}
if(r.value.q2()<zz-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zF(ans,r.qJ,zb(2),stop);
bool win=qa.q2()>zz+1e-12;
if(win){zY=0;q8=max(6,q8-2);}
else if(++zY%84==0)q8=min(19,q8+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zC>qD?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qm=ans;QH=zO(ans);QE=ze(ans);qD=qa.q2()-QE;
}else if(zC+zV>zz-.86/n&&zC>qD+drift*log(z5())){
qm=move(branch);qD=zC;QE=zV;QH=zO(qm);
}
if(zY&&zY%21==0){
for(int z=0;z<1+q8/7;z++){
int k=1;double qj=-1e9;
for(int x=0;x<25;x++){
int j=1+zb(n-1),u=qm[j-1],v=qm[j];
double s=(.04/n+loss(u,v))/(1+30*n*qt[u][v]);
if(s>qj){qj=s;k=j;}
}
bump(k);
}
QE=ze(qm);qD=QH.value.q2()-QE;
}
}
reset();
}
void search(){
if(QL()){Qp=true;return;}
const double hard=zK-.015;
double qf=min(hard,max(qA()+.75,zK*.35));
if(!qh) QD(min(hard*.2,qA()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zr))qf=min(qf,qA()+.61);
if(qa.qi>qk) rescue(hard);
if(qa.qi>qk||qA()>=qf)return;
QT();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zr){
for(int t=0;t<3&&!Qp&&qA()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qr);
qP(matching(denom,0.,0.,min(qf*.30,qA()+.29)));
if(Q+qa.qe.qr==denom)break;
}
}
}
if(Qp)return;
zO Zd(ans);
Zd.z0(min(qf,qA()+.14),16);
if(zr&&qh) zM(min(qf,qA()+.65));
int z6=0;
for(int u=0;u<n;++u) z6+=Hi[u]-Lo[u];
bool zC=!qh&&z6<75*n;
qF Qi=q9;
if(!qh&&z8.qi<qk-qk/200){
for(int q7=0;q7<4&&qA()<qf*.13;++q7){
qF qc=bundles(q7<2?q9:ans,.02+q7*.019,q7%2);
if(eval(qc).qi>qk)continue;
zO zx(qc);
qP(qc);
zx.z0(min(qf,qA()+.023),5);
zF(ans,zx.qJ,q7%2,min(qf,qA()+.012));
}
}
double Q0=qa.q2();
int zY=0;
for(int qp=0;qA()<qf;++qp){
if(qa.q2()>Q0+1e-8){Q0=qa.q2();zY=0;}
else ++zY;
if(zY>=5&&qA()>.94&&(n<=68||z6<=9*n))break;
bool qY=!zr&&z8.qi>=qk-qk/200;
if(zC&&!qY&&qA()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Ql=min(qp%3==0?620:470,148000/n);
qF zx=Qr(ans,w,Ql,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qA()+.50),true);
if(eval(zx).qi<=qk){
zO tune(zx);
tune.z0(min(qf,qA()+.03),5);
}
}
if(!qh&&qA()<qf){
int w=qY?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qA()+(qY?.25:.12)));
}
if(qY&&!qh&&qA()<qf){
int qE=qp%3==0?14:qp%3==1?21:10;
int qq=min(520,106000/n);
Qr(qp%3==0?q9:ans,qE,qq,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qA()+.49),true);
}
if(qp&&!qh){
double qb=min(qf,qA()+.035);
for(int k=0;k<3&&qA()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zr&&qh&&qp) zM(min(qf,qA()+.15));
qF old=ans;
qF qc=ans;
if(qp%4==2&&(qY||qh||qp>4)){
qF qx=(!qY&&!qh)?
bundles(q9,.1,zb(2)):qX(q9,zb(2),.6+z5()*2.);
Sol v=eval(qx);
if(v.qi<=qk){
qP(qx);
qc=move(qx);
} else if(qY) qc=q9;
}
if(qp&&qh&&qp%3==1){
qF qx=matching(max(1,Q+qa.qe.qr),zr?0.:5.,.02*z5(),min(qf,qA()+.12));
if(eval(qx).qi<=qk){
qP(qx);
qc=move(qx);
}
}
zO work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zr&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zC&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qf-reserve,qA()+slice),qp);
if(!qh&&qA()<qf){
double qb=min(qf,qA()+.050);
zF(ans,work.qJ,qp&1,qb);
zF(ans,Qi,!(qp&1),qb);
zF(ans,old,qp&1,qb);
Qi=work.qJ;
}
if(qA()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zO polish(ans);
polish.z0(min(qf,qA()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qp&&!settled()&&qa.qi<=qk)Zg(zK-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
