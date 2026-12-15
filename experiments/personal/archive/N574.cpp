#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qB = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qx = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zI = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zo(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q1=0,size=0;
int qb(){
if(q1==size){
size=fread(buffer,1,sizeof buffer,stdin);
q1=0;
if(!size)return -1;
}
return buffer[q1++];
}
zg qU(bool QM=false){
int c=qb();
while (c>=0&&c<=' ') c=qb();
zg value=0;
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
} zq;
struct Link{
int qr=0,zv=0;
Link operator+(Link b) const{ return{qr+b.qr,zv+b.zv}; }
Link operator-(Link b) const{ return{qr-b.qr,zv-b.zv}; }
};
struct zs{
zg zC=0,zZ=0;
zs operator+(zs b) const{ return{zC+b.zC,zZ+b.zZ}; }
zs operator-(zs b) const{ return{zC-b.zC,zZ-b.zZ}; }
};
zg zM(zs a,zs b){ return b.zC*a.zZ-a.zC*b.zZ; }
int n,Q,Lo[qx],Hi[qx];
zg qj,zh;
double zl;
zs zx[qx];
Link zp[qx][qx];
qB pre[qx],z2[qx],topo;
bitset<qx> q4[qx],succs[qx];
bool qh=true,zn=true;
struct Sol{
zg qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qr))) - qi*zl - qe.zv*rho;
}
bool beats(const Sol& qw) const{
if(qi==INF)return false;
if(qi>qj||qw.qi>qj)return qi<qw.qi;
return za()>qw.za()+1e-13;
}
};
Sol qa,z5;
qB ans,q7;
bool readProblem(){
n=zq.qU();
if(n<1||n>=qx)return false;
zg Q5=zq.qU();
qj=zq.qU();
zl=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qU(true);
zx[i]={zq.qU(),zq.qU()};
zh+=Q5*zx[i].zZ+zq.qU()*zx[i].zC;
if(zM(zx[i],zx[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qr=zq.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zv=zq.qU(true);
int m=zq.qU();
qh=(m==0);
while (m--){
int u=zq.qU()-1,v=zq.qU()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qS(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qU()-1;
Hi[u]=zq.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qS[u]=pre[u].size();
if(!qS[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q4[u].count()));
for(int v:z2[u]){
q4[v]|=q4[u];
q4[v].set(u);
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
Sol eval(const qB& qc){
if(int(qc.size())!=n)return{};
Sol value{zh,{}};
zg context=0;
bitset<qx> Qi;
int qT=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qi+=context*zx[u].zZ;
context+=zx[u].zC;
value.qe=value.qe+zp[qT][u];
qT=u;
}
return value;
}
void qP(const qB& qc){
Sol v=eval(qc);
if(v.qi<z5.qi){
z5=v;
q7=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qs(n),q6(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qs[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q6[qC]=q6[qC&(qC-1)]+zx[__builtin_ctz(qC)].zC;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qs[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q6[qC]*zx[u].zZ);
}
}
qB zA;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qs[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qb=qC|(1<<u);
if(!(qK[u]&~qC)&&tail[qC]==tail[qb]+q6[qC]*zx[u].zZ){
zA.push_back(u);
qC=qb;
break;
}
}
}
qP(zA);
if(n>11)return false;
zA.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qG)->void{
if((++calls&4095)==0&&qz()>zI*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qP(zA);
return;
}
for(int s=qs[zA.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qb=z4|(1<<u);
zg qi=cur.qi+q6[z4]*zx[u].zZ;
if(qK[u]&~z4||qi+tail[qb]>qj)continue;
zA.push_back(u);
visit(visit,qb,{qi,cur.qe+zp[qG][u]},u);
zA.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qB qX(const qB& hint,bool qg,double focus){
vector<int> z6(n),rel(n),Qb(n),qS(n),zu(n);
for(int k=0;k<n;++k){
int u=hint[k];
zu[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
z6[u]=qg?n-1-Lo[u]:Hi[u];
++Qb[z6[u]];
qS[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zB=0;i<n;++i){
zB+=Qb[i];
Qb[i]=i+1-zB;
}
qB result;
int qT=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&Qb[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qS[u]||rel[u]>i||z6[u]>bound)continue;
Link zQ=qg?zp[u][qT]:zp[qT][u];
double bid=-double(zu[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qr/qn-rho*zQ.zv)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qS[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qS[v];
for(int j=i+1;j<z6[pick];++j) --Qb[j];
result.push_back(pick);
qT=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qB cover(bool qg=false){
qB qo(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qc[v]!=qA){
Qc[v]=qA;
if(qo[v]<0||self(self,qo[v],qA)){
qo[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qo;
}
qB contract(qB qo,bool qg,bool& unique){
vector<zs> size(zx,zx+n);
vector<qB> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qB qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
zg zz=u<0?0:zM(size[u],size[v]);
if(u<0||(qg?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qo[u]<0?qW:q8[qo[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qo[u]>=0) size[qo[u]]=size[qo[u]]+size[u];
for(int& p:qo) if(p==u) p=qo[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qq(const qB& a,const qB& b,double zk,int Qu){
if(a.empty()||b.empty()||qz()>=zk)return;
const qB* ze[2]={&a,&b};
int QS[qx],where[qx],qK[qx]={};
int count[2]={int(a.size()),int(b.size())};
zg zC[2][qx]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QS[u]=s;
where[u]=j;
zC[s][j+1]=zC[s][j]+zx[u].zC;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zB=(count[0]+1)*stride;
struct Step{ zg qJ; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qS=0;
};
vector<Cell> grid(zB);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zN=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*ze[s])[index],to=at+(s?1:stride);
if(zN<Lo[u]||zN>Hi[u]||qK[u]>zN-index||grid[to].low==INF)continue;
zg qu=zx[u].zZ*(zC[0][i]+zC[1][j])+grid[to].low;
state.low=min(state.low,qu);
state.move[state.qS++]={qu,u,to};
}
for(int k=0;k<state.qS;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qw=qj-zh-grid[0].low;
qB qc;
for(int at=0;at!=zB-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qw<0)return;
vector<array<double,2>> value(zB);
double zH=1,low=1,high=0;
for(int it=0;it<Qu&&qz()<zk;++it){
double qn=max(1,Q+qa.qe.qr);
auto zQ=[&](int u,int v){ return zp[u][v].qr/qn-zp[u][v].zv*rho; };
for(int at=zB-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qS;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qS ? -1e100:0.;
for(int h=0;h<zb.qS;++h)
future=max(future,zQ(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qJ*zl;
}
}
int qT=n;
zg qN=Qw;
qc.clear();
bool constrained=false;
for(int at=0;at!=zB-1;){
auto& cell=grid[at];
int k=0;
if(cell.qS==2){
k=value[at][1]+zQ(qT,cell.move[1].u)>value[at][0]+zQ(qT,cell.move[0].u);
if(cell.move[k].qJ>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qJ;
qT=x.u;
qc.push_back(qT);
at=x.to;
}
qP(qc);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qr==qn)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qB zm,const qB& qb){
int a[3][qx],l[3]={},id[qx],at[qx],need[qx][3]={};
zg sum[3][qx]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zm[j];u>=0;u=qb[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zx[u].zC;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zZ=1;
for(int pass=0;pass<9&&qz()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zI*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zg t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qr/qn-e.zv*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zx[u].zC)*zx[u].zZ*zl*zZ;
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
Sol r=eval(q);qP(q);
if(r.qi>qj){zZ*=10;continue;}
if(zZ>1)return false;
if(qn==Q+r.qe.qr)return true;
qn=max(1,Q+r.qe.qr);
}
return false;
}
double qL[2][qx],QR=1;
bool pr;
template<class F>void QB(F c,double Qy,int Qu,double qT){
double QZ[2][qx]={};
for(int h=0;h<Qu&&qz()<qT;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qy;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qL,QZ,sizeof QZ);
}
void braid(qB zm,const qB& qb,int qv,double zZ,double qd,bool rev,double Q3){
int m=zm.size();
if(m<2||m>96||qz()>=qd)return;
int nx[qx],id[qx],z6[qx],Qo[qx],Qt[qx]={};
qB ze[96];
zs suf[qx];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zm[i];u>=0;u=qb[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qT=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qT;id[u]=i;
z6[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zs a=zx[u];if(rev)swap(a.zZ,a.zC);
suf[u]=suf[qT]+a;Qt[u]=Qt[qT]+1;qT=u;
}
}
static zg D[qx][qx],qJ[qx][qx];
static double link[qx][qx];
double qn=max(1,Q+max(qa.qe.qr,60000*(n-1)));
zg zd=zh;
for(int i=0;i<m;i++)for(int u:ze[i]){
zd+=(suf[u].zC-suf[nx[u]].zC)*suf[nx[u]].zZ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q4[x])[y]||Qo[x]>=z6[y])return INF;
return D[nx[x]][y]+(suf[x].zC-suf[nx[x]].zC)*suf[y].zZ;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zd+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qr/qn-e.zv*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q4[j][i]:q4[i][j])||Qo[i]+1>z6[j]||Qo[j]>z6[i]+1?0.:link[i][j];},.175,6,qd);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qx][qx],Z[qx][qx],P[qx][qx];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zl*n*zZ;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q4[p])[q]||Qo[p]+1>z6[q]||Qo[q]>z6[p]+1)return -1e7;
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
struct End{double val;int qG,qT;zg qu;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qG,u;};
vector<Record> hist;hist.reserve(2*qv*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.QA[i]=ze[i][0];
vector<State> qH(1,first),zR;
int size=1;while(size<2*m*qv)size*=2;
vector<int> qA(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qv);
uint64_t QN[qx],zw=67438199;
for(int i=0;i<n;i++){zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;QN[i]=zw;}
double Ze=zZ*zl;
double bias[qx];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q3/n;
for(int k=0;k<n;k++){
if(qz()>qd)return;
buf.clear();
for(int s=0;s<int(qH.size());s++){
const auto& p=qH[s];auto a=p.QA;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z6[a[i]]<=k){
if(Qg!=-1||z6[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qu+c<=qj?p.top.val+link[p.top.qT][u]:-1e90;
double y=p.alt.qu+c<=qj?p.alt.val+link[p.alt.qT][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qG,u,q.qu+c};
uint64_t key=p.key^QN[u];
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
if(int(buf.size())>qv){
nth_element(buf.begin(),buf.begin()+qv,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qv);
}
zR.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zR[j];
t=qH[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qG,e->qT});e->qG=hist.size()-1;
}
}
qH.swap(zR);
}
for(auto e:{qH[0].top,qH[0].alt})if(e.val>-1e80){
qB qc;
for(int k=e.qG;k>=0;k=hist[k].qG)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QH(){
qB ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qX(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qB qo=cover();
qB qb(n,-1),zm;
for(int u=0;u<n;++u){
if(qo[u]<0) zm.push_back(u);
else qb[qo[u]]=u;
}
if(zm.size()==1)return qa.qi<=qj;
if(zm.size()==3&&weave(zm,qb))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zm.size();
int qv=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zm,qb,z?qv:qv/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qB ze[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qb[u]) ze[s].push_back(u);
Qq(ze[0],ze[1],min(zI*.65,qz()+.25),22);
}
if(zn)return false;
qB zu(n);
for(int k=0;k<n;++k) zu[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zI*.25;++mode){
bool back=mode%2;
qB forest(n,-1);
if(mode==0) forest=qo;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z2[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?zu[p]<zu[old]:zu[p]>zu[old])) old=p;
}
}
bool unique=false;
qB qc=contract(forest,back,unique);
for(int i=0;i<n;++i) zu[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qP(qX(qc,back,0));
qP(qX(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zM(zx[x],zx[y])>0;});
qP(qX(ql,false,0));
qP(qX(ql,true,0));
return false;
}
bool Qn=false;
qB matching(double qn,double zZ,double noise,double qd,const vector<qB>& pieces={}){
const bool q3=!pieces.empty();
int m=q3?int(pieces.size()):n+1;
auto expand=[&](const qB& qb){
qB qc;
qc.reserve(n);
for(int u=qb[m-1];u!=m-1;u=qb[u]){
if(!q3) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qu=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qu(u,v)=1e10;continue;}
if(q3){
Link e=zp[pieces[u].back()][pieces[v].front()];
qu(u,v)=rho*e.zv-e.qr/qn;
continue;
}
double w=rho*zp[u][v].zv-zp[u][v].qr/qn;
if(u<n&&v<n){
if(q4[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zZ*max(0LL,-zM(zx[u],zx[v]))*zl;
}
qu(u,v)=w+noise*z8()/n;
}
vector<int> zU(m,-1),qb(m,-1),qG(m);
vector<double> zi(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zt=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zF=-1;
double QJ=0;
while (u!=-1){
double zd=u==QG?0:QJ-qu(u,qb[u])+zi[qb[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qu(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qG[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zU[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zt+1e-12)return false;
QJ=qE[v];
done[v]=1;
zF=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qE[j]-QJ;
while (zF>=0){
u=qG[zF];
zU[zF]=u;
swap(qb[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qd)return{};
if(!augment(row))return{};
}
if(zn&&zZ==0&&noise==0&&qn==Q+qa.qe.qr){
double internal=0;
if(q3) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zv-e.qr/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qx)->void{
if(qz()>=qd||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qu(i,qb[i]);
double Q2=log(qn)-1.+Q/qn-sum-z5.qi*zl;
if(Q2<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qx> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qz;
for(int u=i;!Qi[u];u=qb[u]){
Qi.set(u);
++size;
if(!locked[qb[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qP(expand(qb));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qb,oldOwner=zU;
auto oldPotential=zi;
int QM=0;
for(int u:cycle){
if(qz()>=qd||explored>40000){complete=false;break;}
int v=qb[u];
qb[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zt=qu(u,v)-zi[v]+Q2-qa.za();
if(augment(u,zt)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qb=oldNext;
zU=oldOwner;
zi=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qb[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q3&&leafBound<=qa.za()+1e-11)
Qn=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z7(m,-1);
int zj=0;
for(int i=0;i<m;++i) if(z7[i]<0){
for(int j=i;z7[j]<0;j=qb[j]) z7[j]=zj;
++zj;
}
priority_queue<Join> Q4;
auto qR=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qb[u],y=qb[v];
Q4.push({qu(u,y)+qu(v,x)-qu(u,x)-qu(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qR(u,v);
while (zj>1){
if(qz()>=qd||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z7[u]==z7[v]||qb[u]!=x||qb[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qb[u],qb[v]);
--zj;
for(int i=0;i<m;++i){ qR(u,i);qR(v,i); }
}
return expand(qb);
}
void zJ(double qd){
if(n<12)return;
vector<double> zu(n);
qB cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qd;++iter){
double qn=max(1,Q+qa.qe.qr);
int size=min(n-1,25+zo(min(n,120)));
int center=zo(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zp[u][v].qr/qn-rho*zp[u][v].zv);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z8();
switch (iter%4){
case 0: z+=3.*zQ(u,v);break;
case 1: z-=2.*max({zQ(u,pivot),zQ(pivot,u),zQ(v,pivot),zQ(pivot,v)});break;
case 2: z+=zQ(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
zu[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return zu[a]<zu[b];});
bitset<qx> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qB> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qP(matching(qn,0.,0.,min(qd,qz()+.014),QO));
}
}
struct Node{
zg zC,zX;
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
return qa.qi<=qj&&upperLog<=qa.za()+1e-11;
}
void zf(vector<Node>& q0,vector<Edge>& qe,double qd,bool qO=false,bool full=false){
auto QL=[&](const qB& zA,zg=INF){
if(qO) qP(qB(zA.rbegin(),zA.rend()));
else qP(zA);
};
int end=q0.size()-1;
q0[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qF=q0[i];
int qP=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(q0[x.to].zX==INF)continue;
x.qJ+=q0[x.to].zX;
qF.zX=min(qF.zX,x.qJ);
qe[qP++]=x;
}
qF.end=qP;
for(int j=qF.begin;j<qF.end;++j) qe[j].qJ-=qF.zX;
}
if(q0[0].zX>=INF)return;
const zg Qk=qj-zh-q0[0].zX;
qB qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qJ) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qk);
if(Qk<0)return;
vector<zg> QF(q0.size(),INF);
QF[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qF=q0[i];
int begin=qF.begin;
qF.begin=z4;
if(QF[i]<=Qk) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zg qu=QF[i]+x.qJ;
if(qu>Qk)continue;
QF[x.to]=min(QF[x.to],qu);
qe[z4++]=x;
}
qF.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qr);
auto zE=[&](int u,int v){
if(qO) swap(u,v);
return zp[u][v].qr/qn-rho*zp[u][v].zv;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qd;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qd)return;
const auto& qF=q0[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zE(x.u,qe[p].u));
x.value=qk-lambda*zl*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zP=0;
double qr=0;
for(int i=0;i!=end;){
const Node& qF=q0[i];
int Qm=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zP+=x.qJ;
qr+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Qk;
qc.clear();
int qT=n;
for(int i=0;i!=end;){
const Node& qF=q0[i];
int Qm=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zE(qT,qe[p].u);
if(d>qk&&qe[p].qJ<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qc.push_back(x.u);
left-=x.qJ;
qT=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+qr
+zl*(double(Qk)-qj-lambda*zP+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Qk&&(lambda==1||zP==Qk) &&
qn!=max(1,Q+qa.qe.qr)&&pass<4){
qn=max(1,Q+qa.qe.qr);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Qk){
lo=lambda; lowGain=qr; lowCost=zP;
} else{
hi=lambda; highGain=qr; highCost=zP;
if(lambda==1||zP==Qk)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qd||Qk==0||qn<=1)return;
const double q1=log(qn)-1.+Q/qn-(qj-Qk)*zl;
double zF=qa.za()-q1;
struct Label{ double zE; zg money; int qb; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qG,zg cash,double qM)->void{
if((++calls&2047)==0&&(qz()>=qd||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qM>zF+1e-12){
QL(qc);
zF=qa.za()-q1;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q0[qF].begin;p<q0[qF].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zE(qG,x.u)+x.value;
if(qM+value+(lambda-1)*cash*zl<=zF+1e-12)continue;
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
zg rest=cash-x.qJ;
double zG=qM+zE(qG,x.u)-x.qJ*zl;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zE>=zG){dominated=true;break;}
if(z.money<=rest&&z.zE<=zG) *link=z.qb;
else link=&z.qb;
}
if(dominated)continue;
labels.push_back({zG,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zG);
qc.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QC(double qd){
using Set=bitset<qx>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qv=0;
for(int u=0;u<n;++u) qv+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qv);
}
if(peak>32&&n>20){
qB qo=cover();
if(count(qo.begin(),qo.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qx];
uint64_t zw=913187;
for(int u=0;u<n;++u){
zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;
hashes[u]=zw;
}
vector<Prefix> qH(1),zR;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qB qN;
int z6=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++z6;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QT=q0.size();
for(const auto& p:qH){
if((zd&255)==0&&(qz()>qd||qe.size()>680000||q0.size()>240000))return;
q0[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z6;++j) if(!p.z4[qN[j]]){
if(forced>=0){ forced=-2;break; }
forced=qN[j];
}
int branches=0;
if(forced!=-2) for(int u:qN){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q4[u]&~p.z4).any())continue;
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
q0.push_back({q0[zd].zC+zx[u].zC,INF,0,0});
}
qe.push_back({u,QT+table[h],q0[zd].zC*zx[u].zZ,0});
}
q0[zd].end=int(qe.size());
++zd;
}
if(zR.empty())return;
qH.swap(zR);
}
if(qz()<qd&&qH.size()==1) zf(q0,qe,qd,false,true);
}
struct zO{
int Q1,Q6,QK,end;
};
struct zL{
qB qI;
int zN[qx];
zs qV[qx];
Sol value;
double qy=0;
zg Qk;
explicit zL(qB zA):qI(move(zA)),value(eval(qI)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zN[u]=k;
qV[k+1]=qV[k]+zx[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q8(zO m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zN[v]>=b&&zN[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zN[v]>=b&&zN[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qI[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qI[k]])return false;
}
return true;
}
double test(zO m,double qp,Sol& qZ,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qp;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qp;
zg Qf=0;
if(!zn){
zs left=qV[b]-qV[a],middle=qV[c]-qV[b],right=qV[d]-qV[c];
Qf=zM(left,middle+right)+zM(middle,right);
}
zg qi=value.qi+Qf;
if(qi>Qk)return qp;
int QA=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zz=zp[QA][u]+zp[y][tail]-zp[QA][x]-zp[v][tail];
if(b==c) zz=zz+zp[v][x]-zp[y][u];
else{
int f=qI[b],l=qI[c-1];
zz=zz+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qf*zl+rho*zz.zv;
if(qi>qj||value.qi>qj)
charge+=qy*zl*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zd=Q+value.qe.qr;
double gainChange=0;
if(zz.qr){
if(zd>0&&zd+zz.qr>0){
double r=double(zz.qr)/zd;
if(r-charge<=qp)return qp;
gainChange=log1p(r);
} else gainChange=zz.qr>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qp||(!QI&&!Q8(m)))return qp;
qZ={qi,value.qe+zz};
return deltaScore;
}
void apply(zO m,Sol qZ){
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
if(value.beats(qa)||value.qi<z5.qi) qP(qI);
}
void zY(double qd,int sweeps){
Qk=max(qj,value.qi);
qy=value.qi>qj?1e9:0;
qB anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qd;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zo(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qd)return;
double qp=1e-13;
Sol qZ;
zO qk{};
auto consider=[&](zO m){
Sol zG;
double d=test(m,qp,zG);
if(d>qp){
qp=d;
qk=m;
qZ=zG;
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
vector<int> outE[qx],inE[qx];
void QQ(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qz()<1.14;
if(pr&&!zn&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QR=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qn=max(qn*.8,double(Q+qa.qe.qr));
qB s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zM(zx[i],zx[j])>0;});
int loc[qx];
zs cum[qx];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zx[s[i]];}
static float ql[qx][qx];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zv-zp[i][j].qr/qn;
if(!zn){
zs p=zx[i]+zx[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zM(zx[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zM(zx[s[a]],cum[l]-cum[a+1])+zM(cum[b]-cum[l],zx[s[b]]);
if(loc[i]>loc[j])d+=zM(zx[j],zx[i]);
z+=d*zl*.95*QR;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qz()+.062);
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
zO propose(const zL& qc){
int i=zo(n),j=0;
unsigned kind=zo(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int zu=min(zo(wanted.size()),zo(wanted.size()));
j=qc.zN[wanted[zu]];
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
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zo(min(z3/2,8));
int right=zo(2)?left:1+zo(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zo(min(z3-1,12));
int k=zo(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QW(zL& r,double temp){
int i=zo(n);
int len=1;
if(zo(3)) len+=zo(min(n-i,zo(3)?4:14));
int e=i+len;
const qB& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zN[p]<i) lo=max(lo,r.zN[p]+1);
for(int s:z2[u]) if(r.zN[s]>=e) hi=min(hi,r.zN[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qr);
auto zQ=[&](int a,int b){
return zp[a][b].qr*slope-zp[a][b].zv*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zs load=r.qV[e]-r.qV[i];
double q9[qx];
zg spare=r.Qk-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qu=zM(r.qV[i]-r.qV[j],load);
q9[j]=qu<=spare?insert(r.at(j-1),u)-qu*zl:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qu=zM(load,r.qV[j+len]-r.qV[e]);
q9[j]=qu<=spare?insert(u,r.at(j+len))-qu*zl:-1e80;
qk=max(qk,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qk) sum+=exp((q9[j]-qk)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z8()*sum)-q9;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zD(qB a,qB b,bool qg,double qd){
if(a==b||qz()>=qd)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qx],ib[qx];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qH(1,{0,0}),qb;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qx]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qd)return;
int q1=q0.size();
qb.clear();
for(auto Q7:qH){
int x=Q7.x,y=Q7.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zN=qg?n-1-k:k;
if(zN<Lo[u]||zN>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zs q5=zx[u];
if(qg) swap(q5.zC,q5.zZ);
if(index[i]<q1){
index[i]=int(q0.size());
q0.push_back({q0[at].zC+q5.zC,INF,0,0});
qb.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zC*q5.zZ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qb.empty())return;
qH.swap(qb);
}
zf(q0,qe,qd,qg);
}
void bridge(zL& r,double temp){
int k=zo(n),u=r.qI[k];
bool qg=zo(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zo(adj.size()),zo(adj.size()))],j=r.zN[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO qk{};
Sol pick;
double zI=temp*log(z8());
auto qR=[&](zO m){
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
void Zb(zL& qW,double qd,int qq){
double begin=qz();
if(qd<=begin)return;
bool qY=!zn&&z5.qi>=qj-qj/200;
double heat=(qq%3==0?.15:qq%3==1?.075:.24)/n;
if(zn&&qh) heat*=.48;
if(!zn&&qh&&!qq) heat=.094/n;
if(!qY&&!zn&&qq) heat=(qq%3==1?.054:qq%3==2?.082:.117)/n;
double nextJoin=.15;
qB checkpoint=qW.qI;
qW.Qk=qY&&qq%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qd-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zn?-4.35:qq?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qB qa=ans;
zD(qa,qW.qI,qq&1,min(qd,qz()+.006));
zD(checkpoint,qW.qI,!(qq&1),min(qd,qz()+.006));
checkpoint=qW.qI;
nextJoin+=.16;
}
qW.qy=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zL(ans);
if(t>.83) qW.Qk=qj;
if(!qY&&!zn){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QW(qW,temp*.92);
}
for(int q5=0,zB=qY||zn?1024:448;q5<zB;++q5){
zO move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zt=temp*log(z8());
if(qW.test(move,zt,qZ)>zt) qW.apply(move,qZ);
}
}
}
qB Qp(qB ref,int qD,int qv,bool qO,double zZ,
double bias,double qd,bool zT=false){
using zK=uint64_t;
if(qz()>=qd||int(ref.size())!=n)return{};
if(qO) reverse(ref.begin(),ref.end());
int loc[qx],rel[qx],z6[qx];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qO?n-1-Hi[u]:Lo[u]);
z6[u]=min(i+qD,qO?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qr);
auto worth=[&](int u,int v){
const Link& e=qO?zp[v][u]:zp[u][v];
return n*(e.qr/qn-rho*e.zv);
};
double row[qx]={},col[qx]={};
for(int q5=0;q5<4&&bias>0;++q5){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q5&1)?b:a,v=(q5&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(z6[u]<n-1)continue; }
else if(rel[u]+1>z6[v]||z6[u]+1<rel[v] ||
(qO?q4[v][u]:q4[u][v]))continue;
double z=worth(u,v)-((q5&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q5&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q3((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q3[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct QU{int u,zc;};
struct End{double qM;int u,zc;};
struct Group{zK qC;End qk,qw;};
vector<QU> history;
history.reserve(2*qv*n);
vector<Group> qm,qb;
const End empty{-1e80,n,-1};
qm.push_back({(zK(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qv*(4*qD+8)) size*=2;
vector<int> Q0(size,-1),qA(size,-1);
vector<zK> keys(size);
qb.reserve(qv*(qD+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zV;
int Qd=0;
if(zT){
q0.reserve(n*qv+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qv*4));
list.reserve(qv*(qD+2));
zV.resize(qv*(qD+2)+1);
}
const double Ze=(qO?-1.:1.)*n*zZ*zl;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qd)return{};
int left=k-qD,right=min(n-1,k+qD);
zK need[64]={},zk[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zk[max(0,z6[u]-k)]|=zK(1)<<p;
for(int a:(qO?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zk[d]|=zk[d-1];
qb.clear();
list.clear();
for(const Group& g:qm){
zK z1=full&~g.qC;
zK qs=z1&released;
if(!(g.qC&1)) qs&=1;
for(int d=0;d<qD&&qs;++d){
zK Ql=z1&zk[d];
if(__builtin_popcountll(Ql)>=d+1){qs&=Ql;break;}
}
if(!qs)continue;
const double* a=&q3[g.qk.u*(n+1)];
const double* b=&q3[g.qw.u*(n+1)];
zs crossed;
while (qs){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zK bit=zK(1)<<p;
z1^=bit;
if(qs&bit){
qs^=bit;
if(!(need[p]&~g.qC)){
double s=g.qk.qM+a[u],t=g.qw.qM+b[u];
double value=max(s,t)-Ze*zM(crossed,zx[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qw.zc};
zK zb=(g.qC|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qb[Q0[h]].qC!=zb) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zb;
Q0[h]=int(qb.size());
qb.push_back({zb,end,empty});
} else{
auto& e=qb[Q0[h]];
if(end.qM>e.qk.qM){e.qw=e.qk;e.qk=end;}
else if(end.qM>e.qw.qM) e.qw=end;
}
if(zT) list.push_back({Qd+int(&g-qm.data()),u,Q0[h]});
}
}
crossed=crossed+zx[u];
}
}
if(qb.empty())return{};
if(int(qb.size())>qv){
nth_element(qb.begin(),qb.begin()+qv,qb.end(),
[](const Group& a,const Group& b){return a.qk.qM>b.qk.qM;});
if(zT){
zK Qe=(zK(1)<<qD)-1;
for(int i=qv;i<int(qb.size());++i) if(qb[i].qC==Qe){
swap(qb[i],qb[qv-1]);
break;
}
}
qb.resize(qv);
}
if(zT){
int q1=q0.size();
q0.resize(q1+qb.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qb.size());++i){
zK key=qb[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zV[Q0[h]]=q1+i;
}
int it=0;
for(int j=Qd;j<q1;++j){
Node& qF=q0[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zb];
if(to<0)continue;
int u=x.u;
zs q5=zx[u];
if(qO) swap(q5.zC,q5.zZ);
q0[to].zC=qF.zC+q5.zC;
qe.push_back({u,to,qF.zC*q5.zZ,0});
}
qF.end=qe.size();
}
Qd=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qb){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qw.qM>-1e75) save(g.qw);
}
qm.swap(qb);
}
qB qc;
for(int i=qm[0].qk.zc;i>=0;i=history[i].zc) qc.push_back(history[i].u);
if(!qO) reverse(qc.begin(),qc.end());
qP(qc);
if(zT&&qz()<qd) zf(q0,qe,qd,qO);
return qc;
}
void bandSearch(qB zd,int w,double qd){
if(qz()>=qd||zd.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qb;
vector<int> lookup(1<<(2*w),-1);
int where[qx],qK[qx];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qd)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qK[j-left]=qC;
}
int nextLayer=q0.size();
qb.clear();
unsigned qs=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qs|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zg zC=q0[id].zC;
unsigned q2=(qC&1)?qs&~qC:qs&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qK[j]&~qC)continue;
int u=zd[left+j],zb=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=q0.size();
q0.push_back({zC+zx[u].zC,INF,0,0});
qb.push_back(zb);
}
qe.push_back({u,lookup[zb],zC*zx[u].zZ,0});
}
q0[id].end=qe.size();
}
masks.swap(qb);
if(qe.size()>800000||masks.empty())return;
}
zf(q0,qe,qd);
}
void remix(const qB& qc,double qd,int Qu){
qB ze[2];
int run=1+zo(6),QS=0;
for(int u:qc){
if(!zo(run)) QS^=1;
ze[QS].push_back(u);
}
Qq(ze[0],ze[1],qd,Qu);
}
void rescue(double qd){
for(int k=0;k<90&&qz()<qd&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z2;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zo(i+1)]);
}
qB qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qi>qj) qP(qX(qc,back,0));
}
for(int it=0;qa.qi>qj&&qz()<qd;++it){
if(!q7.empty()){
zL work(q7);
work.zY(min(qd,qz()+.08),12);
if(qa.qi>qj) bandSearch(q7,4,qd);
if(qa.qi>qj&&qz()<qd)
Qp(q7,14+it%3*5,160,it%2,1e11,0.,min(qd,qz()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qz()<qd;++t) remix(q7,qd,0);
}
if(qa.qi<=qj)return;
qB qo(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z2[u]:pre[u];
if(!q2.empty()) qo[u]=q2[zo(q2.size())];
}
qB qc=contract(qo,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qB qZ=qX(qc,dir,0);
qP(qZ);
if(qa.qi<=qj)return;
if(!qZ.empty()&&qz()<qd){
zL repair(qZ);
repair.zY(min(qd,qz()+.04),8);
}
}
}
}
qB bundles(const qB& Qe,double jitter,bool inverse){
struct Block{
qB qc;
int rel,z6;
double center;
bitset<qx> in,qG,qb;
};
vector<Block> q8(n);
int zU[qx],Qr[qx];
for(int k=0;k<n;++k){
int u=Qe[k];
zU[u]=u;
Qr[u]=k;
auto& b=q8[u];
b.qc={u};
b.rel=Lo[u];b.z6=Hi[u];
b.qG=q4[u]; b.qb=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zp[u][v].qr/max(1.,Q+88000.*(n-1))-zp[u][v].zv*rho);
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
double zz=qM-.5*(row+col);
double zH=zz+.27*qM+jitter*(z8()-.5);
zH-=.12*abs(Qr[u]-Qr[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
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
auto z2=(x.qb|y.qb)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.z6,y.z6-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.z6=hi;x.in=all;x.qG=pre;x.qb=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.z6+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qB hint;
for(auto [t,a]:sorted){
auto& qc=q8[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qX(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qx][qx];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qr);
double out[qx]={},in[qx]={};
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
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qn=heat/n;
int Qi[qx]={},Zd=0;
qB qm=ans;
double qG=qa.za();
static float qu[qx][qx];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qu[i][j]=w(i,j);
static float qt[qx][qx];
vector<pair<int,int>> touched;
auto zB=[&](const qB& a){
double p=0;for(int j=1;j<n;j++)p+=qt[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qt[u][v]=0;qu[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qm[k-1],v=qm[k];
if(!qt[u][v])touched.push_back({u,v});
qt[u][v]+=.064/n;qu[u][v]=w(u,v)-qt[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q6=6;qB donor=ans;
zL Qv(ans);
double QD=0;
while(qz()<stop){
double rent=0;
if(QR>1){
qG=Qv.value.za()-QD;
rent=(QR-1)*zl*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zL r=Qv;
double z0=QD,Qa=0;
qB branch;
double zS=-1e90;
double zy=qa.za();
++tries;++qA;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zo(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zo(2);
double zr=qn*(.3+z8())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zo(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zN[list[zo(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zo(n+1-l);
if(zo(2))cut+=l;
}
for(int z=op==1?2+zo(14):0;z>0;--z){
int k=1+zo(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qj+qj/800;
r.qy=3;
if(tries%69==18&&qz()+.012<stop){
auto inherit=[&](qB qo){
int loc[qx],id[qx],zu[qx];for(int j=0;j<n;j++)loc[qo[j]]=j;
int b[125],u[125],v[125],lo[125],hi[125],m=0;
zs sum[125];
using Set=__uint128_t;
Set need[125]={};int npos[125];
for(int i=0;i<n;){
if(m>=115)return;
int j=i+1;
while(j<n&&loc[qm[j]]==loc[qm[j-1]]+1)j++;
b[m]=i;u[m]=qm[i];v[m]=qm[j-1];
lo[m]=0;hi[m]=n;
for(int k=i;k<j;k++){
int x=qm[k];id[x]=m;
lo[m]=max(lo[m],Lo[x]-k+i);hi[m]=min(hi[m],Hi[x]-k+i);
for(int y:pre[x])if(id[y]!=m)need[m]|=Set(1)<<id[y];
}
sum[m]=Qv.qV[j]-Qv.qV[i];m++;i=j;
}
if(m<4)return;
b[m]=n;v[m]=n;
for(int i=0,j=0;i<n;i++)if(!i||id[qo[i]]!=id[qo[i-1]])zu[id[qo[i]]]=j++;
Set qs[125]={},z6[125]={},pa=0,pb=0;
int Qb=1+zo(3);
for(int j=0;j<m;j++)for(int k=0;k<m;k++){
if(j+Qb>=min(k,zu[k])&&j<=max(k,zu[k])+Qb)qs[j]|=Set(1)<<k;
if(j>=max(k,zu[k])+Qb)z6[j]|=Set(1)<<k;
}
struct State{Set bits;int qT,count,qG;double val,qV;};
struct QU{int qT,qG;};vector<QU> hist;
vector<State> qH={{0,m,0,-1,0,0}},qb;
int tag[4096]={},where[4096];uint64_t keys[4096];
int qv=47;
for(int k=0;k<m;k++){
if(qz()>=stop)return;
qb.clear();pa|=Set(1)<<k;
for(int t=0;t<m;t++)if(zu[t]==k)pb|=Set(1)<<t;
for(auto& a:qH){
Set cand=qs[k]&~a.bits;
if(z6[k]&~a.bits)cand&=z6[k];
while(cand){
int i=uint64_t(cand)?__builtin_ctzll(uint64_t(cand)):64+__builtin_ctzll(uint64_t(cand>>64));
cand&=cand-1;
if((need[i]&~a.bits)||lo[i]>a.count||hi[i]<a.count)continue;
Set z=a.bits|(Set(1)<<i);
zs crossed{};
Set g=((Set(1)<<i)-1)&~a.bits;
while(g){
int j=uint64_t(g)?__builtin_ctzll(uint64_t(g)):64+__builtin_ctzll(uint64_t(g>>64));
crossed=crossed+sum[j];g&=g-1;
}
double val=a.val+w(v[a.qT],u[i])-zl*QR*zM(crossed,sum[i])-.42*(out[v[a.qT]]+in[u[i]]);
uint64_t key=(uint64_t(z)^uint64_t(z>>64)*8550133ULL)*317939873ULL+i;
int h=(key*11995408973635179863ULL)>>52;
while(tag[h]==k+1&&keys[h]!=key)h=(h+1)&4095;
if(tag[h]==k+1&&qb[where[h]].val>=val)continue;
if(tag[h]!=k+1){
if(qb.size()>2870)return;
tag[h]=k+1;keys[h]=key;where[h]=qb.size();qb.push_back({});
}
qb[where[h]]={z,i,a.count+b[i+1]-b[i],a.qG,val,val+(z==pa||z==pb?.22/n:0)};
}
}
if(qb.empty())return;
if(int(qb.size())>qv){
nth_element(qb.begin(),qb.begin()+qv,qb.end(),[](auto&x,auto&y){return x.qV>y.qV;});qb.resize(qv);
}
for(auto& a:qb){hist.push_back({a.qT,a.qG});a.qG=hist.size()-1;}
qH.swap(qb);
}
for(auto& a:qH){
qB p;
for(int j=a.qG;j>=0;j=hist[j].qG)p.push_back(hist[j].qT);
qB qc;for(auto it=p.rbegin();it!=p.rend();++it)qc.insert(qc.end(),qm.begin()+b[*it],qm.begin()+b[*it+1]);
qP(qc);
}
};
inherit(tries%2?donor:ans);donor=qm;
}
if(QR>1||(!narrow&&zo(8))){
struct Za{
zL r;
int Ql;
double qy;
};
struct Pick{
zO m;Sol v;
int qb,who,u,vv;
double qM,tax;
};
vector<Za> qH,QE;
qH.reserve(10);QE.reserve(10);
qH.push_back({Qv,cut,QD});
double QX=.81+.14*z8();
int Qj=4+zo(4);
static int Qc[qx][qx];
for(int z=0;z<min(Qx,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qp=qG-.24/n;
for(int j=0;j<int(qH.size());j++){
auto& qF=qH[j];auto& p=qF.r;
int k=qF.Ql;
Qc[p.at(k-1)][p.at(k)]=qA;
double zd=p.value.za()-qF.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qA)return;
zg Qf=mode==0?0:zM(p.qV[b]-p.qV[a],p.qV[d]-p.qV[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=zd+qu[l][y]+qu[m][t]+qu[h][x]-qu[l][x]-qu[m][y]-qu[h][t]-Qf*zl;
double val=q+QX*loss(u,v)-rent*(p.value.qi+Qf-Qv.value.qi);
if(val+.3*zr<=qp)return;
val+=.3*zr*z8();
if(val<=qp)return;
int zN=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zN=r;break;}
if(zN<num&&val<=top[zN].qM)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qy+qt[l][y]+qt[m][t]+qt[h][x]-qt[l][x]-qt[m][y]-qt[h][t];
if(zN==num)num=min(num+1,Qj);
while(zN&&top[zN-1].qM<val){top[zN]=top[zN-1];zN--;}
top[zN]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qp=top[num-1].qM;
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
if(k)for(int v:outE[p.qI[k-1]]){
add(p.zN[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
add(1+p.zN[v],false);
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
int i=p.zN[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
int i=p.zN[u]+1;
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
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qH[p.who].r,p.qb,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qM=p.v.za()-p.tax-rent*(p.v.qi-Qv.value.qi);
if(qM>max(zS,qG-.16/n)){zS=qM;branch=row.qI;Qa=p.tax;}
}
if(qa.za()>zy+1e-12)break;
qH.swap(QE);
}
}else
for(int t=0;t<Qx&&qz()<stop;t++){
zO qk{};
Sol qZ;
double high=-1e9,zt=-(t?.62:.48)/n;
int qb=-1;
double zc=-1e9,qw=-1e9,third=-1e9;
Sol ins;int send=0;zO QV{};
double bias=.019/n;
auto qR=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zz=qu[l][u]+qu[y][q]-qu[l][x]-qu[z][q];
if(b==c)zz+=qu[z][x]-qu[y][u];
else zz+=qu[z][r.qI[b]]+qu[r.qI[c-1]][x]-qu[y][r.qI[b]]-qu[r.qI[c-1]][u];
zs X=r.qV[b]-r.qV[a],Y=r.qV[c]-r.qV[b],Z=r.qV[d]-r.qV[c];
zg dc=zM(X,Y+Z)+zM(Y,Z);
zg qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qr=zz-zl*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qr<=zt)return;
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
double ql=qr+min(floorGap,weak)*credit+zr*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qw;qw=zc;zc=ql;QV=m;ins=v;send=carry;
}else if(ql>qw){third=qw;qw=ql;}
else third=ql;
};
const int H=close?2:zo(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zd)return;
Qi[i]=Zd;zc=qw=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qR({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qR({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qR({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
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
if(zc>-1e8){
double merit=zc+min(bias,.23*(zc-qw+(close?0:zc-third)));
if(merit>high){
high=merit;qk=QV;qZ=ins;qb=send;
zt=max(zt,high-bias-floorGap*credit-zr);
}
}
};
++Zd;
int rad=narrow?17:close?7:zo(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zN[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zN[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qk;
auto qy=[&](int k){return qt[r.at(k-1)][r.at(k)];};
z0-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(qk,qZ);
z0+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.za()>zy+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-z0>zS&&r.value.za()-z0>qG-.175/n){
zS=r.value.za()-z0;Qa=z0;branch=r.qI;
}
if(r.value.za()<zy-1./n)break;
cut=qb;
}
if(!qh&&tries%87==0)zD(ans,r.qI,zo(2),stop);
bool win=qa.za()>zy+1e-12;
if(win){zW=0;q6=max(6,q6-2);}
else if(++zW%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qG?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qm=ans;Qv=zL(ans);QD=zB(ans);qG=qa.za()-QD;
}else if(zS+Qa>zy-.86/n&&zS>qG+drift*log(z8())){
qm=move(branch);qG=zS;QD=Qa;Qv=zL(qm);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zo(n-1),u=qm[j-1],v=qm[j];
double s=(.04/n+loss(u,v))/(1+30*n*qt[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QD=zB(qm);qG=Qv.value.za()-QD;
}
}
reset();
}
void search(){
if(QH()){Qn=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qz()+.75,zI*.35));
if(!qh) QC(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zn))qf=min(qf,qz()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qz()>=qf)return;
QQ();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qn&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qr);
qP(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qr==denom)break;
}
}
}
if(Qn)return;
zL Zc(ans);
Zc.zY(min(qf,qz()+.14),16);
if(zn&&qh) zJ(min(qf,qz()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zS=!qh&&z3<75*n;
qB Qh=q7;
if(!qh&&z5.qi<qj-qj/200){
for(int q5=0;q5<4&&qz()<qf*.13;++q5){
qB qc=bundles(q5<2?q7:ans,.02+q5*.019,q5%2);
if(eval(qc).qi>qj)continue;
zL zw(qc);
qP(qc);
zw.zY(min(qf,qz()+.023),5);
zD(ans,zw.qI,q5%2,min(qf,qz()+.012));
}
}
double QY=qa.za();
int zW=0;
for(int qq=0;qz()<qf;++qq){
if(qa.za()>QY+1e-8){QY=qa.za();zW=0;}
else ++zW;
if(zW>=5&&qz()>.94&&(n<=68||z3<=9*n))break;
bool qY=!zn&&z5.qi>=qj-qj/200;
if(zS&&!qY&&qz()<qf){
int w=qq%3==0?15:qq%3==1?10:22;
int Qj=min(qq%3==0?620:470,148000/n);
qB zw=Qp(ans,w,Qj,qq%2,qq%3==1?.72:1.,qq%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zw).qi<=qj){
zL tune(zw);
tune.zY(min(qf,qz()+.03),5);
}
}
if(!qh&&qz()<qf){
int w=qY?5:(qq%3==0?4:qq%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qY?.25:.12)));
}
if(qY&&!qh&&qz()<qf){
int qD=qq%3==0?14:qq%3==1?21:10;
int qv=min(520,106000/n);
Qp(qq%3==0?q7:ans,qD,qv,qq%2,
max(1.,marginal*(qq%2?.90:1.04)),qq%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qq&&!qh){
double qd=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qd;++k) remix(ans,qd,qY?10:2);
}
if(zn&&qh&&qq) zJ(min(qf,qz()+.15));
qB old=ans;
qB qc=ans;
if(qq%4==2&&(qY||qh||qq>4)){
qB qw=(!qY&&!qh)?
bundles(q7,.1,zo(2)):qX(q7,zo(2),.6+z8()*2.);
Sol v=eval(qw);
if(v.qi<=qj){
qP(qw);
qc=move(qw);
} else if(qY) qc=q7;
}
if(qq&&qh&&qq%3==1){
qB qw=matching(max(1,Q+qa.qe.qr),zn?0.:5.,.02*z8(),min(qf,qz()+.12));
if(eval(qw).qi<=qj){
qP(qw);
qc=move(qw);
}
}
zL work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zS&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Zb(work,min(qf-reserve,qz()+slice),qq);
if(!qh&&qz()<qf){
double qd=min(qf,qz()+.050);
zD(ans,work.qI,qq&1,qd);
zD(ans,Qh,!(qq&1),qd);
zD(ans,old,qq&1,qd);
Qh=work.qI;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zL polish(ans);
polish.zY(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qi<=qj)Zf(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
