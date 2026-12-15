#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zc = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qB = 501;
constexpr zc INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto zY = Clock::now();
double zL = 4.30;
double qy(){ return chrono::duration<double>(Clock::now()-zY).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int za(int count){ return (uint64_t(rng())*count)>>32; }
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
zc qV(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zc value=0;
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
int qr=0,zw=0;
Link operator+(Link b) const{ return{qr+b.qr,zw+b.zw}; }
Link operator-(Link b) const{ return{qr-b.qr,zw-b.zw}; }
};
struct zE{
zc zk=0,zK=0;
zE operator+(zE b) const{ return{zk+b.zk,zK+b.zK}; }
zE operator-(zE b) const{ return{zk-b.zk,zK-b.zK}; }
};
zc zS(zE a,zE b){ return b.zk*a.zK-a.zk*b.zK; }
int n,Q,Lo[qB],Hi[qB];
zc ql,zi;
double zn;
zE zt[qB];
Link zr[qB][qB];
qE pre[qB],z3[qB],topo;
bitset<qB> q4[qB],succs[qB];
bool qj=true,zq=true;
struct Sol{
zc qk=INF;
Link qf;
double q1() const{
return log(max(1e-100,double(Q+qf.qr))) - qk*zn - qf.zw*rho;
}
bool beats(const Sol& qu) const{
if(qk==INF)return false;
if(qk>ql||qu.qk>ql)return qk<qu.qk;
return q1()>qu.q1()+1e-13;
}
};
Sol qa,z6;
qE ans,q7;
bool readProblem(){
n=zs.qV();
if(n<1||n>=qB)return false;
zc Q4=zs.qV();
ql=zs.qV();
zn=1./ql;
for(int i=0;i<n;++i){
Q+=zs.qV(true);
zt[i]={zs.qV(),zs.qV()};
zi+=Q4*zt[i].zK+zs.qV()*zt[i].zk;
if(zS(zt[i],zt[0])) zq=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].qr=zs.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].zw=zs.qV(true);
int m=zs.qV();
qj=(m==0);
while (m--){
int u=zs.qV()-1,v=zs.qV()-1;
z3[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qS(n);
for(int u=0;u<n;++u){
Lo[u]=zs.qV()-1;
Hi[u]=zs.qV()-1;
qj &= Lo[u]==0&&Hi[u]==n-1;
qS[u]=pre[u].size();
if(!qS[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q4[u].count()));
for(int v:z3[u]){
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
Sol eval(const qE& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
zc context=0;
bitset<qB> Qi;
int q9=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qk+=context*zt[u].zK;
context+=zt[u].zk;
value.qf=value.qf+zr[q9][u];
q9=u;
}
return value;
}
void qO(const qE& qc){
Sol v=eval(qc);
if(v.qk<z6.qk){
z6=v;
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
vector<int> qJ(n),qw(n),q6(all+1);
vector<zc> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q6[qC]=q6[qC&(qC-1)]+zt[__builtin_ctz(qC)].zk;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qw[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q6[qC]*zt[u].zK);
}
}
qE zD;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qd=qC|(1<<u);
if(!(qJ[u]&~qC)&&tail[qC]==tail[qd]+q6[qC]*zt[u].zK){
zD.push_back(u);
qC=qd;
break;
}
}
}
qO(zD);
if(n>11)return false;
zD.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z5,Sol cur,int qT)->void{
if((++calls&4095)==0&&qy()>zL*.55) done=false;
if(!done)return;
if(z5==all){
if(cur.beats(qa)) qO(zD);
return;
}
for(int s=qw[zD.size()]&~z5;s;s&=s-1){
int u=__builtin_ctz(s),qd=z5|(1<<u);
zc qk=cur.qk+q6[z5]*zt[u].zK;
if(qJ[u]&~z5||qk+tail[qd]>ql)continue;
zD.push_back(u);
visit(visit,qd,{qk,cur.qf+zr[qT][u]},u);
zD.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qX(const qE& hint,bool qh,double focus){
vector<int> Qc(n),rel(n),QF(n),qS(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qc[u]=qh?n-1-Lo[u]:Hi[u];
++QF[Qc[u]];
qS[u]=(qh?z3[u]:pre[u]).size();
}
for(int i=0,zp=0;i<n;++i){
zp+=QF[i];
QF[i]=i+1-zp;
}
qE result;
int q9=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qi=-1e100;
for(int u=0;u<n;++u){
if(qS[u]||rel[u]>i||Qc[u]>bound)continue;
Link zR=qh?zr[u][q9]:zr[q9][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qr/qn-rho*zR.zw)+.04*z9());
if(bid>qi){qi=bid;pick=u;}
}
if(pick<0)return{};
qS[pick]=-1;
for(int v:(qh?pre[pick]:z3[pick])) --qS[v];
for(int j=i+1;j<Qc[pick];++j) --QF[j];
result.push_back(pick);
q9=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qh=false){
qE qt(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qz)->bool{
for(int v:(qh?pre[u]:z3[u])) if(Qb[v]!=qz){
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
qE contract(qE qt,bool qh,bool& unique){
vector<zE> size(zt,zt+n);
vector<qE> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qE qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
zc zA=u<0?0:zS(size[u],size[v]);
if(u<0||(qh?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qW:q8[qt[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qh) reverse(qW.begin(),qW.end());
return qW;
}
void Qq(const qE& a,const qE& b,double zm,int Qu){
if(a.empty()||b.empty()||qy()>=zm)return;
const qE* zg[2]={&a,&b};
int QT[qB],where[qB],qJ[qB]={};
int count[2]={int(a.size()),int(b.size())};
zc zk[2][qB]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zg[s])[j];
QT[u]=s;
where[u]=j;
zk[s][j+1]=zk[s][j]+zt[u].zk;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zp=(count[0]+1)*stride;
struct Step{ zc qI; int u,to; };
struct Cell{
zc low=INF;
Step move[2];
int qS=0;
};
vector<Cell> grid(zp);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zy=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zg[s])[index],to=at+(s?1:stride);
if(zy<Lo[u]||zy>Hi[u]||qJ[u]>zy-index||grid[to].low==INF)continue;
zc qo=zt[u].zK*(zk[0][i]+zk[1][j])+grid[to].low;
state.low=min(state.low,qo);
state.move[state.qS++]={qo,u,to};
}
for(int k=0;k<state.qS;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zc Qv=ql-zi-grid[0].low;
qE qc;
for(int at=0;at!=zp-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qc.push_back(move.u);
at=move.to;
}
qO(qc);
if(Qv<0)return;
vector<array<double,2>> value(zp);
double zJ=1,low=1,high=0;
for(int it=0;it<Qu&&qy()<zm;++it){
double qn=max(1,Q+qa.qf.qr);
auto zR=[&](int u,int v){ return zr[u][v].qr/qn-zr[u][v].zw*rho; };
for(int at=zp-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qS;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qS ? -1e100:0.;
for(int h=0;h<zd.qS;++h)
future=max(future,zR(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qI*zn;
}
}
int q9=n;
zc qM=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zp-1;){
auto& cell=grid[at];
int k=0;
if(cell.qS==2){
k=value[at][1]+zR(q9,cell.move[1].u)>value[at][0]+zR(q9,cell.move[0].u);
if(cell.move[k].qI>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qI;
q9=x.u;
qc.push_back(q9);
at=x.to;
}
qO(qc);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qf.qr==qn)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zo,const qE& qd){
int a[3][qB],l[3]={},id[qB],at[qB],need[qB][3]={};
zc sum[3][qB]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zt[u].zk;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zK=1;
for(int pass=0;pass<9&&qy()<zL*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qy()>zL*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zc t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qi=dp[z%M][i];qi=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zr[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qr/qn-e.zw*rho;
if(d>qi){qi=d;from[z][i]=j;}
}
qi-=(t-zt[u].zk)*zt[u].zK*zn*zK;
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
Sol r=eval(q);qO(q);
if(r.qk>ql){zK*=10;continue;}
if(zK>1)return false;
if(qn==Q+r.qf.qr)return true;
qn=max(1,Q+r.qf.qr);
}
return false;
}
double qK[2][qB],QS=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double q9){
double QZ[2][qB]={};
for(int h=0;h<Qu&&qy()<q9;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qi[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QZ[1-a][j];
if(q<=qi[9])continue;
int k=9;
while(k&&q>qi[k-1])qi[k]=qi[k-1],k--;
qi[k]=q;
}
double v=qi[9];
for(int k=8;k>=0;k--)v+=(qi[k]-v)*Qx;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qK,QZ,sizeof QZ);
}
void braid(qE zo,const qE& qd,int qA,double zK,double qb,bool rev,double Q2){
int m=zo.size();
if(m<2||m>96||qy()>=qb)return;
int nx[qB],id[qB],Qc[qB],Qo[qB],Qt[qB]={};
qE zg[96];
zE suf[qB];
for(int i=0;i<m;i++){
auto& l=zg[i];
for(int u=zo[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q9=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q9;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zE a=zt[u];if(rev)swap(a.zK,a.zk);
suf[u]=suf[q9]+a;Qt[u]=Qt[q9]+1;q9=u;
}
}
static zc D[qB][qB],qI[qB][qB];
static double link[qB][qB];
double qn=max(1,Q+max(qa.qf.qr,60000*(n-1)));
zc zf=zi;
for(int i=0;i<m;i++)for(int u:zg[i]){
zf+=(suf[u].zk-suf[nx[u]].zk)*suf[nx[u]].zK;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q4[x])[y]||Qo[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zk-suf[nx[x]].zk)*suf[y].zK;
};
zc x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zf+=D[zg[i][0]][zg[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zr[v][u]:zr[u][v];
link[u][v]=e.qr/qn-e.zw*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q4[j][i]:q4[i][j])||Qo[i]+1>Qc[j]||Qo[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qB][qB],Z[qB][qB],P[qB][qB];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zn*n*zK;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q4[p])[q]||Qo[p]+1>Qc[q]||Qo[q]>Qc[p]+1)return -1e7;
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
struct End{double val;int qT,q9;zc qo;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qA*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qz[i]=zg[i][0];
vector<State> qU(1,first),zT;
int size=1;while(size<2*m*qA)size*=2;
vector<int> qz(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qA);
uint64_t QO[qB],zx=67438199;
for(int i=0;i<n;i++){zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;QO[i]=zx;}
double Zd=zK*zn;
double bias[qB];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q2/n;
for(int k=0;k<n;k++){
if(qy()>qb)return;
buf.clear();
for(int s=0;s<int(qU.size());s++){
const auto& p=qU[s];auto a=p.Qz;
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
zc c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qo+c<=ql?p.top.val+link[p.top.q9][u]:-1e90;
double y=p.alt.qo+c<=ql?p.alt.val+link[p.alt.q9][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qT,u,q.qo+c};
uint64_t key=p.key^QO[u];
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
t=qU[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->q9});e->qT=hist.size()-1;
}
}
qU.swap(zT);
}
for(auto e:{qU[0].top,qU[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qO(qc);
}
}
bool QI(){
qE qm=topo;
stable_sort(qm.begin(),qm.end(),[](int x,int y){return Hi[x]<Hi[y];});
qO(qX(qm,false,0));
qO(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qk<=ql;
if(smallProblem())return true;
qE qt=cover();
qE qd(n,-1),zo;
for(int u=0;u<n;++u){
if(qt[u]<0) zo.push_back(u);
else qd[qt[u]]=u;
}
if(zo.size()==1)return qa.qk<=ql;
if(zo.size()==3&&weave(zo,qd))return true;
int z4=0;
for(int u=0;u<n;u++)z4+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z4>60*n){
int m=zo.size();
int qA=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qy()<1.6;z++){
braid(zo,qd,z?qA:qA/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qE zg[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qd[u]) zg[s].push_back(u);
Qq(zg[0],zg[1],min(zL*.65,qy()+.25),22);
}
if(zq)return false;
qE z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qy()<zL*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qt;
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
qO(qc);
if(v.qk==ql&&unique)return true;
if(v.qk>ql){
qO(qX(qc,back,0));
qO(qX(qc,!back,0));
}
if(qa.qk<=ql&&mode>=2)break;
}
stable_sort(qm.begin(),qm.end(),[](int x,int y){return zS(zt[x],zt[y])>0;});
qO(qX(qm,false,0));
qO(qX(qm,true,0));
return false;
}
bool Qn=false;
qE matching(double qn,double zK,double noise,double qb,const vector<qE>& pieces={}){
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
auto qo=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qo(u,v)=1e10;continue;}
if(q3){
Link e=zr[pieces[u].back()][pieces[v].front()];
qo(u,v)=rho*e.zw-e.qr/qn;
continue;
}
double w=rho*zr[u][v].zw-zr[u][v].qr/qn;
if(u<n&&v<n){
if(q4[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zK*max(0LL,-zS(zt[u],zt[v]))*zn;
}
qo(u,v)=w+noise*z9()/n;
}
vector<int> zV(m,-1),qd(m,-1),qT(m);
vector<double> zj(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zv=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zH=-1;
double QK=0;
while (u!=-1){
double zf=u==QH?0:QK-qo(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qo(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qT[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zV[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zv+1e-12)return false;
QK=qF[v];
done[v]=1;
zH=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qF[j]-QK;
while (zH>=0){
u=qT[zH];
zV[zH]=u;
swap(qd[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qy()>=qb)return{};
if(!augment(row))return{};
}
if(zq&&zK==0&&noise==0&&qn==Q+qa.qf.qr){
double internal=0;
if(q3) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zr[qc[i-1]][qc[i]];
internal+=rho*e.zw-e.qr/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qw)->void{
if(qy()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qo(i,qd[i]);
double Q1=log(qn)-1.+Q/qn-sum-z6.qk*zn;
if(Q1<=qa.q1()+1e-12)return;
vector<int> cycle;
bitset<qB> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qi[u];u=qd[u]){
Qi.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qO(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zj;
int QN=0;
for(int u:cycle){
if(qy()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zv=qo(u,v)-zj[v]+Q1-qa.q1();
if(augment(u,zv)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zj=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q3&&leafBound<=qa.q1()+1e-11)
Qn=true;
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
priority_queue<Join> Q3;
auto qP=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qd[u],y=qd[v];
Q3.push({qo(u,y)+qo(v,x)-qo(u,x)-qo(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zl>1){
if(qy()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z7[u]==z7[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qd[u],qd[v]);
--zl;
for(int i=0;i<m;++i){ qP(u,i);qP(v,i); }
}
return expand(qd);
}
void zM(double qb){
if(n<12)return;
vector<double> z8(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qy()<qb;++iter){
double qn=max(1,Q+qa.qf.qr);
int size=min(n-1,25+za(min(n,120)));
int center=za(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zr[u][v].qr/qn-rho*zr[u][v].zw);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z9();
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
bitset<qB> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qO(matching(qn,0.,0.,min(qb,qy()+.014),QP));
}
}
struct Node{
zc zk,zZ;
int begin,end;
};
struct Edge{
int u,to;
zc qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qk<=ql&&upperLog<=qa.q1()+1e-11;
}
void zh(vector<Node>& qZ,vector<Edge>& qf,double qb,bool qN=false,bool full=false){
auto QM=[&](const qE& zD,zc=INF){
if(qN) qO(qE(zD.rbegin(),zD.rend()));
else qO(zD);
};
int end=qZ.size()-1;
qZ[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qG=qZ[i];
int qO=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qf[j];
if(qZ[x.to].zZ==INF)continue;
x.qI+=qZ[x.to].zZ;
qG.zZ=min(qG.zZ,x.qI);
qf[qO++]=x;
}
qG.end=qO;
for(int j=qG.begin;j<qG.end;++j) qf[j].qI-=qG.zZ;
}
if(qZ[0].zZ>=INF)return;
const zc Qk=ql-zi-qZ[0].zZ;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qf[e].qI) ++e;
qc.push_back(qf[e].u);
i=qf[e].to;
}
QM(qc,ql-Qk);
if(Qk<0)return;
vector<zc> QG(qZ.size(),INF);
QG[0]=0;
int z5=0;
for(int i=0;i<end;++i){
auto& qG=qZ[i];
int begin=qG.begin;
qG.begin=z5;
if(QG[i]<=Qk) for(int j=begin;j<qG.end;++j){
Edge x=qf[j];
zc qo=QG[i]+x.qI;
if(qo>Qk)continue;
QG[x.to]=min(QG[x.to],qo);
qf[z5++]=x;
}
qG.end=z5;
}
qf.resize(z5);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zc lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qf.qr);
auto zG=[&](int u,int v){
if(qN) swap(u,v);
return zr[u][v].qr/qn-rho*zr[u][v].zw;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qy()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qy()>=qb)return;
const auto& qG=qZ[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qf[j];
const auto& dest=qZ[x.to];
double qi=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qi=max(qi,qf[p].value+zG(x.u,qf[p].u));
x.value=qi-lambda*zn*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zc zQ=0;
double qr=0;
for(int i=0;i!=end;){
const Node& qG=qZ[i];
int Qm=qG.begin;
double qi=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qf[p].value+zG(prevJob,qf[p].u);
if(d>qi){qi=d;Qm=p;}
}
const auto& x=qf[Qm];
zQ+=x.qI;
qr+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zc left=Qk;
qc.clear();
int q9=n;
for(int i=0;i!=end;){
const Node& qG=qZ[i];
int Qm=-1;
double qi=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qf[p].value+zG(q9,qf[p].u);
if(d>qi&&qf[p].qI<=left){
qi=d;
Qm=p;
}
}
auto& x=qf[Qm];
qc.push_back(x.u);
left-=x.qI;
q9=x.u;
i=x.to;
}
QM(qc,ql-left);
if(full){
double bound=log(qn)-1.+Q/qn+qr
+zn*(double(Qk)-ql-lambda*zQ+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qk&&(lambda==1||zQ==Qk) &&
qn!=max(1,Q+qa.qf.qr)&&pass<4){
qn=max(1,Q+qa.qf.qr);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Qk){
lo=lambda; lowGain=qr; lowCost=zQ;
} else{
hi=lambda; highGain=qr; highCost=zQ;
if(lambda==1||zQ==Qk)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*ql/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qy()>=qb||Qk==0||qn<=1)return;
const double q0=log(qn)-1.+Q/qn-(ql-Qk)*zn;
double zH=qa.q1()-q0;
struct Label{ double zG; zc money; int qd; };
vector<int> first(qf.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qT,zc cash,double qL)->void{
if((++calls&2047)==0&&(qy()>=qb||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qL>zH+1e-12){
QM(qc);
zH=qa.q1()-q0;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=qZ[qG].begin;p<qZ[qG].end;++p){
const Edge& x=qf[p];
if(x.qI>cash)continue;
double value=zG(qT,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zn<=zH+1e-12)continue;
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
zc rest=cash-x.qI;
double zI=qL+zG(qT,x.u)-x.qI*zn;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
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
explore(explore,0,n,Qk,0.);
}
void QB(double qb){
using Set=bitset<qB>;
if(qj&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qA=0;
for(int u=0;u<n;++u) qA+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qA);
}
if(peak>32&&n>20){
qE qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z5; uint64_t key; };
uint64_t hashes[qB];
uint64_t zx=913187;
for(int u=0;u<n;++u){
zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;
hashes[u]=zx;
}
vector<Prefix> qU(1),zT;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qf;
vector<int> table(65536,-1),qz(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qE qM;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QU=qZ.size();
for(const auto& p:qU){
if((zf&255)==0&&(qy()>qb||qf.size()>680000||qZ.size()>240000))return;
qZ[zf].begin=int(qf.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z5[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z5[u]||(q4[u]&~p.z5).any())continue;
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
qZ.push_back({qZ[zf].zk+zt[u].zk,INF,0,0});
}
qf.push_back({u,QU+table[h],qZ[zf].zk*zt[u].zK,0});
}
qZ[zf].end=int(qf.size());
++zf;
}
if(zT.empty())return;
qU.swap(zT);
}
if(qy()<qb&&qU.size()==1) zh(qZ,qf,qb,false,true);
}
struct zP{
int zY,Q5,QL,end;
};
struct zO{
qE qH;
int zy[qB];
zE qR[qB];
Sol value;
double qx=0;
zc Qk;
explicit zO(qE zD):qH(move(zD)),value(eval(qH)),Qk(ql){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zy[u]=k;
qR[k+1]=qR[k]+zt[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q7(zP m) const{
if(qj)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z3[u]) if(zy[v]>=b&&zy[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zy[v]>=b&&zy[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qH[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qH[k]])return false;
}
return true;
}
double test(zP m,double qp,Sol& qv,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qp;
if(!qj&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qp;
zc Qf=0;
if(!zq){
zE left=qR[b]-qR[a],middle=qR[c]-qR[b],right=qR[d]-qR[c];
Qf=zS(left,middle+right)+zS(middle,right);
}
zc qk=value.qk+Qf;
if(qk>Qk)return qp;
int Qz=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zA=zr[Qz][u]+zr[y][tail]-zr[Qz][x]-zr[v][tail];
if(b==c) zA=zA+zr[v][x]-zr[y][u];
else{
int f=qH[b],l=qH[c-1];
zA=zA+zr[v][f]+zr[l][x]-zr[y][f]-zr[l][u];
}
double charge=Qf*zn+rho*zA.zw;
if(qk>ql||value.qk>ql)
charge+=qx*zn*(max(0LL,qk-ql)-max(0LL,value.qk-ql));
int zf=Q+value.qf.qr;
double gainChange=0;
if(zA.qr){
if(zf>0&&zf+zA.qr>0){
double r=double(zA.qr)/zf;
if(r-charge<=qp)return qp;
gainChange=log1p(r);
} else gainChange=zA.qr>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qp||(!QJ&&!Q7(m)))return qp;
qv={qk,value.qf+zA};
return deltaScore;
}
void apply(zP m,Sol qv){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qv;
if(value.beats(qa)||value.qk<z6.qk) qO(qH);
}
void z0(double qb,int sweeps){
Qk=max(ql,value.qk);
qx=value.qk>ql?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qy()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[za(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qy()>=qb)return;
double qp=1e-13;
Sol qv;
zP qi{};
auto consider=[&](zP m){
Sol zI;
double d=test(m,qp,zI);
if(d>qp){
qp=d;
qi=m;
qv=zI;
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
if(qi.end){
apply(qi,qv);
Qk=max(ql,value.qk);
}
}
}
}
};
vector<int> outE[qB],inE[qB];
void QR(){
int z4=0;for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
pr=z4>=70*n&&n>50&&qy()<1.14;
if(pr&&!zq&&ql>=z6.qk&&ql-z6.qk<=ql/82)
QS=clamp(.047*ql/(ql-z6.qk+.001*ql),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qk<=ql)qn=max(qn*.8,double(Q+qa.qf.qr));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zS(zt[i],zt[j])>0;});
int loc[qB];
zE cum[qB];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zt[s[i]];}
static float qm[qB][qB];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zr[i][j].zw-zr[i][j].qr/qn;
if(!zq){
zE p=zt[i]+zt[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zS(zt[s[k]],p)>0) l=k+1;
else h=k;
}
zc d=zS(zt[s[a]],cum[l]-cum[a+1])+zS(cum[b]-cum[l],zt[s[b]]);
if(loc[i]>loc[j])d+=zS(zt[j],zt[i]);
z+=d*zn*.95*QS;
}
qm[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any()?0.:-double(qm[i][j]);},zq?.34:.64,15,qy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qm[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any())continue;
ranks.emplace_back(qm[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zP propose(const zO& qc){
int i=za(n),j=0;
unsigned kind=za(16);
if(kind<8){
int u=qc.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(za(wanted.size()),za(wanted.size()));
j=qc.zy[wanted[z8]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=za(kind>=6?min(33,n):7);
if(za(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=za(n);
else{
int qD=min(n,kind<11?13:49);
j=i+za(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z4=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+za(min(z4/2,8));
int right=za(2)?left:1+za(min(z4-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+za(min(z4-1,12));
int k=za(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QW(zO& r,double temp){
int i=za(n);
int len=1;
if(za(3)) len+=za(min(n-i,za(3)?4:14));
int e=i+len;
const qE& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zy[p]<i) lo=max(lo,r.zy[p]+1);
for(int s:z3[u]) if(r.zy[s]>=e) hi=min(hi,r.zy[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qf.qr);
auto zR=[&](int a,int b){
return zr[a][b].qr*slope-zr[a][b].zw*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zE load=r.qR[e]-r.qR[i];
double zb[qB];
zc spare=r.Qk-r.value.qk;
zb[i]=insert(r.at(i-1),r.at(e));
double qi=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zc qo=zS(r.qR[i]-r.qR[j],load);
zb[j]=qo<=spare?insert(r.at(j-1),u)-qo*zn:-1e80;
qi=max(qi,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zc qo=zS(load,r.qR[j+len]-r.qR[e]);
zb[j]=qo<=spare?insert(u,r.at(j+len))-qo*zn:-1e80;
qi=max(qi,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qi) sum+=exp((zb[j]-qi)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z9()*sum)-zb;
if(j==i||j>hi)return;
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol qv;
if(r.test(m,-1e50,qv,true)>-1e50) r.apply(m,qv);
}
void zF(qE a,qE b,bool qh,double qb){
if(a==b||qy()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qB],ib[qB];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qU(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qf;
qZ.reserve(12*n);
qf.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qB]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qy()>=qb)return;
int q0=qZ.size();
qd.clear();
for(auto Q6:qU){
int x=Q6.x,y=Q6.y;
qZ[at].begin=int(qf.size());
auto extend=[&](int u){
int zy=qh?n-1-k:k;
if(zy<Lo[u]||zy>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zE q5=zt[u];
if(qh) swap(q5.zk,q5.zK);
if(index[i]<q0){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zk+q5.zk,INF,0,0});
qd.push_back({i,j});
}
qf.push_back({u,index[i],qZ[at].zk*q5.zK,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qf.size());
}
if(qd.empty())return;
qU.swap(qd);
}
zh(qZ,qf,qb,qh);
}
void bridge(zO& r,double temp){
int k=za(n),u=r.qH[k];
bool qh=za(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(za(adj.size()),za(adj.size()))],j=r.zy[v];
if(qh) swap(k,j);
if(j==k+1)return;
zP qi{};
Sol pick;
double zL=temp*log(z9());
auto qP=[&](zP m){
Sol val;
double d=r.test(m,zL,val);
if(d>zL){zL=d;qi=m;pick=val;}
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
if(qi.end) r.apply(qi,pick);
}
void Za(zO& qW,double qb,int qq){
double begin=qy();
if(qb<=begin)return;
bool qY=!zq&&z6.qk>=ql-ql/200;
double heat=(qq%3==0?.15:qq%3==1?.075:.24)/n;
if(zq&&qj) heat*=.48;
if(!zq&&qj&&!qq) heat=.094/n;
if(!qY&&!zq&&qq) heat=(qq%3==1?.054:qq%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qW.qH;
qW.Qk=qY&&qq%3!=0?ql+ql/500:ql;
for(;;){
double t=(qy()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zq?-4.35:qq?-1.55:-2.15)*t);
if(t>nextJoin&&!qj&&!qY){
qE qa=ans;
zF(qa,qW.qH,qq&1,min(qb,qy()+.006));
zF(checkpoint,qW.qH,!(qq&1),min(qb,qy()+.006));
checkpoint=qW.qH;
nextJoin+=.16;
}
qW.qx=5+200*t*t*t;
if(t>.83&&qW.value.qk>ql) qW=zO(ans);
if(t>.83) qW.Qk=ql;
if(!qY&&!zq){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qj?10:52;
for(int k=0;k<moves;++k) QW(qW,temp*.92);
}
for(int q5=0,zp=qY||zq?1024:448;q5<zp;++q5){
zP move=propose(qW);
if(!move.end)continue;
Sol qv;
double zv=temp*log(z9());
if(qW.test(move,zv,qv)>zv) qW.apply(move,qv);
}
}
}
qE Qp(qE ref,int qD,int qA,bool qN,double zK,
double bias,double qb,bool zU=false){
using zN=uint64_t;
if(qy()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qB],rel[qB],Qc[qB];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qN?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qD,qN?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qf.qr);
auto worth=[&](int u,int v){
const Link& e=qN?zr[v][u]:zr[u][v];
return n*(e.qr/qn-rho*e.zw);
};
double row[qB]={},col[qB]={};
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
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qN?q4[v][u]:q4[u][v]))continue;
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
struct Ze{int u,ze;};
struct End{double qL;int u,ze;};
struct Group{zN qC;End qi,qu;};
vector<Ze> history;
history.reserve(2*qA*n);
vector<Group> qe,qd;
const End empty{-1e80,n,-1};
qe.push_back({(zN(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qA*(4*qD+8)) size*=2;
vector<int> Q0(size,-1),qz(size,-1);
vector<zN> keys(size);
qd.reserve(qA*(qD+2));
vector<Node> qZ;
vector<Edge> qf;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zW;
int Qd=0;
if(zU){
qZ.reserve(n*qA+1);
qZ.push_back({0,INF,0,0});
qf.reserve(min(650000,n*qA*4));
list.reserve(qA*(qD+2));
zW.resize(qA*(qD+2)+1);
}
const double Zd=(qN?-1.:1.)*n*zK*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qy()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zN need[64]={},zm[64]={},released=0;
zN full=(zN(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zN(1)<<p;
zm[max(0,Qc[u]-k)]|=zN(1)<<p;
for(int a:(qN?z3[u]:pre[u]))
if(loc[a]>=left) need[p]|=zN(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zm[d]|=zm[d-1];
qd.clear();
list.clear();
for(const Group& g:qe){
zN z2=full&~g.qC;
zN qw=z2&released;
if(!(g.qC&1)) qw&=1;
for(int d=0;d<qD&&qw;++d){
zN Ql=z2&zm[d];
if(__builtin_popcountll(Ql)>=d+1){qw&=Ql;break;}
}
if(!qw)continue;
const double* a=&q3[g.qi.u*(n+1)];
const double* b=&q3[g.qu.u*(n+1)];
zE crossed;
while (qw){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zN bit=zN(1)<<p;
z2^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qC)){
double s=g.qi.qL+a[u],t=g.qu.qL+b[u];
double value=max(s,t)-Zd*zS(crossed,zt[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qi.ze:g.qu.ze};
zN zd=(g.qC|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&qd[Q0[h]].qC!=zd) h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;
keys[h]=zd;
Q0[h]=int(qd.size());
qd.push_back({zd,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qL>e.qi.qL){e.qu=e.qi;e.qi=end;}
else if(end.qL>e.qu.qL) e.qu=end;
}
if(zU) list.push_back({Qd+int(&g-qe.data()),u,Q0[h]});
}
}
crossed=crossed+zt[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qA){
nth_element(qd.begin(),qd.begin()+qA,qd.end(),
[](const Group& a,const Group& b){return a.qi.qL>b.qi.qL;});
if(zU){
zN Qe=(zN(1)<<qD)-1;
for(int i=qA;i<int(qd.size());++i) if(qd[i].qC==Qe){
swap(qd[i],qd[qA-1]);
break;
}
}
qd.resize(qA);
}
if(zU){
int q0=qZ.size();
qZ.resize(q0+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zN key=qd[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qz[h]!=k)return{};
zW[Q0[h]]=q0+i;
}
int it=0;
for(int j=Qd;j<q0;++j){
Node& qG=qZ[j];
qG.begin=qf.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zd];
if(to<0)continue;
int u=x.u;
zE q5=zt[u];
if(qN) swap(q5.zk,q5.zK);
qZ[to].zk=qG.zk+q5.zk;
qf.push_back({u,to,qG.zk*q5.zK,0});
}
qG.end=qf.size();
}
Qd=q0;
if(qf.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.ze});
e.ze=int(history.size())-1;
};
save(g.qi);
if(g.qu.qL>-1e75) save(g.qu);
}
qe.swap(qd);
}
qE qc;
for(int i=qe[0].qi.ze;i>=0;i=history[i].ze) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qO(qc);
if(zU&&qy()<qb) zh(qZ,qf,qb,qN);
return qc;
}
void bandSearch(qE zf,int w,double qb){
if(qy()>=qb||zf.empty())return;
vector<Node> qZ;
vector<Edge> qf;
qZ.reserve(65536);
qf.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qB],qJ[qB];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qy()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qJ[j-left]=qC;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
qZ[id].begin=qf.size();
zc zk=qZ[id].zk;
unsigned q2=(qC&1)?qw&~qC:qw&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qJ[j]&~qC)continue;
int u=zf[left+j],zd=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=qZ.size();
qZ.push_back({zk+zt[u].zk,INF,0,0});
qd.push_back(zd);
}
qf.push_back({u,lookup[zd],zk*zt[u].zK,0});
}
qZ[id].end=qf.size();
}
masks.swap(qd);
if(qf.size()>800000||masks.empty())return;
}
zh(qZ,qf,qb);
}
void remix(const qE& qc,double qb,int Qu){
qE zg[2];
int run=1+za(6),QT=0;
for(int u:qc){
if(!za(run)) QT^=1;
zg[QT].push_back(u);
}
Qq(zg[0],zg[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qy()<qb&&qa.qk>ql;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z3;
for(int u:topo){
auto& qf=qZ[u];
for(int i=int(qf.size())-1;i>0;--i) swap(qf[i],qf[za(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qO(qc);
if(qa.qk>ql) qO(qX(qc,back,0));
}
for(int it=0;qa.qk>ql&&qy()<qb;++it){
if(!q7.empty()){
zO work(q7);
work.z0(min(qb,qy()+.08),12);
if(qa.qk>ql) bandSearch(q7,4,qb);
if(qa.qk>ql&&qy()<qb)
Qp(q7,14+it%3*5,160,it%2,1e11,0.,min(qb,qy()+.25),true);
if(qa.qk<=ql)return;
for(int t=0;t<4&&qy()<qb;++t) remix(q7,qb,0);
}
if(qa.qk<=ql)return;
qE qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z3[u]:pre[u];
if(!q2.empty()) qt[u]=q2[za(q2.size())];
}
qE qc=contract(qt,back,unique);
qO(qc);
for(int dir=0;dir<2;++dir){
qE qv=qX(qc,dir,0);
qO(qv);
if(qa.qk<=ql)return;
if(!qv.empty()&&qy()<qb){
zO repair(qv);
repair.z0(min(qb,qy()+.04),8);
}
}
}
}
qE bundles(const qE& Qe,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qc;
double center;
bitset<qB> in,qT,qd;
};
vector<Block> q8(n);
int zV[qB],Qr[qB];
for(int k=0;k<n;++k){
int u=Qe[k];
zV[u]=u;
Qr[u]=k;
auto& b=q8[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qT=q4[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zr[u][v].qr/max(1.,Q+88000.*(n-1))-zr[u][v].zw*rho);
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
double zA=qL-.5*(row+col);
double zJ=zA+.27*qL+jitter*(z9()-.5);
zJ-=.12*abs(Qr[u]-Qr[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z3=(x.qd|y.qd)&~all;
if((pre&z3).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z3.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qT=pre;x.qd=z3;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q8[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qX(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qy()>=stop)return;
double begin=qy();
int tries=0;
static int ban[qB][qB];
static int qz=0;
double denom=1./max(1,Q+qa.qf.qr);
double out[qB]={},in[qB]={};
auto w=[&](int u,int v){
Link z=zr[u][v];return z.qr*denom-z.zw*rho;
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
double qn=heat/n;
int Qi[qB]={},Zc=0;
qE qe=ans;
double qT=qa.q1();
static float qo[qB][qB];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qo[i][j]=w(i,j);
static float qs[qB][qB];
vector<pair<int,int>> touched;
auto zp=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qs[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qs[u][v]=0;qo[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qe[k-1],v=qe[k];
if(!qs[u][v])touched.push_back({u,v});
qs[u][v]+=.064/n;qo[u][v]=w(u,v)-qs[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q6=6;
zO QE(ans);
double QC=0;
while(qy()<stop){
double rent=0;
if(QS>1){
qT=QE.value.q1()-QC;
rent=(QS-1)*zn*clamp(6.2*(stop-qy())/(stop-begin)-.54,0.,1.);
}
zO r=QE;
double z1=QC,zC=0;
qE branch;
double zB=-1e90;
double zz=qa.q1();
++tries;++qz;
int op=0;
double ticket=z9()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+za(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=za(2);
double zu=qn*(.3+z9())*(1.25-.82*(qy()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=za(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zy[list[za(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=za(n+1-l);
if(za(2))cut+=l;
}
for(int z=op==1?2+za(14):0;z>0;--z){
int k=1+za(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=ql+ql/800;
r.qx=3;
if(n>=60&&tries%41==16&&qy()+.007<stop){
auto shiftPair=[&](){
int x=clamp(cut,1,n-1);
const auto& near=outE[qe[x-1]];
int y=(near.empty()||!za(4))?za(n):r.zy[near[za(min(9,int(near.size())))]];
if(x>y)swap(x,y);
if(y-x<4)return;
int a=max(0,x-3-za(18)),b=x+za(min(15,(y-x)/2));
int c=y-za(min(16,(y-x)/2)),d=min(n,y+4+za(18));
if(a>=b||b>=c||c>=d)return;
int sz=b-a,len=d-c,Zh=c-b,lo=0,hi=n,must=0;
int need[42]={},block[42]={};
for(int k=b;k<c;k++){
int u=qe[k];lo=max(lo,Lo[u]+b-k);hi=min(hi,Hi[u]+b-k);
for(int v:pre[u])if(r.zy[v]<b)must=max(must,r.zy[v]-a+1);
}
for(int k=c;k<d;k++)for(int v:pre[qe[k]]){
if(r.zy[v]<b)need[k-c]=max(need[k-c],r.zy[v]-a+1);
else if(r.zy[v]<c)block[k-c]=1;
}
struct Cell{double merit[3];int from[3];};
static Cell G[42][42][2];
double wt=zn*min(QS,16.);
for(int i=0;i<=sz;i++)for(int j=0;j<=len;j++)for(int h=0;h<=1;h++){
Cell& q=G[i][j][h];fill_n(q.merit,3,-1e80);
int done=a+i+j+h*Zh;
auto take=[&](int t,int l,int e,int z,int zY,int stop,zc Zg){
auto& old=G[l][e][z];
double qi=-1e75;int id=-1;
if(!l&&!e&&!z)qi=qo[r.at(a-1)][zY],id=0;
if(l&&old.merit[0]+qo[qe[a+l-1]][zY]>qi)
qi=old.merit[0]+qo[qe[a+l-1]][zY],id=0;
if(e&&old.merit[1]+qo[qe[c+e-1]][zY]>qi)
qi=old.merit[1]+qo[qe[c+e-1]][zY],id=1;
if(z&&old.merit[2]+qo[qe[c-1]][zY]>qi)
qi=old.merit[2]+qo[qe[c-1]][zY],id=2;
if(id<0)return;
zc zk=r.qR[a+l].zk-r.qR[a].zk+r.qR[c+e].zk-r.qR[c].zk+z*(r.qR[c].zk-r.qR[b].zk);
q.merit[t]=qi-zk*Zg*wt+(done==d?qo[stop][r.at(d)]:0);
q.from[t]=id;
};
if(i){
int u=qe[a+i-1];
if(Lo[u]<done&&Hi[u]>=done-1)take(0,i-1,j,h,u,u,zt[u].zK);
}
if(j&&i>=need[j-1]&&h>=block[j-1]){
int u=qe[c+j-1];
if(Lo[u]<done&&Hi[u]>=done-1)take(1,i,j-1,h,u,u,zt[u].zK);
}
if(h&&i>=must&&done-Zh>=lo&&done-Zh<=hi)
take(2,i,j,0,qe[b],qe[c-1],r.qR[c].zK-r.qR[b].zK);
}
for(int k=0;k<3;k++){
if(G[sz][len][1].merit[k]<-1e70)continue;
qE qv=qe;
for(int i=sz,j=len,h=1,t=d,s=k;t>a;){
int q=G[i][j][h].from[s];
if(s==0)qv[--t]=qe[a+ --i];
else if(s==1)qv[--t]=qe[c+ --j];
else {h=0;t-=Zh;copy(qe.begin()+b,qe.begin()+c,qv.begin()+t);}
s=q;
}
Sol z=eval(qv);
if(z.qk<=ql&&z.q1()-zp(qv)>max(zB,qT-.077/n)){
qO(qv);zC=zp(qv);branch=qv;zB=z.q1()-zC;
}
}
};
shiftPair();
}
if(QS>1||(!narrow&&za(8))){
struct Q9{
zO r;
int Ql;
double qx;
};
struct Pick{
zP m;Sol v;
int qd,who,u,vv;
double qL,tax;
};
vector<Q9> qU,QD;
qU.reserve(10);QD.reserve(10);
qU.push_back({QE,cut,QC});
double QX=.81+.14*z9();
int Qj=4+za(4);
static int Qb[qB][qB];
for(int z=0;z<min(Qw,17)&&qy()<stop;z++){
Pick top[10];int num=0;
double qp=qT-.24/n;
for(int j=0;j<int(qU.size());j++){
auto& qG=qU[j];auto& p=qG.r;
int k=qG.Ql;
Qb[p.at(k-1)][p.at(k)]=qz;
double zf=p.value.q1()-qG.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qz)return;
zc Qf=mode==0?0:zS(p.qR[b]-p.qR[a],p.qR[d]-p.qR[b]);
if(mode&&p.value.qk+Qf>ql)return;
double q=zf+qo[l][y]+qo[m][t]+qo[h][x]-qo[l][x]-qo[m][y]-qo[h][t]-Qf*zn;
double val=q+QX*loss(u,v)-rent*(p.value.qk+Qf-QE.value.qk);
if(val+.3*zu<=qp)return;
val+=.3*zu*z9();
if(val<=qp)return;
int zy=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zy=r;break;}
if(zy<num&&val<=top[zy].qL)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qk+Qf,p.value.qf+zr[l][y]+zr[m][t]+zr[h][x]-zr[l][x]-zr[m][y]-zr[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qx+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t];
if(zy==num)num=min(num+1,Qj);
while(zy&&top[zy-1].qL<val){top[zy]=top[zy-1];zy--;}
top[zy]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qp=top[num-1].qL;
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
if(k)for(int v:outE[p.qH[k-1]]){
add(p.zy[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zy[v],false);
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
int i=p.zy[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zy[u]+1;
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
if(zq)enumerate(integral_constant<int,0>{});
else if(qj)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qU[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qL=p.v.q1()-p.tax-rent*(p.v.qk-QE.value.qk);
if(qL>max(zB,qT-.16/n)){zB=qL;branch=row.qH;zC=p.tax;}
}
if(qa.q1()>zz+1e-12)break;
qU.swap(QD);
}
}else
for(int t=0;t<Qw&&qy()<stop;t++){
zP qi{};
Sol qv;
double high=-1e9,zv=-(t?.62:.48)/n;
int qd=-1;
double ze=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zP QV{};
double bias=.019/n;
auto qP=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qz||ban[y][q]==qz)return;
double zA=qo[l][u]+qo[y][q]-qo[l][x]-qo[z][q];
if(b==c)zA+=qo[z][x]-qo[y][u];
else zA+=qo[z][r.qH[b]]+qo[r.qH[c-1]][x]-qo[y][r.qH[b]]-qo[r.qH[c-1]][u];
zE X=r.qR[b]-r.qR[a],Y=r.qR[c]-r.qR[b],Z=r.qR[d]-r.qR[c];
zc dc=zS(X,Y+Z)+zS(Y,Z);
zc qk=r.value.qk+dc;
if(qk>r.Qk)return;
double qr=zA-zn*(dc+3*(max(0LL,qk-ql)-max(0LL,r.value.qk-ql)));
if(qr<=zv)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qz)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qz||ban[r.qH[c-1]][x]==qz)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double qm=qr+min(floorGap,weak)*credit+zu*z9();
Sol v;
if(qm+bias<high||qm<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qm>ze){
third=qu;qu=ze;ze=qm;QV=m;ins=v;send=carry;
}else if(qm>qu){third=qu;qu=qm;}
else third=qm;
};
const int H=close?2:za(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zc)return;
Qi[i]=Zc;ze=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qH[a-k]]<b-k)break;
qP({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qH[a+k]]>a)continue;
qP({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qH[b-k-1]]<b-1)continue;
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
if(ze>-1e8){
double merit=ze+min(bias,.23*(ze-qu+(close?0:ze-third)));
if(merit>high){
high=merit;qi=QV;qv=ins;qd=send;
zv=max(zv,high-bias-floorGap*credit-zu);
}
}
};
++Zc;
int rad=narrow?17:close?7:za(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zy[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zy[v]+1);if(!--cnt)break;}}
if(!qi.end)break;
for(int k:{qi.zY,qi.Q5,qi.QL,qi.end})ban[r.at(k-1)][r.at(k)]=qz;
auto [a,b,c,d]=qi;
auto qx=[&](int k){return qs[r.at(k-1)][r.at(k)];};
z1-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qi,qv);
z1+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.q1()>zz+1e-12){break;}
if(t>=1&&r.value.qk<=ql&&r.value.q1()-z1>zB&&r.value.q1()-z1>qT-.175/n){
zB=r.value.q1()-z1;zC=z1;branch=r.qH;
}
if(r.value.q1()<zz-1./n)break;
cut=qd;
}
if(!qj&&tries%87==0)zF(ans,r.qH,za(2),stop);
bool win=qa.q1()>zz+1e-12;
if(win){zX=0;q6=max(6,q6-2);}
else if(++zX%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zB>qT?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qe=ans;QE=zO(ans);QC=zp(ans);qT=qa.q1()-QC;
}else if(zB+zC>zz-.86/n&&zB>qT+drift*log(z9())){
qe=move(branch);qT=zB;QC=zC;QE=zO(qe);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qi=-1e9;
for(int x=0;x<25;x++){
int j=1+za(n-1),u=qe[j-1],v=qe[j];
double s=(.04/n+loss(u,v))/(1+30*n*qs[u][v]);
if(s>qi){qi=s;k=j;}
}
bump(k);
}
QC=zp(qe);qT=QE.value.q1()-QC;
}
}
reset();
}
void search(){
if(QI()){Qn=true;return;}
const double hard=zL-.015;
double qg=min(hard,max(qy()+.75,zL*.35));
if(!qj) QB(min(hard*.2,qy()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qj)qg=hard-.02;
if(range>=n*95&&(qj||zq))qg=min(qg,qy()+.61);
if(qa.qk>ql) rescue(hard);
if(qa.qk>ql||qy()>=qg)return;
QR();
if(qj){
qO(matching(max(1.,Q+91000.*(n-1)),0.,0.,qg*.28));
if(zq){
for(int t=0;t<3&&!Qn&&qy()<qg*.30;++t){
int denom=max(1,Q+qa.qf.qr);
qO(matching(denom,0.,0.,min(qg*.30,qy()+.29)));
if(Q+qa.qf.qr==denom)break;
}
}
}
if(Qn)return;
zO Zb(ans);
Zb.z0(min(qg,qy()+.14),16);
if(zq&&qj) zM(min(qg,qy()+.65));
int z4=0;
for(int u=0;u<n;++u) z4+=Hi[u]-Lo[u];
bool zB=!qj&&z4<75*n;
qE Qh=q7;
if(!qj&&z6.qk<ql-ql/200){
for(int q5=0;q5<4&&qy()<qg*.13;++q5){
qE qc=bundles(q5<2?q7:ans,.02+q5*.019,q5%2);
if(eval(qc).qk>ql)continue;
zO zx(qc);
qO(qc);
zx.z0(min(qg,qy()+.023),5);
zF(ans,zx.qH,q5%2,min(qg,qy()+.012));
}
}
double QY=qa.q1();
int zX=0;
for(int qq=0;qy()<qg;++qq){
if(qa.q1()>QY+1e-8){QY=qa.q1();zX=0;}
else ++zX;
if(zX>=5&&qy()>.94&&(n<=68||z4<=9*n))break;
bool qY=!zq&&z6.qk>=ql-ql/200;
if(zB&&!qY&&qy()<qg){
int w=qq%3==0?15:qq%3==1?10:22;
int Qj=min(qq%3==0?620:470,148000/n);
qE zx=Qp(ans,w,Qj,qq%2,qq%3==1?.72:1.,qq%3==1?.2:.78,
min(qg,qy()+.50),true);
if(eval(zx).qk<=ql){
zO tune(zx);
tune.z0(min(qg,qy()+.03),5);
}
}
if(!qj&&qy()<qg){
int w=qY?5:(qq%3==0?4:qq%3==1?7:9);
bandSearch(ans,w,min(qg,qy()+(qY?.25:.12)));
}
if(qY&&!qj&&qy()<qg){
int qD=qq%3==0?14:qq%3==1?21:10;
int qA=min(520,106000/n);
Qp(qq%3==0?q7:ans,qD,qA,qq%2,
max(1.,marginal*(qq%2?.90:1.04)),qq%3==0?.0:.35,
min(qg,qy()+.49),true);
}
if(qq&&!qj){
double qb=min(qg,qy()+.035);
for(int k=0;k<3&&qy()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zq&&qj&&qq) zM(min(qg,qy()+.15));
qE old=ans;
qE qc=ans;
if(qq%4==2&&(qY||qj||qq>4)){
qE qu=(!qY&&!qj)?
bundles(q7,.1,za(2)):qX(q7,za(2),.6+z9()*2.);
Sol v=eval(qu);
if(v.qk<=ql){
qO(qu);
qc=move(qu);
} else if(qY) qc=q7;
}
if(qq&&qj&&qq%3==1){
qE qu=matching(max(1,Q+qa.qf.qr),zq?0.:5.,.02*z9(),min(qg,qy()+.12));
if(eval(qu).qk<=ql){
qO(qu);
qc=move(qu);
}
}
zO work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zq&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qj) slice*=.45;
if(zB&&!qY) slice*=.68;
double reserve=qj?0.:.10;
Za(work,min(qg-reserve,qy()+slice),qq);
if(!qj&&qy()<qg){
double qb=min(qg,qy()+.050);
zF(ans,work.qH,qq&1,qb);
zF(ans,Qh,!(qq&1),qb);
zF(ans,old,qq&1,qb);
Qh=work.qH;
}
if(qy()>=qg-reserve-.001&&reserve>0){
bandSearch(ans,4,qg);
break;
}
zO polish(ans);
polish.z0(min(qg,qy()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qk<=ql)Zf(zL-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
