#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qG = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qv = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zI = 4.30;
double qx(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zq(int count){ return (uint64_t(rng())*count)>>32; }
double z7(){ return (rng()+0.5)/4294967296.; }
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
zg qU(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zg value=0;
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
} zp;
struct Link{
int qq=0,zt=0;
Link operator+(Link b) const{ return{qq+b.qq,zt+b.zt}; }
Link operator-(Link b) const{ return{qq-b.qq,zt-b.zt}; }
};
struct zB{
zg zA=0,zZ=0;
zB operator+(zB b) const{ return{zA+b.zA,zZ+b.zZ}; }
zB operator-(zB b) const{ return{zA-b.zA,zZ-b.zZ}; }
};
zg zQ(zB a,zB b){ return b.zA*a.zZ-a.zA*b.zZ; }
int n,Q,Lo[qv],Hi[qv];
zg qk,zh;
double zn;
zB zv[qv];
Link zo[qv][qv];
qG pre[qv],zD[qv],topo;
bitset<qv> qO[qv],succs[qv];
bool qh=true,zm=true;
struct Sol{
zg qi=INF;
Link qe;
double q9() const{
return log(max(1e-100,double(Q+qe.qq))) - qi*zn - qe.zt*rho;
}
bool beats(const Sol& qw) const{
if(qi==INF)return false;
if(qi>qk||qw.qi>qk)return qi<qw.qi;
return q9()>qw.q9()+1e-13;
}
};
Sol qa,z4;
qG ans,q5;
bool readProblem(){
n=zp.qU();
if(n<1||n>=qv)return false;
zg Q4=zp.qU();
qk=zp.qU();
zn=1./qk;
for(int i=0;i<n;++i){
Q+=zp.qU(true);
zv[i]={zp.qU(),zp.qU()};
zh+=Q4*zv[i].zZ+zp.qU()*zv[i].zA;
if(zQ(zv[i],zv[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].qq=zp.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].zt=zp.qU(true);
int m=zp.qU();
qh=(m==0);
while (m--){
int u=zp.qU()-1,v=zp.qU()-1;
zD[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zp.qU()-1;
Hi[u]=zp.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qO[u].count()));
for(int v:zD[u]){
qO[v]|=qO[u];
qO[v].set(u);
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
Sol eval(const qG& qc){
if(int(qc.size())!=n)return{};
Sol value{zh,{}};
zg context=0;
bitset<qv> Qj;
int q7=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qi+=context*zv[u].zZ;
context+=zv[u].zA;
value.qe=value.qe+zo[q7][u];
q7=u;
}
return value;
}
void qR(const qG& qc){
Sol v=eval(qc);
if(v.qi<z4.qi){
z4=v;
q5=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qy(n),q4(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qy[i]|=1<<u;
}
for(int qt=1;qt<=all;++qt)
q4[qt]=q4[qt&(qt-1)]+zv[__builtin_ctz(qt)].zA;
tail[all]=0;
for(int qt=all-1;qt>=0;--qt){
for(int s=qy[__builtin_popcount(qt)]&~qt;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qt))
tail[qt]=min(tail[qt],tail[qt|(1<<u)]+q4[qt]*zv[u].zZ);
}
}
qG zy;
int qt=0;
for(int k=0;k<n;++k){
for(int s=qy[k]&~qt;s;s&=s-1){
int u=__builtin_ctz(s),qd=qt|(1<<u);
if(!(qK[u]&~qt)&&tail[qt]==tail[qd]+q4[qt]*zv[u].zZ){
zy.push_back(u);
qt=qd;
break;
}
}
}
qR(zy);
if(n>11)return false;
zy.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qT)->void{
if((++calls&4095)==0&&qx()>zI*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qR(zy);
return;
}
for(int s=qy[zy.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qd=z3|(1<<u);
zg qi=cur.qi+q4[z3]*zv[u].zZ;
if(qK[u]&~z3||qi+tail[qd]>qk)continue;
zy.push_back(u);
visit(visit,qd,{qi,cur.qe+zo[qT][u]},u);
zy.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qG qW(const qG& hint,bool qg,double focus){
vector<int> z8(n),rel(n),QE(n),qP(n),z6(n);
for(int k=0;k<n;++k){
int u=hint[k];
z6[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
z8[u]=qg?n-1-Lo[u]:Hi[u];
++QE[z8[u]];
qP[u]=(qg?zD[u]:pre[u]).size();
}
for(int i=0,zz=0;i<n;++i){
zz+=QE[i];
QE[i]=i+1-zz;
}
qG result;
int q7=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qj=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||z8[u]>bound)continue;
Link zP=qg?zo[u][q7]:zo[q7][u];
double bid=-double(z6[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qq/qm-rho*zP.zt)+.04*z7());
if(bid>qj){qj=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:zD[pick])) --qP[v];
for(int j=i+1;j<z8[pick];++j) --QE[j];
result.push_back(pick);
q7=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qG cover(bool qg=false){
qG qu(n,-1),Qd(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qg?pre[u]:zD[u])) if(Qd[v]!=qA){
Qd[v]=qA;
if(qu[v]<0||self(self,qu[v],qA)){
qu[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qu;
}
qG contract(qG qu,bool qg,bool& unique){
vector<zB> size(zv,zv+n);
vector<qG> q6(n);
for(int i=0;i<n;++i) q6[i]={i};
qG qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q6[v].empty()){
zg zx=u<0?0:zQ(size[u],size[v]);
if(u<0||(qg?zx>0:zx<0)){
u=v;
tie=false;
} else if(!zx) tie=true;
}
if(tie) unique=false;
auto& dest=qu[u]<0?qV:q6[qu[u]];
dest.insert(dest.end(),q6[u].begin(),q6[u].end());
q6[u].clear();
if(qu[u]>=0) size[qu[u]]=size[qu[u]]+size[u];
for(int& p:qu) if(p==u) p=qu[u];
}
if(qg) reverse(qV.begin(),qV.end());
return qV;
}
void Qq(const qG& a,const qG& b,double zk,int Qu){
if(a.empty()||b.empty()||qx()>=zk)return;
const qG* zd[2]={&a,&b};
int QR[qv],where[qv],qK[qv]={};
int count[2]={int(a.size()),int(b.size())};
zg zA[2][qv]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zd[s])[j];
QR[u]=s;
where[u]=j;
zA[s][j+1]=zA[s][j]+zv[u].zA;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zz=(count[0]+1)*stride;
struct Step{ zg qJ; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zz);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zM=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zd[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qK[u]>zM-index||grid[to].low==INF)continue;
zg qs=zv[u].zZ*(zA[0][i]+zA[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qP++]={qs,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qv=qk-zh-grid[0].low;
qG qc;
for(int at=0;at!=zz-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qv<0)return;
vector<array<double,2>> value(zz);
double zH=1,low=1,high=0;
for(int it=0;it<Qu&&qx()<zk;++it){
double qm=max(1,Q+qa.qe.qq);
auto zP=[&](int u,int v){ return zo[u][v].qq/qm-zo[u][v].zt*rho; };
for(int at=zz-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& za=grid[x.to];
double future=za.qP ? -1e100:0.;
for(int h=0;h<za.qP;++h)
future=max(future,zP(x.u,za.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qJ*zn;
}
}
int q7=n;
zg qL=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zz-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zP(q7,cell.move[1].u)>value[at][0]+zP(q7,cell.move[0].u);
if(cell.move[k].qJ>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qJ;
q7=x.u;
qc.push_back(q7);
at=x.to;
}
qR(qc);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qq==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qG zl,const qG& qd){
int a[3][qv],l[3]={},id[qv],at[qv],need[qv][3]={};
zg sum[3][qv]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zl[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zv[u].zA;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zZ=1;
for(int pass=0;pass<9&&qx()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zI*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zg t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qj=dp[z%M][i];qj=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zo[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qm-e.zt*rho;
if(d>qj){qj=d;from[z][i]=j;}
}
qj-=(t-zv[u].zA)*zv[u].zZ*zn*zZ;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qG q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qR(q);
if(r.qi>qk){zZ*=10;continue;}
if(zZ>1)return false;
if(qm==Q+r.qe.qq)return true;
qm=max(1,Q+r.qe.qq);
}
return false;
}
double qp[2][qv],QW=1;
bool pr;
static float regret[qv][qv];
template<class F>void probe(F qF,bool rev,double stop){
static unsigned short freq[qv][qv];
static float S[qv][qv];
memset(regret,0,sizeof regret);
memset(freq,0,sizeof freq);
int out[qv][4],in[qv][4];
for(int i=0;i<n;i++)for(int j=0;j<n;j++)S[i][j]=i==j?-1.e6:qF(i,j)*n;
for(int i=0;i<n;i++)for(int b=0;b<2;b++){
float top[4]={-1.e5,-1.e5,-1.e5,-1.e5};
auto p=b?in[i]:out[i];
fill(p,p+4,-1);
for(int j=0;j<n;j++){
float x=b?S[j][i]:S[i][j];if(x<=top[3])continue;
int h=3;while(h&&x>top[h-1]){top[h]=top[h-1];p[h]=p[h-1];--h;}
top[h]=x;p[h]=j;
}
}
for(int t=0;t<n*2&&qx()<stop;t++){
int Qc=t%n,g[9]={Qc},m=1;
auto add=[&](int v){
if(v>=0&&m<9&&find(g,g+m,v)==g+m)g[m++]=v;
};
for(int d=0;d<4;d++)add(t>=n?in[Qc][d]:out[Qc][d]);
for(int d=0;d<4;d++)for(int j=1;j<min(5,m);j++)add(t<n?in[g[j]][d]:out[g[j]][d]);
for(int d=0;d<4;d++)add(t<n?in[Qc][d]:out[Qc][d]);
if(m<4)continue;
int req[9]={},zD[9]={},qt=(1<<m)-1;
float w[9][9],qj[9][9];
for(int i=0;i<m;i++)for(int j=0;j<m;j++){
int u=g[i],v=g[j];
if(i!=j&&(qO[u][v]||Lo[u]>=Hi[v])){
int a=rev?j:i,b=rev?i:j;
req[a]|=1<<b;zD[b]|=1<<a;
}
w[i][j]=max(0.f,S[u][v]);qj[i][j]=-1.e7;
}
float A[512][9],B[512][9];
for(int s=1;s<=qt;s++){
for(int z=s;z;z&=z-1){
int i=__builtin_ctz(z),q=s^(1<<i);
float x=q?-1.e7:0,y=x;
for(int r=q;r;r&=r-1){
int j=__builtin_ctz(r);
x=max(x,A[q][j]+w[j][i]);y=max(y,B[q][j]+w[i][j]);
}
A[s][i]=(zD[i]&q)?-1.e7:x;B[s][i]=(req[i]&q)?-1.e7:y;
}
}
float opt=*max_element(A[qt],A[qt]+m);
for(int s=1;s<qt;s++){
int q=qt^s;bool ok=true;
for(int z=s;z;z&=z-1)if(req[__builtin_ctz(z)]&q){ok=false;break;}
if(!ok)continue;
for(int z=s;z;z&=z-1){
int i=__builtin_ctz(z);
for(int r=q;r;r&=r-1){
int j=__builtin_ctz(r);
qj[i][j]=max(qj[i][j],A[s][i]+B[q][j]);
}
}
}
for(int i=0;i<m;i++)for(int j=0;j<m;j++){
int u=g[i],v=g[j];if(S[u][v]<-.22)continue;
regret[u][v]+=clamp(opt-w[i][j]-qj[i][j],0.f,.21f);
freq[u][v]++;
}
}
for(int i=0;i<n;i++)for(int j=0;j<n;j++)
regret[i][j]/=n*(.4+freq[i][j]);
}
template<class F>void QA(F c,double Qx,int Qu,double q7){
double QY[2][qv]={};
for(int h=0;h<Qu&&qx()<q7;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qj[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QY[1-a][j];
if(q<=qj[9])continue;
int k=9;
while(k&&q>qj[k-1])qj[k]=qj[k-1],k--;
qj[k]=q;
}
double v=qj[9];
for(int k=8;k>=0;k--)v+=(qj[k]-v)*Qx;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qp,QY,sizeof QY);
}
void braid(qG zl,const qG& qd,int qB,double zZ,double qb,bool rev,double Q2){
int m=zl.size();
if(m<2||m>96||qx()>=qb)return;
int nx[qv],id[qv],z8[qv],Qa[qv],Qt[qv]={};
qG zd[96];
zB suf[qv];
for(int i=0;i<m;i++){
auto& l=zd[i];
for(int u=zl[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q7=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q7;id[u]=i;
z8[u]=rev?n-1-Lo[u]:Hi[u];
Qa[u]=rev?n-1-Hi[u]:Lo[u];
zB a=zv[u];if(rev)swap(a.zZ,a.zA);
suf[u]=suf[q7]+a;Qt[u]=Qt[q7]+1;q7=u;
}
}
static zg D[qv][qv],qJ[qv][qv];
static double link[qv][qv];
double qm=max(1,Q+max(qa.qe.qq,60000*(n-1)));
zg zc=zh;
for(int i=0;i<m;i++)for(int u:zd[i]){
zc+=(suf[u].zA-suf[nx[u]].zA)*suf[nx[u]].zZ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qO[x])[y]||Qa[x]>=z8[y])return INF;
return D[nx[x]][y]+(suf[x].zA-suf[nx[x]].zA)*suf[y].zZ;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zc+=D[zd[i][0]][zd[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zo[v][u]:zo[u][v];
link[u][v]=e.qq/qm-e.zt*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?qO[j][i]:qO[i][j])||Qa[i]+1>z8[j]||Qa[j]>z8[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qp[0][i]+qp[1][j]);
if(qx()+.1<qb){
probe([&](int u,int v){
if((rev?succs[u]:qO[u])[v]||Qa[u]+1>z8[v]||Qa[v]>z8[u]+1)return -1e7;
return link[u][v]-.54*(qp[0][u]+qp[1][v])+.027/n;
},rev,min(qb,qx()+.062));
for(int u=0;u<n;u++)for(int v=0;v<n;v++)link[u][v]-=.45*regret[u][v];
}
}
static double A[qv][qv],Z[qv][qv],P[qv][qv];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zn*n*zZ;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:qO[p])[q]||Qa[p]+1>z8[q]||Qa[q]>z8[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,q7;zg qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qB*n);
State first{};first.alt=nil;first.top={0,-1,n,zc};
for(int i=0;i<m;i++)first.Qz[i]=zd[i][0];
vector<State> qS(1,first),zR;
int size=1;while(size<2*m*qB)size*=2;
vector<int> qA(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qB);
uint64_t QN[qv],zu=67438199;
for(int i=0;i<n;i++){zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;QN[i]=zu;}
double Zd=zZ*zn;
double bias[qv];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q2/n;
for(int k=0;k<n;k++){
if(qx()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qz;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z8[a[i]]<=k){
if(Qh!=-1||z8[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qa[u]>k)continue;
bool ok=true;
for(int v:(rev?zD[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qk?p.top.val+link[p.top.q7][u]:-1e90;
double y=p.alt.qs+c<=qk?p.alt.val+link[p.alt.q7][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qT,u,q.qs+c};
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
if(int(buf.size())>qB){
nth_element(buf.begin(),buf.begin()+qB,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qB);
}
zR.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zR[j];
t=qS[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->q7});e->qT=hist.size()-1;
}
}
qS.swap(zR);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qG qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QH(){
qG ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qW(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qk;
if(smallProblem())return true;
qG qu=cover();
qG qd(n,-1),zl;
for(int u=0;u<n;++u){
if(qu[u]<0) zl.push_back(u);
else qd[qu[u]]=u;
}
if(zl.size()==1)return qa.qi<=qk;
if(zl.size()==3&&weave(zl,qd))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zl.size()>=4&&int(zl.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zl.size();
int qB=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qx()<1.6;z++){
braid(zl,qd,z?qB:qB/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zl.size()==2){
qG zd[2];
for(int s=0;s<2;++s)
for(int u=zl[s];u>=0;u=qd[u]) zd[s].push_back(u);
Qq(zd[0],zd[1],min(zI*.65,qx()+.25),22);
}
if(zm)return false;
qG z6(n);
for(int k=0;k<n;++k) z6[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zI*.25;++mode){
bool back=mode%2;
qG forest(n,-1);
if(mode==0) forest=qu;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?zD[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z6[p]<z6[old]:z6[p]>z6[old])) old=p;
}
}
bool unique=false;
qG qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z6[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qk&&unique)return true;
if(v.qi>qk){
qR(qW(qc,back,0));
qR(qW(qc,!back,0));
}
if(qa.qi<=qk&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zv[x],zv[y])>0;});
qR(qW(ql,false,0));
qR(qW(ql,true,0));
return false;
}
bool Qo=false;
qG matching(double qm,double zZ,double noise,double qb,const vector<qG>& pieces={}){
const bool q2=!pieces.empty();
int m=q2?int(pieces.size()):n+1;
auto expand=[&](const qG& qd){
qG qc;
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
Link e=zo[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zt-e.qq/qm;
continue;
}
double w=rho*zo[u][v].zt-zo[u][v].qq/qm;
if(u<n&&v<n){
if(qO[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zZ*max(0LL,-zQ(zv[u],zv[v]))*zn;
}
qs(u,v)=w+noise*z7()/n;
}
vector<int> zU(m,-1),qd(m,-1),qT(m);
vector<double> zi(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zs=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zF=-1;
double QJ=0;
while (u!=-1){
double zc=u==QG?0:QJ-qs(u,qd[u])+zi[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zc+qs(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qT[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zU[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zs+1e-12)return false;
QJ=qD[v];
done[v]=1;
zF=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qD[j]-QJ;
while (zF>=0){
u=qT[zF];
zU[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qb)return{};
if(!augment(row))return{};
}
if(zm&&zZ==0&&noise==0&&qm==Q+qa.qe.qq){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zo[qc[i-1]][qc[i]];
internal+=rho*e.zt-e.qq/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qw)->void{
if(qx()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z4.qi*zn;
if(Q1<=qa.q9()+1e-12)return;
vector<int> cycle;
bitset<qv> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qj[u];u=qd[u]){
Qj.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qR(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zi;
int QM=0;
for(int u:cycle){
if(qx()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zs=qs(u,v)-zi[v]+Q1-qa.q9();
if(augment(u,zs)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zi=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q2&&leafBound<=qa.q9()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z5(m,-1);
int zj=0;
for(int i=0;i<m;++i) if(z5[i]<0){
for(int j=i;z5[j]<0;j=qd[j]) z5[j]=zj;
++zj;
}
priority_queue<Join> Q3;
auto qN=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qd[u],y=qd[v];
Q3.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zj>1){
if(qx()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z5[u]==z5[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qd[u],qd[v]);
--zj;
for(int i=0;i<m;++i){ qN(u,i);qN(v,i); }
}
return expand(qd);
}
void zJ(double qb){
if(n<12)return;
vector<double> z6(n);
qG cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qb;++iter){
double qm=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zq(min(n,120)));
int center=zq(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zo[u][v].qq/qm-rho*zo[u][v].zt);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z7();
switch (iter%4){
case 0: z+=3.*zP(u,v);break;
case 1: z-=2.*max({zP(u,pivot),zP(pivot,u),zP(v,pivot),zP(pivot,v)});break;
case 2: z+=zP(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z6[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z6[a]<z6[b];});
bitset<qv> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qG> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qR(matching(qm,0.,0.,min(qb,qx()+.014),QO));
}
}
struct Node{
zg zA,zX;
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
return qa.qi<=qk&&upperLog<=qa.q9()+1e-11;
}
void zf(vector<Node>& qZ,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QL=[&](const qG& zy,zg=INF){
if(qM) qR(qG(zy.rbegin(),zy.rend()));
else qR(zy);
};
int end=qZ.size()-1;
qZ[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qE=qZ[i];
int qR=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(qZ[x.to].zX==INF)continue;
x.qJ+=qZ[x.to].zX;
qE.zX=min(qE.zX,x.qJ);
qe[qR++]=x;
}
qE.end=qR;
for(int j=qE.begin;j<qE.end;++j) qe[j].qJ-=qE.zX;
}
if(qZ[0].zX>=INF)return;
const zg Ql=qk-zh-qZ[0].zX;
qG qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qJ) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qk-Ql);
if(Ql<0)return;
vector<zg> QF(qZ.size(),INF);
QF[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qE=qZ[i];
int begin=qE.begin;
qE.begin=z3;
if(QF[i]<=Ql) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zg qs=QF[i]+x.qJ;
if(qs>Ql)continue;
QF[x.to]=min(QF[x.to],qs);
qe[z3++]=x;
}
qE.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qq);
auto zE=[&](int u,int v){
if(qM) swap(u,v);
return zo[u][v].qq/qm-rho*zo[u][v].zt;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qx()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qx()>=qb)return;
const auto& qE=qZ[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qj=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qj=max(qj,qe[p].value+zE(x.u,qe[p].u));
x.value=qj-lambda*zn*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zO=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qE=qZ[i];
int Qn=qE.begin;
double qj=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qj){qj=d;Qn=p;}
}
const auto& x=qe[Qn];
zO+=x.qJ;
qq+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Ql;
qc.clear();
int q7=n;
for(int i=0;i!=end;){
const Node& qE=qZ[i];
int Qn=-1;
double qj=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zE(q7,qe[p].u);
if(d>qj&&qe[p].qJ<=left){
qj=d;
Qn=p;
}
}
auto& x=qe[Qn];
qc.push_back(x.u);
left-=x.qJ;
q7=x.u;
i=x.to;
}
QL(qc,qk-left);
if(full){
double bound=log(qm)-1.+Q/qm+qq
+zn*(double(Ql)-qk-lambda*zO+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Ql&&(lambda==1||zO==Ql) &&
qm!=max(1,Q+qa.qe.qq)&&pass<4){
qm=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Ql){
lo=lambda; lowGain=qq; lowCost=zO;
} else{
hi=lambda; highGain=qq; highCost=zO;
if(lambda==1||zO==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qx()>=qb||Ql==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qk-Ql)*zn;
double zF=qa.q9()-q0;
struct Label{ double zE; zg money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qT,zg cash,double qF)->void{
if((++calls&2047)==0&&(qx()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qF>zF+1e-12){
QL(qc);
zF=qa.q9()-q0;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qZ[qE].begin;p<qZ[qE].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zE(qT,x.u)+x.value;
if(qF+value+(lambda-1)*cash*zn<=zF+1e-12)continue;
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
double zG=qF+zE(qT,x.u)-x.qJ*zn;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zE>=zG){dominated=true;break;}
if(z.money<=rest&&z.zE<=zG) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zG,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zG);
qc.pop_back();
}
};
explore(explore,0,n,Ql,0.);
}
void QB(double qb){
using Set=bitset<qv>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qB=0;
for(int u=0;u<n;++u) qB+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qB);
}
if(peak>32&&n>20){
qG qu=cover();
if(count(qu.begin(),qu.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qv];
uint64_t zu=913187;
for(int u=0;u<n;++u){
zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;
hashes[u]=zu;
}
vector<Prefix> qS(1),zR;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int zc=0;
for(int k=0;k<n;++k){
qG qL;
int z8=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++z8;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QS=qZ.size();
for(const auto& p:qS){
if((zc&255)==0&&(qx()>qb||qe.size()>680000||qZ.size()>240000))return;
qZ[zc].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z8;++j) if(!p.z3[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(qO[u]&~p.z3).any())continue;
if(++branches>30)return;
Set add=p.z3;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&zR[table[h]].z3!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zR.size()>=25000)return;
qA[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
qZ.push_back({qZ[zc].zA+zv[u].zA,INF,0,0});
}
qe.push_back({u,QS+table[h],qZ[zc].zA*zv[u].zZ,0});
}
qZ[zc].end=int(qe.size());
++zc;
}
if(zR.empty())return;
qS.swap(zR);
}
if(qx()<qb&&qS.size()==1) zf(qZ,qe,qb,false,true);
}
struct zN{
int Q0,Q5,QK,end;
};
struct zL{
qG qI;
int zM[qv];
zB ze[qv];
Sol value;
double qz=0;
zg Ql;
explicit zL(qG zy):qI(move(zy)),value(eval(qI)),Ql(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zM[u]=k;
ze[k+1]=ze[k]+zv[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q7(zN m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:zD[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qI[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qI[k]])return false;
}
return true;
}
double test(zN m,double qn,Sol& qY,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qn;
zg Qg=0;
if(!zm){
zB left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qg=zQ(left,middle+right)+zQ(middle,right);
}
zg qi=value.qi+Qg;
if(qi>Ql)return qn;
int Qz=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zx=zo[Qz][u]+zo[y][tail]-zo[Qz][x]-zo[v][tail];
if(b==c) zx=zx+zo[v][x]-zo[y][u];
else{
int f=qI[b],l=qI[c-1];
zx=zx+zo[v][f]+zo[l][x]-zo[y][f]-zo[l][u];
}
double charge=Qg*zn+rho*zx.zt;
if(qi>qk||value.qi>qk)
charge+=qz*zn*(max(0LL,qi-qk)-max(0LL,value.qi-qk));
int zc=Q+value.qe.qq;
double gainChange=0;
if(zx.qq){
if(zc>0&&zc+zx.qq>0){
double r=double(zx.qq)/zc;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zx.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
qY={qi,value.qe+zx};
return deltaScore;
}
void apply(zN m,Sol qY){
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
if(value.beats(qa)||value.qi<z4.qi) qR(qI);
}
void zY(double qb,int sweeps){
Ql=max(qk,value.qi);
qz=value.qi>qk?1e9:0;
qG anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zq(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qb)return;
double qn=1e-13;
Sol qY;
zN qj{};
auto consider=[&](zN m){
Sol zG;
double d=test(m,qn,zG);
if(d>qn){
qn=d;
qj=m;
qY=zG;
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
if(qj.end){
apply(qj,qY);
Ql=max(qk,value.qi);
}
}
}
}
};
vector<int> outE[qv],inE[qv];
void QQ(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qx()<1.14;
if(pr&&!zm&&qk>=z4.qi&&qk-z4.qi<=qk/82)
QW=clamp(.047*qk/(qk-z4.qi+.001*qk),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qk)qm=max(qm*.8,double(Q+qa.qe.qq));
qG s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zv[i],zv[j])>0;});
int loc[qv];
zB cum[qv];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zv[s[i]];}
static float ql[qv][qv];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zo[i][j].zt-zo[i][j].qq/qm;
if(!zm){
zB p=zv[i]+zv[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zv[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zQ(zv[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zv[s[b]]);
if(loc[i]>loc[j])d+=zQ(zv[j],zv[i]);
z+=d*zn*.95*QW;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return qO[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qO[j]).any()?0.:-double(ql[i][j]);},zm?.34:.64,15,qx()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qp[0][i]+qp[1][j]);
probe([&](int u,int v){
if(qO[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]||(qO[v]&succs[u]).any())return -1e7;
return -double(ql[u][v])-.18*(qp[0][u]+qp[1][v])+.025/n;
},false,qx()+.088);
for(int u=0;u<n;u++)for(int v=0;v<n;v++)ql[u][v]+=.62*regret[u][v];
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qO[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qO[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zN propose(const zL& qc){
int i=zq(n),j=0;
unsigned kind=zq(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z6=min(zq(wanted.size()),zq(wanted.size()));
j=qc.zM[wanted[z6]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zq(kind>=6?min(33,n):7);
if(zq(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zq(n);
else{
int qC=min(n,kind<11?13:49);
j=i+zq(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z2=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zq(min(z2/2,8));
int right=zq(2)?left:1+zq(min(z2-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zq(min(z2-1,12));
int k=zq(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zL& r,double temp){
int i=zq(n);
int len=1;
if(zq(3)) len+=zq(min(n-i,zq(3)?4:14));
int e=i+len;
const qG& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:zD[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zP=[&](int a,int b){
return zo[a][b].qq*slope-zo[a][b].zt*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zB load=r.ze[e]-r.ze[i];
double q8[qv];
zg spare=r.Ql-r.value.qi;
q8[i]=insert(r.at(i-1),r.at(e));
double qj=q8[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qs=zQ(r.ze[i]-r.ze[j],load);
q8[j]=qs<=spare?insert(r.at(j-1),u)-qs*zn:-1e80;
qj=max(qj,q8[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qs=zQ(load,r.ze[j+len]-r.ze[e]);
q8[j]=qs<=spare?insert(u,r.at(j+len))-qs*zn:-1e80;
qj=max(qj,q8[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q8[j]+9*temp>qj) sum+=exp((q8[j]-qj)/temp);
q8[j]=sum;
}
int j=lower_bound(q8+lo,q8+hi+1,z7()*sum)-q8;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zC(qG a,qG b,bool qg,double qb){
if(a==b||qx()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qv],ib[qv];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qv]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qb)return;
int q0=qZ.size();
qd.clear();
for(auto Q6:qS){
int x=Q6.x,y=Q6.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zB q3=zv[u];
if(qg) swap(q3.zA,q3.zZ);
if(index[i]<q0){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zA+q3.zA,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zA*q3.zZ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zf(qZ,qe,qb,qg);
}
void bridge(zL& r,double temp){
int k=zq(n),u=r.qI[k];
bool qg=zq(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zq(adj.size()),zq(adj.size()))],j=r.zM[v];
if(qg) swap(k,j);
if(j==k+1)return;
zN qj{};
Sol pick;
double zI=temp*log(z7());
auto qN=[&](zN m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;qj=m;pick=val;}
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
qN({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qN({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qN({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qN({j,k+1-h,k+1-h,k+1});
}
}
if(qj.end) r.apply(qj,pick);
}
void Za(zL& qV,double qb,int qo){
double begin=qx();
if(qb<=begin)return;
bool qX=!zm&&z4.qi>=qk-qk/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zm&&qh) heat*=.48;
if(!zm&&qh&&!qo) heat=.094/n;
if(!qX&&!zm&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qG checkpoint=qV.qI;
qV.Ql=qX&&qo%3!=0?qk+qk/500:qk;
for(;;){
double t=(qx()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zm?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qX){
qG qa=ans;
zC(qa,qV.qI,qo&1,min(qb,qx()+.006));
zC(checkpoint,qV.qI,!(qo&1),min(qb,qx()+.006));
checkpoint=qV.qI;
nextJoin+=.16;
}
qV.qz=5+200*t*t*t;
if(t>.83&&qV.value.qi>qk) qV=zL(ans);
if(t>.83) qV.Ql=qk;
if(!qX&&!zm){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qV,temp*.92);
}
for(int q3=0,zz=qX||zm?1024:448;q3<zz;++q3){
zN move=propose(qV);
if(!move.end)continue;
Sol qY;
double zs=temp*log(z7());
if(qV.test(move,zs,qY)>zs) qV.apply(move,qY);
}
}
}
qG Qp(qG ref,int qC,int qB,bool qM,double zZ,
double bias,double qb,bool zT=false){
using zK=uint64_t;
if(qx()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qv],rel[qv],z8[qv];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qM?n-1-Hi[u]:Lo[u]);
z8[u]=min(i+qC,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qM?zo[v][u]:zo[u][v];
return n*(e.qq/qm-rho*e.zt);
};
double row[qv]={},col[qv]={};
for(int q3=0;q3<4&&bias>0;++q3){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q3&1)?b:a,v=(q3&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(z8[u]<n-1)continue; }
else if(rel[u]+1>z8[v]||z8[u]+1<rel[v] ||
(qM?qO[v][u]:qO[u][v]))continue;
double z=worth(u,v)-((q3&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q3&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q2((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q2[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Ze{int u,zb;};
struct End{double qF;int u,zb;};
struct Group{zK qt;End qj,qw;};
vector<Ze> history;
history.reserve(2*qB*n);
vector<Group> qH,qd;
const End empty{-1e80,n,-1};
qH.push_back({(zK(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qB*(4*qC+8)) size*=2;
vector<int> QZ(size,-1),qA(size,-1);
vector<zK> keys(size);
qd.reserve(qB*(qC+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,za;};
vector<Proposal> list;
vector<int> zV;
int Qe=0;
if(zT){
qZ.reserve(n*qB+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qB*4));
list.reserve(qB*(qC+2));
zV.resize(qB*(qC+2)+1);
}
const double Zd=(qM?-1.:1.)*n*zZ*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zK need[64]={},zk[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zk[max(0,z8[u]-k)]|=zK(1)<<p;
for(int a:(qM?zD[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zk[d]|=zk[d-1];
qd.clear();
list.clear();
for(const Group& g:qH){
zK z1=full&~g.qt;
zK qy=z1&released;
if(!(g.qt&1)) qy&=1;
for(int d=0;d<qC&&qy;++d){
zK Qm=z1&zk[d];
if(__builtin_popcountll(Qm)>=d+1){qy&=Qm;break;}
}
if(!qy)continue;
const double* a=&q2[g.qj.u*(n+1)];
const double* b=&q2[g.qw.u*(n+1)];
zB crossed;
while (qy){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zK bit=zK(1)<<p;
z1^=bit;
if(qy&bit){
qy^=bit;
if(!(need[p]&~g.qt)){
double s=g.qj.qF+a[u],t=g.qw.qF+b[u];
double value=max(s,t)-Zd*zQ(crossed,zv[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qj.zb:g.qw.zb};
zK za=(g.qt|bit)>>1;
int h=int((za*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qd[QZ[h]].qt!=za) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=za;
QZ[h]=int(qd.size());
qd.push_back({za,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qF>e.qj.qF){e.qw=e.qj;e.qj=end;}
else if(end.qF>e.qw.qF) e.qw=end;
}
if(zT) list.push_back({Qe+int(&g-qH.data()),u,QZ[h]});
}
}
crossed=crossed+zv[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qB){
nth_element(qd.begin(),qd.begin()+qB,qd.end(),
[](const Group& a,const Group& b){return a.qj.qF>b.qj.qF;});
if(zT){
zK Qf=(zK(1)<<qC)-1;
for(int i=qB;i<int(qd.size());++i) if(qd[i].qt==Qf){
swap(qd[i],qd[qB-1]);
break;
}
}
qd.resize(qB);
}
if(zT){
int q0=qZ.size();
qZ.resize(q0+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qt;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zV[QZ[h]]=q0+i;
}
int it=0;
for(int j=Qe;j<q0;++j){
Node& qE=qZ[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.za];
if(to<0)continue;
int u=x.u;
zB q3=zv[u];
if(qM) swap(q3.zA,q3.zZ);
qZ[to].zA=qE.zA+q3.zA;
qe.push_back({u,to,qE.zA*q3.zZ,0});
}
qE.end=qe.size();
}
Qe=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zb});
e.zb=int(history.size())-1;
};
save(g.qj);
if(g.qw.qF>-1e75) save(g.qw);
}
qH.swap(qd);
}
qG qc;
for(int i=qH[0].qj.zb;i>=0;i=history[i].zb) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qR(qc);
if(zT&&qx()<qb) zf(qZ,qe,qb,qM);
return qc;
}
void bandSearch(qG zc,int w,double qb){
if(qx()>=qb||zc.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qv],qK[qv];
for(int k=0;k<n;++k) where[zc[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qx()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zc[j];
int qt=0;
for(int p:pre[u]) if(where[p]>=left) qt|=1<<(where[p]-left);
qK[j-left]=qt;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qy=0;
for(int i=max(0,left);i<=right;++i){
int u=zc[i];
if(Lo[u]<=k&&k<=Hi[u]) qy|=1u<<(i-left);
}
for(int qt:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
zg zA=qZ[id].zA;
unsigned q1=(qt&1)?qy&~qt:qy&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qK[j]&~qt)continue;
int u=zc[left+j],za=(qt|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(za)>>w)>(w==7?2:1))continue;
if(lookup[za]<nextLayer){
lookup[za]=qZ.size();
qZ.push_back({zA+zv[u].zA,INF,0,0});
qd.push_back(za);
}
qe.push_back({u,lookup[za],zA*zv[u].zZ,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zf(qZ,qe,qb);
}
void remix(const qG& qc,double qb,int Qu){
qG zd[2];
int run=1+zq(6),QR=0;
for(int u:qc){
if(!zq(run)) QR^=1;
zd[QR].push_back(u);
}
Qq(zd[0],zd[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qx()<qb&&qa.qi>qk;++k){
bool back=k%2,unique;
auto& qZ=back?pre:zD;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zq(i+1)]);
}
qG qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qk) qR(qW(qc,back,0));
}
for(int it=0;qa.qi>qk&&qx()<qb;++it){
if(!q5.empty()){
zL work(q5);
work.zY(min(qb,qx()+.08),12);
if(qa.qi>qk) bandSearch(q5,4,qb);
if(qa.qi>qk&&qx()<qb)
Qp(q5,14+it%3*5,160,it%2,1e11,0.,min(qb,qx()+.25),true);
if(qa.qi<=qk)return;
for(int t=0;t<4&&qx()<qb;++t) remix(q5,qb,0);
}
if(qa.qi<=qk)return;
qG qu(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?zD[u]:pre[u];
if(!q1.empty()) qu[u]=q1[zq(q1.size())];
}
qG qc=contract(qu,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qG qY=qW(qc,dir,0);
qR(qY);
if(qa.qi<=qk)return;
if(!qY.empty()&&qx()<qb){
zL repair(qY);
repair.zY(min(qb,qx()+.04),8);
}
}
}
}
qG bundles(const qG& Qf,double jitter,bool inverse){
struct Block{
qG qc;
int rel,z8;
double center;
bitset<qv> in,qT,qd;
};
vector<Block> q6(n);
int zU[qv],Qr[qv];
for(int k=0;k<n;++k){
int u=Qf[k];
zU[u]=u;
Qr[u]=k;
auto& b=q6[u];
b.qc={u};
b.rel=Lo[u];b.z8=Hi[u];
b.qT=qO[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zo[u][v].qq/max(1.,Q+88000.*(n-1))-zo[u][v].zt*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qF=Qs(u,v);
double row=out[0]==v&&out.size()>1?Qs(u,out[1]):Qs(u,out[0]);
double col=in[0]==u&&in.size()>1?Qs(in[1],v):Qs(in[0],v);
double zx=qF-.5*(row+col);
double zH=zx+.27*qF+jitter*(z7()-.5);
zH-=.12*abs(Qr[u]-Qr[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q6[a];auto& y=q6[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto zD=(x.qd|y.qd)&~all;
if((pre&zD).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.z8,y.z8-len,n-sz-int(zD.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.z8=hi;x.in=all;x.qT=pre;x.qd=zD;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q6[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.z8+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qG hint;
for(auto [t,a]:sorted){
auto& qc=q6[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qW(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qv][qv];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qv]={},in[qv]={};
auto w=[&](int u,int v){
Link z=zo[u][v];return z.qq*denom-z.zt*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qp[0][i];
in[i]=.095*in[i]+1.81*qp[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z2=0; for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
bool narrow=z2<n*100;
double qm=heat/n;
int Qj[qv]={},Zc=0;
qG qH=ans;
double qT=qa.q9();
static float qs[qv][qv];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qv][qv];
vector<pair<int,int>> touched;
auto zz=[&](const qG& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qH[k-1],v=qH[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qs[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q4=6;
zL Qc(ans);
double QC=0;
while(qx()<stop){
double rent=0;
if(QW>1){
qT=Qc.value.q9()-QC;
rent=(QW-1)*zn*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zL r=Qc;
double z0=QC,Qb=0;
qG branch;
double zS=-1e90;
double zw=qa.q9();
++tries;++qA;
int op=0;
double ticket=z7()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zq(q4);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zq(2);
double zr=qm*(.3+z7())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zq(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zq(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zq(n+1-l);
if(zq(2))cut+=l;
}
for(int z=op==1?2+zq(14):0;z>0;--z){
int k=1+zq(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qk+qk/800;
r.qz=3;
if(QW>1||(!narrow&&zq(8))){
struct Q9{
zL r;
int Qm;
double qz;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qF,tax;
};
vector<Q9> qS,QD;
qS.reserve(10);QD.reserve(10);
qS.push_back({Qc,cut,QC});
double QV=.81+.14*z7();
int Qk=4+zq(4);
static int Qd[qv][qv];
for(int z=0;z<min(Qw,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qE=qS[j];auto& p=qE.r;
int k=qE.Qm;
Qd[p.at(k-1)][p.at(k)]=qA;
double zc=p.value.q9()-qE.qz;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qd[u][v]==qA)return;
zg Qg=mode==0?0:zQ(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qi+Qg>qk)return;
double q=zc+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qg*zn;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qg-Qc.value.qi);
if(val+.3*zr<=qn)return;
val+=.3*zr*z7();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qF)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qg,p.value.qe+zo[l][y]+zo[m][t]+zo[h][x]-zo[l][x]-zo[m][y]-zo[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qz+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zM==num)num=min(num+1,Qk);
while(zM&&top[zM-1].qF<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qn=top[num-1].qF;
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
if(zm)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qF=p.v.q9()-p.tax-rent*(p.v.qi-Qc.value.qi);
if(qF>max(zS,qT-.16/n)){zS=qF;branch=row.qI;Qb=p.tax;}
}
if(qa.q9()>zw+1e-12)break;
qS.swap(QD);
}
}else
for(int t=0;t<Qw&&qx()<stop;t++){
zN qj{};
Sol qY;
double high=-1e9,zs=-(t?.62:.48)/n;
int qd=-1;
double zb=-1e9,qw=-1e9,third=-1e9;
Sol ins;int send=0;zN QT{};
double bias=.019/n;
auto qN=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zx=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zx+=qs[z][x]-qs[y][u];
else zx+=qs[z][r.qI[b]]+qs[r.qI[c-1]][x]-qs[y][r.qI[b]]-qs[r.qI[c-1]][u];
zB X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zQ(X,Y+Z)+zQ(Y,Z);
zg qi=r.value.qi+dc;
if(qi>r.Ql)return;
double qq=zx-zn*(dc+3*(max(0LL,qi-qk)-max(0LL,r.value.qi-qk)));
if(qq<=zs)return;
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
double ql=qq+min(floorGap,weak)*credit+zr*z7();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zb){
third=qw;qw=zb;zb=ql;QT=m;ins=v;send=carry;
}else if(ql>qw){third=qw;qw=ql;}
else third=ql;
};
const int H=close?2:zq(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zc)return;
Qj[i]=Zc;zb=qw=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qN({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qN({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
qN({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qN({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qN({a,a+2,b,b+2});
if(!close){qN({a,a+1,b,b+2});qN({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qN({a,a+1,b,b+i});
qN({a,a+2,b,b+i});
if(b-a>i){qN({a,a+i,b,b+1});qN({a,a+i,b,b+i});}
}
}
}
}
if(zb>-1e8){
double merit=zb+min(bias,.23*(zb-qw+(close?0:zb-third)));
if(merit>high){
high=merit;qj=QT;qY=ins;qd=send;
zs=max(zs,high-bias-floorGap*credit-zr);
}
}
};
++Zc;
int rad=narrow?17:close?7:zq(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qj.end)break;
for(int k:{qj.Q0,qj.Q5,qj.QK,qj.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qj;
auto qz=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z0-=qz(a)+qz(b)+qz(d)+(b==c?0:qz(c));
r.apply(qj,qY);
z0+=qz(a)+qz(a+d-c)+qz(d)+(b==c?0:qz(a+d-b));
if(qa.q9()>zw+1e-12){break;}
if(t>=1&&r.value.qi<=qk&&r.value.q9()-z0>zS&&r.value.q9()-z0>qT-.175/n){
zS=r.value.q9()-z0;Qb=z0;branch=r.qI;
}
if(r.value.q9()<zw-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zC(ans,r.qI,zq(2),stop);
bool win=qa.q9()>zw+1e-12;
if(win){zW=0;q4=max(6,q4-2);}
else if(++zW%84==0)q4=min(19,q4+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qT?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qH=ans;Qc=zL(ans);QC=zz(ans);qT=qa.q9()-QC;
}else if(zS+Qb>zw-.86/n&&zS>qT+drift*log(z7())){
qH=move(branch);qT=zS;QC=Qb;Qc=zL(qH);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q4/7;z++){
int k=1;double qj=-1e9;
for(int x=0;x<25;x++){
int j=1+zq(n-1),u=qH[j-1],v=qH[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qj){qj=s;k=j;}
}
bump(k);
}
QC=zz(qH);qT=Qc.value.q9()-QC;
}
}
reset();
}
void search(){
if(QH()){Qo=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qx()+.75,zI*.35));
if(!qh) QB(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zm))qf=min(qf,qx()+.61);
if(qa.qi>qk) rescue(hard);
if(qa.qi>qk||qx()>=qf)return;
QQ();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zm){
for(int t=0;t<3&&!Qo&&qx()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qR(matching(denom,0.,0.,min(qf*.30,qx()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qo)return;
zL Zb(ans);
Zb.zY(min(qf,qx()+.14),16);
if(zm&&qh) zJ(min(qf,qx()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zS=!qh&&z2<75*n;
qG Qi=q5;
if(!qh&&z4.qi<qk-qk/200){
for(int q3=0;q3<4&&qx()<qf*.13;++q3){
qG qc=bundles(q3<2?q5:ans,.02+q3*.019,q3%2);
if(eval(qc).qi>qk)continue;
zL zu(qc);
qR(qc);
zu.zY(min(qf,qx()+.023),5);
zC(ans,zu.qI,q3%2,min(qf,qx()+.012));
}
}
double QX=qa.q9();
int zW=0;
for(int qo=0;qx()<qf;++qo){
if(qa.q9()>QX+1e-8){QX=qa.q9();zW=0;}
else ++zW;
if(zW>=5&&qx()>.94&&(n<=68||z2<=9*n))break;
bool qX=!zm&&z4.qi>=qk-qk/200;
if(zS&&!qX&&qx()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qk=min(qo%3==0?620:470,148000/n);
qG zu=Qp(ans,w,Qk,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qx()+.50),true);
if(eval(zu).qi<=qk){
zL tune(zu);
tune.zY(min(qf,qx()+.03),5);
}
}
if(!qh&&qx()<qf){
int w=qX?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qx()+(qX?.25:.12)));
}
if(qX&&!qh&&qx()<qf){
int qC=qo%3==0?14:qo%3==1?21:10;
int qB=min(520,106000/n);
Qp(qo%3==0?q5:ans,qC,qB,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qx()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qx()+.035);
for(int k=0;k<3&&qx()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zm&&qh&&qo) zJ(min(qf,qx()+.15));
qG old=ans;
qG qc=ans;
if(qo%4==2&&(qX||qh||qo>4)){
qG qw=(!qX&&!qh)?
bundles(q5,.1,zq(2)):qW(q5,zq(2),.6+z7()*2.);
Sol v=eval(qw);
if(v.qi<=qk){
qR(qw);
qc=move(qw);
} else if(qX) qc=q5;
}
if(qo&&qh&&qo%3==1){
qG qw=matching(max(1,Q+qa.qe.qq),zm?0.:5.,.02*z7(),min(qf,qx()+.12));
if(eval(qw).qi<=qk){
qR(qw);
qc=move(qw);
}
}
zL work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qh) slice*=.45;
if(zS&&!qX) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qx()+slice),qo);
if(!qh&&qx()<qf){
double qb=min(qf,qx()+.050);
zC(ans,work.qI,qo&1,qb);
zC(ans,Qi,!(qo&1),qb);
zC(ans,old,qo&1,qb);
Qi=work.qI;
}
if(qx()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zL polish(ans);
polish.zY(min(qf,qx()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qi<=qk)Zf(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
