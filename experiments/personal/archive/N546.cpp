#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qt = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q2 = Clock::now();
double zH = 4.30;
double qA(){ return chrono::duration<double>(Clock::now()-Q2).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zr(int count){ return (uint64_t(rng())*count)>>32; }
double z7(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q2=0,size=0;
int qd(){
if(q2==size){
size=fread(buffer,1,sizeof buffer,stdin);
q2=0;
if(!size)return -1;
}
return buffer[q2++];
}
zg qV(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zg value=0;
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
} zq;
struct Link{
int qq=0,zu=0;
Link operator+(Link b) const{ return{qq+b.qq,zu+b.zu}; }
Link operator-(Link b) const{ return{qq-b.qq,zu-b.zu}; }
};
struct zB{
zg zA=0,zP=0;
zB operator+(zB b) const{ return{zA+b.zA,zP+b.zP}; }
zB operator-(zB b) const{ return{zA-b.zA,zP-b.zP}; }
};
zg zQ(zB a,zB b){ return b.zA*a.zP-a.zA*b.zP; }
int n,Q,Lo[qt],Hi[qt];
zg qj,zh;
double zl;
zB zw[qt];
Link zp[qt][qt];
qF pre[qt],z1[qt],topo;
bitset<qt> qS[qt],succs[qt];
bool qh=true,zo=true;
struct Sol{
zg qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qq))) - qi*zl - qe.zu*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return za()>qv.za()+1e-13;
}
};
Sol qa,z4;
qF ans,q6;
bool readProblem(){
n=zq.qV();
if(n<1||n>=qt)return false;
zg Q6=zq.qV();
qj=zq.qV();
zl=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qV(true);
zw[i]={zq.qV(),zq.qV()};
zh+=Q6*zw[i].zP+zq.qV()*zw[i].zA;
if(zQ(zw[i],zw[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qq=zq.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zu=zq.qV(true);
int m=zq.qV();
qh=(m==0);
while (m--){
int u=zq.qV()-1,v=zq.qV()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qO(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qV()-1;
Hi[u]=zq.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qO[u]=pre[u].size();
if(!qO[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qS[u].count()));
for(int v:z1[u]){
qS[v]|=qS[u];
qS[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qO[v]) topo.push_back(v);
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
Sol value{zh,{}};
zg context=0;
bitset<qt> Qi;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qi+=context*zw[u].zP;
context+=zw[u].zA;
value.qe=value.qe+zp[q8][u];
q8=u;
}
return value;
}
void qP(const qF& qc){
Sol v=eval(qc);
if(v.qi<z4.qi){
z4=v;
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
vector<int> qJ(n),qw(n),q5(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q5[qB]=q5[qB&(qB-1)]+zw[__builtin_ctz(qB)].zA;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qw[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q5[qB]*zw[u].zP);
}
}
qF zy;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qJ[u]&~qB)&&tail[qB]==tail[qd]+q5[qB]*zw[u].zP){
zy.push_back(u);
qB=qd;
break;
}
}
}
qP(zy);
if(n>11)return false;
zy.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qU)->void{
if((++calls&4095)==0&&qA()>zH*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qP(zy);
return;
}
for(int s=qw[zy.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qd=z3|(1<<u);
zg qi=cur.qi+q5[z3]*zw[u].zP;
if(qJ[u]&~z3||qi+tail[qd]>qj)continue;
zy.push_back(u);
visit(visit,qd,{qi,cur.qe+zp[qU][u]},u);
zy.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qF qX(const qF& hint,bool qg,double focus){
vector<int> z8(n),rel(n),QF(n),qO(n),z6(n);
for(int k=0;k<n;++k){
int u=hint[k];
z6[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
z8[u]=qg?n-1-Lo[u]:Hi[u];
++QF[z8[u]];
qO[u]=(qg?z1[u]:pre[u]).size();
}
for(int i=0,zz=0;i<n;++i){
zz+=QF[i];
QF[i]=i+1-zz;
}
qF result;
int q8=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qO[u]||rel[u]>i||z8[u]>bound)continue;
Link zO=qg?zp[u][q8]:zp[q8][u];
double bid=-double(z6[u])/n;
if(focus>0)
bid+=focus*(n*(zO.qq/qn-rho*zO.zu)+.04*z7());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qO[pick]=-1;
for(int v:(qg?pre[pick]:z1[pick])) --qO[v];
for(int j=i+1;j<z8[pick];++j) --QF[j];
result.push_back(pick);
q8=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qg=false){
qF qu(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qg?pre[u]:z1[u])) if(Qc[v]!=qy){
Qc[v]=qy;
if(qu[v]<0||self(self,qu[v],qy)){
qu[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qu;
}
qF contract(qF qu,bool qg,bool& unique){
vector<zB> size(zw,zw+n);
vector<qF> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qF qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zg zn=u<0?0:zQ(size[u],size[v]);
if(u<0||(qg?zn>0:zn<0)){
u=v;
tie=false;
} else if(!zn) tie=true;
}
if(tie) unique=false;
auto& dest=qu[u]<0?qW:q7[qu[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qu[u]>=0) size[qu[u]]=size[qu[u]]+size[u];
for(int& p:qu) if(p==u) p=qu[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qp(const qF& a,const qF& b,double zk,int Qt){
if(a.empty()||b.empty()||qA()>=zk)return;
const qF* qT[2]={&a,&b};
int QS[qt],where[qt],qJ[qt]={};
int count[2]={int(a.size()),int(b.size())};
zg zA[2][qt]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*qT[s])[j];
QS[u]=s;
where[u]=j;
zA[s][j+1]=zA[s][j]+zw[u].zA;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zz=(count[0]+1)*stride;
struct Step{ zg qH; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qO=0;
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
int u=(*qT[s])[index],to=at+(s?1:stride);
if(zL<Lo[u]||zL>Hi[u]||qJ[u]>zL-index||grid[to].low==INF)continue;
zg qs=zw[u].zP*(zA[0][i]+zA[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qO++]={qs,u,to};
}
for(int k=0;k<state.qO;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qu=qj-zh-grid[0].low;
qF qc;
for(int at=0;at!=zz-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qu<0)return;
vector<array<double,2>> value(zz);
double zG=1,low=1,high=0;
for(int it=0;it<Qt&&qA()<zk;++it){
double qn=max(1,Q+qa.qe.qq);
auto zO=[&](int u,int v){ return zp[u][v].qq/qn-zp[u][v].zu*rho; };
for(int at=zz-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qO;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qO ? -1e100:0.;
for(int h=0;h<zb.qO;++h)
future=max(future,zO(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zG*x.qH*zl;
}
}
int q8=n;
zg qL=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zz-1;){
auto& cell=grid[at];
int k=0;
if(cell.qO==2){
k=value[at][1]+zO(q8,cell.move[1].u)>value[at][0]+zO(q8,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
q8=x.u;
qc.push_back(q8);
at=x.to;
}
qP(qc);
if(constrained) low=zG;
else if(zG>1) high=zG;
else if(Q+qa.qe.qq==qn)break;
else continue;
zG=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zm,const qF& qd){
int a[3][qt],l[3]={},id[qt],at[qt],need[qt][3]={};
zg sum[3][qt]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zm[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zA;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zP=1;
for(int pass=0;pass<9&&qA()<zH*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qA()>zH*.65)return false;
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
double d=(!k?0:p[j])+e.qq/qn-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zw[u].zA)*zw[u].zP*zl*zP;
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
if(r.qi>qj){zP*=10;continue;}
if(zP>1)return false;
if(qn==Q+r.qe.qq)return true;
qn=max(1,Q+r.qe.qq);
}
return false;
}
double qm[2][qt],QX=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double q8){
double Q0[2][qt]={};
for(int h=0;h<Qt&&qA()<q8;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qw;
Q0[a][i]+=(v-Q0[a][i])*.76;
}
}
memcpy(qm,Q0,sizeof Q0);
}
void braid(qF zm,const qF& qd,int qz,double zP,double qb,bool rev,double Q4){
int m=zm.size();
if(m<2||m>96||qA()>=qb)return;
int nx[qt],id[qt],z8[qt],Qa[qt],Qs[qt]={};
qF qT[96];
zB suf[qt];
for(int i=0;i<m;i++){
auto& l=qT[i];
for(int u=zm[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
z8[u]=rev?n-1-Lo[u]:Hi[u];
Qa[u]=rev?n-1-Hi[u]:Lo[u];
zB a=zw[u];if(rev)swap(a.zP,a.zA);
suf[u]=suf[q8]+a;Qs[u]=Qs[q8]+1;q8=u;
}
}
static zg D[qt][qt],qH[qt][qt];
static double link[qt][qt];
double qn=max(1,Q+max(qa.qe.qq,60000*(n-1)));
zg zd=zh;
for(int i=0;i<m;i++)for(int u:qT[i]){
zd+=(suf[u].zA-suf[nx[u]].zA)*suf[nx[u]].zP;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(qT[i].size())-1;a>=0;a--)for(int b=int(qT[j].size())-1;b>=0;b--){
int u=qT[i][a],v=qT[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qS[x])[y]||Qa[x]>=z8[y])return INF;
return D[nx[x]][y]+(suf[x].zA-suf[nx[x]].zA)*suf[y].zP;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zd+=D[qT[i][0]][qT[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qq/qn-e.zu*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?qS[j][i]:qS[i][j])||Qa[i]+1>z8[j]||Qa[j]>z8[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qm[0][i]+qm[1][j]);
}
static double A[qt][qt],Z[qt][qt],P[qt][qt];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zl*n*zP;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:qS[p])[q]||Qa[p]+1>z8[q]||Qa[q]>z8[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(qT[i].size())-1;a>=0;a--)for(int b=int(qT[j].size())-1;b>=0;b--){
int u=qT[i][a],v=qT[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
if(efit){
static float walk[qt][qt],QC[qt][qt];
static bool exchange[qt][qt];
double R[qt]={},C[qt]={},r0[qt],c0[qt];
int needL[qt],needR[qt];
for(int i=0;i<n;i++){
walk[n][i]=-1e8;walk[i][n]=0;
R[i]=max(.035,n*qm[0][i]*.74);
C[i]=max(.035,n*qm[1][i]*.74);
for(int j=0;j<n;j++){
if(i==j||(rev?succs[i]:qS[i])[j]||Qa[i]+1>z8[j]||Qa[j]>z8[i]+1||(rev?(qS[i]&succs[j]):(succs[i]&qS[j])).any())QC[i][j]=0;
else QC[i][j]=n*max(0.,link[i][j]+.46*(qm[0][i]+qm[1][j]));
}
}
double QZ=1e60;
for(int z=0;z<=23;z++){
if(z==23){
copy_n(r0,n,R);copy_n(c0,n,C);
}
double ub=0;
for(int u=0;u<n;u++){
ub+=R[u]+C[u];
needL[u]=needR[u]=-1;
}
auto occupied=[&](int u,int v){
if(QC[u][v]>R[u]+C[v]){needL[u]++;needR[v]++;}
};
for(int u=0;u<n;u++)if(nx[u]!=n){
int v=nx[u];
ub+=max(0.,QC[u][v]-R[u]-C[v]);
occupied(u,v);
}
for(int i=1;i<m;i++)for(int j=0;j<i;j++){
for(int p=int(qT[i].size())-1;p>=0;p--)for(int q=int(qT[j].size())-1;q>=0;q--){
int a=qT[i][p],b=qT[j][q];
auto run=[&](int u,int v){
int x=nx[u];
double skip=walk[x][v],go=walk[v][x]+max(0.,QC[u][v]-R[u]-C[v]);
exchange[u][v]=go>skip;
walk[u][v]=max(skip,go)-qH[u][v]*zP*zl*n;
};
run(a,b);run(b,a);
if(z==23){
auto f=[&](int u,int v){return max(walk[u][v],walk[v][u]);};
for(auto [u,v]:{pair<int,int>{a,b},{b,a}}){
double zn=f(u,v)-f(nx[u],v);
P[u][v]=.36*P[u][v]+.39*clamp(zn,-.35,.35)/n;
}
}
}
int u=qT[i][0],v=qT[j][0];
if(walk[u][v]<walk[v][u])swap(u,v);
ub+=walk[u][v];
while(u!=n&&v!=n){
bool t=exchange[u][v];if(t)occupied(u,v);
u=nx[u];if(t)swap(u,v);
}
}
if(ub<QZ){
QZ=ub;copy_n(R,n,r0);copy_n(C,n,c0);
}
if(z==23)break;
double qY=.048/pow(1.+z,.76);
for(int u=0;u<n;u++){
R[u]=max(0.,R[u]+qY*needL[u]);
C[u]=max(0.,C[u]+qY*needR[u]);
}
}
for(int u=0;u<n;u++)for(int v=0;v<n;v++)
link[u][v]+=.48*(.46*(qm[0][u]+qm[1][v])-(R[u]+C[v])/n);
}
struct End{double val;int qU,q8;zg qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qU,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.Qy[i]=qT[i][0];
vector<State> qR(1,first),zR;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qz);
uint64_t QO[qt],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QO[i]=zv;}
double Zf=zP*zl;
double bias[qt];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q4/n;
for(int k=0;k<n;k++){
if(qA()>qb)return;
buf.clear();
for(int s=0;s<int(qR.size());s++){
const auto& p=qR[s];auto a=p.Qy;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z8[a[i]]<=k){
if(Qg!=-1||z8[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qa[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qj?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qs+c<=qj?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zf+bias[u]-hold,q.qU,u,q.qs+c};
uint64_t key=p.key^QO[u];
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
t=qR[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qU,e->q8});e->qU=hist.size()-1;
}
}
qR.swap(zR);
}
for(auto e:{qR[0].top,qR[0].alt})if(e.val>-1e80){
qF qc;
for(int k=e.qU;k>=0;k=hist[k].qU)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QI(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qX(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qF qu=cover();
qF qd(n,-1),zm;
for(int u=0;u<n;++u){
if(qu[u]<0) zm.push_back(u);
else qd[qu[u]]=u;
}
if(zm.size()==1)return qa.qi<=qj;
if(zm.size()==3&&weave(zm,qd))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zm.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qA()<1.6;z++){
braid(zm,qd,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qF qT[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qd[u]) qT[s].push_back(u);
Qp(qT[0],qT[1],min(zH*.65,qA()+.25),22);
}
if(zo)return false;
qF z6(n);
for(int k=0;k<n;++k) z6[topo[k]]=k;
for(int mode=0;mode<14&&qA()<zH*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qu;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z1[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z6[p]<z6[old]:z6[p]>z6[old])) old=p;
}
}
bool unique=false;
qF qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z6[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qP(qX(qc,back,0));
qP(qX(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zw[x],zw[y])>0;});
qP(qX(ql,false,0));
qP(qX(ql,true,0));
return false;
}
bool Qn=false;
qF matching(double qn,double zP,double noise,double qb,const vector<qF>& pieces={}){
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
Link e=zp[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zu-e.qq/qn;
continue;
}
double w=rho*zp[u][v].zu-zp[u][v].qq/qn;
if(u<n&&v<n){
if(qS[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zP*max(0LL,-zQ(zw[u],zw[v]))*zl;
}
qs(u,v)=w+noise*z7()/n;
}
vector<int> zU(m,-1),qd(m,-1),qU(m);
vector<double> zi(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zt=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zE=-1;
double QK=0;
while (u!=-1){
double zd=u==QH?0:QK-qs(u,qd[u])+zi[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qs(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qU[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zU[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zt+1e-12)return false;
QK=qD[v];
done[v]=1;
zE=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qD[j]-QK;
while (zE>=0){
u=qU[zE];
zU[zE]=u;
swap(qd[u],zE);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qA()>=qb)return{};
if(!augment(row))return{};
}
if(zo&&zP==0&&noise==0&&qn==Q+qa.qe.qq){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qq/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qv)->void{
if(qA()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qd[i]);
double Q3=log(qn)-1.+Q/qn-sum-z4.qi*zl;
if(Q3<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qt> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qi[u];u=qd[u]){
Qi.set(u);
++size;
if(!locked[qd[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qP(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zi;
int QN=0;
for(int u:cycle){
if(qA()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zt=qs(u,v)-zi[v]+Q3-qa.za();
if(augment(u,zt)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zi=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q4&&leafBound<=qa.za()+1e-11)
Qn=true;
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
priority_queue<Join> Q5;
auto qN=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qd[u],y=qd[v];
Q5.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zj>1){
if(qA()>=qb||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z5[u]==z5[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qd[u],qd[v]);
--zj;
for(int i=0;i<m;++i){ qN(u,i);qN(v,i); }
}
return expand(qd);
}
void zI(double qb){
if(n<12)return;
vector<double> z6(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qA()<qb;++iter){
double qn=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zO=[&](int u,int v){return n*(zp[u][v].qq/qn-rho*zp[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z7();
switch (iter%4){
case 0: z+=3.*zO(u,v);break;
case 1: z-=2.*max({zO(u,pivot),zO(pivot,u),zO(v,pivot),zO(pivot,v)});break;
case 2: z+=zO(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z6[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z6[a]<z6[b];});
bitset<qt> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qP(matching(qn,0.,0.,min(qb,qA()+.014),QP));
}
}
struct Node{
zg zA,zX;
int begin,end;
};
struct Edge{
int u,to;
zg qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.za()+1e-11;
}
void zf(vector<Node>& q1,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QM=[&](const qF& zy,zg=INF){
if(qM) qP(qF(zy.rbegin(),zy.rend()));
else qP(zy);
};
int end=q1.size()-1;
q1[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qE=q1[i];
int qP=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(q1[x.to].zX==INF)continue;
x.qH+=q1[x.to].zX;
qE.zX=min(qE.zX,x.qH);
qe[qP++]=x;
}
qE.end=qP;
for(int j=qE.begin;j<qE.end;++j) qe[j].qH-=qE.zX;
}
if(q1[0].zX>=INF)return;
const zg Qk=qj-zh-q1[0].zX;
qF qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q1[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QM(qc,qj-Qk);
if(Qk<0)return;
vector<zg> QG(q1.size(),INF);
QG[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qE=q1[i];
int begin=qE.begin;
qE.begin=z3;
if(QG[i]<=Qk) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zg qs=QG[i]+x.qH;
if(qs>Qk)continue;
QG[x.to]=min(QG[x.to],qs);
qe[z3++]=x;
}
qE.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qq);
auto zD=[&](int u,int v){
if(qM) swap(u,v);
return zp[u][v].qq/qn-rho*zp[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qA()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qA()>=qb)return;
const auto& qE=q1[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=q1[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zD(x.u,qe[p].u));
x.value=qk-lambda*zl*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zN=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qE=q1[i];
int Qm=qE.begin;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zD(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zN+=x.qH;
qq+=zD(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Qk;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qE=q1[i];
int Qm=-1;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zD(q8,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qc.push_back(x.u);
left-=x.qH;
q8=x.u;
i=x.to;
}
QM(qc,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+qq
+zl*(double(Qk)-qj-lambda*zN+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zN<=Qk&&(lambda==1||zN==Qk) &&
qn!=max(1,Q+qa.qe.qq)&&pass<4){
qn=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zN>Qk){
lo=lambda; lowGain=qq; lowCost=zN;
} else{
hi=lambda; highGain=qq; highCost=zN;
if(lambda==1||zN==Qk)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qA()>=qb||Qk==0||qn<=1)return;
const double q2=log(qn)-1.+Q/qn-(qj-Qk)*zl;
double zE=qa.za()-q2;
struct Label{ double zD; zg money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qU,zg cash,double qK)->void{
if((++calls&2047)==0&&(qA()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qK>zE+1e-12){
QM(qc);
zE=qa.za()-q2;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q1[qE].begin;p<q1[qE].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zD(qU,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zl<=zE+1e-12)continue;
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
zg rest=cash-x.qH;
double zF=qK+zD(qU,x.u)-x.qH*zl;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zD>=zF){dominated=true;break;}
if(z.money<=rest&&z.zD<=zF) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zF,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zF);
qc.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QA(double qb){
using Set=bitset<qt>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qz=0;
for(int u=0;u<n;++u) qz+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qz);
}
if(peak>32&&n>20){
qF qu=cover();
if(count(qu.begin(),qu.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qt];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qR(1),zR;
vector<Node> q1(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qF qL;
int z8=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++z8;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QT=q1.size();
for(const auto& p:qR){
if((zd&255)==0&&(qA()>qb||qe.size()>680000||q1.size()>240000))return;
q1[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z8;++j) if(!p.z3[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(qS[u]&~p.z3).any())continue;
if(++branches>30)return;
Set add=p.z3;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zR[table[h]].z3!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zR.size()>=25000)return;
qy[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
q1.push_back({q1[zd].zA+zw[u].zA,INF,0,0});
}
qe.push_back({u,QT+table[h],q1[zd].zA*zw[u].zP,0});
}
q1[zd].end=int(qe.size());
++zd;
}
if(zR.empty())return;
qR.swap(zR);
}
if(qA()<qb&&qR.size()==1) zf(q1,qe,qb,false,true);
}
struct zM{
int Q2,Q7,QL,end;
};
struct zK{
qF qI;
int zL[qt];
zB ze[qt];
Sol value;
double qx=0;
zg Qk;
explicit zK(qF zy):qI(move(zy)),value(eval(qI)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zL[u]=k;
ze[k+1]=ze[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q9(zM m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zL[v]>=b&&zL[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zL[v]>=b&&zL[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qI[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qI[k]])return false;
}
return true;
}
double test(zM m,double qo,Sol& q0,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qo;
zg Qf=0;
if(!zo){
zB left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qf=zQ(left,middle+right)+zQ(middle,right);
}
zg qi=value.qi+Qf;
if(qi>Qk)return qo;
int Qy=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zn=zp[Qy][u]+zp[y][tail]-zp[Qy][x]-zp[v][tail];
if(b==c) zn=zn+zp[v][x]-zp[y][u];
else{
int f=qI[b],l=qI[c-1];
zn=zn+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qf*zl+rho*zn.zu;
if(qi>qj||value.qi>qj)
charge+=qx*zl*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zd=Q+value.qe.qq;
double gainChange=0;
if(zn.qq){
if(zd>0&&zd+zn.qq>0){
double r=double(zn.qq)/zd;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zn.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QJ&&!Q9(m)))return qo;
q0={qi,value.qe+zn};
return deltaScore;
}
void apply(zM m,Sol q0){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q0;
if(value.beats(qa)||value.qi<z4.qi) qP(qI);
}
void zY(double qb,int sweeps){
Qk=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qA()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qA()>=qb)return;
double qo=1e-13;
Sol q0;
zM qk{};
auto consider=[&](zM m){
Sol zF;
double d=test(m,qo,zF);
if(d>qo){
qo=d;
qk=m;
q0=zF;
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
apply(qk,q0);
Qk=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qt],inE[qt];
void QR(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qA()<1.14;
if(pr&&!zo&&qj>=z4.qi&&qj-z4.qi<=qj/82)
QX=clamp(.047*qj/(qj-z4.qi+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qn=max(qn*.8,double(Q+qa.qe.qq));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zw[i],zw[j])>0;});
int loc[qt];
zB cum[qt];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qt][qt];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zu-zp[i][j].qq/qn;
if(!zo){
zB p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zQ(zw[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zQ(zw[j],zw[i]);
z+=d*zl*.95*QX;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return qS[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qS[j]).any()?0.:-double(ql[i][j]);},zo?.34:.64,15,qA()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qm[0][i]+qm[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qS[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qS[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zM propose(const zK& qc){
int i=zr(n),j=0;
unsigned kind=zr(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z6=min(zr(wanted.size()),zr(wanted.size()));
j=qc.zL[wanted[z6]];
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
int z2=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zr(min(z2/2,8));
int right=zr(2)?left:1+zr(min(z2-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zr(min(z2-1,12));
int k=zr(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zK& r,double temp){
int i=zr(n);
int len=1;
if(zr(3)) len+=zr(min(n-i,zr(3)?4:14));
int e=i+len;
const qF& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zL[p]<i) lo=max(lo,r.zL[p]+1);
for(int s:z1[u]) if(r.zL[s]>=e) hi=min(hi,r.zL[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zO=[&](int a,int b){
return zp[a][b].qq*slope-zp[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zO(a,x)+zO(y,b)-zO(a,b);
};
zB load=r.ze[e]-r.ze[i];
double q9[qt];
zg spare=r.Qk-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qs=zQ(r.ze[i]-r.ze[j],load);
q9[j]=qs<=spare?insert(r.at(j-1),u)-qs*zl:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qs=zQ(load,r.ze[j+len]-r.ze[e]);
q9[j]=qs<=spare?insert(u,r.at(j+len))-qs*zl:-1e80;
qk=max(qk,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qk) sum+=exp((q9[j]-qk)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z7()*sum)-q9;
if(j==i||j>hi)return;
zM m=j<i?zM{j,i,i,e}:zM{i,e,e,j+len};
Sol q0;
if(r.test(m,-1e50,q0,true)>-1e50) r.apply(m,q0);
}
void zC(qF a,qF b,bool qg,double qb){
if(a==b||qA()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qt],ib[qt];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qR(1,{0,0}),qd;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(12*n);
qe.reserve(20*n);
q1.push_back({0,INF,0,0});
int index[qt]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qA()>=qb)return;
int q2=q1.size();
qd.clear();
for(auto Q8:qR){
int x=Q8.x,y=Q8.y;
q1[at].begin=int(qe.size());
auto extend=[&](int u){
int zL=qg?n-1-k:k;
if(zL<Lo[u]||zL>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zB qY=zw[u];
if(qg) swap(qY.zA,qY.zP);
if(index[i]<q2){
index[i]=int(q1.size());
q1.push_back({q1[at].zA+qY.zA,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q1[at].zA*qY.zP,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q1[at++].end=int(qe.size());
}
if(qd.empty())return;
qR.swap(qd);
}
zf(q1,qe,qb,qg);
}
void bridge(zK& r,double temp){
int k=zr(n),u=r.qI[k];
bool qg=zr(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zL[v];
if(qg) swap(k,j);
if(j==k+1)return;
zM qk{};
Sol pick;
double zH=temp*log(z7());
auto qN=[&](zM m){
Sol val;
double d=r.test(m,zH,val);
if(d>zH){zH=d;qk=m;pick=val;}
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
if(qk.end) r.apply(qk,pick);
}
void Zc(zK& qW,double qb,int qp){
double begin=qA();
if(qb<=begin)return;
bool qZ=!zo&&z4.qi>=qj-qj/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zo&&qh) heat*=.48;
if(!zo&&qh&&!qp) heat=.094/n;
if(!qZ&&!zo&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qW.qI;
qW.Qk=qZ&&qp%3!=0?qj+qj/500:qj;
for(;;){
double t=(qA()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qZ||zo?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qZ){
qF qa=ans;
zC(qa,qW.qI,qp&1,min(qb,qA()+.006));
zC(checkpoint,qW.qI,!(qp&1),min(qb,qA()+.006));
checkpoint=qW.qI;
nextJoin+=.16;
}
qW.qx=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zK(ans);
if(t>.83) qW.Qk=qj;
if(!qZ&&!zo){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QV(qW,temp*.92);
}
for(int qY=0,zz=qZ||zo?1024:448;qY<zz;++qY){
zM move=propose(qW);
if(!move.end)continue;
Sol q0;
double zt=temp*log(z7());
if(qW.test(move,zt,q0)>zt) qW.apply(move,q0);
}
}
}
qF Qo(qF ref,int qC,int qz,bool qM,double zP,
double bias,double qb,bool zT=false){
using zJ=uint64_t;
if(qA()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qt],rel[qt],z8[qt];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qM?n-1-Hi[u]:Lo[u]);
z8[u]=min(i+qC,qM?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qM?zp[v][u]:zp[u][v];
return n*(e.qq/qn-rho*e.zu);
};
double row[qt]={},col[qt]={};
for(int qY=0;qY<4&&bias>0;++qY){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(qY&1)?b:a,v=(qY&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(z8[u]<n-1)continue; }
else if(rel[u]+1>z8[v]||z8[u]+1<rel[v] ||
(qM?qS[v][u]:qS[u][v]))continue;
double z=worth(u,v)-((qY&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (qY&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zg{int u,zc;};
struct End{double qK;int u,zc;};
struct Group{zJ qB;End qk,qv;};
vector<Zg> history;
history.reserve(2*qz*n);
vector<Group> qG,qd;
const End empty{-1e80,n,-1};
qG.push_back({(zJ(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qC+8)) size*=2;
vector<int> Q1(size,-1),qy(size,-1);
vector<zJ> keys(size);
qd.reserve(qz*(qC+2));
vector<Node> q1;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zV;
int Qd=0;
if(zT){
q1.reserve(n*qz+1);
q1.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qC+2));
zV.resize(qz*(qC+2)+1);
}
const double Zf=(qM?-1.:1.)*n*zP*zl;
for(int k=0;k<n;++k){
if((k&3)==0&&qA()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zJ need[64]={},zk[64]={},released=0;
zJ full=(zJ(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zJ(1)<<p;
zk[max(0,z8[u]-k)]|=zJ(1)<<p;
for(int a:(qM?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zJ(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zk[d]|=zk[d-1];
qd.clear();
list.clear();
for(const Group& g:qG){
zJ z0=full&~g.qB;
zJ qw=z0&released;
if(!(g.qB&1)) qw&=1;
for(int d=0;d<qC&&qw;++d){
zJ Ql=z0&zk[d];
if(__builtin_popcountll(Ql)>=d+1){qw&=Ql;break;}
}
if(!qw)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qv.u*(n+1)];
zB crossed;
while (qw){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zJ bit=zJ(1)<<p;
z0^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qK+a[u],t=g.qv.qK+b[u];
double value=max(s,t)-Zf*zQ(crossed,zw[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qv.zc};
zJ zb=(g.qB|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[Q1[h]].qB!=zb) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zb;
Q1[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[Q1[h]];
if(end.qK>e.qk.qK){e.qv=e.qk;e.qk=end;}
else if(end.qK>e.qv.qK) e.qv=end;
}
if(zT) list.push_back({Qd+int(&g-qG.data()),u,Q1[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zT){
zJ Qe=(zJ(1)<<qC)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qB==Qe){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zT){
int q2=q1.size();
q1.resize(q2+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zJ key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zV[Q1[h]]=q2+i;
}
int it=0;
for(int j=Qd;j<q2;++j){
Node& qE=q1[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zb];
if(to<0)continue;
int u=x.u;
zB qY=zw[u];
if(qM) swap(qY.zA,qY.zP);
q1[to].zA=qE.zA+qY.zA;
qe.push_back({u,to,qE.zA*qY.zP,0});
}
qE.end=qe.size();
}
Qd=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qv.qK>-1e75) save(g.qv);
}
qG.swap(qd);
}
qF qc;
for(int i=qG[0].qk.zc;i>=0;i=history[i].zc) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qP(qc);
if(zT&&qA()<qb) zf(q1,qe,qb,qM);
return qc;
}
void bandSearch(qF zd,int w,double qb){
if(qA()>=qb||zd.empty())return;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(65536);
qe.reserve(230000);
q1.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qt],qJ[qt];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qA()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qJ[j-left]=qB;
}
int nextLayer=q1.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
q1[id].begin=qe.size();
zg zA=q1[id].zA;
unsigned q3=(qB&1)?qw&~qB:qw&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qJ[j]&~qB)continue;
int u=zd[left+j],zb=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=q1.size();
q1.push_back({zA+zw[u].zA,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zA*zw[u].zP,0});
}
q1[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zf(q1,qe,qb);
}
void remix(const qF& qc,double qb,int Qt){
qF qT[2];
int run=1+zr(6),QS=0;
for(int u:qc){
if(!zr(run)) QS^=1;
qT[QS].push_back(u);
}
Qp(qT[0],qT[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qA()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q1=back?pre:z1;
for(int u:topo){
auto& qe=q1[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qF qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qi>qj) qP(qX(qc,back,0));
}
for(int it=0;qa.qi>qj&&qA()<qb;++it){
if(!q6.empty()){
zK work(q6);
work.zY(min(qb,qA()+.08),12);
if(qa.qi>qj) bandSearch(q6,4,qb);
if(qa.qi>qj&&qA()<qb)
Qo(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qA()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qA()<qb;++t) remix(q6,qb,0);
}
if(qa.qi<=qj)return;
qF qu(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z1[u]:pre[u];
if(!q3.empty()) qu[u]=q3[zr(q3.size())];
}
qF qc=contract(qu,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qF q0=qX(qc,dir,0);
qP(q0);
if(qa.qi<=qj)return;
if(!q0.empty()&&qA()<qb){
zK repair(q0);
repair.zY(min(qb,qA()+.04),8);
}
}
}
}
qF bundles(const qF& Qe,double jitter,bool inverse){
struct Block{
qF qc;
int rel,z8;
double center;
bitset<qt> in,qU,qd;
};
vector<Block> q7(n);
int zU[qt],Qq[qt];
for(int k=0;k<n;++k){
int u=Qe[k];
zU[u]=u;
Qq[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.z8=Hi[u];
b.qU=qS[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zp[u][v].qq/max(1.,Q+88000.*(n-1))-zp[u][v].zu*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qK=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zn=qK-.5*(row+col);
double zG=zn+.27*qK+jitter*(z7()-.5);
zG-=.12*abs(Qq[u]-Qq[v])/n;
if(zG>.034) bids.emplace_back(-zG,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qU&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qU|y.qU)&~all;
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.z8,y.z8-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.z8=hi;x.in=all;x.qU=pre;x.qd=z1;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q7[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.z8+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qF hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qX(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qA()>=stop)return;
double begin=qA();
int tries=0;
static int ban[qt][qt];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qt]={},in[qt]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qq*denom-z.zu*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qm[0][i];
in[i]=.095*in[i]+1.81*qm[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z2=0; for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
bool narrow=z2<n*100;
double qn=heat/n;
int Qi[qt]={},Ze=0;
qF qG=ans;
double qU=qa.za();
static float qs[qt][qt];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qt][qt];
vector<pair<int,int>> touched;
auto zz=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qG[k-1],v=qG[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qs[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q5=6;
zK QE(ans);
double QB=0;
while(qA()<stop){
double rent=0;
if(QX>1){
qU=QE.value.za()-QB;
rent=(QX-1)*zl*clamp(6.2*(stop-qA())/(stop-begin)-.54,0.,1.);
}
zK r=QE;
double zZ=QB,Qb=0;
qF branch;
double zS=-1e90;
double zx=qa.za();
++tries;++qy;
int op=0;
double ticket=z7()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zr(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qn*(.3+z7())*(1.25-.82*(qA()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zr(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zL[list[zr(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zr(n+1-l);
if(zr(2))cut+=l;
}
for(int z=op==1?2+zr(14):0;z>0;--z){
int k=1+zr(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qj+qj/800;
r.qx=3;
if(QX>1||(!narrow&&zr(8))){
struct Zb{
zK r;
int Ql;
double qx;
};
struct Pick{
zM m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Zb> qR,QD;
qR.reserve(10);QD.reserve(10);
qR.push_back({QE,cut,QB});
double QW=.81+.14*z7();
int Qj=4+zr(4);
static int Qc[qt][qt];
for(int z=0;z<min(Qv,17)&&qA()<stop;z++){
Pick top[10];int num=0;
double qo=qU-.24/n;
for(int j=0;j<int(qR.size());j++){
auto& qE=qR[j];auto& p=qE.r;
int k=qE.Ql;
Qc[p.at(k-1)][p.at(k)]=qy;
double zd=p.value.za()-qE.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qy)return;
zg Qf=mode==0?0:zQ(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=zd+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qf*zl;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qf-QE.value.qi);
if(val+.3*zs<=qo)return;
val+=.3*zs*z7();
if(val<=qo)return;
int zL=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zL=r;break;}
if(zL<num&&val<=top[zL].qK)return;
zM mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qx+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zL==num)num=min(num+1,Qj);
while(zL&&top[zL-1].qK<val){top[zL]=top[zL-1];zL--;}
top[zL]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qo=top[num-1].qK;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qt> F,G;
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
add(p.zL[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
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
for(int u:outE[p.qI[k-1]]){
int i=p.zL[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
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
if(zo)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qR[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qK=p.v.za()-p.tax-rent*(p.v.qi-QE.value.qi);
if(qK>max(zS,qU-.16/n)){zS=qK;branch=row.qI;Qb=p.tax;}
}
if(qa.za()>zx+1e-12)break;
qR.swap(QD);
}
}else
for(int t=0;t<Qv&&qA()<stop;t++){
zM qk{};
Sol q0;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zM QU{};
double bias=.019/n;
auto qN=[&](zM m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zn=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zn+=qs[z][x]-qs[y][u];
else zn+=qs[z][r.qI[b]]+qs[r.qI[c-1]][x]-qs[y][r.qI[b]]-qs[r.qI[c-1]][u];
zB X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zQ(X,Y+Z)+zQ(Y,Z);
zg qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qq=zn-zl*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qq<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qy)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qI[b]]==qy||ban[r.qI[c-1]][x]==qy)return;
check(z,r.qI[b],a+d-c);check(r.qI[c-1],x,a+d-b);
}
double ql=qq+min(floorGap,weak)*credit+zs*z7();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qv;qv=zc;zc=ql;QU=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Ze)return;
Qi[i]=Ze;zc=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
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
if(zc>-1e8){
double merit=zc+min(bias,.23*(zc-qv+(close?0:zc-third)));
if(merit>high){
high=merit;qk=QU;q0=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Ze;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zL[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zL[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q2,qk.Q7,qk.QL,qk.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qr[r.at(k-1)][r.at(k)];};
zZ-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,q0);
zZ+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.za()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-zZ>zS&&r.value.za()-zZ>qU-.175/n){
zS=r.value.za()-zZ;Qb=zZ;branch=r.qI;
}
if(r.value.za()<zx-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zC(ans,r.qI,zr(2),stop);
bool win=qa.za()>zx+1e-12;
if(win){zW=0;q5=max(6,q5-2);}
else if(++zW%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qU?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qG=ans;QE=zK(ans);QB=zz(ans);qU=qa.za()-QB;
}else if(zS+Qb>zx-.86/n&&zS>qU+drift*log(z7())){
qG=move(branch);qU=zS;QB=Qb;QE=zK(qG);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QB=zz(qG);qU=QE.value.za()-QB;
}
}
reset();
}
void search(){
if(QI()){Qn=true;return;}
const double hard=zH-.015;
double qf=min(hard,max(qA()+.75,zH*.35));
if(!qh) QA(min(hard*.2,qA()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zo))qf=min(qf,qA()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qA()>=qf)return;
QR();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zo){
for(int t=0;t<3&&!Qn&&qA()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qP(matching(denom,0.,0.,min(qf*.30,qA()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qn)return;
zK Zd(ans);
Zd.zY(min(qf,qA()+.14),16);
if(zo&&qh) zI(min(qf,qA()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zS=!qh&&z2<75*n;
qF Qh=q6;
if(!qh&&z4.qi<qj-qj/200){
for(int qY=0;qY<4&&qA()<qf*.13;++qY){
qF qc=bundles(qY<2?q6:ans,.02+qY*.019,qY%2);
if(eval(qc).qi>qj)continue;
zK zv(qc);
qP(qc);
zv.zY(min(qf,qA()+.023),5);
zC(ans,zv.qI,qY%2,min(qf,qA()+.012));
}
}
double QY=qa.za();
int zW=0;
for(int qp=0;qA()<qf;++qp){
if(qa.za()>QY+1e-8){QY=qa.za();zW=0;}
else ++zW;
if(zW>=5&&qA()>.94&&(n<=68||z2<=9*n))break;
bool qZ=!zo&&z4.qi>=qj-qj/200;
if(zS&&!qZ&&qA()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qj=min(qp%3==0?620:470,148000/n);
qF zv=Qo(ans,w,Qj,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qA()+.50),true);
if(eval(zv).qi<=qj){
zK tune(zv);
tune.zY(min(qf,qA()+.03),5);
}
}
if(!qh&&qA()<qf){
int w=qZ?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qA()+(qZ?.25:.12)));
}
if(qZ&&!qh&&qA()<qf){
int qC=qp%3==0?14:qp%3==1?21:10;
int qz=min(520,106000/n);
Qo(qp%3==0?q6:ans,qC,qz,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qA()+.49),true);
}
if(qp&&!qh){
double qb=min(qf,qA()+.035);
for(int k=0;k<3&&qA()<qb;++k) remix(ans,qb,qZ?10:2);
}
if(zo&&qh&&qp) zI(min(qf,qA()+.15));
qF old=ans;
qF qc=ans;
if(qp%4==2&&(qZ||qh||qp>4)){
qF qv=(!qZ&&!qh)?
bundles(q6,.1,zr(2)):qX(q6,zr(2),.6+z7()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qP(qv);
qc=move(qv);
} else if(qZ) qc=q6;
}
if(qp&&qh&&qp%3==1){
qF qv=matching(max(1,Q+qa.qe.qq),zo?0.:5.,.02*z7(),min(qf,qA()+.12));
if(eval(qv).qi<=qj){
qP(qv);
qc=move(qv);
}
}
zK work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qZ) slice*=.62;
if(qZ) slice*=.83;
if(qZ&&!qh) slice*=.45;
if(zS&&!qZ) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qf-reserve,qA()+slice),qp);
if(!qh&&qA()<qf){
double qb=min(qf,qA()+.050);
zC(ans,work.qI,qp&1,qb);
zC(ans,Qh,!(qp&1),qb);
zC(ans,old,qp&1,qb);
Qh=work.qI;
}
if(qA()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zK polish(ans);
polish.zY(min(qf,qA()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qi<=qj)Zh(zH-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
