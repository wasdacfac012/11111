#include <bits/stdc++.h>
using namespace std;
namespace routing{
using ze = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qA = 501;
constexpr ze INF = (1LL<<61);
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
int zp(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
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
ze qT(bool QM=false){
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
} zr;
struct Link{
int qq=0,zu=0;
Link operator+(Link b) const{ return{qq+b.qq,zu+b.zu}; }
Link operator-(Link b) const{ return{qq-b.qq,zu-b.zu}; }
};
struct zC{
ze zB=0,z0=0;
zC operator+(zC b) const{ return{zB+b.zB,z0+b.z0}; }
zC operator-(zC b) const{ return{zB-b.zB,z0-b.z0}; }
};
ze zM(zC a,zC b){ return b.zB*a.z0-a.zB*b.z0; }
int n,Q,Lo[qA],Hi[qA];
ze qk,zi;
double zn;
zC zw[qA];
Link zq[qA][qA];
qE pre[qA],z3[qA],topo;
bitset<qA> q5[qA],succs[qA];
bool qg=true,zm=true;
struct Sol{
ze qi=INF;
Link qe;
double q2() const{
return log(max(1e-100,double(Q+qe.qq))) - qi*zn - qe.zu*rho;
}
bool beats(const Sol& qw) const{
if(qi==INF)return false;
if(qi>qk||qw.qi>qk)return qi<qw.qi;
return q2()>qw.q2()+1e-13;
}
};
Sol qa,z5;
qE ans,q8;
bool readProblem(){
n=zr.qT();
if(n<1||n>=qA)return false;
ze Q5=zr.qT();
qk=zr.qT();
zn=1./qk;
for(int i=0;i<n;++i){
Q+=zr.qT(true);
zw[i]={zr.qT(),zr.qT()};
zi+=Q5*zw[i].z0+zr.qT()*zw[i].zB;
if(zM(zw[i],zw[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qq=zr.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zu=zr.qT(true);
int m=zr.qT();
qg=(m==0);
while (m--){
int u=zr.qT()-1,v=zr.qT()-1;
z3[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qT()-1;
Hi[u]=zr.qT()-1;
qg &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q5[u].count()));
for(int v:z3[u]){
q5[v]|=q5[u];
q5[v].set(u);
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
Sol eval(const qE& qb){
if(int(qb.size())!=n)return{};
Sol value{zi,{}};
ze context=0;
bitset<qA> Qh;
int qY=n;
for(int k=0;k<n;++k){
int u=qb[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zw[u].z0;
context+=zw[u].zB;
value.qe=value.qe+zq[qY][u];
qY=u;
}
return value;
}
void qN(const qE& qb){
Sol v=eval(qb);
if(v.qi<z5.qi){
z5=v;
q8=qb;
}
if(v.beats(qa)){
qa=v;
ans=qb;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qJ(n),qx(n),q7(all+1);
vector<ze> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qx[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q7[qC]=q7[qC&(qC-1)]+zw[__builtin_ctz(qC)].zB;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qx[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q7[qC]*zw[u].z0);
}
}
qE zA;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qx[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qd=qC|(1<<u);
if(!(qJ[u]&~qC)&&tail[qC]==tail[qd]+q7[qC]*zw[u].z0){
zA.push_back(u);
qC=qd;
break;
}
}
}
qN(zA);
if(n>11)return false;
zA.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qP)->void{
if((++calls&4095)==0&&qz()>zI*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qN(zA);
return;
}
for(int s=qx[zA.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
ze qi=cur.qi+q7[z4]*zw[u].z0;
if(qJ[u]&~z4||qi+tail[qd]>qk)continue;
zA.push_back(u);
visit(visit,qd,{qi,cur.qe+zq[qP][u]},u);
zA.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qV(const qE& hint,bool qh,double focus){
vector<int> Qb(n),rel(n),QE(n),qR(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qb[u]=qh?n-1-Lo[u]:Hi[u];
++QE[Qb[u]];
qR[u]=(qh?z3[u]:pre[u]).size();
}
for(int i=0,zd=0;i<n;++i){
zd+=QE[i];
QE[i]=i+1-zd;
}
qE result;
int qY=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qj=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||Qb[u]>bound)continue;
Link zR=qh?zq[u][qY]:zq[qY][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qq/qn-rho*zR.zu)+.04*z8());
if(bid>qj){qj=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qh?pre[pick]:z3[pick])) --qR[v];
for(int j=i+1;j<Qb[pick];++j) --QE[j];
result.push_back(pick);
qY=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qh=false){
qE qv(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qB)->bool{
for(int v:(qh?pre[u]:z3[u])) if(Qa[v]!=qB){
Qa[v]=qB;
if(qv[v]<0||self(self,qv[v],qB)){
qv[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qv;
}
qE contract(qE qv,bool qh,bool& unique){
vector<zC> size(zw,zw+n);
vector<qE> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qE qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
ze zy=u<0?0:zM(size[u],size[v]);
if(u<0||(qh?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qv[u]<0?qU:q9[qv[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qv[u]>=0) size[qv[u]]=size[qv[u]]+size[u];
for(int& p:qv) if(p==u) p=qv[u];
}
if(qh) reverse(qU.begin(),qU.end());
return qU;
}
void Qp(const qE& a,const qE& b,double zl,int Qt){
if(a.empty()||b.empty()||qz()>=zl)return;
const qE* zg[2]={&a,&b};
int QR[qA],where[qA],qJ[qA]={};
int count[2]={int(a.size()),int(b.size())};
ze zB[2][qA]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zg[s])[j];
QR[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zw[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zd=(count[0]+1)*stride;
struct Step{ ze qI; int u,to; };
struct Cell{
ze low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(zd);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zO=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zg[s])[index],to=at+(s?1:stride);
if(zO<Lo[u]||zO>Hi[u]||qJ[u]>zO-index||grid[to].low==INF)continue;
ze qr=zw[u].z0*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qR++]={qr,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
ze Qu=qk-zi-grid[0].low;
qE qb;
for(int at=0;at!=zd-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qb.push_back(move.u);
at=move.to;
}
qN(qb);
if(Qu<0)return;
vector<array<double,2>> value(zd);
double zH=1,low=1,high=0;
for(int it=0;it<Qt&&qz()<zl;++it){
double qn=max(1,Q+qa.qe.qq);
auto zR=[&](int u,int v){ return zq[u][v].qq/qn-zq[u][v].zu*rho; };
for(int at=zd-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qR ? -1e100:0.;
for(int h=0;h<zb.qR;++h)
future=max(future,zR(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qI*zn;
}
}
int qY=n;
ze qL=Qu;
qb.clear();
bool constrained=false;
for(int at=0;at!=zd-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zR(qY,cell.move[1].u)>value[at][0]+zR(qY,cell.move[0].u);
if(cell.move[k].qI>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qI;
qY=x.u;
qb.push_back(qY);
at=x.to;
}
qN(qb);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qq==qn)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zo,const qE& qd){
int a[3][qA],l[3]={},id[qA],at[qA],need[qA][3]={};
ze sum[3][qA]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),z0=1;
for(int pass=0;pass<9&&qz()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zI*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
ze t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qj=dp[z%M][i];qj=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qn-e.zu*rho;
if(d>qj){qj=d;from[z][i]=j;}
}
qj-=(t-zw[u].zB)*zw[u].z0*zn*z0;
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
Sol r=eval(q);qN(q);
if(r.qi>qk){z0*=10;continue;}
if(z0>1)return false;
if(qn==Q+r.qe.qq)return true;
qn=max(1,Q+r.qe.qq);
}
return false;
}
double qK[2][qA],QX=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double qY){
double QZ[2][qA]={};
for(int h=0;h<Qt&&qz()<qY;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qj[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QZ[1-a][j];
if(q<=qj[9])continue;
int k=9;
while(k&&q>qj[k-1])qj[k]=qj[k-1],k--;
qj[k]=q;
}
double v=qj[9];
for(int k=8;k>=0;k--)v+=(qj[k]-v)*Qw;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qK,QZ,sizeof QZ);
}
void braid(qE zo,const qE& qd,int qs,double z0,double qc,bool rev,double Q3){
int m=zo.size();
if(m<2||m>96||qz()>=qc)return;
int nx[qA],id[qA],Qb[qA],Qn[qA],Qs[qA]={};
qE zg[96];
zC suf[qA];
for(int i=0;i<m;i++){
auto& l=zg[i];
for(int u=zo[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qY=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qY;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zw[u];if(rev)swap(a.z0,a.zB);
suf[u]=suf[qY]+a;Qs[u]=Qs[qY]+1;qY=u;
}
}
static ze D[qA][qA],qI[qA][qA];
static double link[qA][qA];
double qn=max(1,Q+max(qa.qe.qq,60000*(n-1)));
ze zf=zi;
for(int i=0;i<m;i++)for(int u:zg[i]){
zf+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].z0;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q5[x])[y]||Qn[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].z0;
};
ze x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zf+=D[zg[i][0]][zg[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qq/qn-e.zu*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?q5[j][i]:q5[i][j])||Qn[i]+1>Qb[j]||Qn[j]>Qb[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qA][qA],Z[qA][qA],P[qA][qA];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zn*n*z0;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q5[p])[q]||Qn[p]+1>Qb[q]||Qn[q]>Qb[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qP,qY;ze qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qP,u;};
vector<Record> hist;hist.reserve(2*qs*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qy[i]=zg[i][0];
vector<State> qS(1,first),zS;
int size=1;while(size<2*m*qs)size*=2;
vector<int> qB(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qs);
uint64_t QN[qA],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QN[i]=zv;}
double Zd=z0*zn;
double bias[qA];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q3/n;
for(int k=0;k<n;k++){
if(qz()>qc)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qy;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qb[a[i]]<=k){
if(Qf!=-1||Qb[a[i]]<k){Qf=-2;break;}
Qf=i;
}
if(Qf==-2)continue;
for(int i=Qf<0?0:Qf;i<(Qf<0?m:Qf+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z3[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
ze c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qk?p.top.val+link[p.top.qY][u]:-1e90;
double y=p.alt.qr+c<=qk?p.alt.val+link[p.alt.qY][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qP,u,q.qr+c};
uint64_t key=p.key^QN[u];
int h=key&(size-1);
while(qB[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qB[h]!=k){
qB[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qs){
nth_element(buf.begin(),buf.begin()+qs,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qs);
}
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qS[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qP,e->qY});e->qP=hist.size()-1;
}
}
qS.swap(zS);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qE qb;
for(int k=e.qP;k>=0;k=hist[k].qP)qb.push_back(hist[k].u);
if(!rev)reverse(qb.begin(),qb.end());
qN(qb);
}
}
bool QH(){
qE qm=topo;
stable_sort(qm.begin(),qm.end(),[](int x,int y){return Hi[x]<Hi[y];});
qN(qV(qm,false,0));
qN(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qk;
if(smallProblem())return true;
qE qv=cover();
qE qd(n,-1),zo;
for(int u=0;u<n;++u){
if(qv[u]<0) zo.push_back(u);
else qd[qv[u]]=u;
}
if(zo.size()==1)return qa.qi<=qk;
if(zo.size()==3&&weave(zo,qd))return true;
int zN=0;
for(int u=0;u<n;u++)zN+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&zN>60*n){
int m=zo.size();
int qs=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zo,qd,z?qs:qs/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qE zg[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qd[u]) zg[s].push_back(u);
Qp(zg[0],zg[1],min(zI*.65,qz()+.25),22);
}
if(zm)return false;
qE z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zI*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qv;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z3[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qE qb=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qb[i]]=i;
Sol v=eval(qb);
qN(qb);
if(v.qi==qk&&unique)return true;
if(v.qi>qk){
qN(qV(qb,back,0));
qN(qV(qb,!back,0));
}
if(qa.qi<=qk&&mode>=2)break;
}
stable_sort(qm.begin(),qm.end(),[](int x,int y){return zM(zw[x],zw[y])>0;});
qN(qV(qm,false,0));
qN(qV(qm,true,0));
return false;
}
bool Qm=false;
qE matching(double qn,double z0,double noise,double qc,const vector<qE>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qE& qd){
qE qb;
qb.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q4) qb.push_back(u);
else qb.insert(qb.end(),pieces[u].begin(),pieces[u].end());
}
return qb;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q4){
Link e=zq[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zu-e.qq/qn;
continue;
}
double w=rho*zq[u][v].zu-zq[u][v].qq/qn;
if(u<n&&v<n){
if(q5[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z0*max(0LL,-zM(zw[u],zw[v]))*zn;
}
qr(u,v)=w+noise*z8()/n;
}
vector<int> zV(m,-1),qd(m,-1),qP(m);
vector<double> zj(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zt=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zF=-1;
double QJ=0;
while (u!=-1){
double zf=u==QG?0:QJ-qr(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qP[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zV[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zt+1e-12)return false;
QJ=qF[v];
done[v]=1;
zF=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qF[j]-QJ;
while (zF>=0){
u=qP[zF];
zV[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qc)return{};
if(!augment(row))return{};
}
if(zm&&z0==0&&noise==0&&qn==Q+qa.qe.qq){
double internal=0;
if(q4) for(auto& qb:pieces) for(int i=1;i<int(qb.size());++i){
Link e=zq[qb[i-1]][qb[i]];
internal+=rho*e.zu-e.qq/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qz()>=qc||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q2=log(qn)-1.+Q/qn-sum-z5.qi*zn;
if(Q2<=qa.q2()+1e-12)return;
vector<int> cycle;
bitset<qA> Qh;
for(int i=0;i<m;++i) if(!Qh[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qh[u];u=qd[u]){
Qh.set(u);
++size;
if(!locked[qd[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qN(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qz()>=qc||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zj[v]+Q2-qa.q2();
if(augment(u,zt)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zj=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q4&&leafBound<=qa.q2()+1e-11)
Qm=true;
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
priority_queue<Join> Q4;
auto qO=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q4.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qz()>=qc||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zJ(double qc){
if(n<12)return;
vector<double> z7(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qc;++iter){
double qn=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zp(min(n,120)));
int center=zp(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zq[u][v].qq/qn-rho*zq[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z8();
switch (iter%4){
case 0: z+=3.*zR(u,v);break;
case 1: z-=2.*max({zR(u,pivot),zR(pivot,u),zR(v,pivot),zR(pivot,v)});break;
case 2: z+=zR(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qA> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qN(matching(qn,0.,0.,min(qc,qz()+.014),QO));
}
}
struct Node{
ze zB,zY;
int begin,end;
};
struct Edge{
int u,to;
ze qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qk&&upperLog<=qa.q2()+1e-11;
}
void zh(vector<Node>& q0,vector<Edge>& qe,double qc,bool qM=false,bool full=false){
auto QL=[&](const qE& zA,ze=INF){
if(qM) qN(qE(zA.rbegin(),zA.rend()));
else qN(zA);
};
int end=q0.size()-1;
q0[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qG=q0[i];
int qN=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qe[j];
if(q0[x.to].zY==INF)continue;
x.qI+=q0[x.to].zY;
qG.zY=min(qG.zY,x.qI);
qe[qN++]=x;
}
qG.end=qN;
for(int j=qG.begin;j<qG.end;++j) qe[j].qI-=qG.zY;
}
if(q0[0].zY>=INF)return;
const ze Qj=qk-zi-q0[0].zY;
qE qb;
qb.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qI) ++e;
qb.push_back(qe[e].u);
i=qe[e].to;
}
QL(qb,qk-Qj);
if(Qj<0)return;
vector<ze> QF(q0.size(),INF);
QF[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qG=q0[i];
int begin=qG.begin;
qG.begin=z4;
if(QF[i]<=Qj) for(int j=begin;j<qG.end;++j){
Edge x=qe[j];
ze qr=QF[i]+x.qI;
if(qr>Qj)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z4++]=x;
}
qG.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
ze lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qq);
auto zE=[&](int u,int v){
if(qM) swap(u,v);
return zq[u][v].qq/qn-rho*zq[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qc)return;
const auto& qG=q0[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qj=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qj=max(qj,qe[p].value+zE(x.u,qe[p].u));
x.value=qj-lambda*zn*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
ze zQ=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qG=q0[i];
int Ql=qG.begin;
double qj=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qj){qj=d;Ql=p;}
}
const auto& x=qe[Ql];
zQ+=x.qI;
qq+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
ze left=Qj;
qb.clear();
int qY=n;
for(int i=0;i!=end;){
const Node& qG=q0[i];
int Ql=-1;
double qj=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zE(qY,qe[p].u);
if(d>qj&&qe[p].qI<=left){
qj=d;
Ql=p;
}
}
auto& x=qe[Ql];
qb.push_back(x.u);
left-=x.qI;
qY=x.u;
i=x.to;
}
QL(qb,qk-left);
if(full){
double bound=log(qn)-1.+Q/qn+qq
+zn*(double(Qj)-qk-lambda*zQ+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qj&&(lambda==1||zQ==Qj) &&
qn!=max(1,Q+qa.qe.qq)&&pass<4){
qn=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Qj){
lo=lambda; lowGain=qq; lowCost=zQ;
} else{
hi=lambda; highGain=qq; highCost=zQ;
if(lambda==1||zQ==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qc||Qj==0||qn<=1)return;
const double q1=log(qn)-1.+Q/qn-(qk-Qj)*zn;
double zF=qa.q2()-q1;
struct Label{ double zE; ze money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qb.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qP,ze cash,double qu)->void{
if((++calls&2047)==0&&(qz()>=qc||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qu>zF+1e-12){
QL(qb);
zF=qa.q2()-q1;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q0[qG].begin;p<q0[qG].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zE(qP,x.u)+x.value;
if(qu+value+(lambda-1)*cash*zn<=zF+1e-12)continue;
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
ze rest=cash-x.qI;
double zG=qu+zE(qP,x.u)-x.qI*zn;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zE>=zG){dominated=true;break;}
if(z.money<=rest&&z.zE<=zG) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zG,rest,first[p]});
first[p]=int(labels.size())-1;
qb.push_back(x.u);
go(go,x.to,x.u,rest,zG);
qb.pop_back();
}
};
explore(explore,0,n,Qj,0.);
}
void QA(double qc){
using Set=bitset<qA>;
if(qg&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qs=0;
for(int u=0;u<n;++u) qs+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qs);
}
if(peak>32&&n>20){
qE qv=cover();
if(count(qv.begin(),qv.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qA];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qS(1),zS;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qB(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qE qL;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QS=q0.size();
for(const auto& p:qS){
if((zf&255)==0&&(qz()>qc||qe.size()>680000||q0.size()>240000))return;
q0[zf].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.z4[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q5[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qB[h]==k&&zS[table[h]].z4!=add) h=(h+1)&65535;
if(qB[h]!=k){
if(zS.size()>=25000)return;
qB[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
q0.push_back({q0[zf].zB+zw[u].zB,INF,0,0});
}
qe.push_back({u,QS+table[h],q0[zf].zB*zw[u].z0,0});
}
q0[zf].end=int(qe.size());
++zf;
}
if(zS.empty())return;
qS.swap(zS);
}
if(qz()<qc&&qS.size()==1) zh(q0,qe,qc,false,true);
}
struct zP{
int Q1,Q6,QK,end;
};
struct zL{
qE qH;
int zO[qA];
zC qZ[qA];
Sol value;
double qy=0;
ze Qj;
explicit zL(qE zA):qH(move(zA)),value(eval(qH)),Qj(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zO[u]=k;
qZ[k+1]=qZ[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool QW(zP m) const{
if(qg)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z3[u]) if(zO[v]>=b&&zO[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zO[v]>=b&&zO[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qH[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qH[k]])return false;
}
return true;
}
double test(zP m,double qo,Sol& qX,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qg&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qo;
ze Qe=0;
if(!zm){
zC left=qZ[b]-qZ[a],middle=qZ[c]-qZ[b],right=qZ[d]-qZ[c];
Qe=zM(left,middle+right)+zM(middle,right);
}
ze qi=value.qi+Qe;
if(qi>Qj)return qo;
int Qy=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zy=zq[Qy][u]+zq[y][tail]-zq[Qy][x]-zq[v][tail];
if(b==c) zy=zy+zq[v][x]-zq[y][u];
else{
int f=qH[b],l=qH[c-1];
zy=zy+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qe*zn+rho*zy.zu;
if(qi>qk||value.qi>qk)
charge+=qy*zn*(max(0LL,qi-qk)-max(0LL,value.qi-qk));
int zf=Q+value.qe.qq;
double gainChange=0;
if(zy.qq){
if(zf>0&&zf+zy.qq>0){
double r=double(zy.qq)/zf;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zy.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QI&&!QW(m)))return qo;
qX={qi,value.qe+zy};
return deltaScore;
}
void apply(zP m,Sol qX){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qX;
if(value.beats(qa)||value.qi<z5.qi) qN(qH);
}
void zZ(double qc,int sweeps){
Qj=max(qk,value.qi);
qy=value.qi>qk?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zp(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qc)return;
double qo=1e-13;
Sol qX;
zP qj{};
auto consider=[&](zP m){
Sol zG;
double d=test(m,qo,zG);
if(d>qo){
qo=d;
qj=m;
qX=zG;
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
if(qj.end){
apply(qj,qX);
Qj=max(qk,value.qi);
}
}
}
}
};
vector<int> outE[qA],inE[qA];
void QQ(){
int zN=0;for(int i=0;i<n;i++)zN+=Hi[i]-Lo[i];
pr=zN>=70*n&&n>50&&qz()<1.14;
if(pr&&!zm&&qk>=z5.qi&&qk-z5.qi<=qk/82)
QX=clamp(.047*qk/(qk-z5.qi+.001*qk),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qk)qn=max(qn*.8,double(Q+qa.qe.qq));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zM(zw[i],zw[j])>0;});
int loc[qA];
zC cum[qA];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float qm[qA][qA];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zu-zq[i][j].qq/qn;
if(!zm){
zC p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zM(zw[s[k]],p)>0) l=k+1;
else h=k;
}
ze d=zM(zw[s[a]],cum[l]-cum[a+1])+zM(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zM(zw[j],zw[i]);
z+=d*zn*.95*QX;
}
qm[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any()?0.:-double(qm[i][j]);},zm?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qm[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any())continue;
ranks.emplace_back(qm[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zP propose(const zL& qb){
int i=zp(n),j=0;
unsigned kind=zp(16);
if(kind<8){
int u=qb.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zp(wanted.size()),zp(wanted.size()));
j=qb.zO[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zp(kind>=6?min(33,n):7);
if(zp(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zp(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zp(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int zN=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zp(min(zN/2,8));
int right=zp(2)?left:1+zp(min(zN-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zp(min(zN-1,12));
int k=zp(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zL& r,double temp){
int i=zp(n);
int len=1;
if(zp(3)) len+=zp(min(n-i,zp(3)?4:14));
int e=i+len;
const qE& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zO[p]<i) lo=max(lo,r.zO[p]+1);
for(int s:z3[u]) if(r.zO[s]>=e) hi=min(hi,r.zO[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zR=[&](int a,int b){
return zq[a][b].qq*slope-zq[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zC load=r.qZ[e]-r.qZ[i];
double za[qA];
ze spare=r.Qj-r.value.qi;
za[i]=insert(r.at(i-1),r.at(e));
double qj=za[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
ze qr=zM(r.qZ[i]-r.qZ[j],load);
za[j]=qr<=spare?insert(r.at(j-1),u)-qr*zn:-1e80;
qj=max(qj,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
ze qr=zM(load,r.qZ[j+len]-r.qZ[e]);
za[j]=qr<=spare?insert(u,r.at(j+len))-qr*zn:-1e80;
qj=max(qj,za[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(za[j]+9*temp>qj) sum+=exp((za[j]-qj)/temp);
za[j]=sum;
}
int j=lower_bound(za+lo,za+hi+1,z8()*sum)-za;
if(j==i||j>hi)return;
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zD(qE a,qE b,bool qh,double qc){
if(a==b||qz()>=qc)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qA],ib[qA];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qA]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qc)return;
int q1=q0.size();
qd.clear();
for(auto Q7:qS){
int x=Q7.x,y=Q7.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zO=qh?n-1-k:k;
if(zO<Lo[u]||zO>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q6=zw[u];
if(qh) swap(q6.zB,q6.z0);
if(index[i]<q1){
index[i]=int(q0.size());
q0.push_back({q0[at].zB+q6.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zB*q6.z0,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zh(q0,qe,qc,qh);
}
void bridge(zL& r,double temp){
int k=zp(n),u=r.qH[k];
bool qh=zp(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zp(adj.size()),zp(adj.size()))],j=r.zO[v];
if(qh) swap(k,j);
if(j==k+1)return;
zP qj{};
Sol pick;
double zI=temp*log(z8());
auto qO=[&](zP m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;qj=m;pick=val;}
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
if(qj.end) r.apply(qj,pick);
}
void Za(zL& qU,double qc,int qp){
double begin=qz();
if(qc<=begin)return;
bool qW=!zm&&z5.qi>=qk-qk/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zm&&qg) heat*=.48;
if(!zm&&qg&&!qp) heat=.094/n;
if(!qW&&!zm&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qU.qH;
qU.Qj=qW&&qp%3!=0?qk+qk/500:qk;
for(;;){
double t=(qz()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zm?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qg&&!qW){
qE qa=ans;
zD(qa,qU.qH,qp&1,min(qc,qz()+.006));
zD(checkpoint,qU.qH,!(qp&1),min(qc,qz()+.006));
checkpoint=qU.qH;
nextJoin+=.16;
}
qU.qy=5+200*t*t*t;
if(t>.83&&qU.value.qi>qk) qU=zL(ans);
if(t>.83) qU.Qj=qk;
if(!qW&&!zm){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qg?10:52;
for(int k=0;k<moves;++k) QU(qU,temp*.92);
}
for(int q6=0,zd=qW||zm?1024:448;q6<zd;++q6){
zP move=propose(qU);
if(!move.end)continue;
Sol qX;
double zt=temp*log(z8());
if(qU.test(move,zt,qX)>zt) qU.apply(move,qX);
}
}
}
qE Qo(qE ref,int qD,int qs,bool qM,double z0,
double bias,double qc,bool zU=false){
using zK=uint64_t;
if(qz()>=qc||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qA],rel[qA],Qb[qA];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qM?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qD,qM?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qM?zq[v][u]:zq[u][v];
return n*(e.qq/qn-rho*e.zu);
};
double row[qA]={},col[qA]={};
for(int q6=0;q6<4&&bias>0;++q6){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q6&1)?b:a,v=(q6&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
(qM?q5[v][u]:q5[u][v]))continue;
double z=worth(u,v)-((q6&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q6&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Ze{int u,zc;};
struct End{double qu;int u,zc;};
struct Group{zK qC;End qj,qw;};
vector<Ze> history;
history.reserve(2*qs*n);
vector<Group> ql,qd;
const End empty{-1e80,n,-1};
ql.push_back({(zK(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qs*(4*qD+8)) size*=2;
vector<int> Q0(size,-1),qB(size,-1);
vector<zK> keys(size);
qd.reserve(qs*(qD+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zW;
int Qc=0;
if(zU){
q0.reserve(n*qs+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qs*4));
list.reserve(qs*(qD+2));
zW.resize(qs*(qD+2)+1);
}
const double Zd=(qM?-1.:1.)*n*z0*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qc)return{};
int left=k-qD,right=min(n-1,k+qD);
zK need[64]={},zl[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zl[max(0,Qb[u]-k)]|=zK(1)<<p;
for(int a:(qM?z3[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:ql){
zK z2=full&~g.qC;
zK qx=z2&released;
if(!(g.qC&1)) qx&=1;
for(int d=0;d<qD&&qx;++d){
zK Qk=z2&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qx&=Qk;break;}
}
if(!qx)continue;
const double* a=&q4[g.qj.u*(n+1)];
const double* b=&q4[g.qw.u*(n+1)];
zC crossed;
while (qx){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zK bit=zK(1)<<p;
z2^=bit;
if(qx&bit){
qx^=bit;
if(!(need[p]&~g.qC)){
double s=g.qj.qu+a[u],t=g.qw.qu+b[u];
double value=max(s,t)-Zd*zM(crossed,zw[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qj.zc:g.qw.zc};
zK zb=(g.qC|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qB[h]==k&&qd[Q0[h]].qC!=zb) h=(h+1)&(size-1);
if(qB[h]!=k){
qB[h]=k;
keys[h]=zb;
Q0[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qu>e.qj.qu){e.qw=e.qj;e.qj=end;}
else if(end.qu>e.qw.qu) e.qw=end;
}
if(zU) list.push_back({Qc+int(&g-ql.data()),u,Q0[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qs){
nth_element(qd.begin(),qd.begin()+qs,qd.end(),
[](const Group& a,const Group& b){return a.qj.qu>b.qj.qu;});
if(zU){
zK Qd=(zK(1)<<qD)-1;
for(int i=qs;i<int(qd.size());++i) if(qd[i].qC==Qd){
swap(qd[i],qd[qs-1]);
break;
}
}
qd.resize(qs);
}
if(zU){
int q1=q0.size();
q0.resize(q1+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qB[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qB[h]!=k)return{};
zW[Q0[h]]=q1+i;
}
int it=0;
for(int j=Qc;j<q1;++j){
Node& qG=q0[j];
qG.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zb];
if(to<0)continue;
int u=x.u;
zC q6=zw[u];
if(qM) swap(q6.zB,q6.z0);
q0[to].zB=qG.zB+q6.zB;
qe.push_back({u,to,qG.zB*q6.z0,0});
}
qG.end=qe.size();
}
Qc=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qj);
if(g.qw.qu>-1e75) save(g.qw);
}
ql.swap(qd);
}
qE qb;
for(int i=ql[0].qj.zc;i>=0;i=history[i].zc) qb.push_back(history[i].u);
if(!qM) reverse(qb.begin(),qb.end());
qN(qb);
if(zU&&qz()<qc) zh(q0,qe,qc,qM);
return qb;
}
void bandSearch(qE zf,int w,double qc){
if(qz()>=qc||zf.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qA],qJ[qA];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qJ[j-left]=qC;
}
int nextLayer=q0.size();
qd.clear();
unsigned qx=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qx|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
q0[id].begin=qe.size();
ze zB=q0[id].zB;
unsigned q3=(qC&1)?qx&~qC:qx&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qJ[j]&~qC)continue;
int u=zf[left+j],zb=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=q0.size();
q0.push_back({zB+zw[u].zB,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zB*zw[u].z0,0});
}
q0[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(q0,qe,qc);
}
void remix(const qE& qb,double qc,int Qt){
qE zg[2];
int run=1+zp(6),QR=0;
for(int u:qb){
if(!zp(run)) QR^=1;
zg[QR].push_back(u);
}
Qp(zg[0],zg[1],qc,Qt);
}
void rescue(double qc){
for(int k=0;k<90&&qz()<qc&&qa.qi>qk;++k){
bool back=k%2,unique;
auto& q0=back?pre:z3;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zp(i+1)]);
}
qE qb=contract(cover(back),back,unique);
qN(qb);
if(qa.qi>qk) qN(qV(qb,back,0));
}
for(int it=0;qa.qi>qk&&qz()<qc;++it){
if(!q8.empty()){
zL work(q8);
work.zZ(min(qc,qz()+.08),12);
if(qa.qi>qk) bandSearch(q8,4,qc);
if(qa.qi>qk&&qz()<qc)
Qo(q8,14+it%3*5,160,it%2,1e11,0.,min(qc,qz()+.25),true);
if(qa.qi<=qk)return;
for(int t=0;t<4&&qz()<qc;++t) remix(q8,qc,0);
}
if(qa.qi<=qk)return;
qE qv(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z3[u]:pre[u];
if(!q3.empty()) qv[u]=q3[zp(q3.size())];
}
qE qb=contract(qv,back,unique);
qN(qb);
for(int dir=0;dir<2;++dir){
qE qX=qV(qb,dir,0);
qN(qX);
if(qa.qi<=qk)return;
if(!qX.empty()&&qz()<qc){
zL repair(qX);
repair.zZ(min(qc,qz()+.04),8);
}
}
}
}
qE bundles(const qE& Qd,double jitter,bool inverse){
struct Block{
qE qb;
int rel,Qb;
double center;
bitset<qA> in,qP,qd;
};
vector<Block> q9(n);
int zV[qA],Qq[qA];
for(int k=0;k<n;++k){
int u=Qd[k];
zV[u]=u;
Qq[u]=k;
auto& b=q9[u];
b.qb={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qP=q5[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zq[u][v].qq/max(1.,Q+88000.*(n-1))-zq[u][v].zu*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qu=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zy=qu-.5*(row+col);
double zH=zy+.27*qu+jitter*(z8()-.5);
zH-=.12*abs(Qq[u]-Qq[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qb.size(),sz=len+y.qb.size();
if(sz>30||x.qb.back()!=u||y.qb.front()!=v||(x.qP&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qP|y.qP)&~all;
auto z3=(x.qd|y.qd)&~all;
if((pre&z3).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z3.count())});
if(lo>hi)continue;
for(int z:y.qb) zV[z]=a;
x.qb.insert(x.qb.end(),y.qb.begin(),y.qb.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qP=pre;x.qd=z3;
x.center+=y.center;
y.qb.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qb.empty())continue;
double k=b.center/b.qb.size();
double place=.75*k+.25*(b.rel+b.Qb+b.qb.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qb=q9[a].qb;
hint.insert(hint.end(),qb.begin(),qb.end());
}
return qV(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qA][qA];
static int qB=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qA]={},in[qA]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qq*denom-z.zu*rho;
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
int zN=0; for(int i=0;i<n;i++)zN+=Hi[i]-Lo[i];
bool narrow=zN<n*100;
double qn=heat/n;
int Qh[qA]={},Zc=0;
qE ql=ans;
double qP=qa.q2();
static float qr[qA][qA];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qt[qA][qA];
vector<pair<int,int>> touched;
auto zd=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qt[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qt[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=ql[k-1],v=ql[k];
if(!qt[u][v])touched.push_back({u,v});
qt[u][v]+=.064/n;qr[u][v]=w(u,v)-qt[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q7=6;
zL QD(ans);
double QB=0;
while(qz()<stop){
double rent=0;
if(QX>1){
qP=QD.value.q2()-QB;
rent=(QX-1)*zn*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zL r=QD;
double z1=QB,zT=0;
qE branch;
double zz=-1e90;
double zx=qa.q2();
++tries;++qB;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zp(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zp(2);
double zs=qn*(.3+z8())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zp(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zO[list[zp(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zp(n+1-l);
if(zp(2))cut+=l;
}
for(int z=op==1?2+zp(14):0;z>0;--z){
int k=1+zp(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qk+qk/800;
r.qy=3;
if(n>35&&tries%118==31&&qz()+.018<stop){
auto tile=[&](){
int zN=17+zp(24),qs=5;
struct Piece{int qP,cut,end,ix;double qj;};
struct Back{double q;int idx;};
static Piece cell[qA][6];
int count[qA]={};
cell[0][0]={-1,-1,n,-1,0};count[0]=1;
for(int i=0;i<n;i++){
if(i%12==0&&qz()+.004>=stop)return;
int hi=min(n,i+zN);
Back B[45];
for(int k=i;k<hi;k++){
Back z={-1e40,-1};
int v=ql[k];
for(int j=0;j<count[i];j++){
const auto &a=cell[i][j];double qq=a.qj+qr[a.end][v];
if(qq>z.q)z={qq,j};
}
B[k-i]=z;
}
auto save=[&](int k,int b,int qY,double qu){
int& m=count[k];auto t=cell[k];
if(m==qs&&qu<=t[m-1].qj)return;
int h=0;
while(h<m&&t[h].end!=qY)h++;
if(h<m&&qu<=t[h].qj)return;
if(h==m){if(h==qs)--h;else ++m;}
while(h&&t[h-1].qj<qu){t[h]=t[h-1];h--;}
t[h]={i,b,qY,B[b-i].idx,qu};
};
save(i+1,i,ql[i],B[0].q);
for(int j=i+1;j<hi;j++){
int u=ql[j-1];if(Lo[ql[j]]>i)continue;
double sum=0;
for(int k=i+1;k<j;k++)sum+=qr[ql[k-1]][ql[k]];
for(int k=j+1;k<=hi;k++){
if(i+k-j>Hi[ql[i]])break;
if(k>j+1)sum+=qr[ql[k-2]][ql[k-1]];
ze d=zm?0:zM(r.qZ[j]-r.qZ[i],r.qZ[k]-r.qZ[j]);
double qu=B[j-i].q+sum+qr[ql[k-1]][ql[i]]-d*(zn+rent);
if(count[k]==qs&&qu<=cell[k][qs-1].qj)continue;
if(!qg&&!r.QW({i,j,j,k}))continue;
save(k,j,u,qu);
}
}
}
for(int z=0;z<count[n];z++){
qE qb=ql;
for(int k=n,i=z;k>0;){
auto [a,b,u,h,w]=cell[k][i];
if(a!=b)rotate(qb.begin()+a,qb.begin()+b,qb.begin()+k);
k=a;i=h;
}
Sol v=eval(qb);
if(v.qi<=qk&&v.q2()-zd(qb)>max(zz,qP-.13/n)){
qN(qb);zz=v.q2()-zd(qb);zT=zd(qb);branch=move(qb);
}
}
};
tile();
}
if(QX>1||(!narrow&&zp(8))){
struct Q9{
zL r;
int Qk;
double qy;
};
struct Pick{
zP m;Sol v;
int qd,who,u,vv;
double qu,tax;
};
vector<Q9> qS,QC;
qS.reserve(10);QC.reserve(10);
qS.push_back({QD,cut,QB});
double QV=.81+.14*z8();
int Qi=4+zp(4);
static int Qa[qA][qA];
for(int z=0;z<min(Qv,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qo=qP-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qG=qS[j];auto& p=qG.r;
int k=qG.Qk;
Qa[p.at(k-1)][p.at(k)]=qB;
double zf=p.value.q2()-qG.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qB)return;
ze Qe=mode==0?0:zM(p.qZ[b]-p.qZ[a],p.qZ[d]-p.qZ[b]);
if(mode&&p.value.qi+Qe>qk)return;
double q=zf+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qe*zn;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qe-QD.value.qi);
if(val+.3*zs<=qo)return;
val+=.3*zs*z8();
if(val<=qo)return;
int zO=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zO=r;break;}
if(zO<num&&val<=top[zO].qu)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.QW(mv))return;
tsol={p.value.qi+Qe,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qy+qt[l][y]+qt[m][t]+qt[h][x]-qt[l][x]-qt[m][y]-qt[h][t];
if(zO==num)num=min(num+1,Qi);
while(zO&&top[zO-1].qu<val){top[zO]=top[zO-1];zO--;}
top[zO]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qo=top[num-1].qu;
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
add(p.zO[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zO[v],false);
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
int i=p.zO[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zO[u]+1;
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
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qu=p.v.q2()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qu>max(zz,qP-.16/n)){zz=qu;branch=row.qH;zT=p.tax;}
}
if(qa.q2()>zx+1e-12)break;
qS.swap(QC);
}
}else
for(int t=0;t<Qv&&qz()<stop;t++){
zP qj{};
Sol qX;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qw=-1e9,third=-1e9;
Sol ins;int send=0;zP QT{};
double bias=.019/n;
auto qO=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qB||ban[y][q]==qB)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qH[b]]+qr[r.qH[c-1]][x]-qr[y][r.qH[b]]-qr[r.qH[c-1]][u];
zC X=r.qZ[b]-r.qZ[a],Y=r.qZ[c]-r.qZ[b],Z=r.qZ[d]-r.qZ[c];
ze dc=zM(X,Y+Z)+zM(Y,Z);
ze qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qq=zy-zn*(dc+3*(max(0LL,qi-qk)-max(0LL,r.value.qi-qk)));
if(qq<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qB)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qB||ban[r.qH[c-1]][x]==qB)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double qm=qq+min(floorGap,weak)*credit+zs*z8();
Sol v;
if(qm+bias<high||qm<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qm>zc){
third=qw;qw=zc;zc=qm;QT=m;ins=v;send=carry;
}else if(qm>qw){third=qw;qw=qm;}
else third=qm;
};
const int H=close?2:zp(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zc)return;
Qh[i]=Zc;zc=qw=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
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
high=merit;qj=QT;qX=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Zc;
int rad=narrow?17:close?7:zp(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zO[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zO[v]+1);if(!--cnt)break;}}
if(!qj.end)break;
for(int k:{qj.Q1,qj.Q6,qj.QK,qj.end})ban[r.at(k-1)][r.at(k)]=qB;
auto [a,b,c,d]=qj;
auto qy=[&](int k){return qt[r.at(k-1)][r.at(k)];};
z1-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(qj,qX);
z1+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.q2()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qk&&r.value.q2()-z1>zz&&r.value.q2()-z1>qP-.175/n){
zz=r.value.q2()-z1;zT=z1;branch=r.qH;
}
if(r.value.q2()<zx-1./n)break;
cut=qd;
}
if(!qg&&tries%87==0)zD(ans,r.qH,zp(2),stop);
bool win=qa.q2()>zx+1e-12;
if(win){zX=0;q7=max(6,q7-2);}
else if(++zX%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zz>qP?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;ql=ans;QD=zL(ans);QB=zd(ans);qP=qa.q2()-QB;
}else if(zz+zT>zx-.86/n&&zz>qP+drift*log(z8())){
ql=move(branch);qP=zz;QB=zT;QD=zL(ql);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qj=-1e9;
for(int x=0;x<25;x++){
int j=1+zp(n-1),u=ql[j-1],v=ql[j];
double s=(.04/n+loss(u,v))/(1+30*n*qt[u][v]);
if(s>qj){qj=s;k=j;}
}
bump(k);
}
QB=zd(ql);qP=QD.value.q2()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qz()+.75,zI*.35));
if(!qg) QA(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qg)qf=hard-.02;
if(range>=n*95&&(qg||zm))qf=min(qf,qz()+.61);
if(qa.qi>qk) rescue(hard);
if(qa.qi>qk||qz()>=qf)return;
QQ();
if(qg){
qN(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zm){
for(int t=0;t<3&&!Qm&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qN(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qm)return;
zL Zb(ans);
Zb.zZ(min(qf,qz()+.14),16);
if(zm&&qg) zJ(min(qf,qz()+.65));
int zN=0;
for(int u=0;u<n;++u) zN+=Hi[u]-Lo[u];
bool zz=!qg&&zN<75*n;
qE Qg=q8;
if(!qg&&z5.qi<qk-qk/200){
for(int q6=0;q6<4&&qz()<qf*.13;++q6){
qE qb=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qb).qi>qk)continue;
zL zv(qb);
qN(qb);
zv.zZ(min(qf,qz()+.023),5);
zD(ans,zv.qH,q6%2,min(qf,qz()+.012));
}
}
double QY=qa.q2();
int zX=0;
for(int qp=0;qz()<qf;++qp){
if(qa.q2()>QY+1e-8){QY=qa.q2();zX=0;}
else ++zX;
if(zX>=5&&qz()>.94&&(n<=68||zN<=9*n))break;
bool qW=!zm&&z5.qi>=qk-qk/200;
if(zz&&!qW&&qz()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qi=min(qp%3==0?620:470,148000/n);
qE zv=Qo(ans,w,Qi,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zv).qi<=qk){
zL tune(zv);
tune.zZ(min(qf,qz()+.03),5);
}
}
if(!qg&&qz()<qf){
int w=qW?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qW?.25:.12)));
}
if(qW&&!qg&&qz()<qf){
int qD=qp%3==0?14:qp%3==1?21:10;
int qs=min(520,106000/n);
Qo(qp%3==0?q8:ans,qD,qs,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qp&&!qg){
double qc=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qc;++k) remix(ans,qc,qW?10:2);
}
if(zm&&qg&&qp) zJ(min(qf,qz()+.15));
qE old=ans;
qE qb=ans;
if(qp%4==2&&(qW||qg||qp>4)){
qE qw=(!qW&&!qg)?
bundles(q8,.1,zp(2)):qV(q8,zp(2),.6+z8()*2.);
Sol v=eval(qw);
if(v.qi<=qk){
qN(qw);
qb=move(qw);
} else if(qW) qb=q8;
}
if(qp&&qg&&qp%3==1){
qE qw=matching(max(1,Q+qa.qe.qq),zm?0.:5.,.02*z8(),min(qf,qz()+.12));
if(eval(qw).qi<=qk){
qN(qw);
qb=move(qw);
}
}
zL work(move(qb));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qg) slice*=.45;
if(zz&&!qW) slice*=.68;
double reserve=qg?0.:.10;
Za(work,min(qf-reserve,qz()+slice),qp);
if(!qg&&qz()<qf){
double qc=min(qf,qz()+.050);
zD(ans,work.qH,qp&1,qc);
zD(ans,Qg,!(qp&1),qc);
zD(ans,old,qp&1,qc);
Qg=work.qH;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zL polish(ans);
polish.zZ(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qk)Zf(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
