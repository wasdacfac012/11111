#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qw = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Qv = Clock::now();
double zH = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Qv).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zj(int count){ return (uint64_t(rng())*count)>>32; }
double z9(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q2=0,size=0;
int qb(){
if(q2==size){
size=fread(buffer,1,sizeof buffer,stdin);
q2=0;
if(!size)return -1;
}
return buffer[q2++];
}
zg qV(bool QR=false){
int c=qb();
while (c>=0&&c<=' ') c=qb();
zg value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qb();
}
if(!QR)return value;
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
int qp=0,zu=0;
Link operator+(Link b) const{ return{qp+b.qp,zu+b.zu}; }
Link operator-(Link b) const{ return{qp-b.qp,zu-b.zu}; }
};
struct zw{
zg zB=0,zY=0;
zw operator+(zw b) const{ return{zB+b.zB,zY+b.zY}; }
zw operator-(zw b) const{ return{zB-b.zB,zY-b.zY}; }
};
zg zL(zw a,zw b){ return b.zB*a.zY-a.zB*b.zY; }
int n,Q,Lo[qw],Hi[qw];
zg qj,zh;
double zm;
zw zr[qw];
Link zp[qw][qw];
qC pre[qw],z1[qw],topo;
bitset<qw> q1[qw],succs[qw];
bool qh=true,zo=true;
struct Sol{
zg qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zm - qe.zu*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return za()>qv.za()+1e-13;
}
};
Sol qa,z4;
qC ans,q7;
bool readProblem(){
n=zq.qV();
if(n<1||n>=qw)return false;
zg Q7=zq.qV();
qj=zq.qV();
zm=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qV(true);
zr[i]={zq.qV(),zq.qV()};
zh+=Q7*zr[i].zY+zq.qV()*zr[i].zB;
if(zL(zr[i],zr[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qp=zq.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zu=zq.qV(true);
int m=zq.qV();
qh=(m==0);
while (m--){
int u=zq.qV()-1,v=zq.qV()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qV()-1;
Hi[u]=zq.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q1[u].count()));
for(int v:z1[u]){
q1[v]|=q1[u];
q1[v].set(u);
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
Sol eval(const qC& qd){
if(int(qd.size())!=n)return{};
Sol value{zh,{}};
zg context=0;
bitset<qw> Qi;
int qS=n;
for(int k=0;k<n;++k){
int u=qd[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qi+=context*zr[u].zY;
context+=zr[u].zB;
value.qe=value.qe+zp[qS][u];
qS=u;
}
return value;
}
void qO(const qC& qd){
Sol v=eval(qd);
if(v.qi<z4.qi){
z4=v;
q7=qd;
}
if(v.beats(qa)){
qa=v;
ans=qd;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qJ(n),qx(n),q6(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qx[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q6[qA]=q6[qA&(qA-1)]+zr[__builtin_ctz(qA)].zB;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qx[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q6[qA]*zr[u].zY);
}
}
qC zz;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qx[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qb=qA|(1<<u);
if(!(qJ[u]&~qA)&&tail[qA]==tail[qb]+q6[qA]*zr[u].zY){
zz.push_back(u);
qA=qb;
break;
}
}
}
qO(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qU)->void{
if((++calls&4095)==0&&qz()>zH*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qO(zz);
return;
}
for(int s=qx[zz.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qb=z3|(1<<u);
zg qi=cur.qi+q6[z3]*zr[u].zY;
if(qJ[u]&~z3||qi+tail[qb]>qj)continue;
zz.push_back(u);
visit(visit,qb,{qi,cur.qe+zp[qU][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qC qX(const qC& hint,bool qg,double focus){
vector<int> z5(n),rel(n),QI(n),qR(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
z5[u]=qg?n-1-Lo[u]:Hi[u];
++QI[z5[u]];
qR[u]=(qg?z1[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QI[i];
QI[i]=i+1-zA;
}
qC result;
int qS=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QI[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||z5[u]>bound)continue;
Link zP=qg?zp[u][qS]:zp[qS][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zu)+.04*z9());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qg?pre[pick]:z1[pick])) --qR[v];
for(int j=i+1;j<z5[pick];++j) --QI[j];
result.push_back(pick);
qS=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qC cover(bool qg=false){
qC qu(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qt)->bool{
for(int v:(qg?pre[u]:z1[u])) if(Qc[v]!=qt){
Qc[v]=qt;
if(qu[v]<0||self(self,qu[v],qt)){
qu[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qu;
}
qC contract(qC qu,bool qg,bool& unique){
vector<zw> size(zr,zr+n);
vector<qC> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qC qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
zg zy=u<0?0:zL(size[u],size[v]);
if(u<0||(qg?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qu[u]<0?qW:q8[qu[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qu[u]>=0) size[qu[u]]=size[qu[u]]+size[u];
for(int& p:qu) if(p==u) p=qu[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qq(const qC& a,const qC& b,double zl,int Qu){
if(a.empty()||b.empty()||qz()>=zl)return;
const qC* qT[2]={&a,&b};
int QW[qw],where[qw],qJ[qw]={};
int count[2]={int(a.size()),int(b.size())};
zg zB[2][qw]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*qT[s])[j];
QW[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zr[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QW[u]!=QW[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zg qI; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(zA);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zM=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*qT[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qJ[u]>zM-index||grid[to].low==INF)continue;
zg qs=zr[u].zY*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qR++]={qs,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qw=qj-zh-grid[0].low;
qC qd;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qd.push_back(move.u);
at=move.to;
}
qO(qd);
if(Qw<0)return;
vector<array<double,2>> value(zA);
double zG=1,low=1,high=0;
for(int it=0;it<Qu&&qz()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zp[u][v].qp/qm-zp[u][v].zu*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qR ? -1e100:0.;
for(int h=0;h<zb.qR;++h)
future=max(future,zP(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zG*x.qI*zm;
}
}
int qS=n;
zg qM=Qw;
qd.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zP(qS,cell.move[1].u)>value[at][0]+zP(qS,cell.move[0].u);
if(cell.move[k].qI>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qI;
qS=x.u;
qd.push_back(qS);
at=x.to;
}
qO(qd);
if(constrained) low=zG;
else if(zG>1) high=zG;
else if(Q+qa.qe.qp==qm)break;
else continue;
zG=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zn,const qC& qb){
int a[3][qw],l[3]={},id[qw],at[qw],need[qw][3]={};
zg sum[3][qw]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qb[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zr[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zY=1;
for(int pass=0;pass<9&&qz()<zH*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zH*.65)return false;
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
double d=(!k?0:p[j])+e.qp/qm-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zr[u].zB)*zr[u].zY*zm*zY;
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
Sol r=eval(q);qO(q);
if(r.qi>qj){zY*=10;continue;}
if(zY>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qK[2][qw],QO=1;
bool pr;
template<class F>void QE(F c,double Qy,int Qu,double qS){
double Q2[2][qw]={};
for(int h=0;h<Qu&&qz()<qS;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qk[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q2[1-a][j];
if(q<=qk[9])continue;
int k=9;
while(k&&q>qk[k-1])qk[k]=qk[k-1],k--;
qk[k]=q;
}
double v=qk[9];
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qy;
Q2[a][i]+=(v-Q2[a][i])*.76;
}
}
memcpy(qK,Q2,sizeof Q2);
}
void braid(qC zn,const qC& qb,int qq,double zY,double qc,bool rev,double Q5){
int m=zn.size();
if(m<2||m>96||qz()>=qc)return;
int nx[qw],id[qw],z5[qw],z6[qw],Qt[qw]={};
qC qT[96];
zw suf[qw];
for(int i=0;i<m;i++){
auto& l=qT[i];
for(int u=zn[i];u>=0;u=qb[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qS=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qS;id[u]=i;
z5[u]=rev?n-1-Lo[u]:Hi[u];
z6[u]=rev?n-1-Hi[u]:Lo[u];
zw a=zr[u];if(rev)swap(a.zY,a.zB);
suf[u]=suf[qS]+a;Qt[u]=Qt[qS]+1;qS=u;
}
}
static zg D[qw][qw],qI[qw][qw];
static double link[qw][qw];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zg zd=zh;
for(int i=0;i<m;i++)for(int u:qT[i]){
zd+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].zY;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(qT[i].size())-1;a>=0;a--)for(int b=int(qT[j].size())-1;b>=0;b--){
int u=qT[i][a],v=qT[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q1[x])[y]||z6[x]>=z5[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].zY;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zd+=D[qT[i][0]][qT[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qp/qm-e.zu*rho;
}
if(m>=5&&m<=25){
QE([&](int i,int j){
return (rev?q1[j][i]:q1[i][j])||z6[i]+1>z5[j]||z6[j]>z5[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qw][qw],Z[qw][qw],P[qw][qw];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zm*n*zY;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q1[p])[q]||z6[p]+1>z5[q]||z6[q]>z5[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(qT[i].size())-1;a>=0;a--)for(int b=int(qT[j].size())-1;b>=0;b--){
int u=qT[i][a],v=qT[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qU,qS;zg qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Zc{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qU,u;};
vector<Record> hist;hist.reserve(2*qq*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.QA[i]=qT[i][0];
vector<State> qE(1,first),zQ;
int size=1;while(size<2*m*qq)size*=2;
vector<int> qt(size,-1),who(size);
vector<Zc> buf;buf.reserve(m*qq);
uint64_t QS[qw],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QS[i]=zv;}
double Q3=zY*zm;
double bias[qw];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q5/n;
for(int k=0;k<n;k++){
if(qz()>qc)return;
buf.clear();
for(int s=0;s<int(qE.size());s++){
const auto& p=qE[s];auto a=p.QA;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z5[a[i]]<=k){
if(Qg!=-1||z5[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||z6[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qj?p.top.val+link[p.top.qS][u]:-1e90;
double y=p.alt.qs+c<=qj?p.alt.val+link[p.alt.qS][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Q3+bias[u]-hold,q.qU,u,q.qs+c};
uint64_t key=p.key^QS[u];
int h=key&(size-1);
while(qt[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qt[h]!=k){
qt[h]=k;who[h]=buf.size();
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
zQ.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zQ[j];
t=qE[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qU,e->qS});e->qU=hist.size()-1;
}
}
qE.swap(zQ);
}
for(auto e:{qE[0].top,qE[0].alt})if(e.val>-1e80){
qC qd;
for(int k=e.qU;k>=0;k=hist[k].qU)qd.push_back(hist[k].u);
if(!rev)reverse(qd.begin(),qd.end());
qO(qd);
}
}
bool QL(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qO(qX(ql,false,0));
qO(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qC qu=cover();
qC qb(n,-1),zn;
for(int u=0;u<n;++u){
if(qu[u]<0) zn.push_back(u);
else qb[qu[u]]=u;
}
if(zn.size()==1)return qa.qi<=qj;
if(zn.size()==3&&weave(zn,qb))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zn.size();
int qq=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zn,qb,z?qq:qq/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qC qT[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qb[u]) qT[s].push_back(u);
Qq(qT[0],qT[1],min(zH*.65,qz()+.25),22);
}
if(zo)return false;
qC z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zH*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qu;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z1[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qC qd=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qd[i]]=i;
Sol v=eval(qd);
qO(qd);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qO(qX(qd,back,0));
qO(qX(qd,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zL(zr[x],zr[y])>0;});
qO(qX(ql,false,0));
qO(qX(ql,true,0));
return false;
}
bool Qn=false;
qC matching(double qm,double zY,double noise,double qc,const vector<qC>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qC& qb){
qC qd;
qd.reserve(n);
for(int u=qb[m-1];u!=m-1;u=qb[u]){
if(!q4) qd.push_back(u);
else qd.insert(qd.end(),pieces[u].begin(),pieces[u].end());
}
return qd;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q4){
Link e=zp[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zu-e.qp/qm;
continue;
}
double w=rho*zp[u][v].zu-zp[u][v].qp/qm;
if(u<n&&v<n){
if(q1[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zY*max(0LL,-zL(zr[u],zr[v]))*zm;
}
qs(u,v)=w+noise*z9()/n;
}
vector<int> zT(m,-1),qb(m,-1),qU(m);
vector<double> zi(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QK,double zt=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QK,zE=-1;
double QN=0;
while (u!=-1){
double zd=u==QK?0:QN-qs(u,qb[u])+zi[qb[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qs(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qU[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zT[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zt+1e-12)return false;
QN=qD[v];
done[v]=1;
zE=v;
u=zT[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qD[j]-QN;
while (zE>=0){
u=qU[zE];
zT[zE]=u;
swap(qb[u],zE);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qc)return{};
if(!augment(row))return{};
}
if(zo&&zY==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q4) for(auto& qd:pieces) for(int i=1;i<int(qd.size());++i){
Link e=zp[qd[i-1]][qd[i]];
internal+=rho*e.zu-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Zb=[&](auto&& dfs,int Qx)->void{
if(qz()>=qc||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qb[i]);
double Q4=log(qm)-1.+Q/qm-sum-z4.qi*zm;
if(Q4<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qw> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qz;
for(int u=i;!Qi[u];u=qb[u]){
Qi.set(u);
++size;
if(!locked[qb[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q4);
qO(expand(qb));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qb,oldOwner=zT;
auto oldPotential=zi;
int QR=0;
for(int u:cycle){
if(qz()>=qc||explored>40000){complete=false;break;}
int v=qb[u];
qb[u]=zT[v]=-1;
forbidden[u*m+v]=1;
double zt=qs(u,v)-zi[v]+Q4-qa.za();
if(augment(u,zt)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qb=oldNext;
zT=oldOwner;
zi=oldPotential;
locked[v]=1;
++QR;
}
for(int k=0;k<QR;++k) locked[qb[cycle[k]]]=0;
};
Zb(Zb,0);
if(complete&&!q4&&leafBound<=qa.za()+1e-11)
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
for(int j=i;z7[j]<0;j=qb[j]) z7[j]=zk;
++zk;
}
priority_queue<Join> Q6;
auto qP=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qb[u],y=qb[v];
Q6.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zk>1){
if(qz()>=qc||Q6.empty())return{};
auto [loss,u,v,x,y]=Q6.top();
Q6.pop();
if(z7[u]==z7[v]||qb[u]!=x||qb[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qb[u],qb[v]);
--zk;
for(int i=0;i<m;++i){ qP(u,i);qP(v,i); }
}
return expand(qb);
}
void zI(double qc){
if(n<12)return;
vector<double> z8(n);
qC cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qc;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zj(min(n,120)));
int center=zj(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zp[u][v].qp/qm-rho*zp[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z9();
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
bitset<qw> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qC> QT(1);
for(int i=0;i<n;++i){
if(split[i]) QT.emplace_back();
QT.back().push_back(ans[i]);
}
QT.push_back({n});
qO(matching(qm,0.,0.,min(qc,qz()+.014),QT));
}
}
struct Node{
zg zB,zW;
int begin,end;
};
struct Edge{
int u,to;
zg qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.za()+1e-11;
}
void zf(vector<Node>& q0,vector<Edge>& qe,double qc,bool qN=false,bool full=false){
auto QQ=[&](const qC& zz,zg=INF){
if(qN) qO(qC(zz.rbegin(),zz.rend()));
else qO(zz);
};
int end=q0.size()-1;
q0[end].zW=0;
for(int i=end-1;i>=0;--i){
Node& qF=q0[i];
int qO=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(q0[x.to].zW==INF)continue;
x.qI+=q0[x.to].zW;
qF.zW=min(qF.zW,x.qI);
qe[qO++]=x;
}
qF.end=qO;
for(int j=qF.begin;j<qF.end;++j) qe[j].qI-=qF.zW;
}
if(q0[0].zW>=INF)return;
const zg Qk=qj-zh-q0[0].zW;
qC qd;
qd.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qI) ++e;
qd.push_back(qe[e].u);
i=qe[e].to;
}
QQ(qd,qj-Qk);
if(Qk<0)return;
vector<zg> QJ(q0.size(),INF);
QJ[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qF=q0[i];
int begin=qF.begin;
qF.begin=z3;
if(QJ[i]<=Qk) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zg qs=QJ[i]+x.qI;
if(qs>Qk)continue;
QJ[x.to]=min(QJ[x.to],qs);
qe[z3++]=x;
}
qF.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zD=[&](int u,int v){
if(qN) swap(u,v);
return zp[u][v].qp/qm-rho*zp[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qc)return;
const auto& qF=q0[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zD(x.u,qe[p].u));
x.value=qk-lambda*zm*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qF=q0[i];
int Qm=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zD(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zO+=x.qI;
qp+=zD(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Qk;
qd.clear();
int qS=n;
for(int i=0;i!=end;){
const Node& qF=q0[i];
int Qm=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zD(qS,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qd.push_back(x.u);
left-=x.qI;
qS=x.u;
i=x.to;
}
QQ(qd,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zm*(double(Qk)-qj-lambda*zO+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Qk&&(lambda==1||zO==Qk) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Qk){
lo=lambda; lowGain=qp; lowCost=zO;
} else{
hi=lambda; highGain=qp; highCost=zO;
if(lambda==1||zO==Qk)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qc||Qk==0||qm<=1)return;
const double q2=log(qm)-1.+Q/qm-(qj-Qk)*zm;
double zE=qa.za()-q2;
struct Label{ double zD; zg money; int qb; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qd.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qU,zg cash,double qL)->void{
if((++calls&2047)==0&&(qz()>=qc||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qL>zE+1e-12){
QQ(qd);
zE=qa.za()-q2;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=q0[qF].begin;p<q0[qF].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zD(qU,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zm<=zE+1e-12)continue;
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
zg rest=cash-x.qI;
double zF=qL+zD(qU,x.u)-x.qI*zm;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zD>=zF){dominated=true;break;}
if(z.money<=rest&&z.zD<=zF) *link=z.qb;
else link=&z.qb;
}
if(dominated)continue;
labels.push_back({zF,rest,first[p]});
first[p]=int(labels.size())-1;
qd.push_back(x.u);
go(go,x.to,x.u,rest,zF);
qd.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QF(double qc){
using Set=bitset<qw>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qq=0;
for(int u=0;u<n;++u) qq+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qq);
}
if(peak>32&&n>20){
qC qu=cover();
if(count(qu.begin(),qu.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qw];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qE(1),zQ;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qt(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qC qM;
int z5=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++z5;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zQ.clear();
int QX=q0.size();
for(const auto& p:qE){
if((zd&255)==0&&(qz()>qc||qe.size()>680000||q0.size()>240000))return;
q0[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z5;++j) if(!p.z3[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(q1[u]&~p.z3).any())continue;
if(++branches>30)return;
Set add=p.z3;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qt[h]==k&&zQ[table[h]].z3!=add) h=(h+1)&65535;
if(qt[h]!=k){
if(zQ.size()>=25000)return;
qt[h]=k;
table[h]=int(zQ.size());
zQ.push_back({add,key});
q0.push_back({q0[zd].zB+zr[u].zB,INF,0,0});
}
qe.push_back({u,QX+table[h],q0[zd].zB*zr[u].zY,0});
}
q0[zd].end=int(qe.size());
++zd;
}
if(zQ.empty())return;
qE.swap(zQ);
}
if(qz()<qc&&qE.size()==1) zf(q0,qe,qc,false,true);
}
struct zN{
int Qv,Q8,QP,end;
};
struct zK{
qC qH;
int zM[qw];
zw ze[qw];
Sol value;
double qy=0;
zg Qk;
explicit zK(qC zz):qH(move(zz)),value(eval(qH)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zM[u]=k;
ze[k+1]=ze[k]+zr[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Za(zN m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QU=(d-c)-(b-a);
if(QU>0){
for(int k=b;k<c;++k) if(k+QU>Hi[qH[k]])return false;
} else if(QU<0){
for(int k=b;k<c;++k) if(k+QU<Lo[qH[k]])return false;
}
return true;
}
double test(zN m,double qn,Sol& qZ,bool QM=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zg Qf=0;
if(!zo){
zw left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qf=zL(left,middle+right)+zL(middle,right);
}
zg qi=value.qi+Qf;
if(qi>Qk)return qn;
int QA=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zy=zp[QA][u]+zp[y][tail]-zp[QA][x]-zp[v][tail];
if(b==c) zy=zy+zp[v][x]-zp[y][u];
else{
int f=qH[b],l=qH[c-1];
zy=zy+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qf*zm+rho*zy.zu;
if(qi>qj||value.qi>qj)
charge+=qy*zm*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zd=Q+value.qe.qp;
double gainChange=0;
if(zy.qp){
if(zd>0&&zd+zy.qp>0){
double r=double(zy.qp)/zd;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zy.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QM&&!Za(m)))return qn;
qZ={qi,value.qe+zy};
return deltaScore;
}
void apply(zN m,Sol qZ){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qZ;
if(value.beats(qa)||value.qi<z4.qi) qO(qH);
}
void zX(double qc,int sweeps){
Qk=max(qj,value.qi);
qy=value.qi>qj?1e9:0;
qC anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zj(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qc)return;
double qn=1e-13;
Sol qZ;
zN qk{};
auto consider=[&](zN m){
Sol zF;
double d=test(m,qn,zF);
if(d>qn){
qn=d;
qk=m;
qZ=zF;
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
apply(qk,qZ);
Qk=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qw],inE[qw];
void QV(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qz()<1.14;
if(pr&&!zo&&qj>=z4.qi&&qj-z4.qi<=qj/82)
QO=clamp(.047*qj/(qj-z4.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zL(zr[i],zr[j])>0;});
int loc[qw];
zw cum[qw];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zr[s[i]];}
static float ql[qw][qw];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zu-zp[i][j].qp/qm;
if(!zo){
zw p=zr[i]+zr[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zL(zr[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zL(zr[s[a]],cum[l]-cum[a+1])+zL(cum[b]-cum[l],zr[s[b]]);
if(loc[i]>loc[j])d+=zL(zr[j],zr[i]);
z+=d*zm*.95*QO;
}
ql[i][j]=z;
}
if(pr){
QE([&](int i,int j){
return q1[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q1[j]).any()?0.:-double(ql[i][j]);},zo?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q1[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q1[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zN propose(const zK& qd){
int i=zj(n),j=0;
unsigned kind=zj(16);
if(kind<8){
int u=qd.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zj(wanted.size()),zj(wanted.size()));
j=qd.zM[wanted[z8]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zj(kind>=6?min(33,n):7);
if(zj(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zj(n);
else{
int qB=min(n,kind<11?13:49);
j=i+zj(2*qB+1)-qB;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z2=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zj(min(z2/2,8));
int right=zj(2)?left:1+zj(min(z2-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zj(min(z2-1,12));
int k=zj(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QZ(zK& r,double temp){
int i=zj(n);
int len=1;
if(zj(3)) len+=zj(min(n-i,zj(3)?4:14));
int e=i+len;
const qC& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:z1[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zP=[&](int a,int b){
return zp[a][b].qp*slope-zp[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zw load=r.ze[e]-r.ze[i];
double q9[qw];
zg spare=r.Qk-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qs=zL(r.ze[i]-r.ze[j],load);
q9[j]=qs<=spare?insert(r.at(j-1),u)-qs*zm:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qs=zL(load,r.ze[j+len]-r.ze[e]);
q9[j]=qs<=spare?insert(u,r.at(j+len))-qs*zm:-1e80;
qk=max(qk,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qk) sum+=exp((q9[j]-qk)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z9()*sum)-q9;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zC(qC a,qC b,bool qg,double qc){
if(a==b||qz()>=qc)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qw],ib[qw];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qE(1,{0,0}),qb;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qw]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qc)return;
int q2=q0.size();
qb.clear();
for(auto Q9:qE){
int x=Q9.x,y=Q9.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zw q5=zr[u];
if(qg) swap(q5.zB,q5.zY);
if(index[i]<q2){
index[i]=int(q0.size());
q0.push_back({q0[at].zB+q5.zB,INF,0,0});
qb.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zB*q5.zY,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qb.empty())return;
qE.swap(qb);
}
zf(q0,qe,qc,qg);
}
void bridge(zK& r,double temp){
int k=zj(n),u=r.qH[k];
bool qg=zj(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zj(adj.size()),zj(adj.size()))],j=r.zM[v];
if(qg) swap(k,j);
if(j==k+1)return;
zN qk{};
Sol pick;
double zH=temp*log(z9());
auto qP=[&](zN m){
Sol val;
double d=r.test(m,zH,val);
if(d>zH){zH=d;qk=m;pick=val;}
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
if(qk.end) r.apply(qk,pick);
}
void Zd(zK& qW,double qc,int qo){
double begin=qz();
if(qc<=begin)return;
bool qY=!zo&&z4.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zo&&qh) heat*=.48;
if(!zo&&qh&&!qo) heat=.094/n;
if(!qY&&!zo&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qW.qH;
qW.Qk=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zo?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qC qa=ans;
zC(qa,qW.qH,qo&1,min(qc,qz()+.006));
zC(checkpoint,qW.qH,!(qo&1),min(qc,qz()+.006));
checkpoint=qW.qH;
nextJoin+=.16;
}
qW.qy=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zK(ans);
if(t>.83) qW.Qk=qj;
if(!qY&&!zo){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QZ(qW,temp*.92);
}
for(int q5=0,zA=qY||zo?1024:448;q5<zA;++q5){
zN move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zt=temp*log(z9());
if(qW.test(move,zt,qZ)>zt) qW.apply(move,qZ);
}
}
}
qC Qp(qC ref,int qB,int qq,bool qN,double zY,
double bias,double qc,bool zS=false){
using zJ=uint64_t;
if(qz()>=qc||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qw],rel[qw],z5[qw];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qN?n-1-Hi[u]:Lo[u]);
z5[u]=min(i+qB,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zp[v][u]:zp[u][v];
return n*(e.qp/qm-rho*e.zu);
};
double row[qw]={},col[qw]={};
for(int q5=0;q5<4&&bias>0;++q5){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qB-1);
int right=a==n?n:min(n,loc[a]+2*qB+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q5&1)?b:a,v=(q5&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(z5[u]<n-1)continue; }
else if(rel[u]+1>z5[v]||z5[u]+1<rel[v] ||
(qN?q1[v][u]:q1[u][v]))continue;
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
struct Group{zJ qA;End qk,qv;};
vector<Zg> history;
history.reserve(2*qq*n);
vector<Group> qG,qb;
const End empty{-1e80,n,-1};
qG.push_back({(zJ(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qq*(4*qB+8)) size*=2;
vector<int> QD(size,-1),qt(size,-1);
vector<zJ> keys(size);
qb.reserve(qq*(qB+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zU;
int Qd=0;
if(zS){
q0.reserve(n*qq+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qq*4));
list.reserve(qq*(qB+2));
zU.resize(qq*(qB+2)+1);
}
const double Q3=(qN?-1.:1.)*n*zY*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qc)return{};
int left=k-qB,right=min(n-1,k+qB);
zJ need[64]={},zl[64]={},released=0;
zJ full=(zJ(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zJ(1)<<p;
zl[max(0,z5[u]-k)]|=zJ(1)<<p;
for(int a:(qN?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zJ(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zl[d]|=zl[d-1];
qb.clear();
list.clear();
for(const Group& g:qG){
zJ z0=full&~g.qA;
zJ qx=z0&released;
if(!(g.qA&1)) qx&=1;
for(int d=0;d<qB&&qx;++d){
zJ Ql=z0&zl[d];
if(__builtin_popcountll(Ql)>=d+1){qx&=Ql;break;}
}
if(!qx)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qv.u*(n+1)];
zw crossed;
while (qx){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zJ bit=zJ(1)<<p;
z0^=bit;
if(qx&bit){
qx^=bit;
if(!(need[p]&~g.qA)){
double s=g.qk.qL+a[u],t=g.qv.qL+b[u];
double value=max(s,t)-Q3*zL(crossed,zr[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qv.zc};
zJ zb=(g.qA|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qt[h]==k&&qb[QD[h]].qA!=zb) h=(h+1)&(size-1);
if(qt[h]!=k){
qt[h]=k;
keys[h]=zb;
QD[h]=int(qb.size());
qb.push_back({zb,end,empty});
} else{
auto& e=qb[QD[h]];
if(end.qL>e.qk.qL){e.qv=e.qk;e.qk=end;}
else if(end.qL>e.qv.qL) e.qv=end;
}
if(zS) list.push_back({Qd+int(&g-qG.data()),u,QD[h]});
}
}
crossed=crossed+zr[u];
}
}
if(qb.empty())return{};
if(int(qb.size())>qq){
nth_element(qb.begin(),qb.begin()+qq,qb.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zS){
zJ Qe=(zJ(1)<<qB)-1;
for(int i=qq;i<int(qb.size());++i) if(qb[i].qA==Qe){
swap(qb[i],qb[qq-1]);
break;
}
}
qb.resize(qq);
}
if(zS){
int q2=q0.size();
q0.resize(q2+qb.size(),{0,INF,0,0});
fill(zU.begin(),zU.end(),-1);
for(int i=0;i<int(qb.size());++i){
zJ key=qb[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qt[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qt[h]!=k)return{};
zU[QD[h]]=q2+i;
}
int it=0;
for(int j=Qd;j<q2;++j){
Node& qF=q0[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zU[x.zb];
if(to<0)continue;
int u=x.u;
zw q5=zr[u];
if(qN) swap(q5.zB,q5.zY);
q0[to].zB=qF.zB+q5.zB;
qe.push_back({u,to,qF.zB*q5.zY,0});
}
qF.end=qe.size();
}
Qd=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qb){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qv.qL>-1e75) save(g.qv);
}
qG.swap(qb);
}
qC qd;
for(int i=qG[0].qk.zc;i>=0;i=history[i].zc) qd.push_back(history[i].u);
if(!qN) reverse(qd.begin(),qd.end());
qO(qd);
if(zS&&qz()<qc) zf(q0,qe,qc,qN);
return qd;
}
void bandSearch(qC zd,int w,double qc){
if(qz()>=qc||zd.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qb;
vector<int> lookup(1<<(2*w),-1);
int where[qw],qJ[qw];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qJ[j-left]=qA;
}
int nextLayer=q0.size();
qb.clear();
unsigned qx=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qx|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zg zB=q0[id].zB;
unsigned q3=(qA&1)?qx&~qA:qx&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qJ[j]&~qA)continue;
int u=zd[left+j],zb=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=q0.size();
q0.push_back({zB+zr[u].zB,INF,0,0});
qb.push_back(zb);
}
qe.push_back({u,lookup[zb],zB*zr[u].zY,0});
}
q0[id].end=qe.size();
}
masks.swap(qb);
if(qe.size()>800000||masks.empty())return;
}
zf(q0,qe,qc);
}
void remix(const qC& qd,double qc,int Qu){
qC qT[2];
int run=1+zj(6),QW=0;
for(int u:qd){
if(!zj(run)) QW^=1;
qT[QW].push_back(u);
}
Qq(qT[0],qT[1],qc,Qu);
}
void rescue(double qc){
for(int k=0;k<90&&qz()<qc&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z1;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zj(i+1)]);
}
qC qd=contract(cover(back),back,unique);
qO(qd);
if(qa.qi>qj) qO(qX(qd,back,0));
}
for(int it=0;qa.qi>qj&&qz()<qc;++it){
if(!q7.empty()){
zK work(q7);
work.zX(min(qc,qz()+.08),12);
if(qa.qi>qj) bandSearch(q7,4,qc);
if(qa.qi>qj&&qz()<qc)
Qp(q7,14+it%3*5,160,it%2,1e11,0.,min(qc,qz()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qz()<qc;++t) remix(q7,qc,0);
}
if(qa.qi<=qj)return;
qC qu(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z1[u]:pre[u];
if(!q3.empty()) qu[u]=q3[zj(q3.size())];
}
qC qd=contract(qu,back,unique);
qO(qd);
for(int dir=0;dir<2;++dir){
qC qZ=qX(qd,dir,0);
qO(qZ);
if(qa.qi<=qj)return;
if(!qZ.empty()&&qz()<qc){
zK repair(qZ);
repair.zX(min(qc,qz()+.04),8);
}
}
}
}
qC bundles(const qC& Qe,double jitter,bool inverse){
struct Block{
qC qd;
int rel,z5;
double center;
bitset<qw> in,qU,qb;
};
vector<Block> q8(n);
int zT[qw],Qr[qw];
for(int k=0;k<n;++k){
int u=Qe[k];
zT[u]=u;
Qr[u]=k;
auto& b=q8[u];
b.qd={u};
b.rel=Lo[u];b.z5=Hi[u];
b.qU=q1[u]; b.qb=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zp[u][v].qp/max(1.,Q+88000.*(n-1))-zp[u][v].zu*rho);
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
double zy=qL-.5*(row+col);
double zG=zy+.27*qL+jitter*(z9()-.5);
zG-=.12*abs(Qr[u]-Qr[v])/n;
if(zG>.034) bids.emplace_back(-zG,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zT[u],b=zT[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qd.size(),sz=len+y.qd.size();
if(sz>30||x.qd.back()!=u||y.qd.front()!=v||(x.qU&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qU|y.qU)&~all;
auto z1=(x.qb|y.qb)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.z5,y.z5-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qd) zT[z]=a;
x.qd.insert(x.qd.end(),y.qd.begin(),y.qd.end());
x.rel=lo;x.z5=hi;x.in=all;x.qU=pre;x.qb=z1;
x.center+=y.center;
y.qd.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qd.empty())continue;
double k=b.center/b.qd.size();
double place=.75*k+.25*(b.rel+b.z5+b.qd.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qC hint;
for(auto [t,a]:sorted){
auto& qd=q8[a].qd;
hint.insert(hint.end(),qd.begin(),qd.end());
}
return qX(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qw][qw];
static int qt=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qw]={},in[qw]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qp*denom-z.zu*rho;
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
int z2=0; for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
bool narrow=z2<n*100;
double qm=heat/n;
int Qi[qw]={},Zf=0;
qC qG=ans;
double qU=qa.za();
static float qs[qw][qw];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qw][qw];
vector<pair<int,int>> touched;
auto zA=[&](const qC& a){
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
int zV=0,q6=6;
zK QC(ans);
double QG=0;
while(qz()<stop){
double rent=0;
if(QO>1){
qU=QC.value.za()-QG;
rent=(QO-1)*zm*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zK r=QC;
double zZ=QG,Qb=0;
qC branch;
double zR=-1e90;
double zx=qa.za();
++tries;++qt;
int op=0;
double ticket=z9()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zj(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zj(2);
double zs=qm*(.3+z9())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zj(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zj(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zj(n+1-l);
if(zj(2))cut+=l;
}
for(int z=op==1?2+zj(14):0;z>0;--z){
int k=1+zj(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qj+qj/800;
r.qy=3;
if(n>=40&&tries%252==31&&qz()+.05<stop){
auto postpone=[&](){
int qq=102+zj(90),h=3+zj(4);
bool rev=zj(2);
qC qT=QC.qH;
if(rev)reverse(qT.begin(),qT.end());
int loc[qw],z6[qw],z5[qw];
for(int k=0;k<n;k++){
int u=qT[k];loc[u]=k;
z6[u]=rev?n-1-Hi[u]:Lo[u];z5[u]=rev?n-1-Lo[u]:Hi[u];
}
struct State{
unsigned short QB[6];int cnt,qS,back;
double val,Qo;
};
struct Record{int u,back;};
vector<State> qE(1),qb;State Qv{};Qv.qS=n;Qv.back=-1;qE[0]=Qv;
vector<Record> history;history.reserve(n*qq);qb.reserve(qq*(h+1));
int qt[4096]={},QD[4096];uint64_t key[4096];
double alpha=zj(2)?.58:.93;
double Q3=(rev?-1:1)*zm*(QO>1?QO:1);
for(int k=0;k<n;k++){
if((k&15)==0&&qz()>=stop)return;
qb.clear();
for(const auto& t:qE){
int i=k+t.cnt;
for(int r=0;r<=h&&k+r<n;r++){
int u=r<t.cnt?t.QB[r]:qT[k+r];
if(z6[u]>k||z5[u]<k)continue;
State q=t;int count=0;
zw block{};uint64_t hash=u+1;
bool ok=true;
for(int j=0;j<max(t.cnt,r);j++)if(j!=r){
int v=j<t.cnt?t.QB[j]:qT[k+j];
if(z5[v]<=k||(rev?succs[u]:q1[u])[v]){ok=false;break;}
if(j<r)block=block+zr[v];
hash=(hash<<9)|(v+1);q.QB[count++]=v;
}
if(!ok)continue;
int a=t.qS,b=u;if(rev)swap(a,b);
q.cnt=count;q.qS=u;q.val=t.val+w(a,b)-.5*alpha*(out[a]+in[b])-Q3*zL(block,zr[u]);
q.Qo=q.val;
int z=(hash*11995408973635179863ULL)>>52;
while(qt[z]==k+1&&key[z]!=hash)z=(z+1)&4095;
if(qt[z]!=k+1){
qt[z]=k+1;key[z]=hash;QD[z]=qb.size();qb.push_back(q);
}else if(q.val>qb[QD[z]].val)qb[QD[z]]=q;
}
}
if(qb.empty())return;
if(int(qb.size())>qq){
nth_element(qb.begin(),qb.begin()+qq,qb.end(),[](auto& x,auto& y){return x.Qo>y.Qo;});
qb.resize(qq);
}
for(auto &x:qb){history.push_back({x.qS,x.back});x.back=history.size()-1;}
qE.swap(qb);
}
for(auto t:qE){
qC x;for(int i=t.back;i>=0;i=history[i].back)x.push_back(history[i].u);
if(!rev)reverse(x.begin(),x.end());qO(x);
}
};
postpone();
}
if(QO>1||(!narrow&&zj(8))){
struct Zc{
zK r;
int Ql;
double qy;
};
struct Pick{
zN m;Sol v;
int qb,who,u,vv;
double qL,tax;
};
vector<Zc> qE,QH;
qE.reserve(10);QH.reserve(10);
qE.push_back({QC,cut,QG});
double Q0=.81+.14*z9();
int Qj=4+zj(4);
static int Qc[qw][qw];
for(int z=0;z<min(Qx,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qn=qU-.24/n;
for(int j=0;j<int(qE.size());j++){
auto& qF=qE[j];auto& p=qF.r;
int k=qF.Ql;
Qc[p.at(k-1)][p.at(k)]=qt;
double zd=p.value.za()-qF.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qt)return;
zg Qf=mode==0?0:zL(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=zd+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qf*zm;
double val=q+Q0*loss(u,v)-rent*(p.value.qi+Qf-QC.value.qi);
if(val+.3*zs<=qn)return;
val+=.3*zs*z9();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qL)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Za(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qy+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zM==num)num=min(num+1,Qj);
while(zM&&top[zM-1].qL<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qL;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qw> F,G;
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
add(p.zM[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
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
for(int u:outE[p.qH[k-1]]){
int i=p.zM[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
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
if(zo)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QH.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QH.push_back({qE[p.who].r,p.qb,p.tax});
auto& row=QH.back().r;
row.apply(p.m,p.v);
double qL=p.v.za()-p.tax-rent*(p.v.qi-QC.value.qi);
if(qL>max(zR,qU-.16/n)){zR=qL;branch=row.qH;Qb=p.tax;}
}
if(qa.za()>zx+1e-12)break;
qE.swap(QH);
}
}else
for(int t=0;t<Qx&&qz()<stop;t++){
zN qk{};
Sol qZ;
double high=-1e9,zt=-(t?.62:.48)/n;
int qb=-1;
double zc=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zN QY{};
double bias=.019/n;
auto qP=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qt||ban[y][q]==qt)return;
double zy=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zy+=qs[z][x]-qs[y][u];
else zy+=qs[z][r.qH[b]]+qs[r.qH[c-1]][x]-qs[y][r.qH[b]]-qs[r.qH[c-1]][u];
zw X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zL(X,Y+Z)+zL(Y,Z);
zg qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qp=zy-zm*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qt)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qt||ban[r.qH[c-1]][x]==qt)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zs*z9();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qv;qv=zc;zc=ql;QY=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zj(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zf)return;
Qi[i]=Zf;zc=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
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
if(zc>-1e8){
double merit=zc+min(bias,.23*(zc-qv+(close?0:zc-third)));
if(merit>high){
high=merit;qk=QY;qZ=ins;qb=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Zf;
int rad=narrow?17:close?7:zj(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Qv,qk.Q8,qk.QP,qk.end})ban[r.at(k-1)][r.at(k)]=qt;
auto [a,b,c,d]=qk;
auto qy=[&](int k){return qr[r.at(k-1)][r.at(k)];};
zZ-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(qk,qZ);
zZ+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.za()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-zZ>zR&&r.value.za()-zZ>qU-.175/n){
zR=r.value.za()-zZ;Qb=zZ;branch=r.qH;
}
if(r.value.za()<zx-1./n)break;
cut=qb;
}
if(!qh&&tries%87==0)zC(ans,r.qH,zj(2),stop);
bool win=qa.za()>zx+1e-12;
if(win){zV=0;q6=max(6,q6-2);}
else if(++zV%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zR>qU?2:.28);
if(win||zV>=340){
if(zV>=340||touched.size()>30)reset();
zV=0;qG=ans;QC=zK(ans);QG=zA(ans);qU=qa.za()-QG;
}else if(zR+Qb>zx-.86/n&&zR>qU+drift*log(z9())){
qG=move(branch);qU=zR;QG=Qb;QC=zK(qG);
}
if(zV&&zV%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zj(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QG=zA(qG);qU=QC.value.za()-QG;
}
}
reset();
}
void search(){
if(QL()){Qn=true;return;}
const double hard=zH-.015;
double qf=min(hard,max(qz()+.75,zH*.35));
if(!qh) QF(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zo))qf=min(qf,qz()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qz()>=qf)return;
QV();
if(qh){
qO(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zo){
for(int t=0;t<3&&!Qn&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qO(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qn)return;
zK Ze(ans);
Ze.zX(min(qf,qz()+.14),16);
if(zo&&qh) zI(min(qf,qz()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zR=!qh&&z2<75*n;
qC Qh=q7;
if(!qh&&z4.qi<qj-qj/200){
for(int q5=0;q5<4&&qz()<qf*.13;++q5){
qC qd=bundles(q5<2?q7:ans,.02+q5*.019,q5%2);
if(eval(qd).qi>qj)continue;
zK zv(qd);
qO(qd);
zv.zX(min(qf,qz()+.023),5);
zC(ans,zv.qH,q5%2,min(qf,qz()+.012));
}
}
double Q1=qa.za();
int zV=0;
for(int qo=0;qz()<qf;++qo){
if(qa.za()>Q1+1e-8){Q1=qa.za();zV=0;}
else ++zV;
if(zV>=5&&qz()>.94&&(n<=68||z2<=9*n))break;
bool qY=!zo&&z4.qi>=qj-qj/200;
if(zR&&!qY&&qz()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qC zv=Qp(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zv).qi<=qj){
zK tune(zv);
tune.zX(min(qf,qz()+.03),5);
}
}
if(!qh&&qz()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qY?.25:.12)));
}
if(qY&&!qh&&qz()<qf){
int qB=qo%3==0?14:qo%3==1?21:10;
int qq=min(520,106000/n);
Qp(qo%3==0?q7:ans,qB,qq,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qo&&!qh){
double qc=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qc;++k) remix(ans,qc,qY?10:2);
}
if(zo&&qh&&qo) zI(min(qf,qz()+.15));
qC old=ans;
qC qd=ans;
if(qo%4==2&&(qY||qh||qo>4)){
qC qv=(!qY&&!qh)?
bundles(q7,.1,zj(2)):qX(q7,zj(2),.6+z9()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qO(qv);
qd=move(qv);
} else if(qY) qd=q7;
}
if(qo&&qh&&qo%3==1){
qC qv=matching(max(1,Q+qa.qe.qp),zo?0.:5.,.02*z9(),min(qf,qz()+.12));
if(eval(qv).qi<=qj){
qO(qv);
qd=move(qv);
}
}
zK work(move(qd));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zR&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Zd(work,min(qf-reserve,qz()+slice),qo);
if(!qh&&qz()<qf){
double qc=min(qf,qz()+.050);
zC(ans,work.qH,qo&1,qc);
zC(ans,Qh,!(qo&1),qc);
zC(ans,old,qo&1,qc);
Qh=work.qH;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zK polish(ans);
polish.zX(min(qf,qz()+.06),8);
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
