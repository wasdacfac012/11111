#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zd = long long;
using qB = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qu = 501;
constexpr zd INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zL = 4.30;
double qy(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zc(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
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
zd qU(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zd value=0;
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
} zr;
struct Link{
int qp=0,zw=0;
Link operator+(Link b) const{ return{qp+b.qp,zw+b.zw}; }
Link operator-(Link b) const{ return{qp-b.qp,zw-b.zw}; }
};
struct zE{
zd zD=0,zR=0;
zE operator+(zE b) const{ return{zD+b.zD,zR+b.zR}; }
zE operator-(zE b) const{ return{zD-b.zD,zR-b.zR}; }
};
zd zS(zE a,zE b){ return b.zD*a.zR-a.zD*b.zR; }
int n,Q,Lo[qu],Hi[qu];
zd qj,zi;
double zm;
zE zs[qu];
Link zq[qu][qu];
qB pre[qu],z2[qu],topo;
bitset<qu> q1[qu],succs[qu];
bool qh=true,zp=true;
struct Sol{
zd qi=INF;
Link qe;
double q6() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zm - qe.zw*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return q6()>qv.q6()+1e-13;
}
};
Sol qa,z5;
qB ans,q8;
bool readProblem(){
n=zr.qU();
if(n<1||n>=qu)return false;
zd Q4=zr.qU();
qj=zr.qU();
zm=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qU(true);
zs[i]={zr.qU(),zr.qU()};
zi+=Q4*zs[i].zR+zr.qU()*zs[i].zD;
if(zS(zs[i],zs[0])) zp=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qp=zr.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zw=zr.qU(true);
int m=zr.qU();
qh=(m==0);
while (m--){
int u=zr.qU()-1,v=zr.qU()-1;
z2[u].push_back(v);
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
Lo[u]=max(Lo[u],int(q1[u].count()));
for(int v:z2[u]){
q1[v]|=q1[u];
q1[v].set(u);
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
Sol eval(const qB& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
zd context=0;
bitset<qu> Qj;
int qT=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qi+=context*zs[u].zR;
context+=zs[u].zD;
value.qe=value.qe+zq[qT][u];
qT=u;
}
return value;
}
void qN(const qB& qc){
Sol v=eval(qc);
if(v.qi<z5.qi){
z5=v;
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
vector<zd> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q7[qC]=q7[qC&(qC-1)]+zs[__builtin_ctz(qC)].zD;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qw[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q7[qC]*zs[u].zR);
}
}
qB zB;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qd=qC|(1<<u);
if(!(qI[u]&~qC)&&tail[qC]==tail[qd]+q7[qC]*zs[u].zR){
zB.push_back(u);
qC=qd;
break;
}
}
}
qN(zB);
if(n>11)return false;
zB.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qR)->void{
if((++calls&4095)==0&&qy()>zL*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qN(zB);
return;
}
for(int s=qw[zB.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zd qi=cur.qi+q7[z4]*zs[u].zR;
if(qI[u]&~z4||qi+tail[qd]>qj)continue;
zB.push_back(u);
visit(visit,qd,{qi,cur.qe+zq[qR][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qB qX(const qB& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QD(n),qP(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QD[Qc[u]];
qP[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zo=0;i<n;++i){
zo+=QD[i];
QD[i]=i+1-zo;
}
qB result;
int qT=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QD[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qc[u]>bound)continue;
Link zQ=qg?zq[u][qT]:zq[qT][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qp/qm-rho*zQ.zw)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qP[v];
for(int j=i+1;j<Qc[pick];++j) --QD[j];
result.push_back(pick);
qT=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qB cover(bool qg=false){
qB qt(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qz)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qb[v]!=qz){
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
qB contract(qB qt,bool qg,bool& unique){
vector<zE> size(zs,zs+n);
vector<qB> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qB qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zd zz=u<0?0:zS(size[u],size[v]);
if(u<0||(qg?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qW:q9[qt[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qq(const qB& a,const qB& b,double zl,int Qu){
if(a.empty()||b.empty()||qy()>=zl)return;
const qB* zf[2]={&a,&b};
int Qf[qu],where[qu],qI[qu]={};
int count[2]={int(a.size()),int(b.size())};
zd zD[2][qu]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zf[s])[j];
Qf[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zs[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(Qf[u]!=Qf[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zo=(count[0]+1)*stride;
struct Step{ zd qH; int u,to; };
struct Cell{
zd low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zo);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zC=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zf[s])[index],to=at+(s?1:stride);
if(zC<Lo[u]||zC>Hi[u]||qI[u]>zC-index||grid[to].low==INF)continue;
zd qq=zs[u].zR*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qq);
state.move[state.qP++]={qq,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zd Qv=qj-zi-grid[0].low;
qB qc;
for(int at=0;at!=zo-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qN(qc);
if(Qv<0)return;
vector<array<double,2>> value(zo);
double zK=1,low=1,high=0;
for(int it=0;it<Qu&&qy()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zQ=[&](int u,int v){ return zq[u][v].qp/qm-zq[u][v].zw*rho; };
for(int at=zo-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qP ? -1e100:0.;
for(int h=0;h<zb.qP;++h)
future=max(future,zQ(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zK*x.qH*zm;
}
}
int qT=n;
zd qL=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zo-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zQ(qT,cell.move[1].u)>value[at][0]+zQ(qT,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
qT=x.u;
qc.push_back(qT);
at=x.to;
}
qN(qc);
if(constrained) low=zK;
else if(zK>1) high=zK;
else if(Q+qa.qe.qp==qm)break;
else continue;
zK=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qB zn,const qB& qd){
int a[3][qu],l[3]={},id[qu],at[qu],need[qu][3]={};
zd sum[3][qu]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zs[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zR=1;
for(int pass=0;pass<9&&qy()<zL*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qy()>zL*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zd t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zw*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zs[u].zD)*zs[u].zR*zm*zR;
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
Sol r=eval(q);qN(q);
if(r.qi>qj){zR*=10;continue;}
if(zR>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qu],QS=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double qT){
double QY[2][qu]={};
for(int h=0;h<Qu&&qy()<qT;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qk[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QY[1-a][j];
if(q<=qk[9])continue;
int k=9;
while(k&&q>qk[k-1])qk[k]=qk[k-1],k--;
qk[k]=q;
}
double v=qk[9];
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qx;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qJ,QY,sizeof QY);
}
void braid(qB zn,const qB& qd,int qA,double zR,double qb,bool rev,double Q2){
int m=zn.size();
if(m<2||m>96||qy()>=qb)return;
int nx[qu],id[qu],Qc[qu],zA[qu],Qt[qu]={};
qB zf[96];
zE suf[qu];
for(int i=0;i<m;i++){
auto& l=zf[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qT=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qT;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
zA[u]=rev?n-1-Hi[u]:Lo[u];
zE a=zs[u];if(rev)swap(a.zR,a.zD);
suf[u]=suf[qT]+a;Qt[u]=Qt[qT]+1;qT=u;
}
}
static zd D[qu][qu],qH[qu][qu];
static double link[qu][qu];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zd ze=zi;
for(int i=0;i<m;i++)for(int u:zf[i]){
ze+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].zR;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q1[x])[y]||zA[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].zR;
};
zd x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
ze+=D[zf[i][0]][zf[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qp/qm-e.zw*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q1[j][i]:q1[i][j])||zA[i]+1>Qc[j]||zA[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qu][qu],Z[qu][qu],P[qu][qu];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zm*n*zR;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q1[p])[q]||zA[p]+1>Qc[q]||zA[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qR,qT;zd qq;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qR,u;};
vector<Record> hist;hist.reserve(2*qA*n);
State first{};first.alt=nil;first.top={0,-1,n,ze};
for(int i=0;i<m;i++)first.Qz[i]=zf[i][0];
vector<State> qS(1,first),zT;
int size=1;while(size<2*m*qA)size*=2;
vector<int> qz(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qA);
uint64_t QO[qu],zx=67438199;
for(int i=0;i<n;i++){zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;QO[i]=zx;}
double Zd=zR*zm;
double bias[qu];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q2/n;
for(int k=0;k<n;k++){
if(qy()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qz;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qh!=-1||Qc[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||zA[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zd c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qq+c<=qj?p.top.val+link[p.top.qT][u]:-1e90;
double y=p.alt.qq+c<=qj?p.alt.val+link[p.alt.qT][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qR,u,q.qq+c};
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
t=qS[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qR,e->qT});e->qR=hist.size()-1;
}
}
qS.swap(zT);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qB qc;
for(int k=e.qR;k>=0;k=hist[k].qR)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qN(qc);
}
}
bool QG(){
qB ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qN(qX(ql,false,0));
qN(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qB qt=cover();
qB qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qt[u]<0) zn.push_back(u);
else qd[qt[u]]=u;
}
if(zn.size()==1)return qa.qi<=qj;
if(zn.size()==3&&weave(zn,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zn.size();
int qA=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qy()<1.6;z++){
braid(zn,qd,z?qA:qA/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qB zf[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) zf[s].push_back(u);
Qq(zf[0],zf[1],min(zL*.65,qy()+.25),22);
}
if(zp)return false;
qB z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qy()<zL*.25;++mode){
bool back=mode%2;
qB forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z2[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qB qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qN(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qN(qX(qc,back,0));
qN(qX(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zS(zs[x],zs[y])>0;});
qN(qX(ql,false,0));
qN(qX(ql,true,0));
return false;
}
bool Qo=false;
qB matching(double qm,double zR,double noise,double qb,const vector<qB>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qB& qd){
qB qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q4) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qq=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qq(u,v)=1e10;continue;}
if(q4){
Link e=zq[pieces[u].back()][pieces[v].front()];
qq(u,v)=rho*e.zw-e.qp/qm;
continue;
}
double w=rho*zq[u][v].zw-zq[u][v].qp/qm;
if(u<n&&v<n){
if(q1[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zR*max(0LL,-zS(zs[u],zs[v]))*zm;
}
qq(u,v)=w+noise*z8()/n;
}
vector<int> zW(m,-1),qd(m,-1),qR(m);
vector<double> zj(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QF,double zv=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QF,zI=-1;
double QI=0;
while (u!=-1){
double ze=u==QF?0:QI-qq(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=ze+qq(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qR[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zW[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zv+1e-12)return false;
QI=qE[v];
done[v]=1;
zI=v;
u=zW[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qE[j]-QI;
while (zI>=0){
u=qR[zI];
zW[zI]=u;
swap(qd[u],zI);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qy()>=qb)return{};
if(!augment(row))return{};
}
if(zp&&zR==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zq[qc[i-1]][qc[i]];
internal+=rho*e.zw-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qw)->void{
if(qy()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qq(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z5.qi*zm;
if(Q1<=qa.q6()+1e-12)return;
vector<int> cycle;
bitset<qu> Qj;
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
qN(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zW;
auto oldPotential=zj;
int QN=0;
for(int u:cycle){
if(qy()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zW[v]=-1;
forbidden[u*m+v]=1;
double zv=qq(u,v)-zj[v]+Q1-qa.q6();
if(augment(u,zv)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zW=oldOwner;
zj=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q4&&leafBound<=qa.q6()+1e-11)
Qo=true;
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
priority_queue<Join> Q3;
auto qO=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q3.push({qq(u,y)+qq(v,x)-qq(u,x)-qq(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qy()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zM(double qb){
if(n<12)return;
vector<double> z7(n);
qB cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qy()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zc(min(n,120)));
int center=zc(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zq[u][v].qp/qm-rho*zq[u][v].zw);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z8();
switch (iter%4){
case 0: z+=3.*zQ(u,v);break;
case 1: z-=2.*max({zQ(u,pivot),zQ(pivot,u),zQ(v,pivot),zQ(pivot,v)});break;
case 2: z+=zQ(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qu> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qB> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qN(matching(qm,0.,0.,min(qb,qy()+.014),QP));
}
}
struct Node{
zd zD,zZ;
int begin,end;
};
struct Edge{
int u,to;
zd qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.q6()+1e-11;
}
void zh(vector<Node>& q0,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QM=[&](const qB& zB,zd=INF){
if(qM) qN(qB(zB.rbegin(),zB.rend()));
else qN(zB);
};
int end=q0.size()-1;
q0[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qF=q0[i];
int qN=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(q0[x.to].zZ==INF)continue;
x.qH+=q0[x.to].zZ;
qF.zZ=min(qF.zZ,x.qH);
qe[qN++]=x;
}
qF.end=qN;
for(int j=qF.begin;j<qF.end;++j) qe[j].qH-=qF.zZ;
}
if(q0[0].zZ>=INF)return;
const zd Ql=qj-zi-q0[0].zZ;
qB qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QM(qc,qj-Ql);
if(Ql<0)return;
vector<zd> QE(q0.size(),INF);
QE[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qF=q0[i];
int begin=qF.begin;
qF.begin=z4;
if(QE[i]<=Ql) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zd qq=QE[i]+x.qH;
if(qq>Ql)continue;
QE[x.to]=min(QE[x.to],qq);
qe[z4++]=x;
}
qF.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zd lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zH=[&](int u,int v){
if(qM) swap(u,v);
return zq[u][v].qp/qm-rho*zq[u][v].zw;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qy()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qy()>=qb)return;
const auto& qF=q0[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zH(x.u,qe[p].u));
x.value=qk-lambda*zm*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zd zP=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qF=q0[i];
int Qn=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zH(prevJob,qe[p].u);
if(d>qk){qk=d;Qn=p;}
}
const auto& x=qe[Qn];
zP+=x.qH;
qp+=zH(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zd left=Ql;
qc.clear();
int qT=n;
for(int i=0;i!=end;){
const Node& qF=q0[i];
int Qn=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zH(qT,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Qn=p;
}
}
auto& x=qe[Qn];
qc.push_back(x.u);
left-=x.qH;
qT=x.u;
i=x.to;
}
QM(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zm*(double(Ql)-qj-lambda*zP+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Ql&&(lambda==1||zP==Ql) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Ql){
lo=lambda; lowGain=qp; lowCost=zP;
} else{
hi=lambda; highGain=qp; highCost=zP;
if(lambda==1||zP==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qy()>=qb||Ql==0||qm<=1)return;
const double q2=log(qm)-1.+Q/qm-(qj-Ql)*zm;
double zI=qa.q6()-q2;
struct Label{ double zH; zd money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qR,zd cash,double qK)->void{
if((++calls&2047)==0&&(qy()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qK>zI+1e-12){
QM(qc);
zI=qa.q6()-q2;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q0[qF].begin;p<q0[qF].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zH(qR,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zm<=zI+1e-12)continue;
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
zd rest=cash-x.qH;
double zJ=qK+zH(qR,x.u)-x.qH*zm;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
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
explore(explore,0,n,Ql,0.);
}
void QB(double qb){
using Set=bitset<qu>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qA=0;
for(int u=0;u<n;++u) qA+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qA);
}
if(peak>32&&n>20){
qB qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qu];
uint64_t zx=913187;
for(int u=0;u<n;++u){
zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;
hashes[u]=zx;
}
vector<Prefix> qS(1),zT;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qz(65536,-1);
int ze=0;
for(int k=0;k<n;++k){
qB qL;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QT=q0.size();
for(const auto& p:qS){
if((ze&255)==0&&(qy()>qb||qe.size()>680000||q0.size()>240000))return;
q0[ze].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z4[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q1[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qz[h]==k&&zT[table[h]].z4!=add) h=(h+1)&65535;
if(qz[h]!=k){
if(zT.size()>=25000)return;
qz[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
q0.push_back({q0[ze].zD+zs[u].zD,INF,0,0});
}
qe.push_back({u,QT+table[h],q0[ze].zD*zs[u].zR,0});
}
q0[ze].end=int(qe.size());
++ze;
}
if(zT.empty())return;
qS.swap(zT);
}
if(qy()<qb&&qS.size()==1) zh(q0,qe,qb,false,true);
}
struct zO{
int Q0,Q5,QK,end;
};
struct zF{
qB qG;
int zC[qu];
zE zg[qu];
Sol value;
double qx=0;
zd Ql;
explicit zF(qB zB):qG(move(zB)),value(eval(qG)),Ql(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zC[u]=k;
zg[k+1]=zg[k]+zs[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q7(zO m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zC[v]>=b&&zC[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zC[v]>=b&&zC[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qG[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qG[k]])return false;
}
return true;
}
double test(zO m,double qn,Sol& qZ,bool QH=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zd Qg=0;
if(!zp){
zE left=zg[b]-zg[a],middle=zg[c]-zg[b],right=zg[d]-zg[c];
Qg=zS(left,middle+right)+zS(middle,right);
}
zd qi=value.qi+Qg;
if(qi>Ql)return qn;
int Qz=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zz=zq[Qz][u]+zq[y][tail]-zq[Qz][x]-zq[v][tail];
if(b==c) zz=zz+zq[v][x]-zq[y][u];
else{
int f=qG[b],l=qG[c-1];
zz=zz+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qg*zm+rho*zz.zw;
if(qi>qj||value.qi>qj)
charge+=qx*zm*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int ze=Q+value.qe.qp;
double gainChange=0;
if(zz.qp){
if(ze>0&&ze+zz.qp>0){
double r=double(zz.qp)/ze;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zz.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QH&&!Q7(m)))return qn;
qZ={qi,value.qe+zz};
return deltaScore;
}
void apply(zO m,Sol qZ){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qZ;
if(value.beats(qa)||value.qi<z5.qi) qN(qG);
}
void z0(double qb,int sweeps){
Ql=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qB anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qy()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zc(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qy()>=qb)return;
double qn=1e-13;
Sol qZ;
zO qk{};
auto consider=[&](zO m){
Sol zJ;
double d=test(m,qn,zJ);
if(d>qn){
qn=d;
qk=m;
qZ=zJ;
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
apply(qk,qZ);
Ql=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qu],inE[qu];
void QR(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qy()<1.14;
if(pr&&!zp&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QS=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qB s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zS(zs[i],zs[j])>0;});
int loc[qu];
zE cum[qu];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zs[s[i]];}
static float ql[qu][qu];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zw-zq[i][j].qp/qm;
if(!zp){
zE p=zs[i]+zs[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zS(zs[s[k]],p)>0) l=k+1;
else h=k;
}
zd d=zS(zs[s[a]],cum[l]-cum[a+1])+zS(cum[b]-cum[l],zs[s[b]]);
if(loc[i]>loc[j])d+=zS(zs[j],zs[i]);
z+=d*zm*.95*QS;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q1[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q1[j]).any()?0.:-double(ql[i][j]);},zp?.34:.64,15,qy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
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
zO propose(const zF& qc){
int i=zc(n),j=0;
unsigned kind=zc(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zc(wanted.size()),zc(wanted.size()));
j=qc.zC[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zc(kind>=6?min(33,n):7);
if(zc(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zc(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zc(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zc(min(z3/2,8));
int right=zc(2)?left:1+zc(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zc(min(z3-1,12));
int k=zc(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zF& r,double temp){
int i=zc(n);
int len=1;
if(zc(3)) len+=zc(min(n-i,zc(3)?4:14));
int e=i+len;
const qB& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zC[p]<i) lo=max(lo,r.zC[p]+1);
for(int s:z2[u]) if(r.zC[s]>=e) hi=min(hi,r.zC[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zQ=[&](int a,int b){
return zq[a][b].qp*slope-zq[a][b].zw*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zE load=r.zg[e]-r.zg[i];
double za[qu];
zd spare=r.Ql-r.value.qi;
za[i]=insert(r.at(i-1),r.at(e));
double qk=za[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zd qq=zS(r.zg[i]-r.zg[j],load);
za[j]=qq<=spare?insert(r.at(j-1),u)-qq*zm:-1e80;
qk=max(qk,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zd qq=zS(load,r.zg[j+len]-r.zg[e]);
za[j]=qq<=spare?insert(u,r.at(j+len))-qq*zm:-1e80;
qk=max(qk,za[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(za[j]+9*temp>qk) sum+=exp((za[j]-qk)/temp);
za[j]=sum;
}
int j=lower_bound(za+lo,za+hi+1,z8()*sum)-za;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zG(qB a,qB b,bool qg,double qb){
if(a==b||qy()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qu],ib[qu];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qu]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qy()>=qb)return;
int q2=q0.size();
qd.clear();
for(auto Q6:qS){
int x=Q6.x,y=Q6.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zC=qg?n-1-k:k;
if(zC<Lo[u]||zC>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zE q5=zs[u];
if(qg) swap(q5.zD,q5.zR);
if(index[i]<q2){
index[i]=int(q0.size());
q0.push_back({q0[at].zD+q5.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zD*q5.zR,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zh(q0,qe,qb,qg);
}
void bridge(zF& r,double temp){
int k=zc(n),u=r.qG[k];
bool qg=zc(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zc(adj.size()),zc(adj.size()))],j=r.zC[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO qk{};
Sol pick;
double zL=temp*log(z8());
auto qO=[&](zO m){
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
void Za(zF& qW,double qb,int qo){
double begin=qy();
if(qb<=begin)return;
bool qY=!zp&&z5.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zp&&qh) heat*=.48;
if(!zp&&qh&&!qo) heat=.094/n;
if(!qY&&!zp&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qB checkpoint=qW.qG;
qW.Ql=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qy()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zp?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qB qa=ans;
zG(qa,qW.qG,qo&1,min(qb,qy()+.006));
zG(checkpoint,qW.qG,!(qo&1),min(qb,qy()+.006));
checkpoint=qW.qG;
nextJoin+=.16;
}
qW.qx=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zF(ans);
if(t>.83) qW.Ql=qj;
if(!qY&&!zp){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QV(qW,temp*.92);
}
for(int q5=0,zo=qY||zp?1024:448;q5<zo;++q5){
zO move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zv=temp*log(z8());
if(qW.test(move,zv,qZ)>zv) qW.apply(move,qZ);
}
}
}
qB Qp(qB ref,int qD,int qA,bool qM,double zR,
double bias,double qb,bool zV=false){
using zN=uint64_t;
if(qy()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qu],rel[qu],Qc[qu];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qM?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qD,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zq[v][u]:zq[u][v];
return n*(e.qp/qm-rho*e.zw);
};
double row[qu]={},col[qu]={};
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
(qM?q1[v][u]:q1[u][v]))continue;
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
struct Ze{int u,qV;};
struct End{double qK;int u,qV;};
struct Group{zN qC;End qk,qv;};
vector<Ze> history;
history.reserve(2*qA*n);
vector<Group> qs,qd;
const End empty{-1e80,n,-1};
qs.push_back({(zN(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qA*(4*qD+8)) size*=2;
vector<int> QZ(size,-1),qz(size,-1);
vector<zN> keys(size);
qd.reserve(qA*(qD+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zX;
int Qd=0;
if(zV){
q0.reserve(n*qA+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qA*4));
list.reserve(qA*(qD+2));
zX.resize(qA*(qD+2)+1);
}
const double Zd=(qM?-1.:1.)*n*zR*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qy()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zN need[64]={},zl[64]={},released=0;
zN full=(zN(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zN(1)<<p;
zl[max(0,Qc[u]-k)]|=zN(1)<<p;
for(int a:(qM?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zN(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qs){
zN z1=full&~g.qC;
zN qw=z1&released;
if(!(g.qC&1)) qw&=1;
for(int d=0;d<qD&&qw;++d){
zN Qm=z1&zl[d];
if(__builtin_popcountll(Qm)>=d+1){qw&=Qm;break;}
}
if(!qw)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qv.u*(n+1)];
zE crossed;
while (qw){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zN bit=zN(1)<<p;
z1^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qC)){
double s=g.qk.qK+a[u],t=g.qv.qK+b[u];
double value=max(s,t)-Zd*zS(crossed,zs[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.qV:g.qv.qV};
zN zb=(g.qC|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&qd[QZ[h]].qC!=zb) h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;
keys[h]=zb;
QZ[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qK>e.qk.qK){e.qv=e.qk;e.qk=end;}
else if(end.qK>e.qv.qK) e.qv=end;
}
if(zV) list.push_back({Qd+int(&g-qs.data()),u,QZ[h]});
}
}
crossed=crossed+zs[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qA){
nth_element(qd.begin(),qd.begin()+qA,qd.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zV){
zN Qe=(zN(1)<<qD)-1;
for(int i=qA;i<int(qd.size());++i) if(qd[i].qC==Qe){
swap(qd[i],qd[qA-1]);
break;
}
}
qd.resize(qA);
}
if(zV){
int q2=q0.size();
q0.resize(q2+qd.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qd.size());++i){
zN key=qd[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qz[h]!=k)return{};
zX[QZ[h]]=q2+i;
}
int it=0;
for(int j=Qd;j<q2;++j){
Node& qF=q0[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.zb];
if(to<0)continue;
int u=x.u;
zE q5=zs[u];
if(qM) swap(q5.zD,q5.zR);
q0[to].zD=qF.zD+q5.zD;
qe.push_back({u,to,qF.zD*q5.zR,0});
}
qF.end=qe.size();
}
Qd=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.qV});
e.qV=int(history.size())-1;
};
save(g.qk);
if(g.qv.qK>-1e75) save(g.qv);
}
qs.swap(qd);
}
qB qc;
for(int i=qs[0].qk.qV;i>=0;i=history[i].qV) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qN(qc);
if(zV&&qy()<qb) zh(q0,qe,qb,qM);
return qc;
}
void bandSearch(qB ze,int w,double qb){
if(qy()>=qb||ze.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qu],qI[qu];
for(int k=0;k<n;++k) where[ze[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qy()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=ze[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qI[j-left]=qC;
}
int nextLayer=q0.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=ze[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zd zD=q0[id].zD;
unsigned q3=(qC&1)?qw&~qC:qw&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qI[j]&~qC)continue;
int u=ze[left+j],zb=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=q0.size();
q0.push_back({zD+zs[u].zD,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zD*zs[u].zR,0});
}
q0[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(q0,qe,qb);
}
void remix(const qB& qc,double qb,int Qu){
qB zf[2];
int run=1+zc(6),Qf=0;
for(int u:qc){
if(!zc(run)) Qf^=1;
zf[Qf].push_back(u);
}
Qq(zf[0],zf[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qy()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z2;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zc(i+1)]);
}
qB qc=contract(cover(back),back,unique);
qN(qc);
if(qa.qi>qj) qN(qX(qc,back,0));
}
for(int it=0;qa.qi>qj&&qy()<qb;++it){
if(!q8.empty()){
zF work(q8);
work.z0(min(qb,qy()+.08),12);
if(qa.qi>qj) bandSearch(q8,4,qb);
if(qa.qi>qj&&qy()<qb)
Qp(q8,14+it%3*5,160,it%2,1e11,0.,min(qb,qy()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qy()<qb;++t) remix(q8,qb,0);
}
if(qa.qi<=qj)return;
qB qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z2[u]:pre[u];
if(!q3.empty()) qt[u]=q3[zc(q3.size())];
}
qB qc=contract(qt,back,unique);
qN(qc);
for(int dir=0;dir<2;++dir){
qB qZ=qX(qc,dir,0);
qN(qZ);
if(qa.qi<=qj)return;
if(!qZ.empty()&&qy()<qb){
zF repair(qZ);
repair.z0(min(qb,qy()+.04),8);
}
}
}
}
qB bundles(const qB& Qe,double jitter,bool inverse){
struct Block{
qB qc;
int rel,Qc;
double center;
bitset<qu> in,qR,qd;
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
b.qR=q1[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zq[u][v].qp/max(1.,Q+88000.*(n-1))-zq[u][v].zw*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qK=Qs(u,v);
double row=out[0]==v&&out.size()>1?Qs(u,out[1]):Qs(u,out[0]);
double col=in[0]==u&&in.size()>1?Qs(in[1],v):Qs(in[0],v);
double zz=qK-.5*(row+col);
double zK=zz+.27*qK+jitter*(z8()-.5);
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
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qR&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qR|y.qR)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zW[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qR=pre;x.qd=z2;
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
qB hint;
for(auto [t,a]:sorted){
auto& qc=q9[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qX(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qy()>=stop)return;
double begin=qy();
int tries=0;
static int ban[qu][qu];
static int qz=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qu]={},in[qu]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qp*denom-z.zw*rho;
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
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qm=heat/n;
int Qj[qu]={},Zc=0;
qB qs=ans;
double qR=qa.q6();
static float qq[qu][qu];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qq[i][j]=w(i,j);
static float qr[qu][qu];
vector<pair<int,int>> touched;
auto zo=[&](const qB& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qq[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qs[k-1],v=qs[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qq[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zY=0,q7=6;
zF QL(ans);
double QJ=0;
while(qy()<stop){
double rent=0;
if(QS>1){
qR=QL.value.q6()-QJ;
rent=(QS-1)*zm*clamp(6.2*(stop-qy())/(stop-begin)-.54,0.,1.);
}
zF r=QL;
double zt=QJ,Qa=0;
qB branch;
double zU=-1e90;
double zy=qa.q6();
++tries;++qz;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zc(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zc(2);
double zu=qm*(.3+z8())*(1.25-.82*(qy()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zc(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zC[list[zc(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zc(n+1-l);
if(zc(2))cut+=l;
}
for(int z=op==1?2+zc(14):0;z>0;--z){
int k=1+zc(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qj+qj/800;
r.qx=3;
if(!narrow&&tries%31==17&&qy()+.008<stop){
auto fix=[&](){
int u=cut?qs[cut-1]:qs[zc(n)];
if(outE[u].empty())return;
int v=outE[u][zc(min(6,int(outE[u].size())))];
if(r.zC[u]+1==r.zC[v])return;
qB part={u,v};
if(zc(2)){
int x=r.at(r.zC[u]-1),y=r.at(r.zC[v]+1);
if(x<n&&x!=v&&zc(2))part.insert(part.begin(),x);
if(y<n&&y!=u&&y!=x&&zc(2))part.push_back(y);
}
bitset<qu> zA,late,pin;
for(int x:part){
if(pin[x]||(succs[x]&pin).any())return;
zA|=q1[x];late|=succs[x];pin[x]=1;
}
zA&=~pin;late&=~pin;
if((zA&late).any())return;
qB a,b;
for(int x:qs)if(zA[x])a.push_back(x);
int l=a.size();
a.insert(a.end(),part.begin(),part.end());
int h=a.size();
for(int x:qs)if(late[x])a.push_back(x);
else if(!zA[x]&&!pin[x])b.push_back(x);
int m=a.size(),w=b.size();
int Qf[qu],index[qu],need[qu]={};
zd sum[2][qu]={};
for(int s=0;s<2;s++){
auto& row=s?b:a;
for(int k=0;k<int(row.size());k++){
int x=row[k];Qf[x]=s;index[x]=k;
sum[s][k+1]=sum[s][k]+zs[x].zD;
}
}
for(int x=0;x<n;x++)for(int y:pre[x]){
if(Qf[x]!=Qf[y])need[x]=max(need[x],1+index[y]);
else if(index[x]<=index[y])return;
}
struct Cell{double val[2];unsigned char qV[2];};
static Cell tab[63520];
int pitch=w+1;auto f=[&](int i,int j)->Cell&{return tab[i*pitch+j];};
f(0,0).val[0]=f(0,0).val[1]=0;
double tax=zm*min(12.,QS);
for(int i=0;i<=m;i++){
for(int j=0;j<=w;j++)if(i||j){
auto& t=f(i,j);t.val[0]=t.val[1]=-1e80;
int k=i+j-1;
auto place=[&](int x,int y,int z,int Qf,int count){
if(k<Lo[z]||k>Hi[z]||need[z]>count)return;
auto& p=f(x,y);
double l=p.val[0]+qq[x?a[x-1]:n][z],r=p.val[1]+qq[y?b[y-1]:n][z];
t.val[Qf]=max(l,r)-tax*(sum[0][x]+sum[1][y])*zs[z].zR;
t.qV[Qf]=l<r;
};
if(i)place(i-1,j,a[i-1],0,j);
if(j&&(i<=l||i>=h))place(i,j-1,b[j-1],1,i);
}
}
auto& qT=f(m,w);
int s=qT.val[1]>qT.val[0];
if(qT.val[s]<-1e70)return;
qB q(n);
for(int k=n;k--;){
int z=f(m,w).qV[s];
q[k]=s?b[--w]:a[--m];s=z;
}
Sol x=eval(q);
if(x.qi<=qj&&x.q6()-zo(q)>qR-.43/n){
qN(q);r=zF(q);zt=zo(q);
cut=r.zC[part.front()];
if(zc(2))cut+=part.size();
}
};
fix();
}
if(QS>1||(!narrow&&zc(8))){
struct Q9{
zF r;
int Qm;
double qx;
};
struct Pick{
zO m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Q9> qS,QC;
qS.reserve(10);QC.reserve(10);
qS.push_back({r,cut,zt});
double QW=.81+.14*z8();
int Qk=4+zc(4);
static int Qb[qu][qu];
for(int z=0;z<min(Qw,17)&&qy()<stop;z++){
Pick top[10];int num=0;
double qn=qR-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qF=qS[j];auto& p=qF.r;
int k=qF.Qm;
Qb[p.at(k-1)][p.at(k)]=qz;
double ze=p.value.q6()-qF.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qz)return;
zd Qg=mode==0?0:zS(p.zg[b]-p.zg[a],p.zg[d]-p.zg[b]);
if(mode&&p.value.qi+Qg>qj)return;
double q=ze+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t]-Qg*zm;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qg-QL.value.qi);
if(val+.3*zu<=qn)return;
val+=.3*zu*z8();
if(val<=qn)return;
int zC=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zC=r;break;}
if(zC<num&&val<=top[zC].qK)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qg,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qx+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zC==num)num=min(num+1,Qk);
while(zC&&top[zC-1].qK<val){top[zC]=top[zC-1];zC--;}
top[zC]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qn=top[num-1].qK;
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
add(p.zC[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
add(1+p.zC[v],false);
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
int i=p.zC[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
int i=p.zC[u]+1;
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
if(zp)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qK=p.v.q6()-p.tax-rent*(p.v.qi-QL.value.qi);
if(qK>max(zU,qR-.16/n)){zU=qK;branch=row.qG;Qa=p.tax;}
}
if(qa.q6()>zy+1e-12)break;
qS.swap(QC);
}
}else
for(int t=0;t<Qw&&qy()<stop;t++){
zO qk{};
Sol qZ;
double high=-1e9,zv=-(t?.62:.48)/n;
int qd=-1;
double qV=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zO QU{};
double bias=.019/n;
auto qO=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qz||ban[y][q]==qz)return;
double zz=qq[l][u]+qq[y][q]-qq[l][x]-qq[z][q];
if(b==c)zz+=qq[z][x]-qq[y][u];
else zz+=qq[z][r.qG[b]]+qq[r.qG[c-1]][x]-qq[y][r.qG[b]]-qq[r.qG[c-1]][u];
zE X=r.zg[b]-r.zg[a],Y=r.zg[c]-r.zg[b],Z=r.zg[d]-r.zg[c];
zd dc=zS(X,Y+Z)+zS(Y,Z);
zd qi=r.value.qi+dc;
if(qi>r.Ql)return;
double qp=zz-zm*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zv)return;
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
double ql=qp+min(floorGap,weak)*credit+zu*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>qV){
third=qv;qv=qV;qV=ql;QU=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zc(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zc)return;
Qj[i]=Zc;qV=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qG[a-k]]<b-k)break;
qO({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qG[a+k]]>a)continue;
qO({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qG[b-k-1]]<b-1)continue;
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
if(qV>-1e8){
double merit=qV+min(bias,.23*(qV-qv+(close?0:qV-third)));
if(merit>high){
high=merit;qk=QU;qZ=ins;qd=send;
zv=max(zv,high-bias-floorGap*credit-zu);
}
}
};
++Zc;
int rad=narrow?17:close?7:zc(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zC[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zC[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qz;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qr[r.at(k-1)][r.at(k)];};
zt-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,qZ);
zt+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.q6()>zy+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.q6()-zt>zU&&r.value.q6()-zt>qR-.175/n){
zU=r.value.q6()-zt;Qa=zt;branch=r.qG;
}
if(r.value.q6()<zy-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zG(ans,r.qG,zc(2),stop);
bool win=qa.q6()>zy+1e-12;
if(win){zY=0;q7=max(6,q7-2);}
else if(++zY%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zU>qR?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qs=ans;QL=zF(ans);QJ=zo(ans);qR=qa.q6()-QJ;
}else if(zU+Qa>zy-.86/n&&zU>qR+drift*log(z8())){
qs=move(branch);qR=zU;QJ=Qa;QL=zF(qs);
}
if(zY&&zY%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zc(n-1),u=qs[j-1],v=qs[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QJ=zo(qs);qR=QL.value.q6()-QJ;
}
}
reset();
}
void search(){
if(QG()){Qo=true;return;}
const double hard=zL-.015;
double qf=min(hard,max(qy()+.75,zL*.35));
if(!qh) QB(min(hard*.2,qy()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zp))qf=min(qf,qy()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qy()>=qf)return;
QR();
if(qh){
qN(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zp){
for(int t=0;t<3&&!Qo&&qy()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qN(matching(denom,0.,0.,min(qf*.30,qy()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qo)return;
zF Zb(ans);
Zb.z0(min(qf,qy()+.14),16);
if(zp&&qh) zM(min(qf,qy()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zU=!qh&&z3<75*n;
qB Qi=q8;
if(!qh&&z5.qi<qj-qj/200){
for(int q5=0;q5<4&&qy()<qf*.13;++q5){
qB qc=bundles(q5<2?q8:ans,.02+q5*.019,q5%2);
if(eval(qc).qi>qj)continue;
zF zx(qc);
qN(qc);
zx.z0(min(qf,qy()+.023),5);
zG(ans,zx.qG,q5%2,min(qf,qy()+.012));
}
}
double QX=qa.q6();
int zY=0;
for(int qo=0;qy()<qf;++qo){
if(qa.q6()>QX+1e-8){QX=qa.q6();zY=0;}
else ++zY;
if(zY>=5&&qy()>.94&&(n<=68||z3<=9*n))break;
bool qY=!zp&&z5.qi>=qj-qj/200;
if(zU&&!qY&&qy()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qk=min(qo%3==0?620:470,148000/n);
qB zx=Qp(ans,w,Qk,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qy()+.50),true);
if(eval(zx).qi<=qj){
zF tune(zx);
tune.z0(min(qf,qy()+.03),5);
}
}
if(!qh&&qy()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qy()+(qY?.25:.12)));
}
if(qY&&!qh&&qy()<qf){
int qD=qo%3==0?14:qo%3==1?21:10;
int qA=min(520,106000/n);
Qp(qo%3==0?q8:ans,qD,qA,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qy()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qy()+.035);
for(int k=0;k<3&&qy()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zp&&qh&&qo) zM(min(qf,qy()+.15));
qB old=ans;
qB qc=ans;
if(qo%4==2&&(qY||qh||qo>4)){
qB qv=(!qY&&!qh)?
bundles(q8,.1,zc(2)):qX(q8,zc(2),.6+z8()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qN(qv);
qc=move(qv);
} else if(qY) qc=q8;
}
if(qo&&qh&&qo%3==1){
qB qv=matching(max(1,Q+qa.qe.qp),zp?0.:5.,.02*z8(),min(qf,qy()+.12));
if(eval(qv).qi<=qj){
qN(qv);
qc=move(qv);
}
}
zF work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zp&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zU&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qy()+slice),qo);
if(!qh&&qy()<qf){
double qb=min(qf,qy()+.050);
zG(ans,work.qG,qo&1,qb);
zG(ans,Qi,!(qo&1),qb);
zG(ans,old,qo&1,qb);
Qi=work.qG;
}
if(qy()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zF polish(ans);
polish.z0(min(qf,qy()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qi<=qj)Zf(zL-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
