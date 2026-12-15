#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qz = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zH = 4.30;
double qu(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zo(int count){ return (uint64_t(rng())*count)>>32; }
double z2(){ return (rng()+0.5)/4294967296.; }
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
zh qT(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zh value=0;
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
int qp=0,zf=0;
Link operator+(Link b) const{ return{qp+b.qp,zf+b.zf}; }
Link operator-(Link b) const{ return{qp-b.qp,zf-b.zf}; }
};
struct zB{
zh zA=0,zY=0;
zB operator+(zB b) const{ return{zA+b.zA,zY+b.zY}; }
zB operator-(zB b) const{ return{zA-b.zA,zY-b.zY}; }
};
zh zR(zB a,zB b){ return b.zA*a.zY-a.zA*b.zY; }
int n,Q,Lo[qz],Hi[qz];
zh qj,zj;
double zq;
zB zw[qz];
Link zr[qz][qz];
qE pre[qz],z1[qz],topo;
bitset<qz> q4[qz],succs[qz];
bool qh=true,zp=true;
struct Sol{
zh qi=INF;
Link qe;
double qY() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zq - qe.zf*rho;
}
bool beats(const Sol& qt) const{
if(qi==INF)return false;
if(qi>qj||qt.qi>qj)return qi<qt.qi;
return qY()>qt.qY()+1e-13;
}
};
Sol qa,z5;
qE ans,q6;
bool readProblem(){
n=zs.qT();
if(n<1||n>=qz)return false;
zh Q5=zs.qT();
qj=zs.qT();
zq=1./qj;
for(int i=0;i<n;++i){
Q+=zs.qT(true);
zw[i]={zs.qT(),zs.qT()};
zj+=Q5*zw[i].zY+zs.qT()*zw[i].zA;
if(zR(zw[i],zw[0])) zp=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].qp=zs.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].zf=zs.qT(true);
int m=zs.qT();
qh=(m==0);
while (m--){
int u=zs.qT()-1,v=zs.qT()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qO(n);
for(int u=0;u<n;++u){
Lo[u]=zs.qT()-1;
Hi[u]=zs.qT()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qO[u]=pre[u].size();
if(!qO[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q4[u].count()));
for(int v:z1[u]){
q4[v]|=q4[u];
q4[v].set(u);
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
Sol eval(const qE& qc){
if(int(qc.size())!=n)return{};
Sol value{zj,{}};
zh context=0;
bitset<qz> z8;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||z8[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!z8[v])return{};
z8.set(u);
value.qi+=context*zw[u].zY;
context+=zw[u].zA;
value.qe=value.qe+zr[q8][u];
q8=u;
}
return value;
}
void qP(const qE& qc){
Sol v=eval(qc);
if(v.qi<z5.qi){
z5=v;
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
vector<int> qI(n),qv(n),q0(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q0[qA]=q0[qA&(qA-1)]+zw[__builtin_ctz(qA)].zA;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qv[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q0[qA]*zw[u].zY);
}
}
qE zy;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qd]+q0[qA]*zw[u].zY){
zy.push_back(u);
qA=qd;
break;
}
}
}
qP(zy);
if(n>11)return false;
zy.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qR)->void{
if((++calls&4095)==0&&qu()>zH*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qP(zy);
return;
}
for(int s=qv[zy.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zh qi=cur.qi+q0[z4]*zw[u].zY;
if(qI[u]&~z4||qi+tail[qd]>qj)continue;
zy.push_back(u);
visit(visit,qd,{qi,cur.qe+zr[qR][u]},u);
zy.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zj,{}},n);
return done;
}
qE qV(const qE& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QF(n),qO(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QF[Qc[u]];
qO[u]=(qg?z1[u]:pre[u]).size();
}
for(int i=0,zz=0;i<n;++i){
zz+=QF[i];
QF[i]=i+1-zz;
}
qE result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qO[u]||rel[u]>i||Qc[u]>bound)continue;
Link zQ=qg?zr[u][q8]:zr[q8][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qp/qm-rho*zQ.zf)+.04*z2());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qO[pick]=-1;
for(int v:(qg?pre[pick]:z1[pick])) --qO[v];
for(int j=i+1;j<Qc[pick];++j) --QF[j];
result.push_back(pick);
q8=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qs(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qx)->bool{
for(int v:(qg?pre[u]:z1[u])) if(Qb[v]!=qx){
Qb[v]=qx;
if(qs[v]<0||self(self,qs[v],qx)){
qs[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qs;
}
qE contract(qE qs,bool qg,bool& unique){
vector<zB> size(zw,zw+n);
vector<qE> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qE qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zh zx=u<0?0:zR(size[u],size[v]);
if(u<0||(qg?zx>0:zx<0)){
u=v;
tie=false;
} else if(!zx) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qU:q7[qs[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qU.begin(),qU.end());
return qU;
}
void Qq(const qE& a,const qE& b,double zm,int Qu){
if(a.empty()||b.empty()||qu()>=zm)return;
const qE* zd[2]={&a,&b};
int QS[qz],where[qz],qI[qz]={};
int count[2]={int(a.size()),int(b.size())};
zh zA[2][qz]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zd[s])[j];
QS[u]=s;
where[u]=j;
zA[s][j+1]=zA[s][j]+zw[u].zA;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zz=(count[0]+1)*stride;
struct Step{ zh qH; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qO=0;
};
vector<Cell> grid(zz);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zN=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zd[s])[index],to=at+(s?1:stride);
if(zN<Lo[u]||zN>Hi[u]||qI[u]>zN-index||grid[to].low==INF)continue;
zh qr=zw[u].zY*(zA[0][i]+zA[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qO++]={qr,u,to};
}
for(int k=0;k<state.qO;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qv=qj-zj-grid[0].low;
qE qc;
for(int at=0;at!=zz-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qv<0)return;
vector<array<double,2>> value(zz);
double zG=1,low=1,high=0;
for(int it=0;it<Qu&&qu()<zm;++it){
double qm=max(1,Q+qa.qe.qp);
auto zQ=[&](int u,int v){ return zr[u][v].qp/qm-zr[u][v].zf*rho; };
for(int at=zz-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qO;++k){
const Step& x=cell.move[k];
const auto& za=grid[x.to];
double future=za.qO ? -1e100:0.;
for(int h=0;h<za.qO;++h)
future=max(future,zQ(x.u,za.move[h].u)+value[x.to][h]);
value[at][k]=future-zG*x.qH*zq;
}
}
int q8=n;
zh qL=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zz-1;){
auto& cell=grid[at];
int k=0;
if(cell.qO==2){
k=value[at][1]+zQ(q8,cell.move[1].u)>value[at][0]+zQ(q8,cell.move[0].u);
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
else if(Q+qa.qe.qp==qm)break;
else continue;
zG=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zn,const qE& qd){
int a[3][qz],l[3]={},id[qz],at[qz],need[qz][3]={};
zh sum[3][qz]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zA;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zY=1;
for(int pass=0;pass<9&&qu()<zH*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qu()>zH*.65)return false;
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
Link e=zr[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zf*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zw[u].zA)*zw[u].zY*zq*zY;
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
Sol r=eval(q);qP(q);
if(r.qi>qj){zY*=10;continue;}
if(zY>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qz],QX=1;
bool pr;
template<class F>void QB(F c,double Qx,int Qu,double q8){
double QZ[2][qz]={};
for(int h=0;h<Qu&&qu()<q8;h++){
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
void braid(qE zn,const qE& qd,int qy,double zY,double qb,bool rev,double Q3){
int m=zn.size();
if(m<2||m>96||qu()>=qb)return;
int nx[qz],id[qz],Qc[qz],Qo[qz],Qt[qz]={};
qE zd[96];
zB suf[qz];
for(int i=0;i<m;i++){
auto& l=zd[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zB a=zw[u];if(rev)swap(a.zY,a.zA);
suf[u]=suf[q8]+a;Qt[u]=Qt[q8]+1;q8=u;
}
}
static zh D[qz][qz],qH[qz][qz];
static double link[qz][qz];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zh zc=zj;
for(int i=0;i<m;i++)for(int u:zd[i]){
zc+=(suf[u].zA-suf[nx[u]].zA)*suf[nx[u]].zY;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q4[x])[y]||Qo[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zA-suf[nx[x]].zA)*suf[y].zY;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zc+=D[zd[i][0]][zd[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zr[v][u]:zr[u][v];
link[u][v]=e.qp/qm-e.zf*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q4[j][i]:q4[i][j])||Qo[i]+1>Qc[j]||Qo[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qz][qz],Z[qz][qz],P[qz][qz];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zq*n*zY;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q4[p])[q]||Qo[p]+1>Qc[q]||Qo[q]>Qc[p]+1)return -1e7;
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
struct End{double val;int qR,q8;zh qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qR,u;};
vector<Record> hist;hist.reserve(2*qy*n);
State first{};first.alt=nil;first.top={0,-1,n,zc};
for(int i=0;i<m;i++)first.Qz[i]=zd[i][0];
vector<State> qS(1,first),zS;
int size=1;while(size<2*m*qy)size*=2;
vector<int> qx(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qy);
uint64_t QO[qz],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QO[i]=zv;}
double Ze=zY*zq;
double bias[qz];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q3/n;
for(int k=0;k<n;k++){
if(qu()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qz;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qg!=-1||Qc[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qR,u,q.qr+c};
uint64_t key=p.key^QO[u];
int h=key&(size-1);
while(qx[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qx[h]!=k){
qx[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qy){
nth_element(buf.begin(),buf.begin()+qy,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qy);
}
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qS[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qR,e->q8});e->qR=hist.size()-1;
}
}
qS.swap(zS);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qR;k>=0;k=hist[k].qR)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QI(){
qE ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qV(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qE qs=cover();
qE qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qs[u]<0) zn.push_back(u);
else qd[qs[u]]=u;
}
if(zn.size()==1)return qa.qi<=qj;
if(zn.size()==3&&weave(zn,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zn.size();
int qy=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qu()<1.6;z++){
braid(zn,qd,z?qy:qy/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qE zd[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) zd[s].push_back(u);
Qq(zd[0],zd[1],min(zH*.65,qu()+.25),22);
}
if(zp)return false;
qE z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qu()<zH*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z1[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qP(qV(qc,back,0));
qP(qV(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zR(zw[x],zw[y])>0;});
qP(qV(ql,false,0));
qP(qV(ql,true,0));
return false;
}
bool Qn=false;
qE matching(double qm,double zY,double noise,double qb,const vector<qE>& pieces={}){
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
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q3){
Link e=zr[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zf-e.qp/qm;
continue;
}
double w=rho*zr[u][v].zf-zr[u][v].qp/qm;
if(u<n&&v<n){
if(q4[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zY*max(0LL,-zR(zw[u],zw[v]))*zq;
}
qr(u,v)=w+noise*z2()/n;
}
vector<int> zU(m,-1),qd(m,-1),qR(m);
vector<double> zk(m),qC(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zu=1e70)->bool{
fill(qC.begin(),qC.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zE=-1;
double QK=0;
while (u!=-1){
double zc=u==QH?0:QK-qr(u,qd[u])+zk[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zc+qr(u,j)-zk[j];
if(!forbidden[u*m+j]&&d<qC[j]){
qC[j]=d;
qR[j]=u;
}
if(v<0||qC[j]<qC[v]||(qC[j]==qC[v]&&zU[j]<0)) v=j;
}
if(v<0||qC[v]>1e60||qC[v]>zu+1e-12)return false;
QK=qC[v];
done[v]=1;
zE=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zk[j]+=qC[j]-QK;
while (zE>=0){
u=qR[zE];
zU[zE]=u;
swap(qd[u],zE);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qu()>=qb)return{};
if(!augment(row))return{};
}
if(zp&&zY==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q3) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zr[qc[i-1]][qc[i]];
internal+=rho*e.zf-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qw)->void{
if(qu()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q2=log(qm)-1.+Q/qm-sum-z5.qi*zq;
if(Q2<=qa.qY()+1e-12)return;
vector<int> cycle;
bitset<qz> z8;
for(int i=0;i<m;++i) if(!z8[i]){
int size=0;
vector<int> Qy;
for(int u=i;!z8[u];u=qd[u]){
z8.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qP(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zk;
int QN=0;
for(int u:cycle){
if(qu()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zu=qr(u,v)-zk[v]+Q2-qa.qY();
if(augment(u,zu)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zk=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q3&&leafBound<=qa.qY()+1e-11)
Qn=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z6(m,-1);
int zl=0;
for(int i=0;i<m;++i) if(z6[i]<0){
for(int j=i;z6[j]<0;j=qd[j]) z6[j]=zl;
++zl;
}
priority_queue<Join> Q4;
auto qN=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q4.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zl>1){
if(qu()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zl;
for(int i=0;i<m;++i){ qN(u,i);qN(v,i); }
}
return expand(qd);
}
void zJ(double qb){
if(n<12)return;
vector<double> z7(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qu()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zo(min(n,120)));
int center=zo(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zr[u][v].qp/qm-rho*zr[u][v].zf);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z2();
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
bitset<qz> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qP(matching(qm,0.,0.,min(qb,qu()+.014),QP));
}
}
struct Node{
zh zA,zW;
int begin,end;
};
struct Edge{
int u,to;
zh qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.qY()+1e-11;
}
void zg(vector<Node>& qZ,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QM=[&](const qE& zy,zh=INF){
if(qM) qP(qE(zy.rbegin(),zy.rend()));
else qP(zy);
};
int end=qZ.size()-1;
qZ[end].zW=0;
for(int i=end-1;i>=0;--i){
Node& qD=qZ[i];
int qP=qD.begin;
for(int j=qD.begin;j<qD.end;++j){
Edge x=qe[j];
if(qZ[x.to].zW==INF)continue;
x.qH+=qZ[x.to].zW;
qD.zW=min(qD.zW,x.qH);
qe[qP++]=x;
}
qD.end=qP;
for(int j=qD.begin;j<qD.end;++j) qe[j].qH-=qD.zW;
}
if(qZ[0].zW>=INF)return;
const zh Qj=qj-zj-qZ[0].zW;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QM(qc,qj-Qj);
if(Qj<0)return;
vector<zh> QG(qZ.size(),INF);
QG[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qD=qZ[i];
int begin=qD.begin;
qD.begin=z4;
if(QG[i]<=Qj) for(int j=begin;j<qD.end;++j){
Edge x=qe[j];
zh qr=QG[i]+x.qH;
if(qr>Qj)continue;
QG[x.to]=min(QG[x.to],qr);
qe[z4++]=x;
}
qD.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zD=[&](int u,int v){
if(qM) swap(u,v);
return zr[u][v].qp/qm-rho*zr[u][v].zf;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qu()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qu()>=qb)return;
const auto& qD=qZ[i];
for(int j=qD.begin;j<qD.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zD(x.u,qe[p].u));
x.value=qk-lambda*zq*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zP=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qD=qZ[i];
int Qm=qD.begin;
double qk=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zD(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zP+=x.qH;
qp+=zD(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Qj;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qD=qZ[i];
int Qm=-1;
double qk=-1e80;
for(int p=qD.begin;p<qD.end;++p){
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
double bound=log(qm)-1.+Q/qm+qp
+zq*(double(Qj)-qj-lambda*zP+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Qj&&(lambda==1||zP==Qj) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Qj){
lo=lambda; lowGain=qp; lowCost=zP;
} else{
hi=lambda; highGain=qp; highCost=zP;
if(lambda==1||zP==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qu()>=qb||Qj==0||qm<=1)return;
const double q1=log(qm)-1.+Q/qm-(qj-Qj)*zq;
double zE=qa.qY()-q1;
struct Label{ double zD; zh money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qD,int qR,zh cash,double qK)->void{
if((++calls&2047)==0&&(qu()>=qb||calls>=350000)){
stop=true;
return;
}
if(qD==end){
if(qK>zE+1e-12){
QM(qc);
zE=qa.qY()-q1;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qZ[qD].begin;p<qZ[qD].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zD(qR,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zq<=zE+1e-12)continue;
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
zh rest=cash-x.qH;
double zF=qK+zD(qR,x.u)-x.qH*zq;
bool dominated=false;
int *link=&first[p],z8=0;
while (*link>=0&&z8++<32){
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
explore(explore,0,n,Qj,0.);
}
void QC(double qb){
using Set=bitset<qz>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qy=0;
for(int u=0;u<n;++u) qy+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qy);
}
if(peak>32&&n>20){
qE qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qz];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qS(1),zS;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qx(65536,-1);
int zc=0;
for(int k=0;k<n;++k){
qE qL;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QT=qZ.size();
for(const auto& p:qS){
if((zc&255)==0&&(qu()>qb||qe.size()>680000||qZ.size()>240000))return;
qZ[zc].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z4[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q4[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qx[h]==k&&zS[table[h]].z4!=add) h=(h+1)&65535;
if(qx[h]!=k){
if(zS.size()>=25000)return;
qx[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
qZ.push_back({qZ[zc].zA+zw[u].zA,INF,0,0});
}
qe.push_back({u,QT+table[h],qZ[zc].zA*zw[u].zY,0});
}
qZ[zc].end=int(qe.size());
++zc;
}
if(zS.empty())return;
qS.swap(zS);
}
if(qu()<qb&&qS.size()==1) zg(qZ,qe,qb,false,true);
}
struct zO{
int Q1,Q6,QL,end;
};
struct zM{
qE qG;
int zN[qz];
zB ze[qz];
Sol value;
double qw=0;
zh Qj;
explicit zM(qE zy):qG(move(zy)),value(eval(qG)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zN[u]=k;
ze[k+1]=ze[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q8(zO m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zN[v]>=b&&zN[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zN[v]>=b&&zN[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qG[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qG[k]])return false;
}
return true;
}
double test(zO m,double qn,Sol& qX,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zh Qf=0;
if(!zp){
zB left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qf=zR(left,middle+right)+zR(middle,right);
}
zh qi=value.qi+Qf;
if(qi>Qj)return qn;
int Qz=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zx=zr[Qz][u]+zr[y][tail]-zr[Qz][x]-zr[v][tail];
if(b==c) zx=zx+zr[v][x]-zr[y][u];
else{
int f=qG[b],l=qG[c-1];
zx=zx+zr[v][f]+zr[l][x]-zr[y][f]-zr[l][u];
}
double charge=Qf*zq+rho*zx.zf;
if(qi>qj||value.qi>qj)
charge+=qw*zq*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zc=Q+value.qe.qp;
double gainChange=0;
if(zx.qp){
if(zc>0&&zc+zx.qp>0){
double r=double(zx.qp)/zc;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zx.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QJ&&!Q8(m)))return qn;
qX={qi,value.qe+zx};
return deltaScore;
}
void apply(zO m,Sol qX){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qX;
if(value.beats(qa)||value.qi<z5.qi) qP(qG);
}
void zX(double qb,int sweeps){
Qj=max(qj,value.qi);
qw=value.qi>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qu()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zo(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qu()>=qb)return;
double qn=1e-13;
Sol qX;
zO qk{};
auto consider=[&](zO m){
Sol zF;
double d=test(m,qn,zF);
if(d>qn){
qn=d;
qk=m;
qX=zF;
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
apply(qk,qX);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qz],inE[qz];
void QR(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qu()<1.14;
if(pr&&!zp&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QX=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zR(zw[i],zw[j])>0;});
int loc[qz];
zB cum[qz];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qz][qz];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zr[i][j].zf-zr[i][j].qp/qm;
if(!zp){
zB p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zR(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zR(zw[s[a]],cum[l]-cum[a+1])+zR(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zR(zw[j],zw[i]);
z+=d*zq*.95*QX;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any()?0.:-double(ql[i][j]);},zp?.34:.64,15,qu()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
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
zO propose(const zM& qc){
int i=zo(n),j=0;
unsigned kind=zo(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zo(wanted.size()),zo(wanted.size()));
j=qc.zN[wanted[z7]];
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
int qB=min(n,kind<11?13:49);
j=i+zo(2*qB+1)-qB;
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
void QV(zM& r,double temp){
int i=zo(n);
int len=1;
if(zo(3)) len+=zo(min(n-i,zo(3)?4:14));
int e=i+len;
const qE& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zN[p]<i) lo=max(lo,r.zN[p]+1);
for(int s:z1[u]) if(r.zN[s]>=e) hi=min(hi,r.zN[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zQ=[&](int a,int b){
return zr[a][b].qp*slope-zr[a][b].zf*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zB load=r.ze[e]-r.ze[i];
double q9[qz];
zh spare=r.Qj-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qr=zR(r.ze[i]-r.ze[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zq:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qr=zR(load,r.ze[j+len]-r.ze[e]);
q9[j]=qr<=spare?insert(u,r.at(j+len))-qr*zq:-1e80;
qk=max(qk,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qk) sum+=exp((q9[j]-qk)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z2()*sum)-q9;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zC(qE a,qE b,bool qg,double qb){
if(a==b||qu()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qz],ib[qz];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qz]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qu()>=qb)return;
int q1=qZ.size();
qd.clear();
for(auto Q7:qS){
int x=Q7.x,y=Q7.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zN=qg?n-1-k:k;
if(zN<Lo[u]||zN>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zB q5=zw[u];
if(qg) swap(q5.zA,q5.zY);
if(index[i]<q1){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zA+q5.zA,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zA*q5.zY,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zg(qZ,qe,qb,qg);
}
void bridge(zM& r,double temp){
int k=zo(n),u=r.qG[k];
bool qg=zo(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zo(adj.size()),zo(adj.size()))],j=r.zN[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO qk{};
Sol pick;
double zH=temp*log(z2());
auto qN=[&](zO m){
Sol val;
double d=r.test(m,zH,val);
if(d>zH){zH=d;qk=m;pick=val;}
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
void Zb(zM& qU,double qb,int qo){
double begin=qu();
if(qb<=begin)return;
bool qW=!zp&&z5.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zp&&qh) heat*=.48;
if(!zp&&qh&&!qo) heat=.094/n;
if(!qW&&!zp&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qU.qG;
qU.Qj=qW&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qu()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zp?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qW){
qE qa=ans;
zC(qa,qU.qG,qo&1,min(qb,qu()+.006));
zC(checkpoint,qU.qG,!(qo&1),min(qb,qu()+.006));
checkpoint=qU.qG;
nextJoin+=.16;
}
qU.qw=5+200*t*t*t;
if(t>.83&&qU.value.qi>qj) qU=zM(ans);
if(t>.83) qU.Qj=qj;
if(!qW&&!zp){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QV(qU,temp*.92);
}
for(int q5=0,zz=qW||zp?1024:448;q5<zz;++q5){
zO move=propose(qU);
if(!move.end)continue;
Sol qX;
double zu=temp*log(z2());
if(qU.test(move,zu,qX)>zu) qU.apply(move,qX);
}
}
}
qE Qp(qE ref,int qB,int qy,bool qM,double zY,
double bias,double qb,bool zT=false){
using zL=uint64_t;
if(qu()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qz],rel[qz],Qc[qz];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qM?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qB,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zr[v][u]:zr[u][v];
return n*(e.qp/qm-rho*e.zf);
};
double row[qz]={},col[qz]={};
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
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qM?q4[v][u]:q4[u][v]))continue;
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
struct Zf{int u,zb;};
struct End{double qK;int u,zb;};
struct Group{zL qA;End qk,qt;};
vector<Zf> history;
history.reserve(2*qy*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zL(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qy*(4*qB+8)) size*=2;
vector<int> Q0(size,-1),qx(size,-1);
vector<zL> keys(size);
qd.reserve(qy*(qB+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,za;};
vector<Proposal> list;
vector<int> zV;
int Qd=0;
if(zT){
qZ.reserve(n*qy+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qy*4));
list.reserve(qy*(qB+2));
zV.resize(qy*(qB+2)+1);
}
const double Ze=(qM?-1.:1.)*n*zY*zq;
for(int k=0;k<n;++k){
if((k&3)==0&&qu()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zL need[64]={},zm[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zm[max(0,Qc[u]-k)]|=zL(1)<<p;
for(int a:(qM?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zm[d]|=zm[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zL z0=full&~g.qA;
zL qv=z0&released;
if(!(g.qA&1)) qv&=1;
for(int d=0;d<qB&&qv;++d){
zL Qk=z0&zm[d];
if(__builtin_popcountll(Qk)>=d+1){qv&=Qk;break;}
}
if(!qv)continue;
const double* a=&q3[g.qk.u*(n+1)];
const double* b=&q3[g.qt.u*(n+1)];
zB crossed;
while (qv){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zL bit=zL(1)<<p;
z0^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qA)){
double s=g.qk.qK+a[u],t=g.qt.qK+b[u];
double value=max(s,t)-Ze*zR(crossed,zw[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zb:g.qt.zb};
zL za=(g.qA|bit)>>1;
int h=int((za*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&qd[Q0[h]].qA!=za) h=(h+1)&(size-1);
if(qx[h]!=k){
qx[h]=k;
keys[h]=za;
Q0[h]=int(qd.size());
qd.push_back({za,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qK>e.qk.qK){e.qt=e.qk;e.qk=end;}
else if(end.qK>e.qt.qK) e.qt=end;
}
if(zT) list.push_back({Qd+int(&g-qF.data()),u,Q0[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qy){
nth_element(qd.begin(),qd.begin()+qy,qd.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zT){
zL Qe=(zL(1)<<qB)-1;
for(int i=qy;i<int(qd.size());++i) if(qd[i].qA==Qe){
swap(qd[i],qd[qy-1]);
break;
}
}
qd.resize(qy);
}
if(zT){
int q1=qZ.size();
qZ.resize(q1+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qx[h]!=k)return{};
zV[Q0[h]]=q1+i;
}
int it=0;
for(int j=Qd;j<q1;++j){
Node& qD=qZ[j];
qD.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.za];
if(to<0)continue;
int u=x.u;
zB q5=zw[u];
if(qM) swap(q5.zA,q5.zY);
qZ[to].zA=qD.zA+q5.zA;
qe.push_back({u,to,qD.zA*q5.zY,0});
}
qD.end=qe.size();
}
Qd=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zb});
e.zb=int(history.size())-1;
};
save(g.qk);
if(g.qt.qK>-1e75) save(g.qt);
}
qF.swap(qd);
}
qE qc;
for(int i=qF[0].qk.zb;i>=0;i=history[i].zb) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qP(qc);
if(zT&&qu()<qb) zg(qZ,qe,qb,qM);
return qc;
}
void bandSearch(qE zc,int w,double qb){
if(qu()>=qb||zc.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qz],qI[qz];
for(int k=0;k<n;++k) where[zc[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qu()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zc[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qI[j-left]=qA;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zc[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
zh zA=qZ[id].zA;
unsigned q2=(qA&1)?qv&~qA:qv&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qI[j]&~qA)continue;
int u=zc[left+j],za=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(za)>>w)>(w==7?2:1))continue;
if(lookup[za]<nextLayer){
lookup[za]=qZ.size();
qZ.push_back({zA+zw[u].zA,INF,0,0});
qd.push_back(za);
}
qe.push_back({u,lookup[za],zA*zw[u].zY,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(qZ,qe,qb);
}
void remix(const qE& qc,double qb,int Qu){
qE zd[2];
int run=1+zo(6),QS=0;
for(int u:qc){
if(!zo(run)) QS^=1;
zd[QS].push_back(u);
}
Qq(zd[0],zd[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qu()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z1;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zo(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qi>qj) qP(qV(qc,back,0));
}
for(int it=0;qa.qi>qj&&qu()<qb;++it){
if(!q6.empty()){
zM work(q6);
work.zX(min(qb,qu()+.08),12);
if(qa.qi>qj) bandSearch(q6,4,qb);
if(qa.qi>qj&&qu()<qb)
Qp(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qu()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qu()<qb;++t) remix(q6,qb,0);
}
if(qa.qi<=qj)return;
qE qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z1[u]:pre[u];
if(!q2.empty()) qs[u]=q2[zo(q2.size())];
}
qE qc=contract(qs,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qE qX=qV(qc,dir,0);
qP(qX);
if(qa.qi<=qj)return;
if(!qX.empty()&&qu()<qb){
zM repair(qX);
repair.zX(min(qb,qu()+.04),8);
}
}
}
}
qE bundles(const qE& Qe,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qc;
double center;
bitset<qz> in,qR,qd;
};
vector<Block> q7(n);
int zU[qz],Qr[qz];
for(int k=0;k<n;++k){
int u=Qe[k];
zU[u]=u;
Qr[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qR=q4[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zr[u][v].qp/max(1.,Q+88000.*(n-1))-zr[u][v].zf*rho);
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
double zx=qK-.5*(row+col);
double zG=zx+.27*qK+jitter*(z2()-.5);
zG-=.12*abs(Qr[u]-Qr[v])/n;
if(zG>.034) bids.emplace_back(-zG,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qR&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qR|y.qR)&~all;
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qR=pre;x.qd=z1;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q7[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qV(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qu()>=stop)return;
double begin=qu();
int tries=0;
static int ban[qz][qz];
static int qx=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qz]={},in[qz]={};
auto w=[&](int u,int v){
Link z=zr[u][v];return z.qp*denom-z.zf*rho;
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
int z8[qz]={},Zd=0;
qE qF=ans;
double qR=qa.qY();
static float qr[qz][qz];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qz][qz];
vector<pair<int,int>> touched;
auto zz=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qF[k-1],v=qF[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zK=0,q0=6;
zM QA(ans);
double QD=0;
struct Policy{double inv[6][6],theta[6];int z8;};
Policy agent[8]={};
for(auto& a:agent)for(int j=0;j<6;j++)a.inv[j][j]=.55;
double lastwin=begin,ratioSuccess=0.,ave=.0003;
while(qu()<stop){
double rent=0;
if(QX>1){
qR=QA.value.qY()-QD;
rent=(QX-1)*zq*clamp(6.2*(stop-qu())/(stop-begin)-.54,0.,1.);
}
zM r=QA;
double zZ=QD,Qa=0;
qE branch;
double zI=-1e90;
double zi=qa.qY();
++tries;++qx;
int op=0;
double ticket=z2()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
double startRound=qu(),fraction=(startRound-begin)/(stop-begin);
double feature[6]={1.,fraction,min(1.,zK/135.),min(1.,n*(qa.qY()-QA.value.qY())),min(1.,(startRound-lastwin)*7),min(1.,ratioSuccess*17)};
int Ql=op;
double bestBid=-1e9;
if(tries%5!=0){
for(int h=0;h<8;h++){
auto& a=agent[h];double pred=0,zf=0;
for(int j=0;j<6;j++){
pred+=feature[j]*a.theta[j];
zf+=feature[j]*inner_product(feature,feature+6,a.inv[j],0.);
}
double x=pred+.31*sqrt(max(0.,zf))+.11*z2();
if(x>bestBid)bestBid=x,Ql=h;
}
}
op=Ql&3;
int Qw=Ql>=4?10+zo(q0):4+zo(q0);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zo(2);
double zt=qm*(.3+z2())*(1.25-.82*(qu()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zo(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zN[list[zo(min(7,int(list.size())))]];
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
r.Qj=qj+qj/800;
r.qw=3;
if(QX>1||(!narrow&&zo(8))){
struct Za{
zM r;
int Qk;
double qw;
};
struct Pick{
zO m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Za> qS,QE;
qS.reserve(10);QE.reserve(10);
qS.push_back({QA,cut,QD});
double QW=.81+.14*z2();
int Qi=Ql>=4?8+zo(2):4+zo(4);
static int Qb[qz][qz];
for(int z=0;z<min(Qw,17)&&qu()<stop;z++){
Pick top[10];int num=0;
double qn=qR-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qD=qS[j];auto& p=qD.r;
int k=qD.Qk;
Qb[p.at(k-1)][p.at(k)]=qx;
double zc=p.value.qY()-qD.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qx)return;
zh Qf=mode==0?0:zR(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=zc+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qf*zq;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qf-QA.value.qi);
if(val+.3*zt<=qn)return;
val+=.3*zt*z2();
if(val<=qn)return;
int zN=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zN=r;break;}
if(zN<num&&val<=top[zN].qK)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zr[l][y]+zr[m][t]+zr[h][x]-zr[l][x]-zr[m][y]-zr[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qD.qw+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zN==num)num=min(num+1,Qi);
while(zN&&top[zN-1].qK<val){top[zN]=top[zN-1];zN--;}
top[zN]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qK;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qz> F,G;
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
add(p.zN[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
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
for(int u:outE[p.qG[k-1]]){
int i=p.zN[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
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
if(zp)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qK=p.v.qY()-p.tax-rent*(p.v.qi-QA.value.qi);
if(qK>max(zI,qR-.16/n)){zI=qK;branch=row.qG;Qa=p.tax;}
}
if(qa.qY()>zi+1e-12)break;
qS.swap(QE);
}
}else
for(int t=0;t<Qw&&qu()<stop;t++){
zO qk{};
Sol qX;
double high=-1e9,zu=-(t?.62:.48)/n;
int qd=-1;
double zb=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zO QU{};
double bias=.019/n;
auto qN=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qx||ban[y][q]==qx)return;
double zx=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zx+=qr[z][x]-qr[y][u];
else zx+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zB X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zh dc=zR(X,Y+Z)+zR(Y,Z);
zh qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qp=zx-zq*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zu)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qx)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qG[b]]==qx||ban[r.qG[c-1]][x]==qx)return;
check(z,r.qG[b],a+d-c);check(r.qG[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zt*z2();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zb){
third=qt;qt=zb;zb=ql;QU=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zo(3)?4:9;
auto scan=[&](int i){
if(i==cut||z8[i]==Zd)return;
z8[i]=Zd;zb=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qG[a-k]]<b-k)break;
qN({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qG[a+k]]>a)continue;
qN({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qG[b-k-1]]<b-1)continue;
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
double merit=zb+min(bias,.23*(zb-qt+(close?0:zb-third)));
if(merit>high){
high=merit;qk=QU;qX=ins;qd=send;
zu=max(zu,high-bias-floorGap*credit-zt);
}
}
};
++Zd;
int rad=narrow?17:close?7:zo(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zN[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zN[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QL,qk.end})ban[r.at(k-1)][r.at(k)]=qx;
auto [a,b,c,d]=qk;
auto qw=[&](int k){return qq[r.at(k-1)][r.at(k)];};
zZ-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qk,qX);
zZ+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.qY()>zi+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.qY()-zZ>zI&&r.value.qY()-zZ>qR-.175/n){
zI=r.value.qY()-zZ;Qa=zZ;branch=r.qG;
}
if(r.value.qY()<zi-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zC(ans,r.qG,zo(2),stop);
bool win=qa.qY()>zi+1e-12;
{
double time=max(.000002,qu()-startRound);
ave=.992*ave+.008*time;
ratioSuccess=.98*ratioSuccess+.02*win;
if(win)lastwin=qu();
double qp=win?.85+min(1.5,n*(qa.qY()-zi)*11.):zI>qR?.083:0.;
double y=qp*clamp(sqrt(ave/time),.6,1.5);
auto& a=agent[Ql];if(++a.z8==640){a.z8=0;memset(a.inv,0,sizeof a.inv);for(int h=0;h<6;h++)a.inv[h][h]=.55;}double p[6],err=y-inner_product(feature,feature+6,a.theta,0.);
for(int j=0;j<6;j++)p[j]=inner_product(feature,feature+6,a.inv[j],0.);
double denom=.994+inner_product(feature,feature+6,p,0.);
for(int i=0;i<6;i++){
a.theta[i]+=p[i]*err/denom;
for(int j=0;j<6;j++)a.inv[i][j]=(a.inv[i][j]-p[i]*p[j]/denom)/.994;
}
}
if(win){zK=0;q0=max(6,q0-2);}
else if(++zK%84==0)q0=min(19,q0+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zI>qR?2:.28);
if(win||zK>=340){
if(zK>=340||touched.size()>30)reset();
zK=0;qF=ans;QA=zM(ans);QD=zz(ans);qR=qa.qY()-QD;
}else if(zI+Qa>zi-.86/n&&zI>qR+drift*log(z2())){
qF=move(branch);qR=zI;QD=Qa;QA=zM(qF);
}
if(zK&&zK%21==0){
for(int z=0;z<1+q0/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zo(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QD=zz(qF);qR=QA.value.qY()-QD;
}
}
reset();
}
void search(){
if(QI()){Qn=true;return;}
const double hard=zH-.015;
double qf=min(hard,max(qu()+.75,zH*.35));
if(!qh) QC(min(hard*.2,qu()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zp))qf=min(qf,qu()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qu()>=qf)return;
QR();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zp){
for(int t=0;t<3&&!Qn&&qu()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qP(matching(denom,0.,0.,min(qf*.30,qu()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qn)return;
zM Zc(ans);
Zc.zX(min(qf,qu()+.14),16);
if(zp&&qh) zJ(min(qf,qu()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zI=!qh&&z3<75*n;
qE Qh=q6;
if(!qh&&z5.qi<qj-qj/200){
for(int q5=0;q5<4&&qu()<qf*.13;++q5){
qE qc=bundles(q5<2?q6:ans,.02+q5*.019,q5%2);
if(eval(qc).qi>qj)continue;
zM zv(qc);
qP(qc);
zv.zX(min(qf,qu()+.023),5);
zC(ans,zv.qG,q5%2,min(qf,qu()+.012));
}
}
double QY=qa.qY();
int zK=0;
for(int qo=0;qu()<qf;++qo){
if(qa.qY()>QY+1e-8){QY=qa.qY();zK=0;}
else ++zK;
if(zK>=5&&qu()>.94&&(n<=68||z3<=9*n))break;
bool qW=!zp&&z5.qi>=qj-qj/200;
if(zI&&!qW&&qu()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qE zv=Qp(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qu()+.50),true);
if(eval(zv).qi<=qj){
zM tune(zv);
tune.zX(min(qf,qu()+.03),5);
}
}
if(!qh&&qu()<qf){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qu()+(qW?.25:.12)));
}
if(qW&&!qh&&qu()<qf){
int qB=qo%3==0?14:qo%3==1?21:10;
int qy=min(520,106000/n);
Qp(qo%3==0?q6:ans,qB,qy,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qu()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qu()+.035);
for(int k=0;k<3&&qu()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zp&&qh&&qo) zJ(min(qf,qu()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qW||qh||qo>4)){
qE qt=(!qW&&!qh)?
bundles(q6,.1,zo(2)):qV(q6,zo(2),.6+z2()*2.);
Sol v=eval(qt);
if(v.qi<=qj){
qP(qt);
qc=move(qt);
} else if(qW) qc=q6;
}
if(qo&&qh&&qo%3==1){
qE qt=matching(max(1,Q+qa.qe.qp),zp?0.:5.,.02*z2(),min(qf,qu()+.12));
if(eval(qt).qi<=qj){
qP(qt);
qc=move(qt);
}
}
zM work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zp&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qh) slice*=.45;
if(zI&&!qW) slice*=.68;
double reserve=qh?0.:.10;
Zb(work,min(qf-reserve,qu()+slice),qo);
if(!qh&&qu()<qf){
double qb=min(qf,qu()+.050);
zC(ans,work.qG,qo&1,qb);
zC(ans,Qh,!(qo&1),qb);
zC(ans,old,qo&1,qb);
Qh=work.qG;
}
if(qu()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.zX(min(qf,qu()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qi<=qj)Zg(zH-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
