#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zf = long long;
using qD = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qv = 501;
constexpr zf INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zH = 4.30;
double qt(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zt(int count){ return (uint64_t(rng())*count)>>32; }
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
zf qV(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zf value=0;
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
int qp=0,zw=0;
Link operator+(Link b) const{ return{qp+b.qp,zw+b.zw}; }
Link operator-(Link b) const{ return{qp-b.qp,zw-b.zw}; }
};
struct zB{
zf zp=0,zP=0;
zB operator+(zB b) const{ return{zp+b.zp,zP+b.zP}; }
zB operator-(zB b) const{ return{zp-b.zp,zP-b.zP}; }
};
zf zQ(zB a,zB b){ return b.zp*a.zP-a.zp*b.zP; }
int n,Q,Lo[qv],Hi[qv];
zf qj,zi;
double zo;
zB zs[qv];
Link zq[qv][qv];
qD pre[qv],z1[qv],topo;
bitset<qv> q5[qv],succs[qv];
bool qh=true,zn=true;
struct Sol{
zf qi=INF;
Link qe;
double zc() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zo - qe.zw*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qj||qu.qi>qj)return qi<qu.qi;
return zc()>qu.zc()+1e-13;
}
};
Sol qa,z4;
qD ans,q8;
bool readProblem(){
n=zr.qV();
if(n<1||n>=qv)return false;
zf Q4=zr.qV();
qj=zr.qV();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qV(true);
zs[i]={zr.qV(),zr.qV()};
zi+=Q4*zs[i].zP+zr.qV()*zs[i].zp;
if(zQ(zs[i],zs[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qp=zr.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zw=zr.qV(true);
int m=zr.qV();
qh=(m==0);
while (m--){
int u=zr.qV()-1,v=zr.qV()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qV()-1;
Hi[u]=zr.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q5[u].count()));
for(int v:z1[u]){
q5[v]|=q5[u];
q5[v].set(u);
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
Sol eval(const qD& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
zf context=0;
bitset<qv> Qh;
int za=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zs[u].zP;
context+=zs[u].zp;
value.qe=value.qe+zq[za][u];
za=u;
}
return value;
}
void qR(const qD& qc){
Sol v=eval(qc);
if(v.qi<z4.qi){
z4=v;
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
vector<int> qJ(n),qw(n),q7(all+1);
vector<zf> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q7[qB]=q7[qB&(qB-1)]+zs[__builtin_ctz(qB)].zp;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qw[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q7[qB]*zs[u].zP);
}
}
qD zz;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qJ[u]&~qB)&&tail[qB]==tail[qd]+q7[qB]*zs[u].zP){
zz.push_back(u);
qB=qd;
break;
}
}
}
qR(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qU)->void{
if((++calls&4095)==0&&qt()>zH*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qR(zz);
return;
}
for(int s=qw[zz.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qd=z3|(1<<u);
zf qi=cur.qi+q7[z3]*zs[u].zP;
if(qJ[u]&~z3||qi+tail[qd]>qj)continue;
zz.push_back(u);
visit(visit,qd,{qi,cur.qe+zq[qU][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qD qX(const qD& hint,bool qg,double focus){
vector<int> Qb(n),rel(n),QE(n),qP(n),z6(n);
for(int k=0;k<n;++k){
int u=hint[k];
z6[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qb[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qb[u]];
qP[u]=(qg?z1[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QE[i];
QE[i]=i+1-zA;
}
qD result;
int za=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qb[u]>bound)continue;
Link zO=qg?zq[u][za]:zq[za][u];
double bid=-double(z6[u])/n;
if(focus>0)
bid+=focus*(n*(zO.qp/qm-rho*zO.zw)+.04*z7());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z1[pick])) --qP[v];
for(int j=i+1;j<Qb[pick];++j) --QE[j];
result.push_back(pick);
za=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qD cover(bool qg=false){
qD qs(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qg?pre[u]:z1[u])) if(Qa[v]!=qy){
Qa[v]=qy;
if(qs[v]<0||self(self,qs[v],qy)){
qs[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qs;
}
qD contract(qD qs,bool qg,bool& unique){
vector<zB> size(zs,zs+n);
vector<qD> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qD qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zf zy=u<0?0:zQ(size[u],size[v]);
if(u<0||(qg?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qW:q9[qs[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qp(const qD& a,const qD& b,double zl,int Qt){
if(a.empty()||b.empty()||qt()>=zl)return;
const qD* zh[2]={&a,&b};
int QR[qv],where[qv],qJ[qv]={};
int count[2]={int(a.size()),int(b.size())};
zf zp[2][qv]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zh[s])[j];
QR[u]=s;
where[u]=j;
zp[s][j+1]=zp[s][j]+zs[u].zp;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zf qI; int u,to; };
struct Cell{
zf low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zA);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zL=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zh[s])[index],to=at+(s?1:stride);
if(zL<Lo[u]||zL>Hi[u]||qJ[u]>zL-index||grid[to].low==INF)continue;
zf qr=zs[u].zP*(zp[0][i]+zp[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zf Qu=qj-zi-grid[0].low;
qD qc;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qu<0)return;
vector<array<double,2>> value(zA);
double zG=1,low=1,high=0;
for(int it=0;it<Qt&&qt()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zO=[&](int u,int v){ return zq[u][v].qp/qm-zq[u][v].zw*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qP ? -1e100:0.;
for(int h=0;h<zd.qP;++h)
future=max(future,zO(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-zG*x.qI*zo;
}
}
int za=n;
zf qM=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zO(za,cell.move[1].u)>value[at][0]+zO(za,cell.move[0].u);
if(cell.move[k].qI>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qI;
za=x.u;
qc.push_back(za);
at=x.to;
}
qR(qc);
if(constrained) low=zG;
else if(zG>1) high=zG;
else if(Q+qa.qe.qp==qm)break;
else continue;
zG=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qD zm,const qD& qd){
int a[3][qv],l[3]={},id[qv],at[qv],need[qv][3]={};
zf sum[3][qv]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zm[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zs[u].zp;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zP=1;
for(int pass=0;pass<9&&qt()<zH*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qt()>zH*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zf t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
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
qk-=(t-zs[u].zp)*zs[u].zP*zo*zP;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qD q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qR(q);
if(r.qi>qj){zP*=10;continue;}
if(zP>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qK[2][qv],QW=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double za){
double QY[2][qv]={};
for(int h=0;h<Qt&&qt()<za;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qw;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qK,QY,sizeof QY);
}
void braid(qD zm,const qD& qd,int qz,double zP,double qb,bool rev,double Q2){
int m=zm.size();
if(m<2||m>96||qt()>=qb)return;
int nx[qv],id[qv],Qb[qv],Qn[qv],Qs[qv]={};
qD zh[96];
zB suf[qv];
for(int i=0;i<m;i++){
auto& l=zh[i];
for(int u=zm[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int za=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=za;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zB a=zs[u];if(rev)swap(a.zP,a.zp);
suf[u]=suf[za]+a;Qs[u]=Qs[za]+1;za=u;
}
}
static zf D[qv][qv],qI[qv][qv];
static double link[qv][qv];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zf zg=zi;
for(int i=0;i<m;i++)for(int u:zh[i]){
zg+=(suf[u].zp-suf[nx[u]].zp)*suf[nx[u]].zP;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q5[x])[y]||Qn[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zp-suf[nx[x]].zp)*suf[y].zP;
};
zf x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zg+=D[zh[i][0]][zh[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qp/qm-e.zw*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?q5[j][i]:q5[i][j])||Qn[i]+1>Qb[j]||Qn[j]>Qb[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qv][qv],Z[qv][qv],P[qv][qv];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zo*n*zP;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q5[p])[q]||Qn[p]+1>Qb[q]||Qn[q]>Qb[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qU,za;zf qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qU,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,zg};
for(int i=0;i<m;i++)first.Qy[i]=zh[i][0];
vector<State> qS(1,first),zR;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qz);
uint64_t QN[qv],qY=67438199;
for(int i=0;i<n;i++){qY^=qY<<13;qY^=qY>>7;qY^=qY<<17;QN[i]=qY;}
double Zd=zP*zo;
double bias[qv];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qt()>qb)return;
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
for(int v:(rev?z1[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zf c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.za][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.za][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qU,u,q.qr+c};
uint64_t key=p.key^QN[u];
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
t=qS[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qU,e->za});e->qU=hist.size()-1;
}
}
qS.swap(zR);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qD qc;
for(int k=e.qU;k>=0;k=hist[k].qU)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QH(){
qD ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qX(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qD qs=cover();
qD qd(n,-1),zm;
for(int u=0;u<n;++u){
if(qs[u]<0) zm.push_back(u);
else qd[qs[u]]=u;
}
if(zm.size()==1)return qa.qi<=qj;
if(zm.size()==3&&weave(zm,qd))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zm.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qt()<1.6;z++){
braid(zm,qd,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qD zh[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qd[u]) zh[s].push_back(u);
Qp(zh[0],zh[1],min(zH*.65,qt()+.25),22);
}
if(zn)return false;
qD z6(n);
for(int k=0;k<n;++k) z6[topo[k]]=k;
for(int mode=0;mode<14&&qt()<zH*.25;++mode){
bool back=mode%2;
qD forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z1[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z6[p]<z6[old]:z6[p]>z6[old])) old=p;
}
}
bool unique=false;
qD qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z6[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qX(qc,back,0));
qR(qX(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zs[x],zs[y])>0;});
qR(qX(ql,false,0));
qR(qX(ql,true,0));
return false;
}
bool Qm=false;
qD matching(double qm,double zP,double noise,double qb,const vector<qD>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qD& qd){
qD qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q4) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q4){
Link e=zq[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zw-e.qp/qm;
continue;
}
double w=rho*zq[u][v].zw-zq[u][v].qp/qm;
if(u<n&&v<n){
if(q5[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zP*max(0LL,-zQ(zs[u],zs[v]))*zo;
}
qr(u,v)=w+noise*z7()/n;
}
vector<int> zU(m,-1),qd(m,-1),qU(m);
vector<double> zj(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zv=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zE=-1;
double QJ=0;
while (u!=-1){
double zg=u==QG?0:QJ-qr(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zg+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qU[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zU[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zv+1e-12)return false;
QJ=qE[v];
done[v]=1;
zE=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qE[j]-QJ;
while (zE>=0){
u=qU[zE];
zU[zE]=u;
swap(qd[u],zE);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qt()>=qb)return{};
if(!augment(row))return{};
}
if(zn&&zP==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zq[qc[i-1]][qc[i]];
internal+=rho*e.zw-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qt()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z4.qi*zo;
if(Q1<=qa.zc()+1e-12)return;
vector<int> cycle;
bitset<qv> Qh;
for(int i=0;i<m;++i) if(!Qh[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qh[u];u=qd[u]){
Qh.set(u);
++size;
if(!locked[qd[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qR(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qt()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zv=qr(u,v)-zj[v]+Q1-qa.zc();
if(augment(u,zv)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zj=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q4&&leafBound<=qa.zc()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z5(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(z5[i]<0){
for(int j=i;z5[j]<0;j=qd[j]) z5[j]=zk;
++zk;
}
priority_queue<Join> Q3;
auto qO=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qd[u],y=qd[v];
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qt()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z5[u]==z5[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zI(double qb){
if(n<12)return;
vector<double> z6(n);
qD cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qt()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zt(min(n,120)));
int center=zt(n),pivot=ans[center];
auto zO=[&](int u,int v){return n*(zq[u][v].qp/qm-rho*zq[u][v].zw);};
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
bitset<qv> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qD> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qR(matching(qm,0.,0.,min(qb,qt()+.014),QO));
}
}
struct Node{
zf zp,zX;
int begin,end;
};
struct Edge{
int u,to;
zf qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.zc()+1e-11;
}
void qZ(vector<Node>& qT,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QL=[&](const qD& zz,zf=INF){
if(qN) qR(qD(zz.rbegin(),zz.rend()));
else qR(zz);
};
int end=qT.size()-1;
qT[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qF=qT[i];
int qR=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(qT[x.to].zX==INF)continue;
x.qI+=qT[x.to].zX;
qF.zX=min(qF.zX,x.qI);
qe[qR++]=x;
}
qF.end=qR;
for(int j=qF.begin;j<qF.end;++j) qe[j].qI-=qF.zX;
}
if(qT[0].zX>=INF)return;
const zf Qj=qj-zi-qT[0].zX;
qD qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qT[i].begin;
while (qe[e].qI) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qj);
if(Qj<0)return;
vector<zf> QF(qT.size(),INF);
QF[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qF=qT[i];
int begin=qF.begin;
qF.begin=z3;
if(QF[i]<=Qj) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zf qr=QF[i]+x.qI;
if(qr>Qj)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z3++]=x;
}
qF.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zf lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zD=[&](int u,int v){
if(qN) swap(u,v);
return zq[u][v].qp/qm-rho*zq[u][v].zw;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qt()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qt()>=qb)return;
const auto& qF=qT[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=qT[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zD(x.u,qe[p].u));
x.value=qk-lambda*zo*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zf zN=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qF=qT[i];
int Ql=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zD(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zN+=x.qI;
qp+=zD(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zf left=Qj;
qc.clear();
int za=n;
for(int i=0;i!=end;){
const Node& qF=qT[i];
int Ql=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zD(za,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qI;
za=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zo*(double(Qj)-qj-lambda*zN+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zN<=Qj&&(lambda==1||zN==Qj) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zN>Qj){
lo=lambda; lowGain=qp; lowCost=zN;
} else{
hi=lambda; highGain=qp; highCost=zN;
if(lambda==1||zN==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qt()>=qb||Qj==0||qm<=1)return;
const double q2=log(qm)-1.+Q/qm-(qj-Qj)*zo;
double zE=qa.zc()-q2;
struct Label{ double zD; zf money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qU,zf cash,double qL)->void{
if((++calls&2047)==0&&(qt()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qL>zE+1e-12){
QL(qc);
zE=qa.zc()-q2;
}
return;
}
pair<double,int> z8[64];
int count=0;
for(int p=qT[qF].begin;p<qT[qF].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zD(qU,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zo<=zE+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&z8[j-1].first<value){
z8[j]=z8[j-1];
--j;
}
z8[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=z8[k].second;
const Edge& x=qe[p];
zf rest=cash-x.qI;
double zF=qL+zD(qU,x.u)-x.qI*zo;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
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
void QA(double qb){
using Set=bitset<qv>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qz=0;
for(int u=0;u<n;++u) qz+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qz);
}
if(peak>32&&n>20){
qD qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qv];
uint64_t qY=913187;
for(int u=0;u<n;++u){
qY^=qY<<13;qY^=qY>>7;qY^=qY<<17;
hashes[u]=qY;
}
vector<Prefix> qS(1),zR;
vector<Node> qT(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int zg=0;
for(int k=0;k<n;++k){
qD qM;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QS=qT.size();
for(const auto& p:qS){
if((zg&255)==0&&(qt()>qb||qe.size()>680000||qT.size()>240000))return;
qT[zg].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.z3[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(q5[u]&~p.z3).any())continue;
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
qT.push_back({qT[zg].zp+zs[u].zp,INF,0,0});
}
qe.push_back({u,QS+table[h],qT[zg].zp*zs[u].zP,0});
}
qT[zg].end=int(qe.size());
++zg;
}
if(zR.empty())return;
qS.swap(zR);
}
if(qt()<qb&&qS.size()==1) qZ(qT,qe,qb,false,true);
}
struct zM{
int Q0,Q5,QK,end;
};
struct zK{
qD qH;
int zL[qv];
zB qG[qv];
Sol value;
double qx=0;
zf Qj;
explicit zK(qD zz):qH(move(zz)),value(eval(qH)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zL[u]=k;
qG[k+1]=qG[k]+zs[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q7(zM m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zL[v]>=b&&zL[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zL[v]>=b&&zL[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qH[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qH[k]])return false;
}
return true;
}
double test(zM m,double qn,Sol& q1,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zf Qe=0;
if(!zn){
zB left=qG[b]-qG[a],middle=qG[c]-qG[b],right=qG[d]-qG[c];
Qe=zQ(left,middle+right)+zQ(middle,right);
}
zf qi=value.qi+Qe;
if(qi>Qj)return qn;
int Qy=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zy=zq[Qy][u]+zq[y][tail]-zq[Qy][x]-zq[v][tail];
if(b==c) zy=zy+zq[v][x]-zq[y][u];
else{
int f=qH[b],l=qH[c-1];
zy=zy+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qe*zo+rho*zy.zw;
if(qi>qj||value.qi>qj)
charge+=qx*zo*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zg=Q+value.qe.qp;
double gainChange=0;
if(zy.qp){
if(zg>0&&zg+zy.qp>0){
double r=double(zy.qp)/zg;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zy.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
q1={qi,value.qe+zy};
return deltaScore;
}
void apply(zM m,Sol q1){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q1;
if(value.beats(qa)||value.qi<z4.qi) qR(qH);
}
void zY(double qb,int sweeps){
Qj=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qD anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qt()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zt(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qt()>=qb)return;
double qn=1e-13;
Sol q1;
zM qk{};
auto consider=[&](zM m){
Sol zF;
double d=test(m,qn,zF);
if(d>qn){
qn=d;
qk=m;
q1=zF;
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
apply(qk,q1);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qv],inE[qv];
void QQ(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qt()<1.14;
if(pr&&!zn&&qj>=z4.qi&&qj-z4.qi<=qj/82)
QW=clamp(.047*qj/(qj-z4.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qD s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zs[i],zs[j])>0;});
int loc[qv];
zB cum[qv];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zs[s[i]];}
static float ql[qv][qv];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zw-zq[i][j].qp/qm;
if(!zn){
zB p=zs[i]+zs[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zs[s[k]],p)>0) l=k+1;
else h=k;
}
zf d=zQ(zs[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zs[s[b]]);
if(loc[i]>loc[j])d+=zQ(zs[j],zs[i]);
z+=d*zo*.95*QW;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qt()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qK[0][i]+qK[1][j]);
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
zM propose(const zK& qc){
int i=zt(n),j=0;
unsigned kind=zt(16);
if(kind<8){
int u=qc.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z6=min(zt(wanted.size()),zt(wanted.size()));
j=qc.zL[wanted[z6]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zt(kind>=6?min(33,n):7);
if(zt(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zt(n);
else{
int qC=min(n,kind<11?13:49);
j=i+zt(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z2=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zt(min(z2/2,8));
int right=zt(2)?left:1+zt(min(z2-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zt(min(z2-1,12));
int k=zt(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zK& r,double temp){
int i=zt(n);
int len=1;
if(zt(3)) len+=zt(min(n-i,zt(3)?4:14));
int e=i+len;
const qD& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zL[p]<i) lo=max(lo,r.zL[p]+1);
for(int s:z1[u]) if(r.zL[s]>=e) hi=min(hi,r.zL[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zO=[&](int a,int b){
return zq[a][b].qp*slope-zq[a][b].zw*rho;
};
auto insert=[&](int a,int b){
return zO(a,x)+zO(y,b)-zO(a,b);
};
zB load=r.qG[e]-r.qG[i];
double zb[qv];
zf spare=r.Qj-r.value.qi;
zb[i]=insert(r.at(i-1),r.at(e));
double qk=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zf qr=zQ(r.qG[i]-r.qG[j],load);
zb[j]=qr<=spare?insert(r.at(j-1),u)-qr*zo:-1e80;
qk=max(qk,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zf qr=zQ(load,r.qG[j+len]-r.qG[e]);
zb[j]=qr<=spare?insert(u,r.at(j+len))-qr*zo:-1e80;
qk=max(qk,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qk) sum+=exp((zb[j]-qk)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z7()*sum)-zb;
if(j==i||j>hi)return;
zM m=j<i?zM{j,i,i,e}:zM{i,e,e,j+len};
Sol q1;
if(r.test(m,-1e50,q1,true)>-1e50) r.apply(m,q1);
}
void zC(qD a,qD b,bool qg,double qb){
if(a==b||qt()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qv],ib[qv];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> qT;
vector<Edge> qe;
qT.reserve(12*n);
qe.reserve(20*n);
qT.push_back({0,INF,0,0});
int index[qv]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qt()>=qb)return;
int q2=qT.size();
qd.clear();
for(auto Q6:qS){
int x=Q6.x,y=Q6.y;
qT[at].begin=int(qe.size());
auto extend=[&](int u){
int zL=qg?n-1-k:k;
if(zL<Lo[u]||zL>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zB q6=zs[u];
if(qg) swap(q6.zp,q6.zP);
if(index[i]<q2){
index[i]=int(qT.size());
qT.push_back({qT[at].zp+q6.zp,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qT[at].zp*q6.zP,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qT[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
qZ(qT,qe,qb,qg);
}
void bridge(zK& r,double temp){
int k=zt(n),u=r.qH[k];
bool qg=zt(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zt(adj.size()),zt(adj.size()))],j=r.zL[v];
if(qg) swap(k,j);
if(j==k+1)return;
zM qk{};
Sol pick;
double zH=temp*log(z7());
auto qO=[&](zM m){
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
void Za(zK& qW,double qb,int qo){
double begin=qt();
if(qb<=begin)return;
bool q0=!zn&&z4.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zn&&qh) heat*=.48;
if(!zn&&qh&&!qo) heat=.094/n;
if(!q0&&!zn&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qD checkpoint=qW.qH;
qW.Qj=q0&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qt()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((q0||zn?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!q0){
qD qa=ans;
zC(qa,qW.qH,qo&1,min(qb,qt()+.006));
zC(checkpoint,qW.qH,!(qo&1),min(qb,qt()+.006));
checkpoint=qW.qH;
nextJoin+=.16;
}
qW.qx=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zK(ans);
if(t>.83) qW.Qj=qj;
if(!q0&&!zn){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qW,temp*.92);
}
for(int q6=0,zA=q0||zn?1024:448;q6<zA;++q6){
zM move=propose(qW);
if(!move.end)continue;
Sol q1;
double zv=temp*log(z7());
if(qW.test(move,zv,q1)>zv) qW.apply(move,q1);
}
}
}
qD Qo(qD ref,int qC,int qz,bool qN,double zP,
double bias,double qb,bool zT=false){
using zJ=uint64_t;
if(qt()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qv],rel[qv],Qb[qv];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qN?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qC,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zq[v][u]:zq[u][v];
return n*(e.qp/qm-rho*e.zw);
};
double row[qv]={},col[qv]={};
for(int q6=0;q6<4&&bias>0;++q6){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q6&1)?b:a,v=(q6&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
(qN?q5[v][u]:q5[u][v]))continue;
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
struct Ze{int u,ze;};
struct End{double qL;int u,ze;};
struct Group{zJ qB;End qk,qu;};
vector<Ze> history;
history.reserve(2*qz*n);
vector<Group> qA,qd;
const End empty{-1e80,n,-1};
qA.push_back({(zJ(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qC+8)) size*=2;
vector<int> QZ(size,-1),qy(size,-1);
vector<zJ> keys(size);
qd.reserve(qz*(qC+2));
vector<Node> qT;
vector<Edge> qe;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zV;
int Qc=0;
if(zT){
qT.reserve(n*qz+1);
qT.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qC+2));
zV.resize(qz*(qC+2)+1);
}
const double Zd=(qN?-1.:1.)*n*zP*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qt()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zJ need[64]={},zl[64]={},released=0;
zJ full=(zJ(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zJ(1)<<p;
zl[max(0,Qb[u]-k)]|=zJ(1)<<p;
for(int a:(qN?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zJ(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qA){
zJ z0=full&~g.qB;
zJ qw=z0&released;
if(!(g.qB&1)) qw&=1;
for(int d=0;d<qC&&qw;++d){
zJ Qk=z0&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qw&=Qk;break;}
}
if(!qw)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qu.u*(n+1)];
zB crossed;
while (qw){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zJ bit=zJ(1)<<p;
z0^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qL+a[u],t=g.qu.qL+b[u];
double value=max(s,t)-Zd*zQ(crossed,zs[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.ze:g.qu.ze};
zJ zd=(g.qB|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[QZ[h]].qB!=zd) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zd;
QZ[h]=int(qd.size());
qd.push_back({zd,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qL>e.qk.qL){e.qu=e.qk;e.qk=end;}
else if(end.qL>e.qu.qL) e.qu=end;
}
if(zT) list.push_back({Qc+int(&g-qA.data()),u,QZ[h]});
}
}
crossed=crossed+zs[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zT){
zJ Qd=(zJ(1)<<qC)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qB==Qd){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zT){
int q2=qT.size();
qT.resize(q2+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zJ key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zV[QZ[h]]=q2+i;
}
int it=0;
for(int j=Qc;j<q2;++j){
Node& qF=qT[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zd];
if(to<0)continue;
int u=x.u;
zB q6=zs[u];
if(qN) swap(q6.zp,q6.zP);
qT[to].zp=qF.zp+q6.zp;
qe.push_back({u,to,qF.zp*q6.zP,0});
}
qF.end=qe.size();
}
Qc=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.ze});
e.ze=int(history.size())-1;
};
save(g.qk);
if(g.qu.qL>-1e75) save(g.qu);
}
qA.swap(qd);
}
qD qc;
for(int i=qA[0].qk.ze;i>=0;i=history[i].ze) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qR(qc);
if(zT&&qt()<qb) qZ(qT,qe,qb,qN);
return qc;
}
void bandSearch(qD zg,int w,double qb){
if(qt()>=qb||zg.empty())return;
vector<Node> qT;
vector<Edge> qe;
qT.reserve(65536);
qe.reserve(230000);
qT.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qv],qJ[qv];
for(int k=0;k<n;++k) where[zg[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qt()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zg[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qJ[j-left]=qB;
}
int nextLayer=qT.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zg[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qT[id].begin=qe.size();
zf zp=qT[id].zp;
unsigned q3=(qB&1)?qw&~qB:qw&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qJ[j]&~qB)continue;
int u=zg[left+j],zd=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=qT.size();
qT.push_back({zp+zs[u].zp,INF,0,0});
qd.push_back(zd);
}
qe.push_back({u,lookup[zd],zp*zs[u].zP,0});
}
qT[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
qZ(qT,qe,qb);
}
void remix(const qD& qc,double qb,int Qt){
qD zh[2];
int run=1+zt(6),QR=0;
for(int u:qc){
if(!zt(run)) QR^=1;
zh[QR].push_back(u);
}
Qp(zh[0],zh[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qt()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qT=back?pre:z1;
for(int u:topo){
auto& qe=qT[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zt(i+1)]);
}
qD qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qX(qc,back,0));
}
for(int it=0;qa.qi>qj&&qt()<qb;++it){
if(!q8.empty()){
zK work(q8);
work.zY(min(qb,qt()+.08),12);
if(qa.qi>qj) bandSearch(q8,4,qb);
if(qa.qi>qj&&qt()<qb)
Qo(q8,14+it%3*5,160,it%2,1e11,0.,min(qb,qt()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qt()<qb;++t) remix(q8,qb,0);
}
if(qa.qi<=qj)return;
qD qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z1[u]:pre[u];
if(!q3.empty()) qs[u]=q3[zt(q3.size())];
}
qD qc=contract(qs,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qD q1=qX(qc,dir,0);
qR(q1);
if(qa.qi<=qj)return;
if(!q1.empty()&&qt()<qb){
zK repair(q1);
repair.zY(min(qb,qt()+.04),8);
}
}
}
}
qD bundles(const qD& Qd,double jitter,bool inverse){
struct Block{
qD qc;
int rel,Qb;
double center;
bitset<qv> in,qU,qd;
};
vector<Block> q9(n);
int zU[qv],Qq[qv];
for(int k=0;k<n;++k){
int u=Qd[k];
zU[u]=u;
Qq[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qU=q5[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zq[u][v].qp/max(1.,Q+88000.*(n-1))-zq[u][v].zw*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qL=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zy=qL-.5*(row+col);
double zG=zy+.27*qL+jitter*(z7()-.5);
zG-=.12*abs(Qq[u]-Qq[v])/n;
if(zG>.034) bids.emplace_back(-zG,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qU&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qU|y.qU)&~all;
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qU=pre;x.qd=z1;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qb+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qD hint;
for(auto [t,a]:sorted){
auto& qc=q9[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qX(hint,inverse,0);
}
void lattice(vector<qD>& routes,double qb){
if(routes.size()<4||qt()>=qb)return;
using Set=bitset<qv>;
struct Prefix{Set s;uint64_t key;zf zp;};
int m=routes.size();
uint64_t hashes[qv],qY=7125583989;
for(int j=0;j<n;j++){qY^=qY<<13;qY^=qY>>7;qY^=qY<<17;hashes[j]=qY;}
vector<vector<Set>> qG(m,vector<Set>(n+1));
for(int i=0;i<m;i++)for(int k=0;k<n;k++){
qG[i][k+1]=qG[i][k];
qG[i][k+1].set(routes[i][k]);
}
vector<vector<Prefix>> layers(n+1);
vector<int> where(1<<18,-1);
auto store=[&](Set x){
int k=x.count();
uint64_t key=std::hash<Set>()(x);int h=key&262143;
auto &v=layers[k];
while(where[h]>=0){
int q=where[h];
if((q>>16)==k&&v[q&65535].s==x)return;
h=(h+1)&262143;
}
if(v.size()>=310)return;
where[h]=(k<<16)+v.size();
v.push_back({x,0,0});
};
for(int k=0;k<=n;k++)for(int i=0;i<m;i++)store(qG[i][k]);
for(int a=0;a<m&&qt()<qb;a++)for(int b=0;b<a;b++){
for(int k=1;k<n;k++){
for(int j=max(1,k-7);j<=min(n-1,k+7);j+=2){
Set x=qG[a][k]&qG[b][j],y=qG[a][k]|qG[b][j];
store(x);store(y);
if(k==j+1||k==j-1){
for(int c=0;c<m;c++)if(c!=a&&c!=b){
store(x|(y&qG[c][k]));
store(x|qG[c][max(0,k-3)]);
store(y&qG[c][min(n,k+3)]);
}
}
}
}
}
if(layers[n].empty()||layers[0].empty()||qt()>qb)return;
vector<Node> qT;
vector<Edge> qe;
int offsets[qv];
for(int k=0;k<=n;k++){
offsets[k]=qT.size();
for(auto &x:layers[k]){
for(int j=x.s._Find_first();j<n;j=x.s._Find_next(j)){
x.zp+=zs[j].zp;x.key^=hashes[j];
}
qT.push_back({x.zp,INF,0,0});
}
}
int lookup[1024];
for(int k=0;k<n;k++){
if((k&7)==0&&qt()>=qb)return;
auto &v=layers[k+1];
fill_n(lookup,1024,-1);
Set all;
for(int i=0;i<(int)v.size();i++){
all|=v[i].s;
int h=v[i].key&1023;
while(lookup[h]>=0)h=(h+1)&1023;
lookup[h]=i;
}
for(int i=0;i<int(layers[k].size());i++){
auto &x=layers[k][i];
auto &w=qT[offsets[k]+i];
w.begin=qe.size();
Set bits=all&~x.s;
for(int j=bits._Find_first();j<n;j=bits._Find_next(j)){
if(Lo[j]>k||Hi[j]<k)continue;
uint64_t key=x.key^hashes[j];
int h=key&1023;
while(lookup[h]>=0){
int q=lookup[h];
if(v[q].key==key&&v[q].s[j]&&(x.s&v[q].s)==x.s){
qe.push_back({j,offsets[k+1]+q,w.zp*zs[j].zP,0});
break;
}
h=(h+1)&1023;
}
}
w.end=qe.size();
}
}
if(qt()<qb)qZ(qT,qe,qb);
}
void Zf(double stop,double heat){
vector<qD> routes{ans};
if(n<6||qt()>=stop)return;
double begin=qt();
int tries=0;
static int ban[qv][qv];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qv]={},in[qv]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qp*denom-z.zw*rho;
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
int Qh[qv]={},Zc=0;
qD qA=ans;
double qU=qa.zc();
static float qr[qv][qv];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qv][qv];
vector<pair<int,int>> touched;
auto zA=[&](const qD& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qA[k-1],v=qA[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q7=6;
zK QD(ans);
double QB=0;
while(qt()<stop){
double rent=0;
if(QW>1){
qU=QD.value.zc()-QB;
rent=(QW-1)*zo*clamp(6.2*(stop-qt())/(stop-begin)-.54,0.,1.);
}
zK r=QD;
double zZ=QB,z9=0;
qD branch;
double zS=-1e90;
double zx=qa.zc();
++tries;++qy;
if(tries%127==31){
if(routes.size()>=8){
routes[0]=ans;
lattice(routes,min(stop,qt()+.054));
routes.erase(routes.begin()+1,routes.begin()+5);
}
routes.push_back(qA);
}
int op=0;
double ticket=z7()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zt(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zt(2);
double zu=qm*(.3+z7())*(1.25-.82*(qt()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zt(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zL[list[zt(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zt(n+1-l);
if(zt(2))cut+=l;
}
for(int z=op==1?2+zt(14):0;z>0;--z){
int k=1+zt(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qx=3;
if(QW>1||(!narrow&&zt(8))){
struct Q9{
zK r;
int Qk;
double qx;
};
struct Pick{
zM m;Sol v;
int qd,who,u,vv;
double qL,tax;
};
vector<Q9> qS,QC;
qS.reserve(10);QC.reserve(10);
qS.push_back({QD,cut,QB});
double QV=.81+.14*z7();
int Qi=4+zt(4);
static int Qa[qv][qv];
for(int z=0;z<min(Qv,17)&&qt()<stop;z++){
Pick top[10];int num=0;
double qn=qU-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qF=qS[j];auto& p=qF.r;
int k=qF.Qk;
Qa[p.at(k-1)][p.at(k)]=qy;
double zg=p.value.zc()-qF.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qy)return;
zf Qe=mode==0?0:zQ(p.qG[b]-p.qG[a],p.qG[d]-p.qG[b]);
if(mode&&p.value.qi+Qe>qj)return;
double q=zg+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qe*zo;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qe-QD.value.qi);
if(val+.3*zu<=qn)return;
val+=.3*zu*z7();
if(val<=qn)return;
int zL=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zL=r;break;}
if(zL<num&&val<=top[zL].qL)return;
zM mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qe,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qx+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zL==num)num=min(num+1,Qi);
while(zL&&top[zL-1].qL<val){top[zL]=top[zL-1];zL--;}
top[zL]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qL;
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
if(k)for(int v:outE[p.qH[k-1]]){
add(p.zL[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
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
for(int u:outE[p.qH[k-1]]){
int i=p.zL[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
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
if(zn)enumerate(integral_constant<int,0>{});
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
double qL=p.v.zc()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qL>max(zS,qU-.16/n)){zS=qL;branch=row.qH;z9=p.tax;}
}
if(qa.zc()>zx+1e-12)break;
qS.swap(QC);
}
}else
for(int t=0;t<Qv&&qt()<stop;t++){
zM qk{};
Sol q1;
double high=-1e9,zv=-(t?.62:.48)/n;
int qd=-1;
double ze=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zM QT{};
double bias=.019/n;
auto qO=[&](zM m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qH[b]]+qr[r.qH[c-1]][x]-qr[y][r.qH[b]]-qr[r.qH[c-1]][u];
zB X=r.qG[b]-r.qG[a],Y=r.qG[c]-r.qG[b],Z=r.qG[d]-r.qG[c];
zf dc=zQ(X,Y+Z)+zQ(Y,Z);
zf qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qp=zy-zo*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zv)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qy)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qy||ban[r.qH[c-1]][x]==qy)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zu*z7();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>ze){
third=qu;qu=ze;ze=ql;QT=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zt(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zc)return;
Qh[i]=Zc;ze=qu=third=-1e9;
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
if(ze>-1e8){
double merit=ze+min(bias,.23*(ze-qu+(close?0:ze-third)));
if(merit>high){
high=merit;qk=QT;q1=ins;qd=send;
zv=max(zv,high-bias-floorGap*credit-zu);
}
}
};
++Zc;
int rad=narrow?17:close?7:zt(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zL[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zL[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qq[r.at(k-1)][r.at(k)];};
zZ-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,q1);
zZ+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.zc()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.zc()-zZ>zS&&r.value.zc()-zZ>qU-.175/n){
zS=r.value.zc()-zZ;z9=zZ;branch=r.qH;
}
if(r.value.zc()<zx-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zC(ans,r.qH,zt(2),stop);
bool win=qa.zc()>zx+1e-12;
if(win){zW=0;q7=max(6,q7-2);}
else if(++zW%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qU?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qA=ans;QD=zK(ans);QB=zA(ans);qU=qa.zc()-QB;
}else if(zS+z9>zx-.86/n&&zS>qU+drift*log(z7())){
qA=move(branch);qU=zS;QB=z9;QD=zK(qA);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zt(n-1),u=qA[j-1],v=qA[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QB=zA(qA);qU=QD.value.zc()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zH-.015;
double qf=min(hard,max(qt()+.75,zH*.35));
if(!qh) QA(min(hard*.2,qt()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zn))qf=min(qf,qt()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qt()>=qf)return;
QQ();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qm&&qt()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qf*.30,qt()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zK Zb(ans);
Zb.zY(min(qf,qt()+.14),16);
if(zn&&qh) zI(min(qf,qt()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zS=!qh&&z2<75*n;
qD Qg=q8;
if(!qh&&z4.qi<qj-qj/200){
for(int q6=0;q6<4&&qt()<qf*.13;++q6){
qD qc=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qc).qi>qj)continue;
zK qY(qc);
qR(qc);
qY.zY(min(qf,qt()+.023),5);
zC(ans,qY.qH,q6%2,min(qf,qt()+.012));
}
}
double QX=qa.zc();
int zW=0;
for(int qo=0;qt()<qf;++qo){
if(qa.zc()>QX+1e-8){QX=qa.zc();zW=0;}
else ++zW;
if(zW>=5&&qt()>.94&&(n<=68||z2<=9*n))break;
bool q0=!zn&&z4.qi>=qj-qj/200;
if(zS&&!q0&&qt()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qD qY=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qt()+.50),true);
if(eval(qY).qi<=qj){
zK tune(qY);
tune.zY(min(qf,qt()+.03),5);
}
}
if(!qh&&qt()<qf){
int w=q0?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qt()+(q0?.25:.12)));
}
if(q0&&!qh&&qt()<qf){
int qC=qo%3==0?14:qo%3==1?21:10;
int qz=min(520,106000/n);
Qo(qo%3==0?q8:ans,qC,qz,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qt()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qt()+.035);
for(int k=0;k<3&&qt()<qb;++k) remix(ans,qb,q0?10:2);
}
if(zn&&qh&&qo) zI(min(qf,qt()+.15));
qD old=ans;
qD qc=ans;
if(qo%4==2&&(q0||qh||qo>4)){
qD qu=(!q0&&!qh)?
bundles(q8,.1,zt(2)):qX(q8,zt(2),.6+z7()*2.);
Sol v=eval(qu);
if(v.qi<=qj){
qR(qu);
qc=move(qu);
} else if(q0) qc=q8;
}
if(qo&&qh&&qo%3==1){
qD qu=matching(max(1,Q+qa.qe.qp),zn?0.:5.,.02*z7(),min(qf,qt()+.12));
if(eval(qu).qi<=qj){
qR(qu);
qc=move(qu);
}
}
zK work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!q0) slice*=.62;
if(q0) slice*=.83;
if(q0&&!qh) slice*=.45;
if(zS&&!q0) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qt()+slice),qo);
if(!qh&&qt()<qf){
double qb=min(qf,qt()+.050);
zC(ans,work.qH,qo&1,qb);
zC(ans,Qg,!(qo&1),qb);
zC(ans,old,qo&1,qb);
Qg=work.qH;
}
if(qt()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zK polish(ans);
polish.zY(min(qf,qt()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zf(zH-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
