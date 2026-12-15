#include <bits/stdc++.h>
using namespace std;
namespace routing{
using ze = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qx = 501;
constexpr ze INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zJ = 4.30;
double qu(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zr(int count){ return (uint64_t(rng())*count)>>32; }
double zF(){ return (rng()+0.5)/4294967296.; }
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
ze qU(bool QM=false){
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
} zq;
struct Link{
int qn=0,zt=0;
Link operator+(Link b) const{ return{qn+b.qn,zt+b.zt}; }
Link operator-(Link b) const{ return{qn-b.qn,zt-b.zt}; }
};
struct zC{
ze zB=0,z2=0;
zC operator+(zC b) const{ return{zB+b.zB,z2+b.z2}; }
zC operator-(zC b) const{ return{zB-b.zB,z2-b.z2}; }
};
ze zS(zC a,zC b){ return b.zB*a.z2-a.zB*b.z2; }
int n,Q,Lo[qx],Hi[qx];
ze qj,zi;
double zo;
zC zv[qx];
Link zp[qx][qx];
qF pre[qx],zX[qx],topo;
bitset<qx> q5[qx],succs[qx];
bool qh=true,zn=true;
struct Sol{
ze qi=INF;
Link qe;
double zb() const{
return log(max(1e-100,double(Q+qe.qn))) - qi*zo - qe.zt*rho;
}
bool beats(const Sol& qt) const{
if(qi==INF)return false;
if(qi>qj||qt.qi>qj)return qi<qt.qi;
return zb()>qt.zb()+1e-13;
}
};
Sol qa,z7;
qF ans,q7;
bool readProblem(){
n=zq.qU();
if(n<1||n>=qx)return false;
ze Q5=zq.qU();
qj=zq.qU();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qU(true);
zv[i]={zq.qU(),zq.qU()};
zi+=Q5*zv[i].z2+zq.qU()*zv[i].zB;
if(zS(zv[i],zv[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qn=zq.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zt=zq.qU(true);
int m=zq.qU();
qh=(m==0);
while (m--){
int u=zq.qU()-1,v=zq.qU()-1;
zX[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qU()-1;
Hi[u]=zq.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q5[u].count()));
for(int v:zX[u]){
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
Sol eval(const qF& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
ze context=0;
bitset<qx> Qk;
int qS=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qk[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qk[v])return{};
Qk.set(u);
value.qi+=context*zv[u].z2;
context+=zv[u].zB;
value.qe=value.qe+zp[qS][u];
qS=u;
}
return value;
}
void qR(const qF& qc){
Sol v=eval(qc);
if(v.qi<z7.qi){
z7=v;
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
vector<int> qJ(n),qv(n),q6(all+1);
vector<ze> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q6[qA]=q6[qA&(qA-1)]+zv[__builtin_ctz(qA)].zB;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qv[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q6[qA]*zv[u].z2);
}
}
qF zz;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qJ[u]&~qA)&&tail[qA]==tail[qd]+q6[qA]*zv[u].z2){
zz.push_back(u);
qA=qd;
break;
}
}
}
qR(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z6,Sol cur,int qT)->void{
if((++calls&4095)==0&&qu()>zJ*.55) done=false;
if(!done)return;
if(z6==all){
if(cur.beats(qa)) qR(zz);
return;
}
for(int s=qv[zz.size()]&~z6;s;s&=s-1){
int u=__builtin_ctz(s),qd=z6|(1<<u);
ze qi=cur.qi+q6[z6]*zv[u].z2;
if(qJ[u]&~z6||qi+tail[qd]>qj)continue;
zz.push_back(u);
visit(visit,qd,{qi,cur.qe+zp[qT][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qF qW(const qF& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QE(n),qP(n),Qa(n);
for(int k=0;k<n;++k){
int u=hint[k];
Qa[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qP[u]=(qg?zX[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QE[i];
QE[i]=i+1-zA;
}
qF result;
int qS=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qc[u]>bound)continue;
Link zR=qg?zp[u][qS]:zp[qS][u];
double bid=-double(Qa[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qn/qm-rho*zR.zt)+.04*zF());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:zX[pick])) --qP[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
qS=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qg=false){
qF qs(n,-1),Qf(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qg?pre[u]:zX[u])) if(Qf[v]!=qy){
Qf[v]=qy;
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
qF contract(qF qs,bool qg,bool& unique){
vector<zC> size(zv,zv+n);
vector<qF> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qF qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
ze zx=u<0?0:zS(size[u],size[v]);
if(u<0||(qg?zx>0:zx<0)){
u=v;
tie=false;
} else if(!zx) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qV:q8[qs[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qV.begin(),qV.end());
return qV;
}
void Qq(const qF& a,const qF& b,double zl,int Qt){
if(a.empty()||b.empty()||qu()>=zl)return;
const qF* q9[2]={&a,&b};
int QR[qx],where[qx],qJ[qx]={};
int count[2]={int(a.size()),int(b.size())};
ze zB[2][qx]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*q9[s])[j];
QR[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zv[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ ze qD; int u,to; };
struct Cell{
ze low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zA);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zN=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*q9[s])[index],to=at+(s?1:stride);
if(zN<Lo[u]||zN>Hi[u]||qJ[u]>zN-index||grid[to].low==INF)continue;
ze qr=zv[u].z2*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qD-=state.low;
}
}
if(grid[0].low==INF)return;
ze Qu=qj-zi-grid[0].low;
qF qc;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qD!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qu<0)return;
vector<array<double,2>> value(zA);
double zI=1,low=1,high=0;
for(int it=0;it<Qt&&qu()<zl;++it){
double qm=max(1,Q+qa.qe.qn);
auto zR=[&](int u,int v){ return zp[u][v].qn/qm-zp[u][v].zt*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qP ? -1e100:0.;
for(int h=0;h<zc.qP;++h)
future=max(future,zR(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qD*zo;
}
}
int qS=n;
ze qM=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zR(qS,cell.move[1].u)>value[at][0]+zR(qS,cell.move[0].u);
if(cell.move[k].qD>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qD;
qS=x.u;
qc.push_back(qS);
at=x.to;
}
qR(qc);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qn==qm)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zm,const qF& qd){
int a[3][qx],l[3]={},id[qx],at[qx],need[qx][3]={};
ze sum[3][qx]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zm[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zv[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z2=1;
for(int pass=0;pass<9&&qu()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qu()>zJ*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
ze t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qn/qm-e.zt*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zv[u].zB)*zv[u].z2*zo*z2;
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
Sol r=eval(q);qR(q);
if(r.qi>qj){z2*=10;continue;}
if(z2>1)return false;
if(qm==Q+r.qe.qn)return true;
qm=max(1,Q+r.qe.qn);
}
return false;
}
double qK[2][qx],QX=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double qS){
double QZ[2][qx]={};
for(int h=0;h<Qt&&qu()<qS;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qw;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qK,QZ,sizeof QZ);
}
void braid(qF zm,const qF& qd,int qz,double z2,double qb,bool rev,double Q3){
int m=zm.size();
if(m<2||m>96||qu()>=qb)return;
int nx[qx],id[qx],Qc[qx],Qi[qx],Qb[qx]={};
qF q9[96];
zC suf[qx];
for(int i=0;i<m;i++){
auto& l=q9[i];
for(int u=zm[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qS=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qS;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qi[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zv[u];if(rev)swap(a.z2,a.zB);
suf[u]=suf[qS]+a;Qb[u]=Qb[qS]+1;qS=u;
}
}
static ze D[qx][qx],qD[qx][qx];
static double link[qx][qx];
double qm=max(1,Q+max(qa.qe.qn,60000*(n-1)));
ze zf=zi;
for(int i=0;i<m;i++)for(int u:q9[i]){
zf+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].z2;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(q9[i].size())-1;a>=0;a--)for(int b=int(q9[j].size())-1;b>=0;b--){
int u=q9[i][a],v=q9[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q5[x])[y]||Qi[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].z2;
};
ze x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qD[u][v]=x-z;qD[v][u]=y-z;
}
zf+=D[q9[i][0]][q9[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qn/qm-e.zt*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?q5[j][i]:q5[i][j])||Qi[i]+1>Qc[j]||Qi[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qx][qx],Z[qx][qx],P[qx][qx];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qD[x][y]*zo*n*z2;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q5[p])[q]||Qi[p]+1>Qc[q]||Qi[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(q9[i].size())-1;a>=0;a--)for(int b=int(q9[j].size())-1;b>=0;b--){
int u=q9[i][a],v=q9[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,qS;ze qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Zc{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qy[i]=q9[i][0];
vector<State> qH(1,first),zT;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Zc> buf;buf.reserve(m*qz);
uint64_t QN[qx],zu=67438199;
for(int i=0;i<n;i++){zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;QN[i]=zu;}
double Q7=z2*zo;
double bias[qx];
for(int u=0;u<n;u++)bias[u]=log(Qb[u])*Q3/n;
if(efit&&qu()+.09<qb){
struct Sample{unsigned short a[25];int qS;};
vector<vector<Sample>> data(n);
static float estimated[qx][qx];
for(int i=0;i<=n;i++)fill_n(estimated[i],n+1,0.f);
double q1=min(qb,qu()+.069);
auto qX=[&](const Sample& h,int k,double noise,int &zP,bool training){
double value=-1e50;
zP=-1;
int zy=-1;
for(int i=0;i<m;i++)if(h.a[i]!=n&&Qc[h.a[i]]<=k){
if(zy!=-1||Qc[h.a[i]]<k)return value;
zy=i;
}
for(int i=0;i<m;i++){
int u=h.a[i];
if(u==n||Qi[u]>k||(zy>=0&&i!=zy))continue;
bool fail=false;
for(int v:(rev?zX[u]:pre[u]))if(Qb[h.a[id[v]]]>=Qb[v]){fail=true;break;}
if(fail)continue;
double QV=0;
ze Za=0;
for(int j=0;j<m;j++)if(i!=j){
int v=h.a[j];
if(qD[u][v]>=INF/2){fail=true;break;}
Za+=qD[u][v];
QV-=P[u][v];
}
if(fail)continue;
double qn=n*(link[h.qS][u]+bias[u]+QV-Q7*Za);
if(training)for(int j=0;j<m;j++)if(i!=j){
int v=h.a[j];
qn+=estimated[nx[u]][v]-estimated[u][v];
}
if(noise>0)qn+=noise*(zF()+zF()+zF());
if(qn>value)value=qn,zP=i;
}
return value;
};
for(int t=0;t<72&&qu()<q1;t++){
Sample h{};h.qS=n;
for(int i=0;i<m;i++)h.a[i]=q9[i][0];
double jitter=.025+.095*zF();
for(int k=0;k<n;k++){
int i;
qX(h,k,jitter,i,false);
if(i<0)break;
data[k].push_back(h);
h.qS=h.a[i];h.a[i]=nx[h.qS];
}
}
for(int it=0;it<3;it++)for(int k=n-1;k>=0&&qu()<q1;k--){
auto &qH=data[k];
if(qH.size()<5)continue;
double err[72],mean=0;
int t=0;
for(auto& h:qH){
int i;
double y=qX(h,k,0,i,true);
err[t++]=clamp(y,-1.,1.);
mean+=err[t-1];
}
mean/=t;
t=0;
for(auto &h:qH){
float z8=.37*clamp(err[t++]-mean,-.14,.14)/(m*(m-1)*.5);
for(int i=0;i<m;i++)if(h.a[i]!=n)for(int j=0;j<i;j++)if(h.a[j]!=n){
int x=h.a[i],y=h.a[j];
estimated[x][y]=estimated[y][x]=estimated[x][y]*.999f+z8;
}
}
}
for(int u=0;u<n;u++)for(int v=0;v<n;v++)if(id[u]!=id[v])
P[u][v]+=.83*(estimated[u][v]-estimated[nx[u]][v])/n;
}
for(int k=0;k<n;k++){
if(qu()>qb)return;
buf.clear();
for(int s=0;s<int(qH.size());s++){
const auto& p=qH[s];auto a=p.Qy;
int zy=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(zy!=-1||Qc[a[i]]<k){zy=-2;break;}
zy=i;
}
if(zy==-2)continue;
for(int i=zy<0?0:zy;i<(zy<0?m:zy+1);i++){
int u=a[i];if(u==n||Qi[u]>k)continue;
bool ok=true;
for(int v:(rev?zX[u]:pre[u]))if(Qb[a[id[v]]]>=Qb[v]){ok=false;break;}
if(!ok)continue;
ze c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qD[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.qS][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.qS][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Q7+bias[u]-hold,q.qT,u,q.qr+c};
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
zT.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zT[j];
t=qH[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->qS});e->qT=hist.size()-1;
}
}
qH.swap(zT);
}
for(auto e:{qH[0].top,qH[0].alt})if(e.val>-1e80){
qF qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QH(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qW(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qF qs=cover();
qF qd(n,-1),zm;
for(int u=0;u<n;++u){
if(qs[u]<0) zm.push_back(u);
else qd[qs[u]]=u;
}
if(zm.size()==1)return qa.qi<=qj;
if(zm.size()==3&&weave(zm,qd))return true;
int z5=0;
for(int u=0;u<n;u++)z5+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z5>60*n){
int m=zm.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qu()<1.6;z++){
braid(zm,qd,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qF q9[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qd[u]) q9[s].push_back(u);
Qq(q9[0],q9[1],min(zJ*.65,qu()+.25),22);
}
if(zn)return false;
qF Qa(n);
for(int k=0;k<n;++k) Qa[topo[k]]=k;
for(int mode=0;mode<14&&qu()<zJ*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?zX[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?Qa[p]<Qa[old]:Qa[p]>Qa[old])) old=p;
}
}
bool unique=false;
qF qc=contract(forest,back,unique);
for(int i=0;i<n;++i) Qa[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qW(qc,back,0));
qR(qW(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zS(zv[x],zv[y])>0;});
qR(qW(ql,false,0));
qR(qW(ql,true,0));
return false;
}
bool Qo=false;
qF matching(double qm,double z2,double noise,double qb,const vector<qF>& pieces={}){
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
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q4){
Link e=zp[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zt-e.qn/qm;
continue;
}
double w=rho*zp[u][v].zt-zp[u][v].qn/qm;
if(u<n&&v<n){
if(q5[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z2*max(0LL,-zS(zv[u],zv[v]))*zo;
}
qr(u,v)=w+noise*zF()/n;
}
vector<int> zW(m,-1),qd(m,-1),qT(m);
vector<double> zj(m),qC(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double q1=1e70)->bool{
fill(qC.begin(),qC.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zG=-1;
double QJ=0;
while (u!=-1){
double zf=u==QG?0:QJ-qr(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qC[j]){
qC[j]=d;
qT[j]=u;
}
if(v<0||qC[j]<qC[v]||(qC[j]==qC[v]&&zW[j]<0)) v=j;
}
if(v<0||qC[v]>1e60||qC[v]>q1+1e-12)return false;
QJ=qC[v];
done[v]=1;
zG=v;
u=zW[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qC[j]-QJ;
while (zG>=0){
u=qT[zG];
zW[zG]=u;
swap(qd[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qu()>=qb)return{};
if(!augment(row))return{};
}
if(zn&&z2==0&&noise==0&&qm==Q+qa.qe.qn){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zt-e.qn/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Zb=[&](auto&& dfs,int Qv)->void{
if(qu()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q2=log(qm)-1.+Q/qm-sum-z7.qi*zo;
if(Q2<=qa.zb()+1e-12)return;
vector<int> cycle;
bitset<qx> Qk;
for(int i=0;i<m;++i) if(!Qk[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qk[u];u=qd[u]){
Qk.set(u);
++size;
if(!locked[qd[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qR(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zW;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qu()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zW[v]=-1;
forbidden[u*m+v]=1;
double q1=qr(u,v)-zj[v]+Q2-qa.zb();
if(augment(u,q1)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zW=oldOwner;
zj=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Zb(Zb,0);
if(complete&&!q4&&leafBound<=qa.zb()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z9(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(z9[i]<0){
for(int j=i;z9[j]<0;j=qd[j]) z9[j]=zk;
++zk;
}
priority_queue<Join> Q4;
auto qO=[&](int u,int v){
if(z9[u]==z9[v])return;
int x=qd[u],y=qd[v];
Q4.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qu()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z9[u]==z9[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z9[v];
for(int& id:z9) if(id==old) id=z9[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zK(double qb){
if(n<12)return;
vector<double> Qa(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qu()<qb;++iter){
double qm=max(1,Q+qa.qe.qn);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zp[u][v].qn/qm-rho*zp[u][v].zt);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=zF();
switch (iter%4){
case 0: z+=3.*zR(u,v);break;
case 1: z-=2.*max({zR(u,pivot),zR(pivot,u),zR(v,pivot),zR(pivot,v)});break;
case 2: z+=zR(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
Qa[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return Qa[a]<Qa[b];});
bitset<qx> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qR(matching(qm,0.,0.,min(qb,qu()+.014),QO));
}
}
struct Node{
ze zB,z0;
int begin,end;
};
struct Edge{
int u,to;
ze qD;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.zb()+1e-11;
}
void zh(vector<Node>& q0,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QL=[&](const qF& zz,ze=INF){
if(qN) qR(qF(zz.rbegin(),zz.rend()));
else qR(zz);
};
int end=q0.size()-1;
q0[end].z0=0;
for(int i=end-1;i>=0;--i){
Node& qE=q0[i];
int qR=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(q0[x.to].z0==INF)continue;
x.qD+=q0[x.to].z0;
qE.z0=min(qE.z0,x.qD);
qe[qR++]=x;
}
qE.end=qR;
for(int j=qE.begin;j<qE.end;++j) qe[j].qD-=qE.z0;
}
if(q0[0].z0>=INF)return;
const ze Qm=qj-zi-q0[0].z0;
qF qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qD) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qm);
if(Qm<0)return;
vector<ze> QF(q0.size(),INF);
QF[0]=0;
int z6=0;
for(int i=0;i<end;++i){
auto& qE=q0[i];
int begin=qE.begin;
qE.begin=z6;
if(QF[i]<=Qm) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
ze qr=QF[i]+x.qD;
if(qr>Qm)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z6++]=x;
}
qE.end=z6;
}
qe.resize(z6);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
ze lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qn);
auto zE=[&](int u,int v){
if(qN) swap(u,v);
return zp[u][v].qn/qm-rho*zp[u][v].zt;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qu()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qu()>=qb)return;
const auto& qE=q0[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zE(x.u,qe[p].u));
x.value=qk-lambda*zo*x.qD;
}
}
lambdaUsed=lambda;
int prevJob=n;
ze zQ=0;
double qn=0;
for(int i=0;i!=end;){
const Node& qE=q0[i];
int zP=qE.begin;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qk){qk=d;zP=p;}
}
const auto& x=qe[zP];
zQ+=x.qD;
qn+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
ze left=Qm;
qc.clear();
int qS=n;
for(int i=0;i!=end;){
const Node& qE=q0[i];
int zP=-1;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zE(qS,qe[p].u);
if(d>qk&&qe[p].qD<=left){
qk=d;
zP=p;
}
}
auto& x=qe[zP];
qc.push_back(x.u);
left-=x.qD;
qS=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qn
+zo*(double(Qm)-qj-lambda*zQ+(lambda-1)*Qm);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qm&&(lambda==1||zQ==Qm) &&
qm!=max(1,Q+qa.qe.qn)&&pass<4){
qm=max(1,Q+qa.qe.qn);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Qm){
lo=lambda; lowGain=qn; lowCost=zQ;
} else{
hi=lambda; highGain=qn; highCost=zQ;
if(lambda==1||zQ==Qm)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qu()>=qb||Qm==0||qm<=1)return;
const double q2=log(qm)-1.+Q/qm-(qj-Qm)*zo;
double zG=qa.zb()-q2;
struct Label{ double zE; ze money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qT,ze cash,double qL)->void{
if((++calls&2047)==0&&(qu()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qL>zG+1e-12){
QL(qc);
zG=qa.zb()-q2;
}
return;
}
pair<double,int> Qd[64];
int count=0;
for(int p=q0[qE].begin;p<q0[qE].end;++p){
const Edge& x=qe[p];
if(x.qD>cash)continue;
double value=zE(qT,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zo<=zG+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&Qd[j-1].first<value){
Qd[j]=Qd[j-1];
--j;
}
Qd[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=Qd[k].second;
const Edge& x=qe[p];
ze rest=cash-x.qD;
double zH=qL+zE(qT,x.u)-x.qD*zo;
bool dominated=false;
int *link=&first[p],Qk=0;
while (*link>=0&&Qk++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zE>=zH){dominated=true;break;}
if(z.money<=rest&&z.zE<=zH) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zH,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zH);
qc.pop_back();
}
};
explore(explore,0,n,Qm,0.);
}
void QA(double qb){
using Set=bitset<qx>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qz=0;
for(int u=0;u<n;++u) qz+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qz);
}
if(peak>32&&n>20){
qF qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z6; uint64_t key; };
uint64_t hashes[qx];
uint64_t zu=913187;
for(int u=0;u<n;++u){
zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;
hashes[u]=zu;
}
vector<Prefix> qH(1),zT;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qF qM;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QS=q0.size();
for(const auto& p:qH){
if((zf&255)==0&&(qu()>qb||qe.size()>680000||q0.size()>240000))return;
q0[zf].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z6[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z6[u]||(q5[u]&~p.z6).any())continue;
if(++branches>30)return;
Set add=p.z6;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zT[table[h]].z6!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zT.size()>=25000)return;
qy[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
q0.push_back({q0[zf].zB+zv[u].zB,INF,0,0});
}
qe.push_back({u,QS+table[h],q0[zf].zB*zv[u].z2,0});
}
q0[zf].end=int(qe.size());
++zf;
}
if(zT.empty())return;
qH.swap(zT);
}
if(qu()<qb&&qH.size()==1) zh(q0,qe,qb,false,true);
}
struct zO{
int Q1,Q6,QK,end;
};
struct zM{
qF qI;
int zN[qx];
zC zg[qx];
Sol value;
double qw=0;
ze Qm;
explicit zM(qF zz):qI(move(zz)),value(eval(qI)),Qm(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zN[u]=k;
zg[k+1]=zg[k]+zv[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q9(zO m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:zX[u]) if(zN[v]>=b&&zN[v]<d)return false;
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
double test(zO m,double qo,Sol& qZ,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qo;
ze z8=0;
if(!zn){
zC left=zg[b]-zg[a],middle=zg[c]-zg[b],right=zg[d]-zg[c];
z8=zS(left,middle+right)+zS(middle,right);
}
ze qi=value.qi+z8;
if(qi>Qm)return qo;
int Qy=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zx=zp[Qy][u]+zp[y][tail]-zp[Qy][x]-zp[v][tail];
if(b==c) zx=zx+zp[v][x]-zp[y][u];
else{
int f=qI[b],l=qI[c-1];
zx=zx+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=z8*zo+rho*zx.zt;
if(qi>qj||value.qi>qj)
charge+=qw*zo*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zf=Q+value.qe.qn;
double gainChange=0;
if(zx.qn){
if(zf>0&&zf+zx.qn>0){
double r=double(zx.qn)/zf;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zx.qn>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QI&&!Q9(m)))return qo;
qZ={qi,value.qe+zx};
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
if(value.beats(qa)||value.qi<z7.qi) qR(qI);
}
void z1(double qb,int sweeps){
Qm=max(qj,value.qi);
qw=value.qi>qj?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qu()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qu()>=qb)return;
double qo=1e-13;
Sol qZ;
zO qk{};
auto consider=[&](zO m){
Sol zH;
double d=test(m,qo,zH);
if(d>qo){
qo=d;
qk=m;
qZ=zH;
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
Qm=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qx],inE[qx];
void QQ(){
int z5=0;for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
pr=z5>=70*n&&n>50&&qu()<1.14;
if(pr&&!zn&&qj>=z7.qi&&qj-z7.qi<=qj/82)
QX=clamp(.047*qj/(qj-z7.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qn));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zS(zv[i],zv[j])>0;});
int loc[qx];
zC cum[qx];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zv[s[i]];}
static float ql[qx][qx];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zt-zp[i][j].qn/qm;
if(!zn){
zC p=zv[i]+zv[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zS(zv[s[k]],p)>0) l=k+1;
else h=k;
}
ze d=zS(zv[s[a]],cum[l]-cum[a+1])+zS(cum[b]-cum[l],zv[s[b]]);
if(loc[i]>loc[j])d+=zS(zv[j],zv[i]);
z+=d*zo*.95*QX;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qu()+.062);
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
zO propose(const zM& qc){
int i=zr(n),j=0;
unsigned kind=zr(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int Qa=min(zr(wanted.size()),zr(wanted.size()));
j=qc.zN[wanted[Qa]];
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
int qB=min(n,kind<11?13:49);
j=i+zr(2*qB+1)-qB;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z5=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zr(min(z5/2,8));
int right=zr(2)?left:1+zr(min(z5-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zr(min(z5-1,12));
int k=zr(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zM& r,double temp){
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
for(int p:pre[u]) if(r.zN[p]<i) lo=max(lo,r.zN[p]+1);
for(int s:zX[u]) if(r.zN[s]>=e) hi=min(hi,r.zN[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qn);
auto zR=[&](int a,int b){
return zp[a][b].qn*slope-zp[a][b].zt*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zC load=r.zg[e]-r.zg[i];
double za[qx];
ze spare=r.Qm-r.value.qi;
za[i]=insert(r.at(i-1),r.at(e));
double qk=za[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
ze qr=zS(r.zg[i]-r.zg[j],load);
za[j]=qr<=spare?insert(r.at(j-1),u)-qr*zo:-1e80;
qk=max(qk,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
ze qr=zS(load,r.zg[j+len]-r.zg[e]);
za[j]=qr<=spare?insert(u,r.at(j+len))-qr*zo:-1e80;
qk=max(qk,za[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(za[j]+9*temp>qk) sum+=exp((za[j]-qk)/temp);
za[j]=sum;
}
int j=lower_bound(za+lo,za+hi+1,zF()*sum)-za;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zD(qF a,qF b,bool qg,double qb){
if(a==b||qu()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qx],ib[qx];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qH(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qx]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qu()>=qb)return;
int q2=q0.size();
qd.clear();
for(auto Q8:qH){
int x=Q8.x,y=Q8.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zN=qg?n-1-k:k;
if(zN<Lo[u]||zN>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC qX=zv[u];
if(qg) swap(qX.zB,qX.z2);
if(index[i]<q2){
index[i]=int(q0.size());
q0.push_back({q0[at].zB+qX.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zB*qX.z2,0});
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
void bridge(zM& r,double temp){
int k=zr(n),u=r.qI[k];
bool qg=zr(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zN[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO qk{};
Sol pick;
double zJ=temp*log(zF());
auto qO=[&](zO m){
Sol val;
double d=r.test(m,zJ,val);
if(d>zJ){zJ=d;qk=m;pick=val;}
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
void Zd(zM& qV,double qb,int qp){
double begin=qu();
if(qb<=begin)return;
bool qY=!zn&&z7.qi>=qj-qj/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zn&&qh) heat*=.48;
if(!zn&&qh&&!qp) heat=.094/n;
if(!qY&&!zn&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qV.qI;
qV.Qm=qY&&qp%3!=0?qj+qj/500:qj;
for(;;){
double t=(qu()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zn?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qF qa=ans;
zD(qa,qV.qI,qp&1,min(qb,qu()+.006));
zD(checkpoint,qV.qI,!(qp&1),min(qb,qu()+.006));
checkpoint=qV.qI;
nextJoin+=.16;
}
qV.qw=5+200*t*t*t;
if(t>.83&&qV.value.qi>qj) qV=zM(ans);
if(t>.83) qV.Qm=qj;
if(!qY&&!zn){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qV,temp*.92);
}
for(int qX=0,zA=qY||zn?1024:448;qX<zA;++qX){
zO move=propose(qV);
if(!move.end)continue;
Sol qZ;
double q1=temp*log(zF());
if(qV.test(move,q1,qZ)>q1) qV.apply(move,qZ);
}
}
}
qF Qp(qF ref,int qB,int qz,bool qN,double z2,
double bias,double qb,bool zV=false){
using zL=uint64_t;
if(qu()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qx],rel[qx],Qc[qx];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qN?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qB,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qn);
auto worth=[&](int u,int v){
const Link& e=qN?zp[v][u]:zp[u][v];
return n*(e.qn/qm-rho*e.zt);
};
double row[qx]={},col[qx]={};
for(int qX=0;qX<4&&bias>0;++qX){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qB-1);
int right=a==n?n:min(n,loc[a]+2*qB+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(qX&1)?b:a,v=(qX&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qN?q5[v][u]:q5[u][v]))continue;
double z=worth(u,v)-((qX&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (qX&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zg{int u,zd;};
struct End{double qL;int u,zd;};
struct Group{zL qA;End qk,qt;};
vector<Zg> history;
history.reserve(2*qz*n);
vector<Group> qG,qd;
const End empty{-1e80,n,-1};
qG.push_back({(zL(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qB+8)) size*=2;
vector<int> Q0(size,-1),qy(size,-1);
vector<zL> keys(size);
qd.reserve(qz*(qB+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zY;
int Qg=0;
if(zV){
q0.reserve(n*qz+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qB+2));
zY.resize(qz*(qB+2)+1);
}
const double Q7=(qN?-1.:1.)*n*z2*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qu()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zL need[64]={},zl[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zl[max(0,Qc[u]-k)]|=zL(1)<<p;
for(int a:(qN?zX[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qG){
zL z4=full&~g.qA;
zL qv=z4&released;
if(!(g.qA&1)) qv&=1;
for(int d=0;d<qB&&qv;++d){
zL Qn=z4&zl[d];
if(__builtin_popcountll(Qn)>=d+1){qv&=Qn;break;}
}
if(!qv)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qt.u*(n+1)];
zC crossed;
while (qv){
int p=__builtin_ctzll(z4);
int u=ref[left+p];
zL bit=zL(1)<<p;
z4^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qA)){
double s=g.qk.qL+a[u],t=g.qt.qL+b[u];
double value=max(s,t)-Q7*zS(crossed,zv[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zd:g.qt.zd};
zL zc=(g.qA|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[Q0[h]].qA!=zc) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zc;
Q0[h]=int(qd.size());
qd.push_back({zc,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qL>e.qk.qL){e.qt=e.qk;e.qk=end;}
else if(end.qL>e.qt.qL) e.qt=end;
}
if(zV) list.push_back({Qg+int(&g-qG.data()),u,Q0[h]});
}
}
crossed=crossed+zv[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zV){
zL Qh=(zL(1)<<qB)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qA==Qh){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zV){
int q2=q0.size();
q0.resize(q2+qd.size(),{0,INF,0,0});
fill(zY.begin(),zY.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zY[Q0[h]]=q2+i;
}
int it=0;
for(int j=Qg;j<q2;++j){
Node& qE=q0[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zY[x.zc];
if(to<0)continue;
int u=x.u;
zC qX=zv[u];
if(qN) swap(qX.zB,qX.z2);
q0[to].zB=qE.zB+qX.zB;
qe.push_back({u,to,qE.zB*qX.z2,0});
}
qE.end=qe.size();
}
Qg=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.qk);
if(g.qt.qL>-1e75) save(g.qt);
}
qG.swap(qd);
}
qF qc;
for(int i=qG[0].qk.zd;i>=0;i=history[i].zd) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qR(qc);
if(zV&&qu()<qb) zh(q0,qe,qb,qN);
return qc;
}
void bandSearch(qF zf,int w,double qb){
if(qu()>=qb||zf.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qx],qJ[qx];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qu()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qJ[j-left]=qA;
}
int nextLayer=q0.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
q0[id].begin=qe.size();
ze zB=q0[id].zB;
unsigned q3=(qA&1)?qv&~qA:qv&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qJ[j]&~qA)continue;
int u=zf[left+j],zc=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=q0.size();
q0.push_back({zB+zv[u].zB,INF,0,0});
qd.push_back(zc);
}
qe.push_back({u,lookup[zc],zB*zv[u].z2,0});
}
q0[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(q0,qe,qb);
}
void remix(const qF& qc,double qb,int Qt){
qF q9[2];
int run=1+zr(6),QR=0;
for(int u:qc){
if(!zr(run)) QR^=1;
q9[QR].push_back(u);
}
Qq(q9[0],q9[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qu()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:zX;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qF qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qW(qc,back,0));
}
for(int it=0;qa.qi>qj&&qu()<qb;++it){
if(!q7.empty()){
zM work(q7);
work.z1(min(qb,qu()+.08),12);
if(qa.qi>qj) bandSearch(q7,4,qb);
if(qa.qi>qj&&qu()<qb)
Qp(q7,14+it%3*5,160,it%2,1e11,0.,min(qb,qu()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qu()<qb;++t) remix(q7,qb,0);
}
if(qa.qi<=qj)return;
qF qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?zX[u]:pre[u];
if(!q3.empty()) qs[u]=q3[zr(q3.size())];
}
qF qc=contract(qs,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qF qZ=qW(qc,dir,0);
qR(qZ);
if(qa.qi<=qj)return;
if(!qZ.empty()&&qu()<qb){
zM repair(qZ);
repair.z1(min(qb,qu()+.04),8);
}
}
}
}
qF bundles(const qF& Qh,double jitter,bool inverse){
struct Block{
qF qc;
int rel,Qc;
double center;
bitset<qx> in,qT,qd;
};
vector<Block> q8(n);
int zW[qx],Qr[qx];
for(int k=0;k<n;++k){
int u=Qh[k];
zW[u]=u;
Qr[u]=k;
auto& b=q8[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qT=q5[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zp[u][v].qn/max(1.,Q+88000.*(n-1))-zp[u][v].zt*rho);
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
double zx=qL-.5*(row+col);
double zI=zx+.27*qL+jitter*(zF()-.5);
zI-=.12*abs(Qr[u]-Qr[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zW[u],b=zW[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto zX=(x.qd|y.qd)&~all;
if((pre&zX).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(zX.count())});
if(lo>hi)continue;
for(int z:y.qc) zW[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qT=pre;x.qd=zX;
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
qF hint;
for(auto [t,a]:sorted){
auto& qc=q8[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qW(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qu()>=stop)return;
double begin=qu();
int tries=0;
static int ban[qx][qx];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qn);
double out[qx]={},in[qx]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qn*denom-z.zt*rho;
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
int z5=0; for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
bool narrow=z5<n*100;
double qm=heat/n;
int Qk[qx]={},Zf=0;
qF qG=ans;
double qT=qa.zb();
static float qr[qx][qx];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qx][qx];
vector<pair<int,int>> touched;
auto zA=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qG[k-1],v=qG[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zZ=0,q6=6;
zM QD(ans);
double QB=0;
while(qu()<stop){
double rent=0;
if(QX>1){
qT=QD.value.zb()-QB;
rent=(QX-1)*zo*clamp(6.2*(stop-qu())/(stop-begin)-.54,0.,1.);
}
zM r=QD;
double z3=QB,Qe=0;
qF branch;
double zU=-1e90;
double zw=qa.zb();
++tries;++qy;
int op=0;
double ticket=zF()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zr(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qm*(.3+zF())*(1.25-.82*(qu()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zr(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zN[list[zr(min(7,int(list.size())))]];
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
r.Qm=qj+qj/800;
r.qw=3;
if(QX>1||(!narrow&&zr(8))){
struct Zc{
zM r;
int Qn;
double qw;
};
struct Pick{
zO m;Sol v;
int qd,who,u,vv;
double qL,tax;
};
vector<Zc> qH,QC;
qH.reserve(10);QC.reserve(10);
qH.push_back({QD,cut,QB});
double QW=.81+.14*zF();
int Ql=4+zr(4);
static int Qf[qx][qx];
for(int z=0;z<min(Qv,17)&&qu()<stop;z++){
Pick top[10];int num=0;
double qo=qT-.24/n;
for(int j=0;j<int(qH.size());j++){
auto& qE=qH[j];auto& p=qE.r;
int k=qE.Qn;
Qf[p.at(k-1)][p.at(k)]=qy;
double zf=p.value.zb()-qE.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qf[u][v]==qy)return;
ze z8=mode==0?0:zS(p.zg[b]-p.zg[a],p.zg[d]-p.zg[b]);
if(mode&&p.value.qi+z8>qj)return;
double q=zf+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-z8*zo;
double val=q+QW*loss(u,v)-rent*(p.value.qi+z8-QD.value.qi);
if(val+.3*zs<=qo)return;
val+=.3*zs*zF();
if(val<=qo)return;
int zN=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zN=r;break;}
if(zN<num&&val<=top[zN].qL)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qi+z8,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qw+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zN==num)num=min(num+1,Ql);
while(zN&&top[zN-1].qL<val){top[zN]=top[zN-1];zN--;}
top[zN]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Ql)qo=top[num-1].qL;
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
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qH[p.who].r,p.qd,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qL=p.v.zb()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qL>max(zU,qT-.16/n)){zU=qL;branch=row.qI;Qe=p.tax;}
}
if(qa.zb()>zw+1e-12)break;
qH.swap(QC);
}
}else
for(int t=0;t<Qv&&qu()<stop;t++){
zO qk{};
Sol qZ;
double high=-1e9,q1=-(t?.62:.48)/n;
int qd=-1;
double zd=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zO QT{};
double bias=.019/n;
auto qO=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zx=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zx+=qr[z][x]-qr[y][u];
else zx+=qr[z][r.qI[b]]+qr[r.qI[c-1]][x]-qr[y][r.qI[b]]-qr[r.qI[c-1]][u];
zC X=r.zg[b]-r.zg[a],Y=r.zg[c]-r.zg[b],Z=r.zg[d]-r.zg[c];
ze dc=zS(X,Y+Z)+zS(Y,Z);
ze qi=r.value.qi+dc;
if(qi>r.Qm)return;
double qn=zx-zo*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qn<=q1)return;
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
double ql=qn+min(floorGap,weak)*credit+zs*zF();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zd){
third=qt;qt=zd;zd=ql;QT=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qk[i]==Zf)return;
Qk[i]=Zf;zd=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qO({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qO({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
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
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qt+(close?0:zd-third)));
if(merit>high){
high=merit;qk=QT;qZ=ins;qd=send;
q1=max(q1,high-bias-floorGap*credit-zs);
}
}
};
++Zf;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zN[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zN[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qk;
auto qw=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z3-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qk,qZ);
z3+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.zb()>zw+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.zb()-z3>zU&&r.value.zb()-z3>qT-.175/n){
zU=r.value.zb()-z3;Qe=z3;branch=r.qI;
}
if(r.value.zb()<zw-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zD(ans,r.qI,zr(2),stop);
bool win=qa.zb()>zw+1e-12;
if(win){zZ=0;q6=max(6,q6-2);}
else if(++zZ%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zU>qT?2:.28);
if(win||zZ>=340){
if(zZ>=340||touched.size()>30)reset();
zZ=0;qG=ans;QD=zM(ans);QB=zA(ans);qT=qa.zb()-QB;
}else if(zU+Qe>zw-.86/n&&zU>qT+drift*log(zF())){
qG=move(branch);qT=zU;QB=Qe;QD=zM(qG);
}
if(zZ&&zZ%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QB=zA(qG);qT=QD.value.zb()-QB;
}
}
reset();
}
void search(){
if(QH()){Qo=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qu()+.75,zJ*.35));
if(!qh) QA(min(hard*.2,qu()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zn))qf=min(qf,qu()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qu()>=qf)return;
QQ();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qo&&qu()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qn);
qR(matching(denom,0.,0.,min(qf*.30,qu()+.29)));
if(Q+qa.qe.qn==denom)break;
}
}
}
if(Qo)return;
zM Ze(ans);
Ze.z1(min(qf,qu()+.14),16);
if(zn&&qh) zK(min(qf,qu()+.65));
int z5=0;
for(int u=0;u<n;++u) z5+=Hi[u]-Lo[u];
bool zU=!qh&&z5<75*n;
qF Qj=q7;
if(!qh&&z7.qi<qj-qj/200){
for(int qX=0;qX<4&&qu()<qf*.13;++qX){
qF qc=bundles(qX<2?q7:ans,.02+qX*.019,qX%2);
if(eval(qc).qi>qj)continue;
zM zu(qc);
qR(qc);
zu.z1(min(qf,qu()+.023),5);
zD(ans,zu.qI,qX%2,min(qf,qu()+.012));
}
}
double QY=qa.zb();
int zZ=0;
for(int qp=0;qu()<qf;++qp){
if(qa.zb()>QY+1e-8){QY=qa.zb();zZ=0;}
else ++zZ;
if(zZ>=5&&qu()>.94&&(n<=68||z5<=9*n))break;
bool qY=!zn&&z7.qi>=qj-qj/200;
if(zU&&!qY&&qu()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Ql=min(qp%3==0?620:470,148000/n);
qF zu=Qp(ans,w,Ql,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qu()+.50),true);
if(eval(zu).qi<=qj){
zM tune(zu);
tune.z1(min(qf,qu()+.03),5);
}
}
if(!qh&&qu()<qf){
int w=qY?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qu()+(qY?.25:.12)));
}
if(qY&&!qh&&qu()<qf){
int qB=qp%3==0?14:qp%3==1?21:10;
int qz=min(520,106000/n);
Qp(qp%3==0?q7:ans,qB,qz,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qu()+.49),true);
}
if(qp&&!qh){
double qb=min(qf,qu()+.035);
for(int k=0;k<3&&qu()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zn&&qh&&qp) zK(min(qf,qu()+.15));
qF old=ans;
qF qc=ans;
if(qp%4==2&&(qY||qh||qp>4)){
qF qt=(!qY&&!qh)?
bundles(q7,.1,zr(2)):qW(q7,zr(2),.6+zF()*2.);
Sol v=eval(qt);
if(v.qi<=qj){
qR(qt);
qc=move(qt);
} else if(qY) qc=q7;
}
if(qp&&qh&&qp%3==1){
qF qt=matching(max(1,Q+qa.qe.qn),zn?0.:5.,.02*zF(),min(qf,qu()+.12));
if(eval(qt).qi<=qj){
qR(qt);
qc=move(qt);
}
}
zM work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zU&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Zd(work,min(qf-reserve,qu()+slice),qp);
if(!qh&&qu()<qf){
double qb=min(qf,qu()+.050);
zD(ans,work.qI,qp&1,qb);
zD(ans,Qj,!(qp&1),qb);
zD(ans,old,qp&1,qb);
Qj=work.qI;
}
if(qu()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.z1(min(qf,qu()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qi<=qj)Zh(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
