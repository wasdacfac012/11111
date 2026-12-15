#include <bits/stdc++.h>
using namespace std;
namespace routing{
using q6 = long long;
using qD = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qz = 501;
constexpr q6 INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zJ = 4.30;
double qw(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zq(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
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
q6 qU(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
q6 value=0;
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
} zs;
struct Link{
int qq=0,zx=0;
Link operator+(Link b) const{ return{qq+b.qq,zx+b.zx}; }
Link operator-(Link b) const{ return{qq-b.qq,zx-b.zx}; }
};
struct zu{
q6 zD=0,zZ=0;
zu operator+(zu b) const{ return{zD+b.zD,zZ+b.zZ}; }
zu operator-(zu b) const{ return{zD-b.zD,zZ-b.zZ}; }
};
q6 zp(zu a,zu b){ return b.zD*a.zZ-a.zD*b.zZ; }
int n,Q,Lo[qz],Hi[qz];
q6 qj,zi;
double zm;
zu zw[qz];
Link zr[qz][qz];
qD pre[qz],z2[qz],topo;
bitset<qz> q4[qz],succs[qz];
bool qi=true,zo=true;
struct Sol{
q6 qh=INF;
Link qe;
double q1() const{
return log(max(1e-100,double(Q+qe.qq))) - qh*zm - qe.zx*rho;
}
bool beats(const Sol& qt) const{
if(qh==INF)return false;
if(qh>qj||qt.qh>qj)return qh<qt.qh;
return q1()>qt.q1()+1e-13;
}
};
Sol qa,z5;
qD ans,q8;
bool readProblem(){
n=zs.qU();
if(n<1||n>=qz)return false;
q6 Q4=zs.qU();
qj=zs.qU();
zm=1./qj;
for(int i=0;i<n;++i){
Q+=zs.qU(true);
zw[i]={zs.qU(),zs.qU()};
zi+=Q4*zw[i].zZ+zs.qU()*zw[i].zD;
if(zp(zw[i],zw[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].qq=zs.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].zx=zs.qU(true);
int m=zs.qU();
qi=(m==0);
while (m--){
int u=zs.qU()-1,v=zs.qU()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zs.qU()-1;
Hi[u]=zs.qU()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q4[u].count()));
for(int v:z2[u]){
q4[v]|=q4[u];
q4[v].set(u);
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
Sol eval(const qD& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
q6 context=0;
bitset<qz> Qh;
int za=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qh+=context*zw[u].zZ;
context+=zw[u].zD;
value.qe=value.qe+zr[za][u];
za=u;
}
return value;
}
void qP(const qD& qc){
Sol v=eval(qc);
if(v.qh<z5.qh){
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
vector<int> qK(n),qu(n),q7(all+1);
vector<q6> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qu[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q7[qB]=q7[qB&(qB-1)]+zw[__builtin_ctz(qB)].zD;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qu[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q7[qB]*zw[u].zZ);
}
}
qD zC;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qu[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qK[u]&~qB)&&tail[qB]==tail[qd]+q7[qB]*zw[u].zZ){
zC.push_back(u);
qB=qd;
break;
}
}
}
qP(zC);
if(n>11)return false;
zC.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qS)->void{
if((++calls&4095)==0&&qw()>zJ*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qP(zC);
return;
}
for(int s=qu[zC.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
q6 qh=cur.qh+q7[z4]*zw[u].zZ;
if(qK[u]&~z4||qh+tail[qd]>qj)continue;
zC.push_back(u);
visit(visit,qd,{qh,cur.qe+zr[qS][u]},u);
zC.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qD qW(const qD& hint,bool qg,double focus){
vector<int> Qb(n),rel(n),QE(n),qR(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qb[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qb[u]];
qR[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,ze=0;i<n;++i){
ze+=QE[i];
QE[i]=i+1-ze;
}
qD result;
int za=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||Qb[u]>bound)continue;
Link zQ=qg?zr[u][za]:zr[za][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qq/qn-rho*zQ.zx)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qR[v];
for(int j=i+1;j<Qb[pick];++j) --QE[j];
result.push_back(pick);
za=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qD cover(bool qg=false){
qD qs(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qx)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qa[v]!=qx){
Qa[v]=qx;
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
qD contract(qD qs,bool qg,bool& unique){
vector<zu> size(zw,zw+n);
vector<qD> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qD qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
q6 zA=u<0?0:zp(size[u],size[v]);
if(u<0||(qg?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qV:q9[qs[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qV.begin(),qV.end());
return qV;
}
void Qp(const qD& a,const qD& b,double zl,int Qt){
if(a.empty()||b.empty()||qw()>=zl)return;
const qD* zg[2]={&a,&b};
int QR[qz],where[qz],qK[qz]={};
int count[2]={int(a.size()),int(b.size())};
q6 zD[2][qz]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zg[s])[j];
QR[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zw[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,ze=(count[0]+1)*stride;
struct Step{ q6 qJ; int u,to; };
struct Cell{
q6 low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(ze);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zN=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zg[s])[index],to=at+(s?1:stride);
if(zN<Lo[u]||zN>Hi[u]||qK[u]>zN-index||grid[to].low==INF)continue;
q6 ql=zw[u].zZ*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,ql);
state.move[state.qR++]={ql,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
q6 Qu=qj-zi-grid[0].low;
qD qc;
for(int at=0;at!=ze-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qu<0)return;
vector<array<double,2>> value(ze);
double zI=1,low=1,high=0;
for(int it=0;it<Qt&&qw()<zl;++it){
double qn=max(1,Q+qa.qe.qq);
auto zQ=[&](int u,int v){ return zr[u][v].qq/qn-zr[u][v].zx*rho; };
for(int at=ze-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qR ? -1e100:0.;
for(int h=0;h<zc.qR;++h)
future=max(future,zQ(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qJ*zm;
}
}
int za=n;
q6 qN=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=ze-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zQ(za,cell.move[1].u)>value[at][0]+zQ(za,cell.move[0].u);
if(cell.move[k].qJ>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qJ;
za=x.u;
qc.push_back(za);
at=x.to;
}
qP(qc);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qq==qn)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qD zn,const qD& qd){
int a[3][qz],l[3]={},id[qz],at[qz],need[qz][3]={};
q6 sum[3][qz]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zZ=1;
for(int pass=0;pass<9&&qw()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qw()>zJ*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
q6 t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zr[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qn-e.zx*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zw[u].zD)*zw[u].zZ*zm*zZ;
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
Sol r=eval(q);qP(q);
if(r.qh>qj){zZ*=10;continue;}
if(zZ>1)return false;
if(qn==Q+r.qe.qq)return true;
qn=max(1,Q+r.qe.qq);
}
return false;
}
double qL[2][qz],QW=1;
bool pr;
template<class F>void QA(F c,double Qw,int Qt,double za){
double QY[2][qz]={};
for(int h=0;h<Qt&&qw()<za;h++){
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
memcpy(qL,QY,sizeof QY);
}
void braid(qD zn,const qD& qd,int qy,double zZ,double qb,bool rev,double Q2){
int m=zn.size();
if(m<2||m>96||qw()>=qb)return;
int nx[qz],id[qz],Qb[qz],Qn[qz],Qs[qz]={};
qD zg[96];
zu suf[qz];
for(int i=0;i<m;i++){
auto& l=zg[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int za=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=za;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zu a=zw[u];if(rev)swap(a.zZ,a.zD);
suf[u]=suf[za]+a;Qs[u]=Qs[za]+1;za=u;
}
}
static q6 D[qz][qz],qJ[qz][qz];
static double link[qz][qz];
double qn=max(1,Q+max(qa.qe.qq,60000*(n-1)));
q6 zf=zi;
for(int i=0;i<m;i++)for(int u:zg[i]){
zf+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].zZ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q4[x])[y]||Qn[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].zZ;
};
q6 x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zf+=D[zg[i][0]][zg[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zr[v][u]:zr[u][v];
link[u][v]=e.qq/qn-e.zx*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q4[j][i]:q4[i][j])||Qn[i]+1>Qb[j]||Qn[j]>Qb[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qz][qz],Z[qz][qz],P[qz][qz];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zm*n*zZ;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q4[p])[q]||Qn[p]+1>Qb[q]||Qn[q]>Qb[p]+1)return -1e7;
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
struct End{double val;int qS,za;q6 ql;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qy*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qy[i]=zg[i][0];
vector<State> qT(1,first),zR;
int size=1;while(size<2*m*qy)size*=2;
vector<int> qx(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qy);
uint64_t QN[qz],zy=67438199;
for(int i=0;i<n;i++){zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;QN[i]=zy;}
double Zd=zZ*zm;
double bias[qz];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qw()>qb)return;
buf.clear();
for(int s=0;s<int(qT.size());s++){
const auto& p=qT[s];auto a=p.Qy;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qb[a[i]]<=k){
if(Qf!=-1||Qb[a[i]]<k){Qf=-2;break;}
Qf=i;
}
if(Qf==-2)continue;
for(int i=Qf<0?0:Qf;i<(Qf<0?m:Qf+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
q6 c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.ql+c<=qj?p.top.val+link[p.top.za][u]:-1e90;
double y=p.alt.ql+c<=qj?p.alt.val+link[p.alt.za][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qS,u,q.ql+c};
uint64_t key=p.key^QN[u];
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
zR.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zR[j];
t=qT[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->za});e->qS=hist.size()-1;
}
}
qT.swap(zR);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
qD qc;
for(int k=e.qS;k>=0;k=hist[k].qS)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QH(){
qD qm=topo;
stable_sort(qm.begin(),qm.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qW(qm,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qh<=qj;
if(smallProblem())return true;
qD qs=cover();
qD qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qs[u]<0) zn.push_back(u);
else qd[qs[u]]=u;
}
if(zn.size()==1)return qa.qh<=qj;
if(zn.size()==3&&weave(zn,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zn.size();
int qy=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qw()<1.6;z++){
braid(zn,qd,z?qy:qy/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qD zg[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) zg[s].push_back(u);
Qp(zg[0],zg[1],min(zJ*.65,qw()+.25),22);
}
if(zo)return false;
qD z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qw()<zJ*.25;++mode){
bool back=mode%2;
qD forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z2[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qD qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qh==qj&&unique)return true;
if(v.qh>qj){
qP(qW(qc,back,0));
qP(qW(qc,!back,0));
}
if(qa.qh<=qj&&mode>=2)break;
}
stable_sort(qm.begin(),qm.end(),[](int x,int y){return zp(zw[x],zw[y])>0;});
qP(qW(qm,false,0));
qP(qW(qm,true,0));
return false;
}
bool Qm=false;
qD matching(double qn,double zZ,double noise,double qb,const vector<qD>& pieces={}){
const bool q3=!pieces.empty();
int m=q3?int(pieces.size()):n+1;
auto expand=[&](const qD& qd){
qD qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q3) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto ql=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){ql(u,v)=1e10;continue;}
if(q3){
Link e=zr[pieces[u].back()][pieces[v].front()];
ql(u,v)=rho*e.zx-e.qq/qn;
continue;
}
double w=rho*zr[u][v].zx-zr[u][v].qq/qn;
if(u<n&&v<n){
if(q4[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zZ*max(0LL,-zp(zw[u],zw[v]))*zm;
}
ql(u,v)=w+noise*z8()/n;
}
vector<int> zU(m,-1),qd(m,-1),qS(m);
vector<double> zj(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zv=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zG=-1;
double QJ=0;
while (u!=-1){
double zf=u==QG?0:QJ-ql(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+ql(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qS[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zU[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zv+1e-12)return false;
QJ=qE[v];
done[v]=1;
zG=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qE[j]-QJ;
while (zG>=0){
u=qS[zG];
zU[zG]=u;
swap(qd[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qw()>=qb)return{};
if(!augment(row))return{};
}
if(zo&&zZ==0&&noise==0&&qn==Q+qa.qe.qq){
double internal=0;
if(q3) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zr[qc[i-1]][qc[i]];
internal+=rho*e.zx-e.qq/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qw()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=ql(i,qd[i]);
double Q1=log(qn)-1.+Q/qn-sum-z5.qh*zm;
if(Q1<=qa.q1()+1e-12)return;
vector<int> cycle;
bitset<qz> Qh;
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
qP(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qw()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zv=ql(u,v)-zj[v]+Q1-qa.q1();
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
if(complete&&!q3&&leafBound<=qa.q1()+1e-11)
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
priority_queue<Join> Q3;
auto qH=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q3.push({ql(u,y)+ql(v,x)-ql(u,x)-ql(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qH(u,v);
while (zk>1){
if(qw()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qH(u,i);qH(v,i); }
}
return expand(qd);
}
void zK(double qb){
if(n<12)return;
vector<double> z7(n);
qD cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qw()<qb;++iter){
double qn=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zq(min(n,120)));
int center=zq(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zr[u][v].qq/qn-rho*zr[u][v].zx);};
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
bitset<qz> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qD> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qP(matching(qn,0.,0.,min(qb,qw()+.014),QO));
}
}
struct Node{
q6 zD,zX;
int begin,end;
};
struct Edge{
int u,to;
q6 qJ;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qh<=qj&&upperLog<=qa.q1()+1e-11;
}
void zh(vector<Node>& qZ,vector<Edge>& qe,double qb,bool qO=false,bool full=false){
auto QL=[&](const qD& zC,q6=INF){
if(qO) qP(qD(zC.rbegin(),zC.rend()));
else qP(zC);
};
int end=qZ.size()-1;
qZ[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qF=qZ[i];
int qP=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(qZ[x.to].zX==INF)continue;
x.qJ+=qZ[x.to].zX;
qF.zX=min(qF.zX,x.qJ);
qe[qP++]=x;
}
qF.end=qP;
for(int j=qF.begin;j<qF.end;++j) qe[j].qJ-=qF.zX;
}
if(qZ[0].zX>=INF)return;
const q6 Qj=qj-zi-qZ[0].zX;
qD qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qJ) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qj);
if(Qj<0)return;
vector<q6> QF(qZ.size(),INF);
QF[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qF=qZ[i];
int begin=qF.begin;
qF.begin=z4;
if(QF[i]<=Qj) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
q6 ql=QF[i]+x.qJ;
if(ql>Qj)continue;
QF[x.to]=min(QF[x.to],ql);
qe[z4++]=x;
}
qF.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
q6 lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qq);
auto zF=[&](int u,int v){
if(qO) swap(u,v);
return zr[u][v].qq/qn-rho*zr[u][v].zx;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qw()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qw()>=qb)return;
const auto& qF=qZ[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zF(x.u,qe[p].u));
x.value=qk-lambda*zm*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
q6 zP=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qF=qZ[i];
int Ql=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zP+=x.qJ;
qq+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
q6 left=Qj;
qc.clear();
int za=n;
for(int i=0;i!=end;){
const Node& qF=qZ[i];
int Ql=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zF(za,qe[p].u);
if(d>qk&&qe[p].qJ<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qJ;
za=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+qq
+zm*(double(Qj)-qj-lambda*zP+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Qj&&(lambda==1||zP==Qj) &&
qn!=max(1,Q+qa.qe.qq)&&pass<4){
qn=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Qj){
lo=lambda; lowGain=qq; lowCost=zP;
} else{
hi=lambda; highGain=qq; highCost=zP;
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
if(lambda<=1||qw()>=qb||Qj==0||qn<=1)return;
const double q0=log(qn)-1.+Q/qn-(qj-Qj)*zm;
double zG=qa.q1()-q0;
struct Label{ double zF; q6 money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qS,q6 cash,double qM)->void{
if((++calls&2047)==0&&(qw()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qM>zG+1e-12){
QL(qc);
zG=qa.q1()-q0;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qZ[qF].begin;p<qZ[qF].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zF(qS,x.u)+x.value;
if(qM+value+(lambda-1)*cash*zm<=zG+1e-12)continue;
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
q6 rest=cash-x.qJ;
double zH=qM+zF(qS,x.u)-x.qJ*zm;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zF>=zH){dominated=true;break;}
if(z.money<=rest&&z.zF<=zH) *link=z.qd;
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
explore(explore,0,n,Qj,0.);
}
void QB(double qb){
using Set=bitset<qz>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qy=0;
for(int u=0;u<n;++u) qy+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qy);
}
if(peak>32&&n>20){
qD qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qz];
uint64_t zy=913187;
for(int u=0;u<n;++u){
zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;
hashes[u]=zy;
}
vector<Prefix> qT(1),zR;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qx(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qD qN;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QS=qZ.size();
for(const auto& p:qT){
if((zf&255)==0&&(qw()>qb||qe.size()>680000||qZ.size()>240000))return;
qZ[zf].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.z4[qN[j]]){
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
while (qx[h]==k&&zR[table[h]].z4!=add) h=(h+1)&65535;
if(qx[h]!=k){
if(zR.size()>=25000)return;
qx[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
qZ.push_back({qZ[zf].zD+zw[u].zD,INF,0,0});
}
qe.push_back({u,QS+table[h],qZ[zf].zD*zw[u].zZ,0});
}
qZ[zf].end=int(qe.size());
++zf;
}
if(zR.empty())return;
qT.swap(zR);
}
if(qw()<qb&&qT.size()==1) zh(qZ,qe,qb,false,true);
}
struct zO{
int Q0,Q5,QK,end;
};
struct zM{
qD qI;
int zN[qz];
zu qG[qz];
Sol value;
double qv=0;
q6 Qj;
explicit zM(qD zC):qI(move(zC)),value(eval(qI)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zN[u]=k;
qG[k+1]=qG[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q7(zO m) const{
if(qi)return true;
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
double test(zO m,double qo,Sol& qY,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qi&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qo;
q6 Qe=0;
if(!zo){
zu left=qG[b]-qG[a],middle=qG[c]-qG[b],right=qG[d]-qG[c];
Qe=zp(left,middle+right)+zp(middle,right);
}
q6 qh=value.qh+Qe;
if(qh>Qj)return qo;
int Qy=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zA=zr[Qy][u]+zr[y][tail]-zr[Qy][x]-zr[v][tail];
if(b==c) zA=zA+zr[v][x]-zr[y][u];
else{
int f=qI[b],l=qI[c-1];
zA=zA+zr[v][f]+zr[l][x]-zr[y][f]-zr[l][u];
}
double charge=Qe*zm+rho*zA.zx;
if(qh>qj||value.qh>qj)
charge+=qv*zm*(max(0LL,qh-qj)-max(0LL,value.qh-qj));
int zf=Q+value.qe.qq;
double gainChange=0;
if(zA.qq){
if(zf>0&&zf+zA.qq>0){
double r=double(zA.qq)/zf;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zA.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QI&&!Q7(m)))return qo;
qY={qh,value.qe+zA};
return deltaScore;
}
void apply(zO m,Sol qY){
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
if(value.beats(qa)||value.qh<z5.qh) qP(qI);
}
void zY(double qb,int sweeps){
Qj=max(qj,value.qh);
qv=value.qh>qj?1e9:0;
qD anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qw()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zq(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qw()>=qb)return;
double qo=1e-13;
Sol qY;
zO qk{};
auto consider=[&](zO m){
Sol zH;
double d=test(m,qo,zH);
if(d>qo){
qo=d;
qk=m;
qY=zH;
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
apply(qk,qY);
Qj=max(qj,value.qh);
}
}
}
}
};
vector<int> outE[qz],inE[qz];
void QQ(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qw()<1.14;
if(pr&&!zo&&qj>=z5.qh&&qj-z5.qh<=qj/82)
QW=clamp(.047*qj/(qj-z5.qh+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qh<=qj)qn=max(qn*.8,double(Q+qa.qe.qq));
qD s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zp(zw[i],zw[j])>0;});
int loc[qz];
zu cum[qz];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float qm[qz][qz];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zr[i][j].zx-zr[i][j].qq/qn;
if(!zo){
zu p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zp(zw[s[k]],p)>0) l=k+1;
else h=k;
}
q6 d=zp(zw[s[a]],cum[l]-cum[a+1])+zp(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zp(zw[j],zw[i]);
z+=d*zm*.95*QW;
}
qm[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any()?0.:-double(qm[i][j]);},zo?.34:.64,15,qw()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qm[i][j]+=.82*(qL[0][i]+qL[1][j]);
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
zO propose(const zM& qc){
int i=zq(n),j=0;
unsigned kind=zq(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zq(wanted.size()),zq(wanted.size()));
j=qc.zN[wanted[z7]];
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
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zq(min(z3/2,8));
int right=zq(2)?left:1+zq(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zq(min(z3-1,12));
int k=zq(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zM& r,double temp){
int i=zq(n);
int len=1;
if(zq(3)) len+=zq(min(n-i,zq(3)?4:14));
int e=i+len;
const qD& qI=r.qI;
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
const double slope=1./max(1,Q+r.value.qe.qq);
auto zQ=[&](int a,int b){
return zr[a][b].qq*slope-zr[a][b].zx*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zu load=r.qG[e]-r.qG[i];
double zb[qz];
q6 spare=r.Qj-r.value.qh;
zb[i]=insert(r.at(i-1),r.at(e));
double qk=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
q6 ql=zp(r.qG[i]-r.qG[j],load);
zb[j]=ql<=spare?insert(r.at(j-1),u)-ql*zm:-1e80;
qk=max(qk,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
q6 ql=zp(load,r.qG[j+len]-r.qG[e]);
zb[j]=ql<=spare?insert(u,r.at(j+len))-ql*zm:-1e80;
qk=max(qk,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qk) sum+=exp((zb[j]-qk)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z8()*sum)-zb;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zE(qD a,qD b,bool qg,double qb){
if(a==b||qw()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qz],ib[qz];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qT(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qz]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qw()>=qb)return;
int q0=qZ.size();
qd.clear();
for(auto Q6:qT){
int x=Q6.x,y=Q6.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zN=qg?n-1-k:k;
if(zN<Lo[u]||zN>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zu q5=zw[u];
if(qg) swap(q5.zD,q5.zZ);
if(index[i]<q0){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zD+q5.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zD*q5.zZ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qT.swap(qd);
}
zh(qZ,qe,qb,qg);
}
void bridge(zM& r,double temp){
int k=zq(n),u=r.qI[k];
bool qg=zq(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zq(adj.size()),zq(adj.size()))],j=r.zN[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO qk{};
Sol pick;
double zJ=temp*log(z8());
auto qH=[&](zO m){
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
qH({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qH({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qH({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qH({j,k+1-h,k+1-h,k+1});
}
}
if(qk.end) r.apply(qk,pick);
}
void Za(zM& qV,double qb,int qp){
double begin=qw();
if(qb<=begin)return;
bool qX=!zo&&z5.qh>=qj-qj/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zo&&qi) heat*=.48;
if(!zo&&qi&&!qp) heat=.094/n;
if(!qX&&!zo&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qD checkpoint=qV.qI;
qV.Qj=qX&&qp%3!=0?qj+qj/500:qj;
for(;;){
double t=(qw()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zo?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qX){
qD qa=ans;
zE(qa,qV.qI,qp&1,min(qb,qw()+.006));
zE(checkpoint,qV.qI,!(qp&1),min(qb,qw()+.006));
checkpoint=qV.qI;
nextJoin+=.16;
}
qV.qv=5+200*t*t*t;
if(t>.83&&qV.value.qh>qj) qV=zM(ans);
if(t>.83) qV.Qj=qj;
if(!qX&&!zo){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QU(qV,temp*.92);
}
for(int q5=0,ze=qX||zo?1024:448;q5<ze;++q5){
zO move=propose(qV);
if(!move.end)continue;
Sol qY;
double zv=temp*log(z8());
if(qV.test(move,zv,qY)>zv) qV.apply(move,qY);
}
}
}
qD Qo(qD ref,int qC,int qy,bool qO,double zZ,
double bias,double qb,bool zT=false){
using zL=uint64_t;
if(qw()>=qb||int(ref.size())!=n)return{};
if(qO) reverse(ref.begin(),ref.end());
int loc[qz],rel[qz],Qb[qz];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qO?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qC,qO?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qO?zr[v][u]:zr[u][v];
return n*(e.qq/qn-rho*e.zx);
};
double row[qz]={},col[qz]={};
for(int q5=0;q5<4&&bias>0;++q5){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q5&1)?b:a,v=(q5&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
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
struct Ze{int u,zd;};
struct End{double qM;int u,zd;};
struct Group{zL qB;End qk,qt;};
vector<Ze> history;
history.reserve(2*qy*n);
vector<Group> qA,qd;
const End empty{-1e80,n,-1};
qA.push_back({(zL(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qy*(4*qC+8)) size*=2;
vector<int> QZ(size,-1),qx(size,-1);
vector<zL> keys(size);
qd.reserve(qy*(qC+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zV;
int Qc=0;
if(zT){
qZ.reserve(n*qy+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qy*4));
list.reserve(qy*(qC+2));
zV.resize(qy*(qC+2)+1);
}
const double Zd=(qO?-1.:1.)*n*zZ*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qw()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zL need[64]={},zl[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zl[max(0,Qb[u]-k)]|=zL(1)<<p;
for(int a:(qO?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qA){
zL z1=full&~g.qB;
zL qu=z1&released;
if(!(g.qB&1)) qu&=1;
for(int d=0;d<qC&&qu;++d){
zL Qk=z1&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qu&=Qk;break;}
}
if(!qu)continue;
const double* a=&q3[g.qk.u*(n+1)];
const double* b=&q3[g.qt.u*(n+1)];
zu crossed;
while (qu){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zL bit=zL(1)<<p;
z1^=bit;
if(qu&bit){
qu^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qM+a[u],t=g.qt.qM+b[u];
double value=max(s,t)-Zd*zp(crossed,zw[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zd:g.qt.zd};
zL zc=(g.qB|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&qd[QZ[h]].qB!=zc) h=(h+1)&(size-1);
if(qx[h]!=k){
qx[h]=k;
keys[h]=zc;
QZ[h]=int(qd.size());
qd.push_back({zc,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qM>e.qk.qM){e.qt=e.qk;e.qk=end;}
else if(end.qM>e.qt.qM) e.qt=end;
}
if(zT) list.push_back({Qc+int(&g-qA.data()),u,QZ[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qy){
nth_element(qd.begin(),qd.begin()+qy,qd.end(),
[](const Group& a,const Group& b){return a.qk.qM>b.qk.qM;});
if(zT){
zL Qd=(zL(1)<<qC)-1;
for(int i=qy;i<int(qd.size());++i) if(qd[i].qB==Qd){
swap(qd[i],qd[qy-1]);
break;
}
}
qd.resize(qy);
}
if(zT){
int q0=qZ.size();
qZ.resize(q0+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qx[h]!=k)return{};
zV[QZ[h]]=q0+i;
}
int it=0;
for(int j=Qc;j<q0;++j){
Node& qF=qZ[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zc];
if(to<0)continue;
int u=x.u;
zu q5=zw[u];
if(qO) swap(q5.zD,q5.zZ);
qZ[to].zD=qF.zD+q5.zD;
qe.push_back({u,to,qF.zD*q5.zZ,0});
}
qF.end=qe.size();
}
Qc=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.qk);
if(g.qt.qM>-1e75) save(g.qt);
}
qA.swap(qd);
}
qD qc;
for(int i=qA[0].qk.zd;i>=0;i=history[i].zd) qc.push_back(history[i].u);
if(!qO) reverse(qc.begin(),qc.end());
qP(qc);
if(zT&&qw()<qb) zh(qZ,qe,qb,qO);
return qc;
}
void bandSearch(qD zf,int w,double qb){
if(qw()>=qb||zf.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qz],qK[qz];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qw()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qK[j-left]=qB;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qu=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qu|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
q6 zD=qZ[id].zD;
unsigned q2=(qB&1)?qu&~qB:qu&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qK[j]&~qB)continue;
int u=zf[left+j],zc=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=qZ.size();
qZ.push_back({zD+zw[u].zD,INF,0,0});
qd.push_back(zc);
}
qe.push_back({u,lookup[zc],zD*zw[u].zZ,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(qZ,qe,qb);
}
void remix(const qD& qc,double qb,int Qt){
qD zg[2];
int run=1+zq(6),QR=0;
for(int u:qc){
if(!zq(run)) QR^=1;
zg[QR].push_back(u);
}
Qp(zg[0],zg[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qw()<qb&&qa.qh>qj;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z2;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zq(i+1)]);
}
qD qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qh>qj) qP(qW(qc,back,0));
}
for(int it=0;qa.qh>qj&&qw()<qb;++it){
if(!q8.empty()){
zM work(q8);
work.zY(min(qb,qw()+.08),12);
if(qa.qh>qj) bandSearch(q8,4,qb);
if(qa.qh>qj&&qw()<qb)
Qo(q8,14+it%3*5,160,it%2,1e11,0.,min(qb,qw()+.25),true);
if(qa.qh<=qj)return;
for(int t=0;t<4&&qw()<qb;++t) remix(q8,qb,0);
}
if(qa.qh<=qj)return;
qD qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z2[u]:pre[u];
if(!q2.empty()) qs[u]=q2[zq(q2.size())];
}
qD qc=contract(qs,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qD qY=qW(qc,dir,0);
qP(qY);
if(qa.qh<=qj)return;
if(!qY.empty()&&qw()<qb){
zM repair(qY);
repair.zY(min(qb,qw()+.04),8);
}
}
}
}
qD bundles(const qD& Qd,double jitter,bool inverse){
struct Block{
qD qc;
int rel,Qb;
double center;
bitset<qz> in,qS,qd;
};
vector<Block> q9(n);
int zU[qz],Qq[qz];
for(int k=0;k<n;++k){
int u=Qd[k];
zU[u]=u;
Qq[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qS=q4[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zr[u][v].qq/max(1.,Q+88000.*(n-1))-zr[u][v].zx*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qM=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zA=qM-.5*(row+col);
double zI=zA+.27*qM+jitter*(z8()-.5);
zI-=.12*abs(Qq[u]-Qq[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qS=pre;x.qd=z2;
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
return qW(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qw()>=stop)return;
double begin=qw();
int tries=0;
static int ban[qz][qz];
static int qx=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qz]={},in[qz]={};
auto w=[&](int u,int v){
Link z=zr[u][v];return z.qq*denom-z.zx*rho;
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
int Qh[qz]={},Zc=0;
qD qA=ans;
double qS=qa.q1();
static float ql[qz][qz];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)ql[i][j]=w(i,j);
static float qr[qz][qz];
vector<pair<int,int>> touched;
auto ze=[&](const qD& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;ql[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qA[k-1],v=qA[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;ql[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q7=6;
zM Qz(ans);
double QC=0;
while(qw()<stop){
double rent=0;
if(QW>1){
qS=Qz.value.q1()-QC;
rent=(QW-1)*zm*clamp(6.2*(stop-qw())/(stop-begin)-.54,0.,1.);
}
zM r=Qz;
double z0=QC,zS=0;
qD branch;
double zB=-1e90;
double zz=qa.q1();
++tries;++qx;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zq(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zq(2);
double zt=qn*(.3+z8())*(1.25-.82*(qw()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zq(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zN[list[zq(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zq(n+1-l);
if(zq(2))cut+=l;
}
for(int z=op==1?2+zq(14):0;z>0;--z){
int k=1+zq(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qv=3;
if(n>24&&tries%37==8&&qw()+.008<stop){
auto twist=[&](){
struct C{int a,b,d,t;double qq;};
C top[9]={};
int cnt=0;
for(int m=2;m<=min(7,n-1);m++){
int a=clamp(cut-zq(m+1),0,n-m),b=a+m;
int x=r.at(a),y=r.at(b-1),l=r.at(a-1),h=r.at(b);
zu X=r.qG[b]-r.qG[a];q6 dc=0;
double adjust=0;
for(int j=a+1;j<b;j++){
int u=r.at(j-1),v=r.at(j);
adjust+=ql[v][u]-ql[u][v];
dc+=zp(r.qG[j]-r.qG[a],zw[v]);
}
auto qH=[&](int i,int j,int k,int t,double g,q6 c){
if(Qz.value.qh+c>qj)return;
g-=c*(zm+rent);
if(g<-.21/n||(cnt==9&&g<=top[8].qq))return;
int z=min(cnt,8);
while(z&&g>top[z-1].qq){top[z]=top[z-1];z--;}
top[z]={i,j,k,t,g};cnt=min(9,cnt+1);
};
for(int d=0;d<=n;d++){
if(d>=a&&d<=b)continue;
if(d<Lo[y]||d-m+1>Hi[y])continue;
int p=r.at(d-1),q=r.at(d);
double g=adjust+ql[l][h]+ql[p][y]+ql[x][q]-ql[l][x]-ql[y][h]-ql[p][q];
q6 dcost=dc+(d<a?zp(r.qG[a]-r.qG[d],X):zp(X,r.qG[d]-r.qG[b]));
qH(a,b,d,0,g,dcost);
if(d+m<=n&&(d+m<a||d>b)){
int A=min(a,d),B=max(a,d);
zu left=r.qG[A+m]-r.qG[A],mid=r.qG[B]-r.qG[A+m],right=r.qG[B+m]-r.qG[B];
int v=r.at(d+m-1),t=r.at(d+m);
double z=adjust+ql[l][q]+ql[v][h]+ql[p][y]+ql[x][t]-ql[l][x]-ql[y][h]-ql[p][q]-ql[v][t];
qH(a,b,d,1,z,dc+zp(left,mid+right)+zp(mid,right));
}
}
}
for(int i=0;i<cnt;i++){
auto [a,b,d,t,g]=top[i];
qD q=qA;
reverse(q.begin()+a,q.begin()+b);
if(t)swap_ranges(q.begin()+a,q.begin()+b,q.begin()+d);
else if(d<a)rotate(q.begin()+d,q.begin()+a,q.begin()+b);
else rotate(q.begin()+a,q.begin()+b,q.begin()+d);
Sol v=eval(q);
if(v.qh<=qj&&v.q1()-ze(q)>max(zB,qS-.125/n)){
qP(q);zB=v.q1()-ze(q);zS=ze(q);branch=move(q);
}
}
};
twist();
}
if(QW>1||(!narrow&&zq(8))){
struct Q9{
zM r;
int Qk;
double qv;
};
struct Pick{
zO m;Sol v;
int qd,who,u,vv;
double qM,tax;
};
vector<Q9> qT,QD;
qT.reserve(10);QD.reserve(10);
qT.push_back({Qz,cut,QC});
double QV=.81+.14*z8();
int Qi=4+zq(4);
static int Qa[qz][qz];
for(int z=0;z<min(Qv,17)&&qw()<stop;z++){
Pick top[10];int num=0;
double qo=qS-.24/n;
for(int j=0;j<int(qT.size());j++){
auto& qF=qT[j];auto& p=qF.r;
int k=qF.Qk;
Qa[p.at(k-1)][p.at(k)]=qx;
double zf=p.value.q1()-qF.qv;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qx)return;
q6 Qe=mode==0?0:zp(p.qG[b]-p.qG[a],p.qG[d]-p.qG[b]);
if(mode&&p.value.qh+Qe>qj)return;
double q=zf+ql[l][y]+ql[m][t]+ql[h][x]-ql[l][x]-ql[m][y]-ql[h][t]-Qe*zm;
double val=q+QV*loss(u,v)-rent*(p.value.qh+Qe-Qz.value.qh);
if(val+.3*zt<=qo)return;
val+=.3*zt*z8();
if(val<=qo)return;
int zN=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zN=r;break;}
if(zN<num&&val<=top[zN].qM)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qh+Qe,p.value.qe+zr[l][y]+zr[m][t]+zr[h][x]-zr[l][x]-zr[m][y]-zr[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qv+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zN==num)num=min(num+1,Qi);
while(zN&&top[zN-1].qM<val){top[zN]=top[zN-1];zN--;}
top[zN]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qo=top[num-1].qM;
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
if(zo)enumerate(integral_constant<int,0>{});
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qT[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qM=p.v.q1()-p.tax-rent*(p.v.qh-Qz.value.qh);
if(qM>max(zB,qS-.16/n)){zB=qM;branch=row.qI;zS=p.tax;}
}
if(qa.q1()>zz+1e-12)break;
qT.swap(QD);
}
}else
for(int t=0;t<Qv&&qw()<stop;t++){
zO qk{};
Sol qY;
double high=-1e9,zv=-(t?.62:.48)/n;
int qd=-1;
double zd=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zO QT{};
double bias=.019/n;
auto qH=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qx||ban[y][q]==qx)return;
double zA=ql[l][u]+ql[y][q]-ql[l][x]-ql[z][q];
if(b==c)zA+=ql[z][x]-ql[y][u];
else zA+=ql[z][r.qI[b]]+ql[r.qI[c-1]][x]-ql[y][r.qI[b]]-ql[r.qI[c-1]][u];
zu X=r.qG[b]-r.qG[a],Y=r.qG[c]-r.qG[b],Z=r.qG[d]-r.qG[c];
q6 dc=zp(X,Y+Z)+zp(Y,Z);
q6 qh=r.value.qh+dc;
if(qh>r.Qj)return;
double qq=zA-zm*(dc+3*(max(0LL,qh-qj)-max(0LL,r.value.qh-qj)));
if(qq<=zv)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qx)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qI[b]]==qx||ban[r.qI[c-1]][x]==qx)return;
check(z,r.qI[b],a+d-c);check(r.qI[c-1],x,a+d-b);
}
double qm=qq+min(floorGap,weak)*credit+zt*z8();
Sol v;
if(qm+bias<high||qm<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qm>zd){
third=qt;qt=zd;zd=qm;QT=m;ins=v;send=carry;
}else if(qm>qt){third=qt;qt=qm;}
else third=qm;
};
const int H=close?2:zq(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zc)return;
Qh[i]=Zc;zd=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qH({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qH({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qH({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
qH({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qH({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qH({a,a+2,b,b+2});
if(!close){qH({a,a+1,b,b+2});qH({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qH({a,a+1,b,b+i});
qH({a,a+2,b,b+i});
if(b-a>i){qH({a,a+i,b,b+1});qH({a,a+i,b,b+i});}
}
}
}
}
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qt+(close?0:zd-third)));
if(merit>high){
high=merit;qk=QT;qY=ins;qd=send;
zv=max(zv,high-bias-floorGap*credit-zt);
}
}
};
++Zc;
int rad=narrow?17:close?7:zq(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zN[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zN[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qx;
auto [a,b,c,d]=qk;
auto qv=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z0-=qv(a)+qv(b)+qv(d)+(b==c?0:qv(c));
r.apply(qk,qY);
z0+=qv(a)+qv(a+d-c)+qv(d)+(b==c?0:qv(a+d-b));
if(qa.q1()>zz+1e-12){break;}
if(t>=1&&r.value.qh<=qj&&r.value.q1()-z0>zB&&r.value.q1()-z0>qS-.175/n){
zB=r.value.q1()-z0;zS=z0;branch=r.qI;
}
if(r.value.q1()<zz-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zE(ans,r.qI,zq(2),stop);
bool win=qa.q1()>zz+1e-12;
if(win){zW=0;q7=max(6,q7-2);}
else if(++zW%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zB>qS?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qA=ans;Qz=zM(ans);QC=ze(ans);qS=qa.q1()-QC;
}else if(zB+zS>zz-.86/n&&zB>qS+drift*log(z8())){
qA=move(branch);qS=zB;QC=zS;Qz=zM(qA);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zq(n-1),u=qA[j-1],v=qA[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=ze(qA);qS=Qz.value.q1()-QC;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qw()+.75,zJ*.35));
if(!qi) QB(min(hard*.2,qw()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=hard-.02;
if(range>=n*95&&(qi||zo))qf=min(qf,qw()+.61);
if(qa.qh>qj) rescue(hard);
if(qa.qh>qj||qw()>=qf)return;
QQ();
if(qi){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zo){
for(int t=0;t<3&&!Qm&&qw()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qP(matching(denom,0.,0.,min(qf*.30,qw()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qm)return;
zM Zb(ans);
Zb.zY(min(qf,qw()+.14),16);
if(zo&&qi) zK(min(qf,qw()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zB=!qi&&z3<75*n;
qD Qg=q8;
if(!qi&&z5.qh<qj-qj/200){
for(int q5=0;q5<4&&qw()<qf*.13;++q5){
qD qc=bundles(q5<2?q8:ans,.02+q5*.019,q5%2);
if(eval(qc).qh>qj)continue;
zM zy(qc);
qP(qc);
zy.zY(min(qf,qw()+.023),5);
zE(ans,zy.qI,q5%2,min(qf,qw()+.012));
}
}
double QX=qa.q1();
int zW=0;
for(int qp=0;qw()<qf;++qp){
if(qa.q1()>QX+1e-8){QX=qa.q1();zW=0;}
else ++zW;
if(zW>=5&&qw()>.94&&(n<=68||z3<=9*n))break;
bool qX=!zo&&z5.qh>=qj-qj/200;
if(zB&&!qX&&qw()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qi=min(qp%3==0?620:470,148000/n);
qD zy=Qo(ans,w,Qi,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qw()+.50),true);
if(eval(zy).qh<=qj){
zM tune(zy);
tune.zY(min(qf,qw()+.03),5);
}
}
if(!qi&&qw()<qf){
int w=qX?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qw()+(qX?.25:.12)));
}
if(qX&&!qi&&qw()<qf){
int qC=qp%3==0?14:qp%3==1?21:10;
int qy=min(520,106000/n);
Qo(qp%3==0?q8:ans,qC,qy,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qw()+.49),true);
}
if(qp&&!qi){
double qb=min(qf,qw()+.035);
for(int k=0;k<3&&qw()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zo&&qi&&qp) zK(min(qf,qw()+.15));
qD old=ans;
qD qc=ans;
if(qp%4==2&&(qX||qi||qp>4)){
qD qt=(!qX&&!qi)?
bundles(q8,.1,zq(2)):qW(q8,zq(2),.6+z8()*2.);
Sol v=eval(qt);
if(v.qh<=qj){
qP(qt);
qc=move(qt);
} else if(qX) qc=q8;
}
if(qp&&qi&&qp%3==1){
qD qt=matching(max(1,Q+qa.qe.qq),zo?0.:5.,.02*z8(),min(qf,qw()+.12));
if(eval(qt).qh<=qj){
qP(qt);
qc=move(qt);
}
}
zM work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qi) slice*=.45;
if(zB&&!qX) slice*=.68;
double reserve=qi?0.:.10;
Za(work,min(qf-reserve,qw()+slice),qp);
if(!qi&&qw()<qf){
double qb=min(qf,qw()+.050);
zE(ans,work.qI,qp&1,qb);
zE(ans,Qg,!(qp&1),qb);
zE(ans,old,qp&1,qb);
Qg=work.qI;
}
if(qw()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.zY(min(qf,qw()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qh<=qj)Zf(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
