#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zb = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qz = 501;
constexpr zb INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zJ = 4.30;
double qy(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zr(int count){ return (uint64_t(rng())*count)>>32; }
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
zb qT(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zb value=0;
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
int qp=0,zu=0;
Link operator+(Link b) const{ return{qp+b.qp,zu+b.zu}; }
Link operator-(Link b) const{ return{qp-b.qp,zu-b.zu}; }
};
struct zw{
zb zB=0,zZ=0;
zw operator+(zw b) const{ return{zB+b.zB,zZ+b.zZ}; }
zw operator-(zw b) const{ return{zB-b.zB,zZ-b.zZ}; }
};
zb zD(zw a,zw b){ return b.zB*a.zZ-a.zB*b.zZ; }
int n,Q,Lo[qz],Hi[qz];
zb qj,zh;
double zn;
zw zo[qz];
Link zp[qz][qz];
qF pre[qz],z2[qz],topo;
bitset<qz> q0[qz],succs[qz];
bool qi=true,zm=true;
struct Sol{
zb qg=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qp))) - qg*zn - qe.zu*rho;
}
bool beats(const Sol& qt) const{
if(qg==INF)return false;
if(qg>qj||qt.qg>qj)return qg<qt.qg;
return za()>qt.za()+1e-13;
}
};
Sol qa,z5;
qF ans,q7;
bool readProblem(){
n=zq.qT();
if(n<1||n>=qz)return false;
zb Q5=zq.qT();
qj=zq.qT();
zn=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qT(true);
zo[i]={zq.qT(),zq.qT()};
zh+=Q5*zo[i].zZ+zq.qT()*zo[i].zB;
if(zD(zo[i],zo[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qp=zq.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zu=zq.qT(true);
int m=zq.qT();
qi=(m==0);
while (m--){
int u=zq.qT()-1,v=zq.qT()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qT()-1;
Hi[u]=zq.qT()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q0[u].count()));
for(int v:z2[u]){
q0[v]|=q0[u];
q0[v].set(u);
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
Sol value{zh,{}};
zb context=0;
bitset<qz> Qj;
int q4=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qg+=context*zo[u].zZ;
context+=zo[u].zB;
value.qe=value.qe+zp[q4][u];
q4=u;
}
return value;
}
void qR(const qF& qc){
Sol v=eval(qc);
if(v.qg<z5.qg){
z5=v;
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
vector<int> qJ(n),qu(n),q6(all+1);
vector<zb> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qu[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q6[qB]=q6[qB&(qB-1)]+zo[__builtin_ctz(qB)].zB;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qu[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q6[qB]*zo[u].zZ);
}
}
qF zz;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qu[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qJ[u]&~qB)&&tail[qB]==tail[qd]+q6[qB]*zo[u].zZ){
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
auto dfs=[&](auto&& visit,int z4,Sol cur,int qN)->void{
if((++calls&4095)==0&&qy()>zJ*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qR(zz);
return;
}
for(int s=qu[zz.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zb qg=cur.qg+q6[z4]*zo[u].zZ;
if(qJ[u]&~z4||qg+tail[qd]>qj)continue;
zz.push_back(u);
visit(visit,qd,{qg,cur.qe+zp[qN][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qF qW(const qF& hint,bool qh,double focus){
vector<int> Qa(n),rel(n),QG(n),qP(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qa[u]=qh?n-1-Lo[u]:Hi[u];
++QG[Qa[u]];
qP[u]=(qh?z2[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QG[i];
QG[i]=i+1-zA;
}
qF result;
int q4=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qa[u]>bound)continue;
Link zQ=qh?zp[u][q4]:zp[q4][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qp/qm-rho*zQ.zu)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qh?pre[pick]:z2[pick])) --qP[v];
for(int j=i+1;j<Qa[pick];++j) --QG[j];
result.push_back(pick);
q4=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qh=false){
qF qs(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qw)->bool{
for(int v:(qh?pre[u]:z2[u])) if(Qc[v]!=qw){
Qc[v]=qw;
if(qs[v]<0||self(self,qs[v],qw)){
qs[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qs;
}
qF contract(qF qs,bool qh,bool& unique){
vector<zw> size(zo,zo+n);
vector<qF> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qF qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
zb zy=u<0?0:zD(size[u],size[v]);
if(u<0||(qh?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qV:q8[qs[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qh) reverse(qV.begin(),qV.end());
return qV;
}
void Qr(const qF& a,const qF& b,double zk,int Qv){
if(a.empty()||b.empty()||qy()>=zk)return;
const qF* ze[2]={&a,&b};
int QS[qz],where[qz],qJ[qz]={};
int count[2]={int(a.size()),int(b.size())};
zb zB[2][qz]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QS[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zo[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zb qI; int u,to; };
struct Cell{
zb low=INF;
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
int u=(*ze[s])[index],to=at+(s?1:stride);
if(zN<Lo[u]||zN>Hi[u]||qJ[u]>zN-index||grid[to].low==INF)continue;
zb qq=zo[u].zZ*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qq);
state.move[state.qP++]={qq,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zb Qw=qj-zh-grid[0].low;
qF qc;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qw<0)return;
vector<array<double,2>> value(zA);
double zH=1,low=1,high=0;
for(int it=0;it<Qv&&qy()<zk;++it){
double qm=max(1,Q+qa.qe.qp);
auto zQ=[&](int u,int v){ return zp[u][v].qp/qm-zp[u][v].zu*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qP ? -1e100:0.;
for(int h=0;h<zc.qP;++h)
future=max(future,zQ(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qI*zn;
}
}
int q4=n;
zb qL=Qw;
qc.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zQ(q4,cell.move[1].u)>value[at][0]+zQ(q4,cell.move[0].u);
if(cell.move[k].qI>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qI;
q4=x.u;
qc.push_back(q4);
at=x.to;
}
qR(qc);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qp==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zl,const qF& qd){
int a[3][qz],l[3]={},id[qz],at[qz],need[qz][3]={};
zb sum[3][qz]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zl[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zo[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zZ=1;
for(int pass=0;pass<9&&qy()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qy()>zJ*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zb t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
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
qk-=(t-zo[u].zB)*zo[u].zZ*zn*zZ;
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
if(r.qg>qj){zZ*=10;continue;}
if(zZ>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qK[2][qz],QX=1;
bool pr;
template<class F>void QB(F c,double Qy,int Qv,double q4){
double QZ[2][qz]={};
for(int h=0;h<Qv&&qy()<q4;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qy;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qK,QZ,sizeof QZ);
}
void braid(qF zl,const qF& qd,int qx,double zZ,double qb,bool rev,double Q3){
int m=zl.size();
if(m<2||m>96||qy()>=qb)return;
int nx[qz],id[qz],Qa[qz],Qg[qz],Qu[qz]={};
qF ze[96];
zw suf[qz];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zl[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q4=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q4;id[u]=i;
Qa[u]=rev?n-1-Lo[u]:Hi[u];
Qg[u]=rev?n-1-Hi[u]:Lo[u];
zw a=zo[u];if(rev)swap(a.zZ,a.zB);
suf[u]=suf[q4]+a;Qu[u]=Qu[q4]+1;q4=u;
}
}
static zb D[qz][qz],qI[qz][qz];
static double link[qz][qz];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zb zd=zh;
for(int i=0;i<m;i++)for(int u:ze[i]){
zd+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].zZ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q0[x])[y]||Qg[x]>=Qa[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].zZ;
};
zb x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zd+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qp/qm-e.zu*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q0[j][i]:q0[i][j])||Qg[i]+1>Qa[j]||Qg[j]>Qa[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qz][qz],Z[qz][qz],P[qz][qz];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zn*n*zZ;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q0[p])[q]||Qg[p]+1>Qa[q]||Qg[q]>Qa[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qN,q4;zb qq;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qN,u;};
vector<Record> hist;hist.reserve(2*qx*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.QA[i]=ze[i][0];
vector<State> qS(1,first),zI;
int size=1;while(size<2*m*qx)size*=2;
vector<int> qw(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qx);
uint64_t QO[qz],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QO[i]=zv;}
double Q7=zZ*zn;
double bias[qz];
for(int u=0;u<n;u++)bias[u]=log(Qu[u])*Q3/n;
for(int k=0;k<n;k++){
if(qy()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.QA;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qa[a[i]]<=k){
if(Qh!=-1||Qa[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qg[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qu[a[id[v]]]>=Qu[v]){ok=false;break;}
if(!ok)continue;
zb c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qq+c<=qj?p.top.val+link[p.top.q4][u]:-1e90;
double y=p.alt.qq+c<=qj?p.alt.val+link[p.alt.q4][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Q7+bias[u]-hold,q.qN,u,q.qq+c};
uint64_t key=p.key^QO[u];
int h=key&(size-1);
while(qw[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qw[h]!=k){
qw[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qx){
nth_element(buf.begin(),buf.begin()+qx,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qx);
}
zI.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zI[j];
t=qS[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qN,e->q4});e->qN=hist.size()-1;
}
}
if(efit&&k>=2&&k%2==0){
for(auto& t:zI){
auto l=t.top;
int u=l.q4;
int back=hist[l.qN].qN;
if(back<0)continue;
int v=hist[back].u;
double qk=t.alt.val;
int words[14],zR=0,qU=-1;
zw Qn;zb qg=0;
for(int d=1;d<=10&&back>=0&&k-d>=Qg[u];d++){
int w=hist[back].u;if(Qa[w]<k+1-d||(rev?succs[u]:q0[u])[w])break;
Qn=Qn+zo[w];
words[d-1]=w;
back=hist[back].qN;
int a=back<0?n:hist[back].u;
zb dc=rev?zD(zo[u],Qn):zD(Qn,zo[u]);
if(l.qq+dc>qj)continue;
double qA=l.val+link[a][u]+link[u][w]-link[a][w]-link[v][u]-dc*Q7;
if(qA>qk){qk=qA;zR=d;qU=back;qg=l.qq+dc;}
}
if(!zR||hist.size()+zR+2>9000000)continue;
hist.push_back({qU,u});
for(int a=zR-1;a>=0;a--)hist.push_back({int(hist.size())-1,words[a]});
End e{qk,int(hist.size())-1,v,qg};
if(qk>t.top.val){t.alt=t.top;t.top=e;}else t.alt=e;
}
}
qS.swap(zI);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qF qc;
for(int k=e.qN;k>=0;k=hist[k].qN)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QJ(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qW(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qg<=qj;
if(smallProblem())return true;
qF qs=cover();
qF qd(n,-1),zl;
for(int u=0;u<n;++u){
if(qs[u]<0) zl.push_back(u);
else qd[qs[u]]=u;
}
if(zl.size()==1)return qa.qg<=qj;
if(zl.size()==3&&weave(zl,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zl.size()>=4&&int(zl.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zl.size();
int qx=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qy()<1.6;z++){
braid(zl,qd,z?qx:qx/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zl.size()==2){
qF ze[2];
for(int s=0;s<2;++s)
for(int u=zl[s];u>=0;u=qd[u]) ze[s].push_back(u);
Qr(ze[0],ze[1],min(zJ*.65,qy()+.25),22);
}
if(zm)return false;
qF z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qy()<zJ*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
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
qF qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qg==qj&&unique)return true;
if(v.qg>qj){
qR(qW(qc,back,0));
qR(qW(qc,!back,0));
}
if(qa.qg<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zD(zo[x],zo[y])>0;});
qR(qW(ql,false,0));
qR(qW(ql,true,0));
return false;
}
bool Qp=false;
qF matching(double qm,double zZ,double noise,double qb,const vector<qF>& pieces={}){
const bool q3=!pieces.empty();
int m=q3?int(pieces.size()):n+1;
auto expand=[&](const qF& qd){
qF qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q3) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qq=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qq(u,v)=1e10;continue;}
if(q3){
Link e=zp[pieces[u].back()][pieces[v].front()];
qq(u,v)=rho*e.zu-e.qp/qm;
continue;
}
double w=rho*zp[u][v].zu-zp[u][v].qp/qm;
if(u<n&&v<n){
if(q0[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zZ*max(0LL,-zD(zo[u],zo[v]))*zn;
}
qq(u,v)=w+noise*z8()/n;
}
vector<int> zU(m,-1),qd(m,-1),qN(m);
vector<double> zi(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zt=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zF=-1;
double zR=0;
while (u!=-1){
double zd=u==QI?0:zR-qq(u,qd[u])+zi[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qq(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qN[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zU[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zt+1e-12)return false;
zR=qD[v];
done[v]=1;
zF=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qD[j]-zR;
while (zF>=0){
u=qN[zF];
zU[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qy()>=qb)return{};
if(!augment(row))return{};
}
if(zm&&zZ==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q3) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qx)->void{
if(qy()>=qb||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qq(i,qd[i]);
double Q2=log(qm)-1.+Q/qm-sum-z5.qg*zn;
if(Q2<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qz> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> Qz;
for(int u=i;!Qj[u];u=qd[u]){
Qj.set(u);
++size;
if(!locked[qd[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qR(expand(qd));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zi;
int QN=0;
for(int u:cycle){
if(qy()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zt=qq(u,v)-zi[v]+Q2-qa.za();
if(augment(u,zt)) dfs(dfs,Qx+1);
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
if(complete&&!q3&&leafBound<=qa.za()+1e-11)
Qp=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z6(m,-1);
int zj=0;
for(int i=0;i<m;++i) if(z6[i]<0){
for(int j=i;z6[j]<0;j=qd[j]) z6[j]=zj;
++zj;
}
priority_queue<Join> Q4;
auto qO=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q4.push({qq(u,y)+qq(v,x)-qq(u,x)-qq(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zj>1){
if(qy()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zj;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zK(double qb){
if(n<12)return;
vector<double> z7(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qy()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zp[u][v].qp/qm-rho*zp[u][v].zu);};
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
vector<qF> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qR(matching(qm,0.,0.,min(qb,qy()+.014),QP));
}
}
struct Node{
zb zB,zX;
int begin,end;
};
struct Edge{
int u,to;
zb qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qg<=qj&&upperLog<=qa.za()+1e-11;
}
void zg(vector<Node>& qZ,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QM=[&](const qF& zz,zb=INF){
if(qM) qR(qF(zz.rbegin(),zz.rend()));
else qR(zz);
};
int end=qZ.size()-1;
qZ[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qE=qZ[i];
int qR=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(qZ[x.to].zX==INF)continue;
x.qI+=qZ[x.to].zX;
qE.zX=min(qE.zX,x.qI);
qe[qR++]=x;
}
qE.end=qR;
for(int j=qE.begin;j<qE.end;++j) qe[j].qI-=qE.zX;
}
if(qZ[0].zX>=INF)return;
const zb Ql=qj-zh-qZ[0].zX;
qF qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qI) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QM(qc,qj-Ql);
if(Ql<0)return;
vector<zb> QH(qZ.size(),INF);
QH[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qE=qZ[i];
int begin=qE.begin;
qE.begin=z4;
if(QH[i]<=Ql) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zb qq=QH[i]+x.qI;
if(qq>Ql)continue;
QH[x.to]=min(QH[x.to],qq);
qe[z4++]=x;
}
qE.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zb lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zE=[&](int u,int v){
if(qM) swap(u,v);
return zp[u][v].qp/qm-rho*zp[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qy()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qy()>=qb)return;
const auto& qE=qZ[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zE(x.u,qe[p].u));
x.value=qk-lambda*zn*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zb zP=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qE=qZ[i];
int Qo=qE.begin;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qk){qk=d;Qo=p;}
}
const auto& x=qe[Qo];
zP+=x.qI;
qp+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zb left=Ql;
qc.clear();
int q4=n;
for(int i=0;i!=end;){
const Node& qE=qZ[i];
int Qo=-1;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zE(q4,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
Qo=p;
}
}
auto& x=qe[Qo];
qc.push_back(x.u);
left-=x.qI;
q4=x.u;
i=x.to;
}
QM(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zn*(double(Ql)-qj-lambda*zP+(lambda-1)*Ql);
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
const double q1=log(qm)-1.+Q/qm-(qj-Ql)*zn;
double zF=qa.za()-q1;
struct Label{ double zE; zb money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qN,zb cash,double qA)->void{
if((++calls&2047)==0&&(qy()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qA>zF+1e-12){
QM(qc);
zF=qa.za()-q1;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qZ[qE].begin;p<qZ[qE].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zE(qN,x.u)+x.value;
if(qA+value+(lambda-1)*cash*zn<=zF+1e-12)continue;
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
zb rest=cash-x.qI;
double zG=qA+zE(qN,x.u)-x.qI*zn;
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
void QC(double qb){
using Set=bitset<qz>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qx=0;
for(int u=0;u<n;++u) qx+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qx);
}
if(peak>32&&n>20){
qF qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qz];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qS(1),zI;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qw(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qF qL;
int Qa=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qa;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zI.clear();
int QT=qZ.size();
for(const auto& p:qS){
if((zd&255)==0&&(qy()>qb||qe.size()>680000||qZ.size()>240000))return;
qZ[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qa;++j) if(!p.z4[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q0[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qw[h]==k&&zI[table[h]].z4!=add) h=(h+1)&65535;
if(qw[h]!=k){
if(zI.size()>=25000)return;
qw[h]=k;
table[h]=int(zI.size());
zI.push_back({add,key});
qZ.push_back({qZ[zd].zB+zo[u].zB,INF,0,0});
}
qe.push_back({u,QT+table[h],qZ[zd].zB*zo[u].zZ,0});
}
qZ[zd].end=int(qe.size());
++zd;
}
if(zI.empty())return;
qS.swap(zI);
}
if(qy()<qb&&qS.size()==1) zg(qZ,qe,qb,false,true);
}
struct zO{
int Q1,Q6,QL,end;
};
struct zM{
qF qH;
int zN[qz];
zw zf[qz];
Sol value;
double qv=0;
zb Ql;
explicit zM(qF zz):qH(move(zz)),value(eval(qH)),Ql(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zN[u]=k;
zf[k+1]=zf[k]+zo[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q9(zO m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zN[v]>=b&&zN[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zN[v]>=b&&zN[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qH[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qH[k]])return false;
}
return true;
}
double test(zO m,double qn,Sol& qY,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qi&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zb Qf=0;
if(!zm){
zw left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qf=zD(left,middle+right)+zD(middle,right);
}
zb qg=value.qg+Qf;
if(qg>Ql)return qn;
int QA=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zy=zp[QA][u]+zp[y][tail]-zp[QA][x]-zp[v][tail];
if(b==c) zy=zy+zp[v][x]-zp[y][u];
else{
int f=qH[b],l=qH[c-1];
zy=zy+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qf*zn+rho*zy.zu;
if(qg>qj||value.qg>qj)
charge+=qv*zn*(max(0LL,qg-qj)-max(0LL,value.qg-qj));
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
if(deltaScore<=qn||(!QK&&!Q9(m)))return qn;
qY={qg,value.qe+zy};
return deltaScore;
}
void apply(zO m,Sol qY){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qY;
if(value.beats(qa)||value.qg<z5.qg) qR(qH);
}
void zY(double qb,int sweeps){
Ql=max(qj,value.qg);
qv=value.qg>qj?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qy()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qy()>=qb)return;
double qn=1e-13;
Sol qY;
zO qk{};
auto consider=[&](zO m){
Sol zG;
double d=test(m,qn,zG);
if(d>qn){
qn=d;
qk=m;
qY=zG;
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
apply(qk,qY);
Ql=max(qj,value.qg);
}
}
}
}
};
vector<int> outE[qz],inE[qz];
void QR(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qy()<1.14;
if(pr&&!zm&&qj>=z5.qg&&qj-z5.qg<=qj/82)
QX=clamp(.047*qj/(qj-z5.qg+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qg<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zD(zo[i],zo[j])>0;});
int loc[qz];
zw cum[qz];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zo[s[i]];}
static float ql[qz][qz];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zu-zp[i][j].qp/qm;
if(!zm){
zw p=zo[i]+zo[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zD(zo[s[k]],p)>0) l=k+1;
else h=k;
}
zb d=zD(zo[s[a]],cum[l]-cum[a+1])+zD(cum[b]-cum[l],zo[s[b]]);
if(loc[i]>loc[j])d+=zD(zo[j],zo[i]);
z+=d*zn*.95*QX;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q0[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q0[j]).any()?0.:-double(ql[i][j]);},zm?.34:.64,15,qy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q0[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q0[j]).any())continue;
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
int u=qc.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zr(wanted.size()),zr(wanted.size()));
j=qc.zN[wanted[z7]];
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
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zr(min(z3/2,8));
int right=zr(2)?left:1+zr(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zr(min(z3-1,12));
int k=zr(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zM& r,double temp){
int i=zr(n);
int len=1;
if(zr(3)) len+=zr(min(n-i,zr(3)?4:14));
int e=i+len;
const qF& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zN[p]<i) lo=max(lo,r.zN[p]+1);
for(int s:z2[u]) if(r.zN[s]>=e) hi=min(hi,r.zN[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zQ=[&](int a,int b){
return zp[a][b].qp*slope-zp[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zw load=r.zf[e]-r.zf[i];
double q9[qz];
zb spare=r.Ql-r.value.qg;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zb qq=zD(r.zf[i]-r.zf[j],load);
q9[j]=qq<=spare?insert(r.at(j-1),u)-qq*zn:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zb qq=zD(load,r.zf[j+len]-r.zf[e]);
q9[j]=qq<=spare?insert(u,r.at(j+len))-qq*zn:-1e80;
qk=max(qk,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qk) sum+=exp((q9[j]-qk)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z8()*sum)-q9;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zC(qF a,qF b,bool qh,double qb){
if(a==b||qy()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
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
if((k&15)==0&&qy()>=qb)return;
int q1=qZ.size();
qd.clear();
for(auto Q8:qS){
int x=Q8.x,y=Q8.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zN=qh?n-1-k:k;
if(zN<Lo[u]||zN>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zw q5=zo[u];
if(qh) swap(q5.zB,q5.zZ);
if(index[i]<q1){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zB+q5.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zB*q5.zZ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zg(qZ,qe,qb,qh);
}
void bridge(zM& r,double temp){
int k=zr(n),u=r.qH[k];
bool qh=zr(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zN[v];
if(qh) swap(k,j);
if(j==k+1)return;
zO qk{};
Sol pick;
double zJ=temp*log(z8());
auto qO=[&](zO m){
Sol val;
double d=r.test(m,zJ,val);
if(d>zJ){zJ=d;qk=m;pick=val;}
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
void Zc(zM& qV,double qb,int qo){
double begin=qy();
if(qb<=begin)return;
bool qX=!zm&&z5.qg>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zm&&qi) heat*=.48;
if(!zm&&qi&&!qo) heat=.094/n;
if(!qX&&!zm&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qV.qH;
qV.Ql=qX&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qy()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zm?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qX){
qF qa=ans;
zC(qa,qV.qH,qo&1,min(qb,qy()+.006));
zC(checkpoint,qV.qH,!(qo&1),min(qb,qy()+.006));
checkpoint=qV.qH;
nextJoin+=.16;
}
qV.qv=5+200*t*t*t;
if(t>.83&&qV.value.qg>qj) qV=zM(ans);
if(t>.83) qV.Ql=qj;
if(!qX&&!zm){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QV(qV,temp*.92);
}
for(int q5=0,zA=qX||zm?1024:448;q5<zA;++q5){
zO move=propose(qV);
if(!move.end)continue;
Sol qY;
double zt=temp*log(z8());
if(qV.test(move,zt,qY)>zt) qV.apply(move,qY);
}
}
}
qF Qq(qF ref,int qC,int qx,bool qM,double zZ,
double bias,double qb,bool zT=false){
using zL=uint64_t;
if(qy()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qz],rel[qz],Qa[qz];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qM?n-1-Hi[u]:Lo[u]);
Qa[u]=min(i+qC,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zp[v][u]:zp[u][v];
return n*(e.qp/qm-rho*e.zu);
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
else if(v==n){ if(Qa[u]<n-1)continue; }
else if(rel[u]+1>Qa[v]||Qa[u]+1<rel[v] ||
(qM?q0[v][u]:q0[u][v]))continue;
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
struct Zf{int u,qU;};
struct End{double qA;int u,qU;};
struct Group{zL qB;End qk,qt;};
vector<Zf> history;
history.reserve(2*qx*n);
vector<Group> qG,qd;
const End empty{-1e80,n,-1};
qG.push_back({(zL(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qx*(4*qC+8)) size*=2;
vector<int> Q0(size,-1),qw(size,-1);
vector<zL> keys(size);
qd.reserve(qx*(qC+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zV;
int Qd=0;
if(zT){
qZ.reserve(n*qx+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qx*4));
list.reserve(qx*(qC+2));
zV.resize(qx*(qC+2)+1);
}
const double Q7=(qM?-1.:1.)*n*zZ*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qy()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zL need[64]={},zk[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zk[max(0,Qa[u]-k)]|=zL(1)<<p;
for(int a:(qM?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zk[d]|=zk[d-1];
qd.clear();
list.clear();
for(const Group& g:qG){
zL z1=full&~g.qB;
zL qu=z1&released;
if(!(g.qB&1)) qu&=1;
for(int d=0;d<qC&&qu;++d){
zL Qm=z1&zk[d];
if(__builtin_popcountll(Qm)>=d+1){qu&=Qm;break;}
}
if(!qu)continue;
const double* a=&q3[g.qk.u*(n+1)];
const double* b=&q3[g.qt.u*(n+1)];
zw crossed;
while (qu){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zL bit=zL(1)<<p;
z1^=bit;
if(qu&bit){
qu^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qA+a[u],t=g.qt.qA+b[u];
double value=max(s,t)-Q7*zD(crossed,zo[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qk.qU:g.qt.qU};
zL zc=(g.qB|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&qd[Q0[h]].qB!=zc) h=(h+1)&(size-1);
if(qw[h]!=k){
qw[h]=k;
keys[h]=zc;
Q0[h]=int(qd.size());
qd.push_back({zc,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qA>e.qk.qA){e.qt=e.qk;e.qk=end;}
else if(end.qA>e.qt.qA) e.qt=end;
}
if(zT) list.push_back({Qd+int(&g-qG.data()),u,Q0[h]});
}
}
crossed=crossed+zo[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qx){
nth_element(qd.begin(),qd.begin()+qx,qd.end(),
[](const Group& a,const Group& b){return a.qk.qA>b.qk.qA;});
if(zT){
zL Qe=(zL(1)<<qC)-1;
for(int i=qx;i<int(qd.size());++i) if(qd[i].qB==Qe){
swap(qd[i],qd[qx-1]);
break;
}
}
qd.resize(qx);
}
if(zT){
int q1=qZ.size();
qZ.resize(q1+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qw[h]!=k)return{};
zV[Q0[h]]=q1+i;
}
int it=0;
for(int j=Qd;j<q1;++j){
Node& qE=qZ[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zc];
if(to<0)continue;
int u=x.u;
zw q5=zo[u];
if(qM) swap(q5.zB,q5.zZ);
qZ[to].zB=qE.zB+q5.zB;
qe.push_back({u,to,qE.zB*q5.zZ,0});
}
qE.end=qe.size();
}
Qd=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.qU});
e.qU=int(history.size())-1;
};
save(g.qk);
if(g.qt.qA>-1e75) save(g.qt);
}
qG.swap(qd);
}
qF qc;
for(int i=qG[0].qk.qU;i>=0;i=history[i].qU) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qR(qc);
if(zT&&qy()<qb) zg(qZ,qe,qb,qM);
return qc;
}
void bandSearch(qF zd,int w,double qb){
if(qy()>=qb||zd.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qz],qJ[qz];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qy()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qJ[j-left]=qB;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qu=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qu|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
zb zB=qZ[id].zB;
unsigned q2=(qB&1)?qu&~qB:qu&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qJ[j]&~qB)continue;
int u=zd[left+j],zc=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=qZ.size();
qZ.push_back({zB+zo[u].zB,INF,0,0});
qd.push_back(zc);
}
qe.push_back({u,lookup[zc],zB*zo[u].zZ,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(qZ,qe,qb);
}
void remix(const qF& qc,double qb,int Qv){
qF ze[2];
int run=1+zr(6),QS=0;
for(int u:qc){
if(!zr(run)) QS^=1;
ze[QS].push_back(u);
}
Qr(ze[0],ze[1],qb,Qv);
}
void rescue(double qb){
for(int k=0;k<90&&qy()<qb&&qa.qg>qj;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z2;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qF qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qg>qj) qR(qW(qc,back,0));
}
for(int it=0;qa.qg>qj&&qy()<qb;++it){
if(!q7.empty()){
zM work(q7);
work.zY(min(qb,qy()+.08),12);
if(qa.qg>qj) bandSearch(q7,4,qb);
if(qa.qg>qj&&qy()<qb)
Qq(q7,14+it%3*5,160,it%2,1e11,0.,min(qb,qy()+.25),true);
if(qa.qg<=qj)return;
for(int t=0;t<4&&qy()<qb;++t) remix(q7,qb,0);
}
if(qa.qg<=qj)return;
qF qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z2[u]:pre[u];
if(!q2.empty()) qs[u]=q2[zr(q2.size())];
}
qF qc=contract(qs,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qF qY=qW(qc,dir,0);
qR(qY);
if(qa.qg<=qj)return;
if(!qY.empty()&&qy()<qb){
zM repair(qY);
repair.zY(min(qb,qy()+.04),8);
}
}
}
}
qF bundles(const qF& Qe,double jitter,bool inverse){
struct Block{
qF qc;
int rel,Qa;
double center;
bitset<qz> in,qN,qd;
};
vector<Block> q8(n);
int zU[qz],Qs[qz];
for(int k=0;k<n;++k){
int u=Qe[k];
zU[u]=u;
Qs[u]=k;
auto& b=q8[u];
b.qc={u};
b.rel=Lo[u];b.Qa=Hi[u];
b.qN=q0[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zp[u][v].qp/max(1.,Q+88000.*(n-1))-zp[u][v].zu*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qA=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zy=qA-.5*(row+col);
double zH=zy+.27*qA+jitter*(z8()-.5);
zH-=.12*abs(Qs[u]-Qs[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qN&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qN|y.qN)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qa,y.Qa-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qa=hi;x.in=all;x.qN=pre;x.qd=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qa+b.qc.size()-1)*.5;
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
void Zg(double stop,double heat){
if(n<6||qy()>=stop)return;
double begin=qy();
int tries=0;
static int ban[qz][qz];
static int qw=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qz]={},in[qz]={};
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
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qm=heat/n;
int Qj[qz]={},Ze=0;
qF qG=ans;
double qN=qa.za();
static float qq[qz][qz];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qq[i][j]=w(i,j);
static float qr[qz][qz];
vector<pair<int,int>> touched;
auto zA=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qq[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qG[k-1],v=qG[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qq[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q6=6;
zM QF(ans);
double QD=0;
while(qy()<stop){
double rent=0;
if(QX>1){
qN=QF.value.za()-QD;
rent=(QX-1)*zn*clamp(6.2*(stop-qy())/(stop-begin)-.54,0.,1.);
}
zM r=QF;
double z0=QD,Qb=0;
qF branch;
double zS=-1e90;
double zx=qa.za();
++tries;++qw;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zr(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qm*(.3+z8())*(1.25-.82*(qy()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zr(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zN[list[zr(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zr(n+1-l);
if(zr(2))cut+=l;
}
for(int z=op==1?2+zr(14):0;z>0;--z){
int k=1+zr(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qj+qj/800;
r.qv=3;
if(QX>1||(!narrow&&zr(8))){
struct Zb{
zM r;
int Qm;
double qv;
};
struct Pick{
zO m;Sol v;
int qd,who,u,vv;
double qA,tax;
};
vector<Zb> qS,QE;
qS.reserve(10);QE.reserve(10);
qS.push_back({QF,cut,QD});
double QW=.81+.14*z8();
int Qk=4+zr(4);
static int Qc[qz][qz];
for(int z=0;z<min(Qx,17)&&qy()<stop;z++){
Pick top[10];int num=0;
double qn=qN-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qE=qS[j];auto& p=qE.r;
int k=qE.Qm;
Qc[p.at(k-1)][p.at(k)]=qw;
double zd=p.value.za()-qE.qv;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qw)return;
zb Qf=mode==0?0:zD(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qg+Qf>qj)return;
double q=zd+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t]-Qf*zn;
double val=q+QW*loss(u,v)-rent*(p.value.qg+Qf-QF.value.qg);
if(val+.3*zs<=qn)return;
val+=.3*zs*z8();
if(val<=qn)return;
int zN=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zN=r;break;}
if(zN<num&&val<=top[zN].qA)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qg+Qf,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qv+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zN==num)num=min(num+1,Qk);
while(zN&&top[zN-1].qA<val){top[zN]=top[zN-1];zN--;}
top[zN]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qn=top[num-1].qA;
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
if(k)for(int v:outE[p.qH[k-1]]){
add(p.zN[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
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
for(int u:outE[p.qH[k-1]]){
int i=p.zN[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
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
if(zm)enumerate(integral_constant<int,0>{});
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qA=p.v.za()-p.tax-rent*(p.v.qg-QF.value.qg);
if(qA>max(zS,qN-.16/n)){zS=qA;branch=row.qH;Qb=p.tax;}
}
if(qa.za()>zx+1e-12)break;
qS.swap(QE);
}
}else
for(int t=0;t<Qx&&qy()<stop;t++){
zO qk{};
Sol qY;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double qU=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zO QU{};
double bias=.019/n;
auto qO=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qw||ban[y][q]==qw)return;
double zy=qq[l][u]+qq[y][q]-qq[l][x]-qq[z][q];
if(b==c)zy+=qq[z][x]-qq[y][u];
else zy+=qq[z][r.qH[b]]+qq[r.qH[c-1]][x]-qq[y][r.qH[b]]-qq[r.qH[c-1]][u];
zw X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zb dc=zD(X,Y+Z)+zD(Y,Z);
zb qg=r.value.qg+dc;
if(qg>r.Ql)return;
double qp=zy-zn*(dc+3*(max(0LL,qg-qj)-max(0LL,r.value.qg-qj)));
if(qp<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qw)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qw||ban[r.qH[c-1]][x]==qw)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zs*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>qU){
third=qt;qt=qU;qU=ql;QU=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Ze)return;
Qj[i]=Ze;qU=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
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
if(qU>-1e8){
double merit=qU+min(bias,.23*(qU-qt+(close?0:qU-third)));
if(merit>high){
high=merit;qk=QU;qY=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Ze;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zN[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zN[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QL,qk.end})ban[r.at(k-1)][r.at(k)]=qw;
auto [a,b,c,d]=qk;
auto qv=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z0-=qv(a)+qv(b)+qv(d)+(b==c?0:qv(c));
r.apply(qk,qY);
z0+=qv(a)+qv(a+d-c)+qv(d)+(b==c?0:qv(a+d-b));
if(qa.za()>zx+1e-12){break;}
if(t>=1&&r.value.qg<=qj&&r.value.za()-z0>zS&&r.value.za()-z0>qN-.175/n){
zS=r.value.za()-z0;Qb=z0;branch=r.qH;
}
if(r.value.za()<zx-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zC(ans,r.qH,zr(2),stop);
bool win=qa.za()>zx+1e-12;
if(win){zW=0;q6=max(6,q6-2);}
else if(++zW%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qN?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qG=ans;QF=zM(ans);QD=zA(ans);qN=qa.za()-QD;
}else if(zS+Qb>zx-.86/n&&zS>qN+drift*log(z8())){
qG=move(branch);qN=zS;QD=Qb;QF=zM(qG);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QD=zA(qG);qN=QF.value.za()-QD;
}
}
reset();
}
void search(){
if(QJ()){Qp=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qy()+.75,zJ*.35));
if(!qi) QC(min(hard*.2,qy()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=hard-.02;
if(range>=n*95&&(qi||zm))qf=min(qf,qy()+.61);
if(qa.qg>qj) rescue(hard);
if(qa.qg>qj||qy()>=qf)return;
QR();
if(qi){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zm){
for(int t=0;t<3&&!Qp&&qy()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qf*.30,qy()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qp)return;
zM Zd(ans);
Zd.zY(min(qf,qy()+.14),16);
if(zm&&qi) zK(min(qf,qy()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zS=!qi&&z3<75*n;
qF Qi=q7;
if(!qi&&z5.qg<qj-qj/200){
for(int q5=0;q5<4&&qy()<qf*.13;++q5){
qF qc=bundles(q5<2?q7:ans,.02+q5*.019,q5%2);
if(eval(qc).qg>qj)continue;
zM zv(qc);
qR(qc);
zv.zY(min(qf,qy()+.023),5);
zC(ans,zv.qH,q5%2,min(qf,qy()+.012));
}
}
double QY=qa.za();
int zW=0;
for(int qo=0;qy()<qf;++qo){
if(qa.za()>QY+1e-8){QY=qa.za();zW=0;}
else ++zW;
if(zW>=5&&qy()>.94&&(n<=68||z3<=9*n))break;
bool qX=!zm&&z5.qg>=qj-qj/200;
if(zS&&!qX&&qy()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qk=min(qo%3==0?620:470,148000/n);
qF zv=Qq(ans,w,Qk,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qy()+.50),true);
if(eval(zv).qg<=qj){
zM tune(zv);
tune.zY(min(qf,qy()+.03),5);
}
}
if(!qi&&qy()<qf){
int w=qX?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qy()+(qX?.25:.12)));
}
if(qX&&!qi&&qy()<qf){
int qC=qo%3==0?14:qo%3==1?21:10;
int qx=min(520,106000/n);
Qq(qo%3==0?q7:ans,qC,qx,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qy()+.49),true);
}
if(qo&&!qi){
double qb=min(qf,qy()+.035);
for(int k=0;k<3&&qy()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zm&&qi&&qo) zK(min(qf,qy()+.15));
qF old=ans;
qF qc=ans;
if(qo%4==2&&(qX||qi||qo>4)){
qF qt=(!qX&&!qi)?
bundles(q7,.1,zr(2)):qW(q7,zr(2),.6+z8()*2.);
Sol v=eval(qt);
if(v.qg<=qj){
qR(qt);
qc=move(qt);
} else if(qX) qc=q7;
}
if(qo&&qi&&qo%3==1){
qF qt=matching(max(1,Q+qa.qe.qp),zm?0.:5.,.02*z8(),min(qf,qy()+.12));
if(eval(qt).qg<=qj){
qR(qt);
qc=move(qt);
}
}
zM work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qi) slice*=.45;
if(zS&&!qX) slice*=.68;
double reserve=qi?0.:.10;
Zc(work,min(qf-reserve,qy()+slice),qo);
if(!qi&&qy()<qf){
double qb=min(qf,qy()+.050);
zC(ans,work.qH,qo&1,qb);
zC(ans,Qi,!(qo&1),qb);
zC(ans,old,qo&1,qb);
Qi=work.qH;
}
if(qy()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.zY(min(qf,qy()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qp&&!settled()&&qa.qg<=qj)Zg(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
