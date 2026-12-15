#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zd = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qx = 501;
constexpr zd INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto zE = Clock::now();
double zM = 4.30;
double qA(){ return chrono::duration<double>(Clock::now()-zE).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zn(int count){ return (uint64_t(rng())*count)>>32; }
double Qa(){ return (rng()+0.5)/4294967296.; }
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
zd qV(bool QO=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zd value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qd();
}
if(!QO)return value;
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
int qq=0,zw=0;
Link operator+(Link b) const{ return{qq+b.qq,zw+b.zw}; }
Link operator-(Link b) const{ return{qq-b.qq,zw-b.zw}; }
};
struct zy{
zd zF=0,zH=0;
zy operator+(zy b) const{ return{zF+b.zF,zH+b.zH}; }
zy operator-(zy b) const{ return{zF-b.zF,zH-b.zH}; }
};
zd zQ(zy a,zy b){ return b.zF*a.zH-a.zF*b.zH; }
int n,Q,Lo[qx],Hi[qx];
zd qj,zi;
double zm;
zy zt[qx];
Link zr[qx][qx];
qF pre[qx],z4[qx],topo;
bitset<qx> q1[qx],succs[qx];
bool qi=true,zq=true;
struct Sol{
zd qh=INF;
Link qe;
double q3() const{
return log(max(1e-100,double(Q+qe.qq))) - qh*zm - qe.zw*rho;
}
bool beats(const Sol& qv) const{
if(qh==INF)return false;
if(qh>qj||qv.qh>qj)return qh<qv.qh;
return q3()>qv.q3()+1e-13;
}
};
Sol qa,z7;
qF ans,q8;
bool readProblem(){
n=zs.qV();
if(n<1||n>=qx)return false;
zd Q5=zs.qV();
qj=zs.qV();
zm=1./qj;
for(int i=0;i<n;++i){
Q+=zs.qV(true);
zt[i]={zs.qV(),zs.qV()};
zi+=Q5*zt[i].zH+zs.qV()*zt[i].zF;
if(zQ(zt[i],zt[0])) zq=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].qq=zs.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].zw=zs.qV(true);
int m=zs.qV();
qi=(m==0);
while (m--){
int u=zs.qV()-1,v=zs.qV()-1;
z4[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zs.qV()-1;
Hi[u]=zs.qV()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q1[u].count()));
for(int v:z4[u]){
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
Sol eval(const qF& qb){
if(int(qb.size())!=n)return{};
Sol value{zi,{}};
zd context=0;
bitset<qx> Qj;
int qU=n;
for(int k=0;k<n;++k){
int u=qb[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qh+=context*zt[u].zH;
context+=zt[u].zF;
value.qe=value.qe+zr[qU][u];
qU=u;
}
return value;
}
void qO(const qF& qb){
Sol v=eval(qb);
if(v.qh<z7.qh){
z7=v;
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
vector<int> qK(n),qy(n),q7(all+1);
vector<zd> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qy[i]|=1<<u;
}
for(int qD=1;qD<=all;++qD)
q7[qD]=q7[qD&(qD-1)]+zt[__builtin_ctz(qD)].zF;
tail[all]=0;
for(int qD=all-1;qD>=0;--qD){
for(int s=qy[__builtin_popcount(qD)]&~qD;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qD))
tail[qD]=min(tail[qD],tail[qD|(1<<u)]+q7[qD]*zt[u].zH);
}
}
qF zD;
int qD=0;
for(int k=0;k<n;++k){
for(int s=qy[k]&~qD;s;s&=s-1){
int u=__builtin_ctz(s),qd=qD|(1<<u);
if(!(qK[u]&~qD)&&tail[qD]==tail[qd]+q7[qD]*zt[u].zH){
zD.push_back(u);
qD=qd;
break;
}
}
}
qO(zD);
if(n>11)return false;
zD.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z6,Sol cur,int qS)->void{
if((++calls&4095)==0&&qA()>zM*.55) done=false;
if(!done)return;
if(z6==all){
if(cur.beats(qa)) qO(zD);
return;
}
for(int s=qy[zD.size()]&~z6;s;s&=s-1){
int u=__builtin_ctz(s),qd=z6|(1<<u);
zd qh=cur.qh+q7[z6]*zt[u].zH;
if(qK[u]&~z6||qh+tail[qd]>qj)continue;
zD.push_back(u);
visit(visit,qd,{qh,cur.qe+zr[qS][u]},u);
zD.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qF qX(const qF& hint,bool qg,double focus){
vector<int> Qd(n),rel(n),QG(n),qR(n),z9(n);
for(int k=0;k<n;++k){
int u=hint[k];
z9[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qd[u]=qg?n-1-Lo[u]:Hi[u];
++QG[Qd[u]];
qR[u]=(qg?z4[u]:pre[u]).size();
}
for(int i=0,zp=0;i<n;++i){
zp+=QG[i];
QG[i]=i+1-zp;
}
qF result;
int qU=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||Qd[u]>bound)continue;
Link zU=qg?zr[u][qU]:zr[qU][u];
double bid=-double(z9[u])/n;
if(focus>0)
bid+=focus*(n*(zU.qq/qm-rho*zU.zw)+.04*Qa());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qg?pre[pick]:z4[pick])) --qR[v];
for(int j=i+1;j<Qd[pick];++j) --QG[j];
result.push_back(pick);
qU=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qg=false){
qF qu(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qC)->bool{
for(int v:(qg?pre[u]:z4[u])) if(Qc[v]!=qC){
Qc[v]=qC;
if(qu[v]<0||self(self,qu[v],qC)){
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
vector<zy> size(zt,zt+n);
vector<qF> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qF qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zd zA=u<0?0:zQ(size[u],size[v]);
if(u<0||(qg?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qu[u]<0?qW:q9[qu[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qu[u]>=0) size[qu[u]]=size[qu[u]]+size[u];
for(int& p:qu) if(p==u) p=qu[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qr(const qF& a,const qF& b,double zl,int Qv){
if(a.empty()||b.empty()||qA()>=zl)return;
const qF* zf[2]={&a,&b};
int QT[qx],where[qx],qK[qx]={};
int count[2]={int(a.size()),int(b.size())};
zd zF[2][qx]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zf[s])[j];
QT[u]=s;
where[u]=j;
zF[s][j+1]=zF[s][j]+zt[u].zF;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zp=(count[0]+1)*stride;
struct Step{ zd qJ; int u,to; };
struct Cell{
zd low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(zp);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zR=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zf[s])[index],to=at+(s?1:stride);
if(zR<Lo[u]||zR>Hi[u]||qK[u]>zR-index||grid[to].low==INF)continue;
zd qp=zt[u].zH*(zF[0][i]+zF[1][j])+grid[to].low;
state.low=min(state.low,qp);
state.move[state.qR++]={qp,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zd Qw=qj-zi-grid[0].low;
qF qb;
for(int at=0;at!=zp-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qb.push_back(move.u);
at=move.to;
}
qO(qb);
if(Qw<0)return;
vector<array<double,2>> value(zp);
double zL=1,low=1,high=0;
for(int it=0;it<Qv&&qA()<zl;++it){
double qm=max(1,Q+qa.qe.qq);
auto zU=[&](int u,int v){ return zr[u][v].qq/qm-zr[u][v].zw*rho; };
for(int at=zp-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qR ? -1e100:0.;
for(int h=0;h<zb.qR;++h)
future=max(future,zU(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zL*x.qJ*zm;
}
}
int qU=n;
zd qM=Qw;
qb.clear();
bool constrained=false;
for(int at=0;at!=zp-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zU(qU,cell.move[1].u)>value[at][0]+zU(qU,cell.move[0].u);
if(cell.move[k].qJ>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qJ;
qU=x.u;
qb.push_back(qU);
at=x.to;
}
qO(qb);
if(constrained) low=zL;
else if(zL>1) high=zL;
else if(Q+qa.qe.qq==qm)break;
else continue;
zL=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zo,const qF& qd){
int a[3][qx],l[3]={},id[qx],at[qx],need[qx][3]={};
zd sum[3][qx]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zt[u].zF;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zH=1;
for(int pass=0;pass<9&&qA()<zM*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qA()>zM*.65)return false;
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
Link e=zr[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qm-e.zw*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zt[u].zF)*zt[u].zH*zm*zH;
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
Sol r=eval(q);qO(q);
if(r.qh>qj){zH*=10;continue;}
if(zH>1)return false;
if(qm==Q+r.qe.qq)return true;
qm=max(1,Q+r.qe.qq);
}
return false;
}
double qL[2][qx],QY=1;
bool pr;
template<class F>void QC(F c,double Qy,int Qv,double qU){
double Q0[2][qx]={};
for(int h=0;h<Qv&&qA()<qU;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qy;
Q0[a][i]+=(v-Q0[a][i])*.76;
}
}
memcpy(qL,Q0,sizeof Q0);
}
void braid(qF zo,const qF& qd,int qt,double zH,double qc,bool rev,double Q3){
int m=zo.size();
if(m<2||m>96||qA()>=qc)return;
int nx[qx],id[qx],Qd[qx],Qp[qx],Qu[qx]={};
qF zf[96];
zy suf[qx];
for(int i=0;i<m;i++){
auto& l=zf[i];
for(int u=zo[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qU=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qU;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zy a=zt[u];if(rev)swap(a.zH,a.zF);
suf[u]=suf[qU]+a;Qu[u]=Qu[qU]+1;qU=u;
}
}
static zd D[qx][qx],qJ[qx][qx];
static double link[qx][qx];
double qm=max(1,Q+max(qa.qe.qq,60000*(n-1)));
zd ze=zi;
for(int i=0;i<m;i++)for(int u:zf[i]){
ze+=(suf[u].zF-suf[nx[u]].zF)*suf[nx[u]].zH;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q1[x])[y]||Qp[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zF-suf[nx[x]].zF)*suf[y].zH;
};
zd x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
ze+=D[zf[i][0]][zf[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zr[v][u]:zr[u][v];
link[u][v]=e.qq/qm-e.zw*rho;
}
if(m>=5&&m<=25){
QC([&](int i,int j){
return (rev?q1[j][i]:q1[i][j])||Qp[i]+1>Qd[j]||Qp[j]>Qd[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qx][qx],Z[qx][qx],P[qx][qx];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zm*n*zH;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q1[p])[q]||Qp[p]+1>Qd[q]||Qp[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qS,qU;zd qp;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qt*n);
State first{};first.alt=nil;first.top={0,-1,n,ze};
for(int i=0;i<m;i++)first.QA[i]=zf[i][0];
vector<State> qB(1,first),zV;
int size=1;while(size<2*m*qt)size*=2;
vector<int> qC(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qt);
uint64_t QP[qx],zx=67438199;
for(int i=0;i<n;i++){zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;QP[i]=zx;}
double Ze=zH*zm;
double bias[qx];
for(int u=0;u<n;u++)bias[u]=log(Qu[u])*Q3/n;
for(int k=0;k<n;k++){
if(qA()>qc)return;
buf.clear();
for(int s=0;s<int(qB.size());s++){
const auto& p=qB[s];auto a=p.QA;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qh!=-1||Qd[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?z4[u]:pre[u]))if(Qu[a[id[v]]]>=Qu[v]){ok=false;break;}
if(!ok)continue;
zd c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qp+c<=qj?p.top.val+link[p.top.qU][u]:-1e90;
double y=p.alt.qp+c<=qj?p.alt.val+link[p.alt.qU][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qS,u,q.qp+c};
uint64_t key=p.key^QP[u];
int h=key&(size-1);
while(qC[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qC[h]!=k){
qC[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qt){
nth_element(buf.begin(),buf.begin()+qt,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qt);
}
zV.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zV[j];
t=qB[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->qU});e->qS=hist.size()-1;
}
}
qB.swap(zV);
}
for(auto e:{qB[0].top,qB[0].alt})if(e.val>-1e80){
qF qb;
for(int k=e.qS;k>=0;k=hist[k].qS)qb.push_back(hist[k].u);
if(!rev)reverse(qb.begin(),qb.end());
qO(qb);
}
}
bool QJ(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qO(qX(ql,false,0));
qO(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qh<=qj;
if(smallProblem())return true;
qF qu=cover();
qF qd(n,-1),zo;
for(int u=0;u<n;++u){
if(qu[u]<0) zo.push_back(u);
else qd[qu[u]]=u;
}
if(zo.size()==1)return qa.qh<=qj;
if(zo.size()==3&&weave(zo,qd))return true;
int z5=0;
for(int u=0;u<n;u++)z5+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z5>60*n){
int m=zo.size();
int qt=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qA()<1.6;z++){
braid(zo,qd,z?qt:qt/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qF zf[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qd[u]) zf[s].push_back(u);
Qr(zf[0],zf[1],min(zM*.65,qA()+.25),22);
}
if(zq)return false;
qF z9(n);
for(int k=0;k<n;++k) z9[topo[k]]=k;
for(int mode=0;mode<14&&qA()<zM*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qu;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q4=back?z4[u]:pre[u];
for(int p:q4){
int& old=forest[u];
if(old<0||(back?z9[p]<z9[old]:z9[p]>z9[old])) old=p;
}
}
bool unique=false;
qF qb=contract(forest,back,unique);
for(int i=0;i<n;++i) z9[qb[i]]=i;
Sol v=eval(qb);
qO(qb);
if(v.qh==qj&&unique)return true;
if(v.qh>qj){
qO(qX(qb,back,0));
qO(qX(qb,!back,0));
}
if(qa.qh<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zt[x],zt[y])>0;});
qO(qX(ql,false,0));
qO(qX(ql,true,0));
return false;
}
bool Qo=false;
qF matching(double qm,double zH,double noise,double qc,const vector<qF>& pieces={}){
const bool q5=!pieces.empty();
int m=q5?int(pieces.size()):n+1;
auto expand=[&](const qF& qd){
qF qb;
qb.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q5) qb.push_back(u);
else qb.insert(qb.end(),pieces[u].begin(),pieces[u].end());
}
return qb;
};
vector<double> costs(m*m);
auto qp=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qp(u,v)=1e10;continue;}
if(q5){
Link e=zr[pieces[u].back()][pieces[v].front()];
qp(u,v)=rho*e.zw-e.qq/qm;
continue;
}
double w=rho*zr[u][v].zw-zr[u][v].qq/qm;
if(u<n&&v<n){
if(q1[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zH*max(0LL,-zQ(zt[u],zt[v]))*zm;
}
qp(u,v)=w+noise*Qa()/n;
}
vector<int> zX(m,-1),qd(m,-1),qS(m);
vector<double> zj(m),qG(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zv=1e70)->bool{
fill(qG.begin(),qG.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zJ=-1;
double QL=0;
while (u!=-1){
double ze=u==QI?0:QL-qp(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=ze+qp(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qG[j]){
qG[j]=d;
qS[j]=u;
}
if(v<0||qG[j]<qG[v]||(qG[j]==qG[v]&&zX[j]<0)) v=j;
}
if(v<0||qG[v]>1e60||qG[v]>zv+1e-12)return false;
QL=qG[v];
done[v]=1;
zJ=v;
u=zX[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qG[j]-QL;
while (zJ>=0){
u=qS[zJ];
zX[zJ]=u;
swap(qd[u],zJ);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qA()>=qc)return{};
if(!augment(row))return{};
}
if(zq&&zH==0&&noise==0&&qm==Q+qa.qe.qq){
double internal=0;
if(q5) for(auto& qb:pieces) for(int i=1;i<int(qb.size());++i){
Link e=zr[qb[i-1]][qb[i]];
internal+=rho*e.zw-e.qq/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qx)->void{
if(qA()>=qc||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qp(i,qd[i]);
double Q2=log(qm)-1.+Q/qm-sum-z7.qh*zm;
if(Q2<=qa.q3()+1e-12)return;
vector<int> cycle;
bitset<qx> Qj;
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
qO(expand(qd));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qd,oldOwner=zX;
auto oldPotential=zj;
int QO=0;
for(int u:cycle){
if(qA()>=qc||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zX[v]=-1;
forbidden[u*m+v]=1;
double zv=qp(u,v)-zj[v]+Q2-qa.q3();
if(augment(u,zv)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qd=oldNext;
zX=oldOwner;
zj=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qd[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q5&&leafBound<=qa.q3()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z8(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(z8[i]<0){
for(int j=i;z8[j]<0;j=qd[j]) z8[j]=zk;
++zk;
}
priority_queue<Join> Q4;
auto qP=[&](int u,int v){
if(z8[u]==z8[v])return;
int x=qd[u],y=qd[v];
Q4.push({qp(u,y)+qp(v,x)-qp(u,x)-qp(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zk>1){
if(qA()>=qc||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z8[u]==z8[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z8[v];
for(int& id:z8) if(id==old) id=z8[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qP(u,i);qP(v,i); }
}
return expand(qd);
}
void zN(double qc){
if(n<12)return;
vector<double> z9(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qA()<qc;++iter){
double qm=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zn(min(n,120)));
int center=zn(n),pivot=ans[center];
auto zU=[&](int u,int v){return n*(zr[u][v].qq/qm-rho*zr[u][v].zw);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=Qa();
switch (iter%4){
case 0: z+=3.*zU(u,v);break;
case 1: z-=2.*max({zU(u,pivot),zU(pivot,u),zU(v,pivot),zU(pivot,v)});break;
case 2: z+=zU(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z9[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z9[a]<z9[b];});
bitset<qx> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qO(matching(qm,0.,0.,min(qc,qA()+.014),QQ));
}
}
struct Node{
zd zF,z0;
int begin,end;
};
struct Edge{
int u,to;
zd qJ;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qh<=qj&&upperLog<=qa.q3()+1e-11;
}
void zh(vector<Node>& q0,vector<Edge>& qe,double qc,bool qN=false,bool full=false){
auto QN=[&](const qF& zD,zd=INF){
if(qN) qO(qF(zD.rbegin(),zD.rend()));
else qO(zD);
};
int end=q0.size()-1;
q0[end].z0=0;
for(int i=end-1;i>=0;--i){
Node& qH=q0[i];
int qO=qH.begin;
for(int j=qH.begin;j<qH.end;++j){
Edge x=qe[j];
if(q0[x.to].z0==INF)continue;
x.qJ+=q0[x.to].z0;
qH.z0=min(qH.z0,x.qJ);
qe[qO++]=x;
}
qH.end=qO;
for(int j=qH.begin;j<qH.end;++j) qe[j].qJ-=qH.z0;
}
if(q0[0].z0>=INF)return;
const zd Ql=qj-zi-q0[0].z0;
qF qb;
qb.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qJ) ++e;
qb.push_back(qe[e].u);
i=qe[e].to;
}
QN(qb,qj-Ql);
if(Ql<0)return;
vector<zd> QH(q0.size(),INF);
QH[0]=0;
int z6=0;
for(int i=0;i<end;++i){
auto& qH=q0[i];
int begin=qH.begin;
qH.begin=z6;
if(QH[i]<=Ql) for(int j=begin;j<qH.end;++j){
Edge x=qe[j];
zd qp=QH[i]+x.qJ;
if(qp>Ql)continue;
QH[x.to]=min(QH[x.to],qp);
qe[z6++]=x;
}
qH.end=z6;
}
qe.resize(z6);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zd lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qq);
auto zI=[&](int u,int v){
if(qN) swap(u,v);
return zr[u][v].qq/qm-rho*zr[u][v].zw;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qA()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qA()>=qc)return;
const auto& qH=q0[i];
for(int j=qH.begin;j<qH.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zI(x.u,qe[p].u));
x.value=qk-lambda*zm*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zd zT=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qH=q0[i];
int Qn=qH.begin;
double qk=-1e80;
for(int p=qH.begin;p<qH.end;++p){
double d=qe[p].value+zI(prevJob,qe[p].u);
if(d>qk){qk=d;Qn=p;}
}
const auto& x=qe[Qn];
zT+=x.qJ;
qq+=zI(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zd left=Ql;
qb.clear();
int qU=n;
for(int i=0;i!=end;){
const Node& qH=q0[i];
int Qn=-1;
double qk=-1e80;
for(int p=qH.begin;p<qH.end;++p){
double d=qe[p].value+zI(qU,qe[p].u);
if(d>qk&&qe[p].qJ<=left){
qk=d;
Qn=p;
}
}
auto& x=qe[Qn];
qb.push_back(x.u);
left-=x.qJ;
qU=x.u;
i=x.to;
}
QN(qb,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qq
+zm*(double(Ql)-qj-lambda*zT+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zT<=Ql&&(lambda==1||zT==Ql) &&
qm!=max(1,Q+qa.qe.qq)&&pass<4){
qm=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zT>Ql){
lo=lambda; lowGain=qq; lowCost=zT;
} else{
hi=lambda; highGain=qq; highCost=zT;
if(lambda==1||zT==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qA()>=qc||Ql==0||qm<=1)return;
const double q2=log(qm)-1.+Q/qm-(qj-Ql)*zm;
double zJ=qa.q3()-q2;
struct Label{ double zI; zd money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qb.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qH,int qS,zd cash,double qw)->void{
if((++calls&2047)==0&&(qA()>=qc||calls>=350000)){
stop=true;
return;
}
if(qH==end){
if(qw>zJ+1e-12){
QN(qb);
zJ=qa.q3()-q2;
}
return;
}
pair<double,int> Qb[64];
int count=0;
for(int p=q0[qH].begin;p<q0[qH].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zI(qS,x.u)+x.value;
if(qw+value+(lambda-1)*cash*zm<=zJ+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&Qb[j-1].first<value){
Qb[j]=Qb[j-1];
--j;
}
Qb[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=Qb[k].second;
const Edge& x=qe[p];
zd rest=cash-x.qJ;
double zK=qw+zI(qS,x.u)-x.qJ*zm;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zI>=zK){dominated=true;break;}
if(z.money<=rest&&z.zI<=zK) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zK,rest,first[p]});
first[p]=int(labels.size())-1;
qb.push_back(x.u);
go(go,x.to,x.u,rest,zK);
qb.pop_back();
}
};
explore(explore,0,n,Ql,0.);
}
void QD(double qc){
using Set=bitset<qx>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qt=0;
for(int u=0;u<n;++u) qt+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qt);
}
if(peak>32&&n>20){
qF qu=cover();
if(count(qu.begin(),qu.end(),-1)>4)return;
}
struct Prefix{ Set z6; uint64_t key; };
uint64_t hashes[qx];
uint64_t zx=913187;
for(int u=0;u<n;++u){
zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;
hashes[u]=zx;
}
vector<Prefix> qB(1),zV;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qC(65536,-1);
int ze=0;
for(int k=0;k<n;++k){
qF qM;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zV.clear();
int QU=q0.size();
for(const auto& p:qB){
if((ze&255)==0&&(qA()>qc||qe.size()>680000||q0.size()>240000))return;
q0[ze].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z6[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z6[u]||(q1[u]&~p.z6).any())continue;
if(++branches>30)return;
Set add=p.z6;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qC[h]==k&&zV[table[h]].z6!=add) h=(h+1)&65535;
if(qC[h]!=k){
if(zV.size()>=25000)return;
qC[h]=k;
table[h]=int(zV.size());
zV.push_back({add,key});
q0.push_back({q0[ze].zF+zt[u].zF,INF,0,0});
}
qe.push_back({u,QU+table[h],q0[ze].zF*zt[u].zH,0});
}
q0[ze].end=int(qe.size());
++ze;
}
if(zV.empty())return;
qB.swap(zV);
}
if(qA()<qc&&qB.size()==1) zh(q0,qe,qc,false,true);
}
struct zS{
int zE,Q6,QM,end;
};
struct zP{
qF qI;
int zR[qx];
zy zg[qx];
Sol value;
double qz=0;
zd Ql;
explicit zP(qF zD):qI(move(zD)),value(eval(qI)),Ql(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zR[u]=k;
zg[k+1]=zg[k]+zt[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q8(zS m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z4[u]) if(zR[v]>=b&&zR[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zR[v]>=b&&zR[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qI[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qI[k]])return false;
}
return true;
}
double test(zS m,double qn,Sol& qZ,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qi&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qn;
zd Qg=0;
if(!zq){
zy left=zg[b]-zg[a],middle=zg[c]-zg[b],right=zg[d]-zg[c];
Qg=zQ(left,middle+right)+zQ(middle,right);
}
zd qh=value.qh+Qg;
if(qh>Ql)return qn;
int QA=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zA=zr[QA][u]+zr[y][tail]-zr[QA][x]-zr[v][tail];
if(b==c) zA=zA+zr[v][x]-zr[y][u];
else{
int f=qI[b],l=qI[c-1];
zA=zA+zr[v][f]+zr[l][x]-zr[y][f]-zr[l][u];
}
double charge=Qg*zm+rho*zA.zw;
if(qh>qj||value.qh>qj)
charge+=qz*zm*(max(0LL,qh-qj)-max(0LL,value.qh-qj));
int ze=Q+value.qe.qq;
double gainChange=0;
if(zA.qq){
if(ze>0&&ze+zA.qq>0){
double r=double(zA.qq)/ze;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zA.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QK&&!Q8(m)))return qn;
qZ={qh,value.qe+zA};
return deltaScore;
}
void apply(zS m,Sol qZ){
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
if(value.beats(qa)||value.qh<z7.qh) qO(qI);
}
void z1(double qc,int sweeps){
Ql=max(qj,value.qh);
qz=value.qh>qj?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qA()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zn(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qA()>=qc)return;
double qn=1e-13;
Sol qZ;
zS qk{};
auto consider=[&](zS m){
Sol zK;
double d=test(m,qn,zK);
if(d>qn){
qn=d;
qk=m;
qZ=zK;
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
Ql=max(qj,value.qh);
}
}
}
}
};
vector<int> outE[qx],inE[qx];
void QS(){
int z5=0;for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
pr=z5>=70*n&&n>50&&qA()<1.14;
if(pr&&!zq&&qj>=z7.qh&&qj-z7.qh<=qj/82)
QY=clamp(.047*qj/(qj-z7.qh+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qh<=qj)qm=max(qm*.8,double(Q+qa.qe.qq));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zt[i],zt[j])>0;});
int loc[qx];
zy cum[qx];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zt[s[i]];}
static float ql[qx][qx];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zr[i][j].zw-zr[i][j].qq/qm;
if(!zq){
zy p=zt[i]+zt[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zt[s[k]],p)>0) l=k+1;
else h=k;
}
zd d=zQ(zt[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zt[s[b]]);
if(loc[i]>loc[j])d+=zQ(zt[j],zt[i]);
z+=d*zm*.95*QY;
}
ql[i][j]=z;
}
if(pr){
QC([&](int i,int j){
return q1[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q1[j]).any()?0.:-double(ql[i][j]);},zq?.34:.64,15,qA()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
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
zS propose(const zP& qb){
int i=zn(n),j=0;
unsigned kind=zn(16);
if(kind<8){
int u=qb.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z9=min(zn(wanted.size()),zn(wanted.size()));
j=qb.zR[wanted[z9]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zn(kind>=6?min(33,n):7);
if(zn(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zn(n);
else{
int qE=min(n,kind<11?13:49);
j=i+zn(2*qE+1)-qE;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z5=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zn(min(z5/2,8));
int right=zn(2)?left:1+zn(min(z5-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zn(min(z5-1,12));
int k=zn(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QW(zP& r,double temp){
int i=zn(n);
int len=1;
if(zn(3)) len+=zn(min(n-i,zn(3)?4:14));
int e=i+len;
const qF& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zR[p]<i) lo=max(lo,r.zR[p]+1);
for(int s:z4[u]) if(r.zR[s]>=e) hi=min(hi,r.zR[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zU=[&](int a,int b){
return zr[a][b].qq*slope-zr[a][b].zw*rho;
};
auto insert=[&](int a,int b){
return zU(a,x)+zU(y,b)-zU(a,b);
};
zy load=r.zg[e]-r.zg[i];
double za[qx];
zd spare=r.Ql-r.value.qh;
za[i]=insert(r.at(i-1),r.at(e));
double qk=za[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zd qp=zQ(r.zg[i]-r.zg[j],load);
za[j]=qp<=spare?insert(r.at(j-1),u)-qp*zm:-1e80;
qk=max(qk,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zd qp=zQ(load,r.zg[j+len]-r.zg[e]);
za[j]=qp<=spare?insert(u,r.at(j+len))-qp*zm:-1e80;
qk=max(qk,za[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(za[j]+9*temp>qk) sum+=exp((za[j]-qk)/temp);
za[j]=sum;
}
int j=lower_bound(za+lo,za+hi+1,Qa()*sum)-za;
if(j==i||j>hi)return;
zS m=j<i?zS{j,i,i,e}:zS{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zG(qF a,qF b,bool qg,double qc){
if(a==b||qA()>=qc)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qx],ib[qx];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qB(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qx]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qA()>=qc)return;
int q2=q0.size();
qd.clear();
for(auto Q7:qB){
int x=Q7.x,y=Q7.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zR=qg?n-1-k:k;
if(zR<Lo[u]||zR>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zy q6=zt[u];
if(qg) swap(q6.zF,q6.zH);
if(index[i]<q2){
index[i]=int(q0.size());
q0.push_back({q0[at].zF+q6.zF,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zF*q6.zH,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qd.empty())return;
qB.swap(qd);
}
zh(q0,qe,qc,qg);
}
void bridge(zP& r,double temp){
int k=zn(n),u=r.qI[k];
bool qg=zn(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zn(adj.size()),zn(adj.size()))],j=r.zR[v];
if(qg) swap(k,j);
if(j==k+1)return;
zS qk{};
Sol pick;
double zM=temp*log(Qa());
auto qP=[&](zS m){
Sol val;
double d=r.test(m,zM,val);
if(d>zM){zM=d;qk=m;pick=val;}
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
void Zb(zP& qW,double qc,int qo){
double begin=qA();
if(qc<=begin)return;
bool qY=!zq&&z7.qh>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zq&&qi) heat*=.48;
if(!zq&&qi&&!qo) heat=.094/n;
if(!qY&&!zq&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qW.qI;
qW.Ql=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qA()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zq?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qY){
qF qa=ans;
zG(qa,qW.qI,qo&1,min(qc,qA()+.006));
zG(checkpoint,qW.qI,!(qo&1),min(qc,qA()+.006));
checkpoint=qW.qI;
nextJoin+=.16;
}
qW.qz=5+200*t*t*t;
if(t>.83&&qW.value.qh>qj) qW=zP(ans);
if(t>.83) qW.Ql=qj;
if(!qY&&!zq){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QW(qW,temp*.92);
}
for(int q6=0,zp=qY||zq?1024:448;q6<zp;++q6){
zS move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zv=temp*log(Qa());
if(qW.test(move,zv,qZ)>zv) qW.apply(move,qZ);
}
}
}
qF Qq(qF ref,int qE,int qt,bool qN,double zH,
double bias,double qc,bool zW=false){
using zO=uint64_t;
if(qA()>=qc||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qx],rel[qx],Qd[qx];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qE,qN?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qE,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qN?zr[v][u]:zr[u][v];
return n*(e.qq/qm-rho*e.zw);
};
double row[qx]={},col[qx]={};
for(int q6=0;q6<4&&bias>0;++q6){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qE-1);
int right=a==n?n:min(n,loc[a]+2*qE+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q6&1)?b:a,v=(q6&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qN?q1[v][u]:q1[u][v]))continue;
double z=worth(u,v)-((q6&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q6&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q5((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q5[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,zc;};
struct End{double qw;int u,zc;};
struct Group{zO qD;End qk,qv;};
vector<Zf> history;
history.reserve(2*qt*n);
vector<Group> qs,qd;
const End empty{-1e80,n,-1};
qs.push_back({(zO(1)<<qE)-1,{0,n,-1},empty});
int size=1;
while (size<qt*(4*qE+8)) size*=2;
vector<int> Q1(size,-1),qC(size,-1);
vector<zO> keys(size);
qd.reserve(qt*(qE+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zY;
int Qe=0;
if(zW){
q0.reserve(n*qt+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qt*4));
list.reserve(qt*(qE+2));
zY.resize(qt*(qE+2)+1);
}
const double Ze=(qN?-1.:1.)*n*zH*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qA()>=qc)return{};
int left=k-qE,right=min(n-1,k+qE);
zO need[64]={},zl[64]={},released=0;
zO full=(zO(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zO(1)<<p;
zl[max(0,Qd[u]-k)]|=zO(1)<<p;
for(int a:(qN?z4[u]:pre[u]))
if(loc[a]>=left) need[p]|=zO(1)<<(loc[a]-left);
}
for(int d=1;d<=qE;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qs){
zO z3=full&~g.qD;
zO qy=z3&released;
if(!(g.qD&1)) qy&=1;
for(int d=0;d<qE&&qy;++d){
zO Qm=z3&zl[d];
if(__builtin_popcountll(Qm)>=d+1){qy&=Qm;break;}
}
if(!qy)continue;
const double* a=&q5[g.qk.u*(n+1)];
const double* b=&q5[g.qv.u*(n+1)];
zy crossed;
while (qy){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zO bit=zO(1)<<p;
z3^=bit;
if(qy&bit){
qy^=bit;
if(!(need[p]&~g.qD)){
double s=g.qk.qw+a[u],t=g.qv.qw+b[u];
double value=max(s,t)-Ze*zQ(crossed,zt[u]);
if(k==n-1) value+=q5[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qv.zc};
zO zb=(g.qD|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qC[h]==k&&qd[Q1[h]].qD!=zb) h=(h+1)&(size-1);
if(qC[h]!=k){
qC[h]=k;
keys[h]=zb;
Q1[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[Q1[h]];
if(end.qw>e.qk.qw){e.qv=e.qk;e.qk=end;}
else if(end.qw>e.qv.qw) e.qv=end;
}
if(zW) list.push_back({Qe+int(&g-qs.data()),u,Q1[h]});
}
}
crossed=crossed+zt[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qt){
nth_element(qd.begin(),qd.begin()+qt,qd.end(),
[](const Group& a,const Group& b){return a.qk.qw>b.qk.qw;});
if(zW){
zO Qf=(zO(1)<<qE)-1;
for(int i=qt;i<int(qd.size());++i) if(qd[i].qD==Qf){
swap(qd[i],qd[qt-1]);
break;
}
}
qd.resize(qt);
}
if(zW){
int q2=q0.size();
q0.resize(q2+qd.size(),{0,INF,0,0});
fill(zY.begin(),zY.end(),-1);
for(int i=0;i<int(qd.size());++i){
zO key=qd[i].qD;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qC[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qC[h]!=k)return{};
zY[Q1[h]]=q2+i;
}
int it=0;
for(int j=Qe;j<q2;++j){
Node& qH=q0[j];
qH.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zY[x.zb];
if(to<0)continue;
int u=x.u;
zy q6=zt[u];
if(qN) swap(q6.zF,q6.zH);
q0[to].zF=qH.zF+q6.zF;
qe.push_back({u,to,qH.zF*q6.zH,0});
}
qH.end=qe.size();
}
Qe=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qv.qw>-1e75) save(g.qv);
}
qs.swap(qd);
}
qF qb;
for(int i=qs[0].qk.zc;i>=0;i=history[i].zc) qb.push_back(history[i].u);
if(!qN) reverse(qb.begin(),qb.end());
qO(qb);
if(zW&&qA()<qc) zh(q0,qe,qc,qN);
return qb;
}
void bandSearch(qF ze,int w,double qc){
if(qA()>=qc||ze.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qx],qK[qx];
for(int k=0;k<n;++k) where[ze[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qA()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=ze[j];
int qD=0;
for(int p:pre[u]) if(where[p]>=left) qD|=1<<(where[p]-left);
qK[j-left]=qD;
}
int nextLayer=q0.size();
qd.clear();
unsigned qy=0;
for(int i=max(0,left);i<=right;++i){
int u=ze[i];
if(Lo[u]<=k&&k<=Hi[u]) qy|=1u<<(i-left);
}
for(int qD:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zd zF=q0[id].zF;
unsigned q4=(qD&1)?qy&~qD:qy&1;
for(;q4;q4&=q4-1){
int j=__builtin_ctz(q4);
if(qK[j]&~qD)continue;
int u=ze[left+j],zb=(qD|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=q0.size();
q0.push_back({zF+zt[u].zF,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zF*zt[u].zH,0});
}
q0[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(q0,qe,qc);
}
void remix(const qF& qb,double qc,int Qv){
qF zf[2];
int run=1+zn(6),QT=0;
for(int u:qb){
if(!zn(run)) QT^=1;
zf[QT].push_back(u);
}
Qr(zf[0],zf[1],qc,Qv);
}
void rescue(double qc){
for(int k=0;k<90&&qA()<qc&&qa.qh>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z4;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zn(i+1)]);
}
qF qb=contract(cover(back),back,unique);
qO(qb);
if(qa.qh>qj) qO(qX(qb,back,0));
}
for(int it=0;qa.qh>qj&&qA()<qc;++it){
if(!q8.empty()){
zP work(q8);
work.z1(min(qc,qA()+.08),12);
if(qa.qh>qj) bandSearch(q8,4,qc);
if(qa.qh>qj&&qA()<qc)
Qq(q8,14+it%3*5,160,it%2,1e11,0.,min(qc,qA()+.25),true);
if(qa.qh<=qj)return;
for(int t=0;t<4&&qA()<qc;++t) remix(q8,qc,0);
}
if(qa.qh<=qj)return;
qF qu(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q4=back?z4[u]:pre[u];
if(!q4.empty()) qu[u]=q4[zn(q4.size())];
}
qF qb=contract(qu,back,unique);
qO(qb);
for(int dir=0;dir<2;++dir){
qF qZ=qX(qb,dir,0);
qO(qZ);
if(qa.qh<=qj)return;
if(!qZ.empty()&&qA()<qc){
zP repair(qZ);
repair.z1(min(qc,qA()+.04),8);
}
}
}
}
qF bundles(const qF& Qf,double jitter,bool inverse){
struct Block{
qF qb;
int rel,Qd;
double center;
bitset<qx> in,qS,qd;
};
vector<Block> q9(n);
int zX[qx],Qs[qx];
for(int k=0;k<n;++k){
int u=Qf[k];
zX[u]=u;
Qs[u]=k;
auto& b=q9[u];
b.qb={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qS=q1[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zr[u][v].qq/max(1.,Q+88000.*(n-1))-zr[u][v].zw*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qw=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zA=qw-.5*(row+col);
double zL=zA+.27*qw+jitter*(Qa()-.5);
zL-=.12*abs(Qs[u]-Qs[v])/n;
if(zL>.034) bids.emplace_back(-zL,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zX[u],b=zX[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qb.size(),sz=len+y.qb.size();
if(sz>30||x.qb.back()!=u||y.qb.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto z4=(x.qd|y.qd)&~all;
if((pre&z4).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z4.count())});
if(lo>hi)continue;
for(int z:y.qb) zX[z]=a;
x.qb.insert(x.qb.end(),y.qb.begin(),y.qb.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qS=pre;x.qd=z4;
x.center+=y.center;
y.qb.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qb.empty())continue;
double k=b.center/b.qb.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qb.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qF hint;
for(auto [t,a]:sorted){
auto& qb=q9[a].qb;
hint.insert(hint.end(),qb.begin(),qb.end());
}
return qX(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qA()>=stop)return;
double begin=qA();
int tries=0;
static int ban[qx][qx];
static int qC=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qx]={},in[qx]={};
auto w=[&](int u,int v){
Link z=zr[u][v];return z.qq*denom-z.zw*rho;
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
int z5=0; for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
bool narrow=z5<n*100;
double qm=heat/n;
int Qj[qx]={},Zd=0;
qF qs=ans;
double qS=qa.q3();
static float qp[qx][qx];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qp[i][j]=w(i,j);
static float qr[qx][qx];
vector<pair<int,int>> touched;
auto zp=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qp[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qs[k-1],v=qs[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qp[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zZ=0,q7=6;
zP QB(ans);
double QE=0;
while(qA()<stop){
double rent=0;
if(QY>1){
qS=QB.value.q3()-QE;
rent=(QY-1)*zm*clamp(6.2*(stop-qA())/(stop-begin)-.54,0.,1.);
}
zP r=QB;
double z2=QE,zC=0;
qF branch;
double zB=-1e90;
double zz=qa.q3();
++tries;++qC;
int op=0;
double ticket=Qa()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zn(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zn(2);
double zu=qm*(.3+Qa())*(1.25-.82*(qA()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zn(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zR[list[zn(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zn(n+1-l);
if(zn(2))cut+=l;
}
for(int z=op==1?2+zn(14):0;z>0;--z){
int k=1+zn(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qj+qj/800;
r.qz=3;
if(n>=40&&tries%74==9&&qA()+.011<stop){
auto riffle=[&](){
struct Side{
bitset<qx> late;
zy sum;
int lo,hi,len;
zd zH;
double qw;
};
struct Bin{int count;Side qT[4];};
static Bin qB[2][qx];
int zE=clamp(cut-(zn(3)?0:zn(36)),0,n-13);
int qU=min(n,zE+44+zn(96));
int qt=3;
for(int i=zE;i<=qU;i++)qB[0][i].count=qB[1][i].count=0;
qB[0][zE].count=1;
qB[0][zE].qT[0]={{},{},0,n,0,0,0};
double high=-.117/n;
int take=0;
bitset<qx> late;
for(int i=zE;i<qU;i++){
if(i%8==0&&qA()+.002>=stop)return;
for(int t=0;t<2;t++){
auto &g=qB[t][i];
for(int a=0;a<g.count;a++){
auto e=g.qT[a];
int left=r.at(i-1);
double val=e.qw-qp[left][qs[i]];
for(int j=i+1;j<=qU;j++){
int v=qs[j-1];
if(!t){
int x=zE+int(e.late.count());
e.lo=max(e.lo,Lo[v]-x);
e.hi=min(e.hi,Hi[v]-x);
if(e.lo>e.hi||e.hi<e.len)break;
e.late[v]=1;e.sum=e.sum+zt[v];
}else{
int x=zE+e.len;
if(x<Lo[v]||x>Hi[v]||(q1[v]&e.late).any())break;
if(++e.len>e.hi)break;
e.zH+=zQ(e.sum,zt[v]);
}
double sc=val+qp[left][r.at(j)]-(e.zH-g.qT[a].zH)*(zm+rent);
if(t&&e.len>=e.lo&&QB.value.qh+e.zH<=qj){
double s=sc+qp[v][qs[zE]]-qp[v][r.at(j)];
if(s>high){
take=j;high=s;late=e.late;
}
}
auto &q=qB[1-t][j];int p=q.count;
if(p==qt&&q.qT[p-1].qw>=sc)continue;
if(p==qt)p--;else q.count++;
while(p&&q.qT[p-1].qw<sc)q.qT[p]=q.qT[p-1],p--;
e.qw=sc;q.qT[p]=e;
}
}
}
}
if(!take)return;
qF qb=qs;
stable_partition(qb.begin()+zE,qb.begin()+take,[&](int v){return !late[v];});
Sol e=eval(qb);
if(e.qh<=qj&&e.q3()-zp(qb)>max(zB,qS-.12/n)){
qO(qb);zC=zp(qb);zB=e.q3()-zC;branch=move(qb);
}
};
riffle();
}
if(QY>1||(!narrow&&zn(8))){
struct Za{
zP r;
int Qm;
double qz;
};
struct Pick{
zS m;Sol v;
int qd,who,u,vv;
double qw,tax;
};
vector<Za> qB,QF;
qB.reserve(10);QF.reserve(10);
qB.push_back({QB,cut,QE});
double QX=.81+.14*Qa();
int Qk=4+zn(4);
static int Qc[qx][qx];
for(int z=0;z<min(Qx,17)&&qA()<stop;z++){
Pick top[10];int num=0;
double qn=qS-.24/n;
for(int j=0;j<int(qB.size());j++){
auto& qH=qB[j];auto& p=qH.r;
int k=qH.Qm;
Qc[p.at(k-1)][p.at(k)]=qC;
double ze=p.value.q3()-qH.qz;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qC)return;
zd Qg=mode==0?0:zQ(p.zg[b]-p.zg[a],p.zg[d]-p.zg[b]);
if(mode&&p.value.qh+Qg>qj)return;
double q=ze+qp[l][y]+qp[m][t]+qp[h][x]-qp[l][x]-qp[m][y]-qp[h][t]-Qg*zm;
double val=q+QX*loss(u,v)-rent*(p.value.qh+Qg-QB.value.qh);
if(val+.3*zu<=qn)return;
val+=.3*zu*Qa();
if(val<=qn)return;
int zR=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zR=r;break;}
if(zR<num&&val<=top[zR].qw)return;
zS mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qh+Qg,p.value.qe+zr[l][y]+zr[m][t]+zr[h][x]-zr[l][x]-zr[m][y]-zr[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qH.qz+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zR==num)num=min(num+1,Qk);
while(zR&&top[zR-1].qw<val){top[zR]=top[zR-1];zR--;}
top[zR]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qn=top[num-1].qw;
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
add(p.zR[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
add(1+p.zR[v],false);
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
int i=p.zR[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
int i=p.zR[u]+1;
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
if(zq)enumerate(integral_constant<int,0>{});
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QF.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QF.push_back({qB[p.who].r,p.qd,p.tax});
auto& row=QF.back().r;
row.apply(p.m,p.v);
double qw=p.v.q3()-p.tax-rent*(p.v.qh-QB.value.qh);
if(qw>max(zB,qS-.16/n)){zB=qw;branch=row.qI;zC=p.tax;}
}
if(qa.q3()>zz+1e-12)break;
qB.swap(QF);
}
}else
for(int t=0;t<Qx&&qA()<stop;t++){
zS qk{};
Sol qZ;
double high=-1e9,zv=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zS QV{};
double bias=.019/n;
auto qP=[&](zS m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qC||ban[y][q]==qC)return;
double zA=qp[l][u]+qp[y][q]-qp[l][x]-qp[z][q];
if(b==c)zA+=qp[z][x]-qp[y][u];
else zA+=qp[z][r.qI[b]]+qp[r.qI[c-1]][x]-qp[y][r.qI[b]]-qp[r.qI[c-1]][u];
zy X=r.zg[b]-r.zg[a],Y=r.zg[c]-r.zg[b],Z=r.zg[d]-r.zg[c];
zd dc=zQ(X,Y+Z)+zQ(Y,Z);
zd qh=r.value.qh+dc;
if(qh>r.Ql)return;
double qq=zA-zm*(dc+3*(max(0LL,qh-qj)-max(0LL,r.value.qh-qj)));
if(qq<=zv)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qC)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qI[b]]==qC||ban[r.qI[c-1]][x]==qC)return;
check(z,r.qI[b],a+d-c);check(r.qI[c-1],x,a+d-b);
}
double ql=qq+min(floorGap,weak)*credit+zu*Qa();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qv;qv=zc;zc=ql;QV=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zn(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zd)return;
Qj[i]=Zd;zc=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qP({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qP({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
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
high=merit;qk=QV;qZ=ins;qd=send;
zv=max(zv,high-bias-floorGap*credit-zu);
}
}
};
++Zd;
int rad=narrow?17:close?7:zn(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zR[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zR[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.zE,qk.Q6,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qC;
auto [a,b,c,d]=qk;
auto qz=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z2-=qz(a)+qz(b)+qz(d)+(b==c?0:qz(c));
r.apply(qk,qZ);
z2+=qz(a)+qz(a+d-c)+qz(d)+(b==c?0:qz(a+d-b));
if(qa.q3()>zz+1e-12){break;}
if(t>=1&&r.value.qh<=qj&&r.value.q3()-z2>zB&&r.value.q3()-z2>qS-.175/n){
zB=r.value.q3()-z2;zC=z2;branch=r.qI;
}
if(r.value.q3()<zz-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zG(ans,r.qI,zn(2),stop);
bool win=qa.q3()>zz+1e-12;
if(win){zZ=0;q7=max(6,q7-2);}
else if(++zZ%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zB>qS?2:.28);
if(win||zZ>=340){
if(zZ>=340||touched.size()>30)reset();
zZ=0;qs=ans;QB=zP(ans);QE=zp(ans);qS=qa.q3()-QE;
}else if(zB+zC>zz-.86/n&&zB>qS+drift*log(Qa())){
qs=move(branch);qS=zB;QE=zC;QB=zP(qs);
}
if(zZ&&zZ%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zn(n-1),u=qs[j-1],v=qs[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QE=zp(qs);qS=QB.value.q3()-QE;
}
}
reset();
}
void search(){
if(QJ()){Qo=true;return;}
const double hard=zM-.015;
double qf=min(hard,max(qA()+.75,zM*.35));
if(!qi) QD(min(hard*.2,qA()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=hard-.02;
if(range>=n*95&&(qi||zq))qf=min(qf,qA()+.61);
if(qa.qh>qj) rescue(hard);
if(qa.qh>qj||qA()>=qf)return;
QS();
if(qi){
qO(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zq){
for(int t=0;t<3&&!Qo&&qA()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qO(matching(denom,0.,0.,min(qf*.30,qA()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qo)return;
zP Zc(ans);
Zc.z1(min(qf,qA()+.14),16);
if(zq&&qi) zN(min(qf,qA()+.65));
int z5=0;
for(int u=0;u<n;++u) z5+=Hi[u]-Lo[u];
bool zB=!qi&&z5<75*n;
qF Qi=q8;
if(!qi&&z7.qh<qj-qj/200){
for(int q6=0;q6<4&&qA()<qf*.13;++q6){
qF qb=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qb).qh>qj)continue;
zP zx(qb);
qO(qb);
zx.z1(min(qf,qA()+.023),5);
zG(ans,zx.qI,q6%2,min(qf,qA()+.012));
}
}
double QZ=qa.q3();
int zZ=0;
for(int qo=0;qA()<qf;++qo){
if(qa.q3()>QZ+1e-8){QZ=qa.q3();zZ=0;}
else ++zZ;
if(zZ>=5&&qA()>.94&&(n<=68||z5<=9*n))break;
bool qY=!zq&&z7.qh>=qj-qj/200;
if(zB&&!qY&&qA()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qk=min(qo%3==0?620:470,148000/n);
qF zx=Qq(ans,w,Qk,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qA()+.50),true);
if(eval(zx).qh<=qj){
zP tune(zx);
tune.z1(min(qf,qA()+.03),5);
}
}
if(!qi&&qA()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qA()+(qY?.25:.12)));
}
if(qY&&!qi&&qA()<qf){
int qE=qo%3==0?14:qo%3==1?21:10;
int qt=min(520,106000/n);
Qq(qo%3==0?q8:ans,qE,qt,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qA()+.49),true);
}
if(qo&&!qi){
double qc=min(qf,qA()+.035);
for(int k=0;k<3&&qA()<qc;++k) remix(ans,qc,qY?10:2);
}
if(zq&&qi&&qo) zN(min(qf,qA()+.15));
qF old=ans;
qF qb=ans;
if(qo%4==2&&(qY||qi||qo>4)){
qF qv=(!qY&&!qi)?
bundles(q8,.1,zn(2)):qX(q8,zn(2),.6+Qa()*2.);
Sol v=eval(qv);
if(v.qh<=qj){
qO(qv);
qb=move(qv);
} else if(qY) qb=q8;
}
if(qo&&qi&&qo%3==1){
qF qv=matching(max(1,Q+qa.qe.qq),zq?0.:5.,.02*Qa(),min(qf,qA()+.12));
if(eval(qv).qh<=qj){
qO(qv);
qb=move(qv);
}
}
zP work(move(qb));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zq&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qi) slice*=.45;
if(zB&&!qY) slice*=.68;
double reserve=qi?0.:.10;
Zb(work,min(qf-reserve,qA()+slice),qo);
if(!qi&&qA()<qf){
double qc=min(qf,qA()+.050);
zG(ans,work.qI,qo&1,qc);
zG(ans,Qi,!(qo&1),qc);
zG(ans,old,qo&1,qc);
Qi=work.qI;
}
if(qA()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zP polish(ans);
polish.z1(min(qf,qA()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qh<=qj)Zg(zM-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
