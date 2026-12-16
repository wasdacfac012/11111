#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zf = long long;
using qD = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qw = 501;
constexpr zf INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zK = 4.30;
double qy(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zs(int count){ return (uint64_t(rng())*count)>>32; }
double z9(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t qW=0,size=0;
int qe(){
if(qW==size){
size=fread(buffer,1,sizeof buffer,stdin);
qW=0;
if(!size)return -1;
}
return buffer[qW++];
}
zf qV(bool Qq=false){
int c=qe();
while (c>=0&&c<=' ') c=qe();
zf value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qe();
}
if(!Qq)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qe(); c>='0'&&c<='9'; c=qe(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zt;
struct Link{
int qp=0,zr=0;
Link operator+(Link b) const{ return{qp+b.qp,zr+b.zr}; }
Link operator-(Link b) const{ return{qp-b.qp,zr-b.zr}; }
};
struct zE{
zf zw=0,zS=0;
zE operator+(zE b) const{ return{zw+b.zw,zS+b.zS}; }
zE operator-(zE b) const{ return{zw-b.zw,zS-b.zS}; }
};
zf zT(zE a,zE b){ return b.zw*a.zS-a.zw*b.zS; }
int n,Q,Lo[qw],Hi[qw];
zf qj,zj;
double zn;
zE zu[qw];
Link zp[qw][qw];
qD pre[qw],z4[qw],topo;
bitset<qw> q3[qw],succs[qw];
bool qi=true,zq=true;
struct Sol{
zf qg=INF;
Link qd;
double zc() const{
return log(max(1e-100,double(Q+qd.qp))) - qg*zn - qd.zr*rho;
}
bool beats(const Sol& qx) const{
if(qg==INF)return false;
if(qg>qj||qx.qg>qj)return qg<qx.qg;
return zc()>qx.zc()+1e-13;
}
};
Sol qa,z7;
qD ans,q9;
bool readProblem(){
n=zt.qV();
if(n<1||n>=qw)return false;
zf Q4=zt.qV();
qj=zt.qV();
zn=1./qj;
for(int i=0;i<n;++i){
Q+=zt.qV(true);
zu[i]={zt.qV(),zt.qV()};
zj+=Q4*zu[i].zS+zt.qV()*zu[i].zw;
if(zT(zu[i],zu[0])) zq=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qp=zt.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zr=zt.qV(true);
int m=zt.qV();
qi=(m==0);
while (m--){
int u=zt.qV()-1,v=zt.qV()-1;
z4[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qS(n);
for(int u=0;u<n;++u){
Lo[u]=zt.qV()-1;
Hi[u]=zt.qV()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qS[u]=pre[u].size();
if(!qS[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:z4[u]){
q3[v]|=q3[u];
q3[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qS[v]) topo.push_back(v);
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
Sol value{zj,{}};
zf context=0;
bitset<qw> Qj;
int q2=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qg+=context*zu[u].zS;
context+=zu[u].zw;
value.qd=value.qd+zp[q2][u];
q2=u;
}
return value;
}
void qT(const qD& qc){
Sol v=eval(qc);
if(v.qg<z7.qg){
z7=v;
q9=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qz(n),q8(all+1);
vector<zf> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qz[i]|=1<<u;
}
for(int qr=1;qr<=all;++qr)
q8[qr]=q8[qr&(qr-1)]+zu[__builtin_ctz(qr)].zw;
tail[all]=0;
for(int qr=all-1;qr>=0;--qr){
for(int s=qz[__builtin_popcount(qr)]&~qr;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qr))
tail[qr]=min(tail[qr],tail[qr|(1<<u)]+q8[qr]*zu[u].zS);
}
}
qD zC;
int qr=0;
for(int k=0;k<n;++k){
for(int s=qz[k]&~qr;s;s&=s-1){
int u=__builtin_ctz(s),qe=qr|(1<<u);
if(!(qK[u]&~qr)&&tail[qr]==tail[qe]+q8[qr]*zu[u].zS){
zC.push_back(u);
qr=qe;
break;
}
}
}
qT(zC);
if(n>11)return false;
zC.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z6,Sol cur,int qU)->void{
if((++calls&4095)==0&&qy()>zK*.55) done=false;
if(!done)return;
if(z6==all){
if(cur.beats(qa)) qT(zC);
return;
}
for(int s=qz[zC.size()]&~z6;s;s&=s-1){
int u=__builtin_ctz(s),qe=z6|(1<<u);
zf qg=cur.qg+q8[z6]*zu[u].zS;
if(qK[u]&~z6||qg+tail[qe]>qj)continue;
zC.push_back(u);
visit(visit,qe,{qg,cur.qd+zp[qU][u]},u);
zC.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zj,{}},n);
return done;
}
qD qY(const qD& hint,bool qh,double focus){
vector<int> Qd(n),rel(n),QG(n),qS(n),zy(n);
for(int k=0;k<n;++k){
int u=hint[k];
zy[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qd[u]=qh?n-1-Lo[u]:Hi[u];
++QG[Qd[u]];
qS[u]=(qh?z4[u]:pre[u]).size();
}
for(int i=0,zD=0;i<n;++i){
zD+=QG[i];
QG[i]=i+1-zD;
}
qD result;
int q2=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qS[u]||rel[u]>i||Qd[u]>bound)continue;
Link zR=qh?zp[u][q2]:zp[q2][u];
double bid=-double(zy[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qp/qm-rho*zR.zr)+.04*z9());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qS[pick]=-1;
for(int v:(qh?pre[pick]:z4[pick])) --qS[v];
for(int j=i+1;j<Qd[pick];++j) --QG[j];
result.push_back(pick);
q2=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qD cover(bool qh=false){
qD qv(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qu)->bool{
for(int v:(qh?pre[u]:z4[u])) if(Qc[v]!=qu){
Qc[v]=qu;
if(qv[v]<0||self(self,qv[v],qu)){
qv[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qv;
}
qD contract(qD qv,bool qh,bool& unique){
vector<zE> size(zu,zu+n);
vector<qD> za(n);
for(int i=0;i<n;++i) za[i]={i};
qD qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!za[v].empty()){
zf zB=u<0?0:zT(size[u],size[v]);
if(u<0||(qh?zB>0:zB<0)){
u=v;
tie=false;
} else if(!zB) tie=true;
}
if(tie) unique=false;
auto& dest=qv[u]<0?qX:za[qv[u]];
dest.insert(dest.end(),za[u].begin(),za[u].end());
za[u].clear();
if(qv[u]>=0) size[qv[u]]=size[qv[u]]+size[u];
for(int& p:qv) if(p==u) p=qv[u];
}
if(qh) reverse(qX.begin(),qX.end());
return qX;
}
void Qs(const qD& a,const qD& b,double zm,int Qw){
if(a.empty()||b.empty()||qy()>=zm)return;
const qD* zh[2]={&a,&b};
int QS[qw],where[qw],qK[qw]={};
int count[2]={int(a.size()),int(b.size())};
zf zw[2][qw]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zh[s])[j];
QS[u]=s;
where[u]=j;
zw[s][j+1]=zw[s][j]+zu[u].zw;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zD=(count[0]+1)*stride;
struct Step{ zf qJ; int u,to; };
struct Cell{
zf low=INF;
Step move[2];
int qS=0;
};
vector<Cell> grid(zD);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zO=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zh[s])[index],to=at+(s?1:stride);
if(zO<Lo[u]||zO>Hi[u]||qK[u]>zO-index||grid[to].low==INF)continue;
zf qt=zu[u].zS*(zw[0][i]+zw[1][j])+grid[to].low;
state.low=min(state.low,qt);
state.move[state.qS++]={qt,u,to};
}
for(int k=0;k<state.qS;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zf Qx=qj-zj-grid[0].low;
qD qc;
for(int at=0;at!=zD-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qc.push_back(move.u);
at=move.to;
}
qT(qc);
if(Qx<0)return;
vector<array<double,2>> value(zD);
double zJ=1,low=1,high=0;
for(int it=0;it<Qw&&qy()<zm;++it){
double qm=max(1,Q+qa.qd.qp);
auto zR=[&](int u,int v){ return zp[u][v].qp/qm-zp[u][v].zr*rho; };
for(int at=zD-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qS;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qS ? -1e100:0.;
for(int h=0;h<zd.qS;++h)
future=max(future,zR(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qJ*zn;
}
}
int q2=n;
zf qN=Qx;
qc.clear();
bool constrained=false;
for(int at=0;at!=zD-1;){
auto& cell=grid[at];
int k=0;
if(cell.qS==2){
k=value[at][1]+zR(q2,cell.move[1].u)>value[at][0]+zR(q2,cell.move[0].u);
if(cell.move[k].qJ>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qJ;
q2=x.u;
qc.push_back(q2);
at=x.to;
}
qT(qc);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qd.qp==qm)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qD zo,const qD& qe){
int a[3][qw],l[3]={},id[qw],at[qw],need[qw][3]={};
zf sum[3][qw]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qe[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zu[u].zw;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zS=1;
for(int pass=0;pass<9&&qy()<zK*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qy()>zK*.65)return false;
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
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zr*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zu[u].zw)*zu[u].zS*zn*zS;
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
Sol r=eval(q);qT(q);
if(r.qg>qj){zS*=10;continue;}
if(zS>1)return false;
if(qm==Q+r.qd.qp)return true;
qm=max(1,Q+r.qd.qp);
}
return false;
}
double qL[2][qw],QX=1;
bool pr;
template<class F>void QC(F c,double Qz,int Qw,double q2){
double QZ[2][qw]={};
for(int h=0;h<Qw&&qy()<q2;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qz;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qL,QZ,sizeof QZ);
}
void braid(qD zo,const qD& qe,int qq,double zS,double qb,bool rev,double Q2){
int m=zo.size();
if(m<2||m>96||qy()>=qb)return;
int nx[qw],id[qw],Qd[qw],Qp[qw],Qv[qw]={};
qD zh[96];
zE suf[qw];
for(int i=0;i<m;i++){
auto& l=zh[i];
for(int u=zo[i];u>=0;u=qe[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q2=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q2;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zE a=zu[u];if(rev)swap(a.zS,a.zw);
suf[u]=suf[q2]+a;Qv[u]=Qv[q2]+1;q2=u;
}
}
static zf D[qw][qw],qJ[qw][qw];
static double link[qw][qw];
double qm=max(1,Q+max(qa.qd.qp,60000*(n-1)));
zf zg=zj;
for(int i=0;i<m;i++)for(int u:zh[i]){
zg+=(suf[u].zw-suf[nx[u]].zw)*suf[nx[u]].zS;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qp[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zw-suf[nx[x]].zw)*suf[y].zS;
};
zf x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zg+=D[zh[i][0]][zh[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qp/qm-e.zr*rho;
}
if(m>=5&&m<=25){
QC([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qp[i]+1>Qd[j]||Qp[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qw][qw],Z[qw][qw],P[qw][qw];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zn*n*zS;};
auto Qz=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||Qp[p]+1>Qd[q]||Qp[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qz(u,v),Qz(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qU,q2;zf qt;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QB[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qU,u;};
vector<Record> hist;hist.reserve(2*qq*n);
State first{};first.alt=nil;first.top={0,-1,n,zg};
for(int i=0;i<m;i++)first.QB[i]=zh[i][0];
vector<State> qC(1,first),zU;
int size=1;while(size<2*m*qq)size*=2;
vector<int> qu(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qq);
uint64_t QO[qw],zz=67438199;
for(int i=0;i<n;i++){zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;QO[i]=zz;}
double Ze=zS*zn;
double bias[qw];
for(int u=0;u<n;u++)bias[u]=log(Qv[u])*Q2/n;
for(int k=0;k<n;k++){
if(qy()>qb)return;
buf.clear();
for(int s=0;s<int(qC.size());s++){
const auto& p=qC[s];auto a=p.QB;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qh!=-1||Qd[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?z4[u]:pre[u]))if(Qv[a[id[v]]]>=Qv[v]){ok=false;break;}
if(!ok)continue;
zf c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qt+c<=qj?p.top.val+link[p.top.q2][u]:-1e90;
double y=p.alt.qt+c<=qj?p.alt.val+link[p.alt.q2][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qU,u,q.qt+c};
uint64_t key=p.key^QO[u];
int h=key&(size-1);
while(qu[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qu[h]!=k){
qu[h]=k;who[h]=buf.size();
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
zU.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zU[j];
t=qC[b.src];t.key=b.key;t.QB[b.i]=nx[t.QB[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qU,e->q2});e->qU=hist.size()-1;
}
}
qC.swap(zU);
}
for(auto e:{qC[0].top,qC[0].alt})if(e.val>-1e80){
qD qc;
for(int k=e.qU;k>=0;k=hist[k].qU)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qT(qc);
}
}
bool QJ(){
qD ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qT(qY(ql,false,0));
qT(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qg<=qj;
if(smallProblem())return true;
qD qv=cover();
qD qe(n,-1),zo;
for(int u=0;u<n;++u){
if(qv[u]<0) zo.push_back(u);
else qe[qv[u]]=u;
}
if(zo.size()==1)return qa.qg<=qj;
if(zo.size()==3&&weave(zo,qe))return true;
int z5=0;
for(int u=0;u<n;u++)z5+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z5>60*n){
int m=zo.size();
int qq=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qy()<1.6;z++){
braid(zo,qe,z?qq:qq/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qD zh[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qe[u]) zh[s].push_back(u);
Qs(zh[0],zh[1],min(zK*.65,qy()+.25),22);
}
if(zq)return false;
qD zy(n);
for(int k=0;k<n;++k) zy[topo[k]]=k;
for(int mode=0;mode<14&&qy()<zK*.25;++mode){
bool back=mode%2;
qD forest(n,-1);
if(mode==0) forest=qv;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q5=back?z4[u]:pre[u];
for(int p:q5){
int& old=forest[u];
if(old<0||(back?zy[p]<zy[old]:zy[p]>zy[old])) old=p;
}
}
bool unique=false;
qD qc=contract(forest,back,unique);
for(int i=0;i<n;++i) zy[qc[i]]=i;
Sol v=eval(qc);
qT(qc);
if(v.qg==qj&&unique)return true;
if(v.qg>qj){
qT(qY(qc,back,0));
qT(qY(qc,!back,0));
}
if(qa.qg<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zT(zu[x],zu[y])>0;});
qT(qY(ql,false,0));
qT(qY(ql,true,0));
return false;
}
bool Qo=false;
qD matching(double qm,double zS,double noise,double qb,const vector<qD>& pieces={}){
const bool q6=!pieces.empty();
int m=q6?int(pieces.size()):n+1;
auto expand=[&](const qD& qe){
qD qc;
qc.reserve(n);
for(int u=qe[m-1];u!=m-1;u=qe[u]){
if(!q6) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qt=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qt(u,v)=1e10;continue;}
if(q6){
Link e=zp[pieces[u].back()][pieces[v].front()];
qt(u,v)=rho*e.zr-e.qp/qm;
continue;
}
double w=rho*zp[u][v].zr-zp[u][v].qp/qm;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zS*max(0LL,-zT(zu[u],zu[v]))*zn;
}
qt(u,v)=w+noise*z9()/n;
}
vector<int> zX(m,-1),qe(m,-1),qU(m);
vector<double> zk(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zx=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,q4=-1;
double QL=0;
while (u!=-1){
double zg=u==QI?0:QL-qt(u,qe[u])+zk[qe[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zg+qt(u,j)-zk[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qU[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zX[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zx+1e-12)return false;
QL=qF[v];
done[v]=1;
q4=v;
u=zX[v];
}
for(int j=0;j<m;++j) if(done[j]) zk[j]+=qF[j]-QL;
while (q4>=0){
u=qU[q4];
zX[q4]=u;
swap(qe[u],q4);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qy()>=qb)return{};
if(!augment(row))return{};
}
if(zq&&zS==0&&noise==0&&qm==Q+qa.qd.qp){
double internal=0;
if(q6) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zr-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qy)->void{
if(qy()>=qb||Qy>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qt(i,qe[i]);
double Q1=log(qm)-1.+Q/qm-sum-z7.qg*zn;
if(Q1<=qa.zc()+1e-12)return;
vector<int> cycle;
bitset<qw> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> QA;
for(int u=i;!Qj[u];u=qe[u]){
Qj.set(u);
++size;
if(!locked[qe[u]]) QA.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qT(expand(qe));
return;
}
if(QA.empty())return;
if(cycle.empty()||QA.size()<cycle.size()) cycle=move(QA);
}
auto oldNext=qe,oldOwner=zX;
auto oldPotential=zk;
int Qq=0;
for(int u:cycle){
if(qy()>=qb||explored>40000){complete=false;break;}
int v=qe[u];
qe[u]=zX[v]=-1;
forbidden[u*m+v]=1;
double zx=qt(u,v)-zk[v]+Q1-qa.zc();
if(augment(u,zx)) dfs(dfs,Qy+1);
forbidden[u*m+v]=0;
qe=oldNext;
zX=oldOwner;
zk=oldPotential;
locked[v]=1;
++Qq;
}
for(int k=0;k<Qq;++k) locked[qe[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q6&&leafBound<=qa.zc()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z8(m,-1);
int zl=0;
for(int i=0;i<m;++i) if(z8[i]<0){
for(int j=i;z8[j]<0;j=qe[j]) z8[j]=zl;
++zl;
}
priority_queue<Join> Q3;
auto qR=[&](int u,int v){
if(z8[u]==z8[v])return;
int x=qe[u],y=qe[v];
Q3.push({qt(u,y)+qt(v,x)-qt(u,x)-qt(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qR(u,v);
while (zl>1){
if(qy()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z8[u]==z8[v]||qe[u]!=x||qe[v]!=y)continue;
int old=z8[v];
for(int& id:z8) if(id==old) id=z8[u];
swap(qe[u],qe[v]);
--zl;
for(int i=0;i<m;++i){ qR(u,i);qR(v,i); }
}
return expand(qe);
}
void zL(double qb){
if(n<12)return;
vector<double> zy(n);
qD cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qy()<qb;++iter){
double qm=max(1,Q+qa.qd.qp);
int size=min(n-1,25+zs(min(n,120)));
int center=zs(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zp[u][v].qp/qm-rho*zp[u][v].zr);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z9();
switch (iter%4){
case 0: z+=3.*zR(u,v);break;
case 1: z-=2.*max({zR(u,pivot),zR(pivot,u),zR(v,pivot),zR(pivot,v)});break;
case 2: z+=zR(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
zy[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return zy[a]<zy[b];});
bitset<qw> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qD> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qT(matching(qm,0.,0.,min(qb,qy()+.014),QP));
}
}
struct Node{
zf zw,z0;
int begin,end;
};
struct Edge{
int u,to;
zf qJ;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qg<=qj&&upperLog<=qa.zc()+1e-11;
}
void qZ(vector<Node>& qP,vector<Edge>& qd,double qb,bool qO=false,bool full=false){
auto QN=[&](const qD& zC,zf=INF){
if(qO) qT(qD(zC.rbegin(),zC.rend()));
else qT(zC);
};
int end=qP.size()-1;
qP[end].z0=0;
for(int i=end-1;i>=0;--i){
Node& qG=qP[i];
int qT=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qd[j];
if(qP[x.to].z0==INF)continue;
x.qJ+=qP[x.to].z0;
qG.z0=min(qG.z0,x.qJ);
qd[qT++]=x;
}
qG.end=qT;
for(int j=qG.begin;j<qG.end;++j) qd[j].qJ-=qG.z0;
}
if(qP[0].z0>=INF)return;
const zf Ql=qj-zj-qP[0].z0;
qD qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qP[i].begin;
while (qd[e].qJ) ++e;
qc.push_back(qd[e].u);
i=qd[e].to;
}
QN(qc,qj-Ql);
if(Ql<0)return;
vector<zf> QH(qP.size(),INF);
QH[0]=0;
int z6=0;
for(int i=0;i<end;++i){
auto& qG=qP[i];
int begin=qG.begin;
qG.begin=z6;
if(QH[i]<=Ql) for(int j=begin;j<qG.end;++j){
Edge x=qd[j];
zf qt=QH[i]+x.qJ;
if(qt>Ql)continue;
QH[x.to]=min(QH[x.to],qt);
qd[z6++]=x;
}
qG.end=z6;
}
qd.resize(z6);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zf lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qd.qp);
auto zG=[&](int u,int v){
if(qO) swap(u,v);
return zp[u][v].qp/qm-rho*zp[u][v].zr;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qy()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qy()>=qb)return;
const auto& qG=qP[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qd[j];
const auto& dest=qP[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qd[p].value+zG(x.u,qd[p].u));
x.value=qk-lambda*zn*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zf zQ=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qG=qP[i];
int Qn=qG.begin;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qd[p].value+zG(prevJob,qd[p].u);
if(d>qk){qk=d;Qn=p;}
}
const auto& x=qd[Qn];
zQ+=x.qJ;
qp+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zf left=Ql;
qc.clear();
int q2=n;
for(int i=0;i!=end;){
const Node& qG=qP[i];
int Qn=-1;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qd[p].value+zG(q2,qd[p].u);
if(d>qk&&qd[p].qJ<=left){
qk=d;
Qn=p;
}
}
auto& x=qd[Qn];
qc.push_back(x.u);
left-=x.qJ;
q2=x.u;
i=x.to;
}
QN(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zn*(double(Ql)-qj-lambda*zQ+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Ql&&(lambda==1||zQ==Ql) &&
qm!=max(1,Q+qa.qd.qp)&&pass<4){
qm=max(1,Q+qa.qd.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Ql){
lo=lambda; lowGain=qp; lowCost=zQ;
} else{
hi=lambda; highGain=qp; highCost=zQ;
if(lambda==1||zQ==Ql)break;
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
const double qW=log(qm)-1.+Q/qm-(qj-Ql)*zn;
double q4=qa.zc()-qW;
struct Label{ double zG; zf money; int qe; };
vector<int> first(qd.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qU,zf cash,double qM)->void{
if((++calls&2047)==0&&(qy()>=qb||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qM>q4+1e-12){
QN(qc);
q4=qa.zc()-qW;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=qP[qG].begin;p<qP[qG].end;++p){
const Edge& x=qd[p];
if(x.qJ>cash)continue;
double value=zG(qU,x.u)+x.value;
if(qM+value+(lambda-1)*cash*zn<=q4+1e-12)continue;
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
const Edge& x=qd[p];
zf rest=cash-x.qJ;
double zI=qM+zG(qU,x.u)-x.qJ*zn;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zG>=zI){dominated=true;break;}
if(z.money<=rest&&z.zG<=zI) *link=z.qe;
else link=&z.qe;
}
if(dominated)continue;
labels.push_back({zI,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zI);
qc.pop_back();
}
};
explore(explore,0,n,Ql,0.);
}
void QD(double qb){
using Set=bitset<qw>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qq=0;
for(int u=0;u<n;++u) qq+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qq);
}
if(peak>32&&n>20){
qD qv=cover();
if(count(qv.begin(),qv.end(),-1)>4)return;
}
struct Prefix{ Set z6; uint64_t key; };
uint64_t hashes[qw];
uint64_t zz=913187;
for(int u=0;u<n;++u){
zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;
hashes[u]=zz;
}
vector<Prefix> qC(1),zU;
vector<Node> qP(1,{0,INF,0,0});
vector<Edge> qd;
vector<int> table(65536,-1),qu(65536,-1);
int zg=0;
for(int k=0;k<n;++k){
qD qN;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zU.clear();
int QT=qP.size();
for(const auto& p:qC){
if((zg&255)==0&&(qy()>qb||qd.size()>680000||qP.size()>240000))return;
qP[zg].begin=int(qd.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z6[qN[j]]){
if(forced>=0){ forced=-2;break; }
forced=qN[j];
}
int branches=0;
if(forced!=-2) for(int u:qN){
if(forced>=0&&Hi[u]>k)break;
if(p.z6[u]||(q3[u]&~p.z6).any())continue;
if(++branches>30)return;
Set add=p.z6;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qu[h]==k&&zU[table[h]].z6!=add) h=(h+1)&65535;
if(qu[h]!=k){
if(zU.size()>=25000)return;
qu[h]=k;
table[h]=int(zU.size());
zU.push_back({add,key});
qP.push_back({qP[zg].zw+zu[u].zw,INF,0,0});
}
qd.push_back({u,QT+table[h],qP[zg].zw*zu[u].zS,0});
}
qP[zg].end=int(qd.size());
++zg;
}
if(zU.empty())return;
qC.swap(zU);
}
if(qy()<qb&&qC.size()==1) qZ(qP,qd,qb,false,true);
}
struct zP{
int Q0,Q5,QM,end;
};
struct zN{
qD qI;
int zO[qw];
zE zi[qw];
Sol value;
double qB=0;
zf Ql;
explicit zN(qD zC):qI(move(zC)),value(eval(qI)),Ql(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zO[u]=k;
zi[k+1]=zi[k]+zu[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q7(zP m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z4[u]) if(zO[v]>=b&&zO[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zO[v]>=b&&zO[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qI[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qI[k]])return false;
}
return true;
}
double test(zP m,double qn,Sol& q1,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qi&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qn;
zf Qg=0;
if(!zq){
zE left=zi[b]-zi[a],middle=zi[c]-zi[b],right=zi[d]-zi[c];
Qg=zT(left,middle+right)+zT(middle,right);
}
zf qg=value.qg+Qg;
if(qg>Ql)return qn;
int QB=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zB=zp[QB][u]+zp[y][tail]-zp[QB][x]-zp[v][tail];
if(b==c) zB=zB+zp[v][x]-zp[y][u];
else{
int f=qI[b],l=qI[c-1];
zB=zB+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qg*zn+rho*zB.zr;
if(qg>qj||value.qg>qj)
charge+=qB*zn*(max(0LL,qg-qj)-max(0LL,value.qg-qj));
int zg=Q+value.qd.qp;
double gainChange=0;
if(zB.qp){
if(zg>0&&zg+zB.qp>0){
double r=double(zB.qp)/zg;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zB.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QK&&!Q7(m)))return qn;
q1={qg,value.qd+zB};
return deltaScore;
}
void apply(zP m,Sol q1){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q1;
if(value.beats(qa)||value.qg<z7.qg) qT(qI);
}
void z1(double qb,int sweeps){
Ql=max(qj,value.qg);
qB=value.qg>qj?1e9:0;
qD anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qy()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zs(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qy()>=qb)return;
double qn=1e-13;
Sol q1;
zP qk{};
auto consider=[&](zP m){
Sol zI;
double d=test(m,qn,zI);
if(d>qn){
qn=d;
qk=m;
q1=zI;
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
apply(qk,q1);
Ql=max(qj,value.qg);
}
}
}
}
};
vector<int> outE[qw],inE[qw];
void QR(){
int z5=0;for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
pr=z5>=70*n&&n>50&&qy()<1.14;
if(pr&&!zq&&qj>=z7.qg&&qj-z7.qg<=qj/82)
QX=clamp(.047*qj/(qj-z7.qg+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qg<=qj)qm=max(qm*.8,double(Q+qa.qd.qp));
qD s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zT(zu[i],zu[j])>0;});
int loc[qw];
zE cum[qw];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zu[s[i]];}
static float ql[qw][qw];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zr-zp[i][j].qp/qm;
if(!zq){
zE p=zu[i]+zu[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zT(zu[s[k]],p)>0) l=k+1;
else h=k;
}
zf d=zT(zu[s[a]],cum[l]-cum[a+1])+zT(cum[b]-cum[l],zu[s[b]]);
if(loc[i]>loc[j])d+=zT(zu[j],zu[i]);
z+=d*zn*.95*QX;
}
ql[i][j]=z;
}
if(pr){
QC([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},zq?.34:.64,15,qy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zP propose(const zN& qc){
int i=zs(n),j=0;
unsigned kind=zs(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int zy=min(zs(wanted.size()),zs(wanted.size()));
j=qc.zO[wanted[zy]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zs(kind>=6?min(33,n):7);
if(zs(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zs(n);
else{
int qE=min(n,kind<11?13:49);
j=i+zs(2*qE+1)-qE;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z5=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zs(min(z5/2,8));
int right=zs(2)?left:1+zs(min(z5-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zs(min(z5-1,12));
int k=zs(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zN& r,double temp){
int i=zs(n);
int len=1;
if(zs(3)) len+=zs(min(n-i,zs(3)?4:14));
int e=i+len;
const qD& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zO[p]<i) lo=max(lo,r.zO[p]+1);
for(int s:z4[u]) if(r.zO[s]>=e) hi=min(hi,r.zO[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qd.qp);
auto zR=[&](int a,int b){
return zp[a][b].qp*slope-zp[a][b].zr*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zE load=r.zi[e]-r.zi[i];
double zb[qw];
zf spare=r.Ql-r.value.qg;
zb[i]=insert(r.at(i-1),r.at(e));
double qk=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zf qt=zT(r.zi[i]-r.zi[j],load);
zb[j]=qt<=spare?insert(r.at(j-1),u)-qt*zn:-1e80;
qk=max(qk,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zf qt=zT(load,r.zi[j+len]-r.zi[e]);
zb[j]=qt<=spare?insert(u,r.at(j+len))-qt*zn:-1e80;
qk=max(qk,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qk) sum+=exp((zb[j]-qk)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z9()*sum)-zb;
if(j==i||j>hi)return;
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol q1;
if(r.test(m,-1e50,q1,true)>-1e50) r.apply(m,q1);
}
void zF(qD a,qD b,bool qh,double qb){
if(a==b||qy()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qw],ib[qw];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qC(1,{0,0}),qe;
vector<Node> qP;
vector<Edge> qd;
qP.reserve(12*n);
qd.reserve(20*n);
qP.push_back({0,INF,0,0});
int index[qw]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qy()>=qb)return;
int qW=qP.size();
qe.clear();
for(auto Q6:qC){
int x=Q6.x,y=Q6.y;
qP[at].begin=int(qd.size());
auto extend=[&](int u){
int zO=qh?n-1-k:k;
if(zO<Lo[u]||zO>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zE q7=zu[u];
if(qh) swap(q7.zw,q7.zS);
if(index[i]<qW){
index[i]=int(qP.size());
qP.push_back({qP[at].zw+q7.zw,INF,0,0});
qe.push_back({i,j});
}
qd.push_back({u,index[i],qP[at].zw*q7.zS,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qP[at++].end=int(qd.size());
}
if(qe.empty())return;
qC.swap(qe);
}
qZ(qP,qd,qb,qh);
}
void bridge(zN& r,double temp){
int k=zs(n),u=r.qI[k];
bool qh=zs(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zs(adj.size()),zs(adj.size()))],j=r.zO[v];
if(qh) swap(k,j);
if(j==k+1)return;
zP qk{};
Sol pick;
double zK=temp*log(z9());
auto qR=[&](zP m){
Sol val;
double d=r.test(m,zK,val);
if(d>zK){zK=d;qk=m;pick=val;}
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
qR({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qR({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qR({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qR({j,k+1-h,k+1-h,k+1});
}
}
if(qk.end) r.apply(qk,pick);
}
void Zb(zN& qX,double qb,int qo){
double begin=qy();
if(qb<=begin)return;
bool q0=!zq&&z7.qg>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zq&&qi) heat*=.48;
if(!zq&&qi&&!qo) heat=.094/n;
if(!q0&&!zq&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qD checkpoint=qX.qI;
qX.Ql=q0&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qy()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((q0||zq?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!q0){
qD qa=ans;
zF(qa,qX.qI,qo&1,min(qb,qy()+.006));
zF(checkpoint,qX.qI,!(qo&1),min(qb,qy()+.006));
checkpoint=qX.qI;
nextJoin+=.16;
}
qX.qB=5+200*t*t*t;
if(t>.83&&qX.value.qg>qj) qX=zN(ans);
if(t>.83) qX.Ql=qj;
if(!q0&&!zq){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QV(qX,temp*.92);
}
for(int q7=0,zD=q0||zq?1024:448;q7<zD;++q7){
zP move=propose(qX);
if(!move.end)continue;
Sol q1;
double zx=temp*log(z9());
if(qX.test(move,zx,q1)>zx) qX.apply(move,q1);
}
}
}
qD Qr(qD ref,int qE,int qq,bool qO,double zS,
double bias,double qb,bool zW=false){
using zM=uint64_t;
if(qy()>=qb||int(ref.size())!=n)return{};
if(qO) reverse(ref.begin(),ref.end());
int loc[qw],rel[qw],Qd[qw];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qE,qO?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qE,qO?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qd.qp);
auto worth=[&](int u,int v){
const Link& e=qO?zp[v][u]:zp[u][v];
return n*(e.qp/qm-rho*e.zr);
};
double row[qw]={},col[qw]={};
for(int q7=0;q7<4&&bias>0;++q7){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qE-1);
int right=a==n?n:min(n,loc[a]+2*qE+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q7&1)?b:a,v=(q7&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qO?q3[v][u]:q3[u][v]))continue;
double z=worth(u,v)-((q7&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q7&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q6((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q6[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,ze;};
struct End{double qM;int u,ze;};
struct Group{zM qr;End qk,qx;};
vector<Zf> history;
history.reserve(2*qq*n);
vector<Group> qA,qe;
const End empty{-1e80,n,-1};
qA.push_back({(zM(1)<<qE)-1,{0,n,-1},empty});
int size=1;
while (size<qq*(4*qE+8)) size*=2;
vector<int> zH(size,-1),qu(size,-1);
vector<zM> keys(size);
qe.reserve(qq*(qE+2));
vector<Node> qP;
vector<Edge> qd;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zY;
int Qe=0;
if(zW){
qP.reserve(n*qq+1);
qP.push_back({0,INF,0,0});
qd.reserve(min(650000,n*qq*4));
list.reserve(qq*(qE+2));
zY.resize(qq*(qE+2)+1);
}
const double Ze=(qO?-1.:1.)*n*zS*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qy()>=qb)return{};
int left=k-qE,right=min(n-1,k+qE);
zM need[64]={},zm[64]={},released=0;
zM full=(zM(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zM(1)<<p;
zm[max(0,Qd[u]-k)]|=zM(1)<<p;
for(int a:(qO?z4[u]:pre[u]))
if(loc[a]>=left) need[p]|=zM(1)<<(loc[a]-left);
}
for(int d=1;d<=qE;++d) zm[d]|=zm[d-1];
qe.clear();
list.clear();
for(const Group& g:qA){
zM z3=full&~g.qr;
zM qz=z3&released;
if(!(g.qr&1)) qz&=1;
for(int d=0;d<qE&&qz;++d){
zM Qm=z3&zm[d];
if(__builtin_popcountll(Qm)>=d+1){qz&=Qm;break;}
}
if(!qz)continue;
const double* a=&q6[g.qk.u*(n+1)];
const double* b=&q6[g.qx.u*(n+1)];
zE crossed;
while (qz){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zM bit=zM(1)<<p;
z3^=bit;
if(qz&bit){
qz^=bit;
if(!(need[p]&~g.qr)){
double s=g.qk.qM+a[u],t=g.qx.qM+b[u];
double value=max(s,t)-Ze*zT(crossed,zu[u]);
if(k==n-1) value+=q6[u*(n+1)+n];
End end{value,u,s>=t?g.qk.ze:g.qx.ze};
zM zd=(g.qr|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qu[h]==k&&qe[zH[h]].qr!=zd) h=(h+1)&(size-1);
if(qu[h]!=k){
qu[h]=k;
keys[h]=zd;
zH[h]=int(qe.size());
qe.push_back({zd,end,empty});
} else{
auto& e=qe[zH[h]];
if(end.qM>e.qk.qM){e.qx=e.qk;e.qk=end;}
else if(end.qM>e.qx.qM) e.qx=end;
}
if(zW) list.push_back({Qe+int(&g-qA.data()),u,zH[h]});
}
}
crossed=crossed+zu[u];
}
}
if(qe.empty())return{};
if(int(qe.size())>qq){
nth_element(qe.begin(),qe.begin()+qq,qe.end(),
[](const Group& a,const Group& b){return a.qk.qM>b.qk.qM;});
if(zW){
zM Qf=(zM(1)<<qE)-1;
for(int i=qq;i<int(qe.size());++i) if(qe[i].qr==Qf){
swap(qe[i],qe[qq-1]);
break;
}
}
qe.resize(qq);
}
if(zW){
int qW=qP.size();
qP.resize(qW+qe.size(),{0,INF,0,0});
fill(zY.begin(),zY.end(),-1);
for(int i=0;i<int(qe.size());++i){
zM key=qe[i].qr;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qu[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qu[h]!=k)return{};
zY[zH[h]]=qW+i;
}
int it=0;
for(int j=Qe;j<qW;++j){
Node& qG=qP[j];
qG.begin=qd.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zY[x.zd];
if(to<0)continue;
int u=x.u;
zE q7=zu[u];
if(qO) swap(q7.zw,q7.zS);
qP[to].zw=qG.zw+q7.zw;
qd.push_back({u,to,qG.zw*q7.zS,0});
}
qG.end=qd.size();
}
Qe=qW;
if(qd.size()>850000)return{};
}
for(auto& g:qe){
auto save=[&](End& e){
history.push_back({e.u,e.ze});
e.ze=int(history.size())-1;
};
save(g.qk);
if(g.qx.qM>-1e75) save(g.qx);
}
qA.swap(qe);
}
qD qc;
for(int i=qA[0].qk.ze;i>=0;i=history[i].ze) qc.push_back(history[i].u);
if(!qO) reverse(qc.begin(),qc.end());
qT(qc);
if(zW&&qy()<qb) qZ(qP,qd,qb,qO);
return qc;
}
void bandSearch(qD zg,int w,double qb){
if(qy()>=qb||zg.empty())return;
vector<Node> qP;
vector<Edge> qd;
qP.reserve(65536);
qd.reserve(230000);
qP.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qe;
vector<int> lookup(1<<(2*w),-1);
int where[qw],qK[qw];
for(int k=0;k<n;++k) where[zg[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qy()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zg[j];
int qr=0;
for(int p:pre[u]) if(where[p]>=left) qr|=1<<(where[p]-left);
qK[j-left]=qr;
}
int nextLayer=qP.size();
qe.clear();
unsigned qz=0;
for(int i=max(0,left);i<=right;++i){
int u=zg[i];
if(Lo[u]<=k&&k<=Hi[u]) qz|=1u<<(i-left);
}
for(int qr:masks){
int id=startLayer++;
qP[id].begin=qd.size();
zf zw=qP[id].zw;
unsigned q5=(qr&1)?qz&~qr:qz&1;
for(;q5;q5&=q5-1){
int j=__builtin_ctz(q5);
if(qK[j]&~qr)continue;
int u=zg[left+j],zd=(qr|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=qP.size();
qP.push_back({zw+zu[u].zw,INF,0,0});
qe.push_back(zd);
}
qd.push_back({u,lookup[zd],zw*zu[u].zS,0});
}
qP[id].end=qd.size();
}
masks.swap(qe);
if(qd.size()>800000||masks.empty())return;
}
qZ(qP,qd,qb);
}
void remix(const qD& qc,double qb,int Qw){
qD zh[2];
int run=1+zs(6),QS=0;
for(int u:qc){
if(!zs(run)) QS^=1;
zh[QS].push_back(u);
}
Qs(zh[0],zh[1],qb,Qw);
}
void rescue(double qb){
for(int k=0;k<90&&qy()<qb&&qa.qg>qj;++k){
bool back=k%2,unique;
auto& qP=back?pre:z4;
for(int u:topo){
auto& qd=qP[u];
for(int i=int(qd.size())-1;i>0;--i) swap(qd[i],qd[zs(i+1)]);
}
qD qc=contract(cover(back),back,unique);
qT(qc);
if(qa.qg>qj) qT(qY(qc,back,0));
}
for(int it=0;qa.qg>qj&&qy()<qb;++it){
if(!q9.empty()){
zN work(q9);
work.z1(min(qb,qy()+.08),12);
if(qa.qg>qj) bandSearch(q9,4,qb);
if(qa.qg>qj&&qy()<qb)
Qr(q9,14+it%3*5,160,it%2,1e11,0.,min(qb,qy()+.25),true);
if(qa.qg<=qj)return;
for(int t=0;t<4&&qy()<qb;++t) remix(q9,qb,0);
}
if(qa.qg<=qj)return;
qD qv(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q5=back?z4[u]:pre[u];
if(!q5.empty()) qv[u]=q5[zs(q5.size())];
}
qD qc=contract(qv,back,unique);
qT(qc);
for(int dir=0;dir<2;++dir){
qD q1=qY(qc,dir,0);
qT(q1);
if(qa.qg<=qj)return;
if(!q1.empty()&&qy()<qb){
zN repair(q1);
repair.z1(min(qb,qy()+.04),8);
}
}
}
}
qD bundles(const qD& Qf,double jitter,bool inverse){
struct Block{
qD qc;
int rel,Qd;
double center;
bitset<qw> in,qU,qe;
};
vector<Block> za(n);
int zX[qw],Qt[qw];
for(int k=0;k<n;++k){
int u=Qf[k];
zX[u]=u;
Qt[u]=k;
auto& b=za[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qU=q3[u]; b.qe=succs[u];b.in.set(u);
b.center=k;
}
auto Qu=[&](int u,int v){
return n*(zp[u][v].qp/max(1.,Q+88000.*(n-1))-zp[u][v].zr*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qM=Qu(u,v);
double row=out[0]==v&&out.size()>1?Qu(u,out[1]):Qu(u,out[0]);
double col=in[0]==u&&in.size()>1?Qu(in[1],v):Qu(in[0],v);
double zB=qM-.5*(row+col);
double zJ=zB+.27*qM+jitter*(z9()-.5);
zJ-=.12*abs(Qt[u]-Qt[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zX[u],b=zX[v];
if(a==b)continue;
auto& x=za[a];auto& y=za[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qU&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qU|y.qU)&~all;
auto z4=(x.qe|y.qe)&~all;
if((pre&z4).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z4.count())});
if(lo>hi)continue;
for(int z:y.qc) zX[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qU=pre;x.qe=z4;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=za[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qD hint;
for(auto [t,a]:sorted){
auto& qc=za[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qY(hint,inverse,0);
}
void unionSearch(const qD& parent1,const qD& parent2,const qD& parent3,double qb){
if(parent1==parent2&&parent2==parent3)return;
struct Group{
bitset<qw> qr;
short mate[qw],where[qw];
int zH;
double zy;
};
qD candidates[qw];
for(int k=0;k<n;k++){
auto &c=candidates[k];
auto add=[&](int u){if(Lo[u]<=k&&k<=Hi[u]&&find(c.begin(),c.end(),u)==c.end())c.push_back(u);};
add(parent1[k]);add(parent2[k]);add(parent3[k]);
if(c.size()>1&&zs(2)){
if(k)add(parent1[k-1]);
if(k+1<n)add(parent1[k+1]);
}
if(k&&c.size()>1&&candidates[k-1].size()>1){
for(int v:candidates[k-1]){
for(int j=0;j<min(3,int(outE[v].size()));j++){
int u=outE[v][j];
if(k+1<n&&parent1[k+1]==u)add(u);
}
}
}
}
int qq=30;
vector<Group> qC(1),qH;
qH.reserve(qq*6);
for(int k=0;k<n;k++){
qC[0].mate[k]=parent1[k];
qC[0].where[parent1[k]]=k;
}
qC[0].zH=0;
vector<Node> qP(1,{0,INF,0,0});
vector<Edge> qd;
int visits[qw]={},qu=0;
double qm=max(1,qa.qd.qp+Q);
bitset<qw> Qq;
for(int k=0;k<n;k++){
if((k&3)==0&&qy()>qb)return;
Qq.set(parent1[k]);
int zH[512];fill_n(zH,512,-1);
qH.clear();
int qW=qP.size();
int begin=qd.size();
for(auto& p:qC){
int from=p.zH;
qP[from].begin=qd.size();
for(int u:candidates[k]){
int i=p.where[u];
if(i<k||(q3[u]&~p.qr).any())continue;
auto qr=p.qr;
qr.set(u);
int h=std::hash<bitset<qw>>()(qr)&511;
while(zH[h]!=-1&&qH[zH[h]].qr!=qr)h=(h+1)&511;
int t=zH[h];
zf qg=qP[from].zw*zu[u].zS;
int q2=k?p.mate[k-1]:n;
double v=p.zy+zp[q2][u].qp/qm-zp[q2][u].zr*rho-qg*zn;
bool better=false;
if(t<0||v>qH[t].zy){
Group x=p;
if(i!=k){
qu++;
auto Q8=[&](auto &&self,int j)->bool{
if(visits[j]==qu)return false;
visits[j]=qu;
for(int y:candidates[j])if(y!=u){
int r=x.where[y];
if(r==k||(r>k&&self(self,r))){
x.mate[j]=y;x.where[y]=j;return true;
}
}
return false;
};
if(!Q8(Q8,i)){
if(t<0)continue;
}else better=true;
}else better=true;
if(better){
x.mate[k]=u;x.where[u]=k;x.qr=qr;x.zy=v;
if(t<0){
t=zH[h]=qH.size();x.zH=t;qH.push_back(x);
}else{x.zH=t;qH[t]=x;}
}
}
qd.push_back({u,t,qg,0});
}
qP[from].end=qd.size();
}
if(qH.empty())return;
if(qH.size()>qq){
nth_element(qH.begin(),qH.begin()+qq,qH.end(),[](const Group& x,const Group& y){return x.zy>y.zy;});
for(int j=qq;j<int(qH.size());j++)if(qH[j].qr==Qq){swap(qH[qq-1],qH[j]);break;}
qH.resize(qq);
}
int q4[192];fill_n(q4,192,-1);
for(auto &x:qH){
q4[x.zH]=qP.size();x.zH=qP.size();qP.push_back({0,INF,0,0});
}
int j=begin;
for(auto &p:qC){
auto &from=qP[p.zH];
int i=from.begin;from.begin=j;
for(;i<from.end;i++){
Edge e=qd[i];int to=q4[e.to];
if(to<0)continue;
qP[to].zw=from.zw+zu[e.u].zw;
e.to=to;qd[j++]=e;
}
from.end=j;
}
qd.resize(j);qC.swap(qH);
}
if(qy()<qb)qZ(qP,qd,qb);
}
void Zg(double stop,double heat){
qD donor1=ans,donor2=ans;
if(n<6||qy()>=stop)return;
double begin=qy();
int tries=0;
static int ban[qw][qw];
static int qu=0;
double denom=1./max(1,Q+qa.qd.qp);
double out[qw]={},in[qw]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qp*denom-z.zr*rho;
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
int Qj[qw]={},Zd=0;
qD qA=ans;
double qU=qa.zc();
static float qt[qw][qw];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qt[i][j]=w(i,j);
static float qs[qw][qw];
vector<pair<int,int>> touched;
auto zD=[&](const qD& a){
double p=0;for(int j=1;j<n;j++)p+=qs[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qs[u][v]=0;qt[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qA[k-1],v=qA[k];
if(!qs[u][v])touched.push_back({u,v});
qs[u][v]+=.064/n;qt[u][v]=w(u,v)-qs[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zZ=0,q8=6;
zN QF(ans);
double QE=0;
while(qy()<stop){
double rent=0;
if(QX>1){
qU=QF.value.zc()-QE;
rent=(QX-1)*zn*clamp(6.2*(stop-qy())/(stop-begin)-.54,0.,1.);
}
zN r=QF;
double z2=QE,Qb=0;
qD branch;
double zV=-1e90;
double zA=qa.zc();
++tries;++qu;
int op=0;
double ticket=z9()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qy=4+zs(q8);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zs(2);
double zv=qm*(.3+z9())*(1.25-.82*(qy()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zs(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zO[list[zs(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qy);
cut=zs(n+1-l);
if(zs(2))cut+=l;
}
for(int z=op==1?2+zs(14):0;z>0;--z){
int k=1+zs(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qj+qj/800;
r.qB=3;
if(QX>1||(!narrow&&zs(8))){
struct Za{
zN r;
int Qm;
double qB;
};
struct Pick{
zP m;Sol v;
int qe,who,u,vv;
double qM,tax;
};
vector<Za> qC,qH;
qC.reserve(10);qH.reserve(10);
qC.push_back({QF,cut,QE});
double QW=.81+.14*z9();
int Qk=4+zs(4);
static int Qc[qw][qw];
for(int z=0;z<min(Qy,17)&&qy()<stop;z++){
Pick top[10];int num=0;
double qn=qU-.24/n;
for(int j=0;j<int(qC.size());j++){
auto& qG=qC[j];auto& p=qG.r;
int k=qG.Qm;
Qc[p.at(k-1)][p.at(k)]=qu;
double zg=p.value.zc()-qG.qB;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qu)return;
zf Qg=mode==0?0:zT(p.zi[b]-p.zi[a],p.zi[d]-p.zi[b]);
if(mode&&p.value.qg+Qg>qj)return;
double q=zg+qt[l][y]+qt[m][t]+qt[h][x]-qt[l][x]-qt[m][y]-qt[h][t]-Qg*zn;
double val=q+QW*loss(u,v)-rent*(p.value.qg+Qg-QF.value.qg);
if(val+.3*zv<=qn)return;
val+=.3*zv*z9();
if(val<=qn)return;
int zO=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zO=r;break;}
if(zO<num&&val<=top[zO].qM)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qg+Qg,p.value.qd+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qB+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t];
if(zO==num)num=min(num+1,Qk);
while(zO&&top[zO-1].qM<val){top[zO]=top[zO-1];zO--;}
top[zO]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qn=top[num-1].qM;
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
if(k)for(int v:outE[p.qI[k-1]]){
add(p.zO[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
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
for(int u:outE[p.qI[k-1]]){
int i=p.zO[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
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
if(zq)enumerate(integral_constant<int,0>{});
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
qH.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
qH.push_back({qC[p.who].r,p.qe,p.tax});
auto& row=qH.back().r;
row.apply(p.m,p.v);
double qM=p.v.zc()-p.tax-rent*(p.v.qg-QF.value.qg);
if(qM>max(zV,qU-.16/n)){zV=qM;branch=row.qI;Qb=p.tax;}
}
if(qa.zc()>zA+1e-12)break;
qC.swap(qH);
}
}else
for(int t=0;t<Qy&&qy()<stop;t++){
zP qk{};
Sol q1;
double high=-1e9,zx=-(t?.62:.48)/n;
int qe=-1;
double ze=-1e9,qx=-1e9,third=-1e9;
Sol ins;int send=0;zP QU{};
double bias=.019/n;
auto qR=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qu||ban[y][q]==qu)return;
double zB=qt[l][u]+qt[y][q]-qt[l][x]-qt[z][q];
if(b==c)zB+=qt[z][x]-qt[y][u];
else zB+=qt[z][r.qI[b]]+qt[r.qI[c-1]][x]-qt[y][r.qI[b]]-qt[r.qI[c-1]][u];
zE X=r.zi[b]-r.zi[a],Y=r.zi[c]-r.zi[b],Z=r.zi[d]-r.zi[c];
zf dc=zT(X,Y+Z)+zT(Y,Z);
zf qg=r.value.qg+dc;
if(qg>r.Ql)return;
double qp=zB-zn*(dc+3*(max(0LL,qg-qj)-max(0LL,r.value.qg-qj)));
if(qp<=zx)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qu)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qI[b]]==qu||ban[r.qI[c-1]][x]==qu)return;
check(z,r.qI[b],a+d-c);check(r.qI[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zv*z9();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>ze){
third=qx;qx=ze;ze=ql;QU=m;ins=v;send=carry;
}else if(ql>qx){third=qx;qx=ql;}
else third=ql;
};
const int H=close?2:zs(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zd)return;
Qj[i]=Zd;ze=qx=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QB=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qR({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QB]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qR({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qR({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
qR({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qR({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qR({a,a+2,b,b+2});
if(!close){qR({a,a+1,b,b+2});qR({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qR({a,a+1,b,b+i});
qR({a,a+2,b,b+i});
if(b-a>i){qR({a,a+i,b,b+1});qR({a,a+i,b,b+i});}
}
}
}
}
if(ze>-1e8){
double merit=ze+min(bias,.23*(ze-qx+(close?0:ze-third)));
if(merit>high){
high=merit;qk=QU;q1=ins;qe=send;
zx=max(zx,high-bias-floorGap*credit-zv);
}
}
};
++Zd;
int rad=narrow?17:close?7:zs(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zO[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zO[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qu;
auto [a,b,c,d]=qk;
auto qB=[&](int k){return qs[r.at(k-1)][r.at(k)];};
z2-=qB(a)+qB(b)+qB(d)+(b==c?0:qB(c));
r.apply(qk,q1);
z2+=qB(a)+qB(a+d-c)+qB(d)+(b==c?0:qB(a+d-b));
if(qa.zc()>zA+1e-12){break;}
if(t>=1&&r.value.qg<=qj&&r.value.zc()-z2>zV&&r.value.zc()-z2>qU-.175/n){
zV=r.value.zc()-z2;Qb=z2;branch=r.qI;
}
if(r.value.zc()<zA-1./n)break;
cut=qe;
}
if(!qi&&tries%87==0)zF(ans,r.qI,zs(2),stop);
if(tries%191==62&&qy()+.008<stop){
unionSearch(ans,donor1,qA,min(stop,qy()+.028));
donor1=donor2;donor2=qA;
}
bool win=qa.zc()>zA+1e-12;
if(win){zZ=0;q8=max(6,q8-2);}
else if(++zZ%84==0)q8=min(19,q8+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zV>qU?2:.28);
if(win||zZ>=340){
if(zZ>=340||touched.size()>30)reset();
zZ=0;qA=ans;QF=zN(ans);QE=zD(ans);qU=qa.zc()-QE;
}else if(zV+Qb>zA-.86/n&&zV>qU+drift*log(z9())){
qA=move(branch);qU=zV;QE=Qb;QF=zN(qA);
}
if(zZ&&zZ%21==0){
for(int z=0;z<1+q8/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zs(n-1),u=qA[j-1],v=qA[j];
double s=(.04/n+loss(u,v))/(1+30*n*qs[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QE=zD(qA);qU=QF.value.zc()-QE;
}
}
reset();
}
void search(){
if(QJ()){Qo=true;return;}
const double hard=zK-.015;
double qf=min(hard,max(qy()+.75,zK*.35));
if(!qi) QD(min(hard*.2,qy()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=hard-.02;
if(range>=n*95&&(qi||zq))qf=min(qf,qy()+.61);
if(qa.qg>qj) rescue(hard);
if(qa.qg>qj||qy()>=qf)return;
QR();
if(qi){
qT(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zq){
for(int t=0;t<3&&!Qo&&qy()<qf*.30;++t){
int denom=max(1,Q+qa.qd.qp);
qT(matching(denom,0.,0.,min(qf*.30,qy()+.29)));
if(Q+qa.qd.qp==denom)break;
}
}
}
if(Qo)return;
zN Zc(ans);
Zc.z1(min(qf,qy()+.14),16);
if(zq&&qi) zL(min(qf,qy()+.65));
int z5=0;
for(int u=0;u<n;++u) z5+=Hi[u]-Lo[u];
bool zV=!qi&&z5<75*n;
qD Qi=q9;
if(!qi&&z7.qg<qj-qj/200){
for(int q7=0;q7<4&&qy()<qf*.13;++q7){
qD qc=bundles(q7<2?q9:ans,.02+q7*.019,q7%2);
if(eval(qc).qg>qj)continue;
zN zz(qc);
qT(qc);
zz.z1(min(qf,qy()+.023),5);
zF(ans,zz.qI,q7%2,min(qf,qy()+.012));
}
}
double QY=qa.zc();
int zZ=0;
for(int qo=0;qy()<qf;++qo){
if(qa.zc()>QY+1e-8){QY=qa.zc();zZ=0;}
else ++zZ;
if(zZ>=5&&qy()>.94&&(n<=68||z5<=9*n))break;
bool q0=!zq&&z7.qg>=qj-qj/200;
if(zV&&!q0&&qy()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qk=min(qo%3==0?620:470,148000/n);
qD zz=Qr(ans,w,Qk,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qy()+.50),true);
if(eval(zz).qg<=qj){
zN tune(zz);
tune.z1(min(qf,qy()+.03),5);
}
}
if(!qi&&qy()<qf){
int w=q0?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qy()+(q0?.25:.12)));
}
if(q0&&!qi&&qy()<qf){
int qE=qo%3==0?14:qo%3==1?21:10;
int qq=min(520,106000/n);
Qr(qo%3==0?q9:ans,qE,qq,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qy()+.49),true);
}
if(qo&&!qi){
double qb=min(qf,qy()+.035);
for(int k=0;k<3&&qy()<qb;++k) remix(ans,qb,q0?10:2);
}
if(zq&&qi&&qo) zL(min(qf,qy()+.15));
qD old=ans;
qD qc=ans;
if(qo%4==2&&(q0||qi||qo>4)){
qD qx=(!q0&&!qi)?
bundles(q9,.1,zs(2)):qY(q9,zs(2),.6+z9()*2.);
Sol v=eval(qx);
if(v.qg<=qj){
qT(qx);
qc=move(qx);
} else if(q0) qc=q9;
}
if(qo&&qi&&qo%3==1){
qD qx=matching(max(1,Q+qa.qd.qp),zq?0.:5.,.02*z9(),min(qf,qy()+.12));
if(eval(qx).qg<=qj){
qT(qx);
qc=move(qx);
}
}
zN work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zq&&!q0) slice*=.62;
if(q0) slice*=.83;
if(q0&&!qi) slice*=.45;
if(zV&&!q0) slice*=.68;
double reserve=qi?0.:.10;
Zb(work,min(qf-reserve,qy()+slice),qo);
if(!qi&&qy()<qf){
double qb=min(qf,qy()+.050);
zF(ans,work.qI,qo&1,qb);
zF(ans,Qi,!(qo&1),qb);
zF(ans,old,qo&1,qb);
Qi=work.qI;
}
if(qy()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zN polish(ans);
polish.z1(min(qf,qy()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qg<=qj)Zg(zK-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
