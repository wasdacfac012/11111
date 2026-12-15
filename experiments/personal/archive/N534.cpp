#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qA = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qu = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zH = 4.30;
double qx(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zp(int count){ return (uint64_t(rng())*count)>>32; }
double z2(){ return (rng()+0.5)/4294967296.; }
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
zg qU(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zg value=0;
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
} zt;
struct Link{
int qp=0,zw=0;
Link operator+(Link b) const{ return{qp+b.qp,zw+b.zw}; }
Link operator-(Link b) const{ return{qp-b.qp,zw-b.zw}; }
};
struct zr{
zg zy=0,zL=0;
zr operator+(zr b) const{ return{zy+b.zy,zL+b.zL}; }
zr operator-(zr b) const{ return{zy-b.zy,zL-b.zL}; }
};
zg zQ(zr a,zr b){ return b.zy*a.zL-a.zy*b.zL; }
int n,Q,Lo[qu],Hi[qu];
zg qj,zi;
double zn;
zr zo[qu];
Link zs[qu][qu];
qA pre[qu],z1[qu],topo;
bitset<qu> q4[qu],succs[qu];
bool qi=true,zm=true;
struct Sol{
zg qh=INF;
Link qe;
double q1() const{
return log(max(1e-100,double(Q+qe.qp))) - qh*zn - qe.zw*rho;
}
bool beats(const Sol& qq) const{
if(qh==INF)return false;
if(qh>qj||qq.qh>qj)return qh<qq.qh;
return q1()>qq.q1()+1e-13;
}
};
Sol qa,z5;
qA ans,q7;
bool readProblem(){
n=zt.qU();
if(n<1||n>=qu)return false;
zg Q4=zt.qU();
qj=zt.qU();
zn=1./qj;
for(int i=0;i<n;++i){
Q+=zt.qU(true);
zo[i]={zt.qU(),zt.qU()};
zi+=Q4*zo[i].zL+zt.qU()*zo[i].zy;
if(zQ(zo[i],zo[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zs[i][j].qp=zt.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zs[i][j].zw=zt.qU(true);
int m=zt.qU();
qi=(m==0);
while (m--){
int u=zt.qU()-1,v=zt.qU()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zt.qU()-1;
Hi[u]=zt.qU()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q4[u].count()));
for(int v:z1[u]){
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
Sol eval(const qA& qb){
if(int(qb.size())!=n)return{};
Sol value{zi,{}};
zg context=0;
bitset<qu> Qi;
int q9=n;
for(int k=0;k<n;++k){
int u=qb[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qh+=context*zo[u].zL;
context+=zo[u].zy;
value.qe=value.qe+zs[q9][u];
q9=u;
}
return value;
}
void qO(const qA& qb){
Sol v=eval(qb);
if(v.qh<z5.qh){
z5=v;
q7=qb;
}
if(v.beats(qa)){
qa=v;
ans=qb;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qI(n),qv(n),q6(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q6[qC]=q6[qC&(qC-1)]+zo[__builtin_ctz(qC)].zy;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qv[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q6[qC]*zo[u].zL);
}
}
qA zA;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qd=qC|(1<<u);
if(!(qI[u]&~qC)&&tail[qC]==tail[qd]+q6[qC]*zo[u].zL){
zA.push_back(u);
qC=qd;
break;
}
}
}
qO(zA);
if(n>11)return false;
zA.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qT)->void{
if((++calls&4095)==0&&qx()>zH*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qO(zA);
return;
}
for(int s=qv[zA.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zg qh=cur.qh+q6[z4]*zo[u].zL;
if(qI[u]&~z4||qh+tail[qd]>qj)continue;
zA.push_back(u);
visit(visit,qd,{qh,cur.qe+zs[qT][u]},u);
zA.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qA qW(const qA& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QE(n),qR(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qR[u]=(qg?z1[u]:pre[u]).size();
}
for(int i=0,zB=0;i<n;++i){
zB+=QE[i];
QE[i]=i+1-zB;
}
qA result;
int q9=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||Qc[u]>bound)continue;
Link zP=qg?zs[u][q9]:zs[q9][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zw)+.04*z2());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qg?pre[pick]:z1[pick])) --qR[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
q9=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qA cover(bool qg=false){
qA qt(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qg?pre[u]:z1[u])) if(Qb[v]!=qy){
Qb[v]=qy;
if(qt[v]<0||self(self,qt[v],qy)){
qt[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qt;
}
qA contract(qA qt,bool qg,bool& unique){
vector<zr> size(zo,zo+n);
vector<qA> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qA qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
zg zz=u<0?0:zQ(size[u],size[v]);
if(u<0||(qg?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qV:q8[qt[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qg) reverse(qV.begin(),qV.end());
return qV;
}
void z7(const qA& a,const qA& b,double zl,int Qt){
if(a.empty()||b.empty()||qx()>=zl)return;
const qA* zd[2]={&a,&b};
int QS[qu],where[qu],qI[qu]={};
int count[2]={int(a.size()),int(b.size())};
zg zy[2][qu]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zd[s])[j];
QS[u]=s;
where[u]=j;
zy[s][j+1]=zy[s][j]+zo[u].zy;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zB=(count[0]+1)*stride;
struct Step{ zg qH; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(zB);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zM=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zd[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qI[u]>zM-index||grid[to].low==INF)continue;
zg qs=zo[u].zL*(zy[0][i]+zy[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qR++]={qs,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qu=qj-zi-grid[0].low;
qA qb;
for(int at=0;at!=zB-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qb.push_back(move.u);
at=move.to;
}
qO(qb);
if(Qu<0)return;
vector<array<double,2>> value(zB);
double zG=1,low=1,high=0;
for(int it=0;it<Qt&&qx()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zs[u][v].qp/qm-zs[u][v].zw*rho; };
for(int at=zB-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& qN=grid[x.to];
double future=qN.qR ? -1e100:0.;
for(int h=0;h<qN.qR;++h)
future=max(future,zP(x.u,qN.move[h].u)+value[x.to][h]);
value[at][k]=future-zG*x.qH*zn;
}
}
int q9=n;
zg qL=Qu;
qb.clear();
bool constrained=false;
for(int at=0;at!=zB-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zP(q9,cell.move[1].u)>value[at][0]+zP(q9,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
q9=x.u;
qb.push_back(q9);
at=x.to;
}
qO(qb);
if(constrained) low=zG;
else if(zG>1) high=zG;
else if(Q+qa.qe.qp==qm)break;
else continue;
zG=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qA zq,const qA& qd){
int a[3][qu],l[3]={},id[qu],at[qu],need[qu][3]={};
zg sum[3][qu]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zq[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zo[u].zy;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zL=1;
for(int pass=0;pass<9&&qx()<zH*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zH*.65)return false;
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
Link e=zs[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zw*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zo[u].zy)*zo[u].zL*zn*zL;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qA q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qO(q);
if(r.qh>qj){zL*=10;continue;}
if(zL>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qu],QR=1;
bool pr;
template<class F>void QA(F c,double Qw,int Qt,double q9){
double QY[2][qu]={};
for(int h=0;h<Qt&&qx()<q9;h++){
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
memcpy(qJ,QY,sizeof QY);
}
void braid(qA zq,const qA& qd,int qz,double zL,double qc,bool rev,double Q2){
int m=zq.size();
if(m<2||m>96||qx()>=qc)return;
int nx[qu],id[qu],Qc[qu],Qo[qu],Qs[qu]={};
qA zd[96];
zr suf[qu];
for(int i=0;i<m;i++){
auto& l=zd[i];
for(int u=zq[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q9=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q9;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zr a=zo[u];if(rev)swap(a.zL,a.zy);
suf[u]=suf[q9]+a;Qs[u]=Qs[q9]+1;q9=u;
}
}
static zg D[qu][qu],qH[qu][qu];
static double link[qu][qu];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zg zc=zi;
for(int i=0;i<m;i++)for(int u:zd[i]){
zc+=(suf[u].zy-suf[nx[u]].zy)*suf[nx[u]].zL;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q4[x])[y]||Qo[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zy-suf[nx[x]].zy)*suf[y].zL;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zc+=D[zd[i][0]][zd[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zs[v][u]:zs[u][v];
link[u][v]=e.qp/qm-e.zw*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q4[j][i]:q4[i][j])||Qo[i]+1>Qc[j]||Qo[j]>Qc[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qu][qu],Z[qu][qu],P[qu][qu];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zn*n*zL;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q4[p])[q]||Qo[p]+1>Qc[q]||Qo[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,q9;zg qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,zc};
for(int i=0;i<m;i++)first.Qy[i]=zd[i][0];
vector<State> qS(1,first),zR;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qz);
uint64_t QN[qu],zx=67438199;
for(int i=0;i<n;i++){zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;QN[i]=zx;}
double Zd=zL*zn;
double bias[qu];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qx()>qc)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qy;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qg!=-1||Qc[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qj?p.top.val+link[p.top.q9][u]:-1e90;
double y=p.alt.qs+c<=qj?p.alt.val+link[p.alt.q9][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qT,u,q.qs+c};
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
hist.push_back({e->qT,e->q9});e->qT=hist.size()-1;
}
}
qS.swap(zR);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qA qb;
for(int k=e.qT;k>=0;k=hist[k].qT)qb.push_back(hist[k].u);
if(!rev)reverse(qb.begin(),qb.end());
qO(qb);
}
}
bool QH(){
qA ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qO(qW(ql,false,0));
qO(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qh<=qj;
if(smallProblem())return true;
qA qt=cover();
qA qd(n,-1),zq;
for(int u=0;u<n;++u){
if(qt[u]<0) zq.push_back(u);
else qd[qt[u]]=u;
}
if(zq.size()==1)return qa.qh<=qj;
if(zq.size()==3&&weave(zq,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zq.size()>=4&&int(zq.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zq.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qx()<1.6;z++){
braid(zq,qd,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zq.size()==2){
qA zd[2];
for(int s=0;s<2;++s)
for(int u=zq[s];u>=0;u=qd[u]) zd[s].push_back(u);
z7(zd[0],zd[1],min(zH*.65,qx()+.25),22);
}
if(zm)return false;
qA z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zH*.25;++mode){
bool back=mode%2;
qA forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z1[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qA qb=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qb[i]]=i;
Sol v=eval(qb);
qO(qb);
if(v.qh==qj&&unique)return true;
if(v.qh>qj){
qO(qW(qb,back,0));
qO(qW(qb,!back,0));
}
if(qa.qh<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zo[x],zo[y])>0;});
qO(qW(ql,false,0));
qO(qW(ql,true,0));
return false;
}
bool Qn=false;
qA matching(double qm,double zL,double noise,double qc,const vector<qA>& pieces={}){
const bool q3=!pieces.empty();
int m=q3?int(pieces.size()):n+1;
auto expand=[&](const qA& qd){
qA qb;
qb.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q3) qb.push_back(u);
else qb.insert(qb.end(),pieces[u].begin(),pieces[u].end());
}
return qb;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q3){
Link e=zs[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zw-e.qp/qm;
continue;
}
double w=rho*zs[u][v].zw-zs[u][v].qp/qm;
if(u<n&&v<n){
if(q4[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zL*max(0LL,-zQ(zo[u],zo[v]))*zn;
}
qs(u,v)=w+noise*z2()/n;
}
vector<int> zU(m,-1),qd(m,-1),qT(m);
vector<double> zj(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zv=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zE=-1;
double QJ=0;
while (u!=-1){
double zc=u==QG?0:QJ-qs(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zc+qs(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qT[j]=u;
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
u=qT[zE];
zU[zE]=u;
swap(qd[u],zE);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qc)return{};
if(!augment(row))return{};
}
if(zm&&zL==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q3) for(auto& qb:pieces) for(int i=1;i<int(qb.size());++i){
Link e=zs[qb[i-1]][qb[i]];
internal+=rho*e.zw-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qx()>=qc||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z5.qh*zn;
if(Q1<=qa.q1()+1e-12)return;
vector<int> cycle;
bitset<qu> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qi[u];u=qd[u]){
Qi.set(u);
++size;
if(!locked[qd[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qO(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qx()>=qc||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zv=qs(u,v)-zj[v]+Q1-qa.q1();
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
Qn=true;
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
auto qP=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q3.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zk>1){
if(qx()>=qc||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qP(u,i);qP(v,i); }
}
return expand(qd);
}
void zI(double qc){
if(n<12)return;
vector<double> z8(n);
qA cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qc;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zp(min(n,120)));
int center=zp(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zs[u][v].qp/qm-rho*zs[u][v].zw);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z2();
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
bitset<qu> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qA> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qO(matching(qm,0.,0.,min(qc,qx()+.014),QO));
}
}
struct Node{
zg zy,zX;
int begin,end;
};
struct Edge{
int u,to;
zg qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qh<=qj&&upperLog<=qa.q1()+1e-11;
}
void zf(vector<Node>& qZ,vector<Edge>& qe,double qc,bool qM=false,bool full=false){
auto QL=[&](const qA& zA,zg=INF){
if(qM) qO(qA(zA.rbegin(),zA.rend()));
else qO(zA);
};
int end=qZ.size()-1;
qZ[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qF=qZ[i];
int qO=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(qZ[x.to].zX==INF)continue;
x.qH+=qZ[x.to].zX;
qF.zX=min(qF.zX,x.qH);
qe[qO++]=x;
}
qF.end=qO;
for(int j=qF.begin;j<qF.end;++j) qe[j].qH-=qF.zX;
}
if(qZ[0].zX>=INF)return;
const zg Qk=qj-zi-qZ[0].zX;
qA qb;
qb.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qH) ++e;
qb.push_back(qe[e].u);
i=qe[e].to;
}
QL(qb,qj-Qk);
if(Qk<0)return;
vector<zg> QF(qZ.size(),INF);
QF[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qF=qZ[i];
int begin=qF.begin;
qF.begin=z4;
if(QF[i]<=Qk) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zg qs=QF[i]+x.qH;
if(qs>Qk)continue;
QF[x.to]=min(QF[x.to],qs);
qe[z4++]=x;
}
qF.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zD=[&](int u,int v){
if(qM) swap(u,v);
return zs[u][v].qp/qm-rho*zs[u][v].zw;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qx()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qx()>=qc)return;
const auto& qF=qZ[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zD(x.u,qe[p].u));
x.value=qk-lambda*zn*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qF=qZ[i];
int Qm=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zD(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zO+=x.qH;
qp+=zD(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Qk;
qb.clear();
int q9=n;
for(int i=0;i!=end;){
const Node& qF=qZ[i];
int Qm=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zD(q9,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qb.push_back(x.u);
left-=x.qH;
q9=x.u;
i=x.to;
}
QL(qb,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zn*(double(Qk)-qj-lambda*zO+(lambda-1)*Qk);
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
if(lambda<=1||qx()>=qc||Qk==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qj-Qk)*zn;
double zE=qa.q1()-q0;
struct Label{ double zD; zg money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qb.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qT,zg cash,double qK)->void{
if((++calls&2047)==0&&(qx()>=qc||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qK>zE+1e-12){
QL(qb);
zE=qa.q1()-q0;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qZ[qF].begin;p<qZ[qF].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zD(qT,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zn<=zE+1e-12)continue;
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
zg rest=cash-x.qH;
double zF=qK+zD(qT,x.u)-x.qH*zn;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zD>=zF){dominated=true;break;}
if(z.money<=rest&&z.zD<=zF) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zF,rest,first[p]});
first[p]=int(labels.size())-1;
qb.push_back(x.u);
go(go,x.to,x.u,rest,zF);
qb.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QB(double qc){
using Set=bitset<qu>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qz=0;
for(int u=0;u<n;++u) qz+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qz);
}
if(peak>32&&n>20){
qA qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qu];
uint64_t zx=913187;
for(int u=0;u<n;++u){
zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;
hashes[u]=zx;
}
vector<Prefix> qS(1),zR;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int zc=0;
for(int k=0;k<n;++k){
qA qL;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QT=qZ.size();
for(const auto& p:qS){
if((zc&255)==0&&(qx()>qc||qe.size()>680000||qZ.size()>240000))return;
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
while (qy[h]==k&&zR[table[h]].z4!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zR.size()>=25000)return;
qy[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
qZ.push_back({qZ[zc].zy+zo[u].zy,INF,0,0});
}
qe.push_back({u,QT+table[h],qZ[zc].zy*zo[u].zL,0});
}
qZ[zc].end=int(qe.size());
++zc;
}
if(zR.empty())return;
qS.swap(zR);
}
if(qx()<qc&&qS.size()==1) zf(qZ,qe,qc,false,true);
}
struct zN{
int Q0,Q5,QK,end;
};
struct zK{
qA qG;
int zM[qu];
zr ze[qu];
Sol value;
double qw=0;
zg Qk;
explicit zK(qA zA):qG(move(zA)),value(eval(qG)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zM[u]=k;
ze[k+1]=ze[k]+zo[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q7(zN m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qG[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qG[k]])return false;
}
return true;
}
double test(zN m,double qn,Sol& qY,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qi&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zg Qf=0;
if(!zm){
zr left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qf=zQ(left,middle+right)+zQ(middle,right);
}
zg qh=value.qh+Qf;
if(qh>Qk)return qn;
int Qy=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zz=zs[Qy][u]+zs[y][tail]-zs[Qy][x]-zs[v][tail];
if(b==c) zz=zz+zs[v][x]-zs[y][u];
else{
int f=qG[b],l=qG[c-1];
zz=zz+zs[v][f]+zs[l][x]-zs[y][f]-zs[l][u];
}
double charge=Qf*zn+rho*zz.zw;
if(qh>qj||value.qh>qj)
charge+=qw*zn*(max(0LL,qh-qj)-max(0LL,value.qh-qj));
int zc=Q+value.qe.qp;
double gainChange=0;
if(zz.qp){
if(zc>0&&zc+zz.qp>0){
double r=double(zz.qp)/zc;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zz.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
qY={qh,value.qe+zz};
return deltaScore;
}
void apply(zN m,Sol qY){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qY;
if(value.beats(qa)||value.qh<z5.qh) qO(qG);
}
void zY(double qc,int sweeps){
Qk=max(qj,value.qh);
qw=value.qh>qj?1e9:0;
qA anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zp(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qc)return;
double qn=1e-13;
Sol qY;
zN qk{};
auto consider=[&](zN m){
Sol zF;
double d=test(m,qn,zF);
if(d>qn){
qn=d;
qk=m;
qY=zF;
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
apply(qk,qY);
Qk=max(qj,value.qh);
}
}
}
}
};
vector<int> outE[qu],inE[qu];
void QQ(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qx()<1.14;
if(pr&&!zm&&qj>=z5.qh&&qj-z5.qh<=qj/82)
QR=clamp(.047*qj/(qj-z5.qh+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qh<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qA s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zo[i],zo[j])>0;});
int loc[qu];
zr cum[qu];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zo[s[i]];}
static float ql[qu][qu];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zs[i][j].zw-zs[i][j].qp/qm;
if(!zm){
zr p=zo[i]+zo[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zo[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zQ(zo[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zo[s[b]]);
if(loc[i]>loc[j])d+=zQ(zo[j],zo[i]);
z+=d*zn*.95*QR;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any()?0.:-double(ql[i][j]);},zm?.34:.64,15,qx()+.062);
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
zN propose(const zK& qb){
int i=zp(n),j=0;
unsigned kind=zp(16);
if(kind<8){
int u=qb.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zp(wanted.size()),zp(wanted.size()));
j=qb.zM[wanted[z8]];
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
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zp(min(z3/2,8));
int right=zp(2)?left:1+zp(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zp(min(z3-1,12));
int k=zp(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zK& r,double temp){
int i=zp(n);
int len=1;
if(zp(3)) len+=zp(min(n-i,zp(3)?4:14));
int e=i+len;
const qA& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:z1[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zP=[&](int a,int b){
return zs[a][b].qp*slope-zs[a][b].zw*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zr load=r.ze[e]-r.ze[i];
double za[qu];
zg spare=r.Qk-r.value.qh;
za[i]=insert(r.at(i-1),r.at(e));
double qk=za[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qs=zQ(r.ze[i]-r.ze[j],load);
za[j]=qs<=spare?insert(r.at(j-1),u)-qs*zn:-1e80;
qk=max(qk,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qs=zQ(load,r.ze[j+len]-r.ze[e]);
za[j]=qs<=spare?insert(u,r.at(j+len))-qs*zn:-1e80;
qk=max(qk,za[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(za[j]+9*temp>qk) sum+=exp((za[j]-qk)/temp);
za[j]=sum;
}
int j=lower_bound(za+lo,za+hi+1,z2()*sum)-za;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zC(qA a,qA b,bool qg,double qc){
if(a==b||qx()>=qc)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qu],ib[qu];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qu]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qc)return;
int q0=qZ.size();
qd.clear();
for(auto Q6:qS){
int x=Q6.x,y=Q6.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zr q5=zo[u];
if(qg) swap(q5.zy,q5.zL);
if(index[i]<q0){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zy+q5.zy,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zy*q5.zL,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zf(qZ,qe,qc,qg);
}
void bridge(zK& r,double temp){
int k=zp(n),u=r.qG[k];
bool qg=zp(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zp(adj.size()),zp(adj.size()))],j=r.zM[v];
if(qg) swap(k,j);
if(j==k+1)return;
zN qk{};
Sol pick;
double zH=temp*log(z2());
auto qP=[&](zN m){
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
void Za(zK& qV,double qc,int qo){
double begin=qx();
if(qc<=begin)return;
bool qX=!zm&&z5.qh>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zm&&qi) heat*=.48;
if(!zm&&qi&&!qo) heat=.094/n;
if(!qX&&!zm&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qA checkpoint=qV.qG;
qV.Qk=qX&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qx()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zm?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qX){
qA qa=ans;
zC(qa,qV.qG,qo&1,min(qc,qx()+.006));
zC(checkpoint,qV.qG,!(qo&1),min(qc,qx()+.006));
checkpoint=qV.qG;
nextJoin+=.16;
}
qV.qw=5+200*t*t*t;
if(t>.83&&qV.value.qh>qj) qV=zK(ans);
if(t>.83) qV.Qk=qj;
if(!qX&&!zm){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QV(qV,temp*.92);
}
for(int q5=0,zB=qX||zm?1024:448;q5<zB;++q5){
zN move=propose(qV);
if(!move.end)continue;
Sol qY;
double zv=temp*log(z2());
if(qV.test(move,zv,qY)>zv) qV.apply(move,qY);
}
}
}
qA Qp(qA ref,int qD,int qz,bool qM,double zL,
double bias,double qc,bool zT=false){
using zJ=uint64_t;
if(qx()>=qc||int(ref.size())!=n)return{};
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
const Link& e=qM?zs[v][u]:zs[u][v];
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
struct Ze{int u,zb;};
struct End{double qK;int u,zb;};
struct Group{zJ qC;End qk,qq;};
vector<Ze> history;
history.reserve(2*qz*n);
vector<Group> qB,qd;
const End empty{-1e80,n,-1};
qB.push_back({(zJ(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qD+8)) size*=2;
vector<int> QZ(size,-1),qy(size,-1);
vector<zJ> keys(size);
qd.reserve(qz*(qD+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,qN;};
vector<Proposal> list;
vector<int> zV;
int Qd=0;
if(zT){
qZ.reserve(n*qz+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qD+2));
zV.resize(qz*(qD+2)+1);
}
const double Zd=(qM?-1.:1.)*n*zL*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qc)return{};
int left=k-qD,right=min(n-1,k+qD);
zJ need[64]={},zl[64]={},released=0;
zJ full=(zJ(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zJ(1)<<p;
zl[max(0,Qc[u]-k)]|=zJ(1)<<p;
for(int a:(qM?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zJ(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qB){
zJ z0=full&~g.qC;
zJ qv=z0&released;
if(!(g.qC&1)) qv&=1;
for(int d=0;d<qD&&qv;++d){
zJ Ql=z0&zl[d];
if(__builtin_popcountll(Ql)>=d+1){qv&=Ql;break;}
}
if(!qv)continue;
const double* a=&q3[g.qk.u*(n+1)];
const double* b=&q3[g.qq.u*(n+1)];
zr crossed;
while (qv){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zJ bit=zJ(1)<<p;
z0^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qC)){
double s=g.qk.qK+a[u],t=g.qq.qK+b[u];
double value=max(s,t)-Zd*zQ(crossed,zo[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zb:g.qq.zb};
zJ qN=(g.qC|bit)>>1;
int h=int((qN*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[QZ[h]].qC!=qN) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=qN;
QZ[h]=int(qd.size());
qd.push_back({qN,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qK>e.qk.qK){e.qq=e.qk;e.qk=end;}
else if(end.qK>e.qq.qK) e.qq=end;
}
if(zT) list.push_back({Qd+int(&g-qB.data()),u,QZ[h]});
}
}
crossed=crossed+zo[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zT){
zJ Qe=(zJ(1)<<qD)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qC==Qe){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zT){
int q0=qZ.size();
qZ.resize(q0+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zJ key=qd[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zV[QZ[h]]=q0+i;
}
int it=0;
for(int j=Qd;j<q0;++j){
Node& qF=qZ[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.qN];
if(to<0)continue;
int u=x.u;
zr q5=zo[u];
if(qM) swap(q5.zy,q5.zL);
qZ[to].zy=qF.zy+q5.zy;
qe.push_back({u,to,qF.zy*q5.zL,0});
}
qF.end=qe.size();
}
Qd=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zb});
e.zb=int(history.size())-1;
};
save(g.qk);
if(g.qq.qK>-1e75) save(g.qq);
}
qB.swap(qd);
}
qA qb;
for(int i=qB[0].qk.zb;i>=0;i=history[i].zb) qb.push_back(history[i].u);
if(!qM) reverse(qb.begin(),qb.end());
qO(qb);
if(zT&&qx()<qc) zf(qZ,qe,qc,qM);
return qb;
}
void bandSearch(qA zc,int w,double qc){
if(qx()>=qc||zc.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qu],qI[qu];
for(int k=0;k<n;++k) where[zc[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qx()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zc[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qI[j-left]=qC;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zc[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
zg zy=qZ[id].zy;
unsigned q2=(qC&1)?qv&~qC:qv&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qI[j]&~qC)continue;
int u=zc[left+j],qN=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(qN)>>w)>(w==7?2:1))continue;
if(lookup[qN]<nextLayer){
lookup[qN]=qZ.size();
qZ.push_back({zy+zo[u].zy,INF,0,0});
qd.push_back(qN);
}
qe.push_back({u,lookup[qN],zy*zo[u].zL,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zf(qZ,qe,qc);
}
void remix(const qA& qb,double qc,int Qt){
qA zd[2];
int run=1+zp(6),QS=0;
for(int u:qb){
if(!zp(run)) QS^=1;
zd[QS].push_back(u);
}
z7(zd[0],zd[1],qc,Qt);
}
void rescue(double qc){
for(int k=0;k<90&&qx()<qc&&qa.qh>qj;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z1;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zp(i+1)]);
}
qA qb=contract(cover(back),back,unique);
qO(qb);
if(qa.qh>qj) qO(qW(qb,back,0));
}
for(int it=0;qa.qh>qj&&qx()<qc;++it){
if(!q7.empty()){
zK work(q7);
work.zY(min(qc,qx()+.08),12);
if(qa.qh>qj) bandSearch(q7,4,qc);
if(qa.qh>qj&&qx()<qc)
Qp(q7,14+it%3*5,160,it%2,1e11,0.,min(qc,qx()+.25),true);
if(qa.qh<=qj)return;
for(int t=0;t<4&&qx()<qc;++t) remix(q7,qc,0);
}
if(qa.qh<=qj)return;
qA qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z1[u]:pre[u];
if(!q2.empty()) qt[u]=q2[zp(q2.size())];
}
qA qb=contract(qt,back,unique);
qO(qb);
for(int dir=0;dir<2;++dir){
qA qY=qW(qb,dir,0);
qO(qY);
if(qa.qh<=qj)return;
if(!qY.empty()&&qx()<qc){
zK repair(qY);
repair.zY(min(qc,qx()+.04),8);
}
}
}
}
qA bundles(const qA& Qe,double jitter,bool inverse){
struct Block{
qA qb;
int rel,Qc;
double center;
bitset<qu> in,qT,qd;
};
vector<Block> q8(n);
int zU[qu],Qq[qu];
for(int k=0;k<n;++k){
int u=Qe[k];
zU[u]=u;
Qq[u]=k;
auto& b=q8[u];
b.qb={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qT=q4[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zs[u][v].qp/max(1.,Q+88000.*(n-1))-zs[u][v].zw*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qK=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zz=qK-.5*(row+col);
double zG=zz+.27*qK+jitter*(z2()-.5);
zG-=.12*abs(Qq[u]-Qq[v])/n;
if(zG>.034) bids.emplace_back(-zG,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qb.size(),sz=len+y.qb.size();
if(sz>30||x.qb.back()!=u||y.qb.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qb) zU[z]=a;
x.qb.insert(x.qb.end(),y.qb.begin(),y.qb.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qT=pre;x.qd=z1;
x.center+=y.center;
y.qb.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qb.empty())continue;
double k=b.center/b.qb.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qb.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qA hint;
for(auto [t,a]:sorted){
auto& qb=q8[a].qb;
hint.insert(hint.end(),qb.begin(),qb.end());
}
return qW(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qu][qu];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qu]={},in[qu]={};
auto w=[&](int u,int v){
Link z=zs[u][v];return z.qp*denom-z.zw*rho;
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
int Qi[qu]={},Zc=0;
qA qB=ans;
double qT=qa.q1();
static float qs[qu][qu];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qu][qu];
vector<pair<int,int>> touched;
auto zB=[&](const qA& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qB[k-1],v=qB[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qs[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q6=6;
zK Qz(ans);
double QC=0;
struct Relative{
qA qb;
double fit;
int suc[qu];
double dual[qu];
};
vector<Relative> clan;
clan.reserve(16);
auto rememberPath=[&](const qA& s, Sol val){
if(val.qh>qj)return;
Relative t{};
t.qb=s;t.fit=val.q1();
zr all;for(int u:s)all=all+zo[u];
zr before;
for(int i=0;i<n;i++){
int u=s[i],v=i+1<n?s[i+1]:n;
t.suc[u]=v;
zr rest=all-before-zo[u];
t.dual[u]=.5*(w(i?s[i-1]:n,u)+w(u,v));
if(!zm)t.dual[u]-=.5*(zo[u].zL*before.zy+zo[u].zy*rest.zL)*zn;
before=before+zo[u];
}
int minDist=n+1,similar=0,weak=0;
for(int i=0;i<int(clan.size());i++){
int d=0;
for(int u=0;u<n;u++)d+=t.suc[u]!=clan[i].suc[u];
if(d<minDist)similar=i,minDist=d;
if(clan[i].fit<clan[weak].fit)weak=i;
}
if(minDist<=max(4,n/32)){
if(t.fit>clan[similar].fit)clan[similar]=move(t);
}else if(clan.size()<14)clan.push_back(move(t));
else if(t.fit>clan[weak].fit)clan[weak]=move(t);
};
rememberPath(ans,qa);
while(qx()<stop){
double rent=0;
if(QR>1){
qT=Qz.value.q1()-QC;
rent=(QR-1)*zn*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zK r=Qz;
double zZ=QC,Qa=0;
qA branch;
double zS=-1e90;
double zh=qa.q1();
++tries;++qy;
int op=0;
double ticket=z2()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zp(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zp(2);
double zu=qm*(.3+z2())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zp(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zp(min(7,int(list.size())))]];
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
r.Qk=qj+qj/800;
r.qw=3;
if(QR>1||(!narrow&&zp(8))){
struct Q9{
zK r;
int Ql;
double qw;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Q9> qS,QD;
qS.reserve(10);QD.reserve(10);
qS.push_back({Qz,cut,QC});
double QW=.81+.14*z2();
int Qj=4+zp(4);
static int Qb[qu][qu];
for(int z=0;z<min(Qv,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qF=qS[j];auto& p=qF.r;
int k=qF.Ql;
Qb[p.at(k-1)][p.at(k)]=qy;
double zc=p.value.q1()-qF.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qy)return;
zg Qf=mode==0?0:zQ(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qh+Qf>qj)return;
double q=zc+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qf*zn;
double val=q+QW*loss(u,v)-rent*(p.value.qh+Qf-Qz.value.qh);
if(val+.3*zu<=qn)return;
val+=.3*zu*z2();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qK)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qh+Qf,p.value.qe+zs[l][y]+zs[m][t]+zs[h][x]-zs[l][x]-zs[m][y]-zs[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qw+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zM==num)num=min(num+1,Qj);
while(zM&&top[zM-1].qK<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qK;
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
add(p.zM[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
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
for(int u:outE[p.qG[k-1]]){
int i=p.zM[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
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
if(zm)enumerate(integral_constant<int,0>{});
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qK=p.v.q1()-p.tax-rent*(p.v.qh-Qz.value.qh);
if(qK>max(zS,qT-.16/n)){zS=qK;branch=row.qG;Qa=p.tax;}
}
if(qa.q1()>zh+1e-12)break;
qS.swap(QD);
}
}else
for(int t=0;t<Qv&&qx()<stop;t++){
zN qk{};
Sol qY;
double high=-1e9,zv=-(t?.62:.48)/n;
int qd=-1;
double zb=-1e9,qq=-1e9,third=-1e9;
Sol ins;int send=0;zN QU{};
double bias=.019/n;
auto qP=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zz=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zz+=qs[z][x]-qs[y][u];
else zz+=qs[z][r.qG[b]]+qs[r.qG[c-1]][x]-qs[y][r.qG[b]]-qs[r.qG[c-1]][u];
zr X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zQ(X,Y+Z)+zQ(Y,Z);
zg qh=r.value.qh+dc;
if(qh>r.Qk)return;
double qp=zz-zn*(dc+3*(max(0LL,qh-qj)-max(0LL,r.value.qh-qj)));
if(qp<=zv)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qy)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qG[b]]==qy||ban[r.qG[c-1]][x]==qy)return;
check(z,r.qG[b],a+d-c);check(r.qG[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zu*z2();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zb){
third=qq;qq=zb;zb=ql;QU=m;ins=v;send=carry;
}else if(ql>qq){third=qq;qq=ql;}
else third=ql;
};
const int H=close?2:zp(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zc)return;
Qi[i]=Zc;zb=qq=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qG[a-k]]<b-k)break;
qP({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qG[a+k]]>a)continue;
qP({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qG[b-k-1]]<b-1)continue;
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
if(zb>-1e8){
double merit=zb+min(bias,.23*(zb-qq+(close?0:zb-third)));
if(merit>high){
high=merit;qk=QU;qY=ins;qd=send;
zv=max(zv,high-bias-floorGap*credit-zu);
}
}
};
++Zc;
int rad=narrow?17:close?7:zp(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qk;
auto qw=[&](int k){return qr[r.at(k-1)][r.at(k)];};
zZ-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qk,qY);
zZ+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.q1()>zh+1e-12){break;}
if(t>=1&&r.value.qh<=qj&&r.value.q1()-zZ>zS&&r.value.q1()-zZ>qT-.175/n){
zS=r.value.q1()-zZ;Qa=zZ;branch=r.qG;
}
if(r.value.q1()<zh-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zC(ans,r.qG,zp(2),stop);
if(n>=50&&tries%47==23)rememberPath(qB,Qz.value);
if(tries%149==27&&clan.size()>=2&&qx()+.008<stop){
rememberPath(ans,qa);
int z=clan.size();
auto choose=[&](int avoid){
int j;
do j=zp(z);while(j==avoid);
for(int c=0;c<2;c++){
int i=zp(z);if(i!=avoid&&clan[i].fit>clan[j].fit)j=i;
}
return j;
};
int x=choose(-1),y=choose(x);
auto &a=clan[x],&b=clan[y];
double peak=-1e30,sum=0;
int limitBlock=min(n/2,11+zp(max(1,n/2))),l=0,h=1;
double cum[qu]={};
deque<int> dq;
for(int i=0;i<n;i++){
int u=a.qb[i];
sum+=a.dual[u]-b.dual[u]+.035/n*(z2()-.5);
cum[i+1]=sum;
if(i<5)continue;
while(!dq.empty()&&dq.front()<i+1-limitBlock)dq.pop_front();
while(!dq.empty()&&cum[dq.back()]>=cum[i-5])dq.pop_back();
dq.push_back(i-5);
if(sum-cum[dq.front()]>peak)peak=sum-cum[dq.front()],l=dq.front(),h=i+1;
}
bitset<qu> take;
qA seg(a.qb.begin()+l,a.qb.begin()+h),qq;
for(int u:seg)take[u]=true;
for(int u:b.qb)if(!take[u])qq.push_back(u);
qA qN=qq;qN.insert(qN.begin()+l,seg.begin(),seg.end());
Sol e=eval(qN);
if(e.qh<=qj){
qO(qN);
if(e.q1()>zh-.34/n)rememberPath(qN,e);
}
z7(seg,qq,min(stop,qx()+.006),QR>1?4:1);
}
bool win=qa.q1()>zh+1e-12;
if(win){zW=0;q6=max(6,q6-2);}
else if(++zW%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qT?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qB=ans;Qz=zK(ans);QC=zB(ans);qT=qa.q1()-QC;
}else if(zS+Qa>zh-.86/n&&zS>qT+drift*log(z2())){
qB=move(branch);qT=zS;QC=Qa;Qz=zK(qB);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zp(n-1),u=qB[j-1],v=qB[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zB(qB);qT=Qz.value.q1()-QC;
}
}
reset();
}
void search(){
if(QH()){Qn=true;return;}
const double hard=zH-.015;
double qf=min(hard,max(qx()+.75,zH*.35));
if(!qi) QB(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=hard-.02;
if(range>=n*95&&(qi||zm))qf=min(qf,qx()+.61);
if(qa.qh>qj) rescue(hard);
if(qa.qh>qj||qx()>=qf)return;
QQ();
if(qi){
qO(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zm){
for(int t=0;t<3&&!Qn&&qx()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qO(matching(denom,0.,0.,min(qf*.30,qx()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qn)return;
zK Zb(ans);
Zb.zY(min(qf,qx()+.14),16);
if(zm&&qi) zI(min(qf,qx()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zS=!qi&&z3<75*n;
qA Qh=q7;
if(!qi&&z5.qh<qj-qj/200){
for(int q5=0;q5<4&&qx()<qf*.13;++q5){
qA qb=bundles(q5<2?q7:ans,.02+q5*.019,q5%2);
if(eval(qb).qh>qj)continue;
zK zx(qb);
qO(qb);
zx.zY(min(qf,qx()+.023),5);
zC(ans,zx.qG,q5%2,min(qf,qx()+.012));
}
}
double QX=qa.q1();
int zW=0;
for(int qo=0;qx()<qf;++qo){
if(qa.q1()>QX+1e-8){QX=qa.q1();zW=0;}
else ++zW;
if(zW>=5&&qx()>.94&&(n<=68||z3<=9*n))break;
bool qX=!zm&&z5.qh>=qj-qj/200;
if(zS&&!qX&&qx()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qA zx=Qp(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qx()+.50),true);
if(eval(zx).qh<=qj){
zK tune(zx);
tune.zY(min(qf,qx()+.03),5);
}
}
if(!qi&&qx()<qf){
int w=qX?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qx()+(qX?.25:.12)));
}
if(qX&&!qi&&qx()<qf){
int qD=qo%3==0?14:qo%3==1?21:10;
int qz=min(520,106000/n);
Qp(qo%3==0?q7:ans,qD,qz,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qx()+.49),true);
}
if(qo&&!qi){
double qc=min(qf,qx()+.035);
for(int k=0;k<3&&qx()<qc;++k) remix(ans,qc,qX?10:2);
}
if(zm&&qi&&qo) zI(min(qf,qx()+.15));
qA old=ans;
qA qb=ans;
if(qo%4==2&&(qX||qi||qo>4)){
qA qq=(!qX&&!qi)?
bundles(q7,.1,zp(2)):qW(q7,zp(2),.6+z2()*2.);
Sol v=eval(qq);
if(v.qh<=qj){
qO(qq);
qb=move(qq);
} else if(qX) qb=q7;
}
if(qo&&qi&&qo%3==1){
qA qq=matching(max(1,Q+qa.qe.qp),zm?0.:5.,.02*z2(),min(qf,qx()+.12));
if(eval(qq).qh<=qj){
qO(qq);
qb=move(qq);
}
}
zK work(move(qb));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qi) slice*=.45;
if(zS&&!qX) slice*=.68;
double reserve=qi?0.:.10;
Za(work,min(qf-reserve,qx()+slice),qo);
if(!qi&&qx()<qf){
double qc=min(qf,qx()+.050);
zC(ans,work.qG,qo&1,qc);
zC(ans,Qh,!(qo&1),qc);
zC(ans,old,qo&1,qc);
Qh=work.qG;
}
if(qx()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zK polish(ans);
polish.zY(min(qf,qx()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qh<=qj)Zf(zH-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
