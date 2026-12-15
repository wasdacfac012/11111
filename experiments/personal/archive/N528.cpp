#include <bits/stdc++.h>
using namespace std;
namespace routing{
using q9 = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qB = 501;
constexpr q9 INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Qw = Clock::now();
double zK = 4.30;
double qy(){ return chrono::duration<double>(Clock::now()-Qw).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zh(int count){ return (uint64_t(rng())*count)>>32; }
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
q9 qW(bool QO=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
q9 value=0;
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
} zu;
struct Link{
int qm=0,zy=0;
Link operator+(Link b) const{ return{qm+b.qm,zy+b.zy}; }
Link operator-(Link b) const{ return{qm-b.qm,zy-b.zy}; }
};
struct zA{
q9 zi=0,zF=0;
zA operator+(zA b) const{ return{zi+b.zi,zF+b.zF}; }
zA operator-(zA b) const{ return{zi-b.zi,zF-b.zF}; }
};
q9 zR(zA a,zA b){ return b.zi*a.zF-a.zi*b.zF; }
int n,Q,Lo[qB],Hi[qB];
q9 qj,zm;
double zq;
zA zv[qB];
Link zt[qB][qB];
qF pre[qB],z2[qB],topo;
bitset<qB> q6[qB],succs[qB];
bool qh=true,zs=true;
struct Sol{
q9 qi=INF;
Link qe;
double q3() const{
return log(max(1e-100,double(Q+qe.qm))) - qi*zq - qe.zy*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return q3()>qv.q3()+1e-13;
}
};
Sol qa,z5;
qF ans,zb;
bool readProblem(){
n=zu.qW();
if(n<1||n>=qB)return false;
q9 Q6=zu.qW();
qj=zu.qW();
zq=1./qj;
for(int i=0;i<n;++i){
Q+=zu.qW(true);
zv[i]={zu.qW(),zu.qW()};
zm+=Q6*zv[i].zF+zu.qW()*zv[i].zi;
if(zR(zv[i],zv[0])) zs=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zt[i][j].qm=zu.qW(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zt[i][j].zy=zu.qW(true);
int m=zu.qW();
qh=(m==0);
while (m--){
int u=zu.qW()-1,v=zu.qW()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qS(n);
for(int u=0;u<n;++u){
Lo[u]=zu.qW()-1;
Hi[u]=zu.qW()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qS[u]=pre[u].size();
if(!qS[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q6[u].count()));
for(int v:z2[u]){
q6[v]|=q6[u];
q6[v].set(u);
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
Sol eval(const qF& qc){
if(int(qc.size())!=n)return{};
Sol value{zm,{}};
q9 context=0;
bitset<qB> Qi;
int zd=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qi+=context*zv[u].zF;
context+=zv[u].zi;
value.qe=value.qe+zt[zd][u];
zd=u;
}
return value;
}
void qP(const qF& qc){
Sol v=eval(qc);
if(v.qi<z5.qi){
z5=v;
zb=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qw(n),za(all+1);
vector<q9> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qD=1;qD<=all;++qD)
za[qD]=za[qD&(qD-1)]+zv[__builtin_ctz(qD)].zi;
tail[all]=0;
for(int qD=all-1;qD>=0;--qD){
for(int s=qw[__builtin_popcount(qD)]&~qD;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qD))
tail[qD]=min(tail[qD],tail[qD|(1<<u)]+za[qD]*zv[u].zF);
}
}
qF zD;
int qD=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qD;s;s&=s-1){
int u=__builtin_ctz(s),qd=qD|(1<<u);
if(!(qK[u]&~qD)&&tail[qD]==tail[qd]+za[qD]*zv[u].zF){
zD.push_back(u);
qD=qd;
break;
}
}
}
qP(zD);
if(n>11)return false;
zD.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qJ)->void{
if((++calls&4095)==0&&qy()>zK*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qP(zD);
return;
}
for(int s=qw[zD.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
q9 qi=cur.qi+za[z4]*zv[u].zF;
if(qK[u]&~z4||qi+tail[qd]>qj)continue;
zD.push_back(u);
visit(visit,qd,{qi,cur.qe+zt[qJ][u]},u);
zD.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zm,{}},n);
return done;
}
qF qY(const qF& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QG(n),qS(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QG[Qc[u]];
qS[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zj=0;i<n;++i){
zj+=QG[i];
QG[i]=i+1-zj;
}
qF result;
int zd=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qS[u]||rel[u]>i||Qc[u]>bound)continue;
Link zQ=qg?zt[u][zd]:zt[zd][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qm/qn-rho*zQ.zy)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qS[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qS[v];
for(int j=i+1;j<Qc[pick];++j) --QG[j];
result.push_back(pick);
zd=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qg=false){
qF qs(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qz)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qb[v]!=qz){
Qb[v]=qz;
if(qs[v]<0||self(self,qs[v],qz)){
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
vector<zA> size(zv,zv+n);
vector<qF> zc(n);
for(int i=0;i<n;++i) zc[i]={i};
qF qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!zc[v].empty()){
q9 q5=u<0?0:zR(size[u],size[v]);
if(u<0||(qg?q5>0:q5<0)){
u=v;
tie=false;
} else if(!q5) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qX:zc[qs[u]];
dest.insert(dest.end(),zc[u].begin(),zc[u].end());
zc[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qX.begin(),qX.end());
return qX;
}
void Qq(const qF& a,const qF& b,double zp,int Qv){
if(a.empty()||b.empty()||qy()>=zp)return;
const qF* zk[2]={&a,&b};
int QT[qB],where[qB],qK[qB]={};
int count[2]={int(a.size()),int(b.size())};
q9 zi[2][qB]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zk[s])[j];
QT[u]=s;
where[u]=j;
zi[s][j+1]=zi[s][j]+zv[u].zi;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zj=(count[0]+1)*stride;
struct Step{ q9 qC; int u,to; };
struct Cell{
q9 low=INF;
Step move[2];
int qS=0;
};
vector<Cell> grid(zj);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int q8=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zk[s])[index],to=at+(s?1:stride);
if(q8<Lo[u]||q8>Hi[u]||qK[u]>q8-index||grid[to].low==INF)continue;
q9 qq=zv[u].zF*(zi[0][i]+zi[1][j])+grid[to].low;
state.low=min(state.low,qq);
state.move[state.qS++]={qq,u,to};
}
for(int k=0;k<state.qS;++k) state.move[k].qC-=state.low;
}
}
if(grid[0].low==INF)return;
q9 Qx=qj-zm-grid[0].low;
qF qc;
for(int at=0;at!=zj-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qC!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qx<0)return;
vector<array<double,2>> value(zj);
double zJ=1,low=1,high=0;
for(int it=0;it<Qv&&qy()<zp;++it){
double qn=max(1,Q+qa.qe.qm);
auto zQ=[&](int u,int v){ return zt[u][v].qm/qn-zt[u][v].zy*rho; };
for(int at=zj-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qS;++k){
const Step& x=cell.move[k];
const auto& zf=grid[x.to];
double future=zf.qS ? -1e100:0.;
for(int h=0;h<zf.qS;++h)
future=max(future,zQ(x.u,zf.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qC*zq;
}
}
int zd=n;
q9 qN=Qx;
qc.clear();
bool constrained=false;
for(int at=0;at!=zj-1;){
auto& cell=grid[at];
int k=0;
if(cell.qS==2){
k=value[at][1]+zQ(zd,cell.move[1].u)>value[at][0]+zQ(zd,cell.move[0].u);
if(cell.move[k].qC>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qC;
zd=x.u;
qc.push_back(zd);
at=x.to;
}
qP(qc);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qe.qm==qn)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zr,const qF& qd){
int a[3][qB],l[3]={},id[qB],at[qB],need[qB][3]={};
q9 sum[3][qB]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zr[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zv[u].zi;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zF=1;
for(int pass=0;pass<9&&qy()<zK*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qy()>zK*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
q9 t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zt[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qm/qn-e.zy*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zv[u].zi)*zv[u].zF*zq*zF;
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
Sol r=eval(q);qP(q);
if(r.qi>qj){zF*=10;continue;}
if(zF>1)return false;
if(qn==Q+r.qe.qm)return true;
qn=max(1,Q+r.qe.qm);
}
return false;
}
double qL[2][qB],QS=1;
bool pr;
template<class F>void QC(F c,double Qz,int Qv,double zd){
double Q0[2][qB]={};
for(int h=0;h<Qv&&qy()<zd;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qz;
Q0[a][i]+=(v-Q0[a][i])*.76;
}
}
memcpy(qL,Q0,sizeof Q0);
}
void braid(qF zr,const qF& qd,int qA,double zF,double qb,bool rev,double Q4){
int m=zr.size();
if(m<2||m>96||qy()>=qb)return;
int nx[qB],id[qB],Qc[qB],Qo[qB],Qu[qB]={};
qF zk[96];
zA suf[qB];
for(int i=0;i<m;i++){
auto& l=zk[i];
for(int u=zr[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int zd=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=zd;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zA a=zv[u];if(rev)swap(a.zF,a.zi);
suf[u]=suf[zd]+a;Qu[u]=Qu[zd]+1;zd=u;
}
}
static q9 D[qB][qB],qC[qB][qB];
static double link[qB][qB];
double qn=max(1,Q+max(qa.qe.qm,60000*(n-1)));
q9 qV=zm;
for(int i=0;i<m;i++)for(int u:zk[i]){
qV+=(suf[u].zi-suf[nx[u]].zi)*suf[nx[u]].zF;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zk[i].size())-1;a>=0;a--)for(int b=int(zk[j].size())-1;b>=0;b--){
int u=zk[i][a],v=zk[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q6[x])[y]||Qo[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zi-suf[nx[x]].zi)*suf[y].zF;
};
q9 x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qC[u][v]=x-z;qC[v][u]=y-z;
}
qV+=D[zk[i][0]][zk[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zt[v][u]:zt[u][v];
link[u][v]=e.qm/qn-e.zy*rho;
}
if(m>=5&&m<=25){
QC([&](int i,int j){
return (rev?q6[j][i]:q6[i][j])||Qo[i]+1>Qc[j]||Qo[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qB][qB],Z[qB][qB],P[qB][qB];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qC[x][y]*zq*n*zF;};
auto Qz=[&](int p,int q){
if((rev?succs[p]:q6[p])[q]||Qo[p]+1>Qc[q]||Qo[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zk[i].size())-1;a>=0;a--)for(int b=int(zk[j].size())-1;b>=0;b--){
int u=zk[i][a],v=zk[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qz(u,v),Qz(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qJ,zd;q9 qq;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QB[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qJ,u;};
vector<Record> hist;hist.reserve(2*qA*n);
State first{};first.alt=nil;first.top={0,-1,n,qV};
for(int i=0;i<m;i++)first.QB[i]=zk[i][0];
vector<State> qU(1,first),zS;
int size=1;while(size<2*m*qA)size*=2;
vector<int> qz(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qA);
uint64_t QP[qB],zz=67438199;
for(int i=0;i<n;i++){zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;QP[i]=zz;}
double QV=zF*zq;
double bias[qB];
for(int u=0;u<n;u++)bias[u]=log(Qu[u])*Q4/n;
for(int k=0;k<n;k++){
if(qy()>qb)return;
buf.clear();
for(int s=0;s<int(qU.size());s++){
const auto& p=qU[s];auto a=p.QB;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qg!=-1||Qc[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qu[a[id[v]]]>=Qu[v]){ok=false;break;}
if(!ok)continue;
q9 c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qC[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qq+c<=qj?p.top.val+link[p.top.zd][u]:-1e90;
double y=p.alt.qq+c<=qj?p.alt.val+link[p.alt.zd][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*QV+bias[u]-hold,q.qJ,u,q.qq+c};
uint64_t key=p.key^QP[u];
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
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qU[b.src];t.key=b.key;t.QB[b.i]=nx[t.QB[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qJ,e->zd});e->qJ=hist.size()-1;
}
}
qU.swap(zS);
}
for(auto e:{qU[0].top,qU[0].alt})if(e.val>-1e80){
qF qc;
for(int k=e.qJ;k>=0;k=hist[k].qJ)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QJ(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qY(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qF qs=cover();
qF qd(n,-1),zr;
for(int u=0;u<n;++u){
if(qs[u]<0) zr.push_back(u);
else qd[qs[u]]=u;
}
if(zr.size()==1)return qa.qi<=qj;
if(zr.size()==3&&weave(zr,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zr.size()>=4&&int(zr.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zr.size();
int qA=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qy()<1.6;z++){
braid(zr,qd,z?qA:qA/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zr.size()==2){
qF zk[2];
for(int s=0;s<2;++s)
for(int u=zr[s];u>=0;u=qd[u]) zk[s].push_back(u);
Qq(zk[0],zk[1],min(zK*.65,qy()+.25),22);
}
if(zs)return false;
qF z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qy()<zK*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& qu=back?z2[u]:pre[u];
for(int p:qu){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qF qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qP(qY(qc,back,0));
qP(qY(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zR(zv[x],zv[y])>0;});
qP(qY(ql,false,0));
qP(qY(ql,true,0));
return false;
}
bool Qn=false;
qF matching(double qn,double zF,double noise,double qb,const vector<qF>& pieces={}){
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
auto qq=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qq(u,v)=1e10;continue;}
if(q4){
Link e=zt[pieces[u].back()][pieces[v].front()];
qq(u,v)=rho*e.zy-e.qm/qn;
continue;
}
double w=rho*zt[u][v].zy-zt[u][v].qm/qn;
if(u<n&&v<n){
if(q6[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zF*max(0LL,-zR(zv[u],zv[v]))*zq;
}
qq(u,v)=w+noise*z8()/n;
}
vector<int> zV(m,-1),qd(m,-1),qJ(m);
vector<double> zn(m),qG(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zx=1e70)->bool{
fill(qG.begin(),qG.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zH=-1;
double QL=0;
while (u!=-1){
double qV=u==QI?0:QL-qq(u,qd[u])+zn[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=qV+qq(u,j)-zn[j];
if(!forbidden[u*m+j]&&d<qG[j]){
qG[j]=d;
qJ[j]=u;
}
if(v<0||qG[j]<qG[v]||(qG[j]==qG[v]&&zV[j]<0)) v=j;
}
if(v<0||qG[v]>1e60||qG[v]>zx+1e-12)return false;
QL=qG[v];
done[v]=1;
zH=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zn[j]+=qG[j]-QL;
while (zH>=0){
u=qJ[zH];
zV[zH]=u;
swap(qd[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qy()>=qb)return{};
if(!augment(row))return{};
}
if(zs&&zF==0&&noise==0&&qn==Q+qa.qe.qm){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zt[qc[i-1]][qc[i]];
internal+=rho*e.zy-e.qm/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qy)->void{
if(qy()>=qb||Qy>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qq(i,qd[i]);
double Q3=log(qn)-1.+Q/qn-sum-z5.qi*zq;
if(Q3<=qa.q3()+1e-12)return;
vector<int> cycle;
bitset<qB> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> QA;
for(int u=i;!Qi[u];u=qd[u]){
Qi.set(u);
++size;
if(!locked[qd[u]]) QA.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qP(expand(qd));
return;
}
if(QA.empty())return;
if(cycle.empty()||QA.size()<cycle.size()) cycle=move(QA);
}
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zn;
int QO=0;
for(int u:cycle){
if(qy()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zx=qq(u,v)-zn[v]+Q3-qa.q3();
if(augment(u,zx)) dfs(dfs,Qy+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zn=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qd[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q4&&leafBound<=qa.q3()+1e-11)
Qn=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z6(m,-1);
int zo=0;
for(int i=0;i<m;++i) if(z6[i]<0){
for(int j=i;z6[j]<0;j=qd[j]) z6[j]=zo;
++zo;
}
priority_queue<Join> Q5;
auto qR=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q5.push({qq(u,y)+qq(v,x)-qq(u,x)-qq(v,y),u,v,x,y});
};
if(zo>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qR(u,v);
while (zo>1){
if(qy()>=qb||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zo;
for(int i=0;i<m;++i){ qR(u,i);qR(v,i); }
}
return expand(qd);
}
void zL(double qb){
if(n<12)return;
vector<double> z7(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qy()<qb;++iter){
double qn=max(1,Q+qa.qe.qm);
int size=min(n-1,25+zh(min(n,120)));
int center=zh(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zt[u][v].qm/qn-rho*zt[u][v].zy);};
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
bitset<qB> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qP(matching(qn,0.,0.,min(qb,qy()+.014),QQ));
}
}
struct Node{
q9 zi,zY;
int begin,end;
};
struct Edge{
int u,to;
q9 qC;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.q3()+1e-11;
}
void zl(vector<Node>& q1,vector<Edge>& qe,double qb,bool qO=false,bool full=false){
auto QN=[&](const qF& zD,q9=INF){
if(qO) qP(qF(zD.rbegin(),zD.rend()));
else qP(zD);
};
int end=q1.size()-1;
q1[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qH=q1[i];
int qP=qH.begin;
for(int j=qH.begin;j<qH.end;++j){
Edge x=qe[j];
if(q1[x.to].zY==INF)continue;
x.qC+=q1[x.to].zY;
qH.zY=min(qH.zY,x.qC);
qe[qP++]=x;
}
qH.end=qP;
for(int j=qH.begin;j<qH.end;++j) qe[j].qC-=qH.zY;
}
if(q1[0].zY>=INF)return;
const q9 Qk=qj-zm-q1[0].zY;
qF qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q1[i].begin;
while (qe[e].qC) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QN(qc,qj-Qk);
if(Qk<0)return;
vector<q9> QH(q1.size(),INF);
QH[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qH=q1[i];
int begin=qH.begin;
qH.begin=z4;
if(QH[i]<=Qk) for(int j=begin;j<qH.end;++j){
Edge x=qe[j];
q9 qq=QH[i]+x.qC;
if(qq>Qk)continue;
QH[x.to]=min(QH[x.to],qq);
qe[z4++]=x;
}
qH.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
q9 lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qm);
auto zG=[&](int u,int v){
if(qO) swap(u,v);
return zt[u][v].qm/qn-rho*zt[u][v].zy;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qy()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qy()>=qb)return;
const auto& qH=q1[i];
for(int j=qH.begin;j<qH.end;++j){
Edge& x=qe[j];
const auto& dest=q1[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zG(x.u,qe[p].u));
x.value=qk-lambda*zq*x.qC;
}
}
lambdaUsed=lambda;
int prevJob=n;
q9 zP=0;
double qm=0;
for(int i=0;i!=end;){
const Node& qH=q1[i];
int Qm=qH.begin;
double qk=-1e80;
for(int p=qH.begin;p<qH.end;++p){
double d=qe[p].value+zG(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zP+=x.qC;
qm+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
q9 left=Qk;
qc.clear();
int zd=n;
for(int i=0;i!=end;){
const Node& qH=q1[i];
int Qm=-1;
double qk=-1e80;
for(int p=qH.begin;p<qH.end;++p){
double d=qe[p].value+zG(zd,qe[p].u);
if(d>qk&&qe[p].qC<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qc.push_back(x.u);
left-=x.qC;
zd=x.u;
i=x.to;
}
QN(qc,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+qm
+zq*(double(Qk)-qj-lambda*zP+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Qk&&(lambda==1||zP==Qk) &&
qn!=max(1,Q+qa.qe.qm)&&pass<4){
qn=max(1,Q+qa.qe.qm);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Qk){
lo=lambda; lowGain=qm; lowCost=zP;
} else{
hi=lambda; highGain=qm; highCost=zP;
if(lambda==1||zP==Qk)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qy()>=qb||Qk==0||qn<=1)return;
const double q2=log(qn)-1.+Q/qn-(qj-Qk)*zq;
double zH=qa.q3()-q2;
struct Label{ double zG; q9 money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qH,int qJ,q9 cash,double qM)->void{
if((++calls&2047)==0&&(qy()>=qb||calls>=350000)){
stop=true;
return;
}
if(qH==end){
if(qM>zH+1e-12){
QN(qc);
zH=qa.q3()-q2;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q1[qH].begin;p<q1[qH].end;++p){
const Edge& x=qe[p];
if(x.qC>cash)continue;
double value=zG(qJ,x.u)+x.value;
if(qM+value+(lambda-1)*cash*zq<=zH+1e-12)continue;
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
q9 rest=cash-x.qC;
double zI=qM+zG(qJ,x.u)-x.qC*zq;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zG>=zI){dominated=true;break;}
if(z.money<=rest&&z.zG<=zI) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zI,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zI);
qc.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QD(double qb){
using Set=bitset<qB>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qA=0;
for(int u=0;u<n;++u) qA+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qA);
}
if(peak>32&&n>20){
qF qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qB];
uint64_t zz=913187;
for(int u=0;u<n;++u){
zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;
hashes[u]=zz;
}
vector<Prefix> qU(1),zS;
vector<Node> q1(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qz(65536,-1);
int qV=0;
for(int k=0;k<n;++k){
qF qN;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QU=q1.size();
for(const auto& p:qU){
if((qV&255)==0&&(qy()>qb||qe.size()>680000||q1.size()>240000))return;
q1[qV].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z4[qN[j]]){
if(forced>=0){ forced=-2;break; }
forced=qN[j];
}
int branches=0;
if(forced!=-2) for(int u:qN){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q6[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qz[h]==k&&zS[table[h]].z4!=add) h=(h+1)&65535;
if(qz[h]!=k){
if(zS.size()>=25000)return;
qz[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
q1.push_back({q1[qV].zi+zv[u].zi,INF,0,0});
}
qe.push_back({u,QU+table[h],q1[qV].zi*zv[u].zF,0});
}
q1[qV].end=int(qe.size());
++qV;
}
if(zS.empty())return;
qU.swap(zS);
}
if(qy()<qb&&qU.size()==1) zl(q1,qe,qb,false,true);
}
struct zO{
int Qw,Q7,QM,end;
};
struct zN{
qF qI;
int q8[qB];
zA qT[qB];
Sol value;
double qx=0;
q9 Qk;
explicit zN(qF zD):qI(move(zD)),value(eval(qI)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
q8[u]=k;
qT[k+1]=qT[k]+zv[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q9(zO m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(q8[v]>=b&&q8[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(q8[v]>=b&&q8[v]<c)return false;
}
int Qa=(d-c)-(b-a);
if(Qa>0){
for(int k=b;k<c;++k) if(k+Qa>Hi[qI[k]])return false;
} else if(Qa<0){
for(int k=b;k<c;++k) if(k+Qa<Lo[qI[k]])return false;
}
return true;
}
double test(zO m,double qo,Sol& q0,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qo;
q9 Qf=0;
if(!zs){
zA left=qT[b]-qT[a],middle=qT[c]-qT[b],right=qT[d]-qT[c];
Qf=zR(left,middle+right)+zR(middle,right);
}
q9 qi=value.qi+Qf;
if(qi>Qk)return qo;
int QB=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link q5=zt[QB][u]+zt[y][tail]-zt[QB][x]-zt[v][tail];
if(b==c) q5=q5+zt[v][x]-zt[y][u];
else{
int f=qI[b],l=qI[c-1];
q5=q5+zt[v][f]+zt[l][x]-zt[y][f]-zt[l][u];
}
double charge=Qf*zq+rho*q5.zy;
if(qi>qj||value.qi>qj)
charge+=qx*zq*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int qV=Q+value.qe.qm;
double gainChange=0;
if(q5.qm){
if(qV>0&&qV+q5.qm>0){
double r=double(q5.qm)/qV;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=q5.qm>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QK&&!Q9(m)))return qo;
q0={qi,value.qe+q5};
return deltaScore;
}
void apply(zO m,Sol q0){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q0;
if(value.beats(qa)||value.qi<z5.qi) qP(qI);
}
void zZ(double qb,int sweeps){
Qk=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qy()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zh(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qy()>=qb)return;
double qo=1e-13;
Sol q0;
zO qk{};
auto consider=[&](zO m){
Sol zI;
double d=test(m,qo,zI);
if(d>qo){
qo=d;
qk=m;
q0=zI;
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
apply(qk,q0);
Qk=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qB],inE[qB];
void QR(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qy()<1.14;
if(pr&&!zs&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QS=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qn=max(qn*.8,double(Q+qa.qe.qm));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zR(zv[i],zv[j])>0;});
int loc[qB];
zA cum[qB];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zv[s[i]];}
static float ql[qB][qB];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zt[i][j].zy-zt[i][j].qm/qn;
if(!zs){
zA p=zv[i]+zv[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zR(zv[s[k]],p)>0) l=k+1;
else h=k;
}
q9 d=zR(zv[s[a]],cum[l]-cum[a+1])+zR(cum[b]-cum[l],zv[s[b]]);
if(loc[i]>loc[j])d+=zR(zv[j],zv[i]);
z+=d*zq*.95*QS;
}
ql[i][j]=z;
}
if(pr){
QC([&](int i,int j){
return q6[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q6[j]).any()?0.:-double(ql[i][j]);},zs?.34:.64,15,qy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q6[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q6[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zO propose(const zN& qc){
int i=zh(n),j=0;
unsigned kind=zh(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zh(wanted.size()),zh(wanted.size()));
j=qc.q8[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zh(kind>=6?min(33,n):7);
if(zh(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zh(n);
else{
int qE=min(n,kind<11?13:49);
j=i+zh(2*qE+1)-qE;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zh(min(z3/2,8));
int right=zh(2)?left:1+zh(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zh(min(z3-1,12));
int k=zh(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QX(zN& r,double temp){
int i=zh(n);
int len=1;
if(zh(3)) len+=zh(min(n-i,zh(3)?4:14));
int e=i+len;
const qF& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.q8[p]<i) lo=max(lo,r.q8[p]+1);
for(int s:z2[u]) if(r.q8[s]>=e) hi=min(hi,r.q8[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qm);
auto zQ=[&](int a,int b){
return zt[a][b].qm*slope-zt[a][b].zy*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zA load=r.qT[e]-r.qT[i];
double ze[qB];
q9 spare=r.Qk-r.value.qi;
ze[i]=insert(r.at(i-1),r.at(e));
double qk=ze[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
q9 qq=zR(r.qT[i]-r.qT[j],load);
ze[j]=qq<=spare?insert(r.at(j-1),u)-qq*zq:-1e80;
qk=max(qk,ze[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
q9 qq=zR(load,r.qT[j+len]-r.qT[e]);
ze[j]=qq<=spare?insert(u,r.at(j+len))-qq*zq:-1e80;
qk=max(qk,ze[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(ze[j]+9*temp>qk) sum+=exp((ze[j]-qk)/temp);
ze[j]=sum;
}
int j=lower_bound(ze+lo,ze+hi+1,z8()*sum)-ze;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol q0;
if(r.test(m,-1e50,q0,true)>-1e50) r.apply(m,q0);
}
void zE(qF a,qF b,bool qg,double qb){
if(a==b||qy()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qB],ib[qB];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qU(1,{0,0}),qd;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(12*n);
qe.reserve(20*n);
q1.push_back({0,INF,0,0});
int index[qB]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qy()>=qb)return;
int q2=q1.size();
qd.clear();
for(auto Q8:qU){
int x=Q8.x,y=Q8.y;
q1[at].begin=int(qe.size());
auto extend=[&](int u){
int q8=qg?n-1-k:k;
if(q8<Lo[u]||q8>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zA q7=zv[u];
if(qg) swap(q7.zi,q7.zF);
if(index[i]<q2){
index[i]=int(q1.size());
q1.push_back({q1[at].zi+q7.zi,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q1[at].zi*q7.zF,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q1[at++].end=int(qe.size());
}
if(qd.empty())return;
qU.swap(qd);
}
zl(q1,qe,qb,qg);
}
void bridge(zN& r,double temp){
int k=zh(n),u=r.qI[k];
bool qg=zh(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zh(adj.size()),zh(adj.size()))],j=r.q8[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO qk{};
Sol pick;
double zK=temp*log(z8());
auto qR=[&](zO m){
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
void Zc(zN& qX,double qb,int qp){
double begin=qy();
if(qb<=begin)return;
bool qZ=!zs&&z5.qi>=qj-qj/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zs&&qh) heat*=.48;
if(!zs&&qh&&!qp) heat=.094/n;
if(!qZ&&!zs&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qX.qI;
qX.Qk=qZ&&qp%3!=0?qj+qj/500:qj;
for(;;){
double t=(qy()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qZ||zs?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qZ){
qF qa=ans;
zE(qa,qX.qI,qp&1,min(qb,qy()+.006));
zE(checkpoint,qX.qI,!(qp&1),min(qb,qy()+.006));
checkpoint=qX.qI;
nextJoin+=.16;
}
qX.qx=5+200*t*t*t;
if(t>.83&&qX.value.qi>qj) qX=zN(ans);
if(t>.83) qX.Qk=qj;
if(!qZ&&!zs){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QX(qX,temp*.92);
}
for(int q7=0,zj=qZ||zs?1024:448;q7<zj;++q7){
zO move=propose(qX);
if(!move.end)continue;
Sol q0;
double zx=temp*log(z8());
if(qX.test(move,zx,q0)>zx) qX.apply(move,q0);
}
}
}
qF Qp(qF ref,int qE,int qA,bool qO,double zF,
double bias,double qb,bool zU=false){
using zM=uint64_t;
if(qy()>=qb||int(ref.size())!=n)return{};
if(qO) reverse(ref.begin(),ref.end());
int loc[qB],rel[qB],Qc[qB];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qE,qO?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qE,qO?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qm);
auto worth=[&](int u,int v){
const Link& e=qO?zt[v][u]:zt[u][v];
return n*(e.qm/qn-rho*e.zy);
};
double row[qB]={},col[qB]={};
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
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qO?q6[v][u]:q6[u][v]))continue;
double z=worth(u,v)-((q7&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q7&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,zg;};
struct End{double qM;int u,zg;};
struct Group{zM qD;End qk,qv;};
vector<Zf> history;
history.reserve(2*qA*n);
vector<Group> qt,qd;
const End empty{-1e80,n,-1};
qt.push_back({(zM(1)<<qE)-1,{0,n,-1},empty});
int size=1;
while (size<qA*(4*qE+8)) size*=2;
vector<int> Q1(size,-1),qz(size,-1);
vector<zM> keys(size);
qd.reserve(qA*(qE+2));
vector<Node> q1;
vector<Edge> qe;
struct Proposal{int from,u,zf;};
vector<Proposal> list;
vector<int> zW;
int Qd=0;
if(zU){
q1.reserve(n*qA+1);
q1.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qA*4));
list.reserve(qA*(qE+2));
zW.resize(qA*(qE+2)+1);
}
const double QV=(qO?-1.:1.)*n*zF*zq;
for(int k=0;k<n;++k){
if((k&3)==0&&qy()>=qb)return{};
int left=k-qE,right=min(n-1,k+qE);
zM need[64]={},zp[64]={},released=0;
zM full=(zM(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zM(1)<<p;
zp[max(0,Qc[u]-k)]|=zM(1)<<p;
for(int a:(qO?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zM(1)<<(loc[a]-left);
}
for(int d=1;d<=qE;++d) zp[d]|=zp[d-1];
qd.clear();
list.clear();
for(const Group& g:qt){
zM z1=full&~g.qD;
zM qw=z1&released;
if(!(g.qD&1)) qw&=1;
for(int d=0;d<qE&&qw;++d){
zM Ql=z1&zp[d];
if(__builtin_popcountll(Ql)>=d+1){qw&=Ql;break;}
}
if(!qw)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qv.u*(n+1)];
zA crossed;
while (qw){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zM bit=zM(1)<<p;
z1^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qD)){
double s=g.qk.qM+a[u],t=g.qv.qM+b[u];
double value=max(s,t)-QV*zR(crossed,zv[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zg:g.qv.zg};
zM zf=(g.qD|bit)>>1;
int h=int((zf*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&qd[Q1[h]].qD!=zf) h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;
keys[h]=zf;
Q1[h]=int(qd.size());
qd.push_back({zf,end,empty});
} else{
auto& e=qd[Q1[h]];
if(end.qM>e.qk.qM){e.qv=e.qk;e.qk=end;}
else if(end.qM>e.qv.qM) e.qv=end;
}
if(zU) list.push_back({Qd+int(&g-qt.data()),u,Q1[h]});
}
}
crossed=crossed+zv[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qA){
nth_element(qd.begin(),qd.begin()+qA,qd.end(),
[](const Group& a,const Group& b){return a.qk.qM>b.qk.qM;});
if(zU){
zM Qe=(zM(1)<<qE)-1;
for(int i=qA;i<int(qd.size());++i) if(qd[i].qD==Qe){
swap(qd[i],qd[qA-1]);
break;
}
}
qd.resize(qA);
}
if(zU){
int q2=q1.size();
q1.resize(q2+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zM key=qd[i].qD;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qz[h]!=k)return{};
zW[Q1[h]]=q2+i;
}
int it=0;
for(int j=Qd;j<q2;++j){
Node& qH=q1[j];
qH.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zf];
if(to<0)continue;
int u=x.u;
zA q7=zv[u];
if(qO) swap(q7.zi,q7.zF);
q1[to].zi=qH.zi+q7.zi;
qe.push_back({u,to,qH.zi*q7.zF,0});
}
qH.end=qe.size();
}
Qd=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zg});
e.zg=int(history.size())-1;
};
save(g.qk);
if(g.qv.qM>-1e75) save(g.qv);
}
qt.swap(qd);
}
qF qc;
for(int i=qt[0].qk.zg;i>=0;i=history[i].zg) qc.push_back(history[i].u);
if(!qO) reverse(qc.begin(),qc.end());
qP(qc);
if(zU&&qy()<qb) zl(q1,qe,qb,qO);
return qc;
}
void bandSearch(qF qV,int w,double qb){
if(qy()>=qb||qV.empty())return;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(65536);
qe.reserve(230000);
q1.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qB],qK[qB];
for(int k=0;k<n;++k) where[qV[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qy()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=qV[j];
int qD=0;
for(int p:pre[u]) if(where[p]>=left) qD|=1<<(where[p]-left);
qK[j-left]=qD;
}
int nextLayer=q1.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=qV[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qD:masks){
int id=startLayer++;
q1[id].begin=qe.size();
q9 zi=q1[id].zi;
unsigned qu=(qD&1)?qw&~qD:qw&1;
for(;qu;qu&=qu-1){
int j=__builtin_ctz(qu);
if(qK[j]&~qD)continue;
int u=qV[left+j],zf=(qD|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zf)>>w)>(w==7?2:1))continue;
if(lookup[zf]<nextLayer){
lookup[zf]=q1.size();
q1.push_back({zi+zv[u].zi,INF,0,0});
qd.push_back(zf);
}
qe.push_back({u,lookup[zf],zi*zv[u].zF,0});
}
q1[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zl(q1,qe,qb);
}
void remix(const qF& qc,double qb,int Qv){
qF zk[2];
int run=1+zh(6),QT=0;
for(int u:qc){
if(!zh(run)) QT^=1;
zk[QT].push_back(u);
}
Qq(zk[0],zk[1],qb,Qv);
}
void rescue(double qb){
for(int k=0;k<90&&qy()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q1=back?pre:z2;
for(int u:topo){
auto& qe=q1[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zh(i+1)]);
}
qF qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qi>qj) qP(qY(qc,back,0));
}
for(int it=0;qa.qi>qj&&qy()<qb;++it){
if(!zb.empty()){
zN work(zb);
work.zZ(min(qb,qy()+.08),12);
if(qa.qi>qj) bandSearch(zb,4,qb);
if(qa.qi>qj&&qy()<qb)
Qp(zb,14+it%3*5,160,it%2,1e11,0.,min(qb,qy()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qy()<qb;++t) remix(zb,qb,0);
}
if(qa.qi<=qj)return;
qF qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& qu=back?z2[u]:pre[u];
if(!qu.empty()) qs[u]=qu[zh(qu.size())];
}
qF qc=contract(qs,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qF q0=qY(qc,dir,0);
qP(q0);
if(qa.qi<=qj)return;
if(!q0.empty()&&qy()<qb){
zN repair(q0);
repair.zZ(min(qb,qy()+.04),8);
}
}
}
}
qF bundles(const qF& Qe,double jitter,bool inverse){
struct Block{
qF qc;
int rel,Qc;
double center;
bitset<qB> in,qJ,qd;
};
vector<Block> zc(n);
int zV[qB],Qr[qB];
for(int k=0;k<n;++k){
int u=Qe[k];
zV[u]=u;
Qr[u]=k;
auto& b=zc[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qJ=q6[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zt[u][v].qm/max(1.,Q+88000.*(n-1))-zt[u][v].zy*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qM=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double q5=qM-.5*(row+col);
double zJ=q5+.27*qM+jitter*(z8()-.5);
zJ-=.12*abs(Qr[u]-Qr[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=zc[a];auto& y=zc[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qJ&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qJ|y.qJ)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qJ=pre;x.qd=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=zc[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qF hint;
for(auto [t,a]:sorted){
auto& qc=zc[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qY(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qy()>=stop)return;
double begin=qy();
int tries=0;
static int ban[qB][qB];
static int qz=0;
double denom=1./max(1,Q+qa.qe.qm);
double out[qB]={},in[qB]={};
auto w=[&](int u,int v){
Link z=zt[u][v];return z.qm*denom-z.zy*rho;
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
int Qi[qB]={},Ze=0;
qF qt=ans;
double qJ=qa.q3();
static float qq[qB][qB];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qq[i][j]=w(i,j);
static float qr[qB][qB];
vector<pair<int,int>> touched;
auto zj=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qq[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qt[k-1],v=qt[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qq[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,za=6;
zN QF(ans);
double Qs=0;
while(qy()<stop){
double rent=0;
if(QS>1){
qJ=QF.value.q3()-Qs;
rent=(QS-1)*zq*clamp(6.2*(stop-qy())/(stop-begin)-.54,0.,1.);
}
zN r=QF;
double z0=Qs,zT=0;
qF branch;
double zC=-1e90;
double zB=qa.q3();
++tries;++qz;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qy=4+zh(za);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zh(2);
double zw=qn*(.3+z8())*(1.25-.82*(qy()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zh(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.q8[list[zh(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qy);
cut=zh(n+1-l);
if(zh(2))cut+=l;
}
for(int z=op==1?2+zh(14):0;z>0;--z){
int k=1+zh(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qj+qj/800;
r.qx=3;
if(n>=78&&tries%86==43&&qy()+.014<stop){
auto cycle=[&](){
int w=8+zh(7),d=1+zh(5),cnt=w+1-d;
int qC=min(n-3*w-2,narrow?16:100),g=zh(qC+1),z=zh(qC-g+1);
int Qw=clamp(cut-zh(3*w+g+z+2),0,n-3*w-g-z-2);
int qV[]={Qw,Qw+w+1+g,Qw+2*w+2+g+z};
int Qa=1+zh(2);
struct Val{double qm;zA q5;int q8;};
Val data[3][16][16];
auto fillPart=[&](int i,int a,int b,int q8,int* u){
int l=qV[i],y=qV[(i+Qa)%3]+b;
for(int k=0;k<w;k++){
int x=k-(k>=q8?d:0);
u[k]=q8<=k&&k<q8+d?qt[y+k-q8]:qt[l+x+(x>=a?d:0)];
}
};
double QV=zq*min(9.,QS);
for(int i=0;i<3;i++){
int l=qV[i];
for(int a=0;a<cnt;a++)for(int b=0;b<cnt;b++){
Val& f=data[i][a][b];f.q8=-1;f.qm=-1e90;
int Q2=qV[(i+Qa)%3]+b;
f.q5=r.qT[Q2+d]-r.qT[Q2]-(r.qT[l+a+d]-r.qT[l+a]);
q9 cross=r.qT[l].zi*f.q5.zF+f.q5.zi*(r.qT[n].zF-r.qT[l+w].zF);
for(int q8=0;q8<cnt;q8++){
int q[16];fillPart(i,a,b,q8,q);
double sum=0;q9 Qs=0,zi=0;
int qJ=r.at(l-1);bool ok=true;
for(int k=0;k<w;k++){
int u=q[k];
if(l+k<Lo[u]||l+k>Hi[u]){ok=false;break;}
for(int v:pre[u]){
int x=r.q8[v]-l;
if(x<0||x>=w||(a<=x&&x<a+d))continue;
x-=x>=a?d:0;
if(x+(x>=q8?d:0)>=k){ok=false;break;}
}
if(!ok)break;
sum+=qq[qJ][u];Qs+=zi*zv[u].zF;zi+=zv[u].zi;qJ=u;
}
if(!ok)continue;
sum+=qq[qJ][r.at(l+w)]-QV*(Qs+cross);
if(sum>f.qm)f.q8=q8,f.qm=sum;
}
}
}
struct Opt{double val;array<int,3> pick;};
vector<Opt> qu;
for(int i=0;i<cnt;i++)for(int j=0;j<cnt;j++)for(int k=0;k<cnt;k++){
array<int,3> t={i,j,k};
double qm=0;q9 zi=0;
for(int x=0;x<3;x++){
auto e=data[x][t[x]][t[(x+Qa)%3]];
qm+=e.qm-QV*zi*e.q5.zF;
zi+=e.q5.zi;
}
if(qm> -1e70)qu.push_back({qm,t});
}
int maxTry=min(17,int(qu.size()));
partial_sort(qu.begin(),qu.begin()+maxTry,qu.end(),[](auto& a,auto& b){return a.val>b.val;});
for(int i=0;i<maxTry;i++){
qF q=qt;auto t=qu[i].pick;
for(int x=0;x<3;x++){
int a=t[x],b=t[(x+Qa)%3];
fillPart(x,a,b,data[x][a][b].q8,q.data()+qV[x]);
}
Sol z=eval(q);
if(z.qi<=qj&&z.q3()-zj(q)>max(zC,qJ-.087/n)){
qP(q);zC=z.q3()-zj(q);zT=zj(q);branch=move(q);
}
}
};
cycle();
}
if(QS>1||(!narrow&&zh(8))){
struct Zb{
zN r;
int Ql;
double qx;
};
struct Pick{
zO m;Sol v;
int qd,who,u,vv;
double qM,tax;
};
vector<Zb> qU,QE;
qU.reserve(10);QE.reserve(10);
qU.push_back({QF,cut,Qs});
double QY=.81+.14*z8();
int Qj=4+zh(4);
static int Qb[qB][qB];
for(int z=0;z<min(Qy,17)&&qy()<stop;z++){
Pick top[10];int num=0;
double qo=qJ-.24/n;
for(int j=0;j<int(qU.size());j++){
auto& qH=qU[j];auto& p=qH.r;
int k=qH.Ql;
Qb[p.at(k-1)][p.at(k)]=qz;
double qV=p.value.q3()-qH.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qz)return;
q9 Qf=mode==0?0:zR(p.qT[b]-p.qT[a],p.qT[d]-p.qT[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=qV+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t]-Qf*zq;
double val=q+QY*loss(u,v)-rent*(p.value.qi+Qf-QF.value.qi);
if(val+.3*zw<=qo)return;
val+=.3*zw*z8();
if(val<=qo)return;
int q8=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){q8=r;break;}
if(q8<num&&val<=top[q8].qM)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zt[l][y]+zt[m][t]+zt[h][x]-zt[l][x]-zt[m][y]-zt[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qH.qx+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(q8==num)num=min(num+1,Qj);
while(q8&&top[q8-1].qM<val){top[q8]=top[q8-1];q8--;}
top[q8]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qo=top[num-1].qM;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qB> F,G;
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
add(p.q8[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
add(1+p.q8[v],false);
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
int i=p.q8[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
int i=p.q8[u]+1;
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
if(zs)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qU[p.who].r,p.qd,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qM=p.v.q3()-p.tax-rent*(p.v.qi-QF.value.qi);
if(qM>max(zC,qJ-.16/n)){zC=qM;branch=row.qI;zT=p.tax;}
}
if(qa.q3()>zB+1e-12)break;
qU.swap(QE);
}
}else
for(int t=0;t<Qy&&qy()<stop;t++){
zO qk{};
Sol q0;
double high=-1e9,zx=-(t?.62:.48)/n;
int qd=-1;
double zg=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zO QW{};
double bias=.019/n;
auto qR=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qz||ban[y][q]==qz)return;
double q5=qq[l][u]+qq[y][q]-qq[l][x]-qq[z][q];
if(b==c)q5+=qq[z][x]-qq[y][u];
else q5+=qq[z][r.qI[b]]+qq[r.qI[c-1]][x]-qq[y][r.qI[b]]-qq[r.qI[c-1]][u];
zA X=r.qT[b]-r.qT[a],Y=r.qT[c]-r.qT[b],Z=r.qT[d]-r.qT[c];
q9 dc=zR(X,Y+Z)+zR(Y,Z);
q9 qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qm=q5-zq*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qm<=zx)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qz)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qI[b]]==qz||ban[r.qI[c-1]][x]==qz)return;
check(z,r.qI[b],a+d-c);check(r.qI[c-1],x,a+d-b);
}
double ql=qm+min(floorGap,weak)*credit+zw*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zg){
third=qv;qv=zg;zg=ql;QW=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zh(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Ze)return;
Qi[i]=Ze;zg=qv=third=-1e9;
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
if(zg>-1e8){
double merit=zg+min(bias,.23*(zg-qv+(close?0:zg-third)));
if(merit>high){
high=merit;qk=QW;q0=ins;qd=send;
zx=max(zx,high-bias-floorGap*credit-zw);
}
}
};
++Ze;
int rad=narrow?17:close?7:zh(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.q8[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.q8[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Qw,qk.Q7,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qz;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z0-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,q0);
z0+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.q3()>zB+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.q3()-z0>zC&&r.value.q3()-z0>qJ-.175/n){
zC=r.value.q3()-z0;zT=z0;branch=r.qI;
}
if(r.value.q3()<zB-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zE(ans,r.qI,zh(2),stop);
bool win=qa.q3()>zB+1e-12;
if(win){zX=0;za=max(6,za-2);}
else if(++zX%84==0)za=min(19,za+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zC>qJ?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qt=ans;QF=zN(ans);Qs=zj(ans);qJ=qa.q3()-Qs;
}else if(zC+zT>zB-.86/n&&zC>qJ+drift*log(z8())){
qt=move(branch);qJ=zC;Qs=zT;QF=zN(qt);
}
if(zX&&zX%21==0){
for(int z=0;z<1+za/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zh(n-1),u=qt[j-1],v=qt[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
Qs=zj(qt);qJ=QF.value.q3()-Qs;
}
}
reset();
}
void search(){
if(QJ()){Qn=true;return;}
const double hard=zK-.015;
double qf=min(hard,max(qy()+.75,zK*.35));
if(!qh) QD(min(hard*.2,qy()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zs))qf=min(qf,qy()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qy()>=qf)return;
QR();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zs){
for(int t=0;t<3&&!Qn&&qy()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qm);
qP(matching(denom,0.,0.,min(qf*.30,qy()+.29)));
if(Q+qa.qe.qm==denom)break;
}
}
}
if(Qn)return;
zN Zd(ans);
Zd.zZ(min(qf,qy()+.14),16);
if(zs&&qh) zL(min(qf,qy()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zC=!qh&&z3<75*n;
qF Qh=zb;
if(!qh&&z5.qi<qj-qj/200){
for(int q7=0;q7<4&&qy()<qf*.13;++q7){
qF qc=bundles(q7<2?zb:ans,.02+q7*.019,q7%2);
if(eval(qc).qi>qj)continue;
zN zz(qc);
qP(qc);
zz.zZ(min(qf,qy()+.023),5);
zE(ans,zz.qI,q7%2,min(qf,qy()+.012));
}
}
double QZ=qa.q3();
int zX=0;
for(int qp=0;qy()<qf;++qp){
if(qa.q3()>QZ+1e-8){QZ=qa.q3();zX=0;}
else ++zX;
if(zX>=5&&qy()>.94&&(n<=68||z3<=9*n))break;
bool qZ=!zs&&z5.qi>=qj-qj/200;
if(zC&&!qZ&&qy()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qj=min(qp%3==0?620:470,148000/n);
qF zz=Qp(ans,w,Qj,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qy()+.50),true);
if(eval(zz).qi<=qj){
zN tune(zz);
tune.zZ(min(qf,qy()+.03),5);
}
}
if(!qh&&qy()<qf){
int w=qZ?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qy()+(qZ?.25:.12)));
}
if(qZ&&!qh&&qy()<qf){
int qE=qp%3==0?14:qp%3==1?21:10;
int qA=min(520,106000/n);
Qp(qp%3==0?zb:ans,qE,qA,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qy()+.49),true);
}
if(qp&&!qh){
double qb=min(qf,qy()+.035);
for(int k=0;k<3&&qy()<qb;++k) remix(ans,qb,qZ?10:2);
}
if(zs&&qh&&qp) zL(min(qf,qy()+.15));
qF old=ans;
qF qc=ans;
if(qp%4==2&&(qZ||qh||qp>4)){
qF qv=(!qZ&&!qh)?
bundles(zb,.1,zh(2)):qY(zb,zh(2),.6+z8()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qP(qv);
qc=move(qv);
} else if(qZ) qc=zb;
}
if(qp&&qh&&qp%3==1){
qF qv=matching(max(1,Q+qa.qe.qm),zs?0.:5.,.02*z8(),min(qf,qy()+.12));
if(eval(qv).qi<=qj){
qP(qv);
qc=move(qv);
}
}
zN work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zs&&!qZ) slice*=.62;
if(qZ) slice*=.83;
if(qZ&&!qh) slice*=.45;
if(zC&&!qZ) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qf-reserve,qy()+slice),qp);
if(!qh&&qy()<qf){
double qb=min(qf,qy()+.050);
zE(ans,work.qI,qp&1,qb);
zE(ans,Qh,!(qp&1),qb);
zE(ans,old,qp&1,qb);
Qh=work.qI;
}
if(qy()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zN polish(ans);
polish.zZ(min(qf,qy()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qi<=qj)Zg(zK-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
