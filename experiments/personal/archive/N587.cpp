#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qt = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q4 = Clock::now();
double zJ = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q4).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zq(int count){ return (uint64_t(rng())*count)>>32; }
double z4(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t qZ=0,size=0;
int qd(){
if(qZ==size){
size=fread(buffer,1,sizeof buffer,stdin);
qZ=0;
if(!size)return -1;
}
return buffer[qZ++];
}
zg qT(bool QQ=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zg value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qd();
}
if(!QQ)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qd(); c>='0'&&c<='9'; c=qd(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zp;
struct Link{
int qp=0,zt=0;
Link operator+(Link b) const{ return{qp+b.qp,zt+b.zt}; }
Link operator-(Link b) const{ return{qp-b.qp,zt-b.zt}; }
};
struct zD{
zg zC=0,z1=0;
zD operator+(zD b) const{ return{zC+b.zC,z1+b.z1}; }
zD operator-(zD b) const{ return{zC-b.zC,z1-b.z1}; }
};
zg zR(zD a,zD b){ return b.zC*a.z1-a.zC*b.z1; }
int n,Q,Lo[qt],Hi[qt];
zg qj,zh;
double zn;
zD zv[qt];
Link zo[qt][qt];
qC pre[qt],zW[qt],topo;
bitset<qt> q2[qt],succs[qt];
bool qh=true,zm=true;
struct Sol{
zg qi=INF;
Link qe;
double q9() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zn - qe.zt*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qj||qu.qi>qj)return qi<qu.qi;
return q9()>qu.q9()+1e-13;
}
};
Sol qa,z7;
qC ans,q5;
bool readProblem(){
n=zp.qT();
if(n<1||n>=qt)return false;
zg Q8=zp.qT();
qj=zp.qT();
zn=1./qj;
for(int i=0;i<n;++i){
Q+=zp.qT(true);
zv[i]={zp.qT(),zp.qT()};
zh+=Q8*zv[i].z1+zp.qT()*zv[i].zC;
if(zR(zv[i],zv[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].qp=zp.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].zt=zp.qT(true);
int m=zp.qT();
qh=(m==0);
while (m--){
int u=zp.qT()-1,v=zp.qT()-1;
zW[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qO(n);
for(int u=0;u<n;++u){
Lo[u]=zp.qT()-1;
Hi[u]=zp.qT()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qO[u]=pre[u].size();
if(!qO[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q2[u].count()));
for(int v:zW[u]){
q2[v]|=q2[u];
q2[v].set(u);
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
Sol eval(const qC& qc){
if(int(qc.size())!=n)return{};
Sol value{zh,{}};
zg context=0;
bitset<qt> Qj;
int q7=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qi+=context*zv[u].z1;
context+=zv[u].zC;
value.qe=value.qe+zo[q7][u];
q7=u;
}
return value;
}
void qP(const qC& qc){
Sol v=eval(qc);
if(v.qi<z7.qi){
z7=v;
q5=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qI(n),qv(n),q4(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q4[qA]=q4[qA&(qA-1)]+zv[__builtin_ctz(qA)].zC;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qv[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q4[qA]*zv[u].z1);
}
}
qC zy;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qd]+q4[qA]*zv[u].z1){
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
auto dfs=[&](auto&& visit,int z6,Sol cur,int qS)->void{
if((++calls&4095)==0&&qz()>zJ*.55) done=false;
if(!done)return;
if(z6==all){
if(cur.beats(qa)) qP(zy);
return;
}
for(int s=qv[zy.size()]&~z6;s;s&=s-1){
int u=__builtin_ctz(s),qd=z6|(1<<u);
zg qi=cur.qi+q4[z6]*zv[u].z1;
if(qI[u]&~z6||qi+tail[qd]>qj)continue;
zy.push_back(u);
visit(visit,qd,{qi,cur.qe+zo[qS][u]},u);
zy.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qC qV(const qC& hint,bool qg,double focus){
vector<int> Qd(n),rel(n),QG(n),qO(n),z9(n);
for(int k=0;k<n;++k){
int u=hint[k];
z9[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qd[u]=qg?n-1-Lo[u]:Hi[u];
++QG[Qd[u]];
qO[u]=(qg?zW[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QG[i];
QG[i]=i+1-zA;
}
qC result;
int q7=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qO[u]||rel[u]>i||Qd[u]>bound)continue;
Link zQ=qg?zo[u][q7]:zo[q7][u];
double bid=-double(z9[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qp/qm-rho*zQ.zt)+.04*z4());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qO[pick]=-1;
for(int v:(qg?pre[pick]:zW[pick])) --qO[v];
for(int j=i+1;j<Qd[pick];++j) --QG[j];
result.push_back(pick);
q7=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qC cover(bool qg=false){
qC qs(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qx)->bool{
for(int v:(qg?pre[u]:zW[u])) if(Qc[v]!=qx){
Qc[v]=qx;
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
qC contract(qC qs,bool qg,bool& unique){
vector<zD> size(zv,zv+n);
vector<qC> q6(n);
for(int i=0;i<n;++i) q6[i]={i};
qC qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q6[v].empty()){
zg zx=u<0?0:zR(size[u],size[v]);
if(u<0||(qg?zx>0:zx<0)){
u=v;
tie=false;
} else if(!zx) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qU:q6[qs[u]];
dest.insert(dest.end(),q6[u].begin(),q6[u].end());
q6[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qU.begin(),qU.end());
return qU;
}
void Qr(const qC& a,const qC& b,double zk,int Qw){
if(a.empty()||b.empty()||qz()>=zk)return;
const qC* zd[2]={&a,&b};
int QV[qt],where[qt],qI[qt]={};
int count[2]={int(a.size()),int(b.size())};
zg zC[2][qt]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zd[s])[j];
QV[u]=s;
where[u]=j;
zC[s][j+1]=zC[s][j]+zv[u].zC;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QV[u]!=QV[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zg qH; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qO=0;
};
vector<Cell> grid(zA);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zB=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zd[s])[index],to=at+(s?1:stride);
if(zB<Lo[u]||zB>Hi[u]||qI[u]>zB-index||grid[to].low==INF)continue;
zg qr=zv[u].z1*(zC[0][i]+zC[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qO++]={qr,u,to};
}
for(int k=0;k<state.qO;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qx=qj-zh-grid[0].low;
qC qc;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qx<0)return;
vector<array<double,2>> value(zA);
double zI=1,low=1,high=0;
for(int it=0;it<Qw&&qz()<zk;++it){
double qm=max(1,Q+qa.qe.qp);
auto zQ=[&](int u,int v){ return zo[u][v].qp/qm-zo[u][v].zt*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qO;++k){
const Step& x=cell.move[k];
const auto& za=grid[x.to];
double future=za.qO ? -1e100:0.;
for(int h=0;h<za.qO;++h)
future=max(future,zQ(x.u,za.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qH*zn;
}
}
int q7=n;
zg qL=Qx;
qc.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qO==2){
k=value[at][1]+zQ(q7,cell.move[1].u)>value[at][0]+zQ(q7,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
q7=x.u;
qc.push_back(q7);
at=x.to;
}
qP(qc);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qp==qm)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zl,const qC& qd){
int a[3][qt],l[3]={},id[qt],at[qt],need[qt][3]={};
zg sum[3][qt]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zl[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zv[u].zC;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z1=1;
for(int pass=0;pass<9&&qz()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zJ*.65)return false;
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
Link e=zo[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zt*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zv[u].zC)*zv[u].z1*zn*z1;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qC q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qP(q);
if(r.qi>qj){z1*=10;continue;}
if(z1>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qt],Q0=1;
bool pr;
template<class F>void QC(F c,double Qz,int Qw,double q7){
double Q2[2][qt]={};
for(int h=0;h<Qw&&qz()<q7;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qk[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q2[1-a][j];
if(q<=qk[9])continue;
int k=9;
while(k&&q>qk[k-1])qk[k]=qk[k-1],k--;
qk[k]=q;
}
double v=qk[9];
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qz;
Q2[a][i]+=(v-Q2[a][i])*.76;
}
}
memcpy(qJ,Q2,sizeof Q2);
}
void braid(qC zl,const qC& qd,int qy,double z1,double qb,bool rev,double Q6){
int m=zl.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qt],id[qt],Qd[qt],Qp[qt],Qv[qt]={};
qC zd[96];
zD suf[qt];
for(int i=0;i<m;i++){
auto& l=zd[i];
for(int u=zl[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q7=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q7;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zD a=zv[u];if(rev)swap(a.z1,a.zC);
suf[u]=suf[q7]+a;Qv[u]=Qv[q7]+1;q7=u;
}
}
static zg D[qt][qt],qH[qt][qt];
static double link[qt][qt];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zg zc=zh;
for(int i=0;i<m;i++)for(int u:zd[i]){
zc+=(suf[u].zC-suf[nx[u]].zC)*suf[nx[u]].z1;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q2[x])[y]||Qp[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zC-suf[nx[x]].zC)*suf[y].z1;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zc+=D[zd[i][0]][zd[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zo[v][u]:zo[u][v];
link[u][v]=e.qp/qm-e.zt*rho;
}
if(m>=5&&m<=25){
QC([&](int i,int j){
return (rev?q2[j][i]:q2[i][j])||Qp[i]+1>Qd[j]||Qp[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qt][qt],Z[qt][qt],P[qt][qt];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zn*n*z1;};
auto Qz=[&](int p,int q){
if((rev?succs[p]:q2[p])[q]||Qp[p]+1>Qd[q]||Qp[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qz(u,v),Qz(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qS,q7;zg qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QB[96];uint64_t key;End top,alt;};
struct Ze{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qy*n);
State first{};first.alt=nil;first.top={0,-1,n,zc};
for(int i=0;i<m;i++)first.QB[i]=zd[i][0];
vector<State> qR(1,first),zS;
int size=1;while(size<2*m*qy)size*=2;
vector<int> qx(size,-1),who(size);
vector<Ze> buf;buf.reserve(m*qy);
uint64_t QR[qt],zu=67438199;
for(int i=0;i<n;i++){zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;QR[i]=zu;}
double Zi=z1*zn;
double bias[qt];
for(int u=0;u<n;u++)bias[u]=log(Qv[u])*Q6/n;
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qR.size());s++){
const auto& p=qR[s];auto a=p.QB;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qh!=-1||Qd[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?zW[u]:pre[u]))if(Qv[a[id[v]]]>=Qv[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.q7][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.q7][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zi+bias[u]-hold,q.qS,u,q.qr+c};
uint64_t key=p.key^QR[u];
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
t=qR[b.src];t.key=b.key;t.QB[b.i]=nx[t.QB[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q7});e->qS=hist.size()-1;
}
}
qR.swap(zS);
}
for(auto e:{qR[0].top,qR[0].alt})if(e.val>-1e80){
qC qc;
for(int k=e.qS;k>=0;k=hist[k].qS)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QK(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qV(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qC qs=cover();
qC qd(n,-1),zl;
for(int u=0;u<n;++u){
if(qs[u]<0) zl.push_back(u);
else qd[qs[u]]=u;
}
if(zl.size()==1)return qa.qi<=qj;
if(zl.size()==3&&weave(zl,qd))return true;
int z5=0;
for(int u=0;u<n;u++)z5+=Hi[u]-Lo[u];
if(zl.size()>=4&&int(zl.size())<=min(96,max(24,n/6))&&z5>60*n){
int m=zl.size();
int qy=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zl,qd,z?qy:qy/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zl.size()==2){
qC zd[2];
for(int s=0;s<2;++s)
for(int u=zl[s];u>=0;u=qd[u]) zd[s].push_back(u);
Qr(zd[0],zd[1],min(zJ*.65,qz()+.25),22);
}
if(zm)return false;
qC z9(n);
for(int k=0;k<n;++k) z9[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zJ*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q0=back?zW[u]:pre[u];
for(int p:q0){
int& old=forest[u];
if(old<0||(back?z9[p]<z9[old]:z9[p]>z9[old])) old=p;
}
}
bool unique=false;
qC qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z9[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qP(qV(qc,back,0));
qP(qV(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zR(zv[x],zv[y])>0;});
qP(qV(ql,false,0));
qP(qV(ql,true,0));
return false;
}
bool Qo=false;
qC matching(double qm,double z1,double noise,double qb,const vector<qC>& pieces={}){
const bool q1=!pieces.empty();
int m=q1?int(pieces.size()):n+1;
auto expand=[&](const qC& qd){
qC qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q1) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q1){
Link e=zo[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zt-e.qp/qm;
continue;
}
double w=rho*zo[u][v].zt-zo[u][v].qp/qm;
if(u<n&&v<n){
if(q2[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z1*max(0LL,-zR(zv[u],zv[v]))*zn;
}
qr(u,v)=w+noise*z4()/n;
}
vector<int> zV(m,-1),qd(m,-1),qS(m);
vector<double> zi(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QJ,double zs=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QJ,zG=-1;
double QM=0;
while (u!=-1){
double zc=u==QJ?0:QM-qr(u,qd[u])+zi[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zc+qr(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qS[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zV[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zs+1e-12)return false;
QM=qD[v];
done[v]=1;
zG=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qD[j]-QM;
while (zG>=0){
u=qS[zG];
zV[zG]=u;
swap(qd[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qb)return{};
if(!augment(row))return{};
}
if(zm&&z1==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q1) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zo[qc[i-1]][qc[i]];
internal+=rho*e.zt-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Zd=[&](auto&& dfs,int Qy)->void{
if(qz()>=qb||Qy>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q5=log(qm)-1.+Q/qm-sum-z7.qi*zn;
if(Q5<=qa.q9()+1e-12)return;
vector<int> cycle;
bitset<qt> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> QA;
for(int u=i;!Qj[u];u=qd[u]){
Qj.set(u);
++size;
if(!locked[qd[u]]) QA.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q5);
qP(expand(qd));
return;
}
if(QA.empty())return;
if(cycle.empty()||QA.size()<cycle.size()) cycle=move(QA);
}
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zi;
int QQ=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zs=qr(u,v)-zi[v]+Q5-qa.q9();
if(augment(u,zs)) dfs(dfs,Qy+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zi=oldPotential;
locked[v]=1;
++QQ;
}
for(int k=0;k<QQ;++k) locked[qd[cycle[k]]]=0;
};
Zd(Zd,0);
if(complete&&!q1&&leafBound<=qa.q9()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z8(m,-1);
int zj=0;
for(int i=0;i<m;++i) if(z8[i]<0){
for(int j=i;z8[j]<0;j=qd[j]) z8[j]=zj;
++zj;
}
priority_queue<Join> Q7;
auto qN=[&](int u,int v){
if(z8[u]==z8[v])return;
int x=qd[u],y=qd[v];
Q7.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zj>1){
if(qz()>=qb||Q7.empty())return{};
auto [loss,u,v,x,y]=Q7.top();
Q7.pop();
if(z8[u]==z8[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z8[v];
for(int& id:z8) if(id==old) id=z8[u];
swap(qd[u],qd[v]);
--zj;
for(int i=0;i<m;++i){ qN(u,i);qN(v,i); }
}
return expand(qd);
}
void zK(double qb){
if(n<12)return;
vector<double> z9(n);
qC cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zq(min(n,120)));
int center=zq(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zo[u][v].qp/qm-rho*zo[u][v].zt);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z4();
switch (iter%4){
case 0: z+=3.*zQ(u,v);break;
case 1: z-=2.*max({zQ(u,pivot),zQ(pivot,u),zQ(v,pivot),zQ(pivot,v)});break;
case 2: z+=zQ(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z9[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z9[a]<z9[b];});
bitset<qt> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qC> QS(1);
for(int i=0;i<n;++i){
if(split[i]) QS.emplace_back();
QS.back().push_back(ans[i]);
}
QS.push_back({n});
qP(matching(qm,0.,0.,min(qb,qz()+.014),QS));
}
}
struct Node{
zg zC,zZ;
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
return qa.qi<=qj&&upperLog<=qa.q9()+1e-11;
}
void zf(vector<Node>& qY,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QP=[&](const qC& zy,zg=INF){
if(qM) qP(qC(zy.rbegin(),zy.rend()));
else qP(zy);
};
int end=qY.size()-1;
qY[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qE=qY[i];
int qP=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(qY[x.to].zZ==INF)continue;
x.qH+=qY[x.to].zZ;
qE.zZ=min(qE.zZ,x.qH);
qe[qP++]=x;
}
qE.end=qP;
for(int j=qE.begin;j<qE.end;++j) qe[j].qH-=qE.zZ;
}
if(qY[0].zZ>=INF)return;
const zg Ql=qj-zh-qY[0].zZ;
qC qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QP(qc,qj-Ql);
if(Ql<0)return;
vector<zg> QH(qY.size(),INF);
QH[0]=0;
int z6=0;
for(int i=0;i<end;++i){
auto& qE=qY[i];
int begin=qE.begin;
qE.begin=z6;
if(QH[i]<=Ql) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zg qr=QH[i]+x.qH;
if(qr>Ql)continue;
QH[x.to]=min(QH[x.to],qr);
qe[z6++]=x;
}
qE.end=z6;
}
qe.resize(z6);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zF=[&](int u,int v){
if(qM) swap(u,v);
return zo[u][v].qp/qm-rho*zo[u][v].zt;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qE=qY[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=qY[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zF(x.u,qe[p].u));
x.value=qk-lambda*zn*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zP=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qE=qY[i];
int Qn=qE.begin;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>qk){qk=d;Qn=p;}
}
const auto& x=qe[Qn];
zP+=x.qH;
qp+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Ql;
qc.clear();
int q7=n;
for(int i=0;i!=end;){
const Node& qE=qY[i];
int Qn=-1;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zF(q7,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Qn=p;
}
}
auto& x=qe[Qn];
qc.push_back(x.u);
left-=x.qH;
q7=x.u;
i=x.to;
}
QP(qc,qj-left);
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
if(lambda<=1||qz()>=qb||Ql==0||qm<=1)return;
const double qZ=log(qm)-1.+Q/qm-(qj-Ql)*zn;
double zG=qa.q9()-qZ;
struct Label{ double zF; zg money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qS,zg cash,double qK)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qK>zG+1e-12){
QP(qc);
zG=qa.q9()-qZ;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=qY[qE].begin;p<qY[qE].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zF(qS,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zn<=zG+1e-12)continue;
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
const Edge& x=qe[p];
zg rest=cash-x.qH;
double zH=qK+zF(qS,x.u)-x.qH*zn;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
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
explore(explore,0,n,Ql,0.);
}
void QD(double qb){
using Set=bitset<qt>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qy=0;
for(int u=0;u<n;++u) qy+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qy);
}
if(peak>32&&n>20){
qC qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z6; uint64_t key; };
uint64_t hashes[qt];
uint64_t zu=913187;
for(int u=0;u<n;++u){
zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;
hashes[u]=zu;
}
vector<Prefix> qR(1),zS;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qx(65536,-1);
int zc=0;
for(int k=0;k<n;++k){
qC qL;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QW=qY.size();
for(const auto& p:qR){
if((zc&255)==0&&(qz()>qb||qe.size()>680000||qY.size()>240000))return;
qY[zc].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z6[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z6[u]||(q2[u]&~p.z6).any())continue;
if(++branches>30)return;
Set add=p.z6;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qx[h]==k&&zS[table[h]].z6!=add) h=(h+1)&65535;
if(qx[h]!=k){
if(zS.size()>=25000)return;
qx[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
qY.push_back({qY[zc].zC+zv[u].zC,INF,0,0});
}
qe.push_back({u,QW+table[h],qY[zc].zC*zv[u].z1,0});
}
qY[zc].end=int(qe.size());
++zc;
}
if(zS.empty())return;
qR.swap(zS);
}
if(qz()<qb&&qR.size()==1) zf(qY,qe,qb,false,true);
}
struct zO{
int Q4,Q9,QO,end;
};
struct zM{
qC qG;
int zB[qt];
zD ze[qt];
Sol value;
double qw=0;
zg Ql;
explicit zM(qC zy):qG(move(zy)),value(eval(qG)),Ql(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zB[u]=k;
ze[k+1]=ze[k]+zv[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Zb(zO m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:zW[u]) if(zB[v]>=b&&zB[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zB[v]>=b&&zB[v]<c)return false;
}
int QT=(d-c)-(b-a);
if(QT>0){
for(int k=b;k<c;++k) if(k+QT>Hi[qG[k]])return false;
} else if(QT<0){
for(int k=b;k<c;++k) if(k+QT<Lo[qG[k]])return false;
}
return true;
}
double test(zO m,double qn,Sol& qX,bool QL=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zg Qg=0;
if(!zm){
zD left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qg=zR(left,middle+right)+zR(middle,right);
}
zg qi=value.qi+Qg;
if(qi>Ql)return qn;
int QB=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zx=zo[QB][u]+zo[y][tail]-zo[QB][x]-zo[v][tail];
if(b==c) zx=zx+zo[v][x]-zo[y][u];
else{
int f=qG[b],l=qG[c-1];
zx=zx+zo[v][f]+zo[l][x]-zo[y][f]-zo[l][u];
}
double charge=Qg*zn+rho*zx.zt;
if(qi>qj||value.qi>qj)
charge+=qw*zn*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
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
if(deltaScore<=qn||(!QL&&!Zb(m)))return qn;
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
if(value.beats(qa)||value.qi<z7.qi) qP(qG);
}
void z0(double qb,int sweeps){
Ql=max(qj,value.qi);
qw=value.qi>qj?1e9:0;
qC anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zq(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qb)return;
double qn=1e-13;
Sol qX;
zO qk{};
auto consider=[&](zO m){
Sol zH;
double d=test(m,qn,zH);
if(d>qn){
qn=d;
qk=m;
qX=zH;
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
Ql=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qt],inE[qt];
void QU(){
int z5=0;for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
pr=z5>=70*n&&n>50&&qz()<1.14;
if(pr&&!zm&&qj>=z7.qi&&qj-z7.qi<=qj/82)
Q0=clamp(.047*qj/(qj-z7.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zR(zv[i],zv[j])>0;});
int loc[qt];
zD cum[qt];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zv[s[i]];}
static float ql[qt][qt];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zo[i][j].zt-zo[i][j].qp/qm;
if(!zm){
zD p=zv[i]+zv[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zR(zv[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zR(zv[s[a]],cum[l]-cum[a+1])+zR(cum[b]-cum[l],zv[s[b]]);
if(loc[i]>loc[j])d+=zR(zv[j],zv[i]);
z+=d*zn*.95*Q0;
}
ql[i][j]=z;
}
if(pr){
QC([&](int i,int j){
return q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any()?0.:-double(ql[i][j]);},zm?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any())continue;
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
int i=zq(n),j=0;
unsigned kind=zq(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z9=min(zq(wanted.size()),zq(wanted.size()));
j=qc.zB[wanted[z9]];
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
int qB=min(n,kind<11?13:49);
j=i+zq(2*qB+1)-qB;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z5=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zq(min(z5/2,8));
int right=zq(2)?left:1+zq(min(z5-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zq(min(z5-1,12));
int k=zq(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QY(zM& r,double temp){
int i=zq(n);
int len=1;
if(zq(3)) len+=zq(min(n-i,zq(3)?4:14));
int e=i+len;
const qC& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zB[p]<i) lo=max(lo,r.zB[p]+1);
for(int s:zW[u]) if(r.zB[s]>=e) hi=min(hi,r.zB[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zQ=[&](int a,int b){
return zo[a][b].qp*slope-zo[a][b].zt*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zD load=r.ze[e]-r.ze[i];
double q8[qt];
zg spare=r.Ql-r.value.qi;
q8[i]=insert(r.at(i-1),r.at(e));
double qk=q8[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qr=zR(r.ze[i]-r.ze[j],load);
q8[j]=qr<=spare?insert(r.at(j-1),u)-qr*zn:-1e80;
qk=max(qk,q8[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qr=zR(load,r.ze[j+len]-r.ze[e]);
q8[j]=qr<=spare?insert(u,r.at(j+len))-qr*zn:-1e80;
qk=max(qk,q8[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q8[j]+9*temp>qk) sum+=exp((q8[j]-qk)/temp);
q8[j]=sum;
}
int j=lower_bound(q8+lo,q8+hi+1,z4()*sum)-q8;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zE(qC a,qC b,bool qg,double qb){
if(a==b||qz()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qt],ib[qt];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qR(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qt]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int qZ=qY.size();
qd.clear();
for(auto Za:qR){
int x=Za.x,y=Za.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zB=qg?n-1-k:k;
if(zB<Lo[u]||zB>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zD q3=zv[u];
if(qg) swap(q3.zC,q3.z1);
if(index[i]<qZ){
index[i]=int(qY.size());
qY.push_back({qY[at].zC+q3.zC,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zC*q3.z1,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qd.empty())return;
qR.swap(qd);
}
zf(qY,qe,qb,qg);
}
void bridge(zM& r,double temp){
int k=zq(n),u=r.qG[k];
bool qg=zq(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zq(adj.size()),zq(adj.size()))],j=r.zB[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO qk{};
Sol pick;
double zJ=temp*log(z4());
auto qN=[&](zO m){
Sol val;
double d=r.test(m,zJ,val);
if(d>zJ){zJ=d;qk=m;pick=val;}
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
void Zf(zM& qU,double qb,int qo){
double begin=qz();
if(qb<=begin)return;
bool qW=!zm&&z7.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zm&&qh) heat*=.48;
if(!zm&&qh&&!qo) heat=.094/n;
if(!qW&&!zm&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qU.qG;
qU.Ql=qW&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zm?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qW){
qC qa=ans;
zE(qa,qU.qG,qo&1,min(qb,qz()+.006));
zE(checkpoint,qU.qG,!(qo&1),min(qb,qz()+.006));
checkpoint=qU.qG;
nextJoin+=.16;
}
qU.qw=5+200*t*t*t;
if(t>.83&&qU.value.qi>qj) qU=zM(ans);
if(t>.83) qU.Ql=qj;
if(!qW&&!zm){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QY(qU,temp*.92);
}
for(int q3=0,zA=qW||zm?1024:448;q3<zA;++q3){
zO move=propose(qU);
if(!move.end)continue;
Sol qX;
double zs=temp*log(z4());
if(qU.test(move,zs,qX)>zs) qU.apply(move,qX);
}
}
}
qC Qq(qC ref,int qB,int qy,bool qM,double z1,
double bias,double qb,bool zU=false){
using zL=uint64_t;
if(qz()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qt],rel[qt],Qd[qt];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qM?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qB,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zo[v][u]:zo[u][v];
return n*(e.qp/qm-rho*e.zt);
};
double row[qt]={},col[qt]={};
for(int q3=0;q3<4&&bias>0;++q3){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qB-1);
int right=a==n?n:min(n,loc[a]+2*qB+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q3&1)?b:a,v=(q3&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qM?q2[v][u]:q2[u][v]))continue;
double z=worth(u,v)-((q3&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q3&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q1((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q1[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zj{int u,zb;};
struct End{double qK;int u,zb;};
struct Group{zL qA;End qk,qu;};
vector<Zj> history;
history.reserve(2*qy*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zL(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qy*(4*qB+8)) size*=2;
vector<int> Q3(size,-1),qx(size,-1);
vector<zL> keys(size);
qd.reserve(qy*(qB+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,za;};
vector<Proposal> list;
vector<int> zX;
int Qe=0;
if(zU){
qY.reserve(n*qy+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qy*4));
list.reserve(qy*(qB+2));
zX.resize(qy*(qB+2)+1);
}
const double Zi=(qM?-1.:1.)*n*z1*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zL need[64]={},zk[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zk[max(0,Qd[u]-k)]|=zL(1)<<p;
for(int a:(qM?zW[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zk[d]|=zk[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zL z3=full&~g.qA;
zL qv=z3&released;
if(!(g.qA&1)) qv&=1;
for(int d=0;d<qB&&qv;++d){
zL Qm=z3&zk[d];
if(__builtin_popcountll(Qm)>=d+1){qv&=Qm;break;}
}
if(!qv)continue;
const double* a=&q1[g.qk.u*(n+1)];
const double* b=&q1[g.qu.u*(n+1)];
zD crossed;
while (qv){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zL bit=zL(1)<<p;
z3^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qA)){
double s=g.qk.qK+a[u],t=g.qu.qK+b[u];
double value=max(s,t)-Zi*zR(crossed,zv[u]);
if(k==n-1) value+=q1[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zb:g.qu.zb};
zL za=(g.qA|bit)>>1;
int h=int((za*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&qd[Q3[h]].qA!=za) h=(h+1)&(size-1);
if(qx[h]!=k){
qx[h]=k;
keys[h]=za;
Q3[h]=int(qd.size());
qd.push_back({za,end,empty});
} else{
auto& e=qd[Q3[h]];
if(end.qK>e.qk.qK){e.qu=e.qk;e.qk=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zU) list.push_back({Qe+int(&g-qF.data()),u,Q3[h]});
}
}
crossed=crossed+zv[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qy){
nth_element(qd.begin(),qd.begin()+qy,qd.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zU){
zL Qf=(zL(1)<<qB)-1;
for(int i=qy;i<int(qd.size());++i) if(qd[i].qA==Qf){
swap(qd[i],qd[qy-1]);
break;
}
}
qd.resize(qy);
}
if(zU){
int qZ=qY.size();
qY.resize(qZ+qd.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qx[h]!=k)return{};
zX[Q3[h]]=qZ+i;
}
int it=0;
for(int j=Qe;j<qZ;++j){
Node& qE=qY[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.za];
if(to<0)continue;
int u=x.u;
zD q3=zv[u];
if(qM) swap(q3.zC,q3.z1);
qY[to].zC=qE.zC+q3.zC;
qe.push_back({u,to,qE.zC*q3.z1,0});
}
qE.end=qe.size();
}
Qe=qZ;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zb});
e.zb=int(history.size())-1;
};
save(g.qk);
if(g.qu.qK>-1e75) save(g.qu);
}
qF.swap(qd);
}
qC qc;
for(int i=qF[0].qk.zb;i>=0;i=history[i].zb) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qP(qc);
if(zU&&qz()<qb) zf(qY,qe,qb,qM);
return qc;
}
void bandSearch(qC zc,int w,double qb){
if(qz()>=qb||zc.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qt],qI[qt];
for(int k=0;k<n;++k) where[zc[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zc[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qI[j-left]=qA;
}
int nextLayer=qY.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zc[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zg zC=qY[id].zC;
unsigned q0=(qA&1)?qv&~qA:qv&1;
for(;q0;q0&=q0-1){
int j=__builtin_ctz(q0);
if(qI[j]&~qA)continue;
int u=zc[left+j],za=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(za)>>w)>(w==7?2:1))continue;
if(lookup[za]<nextLayer){
lookup[za]=qY.size();
qY.push_back({zC+zv[u].zC,INF,0,0});
qd.push_back(za);
}
qe.push_back({u,lookup[za],zC*zv[u].z1,0});
}
qY[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zf(qY,qe,qb);
}
void remix(const qC& qc,double qb,int Qw){
qC zd[2];
int run=1+zq(6),QV=0;
for(int u:qc){
if(!zq(run)) QV^=1;
zd[QV].push_back(u);
}
Qr(zd[0],zd[1],qb,Qw);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qY=back?pre:zW;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zq(i+1)]);
}
qC qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qi>qj) qP(qV(qc,back,0));
}
for(int it=0;qa.qi>qj&&qz()<qb;++it){
if(!q5.empty()){
zM work(q5);
work.z0(min(qb,qz()+.08),12);
if(qa.qi>qj) bandSearch(q5,4,qb);
if(qa.qi>qj&&qz()<qb)
Qq(q5,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q5,qb,0);
}
if(qa.qi<=qj)return;
qC qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q0=back?zW[u]:pre[u];
if(!q0.empty()) qs[u]=q0[zq(q0.size())];
}
qC qc=contract(qs,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qC qX=qV(qc,dir,0);
qP(qX);
if(qa.qi<=qj)return;
if(!qX.empty()&&qz()<qb){
zM repair(qX);
repair.z0(min(qb,qz()+.04),8);
}
}
}
}
qC bundles(const qC& Qf,double jitter,bool inverse){
struct Block{
qC qc;
int rel,Qd;
double center;
bitset<qt> in,qS,qd;
};
vector<Block> q6(n);
int zV[qt],Qs[qt];
for(int k=0;k<n;++k){
int u=Qf[k];
zV[u]=u;
Qs[u]=k;
auto& b=q6[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qS=q2[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qu=[&](int u,int v){
return n*(zo[u][v].qp/max(1.,Q+88000.*(n-1))-zo[u][v].zt*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qK=Qu(u,v);
double row=out[0]==v&&out.size()>1?Qu(u,out[1]):Qu(u,out[0]);
double col=in[0]==u&&in.size()>1?Qu(in[1],v):Qu(in[0],v);
double zx=qK-.5*(row+col);
double zI=zx+.27*qK+jitter*(z4()-.5);
zI-=.12*abs(Qs[u]-Qs[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q6[a];auto& y=q6[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto zW=(x.qd|y.qd)&~all;
if((pre&zW).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(zW.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qS=pre;x.qd=zW;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q6[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qC hint;
for(auto [t,a]:sorted){
auto& qc=q6[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qV(hint,inverse,0);
}
void Zl(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qt][qt];
static int qx=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qt]={},in[qt]={};
auto w=[&](int u,int v){
Link z=zo[u][v];return z.qp*denom-z.zt*rho;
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
int z5=0; for(int i=0;i<n;i++)z5+=Hi[i]-Lo[i];
bool narrow=z5<n*100;
double qm=heat/n;
int Qj[qt]={},Zh=0;
qC qF=ans;
double qS=qa.q9();
static float qr[qt][qt];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qt][qt];
vector<pair<int,int>> touched;
auto zA=[&](const qC& a){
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
int zY=0,q4=6;
zM zN(ans);
double QE=0;
int zz[qt],Qt[qt],QI=0;
for(int k=0;k<=n;k++){
int a=zN.at(k-1);zz[a]=zN.at(k);Qt[a]=k;
}
qC fans[qt],Zc[qt];
for(int i=0;i<n;i++){
for(int q=0;q<min(5,int(outE[i].size()));q++)fans[outE[i][q]].push_back(i);
for(int q=0;q<min(5,int(inE[i].size()));q++)Zc[inE[i][q]].push_back(i);
}
using Signal=tuple<double,int,int,int>;
priority_queue<Signal> events;
int version[qt]={};
bool refresh=false;
auto watch=[&](){
QI++;
if(events.size()>4900)events={};
int QN[qt]={};double quality[qt]={};
auto emit=[&](int k,double Zk){
if(k<0||k>n)return;
int a=zN.at(k-1),b=zN.at(k);
double value=n*loss(a,b)+Zk;
if(!QN[a]||quality[a]<value)quality[a]=value;
QN[a]=1;
};
for(int k=0;k<=n;k++){
int u=zN.at(k-1),v=zN.at(k),r=zz[u];
if(v!=r){
emit(k,.048);emit(k-1,.015);emit(k+1,.015);
for(int j:Zc[u])emit(zN.zB[j],.021);
for(int j:fans[v])emit(zN.zB[j]+1,.019);
for(int j:fans[r])emit(zN.zB[j]+1,.013);
}else if(u<n&&abs(k-Qt[u])>=4&&
(min(k-1-Lo[u],Hi[u]-k+1)<5||!zW[u].empty()||!pre[u].empty()))emit(k,.027);
zz[u]=v;Qt[u]=k;
}
for(int a=0;a<=n;a++)if(QN[a]){
version[a]=QI;
events.emplace(quality[a]+.008*QI+.047*z4(),a,zz[a],QI);
}
};
while(qz()<stop){
double rent=0;
if(Q0>1){
qS=zN.value.q9()-QE;
rent=(Q0-1)*zn*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zM r=zN;
double z2=QE,Qb=0;
qC branch;
double zT=-1e90;
double zw=qa.q9();
++tries;++qx;
int op=0;
double ticket=z4()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qy=4+zq(q4);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zq(2);
double zr=qm*(.3+z4())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zq(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zB[list[zq(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qy);
cut=zq(n+1-l);
if(zq(2))cut+=l;
}
for(int z=op==1?2+zq(14):0;z>0;--z){
int k=1+zq(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
if(refresh){watch();refresh=false;}
if(tries%8<3)while(!events.empty()){
auto [x,a,b,t]=events.top();events.pop();
if(t!=version[a]||zz[a]!=b||QI-t>34)continue;
cut=b==n?n:zN.zB[b];break;
}
r.Ql=qj+qj/800;
r.qw=3;
if(Q0>1||(!narrow&&zq(8))){
struct Ze{
zM r;
int Qm;
double qw;
};
struct Pick{
zO m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Ze> qR,QF;
qR.reserve(10);QF.reserve(10);
qR.push_back({zN,cut,QE});
double QZ=.81+.14*z4();
int Qk=4+zq(4);
static int Qc[qt][qt];
for(int z=0;z<min(Qy,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qn=qS-.24/n;
for(int j=0;j<int(qR.size());j++){
auto& qE=qR[j];auto& p=qE.r;
int k=qE.Qm;
Qc[p.at(k-1)][p.at(k)]=qx;
double zc=p.value.q9()-qE.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qx)return;
zg Qg=mode==0?0:zR(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qi+Qg>qj)return;
double q=zc+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qg*zn;
double val=q+QZ*loss(u,v)-rent*(p.value.qi+Qg-zN.value.qi);
if(val+.3*zr<=qn)return;
val+=.3*zr*z4();
if(val<=qn)return;
int zB=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zB=r;break;}
if(zB<num&&val<=top[zB].qK)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Zb(mv))return;
tsol={p.value.qi+Qg,p.value.qe+zo[l][y]+zo[m][t]+zo[h][x]-zo[l][x]-zo[m][y]-zo[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qw+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zB==num)num=min(num+1,Qk);
while(zB&&top[zB-1].qK<val){top[zB]=top[zB-1];zB--;}
top[zB]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qn=top[num-1].qK;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qt> F,G;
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
add(p.zB[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
add(1+p.zB[v],false);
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
int i=p.zB[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
int i=p.zB[u]+1;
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
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QF.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QF.push_back({qR[p.who].r,p.qd,p.tax});
auto& row=QF.back().r;
row.apply(p.m,p.v);
double qK=p.v.q9()-p.tax-rent*(p.v.qi-zN.value.qi);
if(qK>max(zT,qS-.16/n)){zT=qK;branch=row.qG;Qb=p.tax;}
}
if(qa.q9()>zw+1e-12)break;
qR.swap(QF);
}
}else
for(int t=0;t<Qy&&qz()<stop;t++){
zO qk{};
Sol qX;
double high=-1e9,zs=-(t?.62:.48)/n;
int qd=-1;
double zb=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zO QX{};
double bias=.019/n;
auto qN=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qx||ban[y][q]==qx)return;
double zx=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zx+=qr[z][x]-qr[y][u];
else zx+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zD X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zR(X,Y+Z)+zR(Y,Z);
zg qi=r.value.qi+dc;
if(qi>r.Ql)return;
double qp=zx-zn*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zs)return;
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
double ql=qp+min(floorGap,weak)*credit+zr*z4();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zb){
third=qu;qu=zb;zb=ql;QX=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zq(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zh)return;
Qj[i]=Zh;zb=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QB=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QB]){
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
double merit=zb+min(bias,.23*(zb-qu+(close?0:zb-third)));
if(merit>high){
high=merit;qk=QX;qX=ins;qd=send;
zs=max(zs,high-bias-floorGap*credit-zr);
}
}
};
++Zh;
int rad=narrow?17:close?7:zq(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zB[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zB[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q4,qk.Q9,qk.QO,qk.end})ban[r.at(k-1)][r.at(k)]=qx;
auto [a,b,c,d]=qk;
auto qw=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z2-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qk,qX);
z2+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.q9()>zw+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.q9()-z2>zT&&r.value.q9()-z2>qS-.175/n){
zT=r.value.q9()-z2;Qb=z2;branch=r.qG;
}
if(r.value.q9()<zw-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zE(ans,r.qG,zq(2),stop);
bool win=qa.q9()>zw+1e-12;
if(win){zY=0;q4=max(6,q4-2);}
else if(++zY%84==0)q4=min(19,q4+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zT>qS?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qF=ans;zN=zM(ans);refresh=true;QE=zA(ans);qS=qa.q9()-QE;
}else if(zT+Qb>zw-.86/n&&zT>qS+drift*log(z4())){
qF=move(branch);qS=zT;QE=Qb;zN=zM(qF);refresh=true;
}
if(zY&&zY%21==0){
for(int z=0;z<1+q4/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zq(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QE=zA(qF);qS=zN.value.q9()-QE;
}
}
reset();
}
void search(){
if(QK()){Qo=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qz()+.75,zJ*.35));
if(!qh) QD(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zm))qf=min(qf,qz()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qz()>=qf)return;
QU();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zm){
for(int t=0;t<3&&!Qo&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qP(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qo)return;
zM Zg(ans);
Zg.z0(min(qf,qz()+.14),16);
if(zm&&qh) zK(min(qf,qz()+.65));
int z5=0;
for(int u=0;u<n;++u) z5+=Hi[u]-Lo[u];
bool zT=!qh&&z5<75*n;
qC Qi=q5;
if(!qh&&z7.qi<qj-qj/200){
for(int q3=0;q3<4&&qz()<qf*.13;++q3){
qC qc=bundles(q3<2?q5:ans,.02+q3*.019,q3%2);
if(eval(qc).qi>qj)continue;
zM zu(qc);
qP(qc);
zu.z0(min(qf,qz()+.023),5);
zE(ans,zu.qG,q3%2,min(qf,qz()+.012));
}
}
double Q1=qa.q9();
int zY=0;
for(int qo=0;qz()<qf;++qo){
if(qa.q9()>Q1+1e-8){Q1=qa.q9();zY=0;}
else ++zY;
if(zY>=5&&qz()>.94&&(n<=68||z5<=9*n))break;
bool qW=!zm&&z7.qi>=qj-qj/200;
if(zT&&!qW&&qz()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qk=min(qo%3==0?620:470,148000/n);
qC zu=Qq(ans,w,Qk,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zu).qi<=qj){
zM tune(zu);
tune.z0(min(qf,qz()+.03),5);
}
}
if(!qh&&qz()<qf){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qW?.25:.12)));
}
if(qW&&!qh&&qz()<qf){
int qB=qo%3==0?14:qo%3==1?21:10;
int qy=min(520,106000/n);
Qq(qo%3==0?q5:ans,qB,qy,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zm&&qh&&qo) zK(min(qf,qz()+.15));
qC old=ans;
qC qc=ans;
if(qo%4==2&&(qW||qh||qo>4)){
qC qu=(!qW&&!qh)?
bundles(q5,.1,zq(2)):qV(q5,zq(2),.6+z4()*2.);
Sol v=eval(qu);
if(v.qi<=qj){
qP(qu);
qc=move(qu);
} else if(qW) qc=q5;
}
if(qo&&qh&&qo%3==1){
qC qu=matching(max(1,Q+qa.qe.qp),zm?0.:5.,.02*z4(),min(qf,qz()+.12));
if(eval(qu).qi<=qj){
qP(qu);
qc=move(qu);
}
}
zM work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qh) slice*=.45;
if(zT&&!qW) slice*=.68;
double reserve=qh?0.:.10;
Zf(work,min(qf-reserve,qz()+slice),qo);
if(!qh&&qz()<qf){
double qb=min(qf,qz()+.050);
zE(ans,work.qG,qo&1,qb);
zE(ans,Qi,!(qo&1),qb);
zE(ans,old,qo&1,qb);
Qi=work.qG;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.z0(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qi<=qj)Zl(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
