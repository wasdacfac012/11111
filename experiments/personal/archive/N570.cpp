#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qz = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q2 = Clock::now();
double zK = 4.30;
double qy(){ return chrono::duration<double>(Clock::now()-Q2).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zl(int count){ return (uint64_t(rng())*count)>>32; }
double z9(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t qZ=0,size=0;
int qc(){
if(qZ==size){
size=fread(buffer,1,sizeof buffer,stdin);
qZ=0;
if(!size)return -1;
}
return buffer[qZ++];
}
zg qT(bool QO=false){
int c=qc();
while (c>=0&&c<=' ') c=qc();
zg value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qc();
}
if(!QO)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qc(); c>='0'&&c<='9'; c=qc(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zq;
struct Link{
int qp=0,zt=0;
Link operator+(Link b) const{ return{qp+b.qp,zt+b.zt}; }
Link operator-(Link b) const{ return{qp-b.qp,zt-b.zt}; }
};
struct zE{
zg zD=0,z0=0;
zE operator+(zE b) const{ return{zD+b.zD,z0+b.z0}; }
zE operator-(zE b) const{ return{zD-b.zD,z0-b.z0}; }
};
zg zS(zE a,zE b){ return b.zD*a.z0-a.zD*b.z0; }
int n,Q,Lo[qz],Hi[qz];
zg qj,zh;
double zo;
zE zw[qz];
Link zp[qz][qz];
qE pre[qz],z3[qz],topo;
bitset<qz> q2[qz],succs[qz];
bool qh=true,zn=true;
struct Sol{
zg qi=INF;
Link qe;
double q9() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zo - qe.zt*rho;
}
bool beats(const Sol& qt) const{
if(qi==INF)return false;
if(qi>qj||qt.qi>qj)return qi<qt.qi;
return q9()>qt.q9()+1e-13;
}
};
Sol qa,z6;
qE ans,q5;
bool readProblem(){
n=zq.qT();
if(n<1||n>=qz)return false;
zg Q6=zq.qT();
qj=zq.qT();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qT(true);
zw[i]={zq.qT(),zq.qT()};
zh+=Q6*zw[i].z0+zq.qT()*zw[i].zD;
if(zS(zw[i],zw[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qp=zq.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zt=zq.qT(true);
int m=zq.qT();
qh=(m==0);
while (m--){
int u=zq.qT()-1,v=zq.qT()-1;
z3[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qO(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qT()-1;
Hi[u]=zq.qT()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qO[u]=pre[u].size();
if(!qO[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q2[u].count()));
for(int v:z3[u]){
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
Sol eval(const qE& qd){
if(int(qd.size())!=n)return{};
Sol value{zh,{}};
zg context=0;
bitset<qz> Qk;
int q7=n;
for(int k=0;k<n;++k){
int u=qd[k];
if(u<0||u>=n||Qk[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qk[v])return{};
Qk.set(u);
value.qi+=context*zw[u].z0;
context+=zw[u].zD;
value.qe=value.qe+zp[q7][u];
q7=u;
}
return value;
}
void qP(const qE& qd){
Sol v=eval(qd);
if(v.qi<z6.qi){
z6=v;
q5=qd;
}
if(v.beats(qa)){
qa=v;
ans=qd;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qI(n),qu(n),q4(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qu[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q4[qA]=q4[qA&(qA-1)]+zw[__builtin_ctz(qA)].zD;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qu[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q4[qA]*zw[u].z0);
}
}
qE zz;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qu[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qc=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qc]+q4[qA]*zw[u].z0){
zz.push_back(u);
qA=qc;
break;
}
}
}
qP(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z5,Sol cur,int qR)->void{
if((++calls&4095)==0&&qy()>zK*.55) done=false;
if(!done)return;
if(z5==all){
if(cur.beats(qa)) qP(zz);
return;
}
for(int s=qu[zz.size()]&~z5;s;s&=s-1){
int u=__builtin_ctz(s),qc=z5|(1<<u);
zg qi=cur.qi+q4[z5]*zw[u].z0;
if(qI[u]&~z5||qi+tail[qc]>qj)continue;
zz.push_back(u);
visit(visit,qc,{qi,cur.qe+zp[qR][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qE qV(const qE& hint,bool qg,double focus){
vector<int> Qd(n),rel(n),QG(n),qO(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qd[u]=qg?n-1-Lo[u]:Hi[u];
++QG[Qd[u]];
qO[u]=(qg?z3[u]:pre[u]).size();
}
for(int i=0,zB=0;i<n;++i){
zB+=QG[i];
QG[i]=i+1-zB;
}
qE result;
int q7=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qO[u]||rel[u]>i||Qd[u]>bound)continue;
Link zR=qg?zp[u][q7]:zp[q7][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qp/qm-rho*zR.zt)+.04*z9());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qO[pick]=-1;
for(int v:(qg?pre[pick]:z3[pick])) --qO[v];
for(int j=i+1;j<Qd[pick];++j) --QG[j];
result.push_back(pick);
q7=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qs(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qw)->bool{
for(int v:(qg?pre[u]:z3[u])) if(Qc[v]!=qw){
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
qE contract(qE qs,bool qg,bool& unique){
vector<zE> size(zw,zw+n);
vector<qE> q6(n);
for(int i=0;i<n;++i) q6[i]={i};
qE qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q6[v].empty()){
zg zy=u<0?0:zS(size[u],size[v]);
if(u<0||(qg?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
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
void Qs(const qE& a,const qE& b,double zk,int Qw){
if(a.empty()||b.empty()||qy()>=zk)return;
const qE* zd[2]={&a,&b};
int QT[qz],where[qz],qI[qz]={};
int count[2]={int(a.size()),int(b.size())};
zg zD[2][qz]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zd[s])[j];
QT[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zw[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zB=(count[0]+1)*stride;
struct Step{ zg qH; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qO=0;
};
vector<Cell> grid(zB);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zC=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zd[s])[index],to=at+(s?1:stride);
if(zC<Lo[u]||zC>Hi[u]||qI[u]>zC-index||grid[to].low==INF)continue;
zg qr=zw[u].z0*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qO++]={qr,u,to};
}
for(int k=0;k<state.qO;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qx=qj-zh-grid[0].low;
qE qd;
for(int at=0;at!=zB-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qd.push_back(move.u);
at=move.to;
}
qP(qd);
if(Qx<0)return;
vector<array<double,2>> value(zB);
double zJ=1,low=1,high=0;
for(int it=0;it<Qw&&qy()<zk;++it){
double qm=max(1,Q+qa.qe.qp);
auto zR=[&](int u,int v){ return zp[u][v].qp/qm-zp[u][v].zt*rho; };
for(int at=zB-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qO;++k){
const Step& x=cell.move[k];
const auto& za=grid[x.to];
double future=za.qO ? -1e100:0.;
for(int h=0;h<za.qO;++h)
future=max(future,zR(x.u,za.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qH*zo;
}
}
int q7=n;
zg qL=Qx;
qd.clear();
bool constrained=false;
for(int at=0;at!=zB-1;){
auto& cell=grid[at];
int k=0;
if(cell.qO==2){
k=value[at][1]+zR(q7,cell.move[1].u)>value[at][0]+zR(q7,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
q7=x.u;
qd.push_back(q7);
at=x.to;
}
qP(qd);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qe.qp==qm)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zm,const qE& qc){
int a[3][qz],l[3]={},id[qz],at[qz],need[qz][3]={};
zg sum[3][qz]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zm[j];u>=0;u=qc[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z0=1;
for(int pass=0;pass<9&&qy()<zK*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qy()>zK*.65)return false;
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
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zt*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zw[u].zD)*zw[u].z0*zo*z0;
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
if(r.qi>qj){z0*=10;continue;}
if(z0>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qz],QY=1;
bool pr;
template<class F>void QC(F c,double Qz,int Qw,double q7){
double Q0[2][qz]={};
for(int h=0;h<Qw&&qy()<q7;h++){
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
memcpy(qJ,Q0,sizeof Q0);
}
void braid(qE zm,const qE& qc,int qx,double z0,double qb,bool rev,double Q4){
int m=zm.size();
if(m<2||m>96||qy()>=qb)return;
int nx[qz],id[qz],Qd[qz],Qq[qz],Qv[qz]={};
qE zd[96];
zE suf[qz];
for(int i=0;i<m;i++){
auto& l=zd[i];
for(int u=zm[i];u>=0;u=qc[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q7=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q7;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qq[u]=rev?n-1-Hi[u]:Lo[u];
zE a=zw[u];if(rev)swap(a.z0,a.zD);
suf[u]=suf[q7]+a;Qv[u]=Qv[q7]+1;q7=u;
}
}
static zg D[qz][qz],qH[qz][qz];
static double link[qz][qz];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zg zc=zh;
for(int i=0;i<m;i++)for(int u:zd[i]){
zc+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].z0;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q2[x])[y]||Qq[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].z0;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zc+=D[zd[i][0]][zd[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qp/qm-e.zt*rho;
}
if(m>=5&&m<=25){
QC([&](int i,int j){
return (rev?q2[j][i]:q2[i][j])||Qq[i]+1>Qd[j]||Qq[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qz][qz],Z[qz][qz],P[qz][qz];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zo*n*z0;};
auto Qz=[&](int p,int q){
if((rev?succs[p]:q2[p])[q]||Qq[p]+1>Qd[q]||Qq[q]>Qd[p]+1)return -1e7;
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
struct End{double val;int qR,q7;zg qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QB[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qR,u;};
vector<Record> hist;hist.reserve(2*qx*n);
State first{};first.alt=nil;first.top={0,-1,n,zc};
for(int i=0;i<m;i++)first.QB[i]=zd[i][0];
vector<State> qS(1,first),zT;
int size=1;while(size<2*m*qx)size*=2;
vector<int> qw(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qx);
uint64_t QP[qz],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QP[i]=zv;}
double Zf=z0*zo;
double bias[qz];
for(int u=0;u<n;u++)bias[u]=log(Qv[u])*Q4/n;
for(int k=0;k<n;k++){
if(qy()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.QB;
int Qi=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qi!=-1||Qd[a[i]]<k){Qi=-2;break;}
Qi=i;
}
if(Qi==-2)continue;
for(int i=Qi<0?0:Qi;i<(Qi<0?m:Qi+1);i++){
int u=a[i];if(u==n||Qq[u]>k)continue;
bool ok=true;
for(int v:(rev?z3[u]:pre[u]))if(Qv[a[id[v]]]>=Qv[v]){ok=false;break;}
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
End e{max(x,y)-c*Zf+bias[u]-hold,q.qR,u,q.qr+c};
uint64_t key=p.key^QP[u];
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
zT.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zT[j];
t=qS[b.src];t.key=b.key;t.QB[b.i]=nx[t.QB[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qR,e->q7});e->qR=hist.size()-1;
}
}
qS.swap(zT);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qE qd;
for(int k=e.qR;k>=0;k=hist[k].qR)qd.push_back(hist[k].u);
if(!rev)reverse(qd.begin(),qd.end());
qP(qd);
}
}
bool QJ(){
qE ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qV(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qE qs=cover();
qE qc(n,-1),zm;
for(int u=0;u<n;++u){
if(qs[u]<0) zm.push_back(u);
else qc[qs[u]]=u;
}
if(zm.size()==1)return qa.qi<=qj;
if(zm.size()==3&&weave(zm,qc))return true;
int z4=0;
for(int u=0;u<n;u++)z4+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z4>60*n){
int m=zm.size();
int qx=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qy()<1.6;z++){
braid(zm,qc,z?qx:qx/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qE zd[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qc[u]) zd[s].push_back(u);
Qs(zd[0],zd[1],min(zK*.65,qy()+.25),22);
}
if(zn)return false;
qE z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qy()<zK*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q0=back?z3[u]:pre[u];
for(int p:q0){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qE qd=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qd[i]]=i;
Sol v=eval(qd);
qP(qd);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qP(qV(qd,back,0));
qP(qV(qd,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zS(zw[x],zw[y])>0;});
qP(qV(ql,false,0));
qP(qV(ql,true,0));
return false;
}
bool Qp=false;
qE matching(double qm,double z0,double noise,double qb,const vector<qE>& pieces={}){
const bool q1=!pieces.empty();
int m=q1?int(pieces.size()):n+1;
auto expand=[&](const qE& qc){
qE qd;
qd.reserve(n);
for(int u=qc[m-1];u!=m-1;u=qc[u]){
if(!q1) qd.push_back(u);
else qd.insert(qd.end(),pieces[u].begin(),pieces[u].end());
}
return qd;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q1){
Link e=zp[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zt-e.qp/qm;
continue;
}
double w=rho*zp[u][v].zt-zp[u][v].qp/qm;
if(u<n&&v<n){
if(q2[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z0*max(0LL,-zS(zw[u],zw[v]))*zo;
}
qr(u,v)=w+noise*z9()/n;
}
vector<int> zV(m,-1),qc(m,-1),qR(m);
vector<double> zi(m),qC(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zs=1e70)->bool{
fill(qC.begin(),qC.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zH=-1;
double QL=0;
while (u!=-1){
double zc=u==QI?0:QL-qr(u,qc[u])+zi[qc[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zc+qr(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qC[j]){
qC[j]=d;
qR[j]=u;
}
if(v<0||qC[j]<qC[v]||(qC[j]==qC[v]&&zV[j]<0)) v=j;
}
if(v<0||qC[v]>1e60||qC[v]>zs+1e-12)return false;
QL=qC[v];
done[v]=1;
zH=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qC[j]-QL;
while (zH>=0){
u=qR[zH];
zV[zH]=u;
swap(qc[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qy()>=qb)return{};
if(!augment(row))return{};
}
if(zn&&z0==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q1) for(auto& qd:pieces) for(int i=1;i<int(qd.size());++i){
Link e=zp[qd[i-1]][qd[i]];
internal+=rho*e.zt-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qy)->void{
if(qy()>=qb||Qy>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qc[i]);
double Q3=log(qm)-1.+Q/qm-sum-z6.qi*zo;
if(Q3<=qa.q9()+1e-12)return;
vector<int> cycle;
bitset<qz> Qk;
for(int i=0;i<m;++i) if(!Qk[i]){
int size=0;
vector<int> QA;
for(int u=i;!Qk[u];u=qc[u]){
Qk.set(u);
++size;
if(!locked[qc[u]]) QA.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qP(expand(qc));
return;
}
if(QA.empty())return;
if(cycle.empty()||QA.size()<cycle.size()) cycle=move(QA);
}
auto oldNext=qc,oldOwner=zV;
auto oldPotential=zi;
int QO=0;
for(int u:cycle){
if(qy()>=qb||explored>40000){complete=false;break;}
int v=qc[u];
qc[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zs=qr(u,v)-zi[v]+Q3-qa.q9();
if(augment(u,zs)) dfs(dfs,Qy+1);
forbidden[u*m+v]=0;
qc=oldNext;
zV=oldOwner;
zi=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qc[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q1&&leafBound<=qa.q9()+1e-11)
Qp=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z7(m,-1);
int zj=0;
for(int i=0;i<m;++i) if(z7[i]<0){
for(int j=i;z7[j]<0;j=qc[j]) z7[j]=zj;
++zj;
}
priority_queue<Join> Q5;
auto qN=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qc[u],y=qc[v];
Q5.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zj>1){
if(qy()>=qb||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z7[u]==z7[v]||qc[u]!=x||qc[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qc[u],qc[v]);
--zj;
for(int i=0;i<m;++i){ qN(u,i);qN(v,i); }
}
return expand(qc);
}
void zM(double qb){
if(n<12)return;
vector<double> z8(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qy()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zl(min(n,120)));
int center=zl(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zp[u][v].qp/qm-rho*zp[u][v].zt);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z9();
switch (iter%4){
case 0: z+=3.*zR(u,v);break;
case 1: z-=2.*max({zR(u,pivot),zR(pivot,u),zR(v,pivot),zR(pivot,v)});break;
case 2: z+=zR(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z8[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z8[a]<z8[b];});
bitset<qz> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qP(matching(qm,0.,0.,min(qb,qy()+.014),QQ));
}
}
struct Node{
zg zD,zY;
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
auto QN=[&](const qE& zz,zg=INF){
if(qM) qP(qE(zz.rbegin(),zz.rend()));
else qP(zz);
};
int end=qY.size()-1;
qY[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qD=qY[i];
int qP=qD.begin;
for(int j=qD.begin;j<qD.end;++j){
Edge x=qe[j];
if(qY[x.to].zY==INF)continue;
x.qH+=qY[x.to].zY;
qD.zY=min(qD.zY,x.qH);
qe[qP++]=x;
}
qD.end=qP;
for(int j=qD.begin;j<qD.end;++j) qe[j].qH-=qD.zY;
}
if(qY[0].zY>=INF)return;
const zg Qm=qj-zh-qY[0].zY;
qE qd;
qd.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qH) ++e;
qd.push_back(qe[e].u);
i=qe[e].to;
}
QN(qd,qj-Qm);
if(Qm<0)return;
vector<zg> QH(qY.size(),INF);
QH[0]=0;
int z5=0;
for(int i=0;i<end;++i){
auto& qD=qY[i];
int begin=qD.begin;
qD.begin=z5;
if(QH[i]<=Qm) for(int j=begin;j<qD.end;++j){
Edge x=qe[j];
zg qr=QH[i]+x.qH;
if(qr>Qm)continue;
QH[x.to]=min(QH[x.to],qr);
qe[z5++]=x;
}
qD.end=z5;
}
qe.resize(z5);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zG=[&](int u,int v){
if(qM) swap(u,v);
return zp[u][v].qp/qm-rho*zp[u][v].zt;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qy()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qy()>=qb)return;
const auto& qD=qY[i];
for(int j=qD.begin;j<qD.end;++j){
Edge& x=qe[j];
const auto& dest=qY[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zG(x.u,qe[p].u));
x.value=qk-lambda*zo*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zQ=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qD=qY[i];
int Qo=qD.begin;
double qk=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zG(prevJob,qe[p].u);
if(d>qk){qk=d;Qo=p;}
}
const auto& x=qe[Qo];
zQ+=x.qH;
qp+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Qm;
qd.clear();
int q7=n;
for(int i=0;i!=end;){
const Node& qD=qY[i];
int Qo=-1;
double qk=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zG(q7,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Qo=p;
}
}
auto& x=qe[Qo];
qd.push_back(x.u);
left-=x.qH;
q7=x.u;
i=x.to;
}
QN(qd,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zo*(double(Qm)-qj-lambda*zQ+(lambda-1)*Qm);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qm&&(lambda==1||zQ==Qm) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Qm){
lo=lambda; lowGain=qp; lowCost=zQ;
} else{
hi=lambda; highGain=qp; highCost=zQ;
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
if(lambda<=1||qy()>=qb||Qm==0||qm<=1)return;
const double qZ=log(qm)-1.+Q/qm-(qj-Qm)*zo;
double zH=qa.q9()-qZ;
struct Label{ double zG; zg money; int qc; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qd.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qD,int qR,zg cash,double qK)->void{
if((++calls&2047)==0&&(qy()>=qb||calls>=350000)){
stop=true;
return;
}
if(qD==end){
if(qK>zH+1e-12){
QN(qd);
zH=qa.q9()-qZ;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=qY[qD].begin;p<qY[qD].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zG(qR,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zo<=zH+1e-12)continue;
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
double zI=qK+zG(qR,x.u)-x.qH*zo;
bool dominated=false;
int *link=&first[p],Qk=0;
while (*link>=0&&Qk++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zG>=zI){dominated=true;break;}
if(z.money<=rest&&z.zG<=zI) *link=z.qc;
else link=&z.qc;
}
if(dominated)continue;
labels.push_back({zI,rest,first[p]});
first[p]=int(labels.size())-1;
qd.push_back(x.u);
go(go,x.to,x.u,rest,zI);
qd.pop_back();
}
};
explore(explore,0,n,Qm,0.);
}
void QD(double qb){
using Set=bitset<qz>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qx=0;
for(int u=0;u<n;++u) qx+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qx);
}
if(peak>32&&n>20){
qE qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z5; uint64_t key; };
uint64_t hashes[qz];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qS(1),zT;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qw(65536,-1);
int zc=0;
for(int k=0;k<n;++k){
qE qL;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QU=qY.size();
for(const auto& p:qS){
if((zc&255)==0&&(qy()>qb||qe.size()>680000||qY.size()>240000))return;
qY[zc].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z5[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z5[u]||(q2[u]&~p.z5).any())continue;
if(++branches>30)return;
Set add=p.z5;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qw[h]==k&&zT[table[h]].z5!=add) h=(h+1)&65535;
if(qw[h]!=k){
if(zT.size()>=25000)return;
qw[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
qY.push_back({qY[zc].zD+zw[u].zD,INF,0,0});
}
qe.push_back({u,QU+table[h],qY[zc].zD*zw[u].z0,0});
}
qY[zc].end=int(qe.size());
++zc;
}
if(zT.empty())return;
qS.swap(zT);
}
if(qy()<qb&&qS.size()==1) zf(qY,qe,qb,false,true);
}
struct zP{
int Q2,Q7,QM,end;
};
struct zO{
qE qG;
int zC[qz];
zE ze[qz];
Sol value;
double qv=0;
zg Qm;
explicit zO(qE zz):qG(move(zz)),value(eval(qG)),Qm(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zC[u]=k;
ze[k+1]=ze[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q9(zP m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z3[u]) if(zC[v]>=b&&zC[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zC[v]>=b&&zC[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qG[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qG[k]])return false;
}
return true;
}
double test(zP m,double qn,Sol& qX,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zg Qh=0;
if(!zn){
zE left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qh=zS(left,middle+right)+zS(middle,right);
}
zg qi=value.qi+Qh;
if(qi>Qm)return qn;
int QB=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zy=zp[QB][u]+zp[y][tail]-zp[QB][x]-zp[v][tail];
if(b==c) zy=zy+zp[v][x]-zp[y][u];
else{
int f=qG[b],l=qG[c-1];
zy=zy+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qh*zo+rho*zy.zt;
if(qi>qj||value.qi>qj)
charge+=qv*zo*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zc=Q+value.qe.qp;
double gainChange=0;
if(zy.qp){
if(zc>0&&zc+zy.qp>0){
double r=double(zy.qp)/zc;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zy.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QK&&!Q9(m)))return qn;
qX={qi,value.qe+zy};
return deltaScore;
}
void apply(zP m,Sol qX){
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
if(value.beats(qa)||value.qi<z6.qi) qP(qG);
}
void zZ(double qb,int sweeps){
Qm=max(qj,value.qi);
qv=value.qi>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qy()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zl(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qy()>=qb)return;
double qn=1e-13;
Sol qX;
zP qk{};
auto consider=[&](zP m){
Sol zI;
double d=test(m,qn,zI);
if(d>qn){
qn=d;
qk=m;
qX=zI;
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
Qm=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qz],inE[qz];
void QS(){
int z4=0;for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
pr=z4>=70*n&&n>50&&qy()<1.14;
if(pr&&!zn&&qj>=z6.qi&&qj-z6.qi<=qj/82)
QY=clamp(.047*qj/(qj-z6.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zS(zw[i],zw[j])>0;});
int loc[qz];
zE cum[qz];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qz][qz];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zt-zp[i][j].qp/qm;
if(!zn){
zE p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zS(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zS(zw[s[a]],cum[l]-cum[a+1])+zS(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zS(zw[j],zw[i]);
z+=d*zo*.95*QY;
}
ql[i][j]=z;
}
if(pr){
QC([&](int i,int j){
return q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qy()+.062);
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
zP propose(const zO& qd){
int i=zl(n),j=0;
unsigned kind=zl(16);
if(kind<8){
int u=qd.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zl(wanted.size()),zl(wanted.size()));
j=qd.zC[wanted[z8]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zl(kind>=6?min(33,n):7);
if(zl(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zl(n);
else{
int qB=min(n,kind<11?13:49);
j=i+zl(2*qB+1)-qB;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z4=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zl(min(z4/2,8));
int right=zl(2)?left:1+zl(min(z4-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zl(min(z4-1,12));
int k=zl(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QW(zO& r,double temp){
int i=zl(n);
int len=1;
if(zl(3)) len+=zl(min(n-i,zl(3)?4:14));
int e=i+len;
const qE& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zC[p]<i) lo=max(lo,r.zC[p]+1);
for(int s:z3[u]) if(r.zC[s]>=e) hi=min(hi,r.zC[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zR=[&](int a,int b){
return zp[a][b].qp*slope-zp[a][b].zt*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zE load=r.ze[e]-r.ze[i];
double q8[qz];
zg spare=r.Qm-r.value.qi;
q8[i]=insert(r.at(i-1),r.at(e));
double qk=q8[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qr=zS(r.ze[i]-r.ze[j],load);
q8[j]=qr<=spare?insert(r.at(j-1),u)-qr*zo:-1e80;
qk=max(qk,q8[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qr=zS(load,r.ze[j+len]-r.ze[e]);
q8[j]=qr<=spare?insert(u,r.at(j+len))-qr*zo:-1e80;
qk=max(qk,q8[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q8[j]+9*temp>qk) sum+=exp((q8[j]-qk)/temp);
q8[j]=sum;
}
int j=lower_bound(q8+lo,q8+hi+1,z9()*sum)-q8;
if(j==i||j>hi)return;
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zF(qE a,qE b,bool qg,double qb){
if(a==b||qy()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qz],ib[qz];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qc;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qz]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qy()>=qb)return;
int qZ=qY.size();
qc.clear();
for(auto Q8:qS){
int x=Q8.x,y=Q8.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zC=qg?n-1-k:k;
if(zC<Lo[u]||zC>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zE q3=zw[u];
if(qg) swap(q3.zD,q3.z0);
if(index[i]<qZ){
index[i]=int(qY.size());
qY.push_back({qY[at].zD+q3.zD,INF,0,0});
qc.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zD*q3.z0,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qc.empty())return;
qS.swap(qc);
}
zf(qY,qe,qb,qg);
}
void bridge(zO& r,double temp){
int k=zl(n),u=r.qG[k];
bool qg=zl(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zl(adj.size()),zl(adj.size()))],j=r.zC[v];
if(qg) swap(k,j);
if(j==k+1)return;
zP qk{};
Sol pick;
double zK=temp*log(z9());
auto qN=[&](zP m){
Sol val;
double d=r.test(m,zK,val);
if(d>zK){zK=d;qk=m;pick=val;}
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
void Zc(zO& qU,double qb,int qo){
double begin=qy();
if(qb<=begin)return;
bool qW=!zn&&z6.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zn&&qh) heat*=.48;
if(!zn&&qh&&!qo) heat=.094/n;
if(!qW&&!zn&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qU.qG;
qU.Qm=qW&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qy()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zn?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qW){
qE qa=ans;
zF(qa,qU.qG,qo&1,min(qb,qy()+.006));
zF(checkpoint,qU.qG,!(qo&1),min(qb,qy()+.006));
checkpoint=qU.qG;
nextJoin+=.16;
}
qU.qv=5+200*t*t*t;
if(t>.83&&qU.value.qi>qj) qU=zO(ans);
if(t>.83) qU.Qm=qj;
if(!qW&&!zn){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QW(qU,temp*.92);
}
for(int q3=0,zB=qW||zn?1024:448;q3<zB;++q3){
zP move=propose(qU);
if(!move.end)continue;
Sol qX;
double zs=temp*log(z9());
if(qU.test(move,zs,qX)>zs) qU.apply(move,qX);
}
}
}
qE Qr(qE ref,int qB,int qx,bool qM,double z0,
double bias,double qb,bool zU=false){
using zN=uint64_t;
if(qy()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qz],rel[qz],Qd[qz];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qM?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qB,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zp[v][u]:zp[u][v];
return n*(e.qp/qm-rho*e.zt);
};
double row[qz]={},col[qz]={};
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
struct Zg{int u,zb;};
struct End{double qK;int u,zb;};
struct Group{zN qA;End qk,qt;};
vector<Zg> history;
history.reserve(2*qx*n);
vector<Group> qF,qc;
const End empty{-1e80,n,-1};
qF.push_back({(zN(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qx*(4*qB+8)) size*=2;
vector<int> Q1(size,-1),qw(size,-1);
vector<zN> keys(size);
qc.reserve(qx*(qB+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,za;};
vector<Proposal> list;
vector<int> zW;
int Qe=0;
if(zU){
qY.reserve(n*qx+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qx*4));
list.reserve(qx*(qB+2));
zW.resize(qx*(qB+2)+1);
}
const double Zf=(qM?-1.:1.)*n*z0*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qy()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zN need[64]={},zk[64]={},released=0;
zN full=(zN(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zN(1)<<p;
zk[max(0,Qd[u]-k)]|=zN(1)<<p;
for(int a:(qM?z3[u]:pre[u]))
if(loc[a]>=left) need[p]|=zN(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zk[d]|=zk[d-1];
qc.clear();
list.clear();
for(const Group& g:qF){
zN z2=full&~g.qA;
zN qu=z2&released;
if(!(g.qA&1)) qu&=1;
for(int d=0;d<qB&&qu;++d){
zN Qn=z2&zk[d];
if(__builtin_popcountll(Qn)>=d+1){qu&=Qn;break;}
}
if(!qu)continue;
const double* a=&q1[g.qk.u*(n+1)];
const double* b=&q1[g.qt.u*(n+1)];
zE crossed;
while (qu){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zN bit=zN(1)<<p;
z2^=bit;
if(qu&bit){
qu^=bit;
if(!(need[p]&~g.qA)){
double s=g.qk.qK+a[u],t=g.qt.qK+b[u];
double value=max(s,t)-Zf*zS(crossed,zw[u]);
if(k==n-1) value+=q1[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zb:g.qt.zb};
zN za=(g.qA|bit)>>1;
int h=int((za*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&qc[Q1[h]].qA!=za) h=(h+1)&(size-1);
if(qw[h]!=k){
qw[h]=k;
keys[h]=za;
Q1[h]=int(qc.size());
qc.push_back({za,end,empty});
} else{
auto& e=qc[Q1[h]];
if(end.qK>e.qk.qK){e.qt=e.qk;e.qk=end;}
else if(end.qK>e.qt.qK) e.qt=end;
}
if(zU) list.push_back({Qe+int(&g-qF.data()),u,Q1[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qc.empty())return{};
if(int(qc.size())>qx){
nth_element(qc.begin(),qc.begin()+qx,qc.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zU){
zN Qg=(zN(1)<<qB)-1;
for(int i=qx;i<int(qc.size());++i) if(qc[i].qA==Qg){
swap(qc[i],qc[qx-1]);
break;
}
}
qc.resize(qx);
}
if(zU){
int qZ=qY.size();
qY.resize(qZ+qc.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qc.size());++i){
zN key=qc[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qw[h]!=k)return{};
zW[Q1[h]]=qZ+i;
}
int it=0;
for(int j=Qe;j<qZ;++j){
Node& qD=qY[j];
qD.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.za];
if(to<0)continue;
int u=x.u;
zE q3=zw[u];
if(qM) swap(q3.zD,q3.z0);
qY[to].zD=qD.zD+q3.zD;
qe.push_back({u,to,qD.zD*q3.z0,0});
}
qD.end=qe.size();
}
Qe=qZ;
if(qe.size()>850000)return{};
}
for(auto& g:qc){
auto save=[&](End& e){
history.push_back({e.u,e.zb});
e.zb=int(history.size())-1;
};
save(g.qk);
if(g.qt.qK>-1e75) save(g.qt);
}
qF.swap(qc);
}
qE qd;
for(int i=qF[0].qk.zb;i>=0;i=history[i].zb) qd.push_back(history[i].u);
if(!qM) reverse(qd.begin(),qd.end());
qP(qd);
if(zU&&qy()<qb) zf(qY,qe,qb,qM);
return qd;
}
void bandSearch(qE zc,int w,double qb){
if(qy()>=qb||zc.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qc;
vector<int> lookup(1<<(2*w),-1);
int where[qz],qI[qz];
for(int k=0;k<n;++k) where[zc[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qy()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zc[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qI[j-left]=qA;
}
int nextLayer=qY.size();
qc.clear();
unsigned qu=0;
for(int i=max(0,left);i<=right;++i){
int u=zc[i];
if(Lo[u]<=k&&k<=Hi[u]) qu|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zg zD=qY[id].zD;
unsigned q0=(qA&1)?qu&~qA:qu&1;
for(;q0;q0&=q0-1){
int j=__builtin_ctz(q0);
if(qI[j]&~qA)continue;
int u=zc[left+j],za=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(za)>>w)>(w==7?2:1))continue;
if(lookup[za]<nextLayer){
lookup[za]=qY.size();
qY.push_back({zD+zw[u].zD,INF,0,0});
qc.push_back(za);
}
qe.push_back({u,lookup[za],zD*zw[u].z0,0});
}
qY[id].end=qe.size();
}
masks.swap(qc);
if(qe.size()>800000||masks.empty())return;
}
zf(qY,qe,qb);
}
void remix(const qE& qd,double qb,int Qw){
qE zd[2];
int run=1+zl(6),QT=0;
for(int u:qd){
if(!zl(run)) QT^=1;
zd[QT].push_back(u);
}
Qs(zd[0],zd[1],qb,Qw);
}
void rescue(double qb){
for(int k=0;k<90&&qy()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qY=back?pre:z3;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zl(i+1)]);
}
qE qd=contract(cover(back),back,unique);
qP(qd);
if(qa.qi>qj) qP(qV(qd,back,0));
}
for(int it=0;qa.qi>qj&&qy()<qb;++it){
if(!q5.empty()){
zO work(q5);
work.zZ(min(qb,qy()+.08),12);
if(qa.qi>qj) bandSearch(q5,4,qb);
if(qa.qi>qj&&qy()<qb)
Qr(q5,14+it%3*5,160,it%2,1e11,0.,min(qb,qy()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qy()<qb;++t) remix(q5,qb,0);
}
if(qa.qi<=qj)return;
qE qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q0=back?z3[u]:pre[u];
if(!q0.empty()) qs[u]=q0[zl(q0.size())];
}
qE qd=contract(qs,back,unique);
qP(qd);
for(int dir=0;dir<2;++dir){
qE qX=qV(qd,dir,0);
qP(qX);
if(qa.qi<=qj)return;
if(!qX.empty()&&qy()<qb){
zO repair(qX);
repair.zZ(min(qb,qy()+.04),8);
}
}
}
}
qE bundles(const qE& Qg,double jitter,bool inverse){
struct Block{
qE qd;
int rel,Qd;
double center;
bitset<qz> in,qR,qc;
};
vector<Block> q6(n);
int zV[qz],Qt[qz];
for(int k=0;k<n;++k){
int u=Qg[k];
zV[u]=u;
Qt[u]=k;
auto& b=q6[u];
b.qd={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qR=q2[u]; b.qc=succs[u];b.in.set(u);
b.center=k;
}
auto Qu=[&](int u,int v){
return n*(zp[u][v].qp/max(1.,Q+88000.*(n-1))-zp[u][v].zt*rho);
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
double zy=qK-.5*(row+col);
double zJ=zy+.27*qK+jitter*(z9()-.5);
zJ-=.12*abs(Qt[u]-Qt[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q6[a];auto& y=q6[b];
int len=x.qd.size(),sz=len+y.qd.size();
if(sz>30||x.qd.back()!=u||y.qd.front()!=v||(x.qR&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qR|y.qR)&~all;
auto z3=(x.qc|y.qc)&~all;
if((pre&z3).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z3.count())});
if(lo>hi)continue;
for(int z:y.qd) zV[z]=a;
x.qd.insert(x.qd.end(),y.qd.begin(),y.qd.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qR=pre;x.qc=z3;
x.center+=y.center;
y.qd.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q6[a];
if(b.qd.empty())continue;
double k=b.center/b.qd.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qd.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qd=q6[a].qd;
hint.insert(hint.end(),qd.begin(),qd.end());
}
return qV(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qy()>=stop)return;
double begin=qy();
int tries=0;
static int ban[qz][qz];
static int qw=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qz]={},in[qz]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qp*denom-z.zt*rho;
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
int z4=0; for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
bool narrow=z4<n*100;
double qm=heat/n;
int Qk[qz]={},Ze=0;
qE qF=ans;
double qR=qa.q9();
static float qr[qz][qz];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qz][qz];
vector<pair<int,int>> touched;
auto zB=[&](const qE& a){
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
int zX=0,q4=6;
zO zu(ans);
double QE=0;
struct Check{uint64_t signature;int qc,miss;};
vector<Check> memory(1<<16);
auto fingerprint=[&](int k){
uint64_t h=0x3754b62aadcfe193ULL;
auto mix=[&](unsigned x){h=(h^x)*0x9e3779b97f4a7c15ULL;};
for(int j=-4;j<4;j++)mix(zu.at(k+j));
if(k){
int count=0;
for(int v:outE[zu.at(k-1)]){
mix(zu.at(zu.zC[v]-1));if(++count==4)break;
}
}
if(k<n){
int count=0;
for(int u:inE[zu.at(k)]){
mix(zu.at(zu.zC[u]+1));if(++count==4)break;
}
}
mix(k/18);
return h;
};
auto lookup=[&](uint64_t h)->Check&{
auto& q=memory[h>>48];if(q.signature!=h)q={h,0,0};
return q;
};
while(qy()<stop){
double rent=0;
if(QY>1){
qR=zu.value.q9()-QE;
rent=(QY-1)*zo*clamp(6.2*(stop-qy())/(stop-begin)-.54,0.,1.);
}
zO r=zu;
double z1=QE,Qb=0;
qE branch;
double zL=-1e90;
double zx=qa.q9();
++tries;++qw;
int op=0;
double ticket=z9()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qy=4+zl(q4);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zl(2);
double zr=qm*(.3+z9())*(1.25-.82*(qy()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zl(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zC[list[zl(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qy);
cut=zl(n+1-l);
if(zl(2))cut+=l;
}
for(int z=op==1?2+zl(14):0;z>0;--z){
int k=1+zl(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
uint64_t key=fingerprint(cut);
if(tries%7){
int zA=cut;
for(int j=0;j<15;j++){
if(lookup(key).qc<=tries)break;
if(j%3==0&&zA&&!outE[zu.at(zA-1)].empty()){
auto& v=outE[zu.at(zA-1)];
cut=zu.zC[v[zl(min(int(v.size()),9))]];
}else if(j%3==1&&zA<n&&!inE[zu.at(zA)].empty()){
auto& v=inE[zu.at(zA)];
cut=1+zu.zC[v[zl(min(int(v.size()),9))]];
}else cut=zl(n+1);
key=fingerprint(cut);
}
}
r.Qm=qj+qj/800;
r.qv=3;
if(QY>1||(!narrow&&zl(8))){
struct Zb{
zO r;
int Qn;
double qv;
};
struct Pick{
zP m;Sol v;
int qc,who,u,vv;
double qK,tax;
};
vector<Zb> qS,QF;
qS.reserve(10);QF.reserve(10);
qS.push_back({zu,cut,QE});
double QX=.81+.14*z9();
int Ql=4+zl(4);
static int Qc[qz][qz];
for(int z=0;z<min(Qy,17)&&qy()<stop;z++){
Pick top[10];int num=0;
double qn=qR-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qD=qS[j];auto& p=qD.r;
int k=qD.Qn;
Qc[p.at(k-1)][p.at(k)]=qw;
double zc=p.value.q9()-qD.qv;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qw)return;
zg Qh=mode==0?0:zS(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qi+Qh>qj)return;
double q=zc+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qh*zo;
double val=q+QX*loss(u,v)-rent*(p.value.qi+Qh-zu.value.qi);
if(val+.3*zr<=qn)return;
val+=.3*zr*z9();
if(val<=qn)return;
int zC=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zC=r;break;}
if(zC<num&&val<=top[zC].qK)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qi+Qh,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qD.qv+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zC==num)num=min(num+1,Ql);
while(zC&&top[zC-1].qK<val){top[zC]=top[zC-1];zC--;}
top[zC]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Ql)qn=top[num-1].qK;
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
add(p.zC[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
add(1+p.zC[v],false);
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
int i=p.zC[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
int i=p.zC[u]+1;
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
QF.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QF.push_back({qS[p.who].r,p.qc,p.tax});
auto& row=QF.back().r;
row.apply(p.m,p.v);
double qK=p.v.q9()-p.tax-rent*(p.v.qi-zu.value.qi);
if(qK>max(zL,qR-.16/n)){zL=qK;branch=row.qG;Qb=p.tax;}
}
if(qa.q9()>zx+1e-12)break;
qS.swap(QF);
}
}else
for(int t=0;t<Qy&&qy()<stop;t++){
zP qk{};
Sol qX;
double high=-1e9,zs=-(t?.62:.48)/n;
int qc=-1;
double zb=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zP QV{};
double bias=.019/n;
auto qN=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qw||ban[y][q]==qw)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zE X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zS(X,Y+Z)+zS(Y,Z);
zg qi=r.value.qi+dc;
if(qi>r.Qm)return;
double qp=zy-zo*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zs)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qw)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qG[b]]==qw||ban[r.qG[c-1]][x]==qw)return;
check(z,r.qG[b],a+d-c);check(r.qG[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zr*z9();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zb){
third=qt;qt=zb;zb=ql;QV=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zl(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qk[i]==Ze)return;
Qk[i]=Ze;zb=qt=third=-1e9;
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
double merit=zb+min(bias,.23*(zb-qt+(close?0:zb-third)));
if(merit>high){
high=merit;qk=QV;qX=ins;qc=send;
zs=max(zs,high-bias-floorGap*credit-zr);
}
}
};
++Ze;
int rad=narrow?17:close?7:zl(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zC[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zC[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q2,qk.Q7,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qw;
auto [a,b,c,d]=qk;
auto qv=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z1-=qv(a)+qv(b)+qv(d)+(b==c?0:qv(c));
r.apply(qk,qX);
z1+=qv(a)+qv(a+d-c)+qv(d)+(b==c?0:qv(a+d-b));
if(qa.q9()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.q9()-z1>zL&&r.value.q9()-z1>qR-.175/n){
zL=r.value.q9()-z1;Qb=z1;branch=r.qG;
}
if(r.value.q9()<zx-1./n)break;
cut=qc;
}
if(!qh&&tries%87==0)zF(ans,r.qG,zl(2),stop);
bool win=qa.q9()>zx+1e-12;
auto& Qf=lookup(key);
if(win||zL>qR+1.e-9){
Qf.qc=0;Qf.miss=0;
}else{
Qf.miss=min(6,Qf.miss+1);
Qf.qc=tries+(max(12,n/5)<<Qf.miss);
}
if(win){zX=0;q4=max(6,q4-2);}
else if(++zX%84==0)q4=min(19,q4+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zL>qR?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qF=ans;zu=zO(ans);QE=zB(ans);qR=qa.q9()-QE;
}else if(zL+Qb>zx-.86/n&&zL>qR+drift*log(z9())){
qF=move(branch);qR=zL;QE=Qb;zu=zO(qF);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q4/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zl(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QE=zB(qF);qR=zu.value.q9()-QE;
}
}
reset();
}
void search(){
if(QJ()){Qp=true;return;}
const double hard=zK-.015;
double qf=min(hard,max(qy()+.75,zK*.35));
if(!qh) QD(min(hard*.2,qy()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zn))qf=min(qf,qy()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qy()>=qf)return;
QS();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qp&&qy()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qP(matching(denom,0.,0.,min(qf*.30,qy()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qp)return;
zO Zd(ans);
Zd.zZ(min(qf,qy()+.14),16);
if(zn&&qh) zM(min(qf,qy()+.65));
int z4=0;
for(int u=0;u<n;++u) z4+=Hi[u]-Lo[u];
bool zL=!qh&&z4<75*n;
qE Qj=q5;
if(!qh&&z6.qi<qj-qj/200){
for(int q3=0;q3<4&&qy()<qf*.13;++q3){
qE qd=bundles(q3<2?q5:ans,.02+q3*.019,q3%2);
if(eval(qd).qi>qj)continue;
zO zv(qd);
qP(qd);
zv.zZ(min(qf,qy()+.023),5);
zF(ans,zv.qG,q3%2,min(qf,qy()+.012));
}
}
double QZ=qa.q9();
int zX=0;
for(int qo=0;qy()<qf;++qo){
if(qa.q9()>QZ+1e-8){QZ=qa.q9();zX=0;}
else ++zX;
if(zX>=5&&qy()>.94&&(n<=68||z4<=9*n))break;
bool qW=!zn&&z6.qi>=qj-qj/200;
if(zL&&!qW&&qy()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Ql=min(qo%3==0?620:470,148000/n);
qE zv=Qr(ans,w,Ql,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qy()+.50),true);
if(eval(zv).qi<=qj){
zO tune(zv);
tune.zZ(min(qf,qy()+.03),5);
}
}
if(!qh&&qy()<qf){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qy()+(qW?.25:.12)));
}
if(qW&&!qh&&qy()<qf){
int qB=qo%3==0?14:qo%3==1?21:10;
int qx=min(520,106000/n);
Qr(qo%3==0?q5:ans,qB,qx,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qy()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qy()+.035);
for(int k=0;k<3&&qy()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zn&&qh&&qo) zM(min(qf,qy()+.15));
qE old=ans;
qE qd=ans;
if(qo%4==2&&(qW||qh||qo>4)){
qE qt=(!qW&&!qh)?
bundles(q5,.1,zl(2)):qV(q5,zl(2),.6+z9()*2.);
Sol v=eval(qt);
if(v.qi<=qj){
qP(qt);
qd=move(qt);
} else if(qW) qd=q5;
}
if(qo&&qh&&qo%3==1){
qE qt=matching(max(1,Q+qa.qe.qp),zn?0.:5.,.02*z9(),min(qf,qy()+.12));
if(eval(qt).qi<=qj){
qP(qt);
qd=move(qt);
}
}
zO work(move(qd));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qh) slice*=.45;
if(zL&&!qW) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qf-reserve,qy()+slice),qo);
if(!qh&&qy()<qf){
double qb=min(qf,qy()+.050);
zF(ans,work.qG,qo&1,qb);
zF(ans,Qj,!(qo&1),qb);
zF(ans,old,qo&1,qb);
Qj=work.qG;
}
if(qy()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zO polish(ans);
polish.zZ(min(qf,qy()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qp&&!settled()&&qa.qi<=qj)Zh(zK-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
