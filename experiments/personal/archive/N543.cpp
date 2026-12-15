#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zk = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qv = 501;
constexpr zk INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto QH = Clock::now();
double zK = 4.30;
double qy(){ return chrono::duration<double>(Clock::now()-QH).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zv(int count){ return (uint64_t(rng())*count)>>32; }
double z3(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q6=0,size=0;
int qc(){
if(q6==size){
size=fread(buffer,1,sizeof buffer,stdin);
q6=0;
if(!size)return -1;
}
return buffer[q6++];
}
zk qZ(bool QO=false){
int c=qc();
while (c>=0&&c<=' ') c=qc();
zk value=0;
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
} zt;
struct Link{
int qo=0,zs=0;
Link operator+(Link b) const{ return{qo+b.qo,zs+b.zs}; }
Link operator-(Link b) const{ return{qo-b.qo,zs-b.zs}; }
};
struct zA{
zk zE=0,z0=0;
zA operator+(zA b) const{ return{zE+b.zE,z0+b.z0}; }
zA operator-(zA b) const{ return{zE-b.zE,z0-b.z0}; }
};
zk zO(zA a,zA b){ return b.zE*a.z0-a.zE*b.z0; }
int n,Q,Lo[qv],Hi[qv];
zk qk,zl;
double zo;
zA zu[qv];
Link zq[qv][qv];
qF pre[qv],zV[qv],topo;
bitset<qv> q8[qv],succs[qv];
bool qh=true,zr=true;
struct Sol{
zk qj=INF;
Link qe;
double zd() const{
return log(max(1e-100,double(Q+qe.qo))) - qj*zo - qe.zs*rho;
}
bool beats(const Sol& qx) const{
if(qj==INF)return false;
if(qj>qk||qx.qj>qk)return qj<qx.qj;
return zd()>qx.zd()+1e-13;
}
};
Sol qa,z6;
qF ans,za;
bool readProblem(){
n=zt.qZ();
if(n<1||n>=qv)return false;
zk Q4=zt.qZ();
qk=zt.qZ();
zo=1./qk;
for(int i=0;i<n;++i){
Q+=zt.qZ(true);
zu[i]={zt.qZ(),zt.qZ()};
zl+=Q4*zu[i].z0+zt.qZ()*zu[i].zE;
if(zO(zu[i],zu[0])) zr=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qo=zt.qZ(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zs=zt.qZ(true);
int m=zt.qZ();
qh=(m==0);
while (m--){
int u=zt.qZ()-1,v=zt.qZ()-1;
zV[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qW(n);
for(int u=0;u<n;++u){
Lo[u]=zt.qZ()-1;
Hi[u]=zt.qZ()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qW[u]=pre[u].size();
if(!qW[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q8[u].count()));
for(int v:zV[u]){
q8[v]|=q8[u];
q8[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qW[v]) topo.push_back(v);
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
Sol eval(const qF& qd){
if(int(qd.size())!=n)return{};
Sol value{zl,{}};
zk context=0;
bitset<qv> Qj;
int q4=n;
for(int k=0;k<n;++k){
int u=qd[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qj+=context*zu[u].z0;
context+=zu[u].zE;
value.qe=value.qe+zq[q4][u];
q4=u;
}
return value;
}
void qU(const qF& qd){
Sol v=eval(qd);
if(v.qj<z6.qj){
z6=v;
za=qd;
}
if(v.beats(qa)){
qa=v;
ans=qd;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qM(n),qz(n),q9(all+1);
vector<zk> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qM[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qz[i]|=1<<u;
}
for(int qq=1;qq<=all;++qq)
q9[qq]=q9[qq&(qq-1)]+zu[__builtin_ctz(qq)].zE;
tail[all]=0;
for(int qq=all-1;qq>=0;--qq){
for(int s=qz[__builtin_popcount(qq)]&~qq;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qM[u]&~qq))
tail[qq]=min(tail[qq],tail[qq|(1<<u)]+q9[qq]*zu[u].z0);
}
}
qF qt;
int qq=0;
for(int k=0;k<n;++k){
for(int s=qz[k]&~qq;s;s&=s-1){
int u=__builtin_ctz(s),qc=qq|(1<<u);
if(!(qM[u]&~qq)&&tail[qq]==tail[qc]+q9[qq]*zu[u].z0){
qt.push_back(u);
qq=qc;
break;
}
}
}
qU(qt);
if(n>11)return false;
qt.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z5,Sol cur,int qK)->void{
if((++calls&4095)==0&&qy()>zK*.55) done=false;
if(!done)return;
if(z5==all){
if(cur.beats(qa)) qU(qt);
return;
}
for(int s=qz[qt.size()]&~z5;s;s&=s-1){
int u=__builtin_ctz(s),qc=z5|(1<<u);
zk qj=cur.qj+q9[z5]*zu[u].z0;
if(qM[u]&~z5||qj+tail[qc]>qk)continue;
qt.push_back(u);
visit(visit,qc,{qj,cur.qe+zq[qK][u]},u);
qt.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zl,{}},n);
return done;
}
qF q1(const qF& hint,bool qg,double focus){
vector<int> z7(n),rel(n),QF(n),qW(n),z9(n);
for(int k=0;k<n;++k){
int u=hint[k];
z9[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
z7[u]=qg?n-1-Lo[u]:Hi[u];
++QF[z7[u]];
qW[u]=(qg?zV[u]:pre[u]).size();
}
for(int i=0,zD=0;i<n;++i){
zD+=QF[i];
QF[i]=i+1-zD;
}
qF result;
int q4=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qi=-1e100;
for(int u=0;u<n;++u){
if(qW[u]||rel[u]>i||z7[u]>bound)continue;
Link zg=qg?zq[u][q4]:zq[q4][u];
double bid=-double(z9[u])/n;
if(focus>0)
bid+=focus*(n*(zg.qo/qn-rho*zg.zs)+.04*z3());
if(bid>qi){qi=bid;pick=u;}
}
if(pick<0)return{};
qW[pick]=-1;
for(int v:(qg?pre[pick]:zV[pick])) --qW[v];
for(int j=i+1;j<z7[pick];++j) --QF[j];
result.push_back(pick);
q4=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qg=false){
qF qu(n,-1),Qd(n,-1);
auto augment=[&](auto&& self,int u,int qC)->bool{
for(int v:(qg?pre[u]:zV[u])) if(Qd[v]!=qC){
Qd[v]=qC;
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
vector<zA> size(zu,zu+n);
vector<qF> zb(n);
for(int i=0;i<n;++i) zb[i]={i};
qF q0;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!zb[v].empty()){
zk zC=u<0?0:zO(size[u],size[v]);
if(u<0||(qg?zC>0:zC<0)){
u=v;
tie=false;
} else if(!zC) tie=true;
}
if(tie) unique=false;
auto& dest=qu[u]<0?q0:zb[qu[u]];
dest.insert(dest.end(),zb[u].begin(),zb[u].end());
zb[u].clear();
if(qu[u]>=0) size[qu[u]]=size[qu[u]]+size[u];
for(int& p:qu) if(p==u) p=qu[u];
}
if(qg) reverse(q0.begin(),q0.end());
return q0;
}
void Qr(const qF& a,const qF& b,double qT,int Qv){
if(a.empty()||b.empty()||qy()>=qT)return;
const qF* zh[2]={&a,&b};
int QT[qv],where[qv],qM[qv]={};
int count[2]={int(a.size()),int(b.size())};
zk zE[2][qv]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zh[s])[j];
QT[u]=s;
where[u]=j;
zE[s][j+1]=zE[s][j]+zu[u].zE;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qM[u]=max(qM[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zD=(count[0]+1)*stride;
struct Step{ zk qH; int u,to; };
struct Cell{
zk low=INF;
Step move[2];
int qW=0;
};
vector<Cell> grid(zD);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zP=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zh[s])[index],to=at+(s?1:stride);
if(zP<Lo[u]||zP>Hi[u]||qM[u]>zP-index||grid[to].low==INF)continue;
zk qs=zu[u].z0*(zE[0][i]+zE[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qW++]={qs,u,to};
}
for(int k=0;k<state.qW;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zk Qw=qk-zl-grid[0].low;
qF qd;
for(int at=0;at!=zD-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qd.push_back(move.u);
at=move.to;
}
qU(qd);
if(Qw<0)return;
vector<array<double,2>> value(zD);
double zJ=1,low=1,high=0;
for(int it=0;it<Qv&&qy()<qT;++it){
double qn=max(1,Q+qa.qe.qo);
auto zg=[&](int u,int v){ return zq[u][v].qo/qn-zq[u][v].zs*rho; };
for(int at=zD-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qW;++k){
const Step& x=cell.move[k];
const auto& qR=grid[x.to];
double future=qR.qW ? -1e100:0.;
for(int h=0;h<qR.qW;++h)
future=max(future,zg(x.u,qR.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qH*zo;
}
}
int q4=n;
zk qO=Qw;
qd.clear();
bool constrained=false;
for(int at=0;at!=zD-1;){
auto& cell=grid[at];
int k=0;
if(cell.qW==2){
k=value[at][1]+zg(q4,cell.move[1].u)>value[at][0]+zg(q4,cell.move[0].u);
if(cell.move[k].qH>qO){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qO-=x.qH;
q4=x.u;
qd.push_back(q4);
at=x.to;
}
qU(qd);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qe.qo==qn)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zp,const qF& qc){
int a[3][qv],l[3]={},id[qv],at[qv],need[qv][3]={};
zk sum[3][qv]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zp[j];u>=0;u=qc[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zu[u].zE;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),z0=1;
for(int pass=0;pass<9&&qy()<zK*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qy()>zK*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zk t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qi=dp[z%M][i];qi=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qo/qn-e.zs*rho;
if(d>qi){qi=d;from[z][i]=j;}
}
qi-=(t-zu[u].zE)*zu[u].z0*zo*z0;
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
Sol r=eval(q);qU(q);
if(r.qj>qk){z0*=10;continue;}
if(z0>1)return false;
if(qn==Q+r.qe.qo)return true;
qn=max(1,Q+r.qe.qo);
}
return false;
}
double qN[2][qv],QY=1;
bool pr;
template<class F>void QB(F c,double Qy,int Qv,double q4){
double Q0[2][qv]={};
for(int h=0;h<Qv&&qy()<q4;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qi[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q0[1-a][j];
if(q<=qi[9])continue;
int k=9;
while(k&&q>qi[k-1])qi[k]=qi[k-1],k--;
qi[k]=q;
}
double v=qi[9];
for(int k=8;k>=0;k--)v+=(qi[k]-v)*Qy;
Q0[a][i]+=(v-Q0[a][i])*.76;
}
}
memcpy(qN,Q0,sizeof Q0);
}
void braid(qF zp,const qF& qc,int qD,double z0,double qb,bool rev,double Q2){
int m=zp.size();
if(m<2||m>96||qy()>=qb)return;
int nx[qv],id[qv],z7[qv],Qp[qv],zy[qv]={};
qF zh[96];
zA suf[qv];
for(int i=0;i<m;i++){
auto& l=zh[i];
for(int u=zp[i];u>=0;u=qc[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q4=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q4;id[u]=i;
z7[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zA a=zu[u];if(rev)swap(a.z0,a.zE);
suf[u]=suf[q4]+a;zy[u]=zy[q4]+1;q4=u;
}
}
static zk D[qv][qv],qH[qv][qv];
static double link[qv][qv];
double qn=max(1,Q+max(qa.qe.qo,60000*(n-1)));
zk zf=zl;
for(int i=0;i<m;i++)for(int u:zh[i]){
zf+=(suf[u].zE-suf[nx[u]].zE)*suf[nx[u]].z0;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q8[x])[y]||Qp[x]>=z7[y])return INF;
return D[nx[x]][y]+(suf[x].zE-suf[nx[x]].zE)*suf[y].z0;
};
zk x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zf+=D[zh[i][0]][zh[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qo/qn-e.zs*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q8[j][i]:q8[i][j])||Qp[i]+1>z7[j]||Qp[j]>z7[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qN[0][i]+qN[1][j]);
}
static double A[qv][qv],Z[qv][qv],P[qv][qv];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zo*n*z0;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q8[p])[q]||Qp[p]+1>z7[q]||Qp[q]>z7[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qK,q4;zk qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qK,u;};
vector<Record> hist;hist.reserve(2*qD*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.QA[i]=zh[i][0];
vector<State> qX(1,first),zS;
int size=1;while(size<2*m*qD)size*=2;
vector<int> qC(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qD);
uint64_t QP[qv],zz=67438199;
for(int i=0;i<n;i++){zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;QP[i]=zz;}
double Zd=z0*zo;
double bias[qv];
for(int u=0;u<n;u++)bias[u]=log(zy[u])*Q2/n;
for(int k=0;k<n;k++){
if(qy()>qb)return;
buf.clear();
for(int s=0;s<int(qX.size());s++){
const auto& p=qX[s];auto a=p.QA;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z7[a[i]]<=k){
if(Qh!=-1||z7[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?zV[u]:pre[u]))if(zy[a[id[v]]]>=zy[v]){ok=false;break;}
if(!ok)continue;
zk c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qk?p.top.val+link[p.top.q4][u]:-1e90;
double y=p.alt.qs+c<=qk?p.alt.val+link[p.alt.q4][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qK,u,q.qs+c};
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
if(int(buf.size())>qD){
nth_element(buf.begin(),buf.begin()+qD,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qD);
}
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qX[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qK,e->q4});e->qK=hist.size()-1;
}
}
qX.swap(zS);
}
for(auto e:{qX[0].top,qX[0].alt})if(e.val>-1e80){
qF qd;
for(int k=e.qK;k>=0;k=hist[k].qK)qd.push_back(hist[k].u);
if(!rev)reverse(qd.begin(),qd.end());
qU(qd);
}
}
bool QJ(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qU(q1(ql,false,0));
qU(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qj<=qk;
if(smallProblem())return true;
qF qu=cover();
qF qc(n,-1),zp;
for(int u=0;u<n;++u){
if(qu[u]<0) zp.push_back(u);
else qc[qu[u]]=u;
}
if(zp.size()==1)return qa.qj<=qk;
if(zp.size()==3&&weave(zp,qc))return true;
int z4=0;
for(int u=0;u<n;u++)z4+=Hi[u]-Lo[u];
if(zp.size()>=4&&int(zp.size())<=min(96,max(24,n/6))&&z4>60*n){
int m=zp.size();
int qD=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qy()<1.6;z++){
braid(zp,qc,z?qD:qD/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zp.size()==2){
qF zh[2];
for(int s=0;s<2;++s)
for(int u=zp[s];u>=0;u=qc[u]) zh[s].push_back(u);
Qr(zh[0],zh[1],min(zK*.65,qy()+.25),22);
}
if(zr)return false;
qF z9(n);
for(int k=0;k<n;++k) z9[topo[k]]=k;
for(int mode=0;mode<14&&qy()<zK*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qu;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& qw=back?zV[u]:pre[u];
for(int p:qw){
int& old=forest[u];
if(old<0||(back?z9[p]<z9[old]:z9[p]>z9[old])) old=p;
}
}
bool unique=false;
qF qd=contract(forest,back,unique);
for(int i=0;i<n;++i) z9[qd[i]]=i;
Sol v=eval(qd);
qU(qd);
if(v.qj==qk&&unique)return true;
if(v.qj>qk){
qU(q1(qd,back,0));
qU(q1(qd,!back,0));
}
if(qa.qj<=qk&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zO(zu[x],zu[y])>0;});
qU(q1(ql,false,0));
qU(q1(ql,true,0));
return false;
}
bool Qo=false;
qF matching(double qn,double z0,double noise,double qb,const vector<qF>& pieces={}){
const bool q7=!pieces.empty();
int m=q7?int(pieces.size()):n+1;
auto expand=[&](const qF& qc){
qF qd;
qd.reserve(n);
for(int u=qc[m-1];u!=m-1;u=qc[u]){
if(!q7) qd.push_back(u);
else qd.insert(qd.end(),pieces[u].begin(),pieces[u].end());
}
return qd;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q7){
Link e=zq[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zs-e.qo/qn;
continue;
}
double w=rho*zq[u][v].zs-zq[u][v].qo/qn;
if(u<n&&v<n){
if(q8[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z0*max(0LL,-zO(zu[u],zu[v]))*zo;
}
qs(u,v)=w+noise*z3()/n;
}
vector<int> zU(m,-1),qc(m,-1),qK(m);
vector<double> zm(m),qG(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zx=1e70)->bool{
fill(qG.begin(),qG.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zH=-1;
double QL=0;
while (u!=-1){
double zf=u==QI?0:QL-qs(u,qc[u])+zm[qc[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qs(u,j)-zm[j];
if(!forbidden[u*m+j]&&d<qG[j]){
qG[j]=d;
qK[j]=u;
}
if(v<0||qG[j]<qG[v]||(qG[j]==qG[v]&&zU[j]<0)) v=j;
}
if(v<0||qG[v]>1e60||qG[v]>zx+1e-12)return false;
QL=qG[v];
done[v]=1;
zH=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zm[j]+=qG[j]-QL;
while (zH>=0){
u=qK[zH];
zU[zH]=u;
swap(qc[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qy()>=qb)return{};
if(!augment(row))return{};
}
if(zr&&z0==0&&noise==0&&qn==Q+qa.qe.qo){
double internal=0;
if(q7) for(auto& qd:pieces) for(int i=1;i<int(qd.size());++i){
Link e=zq[qd[i-1]][qd[i]];
internal+=rho*e.zs-e.qo/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qx)->void{
if(qy()>=qb||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qc[i]);
double Q1=log(qn)-1.+Q/qn-sum-z6.qj*zo;
if(Q1<=qa.zd()+1e-12)return;
vector<int> cycle;
bitset<qv> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> Qz;
for(int u=i;!Qj[u];u=qc[u]){
Qj.set(u);
++size;
if(!locked[qc[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qU(expand(qc));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qc,oldOwner=zU;
auto oldPotential=zm;
int QO=0;
for(int u:cycle){
if(qy()>=qb||explored>40000){complete=false;break;}
int v=qc[u];
qc[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zx=qs(u,v)-zm[v]+Q1-qa.zd();
if(augment(u,zx)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qc=oldNext;
zU=oldOwner;
zm=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qc[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q7&&leafBound<=qa.zd()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z8(m,-1);
int zn=0;
for(int i=0;i<m;++i) if(z8[i]<0){
for(int j=i;z8[j]<0;j=qc[j]) z8[j]=zn;
++zn;
}
priority_queue<Join> Q3;
auto qV=[&](int u,int v){
if(z8[u]==z8[v])return;
int x=qc[u],y=qc[v];
Q3.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zn>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qV(u,v);
while (zn>1){
if(qy()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z8[u]==z8[v]||qc[u]!=x||qc[v]!=y)continue;
int old=z8[v];
for(int& id:z8) if(id==old) id=z8[u];
swap(qc[u],qc[v]);
--zn;
for(int i=0;i<m;++i){ qV(u,i);qV(v,i); }
}
return expand(qc);
}
void zM(double qb){
if(n<12)return;
vector<double> z9(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qy()<qb;++iter){
double qn=max(1,Q+qa.qe.qo);
int size=min(n-1,25+zv(min(n,120)));
int center=zv(n),pivot=ans[center];
auto zg=[&](int u,int v){return n*(zq[u][v].qo/qn-rho*zq[u][v].zs);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z3();
switch (iter%4){
case 0: z+=3.*zg(u,v);break;
case 1: z-=2.*max({zg(u,pivot),zg(pivot,u),zg(v,pivot),zg(pivot,v)});break;
case 2: z+=zg(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z9[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z9[a]<z9[b];});
bitset<qv> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qU(matching(qn,0.,0.,min(qb,qy()+.014),QQ));
}
}
struct Node{
zk zE,zY;
int begin,end;
};
struct Edge{
int u,to;
zk qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qj<=qk&&upperLog<=qa.zd()+1e-11;
}
void zj(vector<Node>& q5,vector<Edge>& qe,double qb,bool qP=false,bool full=false){
auto QN=[&](const qF& qt,zk=INF){
if(qP) qU(qF(qt.rbegin(),qt.rend()));
else qU(qt);
};
int end=q5.size()-1;
q5[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qI=q5[i];
int qU=qI.begin;
for(int j=qI.begin;j<qI.end;++j){
Edge x=qe[j];
if(q5[x.to].zY==INF)continue;
x.qH+=q5[x.to].zY;
qI.zY=min(qI.zY,x.qH);
qe[qU++]=x;
}
qI.end=qU;
for(int j=qI.begin;j<qI.end;++j) qe[j].qH-=qI.zY;
}
if(q5[0].zY>=INF)return;
const zk Ql=qk-zl-q5[0].zY;
qF qd;
qd.reserve(n);
for(int i=0;i!=end;){
int e=q5[i].begin;
while (qe[e].qH) ++e;
qd.push_back(qe[e].u);
i=qe[e].to;
}
QN(qd,qk-Ql);
if(Ql<0)return;
vector<zk> QG(q5.size(),INF);
QG[0]=0;
int z5=0;
for(int i=0;i<end;++i){
auto& qI=q5[i];
int begin=qI.begin;
qI.begin=z5;
if(QG[i]<=Ql) for(int j=begin;j<qI.end;++j){
Edge x=qe[j];
zk qs=QG[i]+x.qH;
if(qs>Ql)continue;
QG[x.to]=min(QG[x.to],qs);
qe[z5++]=x;
}
qI.end=z5;
}
qe.resize(z5);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zk lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qo);
auto zG=[&](int u,int v){
if(qP) swap(u,v);
return zq[u][v].qo/qn-rho*zq[u][v].zs;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qy()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qy()>=qb)return;
const auto& qI=q5[i];
for(int j=qI.begin;j<qI.end;++j){
Edge& x=qe[j];
const auto& dest=q5[x.to];
double qi=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qi=max(qi,qe[p].value+zG(x.u,qe[p].u));
x.value=qi-lambda*zo*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zk zR=0;
double qo=0;
for(int i=0;i!=end;){
const Node& qI=q5[i];
int Qn=qI.begin;
double qi=-1e80;
for(int p=qI.begin;p<qI.end;++p){
double d=qe[p].value+zG(prevJob,qe[p].u);
if(d>qi){qi=d;Qn=p;}
}
const auto& x=qe[Qn];
zR+=x.qH;
qo+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zk left=Ql;
qd.clear();
int q4=n;
for(int i=0;i!=end;){
const Node& qI=q5[i];
int Qn=-1;
double qi=-1e80;
for(int p=qI.begin;p<qI.end;++p){
double d=qe[p].value+zG(q4,qe[p].u);
if(d>qi&&qe[p].qH<=left){
qi=d;
Qn=p;
}
}
auto& x=qe[Qn];
qd.push_back(x.u);
left-=x.qH;
q4=x.u;
i=x.to;
}
QN(qd,qk-left);
if(full){
double bound=log(qn)-1.+Q/qn+qo
+zo*(double(Ql)-qk-lambda*zR+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zR<=Ql&&(lambda==1||zR==Ql) &&
qn!=max(1,Q+qa.qe.qo)&&pass<4){
qn=max(1,Q+qa.qe.qo);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zR>Ql){
lo=lambda; lowGain=qo; lowCost=zR;
} else{
hi=lambda; highGain=qo; highCost=zR;
if(lambda==1||zR==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qy()>=qb||Ql==0||qn<=1)return;
const double q6=log(qn)-1.+Q/qn-(qk-Ql)*zo;
double zH=qa.zd()-q6;
struct Label{ double zG; zk money; int qc; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qd.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qI,int qK,zk cash,double qB)->void{
if((++calls&2047)==0&&(qy()>=qb||calls>=350000)){
stop=true;
return;
}
if(qI==end){
if(qB>zH+1e-12){
QN(qd);
zH=qa.zd()-q6;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=q5[qI].begin;p<q5[qI].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zG(qK,x.u)+x.value;
if(qB+value+(lambda-1)*cash*zo<=zH+1e-12)continue;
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
zk rest=cash-x.qH;
double zI=qB+zG(qK,x.u)-x.qH*zo;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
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
explore(explore,0,n,Ql,0.);
}
void QC(double qb){
using Set=bitset<qv>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qD=0;
for(int u=0;u<n;++u) qD+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qD);
}
if(peak>32&&n>20){
qF qu=cover();
if(count(qu.begin(),qu.end(),-1)>4)return;
}
struct Prefix{ Set z5; uint64_t key; };
uint64_t hashes[qv];
uint64_t zz=913187;
for(int u=0;u<n;++u){
zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;
hashes[u]=zz;
}
vector<Prefix> qX(1),zS;
vector<Node> q5(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qC(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qF qO;
int z7=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qO.push_back(u);
if(Hi[u]==k) ++z7;
}
sort(qO.begin(),qO.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QU=q5.size();
for(const auto& p:qX){
if((zf&255)==0&&(qy()>qb||qe.size()>680000||q5.size()>240000))return;
q5[zf].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z7;++j) if(!p.z5[qO[j]]){
if(forced>=0){ forced=-2;break; }
forced=qO[j];
}
int branches=0;
if(forced!=-2) for(int u:qO){
if(forced>=0&&Hi[u]>k)break;
if(p.z5[u]||(q8[u]&~p.z5).any())continue;
if(++branches>30)return;
Set add=p.z5;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qC[h]==k&&zS[table[h]].z5!=add) h=(h+1)&65535;
if(qC[h]!=k){
if(zS.size()>=25000)return;
qC[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
q5.push_back({q5[zf].zE+zu[u].zE,INF,0,0});
}
qe.push_back({u,QU+table[h],q5[zf].zE*zu[u].z0,0});
}
q5[zf].end=int(qe.size());
++zf;
}
if(zS.empty())return;
qX.swap(zS);
}
if(qy()<qb&&qX.size()==1) zj(q5,qe,qb,false,true);
}
struct zQ{
int QH,Q5,QM,end;
};
struct zN{
qF qL;
int zP[qv];
zA zi[qv];
Sol value;
double qA=0;
zk Ql;
explicit zN(qF qt):qL(move(qt)),value(eval(qL)),Ql(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qL[k];
zP[u]=k;
zi[k+1]=zi[k]+zu[u];
}
}
int at(int i) const{ return i>=0&&i<n?qL[i]:n; }
bool Q7(zQ m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qL[i];
if(i+d-b>Hi[u])return false;
for(int v:zV[u]) if(zP[v]>=b&&zP[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qL[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zP[v]>=b&&zP[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qL[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qL[k]])return false;
}
return true;
}
double test(zQ m,double qp,Sol& q3,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qp;
if(!qh&&(a+d-b>Hi[qL[a]]||a<Lo[qL[c]]))return qp;
zk Qg=0;
if(!zr){
zA left=zi[b]-zi[a],middle=zi[c]-zi[b],right=zi[d]-zi[c];
Qg=zO(left,middle+right)+zO(middle,right);
}
zk qj=value.qj+Qg;
if(qj>Ql)return qp;
int QA=at(a-1),tail=at(d),x=qL[a],y=qL[b-1],u=qL[c],v=qL[d-1];
Link zC=zq[QA][u]+zq[y][tail]-zq[QA][x]-zq[v][tail];
if(b==c) zC=zC+zq[v][x]-zq[y][u];
else{
int f=qL[b],l=qL[c-1];
zC=zC+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qg*zo+rho*zC.zs;
if(qj>qk||value.qj>qk)
charge+=qA*zo*(max(0LL,qj-qk)-max(0LL,value.qj-qk));
int zf=Q+value.qe.qo;
double gainChange=0;
if(zC.qo){
if(zf>0&&zf+zC.qo>0){
double r=double(zC.qo)/zf;
if(r-charge<=qp)return qp;
gainChange=log1p(r);
} else gainChange=zC.qo>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qp||(!QK&&!Q7(m)))return qp;
q3={qj,value.qe+zC};
return deltaScore;
}
void apply(zQ m,Sol q3){
auto [a,b,c,d]=m;
auto begin=qL.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q3;
if(value.beats(qa)||value.qj<z6.qj) qU(qL);
}
void zZ(double qb,int sweeps){
Ql=max(qk,value.qj);
qA=value.qj>qk?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qy()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zv(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qy()>=qb)return;
double qp=1e-13;
Sol q3;
zQ qi{};
auto consider=[&](zQ m){
Sol zI;
double d=test(m,qp,zI);
if(d>qp){
qp=d;
qi=m;
q3=zI;
}
};
int lo=Lo[qL[i]],hi=Hi[qL[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qL[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qL[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qL[j]]<=i) consider({i,end,j,j+len});
}
if(qi.end){
apply(qi,q3);
Ql=max(qk,value.qj);
}
}
}
}
};
vector<int> outE[qv],inE[qv];
void QS(){
int z4=0;for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
pr=z4>=70*n&&n>50&&qy()<1.14;
if(pr&&!zr&&qk>=z6.qj&&qk-z6.qj<=qk/82)
QY=clamp(.047*qk/(qk-z6.qj+.001*qk),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qj<=qk)qn=max(qn*.8,double(Q+qa.qe.qo));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zO(zu[i],zu[j])>0;});
int loc[qv];
zA cum[qv];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zu[s[i]];}
static float ql[qv][qv];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zs-zq[i][j].qo/qn;
if(!zr){
zA p=zu[i]+zu[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zO(zu[s[k]],p)>0) l=k+1;
else h=k;
}
zk d=zO(zu[s[a]],cum[l]-cum[a+1])+zO(cum[b]-cum[l],zu[s[b]]);
if(loc[i]>loc[j])d+=zO(zu[j],zu[i]);
z+=d*zo*.95*QY;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q8[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q8[j]).any()?0.:-double(ql[i][j]);},zr?.34:.64,15,qy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qN[0][i]+qN[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q8[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q8[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zQ propose(const zN& qd){
int i=zv(n),j=0;
unsigned kind=zv(16);
if(kind<8){
int u=qd.qL[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z9=min(zv(wanted.size()),zv(wanted.size()));
j=qd.zP[wanted[z9]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zv(kind>=6?min(33,n):7);
if(zv(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zv(n);
else{
int qE=min(n,kind<11?13:49);
j=i+zv(2*qE+1)-qE;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z4=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zv(min(z4/2,8));
int right=zv(2)?left:1+zv(min(z4-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zv(min(z4-1,12));
int k=zv(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QW(zN& r,double temp){
int i=zv(n);
int len=1;
if(zv(3)) len+=zv(min(n-i,zv(3)?4:14));
int e=i+len;
const qF& qL=r.qL;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qL[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zP[p]<i) lo=max(lo,r.zP[p]+1);
for(int s:zV[u]) if(r.zP[s]>=e) hi=min(hi,r.zP[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qL[i],y=qL[e-1];
const double slope=1./max(1,Q+r.value.qe.qo);
auto zg=[&](int a,int b){
return zq[a][b].qo*slope-zq[a][b].zs*rho;
};
auto insert=[&](int a,int b){
return zg(a,x)+zg(y,b)-zg(a,b);
};
zA load=r.zi[e]-r.zi[i];
double zc[qv];
zk spare=r.Ql-r.value.qj;
zc[i]=insert(r.at(i-1),r.at(e));
double qi=zc[i];
for(int j=i-1;j>=lo;--j){
int u=qL[j];
if(Hi[u]<j+len){lo=j+1;break;}
zk qs=zO(r.zi[i]-r.zi[j],load);
zc[j]=qs<=spare?insert(r.at(j-1),u)-qs*zo:-1e80;
qi=max(qi,zc[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qL[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zk qs=zO(load,r.zi[j+len]-r.zi[e]);
zc[j]=qs<=spare?insert(u,r.at(j+len))-qs*zo:-1e80;
qi=max(qi,zc[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zc[j]+9*temp>qi) sum+=exp((zc[j]-qi)/temp);
zc[j]=sum;
}
int j=lower_bound(zc+lo,zc+hi+1,z3()*sum)-zc;
if(j==i||j>hi)return;
zQ m=j<i?zQ{j,i,i,e}:zQ{i,e,e,j+len};
Sol q3;
if(r.test(m,-1e50,q3,true)>-1e50) r.apply(m,q3);
}
void zF(qF a,qF b,bool qg,double qb){
if(a==b||qy()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qv],ib[qv];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qX(1,{0,0}),qc;
vector<Node> q5;
vector<Edge> qe;
q5.reserve(12*n);
qe.reserve(20*n);
q5.push_back({0,INF,0,0});
int index[qv]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qy()>=qb)return;
int q6=q5.size();
qc.clear();
for(auto Q6:qX){
int x=Q6.x,y=Q6.y;
q5[at].begin=int(qe.size());
auto extend=[&](int u){
int zP=qg?n-1-k:k;
if(zP<Lo[u]||zP>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zA q2=zu[u];
if(qg) swap(q2.zE,q2.z0);
if(index[i]<q6){
index[i]=int(q5.size());
q5.push_back({q5[at].zE+q2.zE,INF,0,0});
qc.push_back({i,j});
}
qe.push_back({u,index[i],q5[at].zE*q2.z0,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q5[at++].end=int(qe.size());
}
if(qc.empty())return;
qX.swap(qc);
}
zj(q5,qe,qb,qg);
}
void bridge(zN& r,double temp){
int k=zv(n),u=r.qL[k];
bool qg=zv(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zv(adj.size()),zv(adj.size()))],j=r.zP[v];
if(qg) swap(k,j);
if(j==k+1)return;
zQ qi{};
Sol pick;
double zK=temp*log(z3());
auto qV=[&](zQ m){
Sol val;
double d=r.test(m,zK,val);
if(d>zK){zK=d;qi=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qL[i]]-i);
if(Lo[r.qL[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qL[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qL[i]])continue;
qV({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qV({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qV({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qV({j,k+1-h,k+1-h,k+1});
}
}
if(qi.end) r.apply(qi,pick);
}
void Za(zN& q0,double qb,int qm){
double begin=qy();
if(qb<=begin)return;
bool qY=!zr&&z6.qj>=qk-qk/200;
double heat=(qm%3==0?.15:qm%3==1?.075:.24)/n;
if(zr&&qh) heat*=.48;
if(!zr&&qh&&!qm) heat=.094/n;
if(!qY&&!zr&&qm) heat=(qm%3==1?.054:qm%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=q0.qL;
q0.Ql=qY&&qm%3!=0?qk+qk/500:qk;
for(;;){
double t=(qy()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zr?-4.35:qm?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qF qa=ans;
zF(qa,q0.qL,qm&1,min(qb,qy()+.006));
zF(checkpoint,q0.qL,!(qm&1),min(qb,qy()+.006));
checkpoint=q0.qL;
nextJoin+=.16;
}
q0.qA=5+200*t*t*t;
if(t>.83&&q0.value.qj>qk) q0=zN(ans);
if(t>.83) q0.Ql=qk;
if(!qY&&!zr){
for(int k=0;k<100;++k) bridge(q0,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QW(q0,temp*.92);
}
for(int q2=0,zD=qY||zr?1024:448;q2<zD;++q2){
zQ move=propose(q0);
if(!move.end)continue;
Sol q3;
double zx=temp*log(z3());
if(q0.test(move,zx,q3)>zx) q0.apply(move,q3);
}
}
}
qF Qq(qF ref,int qE,int qD,bool qP,double z0,
double bias,double qb,bool zT=false){
using qS=uint64_t;
if(qy()>=qb||int(ref.size())!=n)return{};
if(qP) reverse(ref.begin(),ref.end());
int loc[qv],rel[qv],z7[qv];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qE,qP?n-1-Hi[u]:Lo[u]);
z7[u]=min(i+qE,qP?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qo);
auto worth=[&](int u,int v){
const Link& e=qP?zq[v][u]:zq[u][v];
return n*(e.qo/qn-rho*e.zs);
};
double row[qv]={},col[qv]={};
for(int q2=0;q2<4&&bias>0;++q2){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qE-1);
int right=a==n?n:min(n,loc[a]+2*qE+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q2&1)?b:a,v=(q2&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(z7[u]<n-1)continue; }
else if(rel[u]+1>z7[v]||z7[u]+1<rel[v] ||
(qP?q8[v][u]:q8[u][v]))continue;
double z=worth(u,v)-((q2&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q2&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q7((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q7[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Ze{int u,ze;};
struct End{double qB;int u,ze;};
struct Group{qS qq;End qi,qx;};
vector<Ze> history;
history.reserve(2*qD*n);
vector<Group> qJ,qc;
const End empty{-1e80,n,-1};
qJ.push_back({(qS(1)<<qE)-1,{0,n,-1},empty});
int size=1;
while (size<qD*(4*qE+8)) size*=2;
vector<int> Qc(size,-1),qC(size,-1);
vector<qS> keys(size);
qc.reserve(qD*(qE+2));
vector<Node> q5;
vector<Edge> qe;
struct Proposal{int from,u,qR;};
vector<Proposal> list;
vector<int> zW;
int Qe=0;
if(zT){
q5.reserve(n*qD+1);
q5.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qD*4));
list.reserve(qD*(qE+2));
zW.resize(qD*(qE+2)+1);
}
const double Zd=(qP?-1.:1.)*n*z0*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qy()>=qb)return{};
int left=k-qE,right=min(n-1,k+qE);
qS need[64]={},qT[64]={},released=0;
qS full=(qS(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=qS(1)<<p;
qT[max(0,z7[u]-k)]|=qS(1)<<p;
for(int a:(qP?zV[u]:pre[u]))
if(loc[a]>=left) need[p]|=qS(1)<<(loc[a]-left);
}
for(int d=1;d<=qE;++d) qT[d]|=qT[d-1];
qc.clear();
list.clear();
for(const Group& g:qJ){
qS z2=full&~g.qq;
qS qz=z2&released;
if(!(g.qq&1)) qz&=1;
for(int d=0;d<qE&&qz;++d){
qS Qm=z2&qT[d];
if(__builtin_popcountll(Qm)>=d+1){qz&=Qm;break;}
}
if(!qz)continue;
const double* a=&q7[g.qi.u*(n+1)];
const double* b=&q7[g.qx.u*(n+1)];
zA crossed;
while (qz){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
qS bit=qS(1)<<p;
z2^=bit;
if(qz&bit){
qz^=bit;
if(!(need[p]&~g.qq)){
double s=g.qi.qB+a[u],t=g.qx.qB+b[u];
double value=max(s,t)-Zd*zO(crossed,zu[u]);
if(k==n-1) value+=q7[u*(n+1)+n];
End end{value,u,s>=t?g.qi.ze:g.qx.ze};
qS qR=(g.qq|bit)>>1;
int h=int((qR*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qC[h]==k&&qc[Qc[h]].qq!=qR) h=(h+1)&(size-1);
if(qC[h]!=k){
qC[h]=k;
keys[h]=qR;
Qc[h]=int(qc.size());
qc.push_back({qR,end,empty});
} else{
auto& e=qc[Qc[h]];
if(end.qB>e.qi.qB){e.qx=e.qi;e.qi=end;}
else if(end.qB>e.qx.qB) e.qx=end;
}
if(zT) list.push_back({Qe+int(&g-qJ.data()),u,Qc[h]});
}
}
crossed=crossed+zu[u];
}
}
if(qc.empty())return{};
if(int(qc.size())>qD){
nth_element(qc.begin(),qc.begin()+qD,qc.end(),
[](const Group& a,const Group& b){return a.qi.qB>b.qi.qB;});
if(zT){
qS Qf=(qS(1)<<qE)-1;
for(int i=qD;i<int(qc.size());++i) if(qc[i].qq==Qf){
swap(qc[i],qc[qD-1]);
break;
}
}
qc.resize(qD);
}
if(zT){
int q6=q5.size();
q5.resize(q6+qc.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qc.size());++i){
qS key=qc[i].qq;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qC[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qC[h]!=k)return{};
zW[Qc[h]]=q6+i;
}
int it=0;
for(int j=Qe;j<q6;++j){
Node& qI=q5[j];
qI.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.qR];
if(to<0)continue;
int u=x.u;
zA q2=zu[u];
if(qP) swap(q2.zE,q2.z0);
q5[to].zE=qI.zE+q2.zE;
qe.push_back({u,to,qI.zE*q2.z0,0});
}
qI.end=qe.size();
}
Qe=q6;
if(qe.size()>850000)return{};
}
for(auto& g:qc){
auto save=[&](End& e){
history.push_back({e.u,e.ze});
e.ze=int(history.size())-1;
};
save(g.qi);
if(g.qx.qB>-1e75) save(g.qx);
}
qJ.swap(qc);
}
qF qd;
for(int i=qJ[0].qi.ze;i>=0;i=history[i].ze) qd.push_back(history[i].u);
if(!qP) reverse(qd.begin(),qd.end());
qU(qd);
if(zT&&qy()<qb) zj(q5,qe,qb,qP);
return qd;
}
void bandSearch(qF zf,int w,double qb){
if(qy()>=qb||zf.empty())return;
vector<Node> q5;
vector<Edge> qe;
q5.reserve(65536);
qe.reserve(230000);
q5.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qc;
vector<int> lookup(1<<(2*w),-1);
int where[qv],qM[qv];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qy()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qq=0;
for(int p:pre[u]) if(where[p]>=left) qq|=1<<(where[p]-left);
qM[j-left]=qq;
}
int nextLayer=q5.size();
qc.clear();
unsigned qz=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qz|=1u<<(i-left);
}
for(int qq:masks){
int id=startLayer++;
q5[id].begin=qe.size();
zk zE=q5[id].zE;
unsigned qw=(qq&1)?qz&~qq:qz&1;
for(;qw;qw&=qw-1){
int j=__builtin_ctz(qw);
if(qM[j]&~qq)continue;
int u=zf[left+j],qR=(qq|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(qR)>>w)>(w==7?2:1))continue;
if(lookup[qR]<nextLayer){
lookup[qR]=q5.size();
q5.push_back({zE+zu[u].zE,INF,0,0});
qc.push_back(qR);
}
qe.push_back({u,lookup[qR],zE*zu[u].z0,0});
}
q5[id].end=qe.size();
}
masks.swap(qc);
if(qe.size()>800000||masks.empty())return;
}
zj(q5,qe,qb);
}
void remix(const qF& qd,double qb,int Qv){
qF zh[2];
int run=1+zv(6),QT=0;
for(int u:qd){
if(!zv(run)) QT^=1;
zh[QT].push_back(u);
}
Qr(zh[0],zh[1],qb,Qv);
}
void rescue(double qb){
for(int k=0;k<90&&qy()<qb&&qa.qj>qk;++k){
bool back=k%2,unique;
auto& q5=back?pre:zV;
for(int u:topo){
auto& qe=q5[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zv(i+1)]);
}
qF qd=contract(cover(back),back,unique);
qU(qd);
if(qa.qj>qk) qU(q1(qd,back,0));
}
for(int it=0;qa.qj>qk&&qy()<qb;++it){
if(!za.empty()){
zN work(za);
work.zZ(min(qb,qy()+.08),12);
if(qa.qj>qk) bandSearch(za,4,qb);
if(qa.qj>qk&&qy()<qb)
Qq(za,14+it%3*5,160,it%2,1e11,0.,min(qb,qy()+.25),true);
if(qa.qj<=qk)return;
for(int t=0;t<4&&qy()<qb;++t) remix(za,qb,0);
}
if(qa.qj<=qk)return;
qF qu(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& qw=back?zV[u]:pre[u];
if(!qw.empty()) qu[u]=qw[zv(qw.size())];
}
qF qd=contract(qu,back,unique);
qU(qd);
for(int dir=0;dir<2;++dir){
qF q3=q1(qd,dir,0);
qU(q3);
if(qa.qj<=qk)return;
if(!q3.empty()&&qy()<qb){
zN repair(q3);
repair.zZ(min(qb,qy()+.04),8);
}
}
}
}
qF bundles(const qF& Qf,double jitter,bool inverse){
struct Block{
qF qd;
int rel,z7;
double center;
bitset<qv> in,qK,qc;
};
vector<Block> zb(n);
int zU[qv],Qs[qv];
for(int k=0;k<n;++k){
int u=Qf[k];
zU[u]=u;
Qs[u]=k;
auto& b=zb[u];
b.qd={u};
b.rel=Lo[u];b.z7=Hi[u];
b.qK=q8[u]; b.qc=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zq[u][v].qo/max(1.,Q+88000.*(n-1))-zq[u][v].zs*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qB=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zC=qB-.5*(row+col);
double zJ=zC+.27*qB+jitter*(z3()-.5);
zJ-=.12*abs(Qs[u]-Qs[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=zb[a];auto& y=zb[b];
int len=x.qd.size(),sz=len+y.qd.size();
if(sz>30||x.qd.back()!=u||y.qd.front()!=v||(x.qK&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qK|y.qK)&~all;
auto zV=(x.qc|y.qc)&~all;
if((pre&zV).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.z7,y.z7-len,n-sz-int(zV.count())});
if(lo>hi)continue;
for(int z:y.qd) zU[z]=a;
x.qd.insert(x.qd.end(),y.qd.begin(),y.qd.end());
x.rel=lo;x.z7=hi;x.in=all;x.qK=pre;x.qc=zV;
x.center+=y.center;
y.qd.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=zb[a];
if(b.qd.empty())continue;
double k=b.center/b.qd.size();
double place=.75*k+.25*(b.rel+b.z7+b.qd.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qF hint;
for(auto [t,a]:sorted){
auto& qd=zb[a].qd;
hint.insert(hint.end(),qd.begin(),qd.end());
}
return q1(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qy()>=stop)return;
double begin=qy();
int tries=0;
static int ban[qv][qv];
static int qC=0;
double denom=1./max(1,Q+qa.qe.qo);
double out[qv]={},in[qv]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qo*denom-z.zs*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qN[0][i];
in[i]=.095*in[i]+1.81*qN[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z4=0; for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
bool narrow=z4<n*100;
double qn=heat/n;
int Qj[qv]={},Zc=0;
qF qJ=ans;
double qK=qa.zd();
static float qs[qv][qv];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qv][qv];
vector<pair<int,int>> touched;
auto zD=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qJ[k-1],v=qJ[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qs[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q9=6;
zN Qu(ans);
double QD=0;
while(qy()<stop){
double rent=0;
if(QY>1){
qK=Qu.value.zd()-QD;
rent=(QY-1)*zo*clamp(6.2*(stop-qy())/(stop-begin)-.54,0.,1.);
}
zN r=Qu;
double z1=QD,Qb=0;
qF branch;
double zL=-1e90;
double zB=qa.zd();
++tries;++qC;
int op=0;
double ticket=z3()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zv(q9);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zv(2);
double zw=qn*(.3+z3())*(1.25-.82*(qy()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zv(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zP[list[zv(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zv(n+1-l);
if(zv(2))cut+=l;
}
for(int z=op==1?2+zv(14):0;z>0;--z){
int k=1+zv(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qk+qk/800;
r.qA=3;
if(QY>1||(!narrow&&zv(8))){
struct Q9{
zN r;
int Qm;
double qA;
};
struct Pick{
zQ m;Sol v;
int qc,who,u,vv;
double qB,tax;
};
vector<Q9> qX,QE;
qX.reserve(10);QE.reserve(10);
qX.push_back({Qu,cut,QD});
double QX=.81+.14*z3();
int Qk=4+zv(4);
static int Qd[qv][qv];
for(int z=0;z<min(Qx,17)&&qy()<stop;z++){
Pick top[10];int num=0;
double qp=qK-.24/n;
for(int j=0;j<int(qX.size());j++){
auto& qI=qX[j];auto& p=qI.r;
int k=qI.Qm;
Qd[p.at(k-1)][p.at(k)]=qC;
double zf=p.value.zd()-qI.qA;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qL[a]]||Lo[p.qL[b]]>a)return;
int l=p.at(a-1),x=p.qL[a],m=p.qL[b-1],y=p.qL[b],h=p.qL[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qd[u][v]==qC)return;
zk Qg=mode==0?0:zO(p.zi[b]-p.zi[a],p.zi[d]-p.zi[b]);
if(mode&&p.value.qj+Qg>qk)return;
double q=zf+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qg*zo;
double val=q+QX*loss(u,v)-rent*(p.value.qj+Qg-Qu.value.qj);
if(val+.3*zw<=qp)return;
val+=.3*zw*z3();
if(val<=qp)return;
int zP=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zP=r;break;}
if(zP<num&&val<=top[zP].qB)return;
zQ mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qj+Qg,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qI.qA+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zP==num)num=min(num+1,Qk);
while(zP&&top[zP-1].qB<val){top[zP]=top[zP-1];zP--;}
top[zP]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qp=top[num-1].qB;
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
if(k)for(int v:outE[p.qL[k-1]]){
add(p.zP[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qL[k]]){
add(1+p.zP[v],false);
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
for(int u:outE[p.qL[k-1]]){
int i=p.zP[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qL[k]]){
int i=p.zP[u]+1;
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
if(zr)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qX[p.who].r,p.qc,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qB=p.v.zd()-p.tax-rent*(p.v.qj-Qu.value.qj);
if(qB>max(zL,qK-.16/n)){zL=qB;branch=row.qL;Qb=p.tax;}
}
if(qa.zd()>zB+1e-12)break;
qX.swap(QE);
}
}else
for(int t=0;t<Qx&&qy()<stop;t++){
zQ qi{};
Sol q3;
double high=-1e9,zx=-(t?.62:.48)/n;
int qc=-1;
double ze=-1e9,qx=-1e9,third=-1e9;
Sol ins;int send=0;zQ QV{};
double bias=.019/n;
auto qV=[&](zQ m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qC||ban[y][q]==qC)return;
double zC=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zC+=qs[z][x]-qs[y][u];
else zC+=qs[z][r.qL[b]]+qs[r.qL[c-1]][x]-qs[y][r.qL[b]]-qs[r.qL[c-1]][u];
zA X=r.zi[b]-r.zi[a],Y=r.zi[c]-r.zi[b],Z=r.zi[d]-r.zi[c];
zk dc=zO(X,Y+Z)+zO(Y,Z);
zk qj=r.value.qj+dc;
if(qj>r.Ql)return;
double qo=zC-zo*(dc+3*(max(0LL,qj-qk)-max(0LL,r.value.qj-qk)));
if(qo<=zx)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qC)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qL[b]]==qC||ban[r.qL[c-1]][x]==qC)return;
check(z,r.qL[b],a+d-c);check(r.qL[c-1],x,a+d-b);
}
double ql=qo+min(floorGap,weak)*credit+zw*z3();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>ze){
third=qx;qx=ze;ze=ql;QV=m;ins=v;send=carry;
}else if(ql>qx){third=qx;qx=ql;}
else third=ql;
};
const int H=close?2:zv(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zc)return;
Qj[i]=Zc;ze=qx=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qL[a],y=r.qL[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qL[b+k-1]]>a+k-1)break;
qV({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qL[a-k]]<b-k)break;
qV({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qL[a+k]]>a)continue;
qV({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qL[b-k-1]]<b-1)continue;
qV({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qV({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qV({a,a+2,b,b+2});
if(!close){qV({a,a+1,b,b+2});qV({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qV({a,a+1,b,b+i});
qV({a,a+2,b,b+i});
if(b-a>i){qV({a,a+i,b,b+1});qV({a,a+i,b,b+i});}
}
}
}
}
if(ze>-1e8){
double merit=ze+min(bias,.23*(ze-qx+(close?0:ze-third)));
if(merit>high){
high=merit;qi=QV;q3=ins;qc=send;
zx=max(zx,high-bias-floorGap*credit-zw);
}
}
};
++Zc;
int rad=narrow?17:close?7:zv(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qL[cut-1]]){scan(r.zP[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qL[cut]]){scan(r.zP[v]+1);if(!--cnt)break;}}
if(!qi.end)break;
for(int k:{qi.QH,qi.Q5,qi.QM,qi.end})ban[r.at(k-1)][r.at(k)]=qC;
auto [a,b,c,d]=qi;
auto qA=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z1-=qA(a)+qA(b)+qA(d)+(b==c?0:qA(c));
r.apply(qi,q3);
z1+=qA(a)+qA(a+d-c)+qA(d)+(b==c?0:qA(a+d-b));
if(qa.zd()>zB+1e-12){break;}
if(t>=1&&r.value.qj<=qk&&r.value.zd()-z1>zL&&r.value.zd()-z1>qK-.175/n){
zL=r.value.zd()-z1;Qb=z1;branch=r.qL;
}
if(r.value.zd()<zB-1./n)break;
cut=qc;
}
if(!qh&&tries%87==0)zF(ans,r.qL,zv(2),stop);
bool win=qa.zd()>zB+1e-12;
if(win){zX=0;q9=max(6,q9-2);}
else if(++zX%84==0)q9=min(19,q9+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zL>qK?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qJ=ans;Qu=zN(ans);QD=zD(ans);qK=qa.zd()-QD;
}else if(zL+Qb>zB-.86/n&&zL>qK+drift*log(z3())){
qJ=move(branch);qK=zL;QD=Qb;Qu=zN(qJ);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q9/7;z++){
int k=1;double qi=-1e9;
for(int x=0;x<25;x++){
int j=1+zv(n-1),u=qJ[j-1],v=qJ[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qi){qi=s;k=j;}
}
bump(k);
}
QD=zD(qJ);qK=Qu.value.zd()-QD;
}
}
reset();
}
void boundaryPath(qF qt,int rad,bool rev,double qT){
if(qy()>=qT||qt.size()!=size_t(n))return;
if(rev)reverse(qt.begin(),qt.end());
using qS=uint64_t;
const qS Qu=(1ULL<<rad)-1;
static qS req[qv][64],allow[qv];
int at[qv],z7[qv],q4[qv],qc[qv];
for(int i=0;i<n;i++){
int u=qt[i];
q4[u]=i?qt[i-1]:n;
qc[u]=i+1<n?qt[i+1]:n;
at[u]=i;
z7[u]=min(i+rad,rev?n-1-Lo[u]:Hi[u]);
}
q4[n]=qt.back();qc[n]=qt.front();
for(int k=0;k<n;k++){
allow[k]=0;
for(int x=max(0,k-rad);x<=min(n-1,k+rad);x++){
int u=qt[x],p=x-k+rad;
if((rev?n-1-Hi[u]:Lo[u])>k||z7[u]<k)continue;
allow[k]|=1ULL<<p;
qS dep=0;
for(int v:(rev?zV[u]:pre[u]))if(at[v]>=k-rad)dep|=1ULL<<(at[v]-k+rad);
req[k][p]=dep;
}
}
double qn=max(1,Q+qa.qe.qo);
auto zg=[&](int u,int v){auto x=rev?zq[v][u]:zq[u][v];return n*(x.qo/qn-rho*x.zs);};
float row[qv]={},col[qv]={};
for(int u=0;u<=n;u++){
int v=qc[u];
double in=-1,out=-1;
if(u<n&&!outE[u].empty())for(int w:(rev?inE[u]:outE[u]))if(w!=v)out=max(out,zg(u,w));
if(v<n&&!inE[v].empty())for(int w:(rev?outE[v]:inE[v]))if(w!=u)in=max(in,zg(w,v));
if(out<-.55)out=0;
if(in<-.55)in=0;
row[u]=.5*zg(u,v)+.34*(out-in);col[v]=zg(u,v)-row[u];
}
struct Label{qS qq;int k,u,qK,QH;double qB;};
struct Segment{double val=0;int id=-1,end=0;};
vector<Label> labels;
labels.reserve(570000);
vector<Segment> qi(n+1);
priority_queue<pair<double,int>> q;
const int M=1<<19;
vector<qS> code(M);vector<int> leader(M,-1);
auto keyOf=[&](int k,int u,qS qq){return (qq*0xad6e43c4e24553bbULL)^(0xe718da26e251c7afULL*(u*qv+k+1));};
for(int k=0;k<n;k++){
labels.push_back({Qu,k,k?qt[k-1]:n,-1,k,0.});q.emplace(0.,k);
}
double coeff=(rev?-1:1)*zo*n;
for(int q2=0;!q.empty()&&labels.size()<568000;q2++){
if(q2%256==0&&qy()+.005>=qT)break;
auto [merit,ix]=q.top();q.pop();
auto [qq,k,qK,par,beg,qB]=labels[ix];
if(k>=n||k-beg>102)continue;
if(ix>=n){
qS key=keyOf(k,qK,qq);int Qc=key>>(64-19);
if(code[Qc]==key&&leader[Qc]!=ix)continue;
}
int left=k-rad;
qS all=(1ULL<<(min(n,k+rad+1)-left))-1,zy=all&~qq;
qS qw=allow[k]&zy;
if(!(qq&1))qw&=1;
for(qS w=zy;w;w&=w-1){
int p=__builtin_ctzll(w);
if(z7[qt[p+left]]<=k)qw&=1ULL<<p;
}
if(ix<n)qw&=~(1ULL<<rad);
zA skip;
while(qw){
int j=__builtin_ctzll(zy),v=qt[left+j];
qS bit=1ULL<<j;zy^=bit;
if((qw&bit)&&!(req[k][j]&~qq)){
qS qR=(qq|bit)>>1;
double sc=qB+zg(qK,v)-row[qK]-col[v]-coeff*zO(skip,zu[v]);
if(sc>-.54){
qS key=keyOf(k+1,v,qR);int Qc=key>>(64-19);
if(code[Qc]!=key||leader[Qc]<0||sc>labels[leader[Qc]].qB+1e-9){
int h=labels.size();
if(qR==Qu){
int t=k+1<n?qt[k+1]:n;
double qo=sc+zg(v,t)-row[v]-col[t];
if(qo>1e-7&&qo>qi[k+1].val){
qi[k+1]={qo,h,k+1};
labels.push_back({qR,k+1,v,ix,beg,sc});
}
}else if(k+1<n){
code[Qc]=key;leader[Qc]=h;
labels.push_back({qR,k+1,v,ix,beg,sc});
int qH=__builtin_popcountll(qR>>rad);
q.emplace(sc-.018*qH+.006*z3(),h);
}
}
}
}
qw&=~bit;skip=skip+zu[v];
}
}
vector<double> dp(n+1);
for(int k=1;k<=n;k++){
dp[k]=dp[k-1];
if(qi[k].id>=0)dp[k]=max(dp[k],qi[k].val+dp[max(0,labels[qi[k].id].QH-1)]);
}
for(int k=n;k>0;){
if(dp[k]<=dp[k-1]){k--;continue;}
int h=qi[k].id;
while(h>=n){
auto t=labels[h];
qt[--k]=t.u;h=t.qK;
}
k--;
}
if(rev)reverse(qt.begin(),qt.end());
qU(qt);
}
void search(){
if(QJ()){Qo=true;return;}
const double hard=zK-.015;
double qf=min(hard,max(qy()+.75,zK*.35));
if(!qh) QC(min(hard*.2,qy()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zr))qf=min(qf,qy()+.61);
if(qa.qj>qk) rescue(hard);
if(qa.qj>qk||qy()>=qf)return;
QS();
if(qh){
qU(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zr){
for(int t=0;t<3&&!Qo&&qy()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qo);
qU(matching(denom,0.,0.,min(qf*.30,qy()+.29)));
if(Q+qa.qe.qo==denom)break;
}
}
}
if(Qo)return;
zN Zb(ans);
Zb.zZ(min(qf,qy()+.14),16);
if(zr&&qh) zM(min(qf,qy()+.65));
int z4=0;
for(int u=0;u<n;++u) z4+=Hi[u]-Lo[u];
bool zL=!qh&&z4<75*n;
qF Qi=za;
if(!qh&&z6.qj<qk-qk/200){
for(int q2=0;q2<4&&qy()<qf*.13;++q2){
qF qd=bundles(q2<2?za:ans,.02+q2*.019,q2%2);
if(eval(qd).qj>qk)continue;
zN zz(qd);
qU(qd);
zz.zZ(min(qf,qy()+.023),5);
zF(ans,zz.qL,q2%2,min(qf,qy()+.012));
}
}
double QZ=qa.zd();
int zX=0;
for(int qm=0;qy()<qf;++qm){
if(qa.zd()>QZ+1e-8){QZ=qa.zd();zX=0;}
else ++zX;
if(zX>=5&&qy()>.94&&(n<=68||z4<=9*n))break;
bool qY=!zr&&z6.qj>=qk-qk/200;
if(zL&&!qY&&qm&&qy()+.025<qf){
boundaryPath(ans,qm%3==0?23:qm%3==1?11:17,qm&1,min(qf,qy()+.164));
}
if(zL&&!qY&&qy()<qf){
int w=qm%3==0?15:qm%3==1?10:22;
int Qk=min(qm%3==0?620:470,148000/n);
qF zz=Qq(ans,w,Qk,qm%2,qm%3==1?.72:1.,qm%3==1?.2:.78,
min(qf,qy()+.50),true);
if(eval(zz).qj<=qk){
zN tune(zz);
tune.zZ(min(qf,qy()+.03),5);
}
}
if(!qh&&qy()<qf){
int w=qY?5:(qm%3==0?4:qm%3==1?7:9);
bandSearch(ans,w,min(qf,qy()+(qY?.25:.12)));
}
if(qY&&!qh&&qy()<qf){
int qE=qm%3==0?14:qm%3==1?21:10;
int qD=min(520,106000/n);
Qq(qm%3==0?za:ans,qE,qD,qm%2,
max(1.,marginal*(qm%2?.90:1.04)),qm%3==0?.0:.35,
min(qf,qy()+.49),true);
}
if(qm&&!qh){
double qb=min(qf,qy()+.035);
for(int k=0;k<3&&qy()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zr&&qh&&qm) zM(min(qf,qy()+.15));
qF old=ans;
qF qd=ans;
if(qm%4==2&&(qY||qh||qm>4)){
qF qx=(!qY&&!qh)?
bundles(za,.1,zv(2)):q1(za,zv(2),.6+z3()*2.);
Sol v=eval(qx);
if(v.qj<=qk){
qU(qx);
qd=move(qx);
} else if(qY) qd=za;
}
if(qm&&qh&&qm%3==1){
qF qx=matching(max(1,Q+qa.qe.qo),zr?0.:5.,.02*z3(),min(qf,qy()+.12));
if(eval(qx).qj<=qk){
qU(qx);
qd=move(qx);
}
}
zN work(move(qd));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zr&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zL&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qy()+slice),qm);
if(!qh&&qy()<qf){
double qb=min(qf,qy()+.050);
zF(ans,work.qL,qm&1,qb);
zF(ans,Qi,!(qm&1),qb);
zF(ans,old,qm&1,qb);
Qi=work.qL;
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
if(!Qo&&!settled()&&qa.qj<=qk)Zf(zK-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
