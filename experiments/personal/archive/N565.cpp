#include <immintrin.h>
#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zj = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qy = 501;
constexpr zj INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zI = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zt(int count){ return (uint64_t(rng())*count)>>32; }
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
zj qU(bool QO=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zj value=0;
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
struct zv{
zj zu=0,zH=0;
zv operator+(zv b) const{ return{zu+b.zu,zH+b.zH}; }
zv operator-(zv b) const{ return{zu-b.zu,zH-b.zH}; }
};
zj zQ(zv a,zv b){ return b.zu*a.zH-a.zu*b.zH; }
int n,Q,Lo[qy],Hi[qy];
zj qj,zk;
double zb;
zv zy[qy];
Link zr[qy][qy];
qE pre[qy],z2[qy],topo;
bitset<qy> q3[qy],succs[qy];
bool qi=true,zq=true;
struct Sol{
zj qh=INF;
Link qe;
double ze() const{
return log(max(1e-100,double(Q+qe.qq))) - qh*zb - qe.zw*rho;
}
bool beats(const Sol& qt) const{
if(qh==INF)return false;
if(qh>qj||qt.qh>qj)return qh<qt.qh;
return ze()>qt.ze()+1e-13;
}
};
Sol qa,z5;
qE ans,q7;
bool readProblem(){
n=zs.qU();
if(n<1||n>=qy)return false;
zj Q5=zs.qU();
qj=zs.qU();
zb=1./qj;
for(int i=0;i<n;++i){
Q+=zs.qU(true);
zy[i]={zs.qU(),zs.qU()};
zk+=Q5*zy[i].zH+zs.qU()*zy[i].zu;
if(zQ(zy[i],zy[0])) zq=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].qq=zs.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].zw=zs.qU(true);
int m=zs.qU();
qi=(m==0);
while (m--){
int u=zs.qU()-1,v=zs.qU()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qO(n);
for(int u=0;u<n;++u){
Lo[u]=zs.qU()-1;
Hi[u]=zs.qU()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qO[u]=pre[u].size();
if(!qO[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:z2[u]){
q3[v]|=q3[u];
q3[v].set(u);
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
Sol eval(const qE& qc){
if(int(qc.size())!=n)return{};
Sol value{zk,{}};
zj context=0;
bitset<qy> Qj;
int zc=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qh+=context*zy[u].zH;
context+=zy[u].zu;
value.qe=value.qe+zr[zc][u];
zc=u;
}
return value;
}
void qP(const qE& qc){
Sol v=eval(qc);
if(v.qh<z5.qh){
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
vector<int> qI(n),qu(n),q6(all+1);
vector<zj> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qu[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q6[qA]=q6[qA&(qA-1)]+zy[__builtin_ctz(qA)].zu;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qu[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q6[qA]*zy[u].zH);
}
}
qE zo;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qu[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qd]+q6[qA]*zy[u].zH){
zo.push_back(u);
qA=qd;
break;
}
}
}
qP(zo);
if(n>11)return false;
zo.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qT)->void{
if((++calls&4095)==0&&qz()>zI*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qP(zo);
return;
}
for(int s=qu[zo.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zj qh=cur.qh+q6[z4]*zy[u].zH;
if(qI[u]&~z4||qh+tail[qd]>qj)continue;
zo.push_back(u);
visit(visit,qd,{qh,cur.qe+zr[qT][u]},u);
zo.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zk,{}},n);
return done;
}
qE qW(const qE& hint,bool qg,double focus){
vector<int> Qd(n),rel(n),QG(n),qO(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qd[u]=qg?n-1-Lo[u]:Hi[u];
++QG[Qd[u]];
qO[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zB=0;i<n;++i){
zB+=QG[i];
QG[i]=i+1-zB;
}
qE result;
int zc=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qO[u]||rel[u]>i||Qd[u]>bound)continue;
Link zP=qg?zr[u][zc]:zr[zc][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qq/qn-rho*zP.zw)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qO[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qO[v];
for(int j=i+1;j<Qd[pick];++j) --QG[j];
result.push_back(pick);
zc=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qs(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qw)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qc[v]!=qw){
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
vector<zv> size(zy,zy+n);
vector<qE> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qE qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zj zA=u<0?0:zQ(size[u],size[v]);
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
void Qr(const qE& a,const qE& b,double zn,int Qv){
if(a.empty()||b.empty()||qz()>=zn)return;
const qE* zh[2]={&a,&b};
int QT[qy],where[qy],qI[qy]={};
int count[2]={int(a.size()),int(b.size())};
zj zu[2][qy]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zh[s])[j];
QT[u]=s;
where[u]=j;
zu[s][j+1]=zu[s][j]+zy[u].zu;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zB=(count[0]+1)*stride;
struct Step{ zj qH; int u,to; };
struct Cell{
zj low=INF;
Step move[2];
int qO=0;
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
int u=(*zh[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qI[u]>zM-index||grid[to].low==INF)continue;
zj qp=zy[u].zH*(zu[0][i]+zu[1][j])+grid[to].low;
state.low=min(state.low,qp);
state.move[state.qO++]={qp,u,to};
}
for(int k=0;k<state.qO;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zj Qw=qj-zk-grid[0].low;
qE qc;
for(int at=0;at!=zB-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qw<0)return;
vector<array<double,2>> value(zB);
double zG=1,low=1,high=0;
for(int it=0;it<Qv&&qz()<zn;++it){
double qn=max(1,Q+qa.qe.qq);
auto zP=[&](int u,int v){ return zr[u][v].qq/qn-zr[u][v].zw*rho; };
for(int at=zB-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qO;++k){
const Step& x=cell.move[k];
const auto& zf=grid[x.to];
double future=zf.qO ? -1e100:0.;
for(int h=0;h<zf.qO;++h)
future=max(future,zP(x.u,zf.move[h].u)+value[x.to][h]);
value[at][k]=future-zG*x.qH*zb;
}
}
int zc=n;
zj qL=Qw;
qc.clear();
bool constrained=false;
for(int at=0;at!=zB-1;){
auto& cell=grid[at];
int k=0;
if(cell.qO==2){
k=value[at][1]+zP(zc,cell.move[1].u)>value[at][0]+zP(zc,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
zc=x.u;
qc.push_back(zc);
at=x.to;
}
qP(qc);
if(constrained) low=zG;
else if(zG>1) high=zG;
else if(Q+qa.qe.qq==qn)break;
else continue;
zG=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zp,const qE& qd){
int a[3][qy],l[3]={},id[qy],at[qy],need[qy][3]={};
zj sum[3][qy]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zp[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zy[u].zu;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zH=1;
for(int pass=0;pass<9&&qz()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zI*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zj t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zr[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qn-e.zw*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zy[u].zu)*zy[u].zH*zb*zH;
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
if(r.qh>qj){zH*=10;continue;}
if(zH>1)return false;
if(qn==Q+r.qe.qq)return true;
qn=max(1,Q+r.qe.qq);
}
return false;
}
double qJ[2][qy],QX=1;
bool pr;
template<class F>void QC(F c,double Qy,int Qv,double zc){
double QZ[2][qy]={};
for(int h=0;h<Qv&&qz()<zc;h++){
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
memcpy(qJ,QZ,sizeof QZ);
}
void braid(qE zp,const qE& qd,int qx,double zH,double qb,bool rev,double Q3){
int m=zp.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qy],id[qy],Qd[qy],Qp[qy],Qu[qy]={};
qE zh[96];
zv suf[qy];
for(int i=0;i<m;i++){
auto& l=zh[i];
for(int u=zp[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int zc=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=zc;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zv a=zy[u];if(rev)swap(a.zH,a.zu);
suf[u]=suf[zc]+a;Qu[u]=Qu[zc]+1;zc=u;
}
}
static zj D[qy][qy],qH[qy][qy];
static double link[qy][qy];
double qn=max(1,Q+max(qa.qe.qq,60000*(n-1)));
zj q8=zk;
for(int i=0;i<m;i++)for(int u:zh[i]){
q8+=(suf[u].zu-suf[nx[u]].zu)*suf[nx[u]].zH;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qp[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zu-suf[nx[x]].zu)*suf[y].zH;
};
zj x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
q8+=D[zh[i][0]][zh[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zr[v][u]:zr[u][v];
link[u][v]=e.qq/qn-e.zw*rho;
}
if(m>=5&&m<=25){
QC([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qp[i]+1>Qd[j]||Qp[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qy][qy],Z[qy][qy],P[qy][qy];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zb*n*zH;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||Qp[p]+1>Qd[q]||Qp[q]>Qd[p]+1)return -1e7;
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
struct End{double val;int qT,zc;zj qp;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qx*n);
State first{};first.alt=nil;first.top={0,-1,n,q8};
for(int i=0;i<m;i++)first.QA[i]=zh[i][0];
vector<State> qR(1,first),zR;
int size=1;while(size<2*m*qx)size*=2;
vector<int> qw(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qx);
uint64_t QP[qy],zx=67438199;
for(int i=0;i<n;i++){zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;QP[i]=zx;}
double Ze=zH*zb;
double bias[qy];
for(int u=0;u<n;u++)bias[u]=log(Qu[u])*Q3/n;
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qR.size());s++){
const auto& p=qR[s];auto a=p.QA;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qh!=-1||Qd[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qu[a[id[v]]]>=Qu[v]){ok=false;break;}
if(!ok)continue;
zj c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qp+c<=qj?p.top.val+link[p.top.zc][u]:-1e90;
double y=p.alt.qp+c<=qj?p.alt.val+link[p.alt.zc][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qT,u,q.qp+c};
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
zR.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zR[j];
t=qR[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->zc});e->qT=hist.size()-1;
}
}
qR.swap(zR);
}
for(auto e:{qR[0].top,qR[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QJ(){
qE ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qW(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qh<=qj;
if(smallProblem())return true;
qE qs=cover();
qE qd(n,-1),zp;
for(int u=0;u<n;++u){
if(qs[u]<0) zp.push_back(u);
else qd[qs[u]]=u;
}
if(zp.size()==1)return qa.qh<=qj;
if(zp.size()==3&&weave(zp,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zp.size()>=4&&int(zp.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zp.size();
int qx=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zp,qd,z?qx:qx/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zp.size()==2){
qE zh[2];
for(int s=0;s<2;++s)
for(int u=zp[s];u>=0;u=qd[u]) zh[s].push_back(u);
Qr(zh[0],zh[1],min(zI*.65,qz()+.25),22);
}
if(zq)return false;
qE z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zI*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?z2[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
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
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zy[x],zy[y])>0;});
qP(qW(ql,false,0));
qP(qW(ql,true,0));
return false;
}
bool Qo=false;
qE matching(double qn,double zH,double noise,double qb,const vector<qE>& pieces={}){
const bool q2=!pieces.empty();
int m=q2?int(pieces.size()):n+1;
auto expand=[&](const qE& qd){
qE qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q2) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qp=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qp(u,v)=1e10;continue;}
if(q2){
Link e=zr[pieces[u].back()][pieces[v].front()];
qp(u,v)=rho*e.zw-e.qq/qn;
continue;
}
double w=rho*zr[u][v].zw-zr[u][v].qq/qn;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zH*max(0LL,-zQ(zy[u],zy[v]))*zb;
}
qp(u,v)=w+noise*z8()/n;
}
vector<int> zU(m,-1),qd(m,-1),qT(m);
vector<double> zl(m),qC(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double za=1e70)->bool{
fill(qC.begin(),qC.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zE=-1;
double QL=0;
while (u!=-1){
double q8=u==QI?0:QL-qp(u,qd[u])+zl[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=q8+qp(u,j)-zl[j];
if(!forbidden[u*m+j]&&d<qC[j]){
qC[j]=d;
qT[j]=u;
}
if(v<0||qC[j]<qC[v]||(qC[j]==qC[v]&&zU[j]<0)) v=j;
}
if(v<0||qC[v]>1e60||qC[v]>za+1e-12)return false;
QL=qC[v];
done[v]=1;
zE=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zl[j]+=qC[j]-QL;
while (zE>=0){
u=qT[zE];
zU[zE]=u;
swap(qd[u],zE);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qb)return{};
if(!augment(row))return{};
}
if(zq&&zH==0&&noise==0&&qn==Q+qa.qe.qq){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zr[qc[i-1]][qc[i]];
internal+=rho*e.zw-e.qq/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qx)->void{
if(qz()>=qb||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qp(i,qd[i]);
double Q2=log(qn)-1.+Q/qn-sum-z5.qh*zb;
if(Q2<=qa.ze()+1e-12)return;
vector<int> cycle;
bitset<qy> Qj;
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
qP(expand(qd));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zl;
int QO=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double za=qp(u,v)-zl[v]+Q2-qa.ze();
if(augment(u,za)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zl=oldPotential;
locked[v]=1;
++QO;
}
for(int k=0;k<QO;++k) locked[qd[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q2&&leafBound<=qa.ze()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z6(m,-1);
int zm=0;
for(int i=0;i<m;++i) if(z6[i]<0){
for(int j=i;z6[j]<0;j=qd[j]) z6[j]=zm;
++zm;
}
priority_queue<Join> Q4;
auto qN=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q4.push({qp(u,y)+qp(v,x)-qp(u,x)-qp(v,y),u,v,x,y});
};
if(zm>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zm>1){
if(qz()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zm;
for(int i=0;i<m;++i){ qN(u,i);qN(v,i); }
}
return expand(qd);
}
void zJ(double qb){
if(n<12)return;
vector<double> z7(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qb;++iter){
double qn=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zt(min(n,120)));
int center=zt(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zr[u][v].qq/qn-rho*zr[u][v].zw);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z8();
switch (iter%4){
case 0: z+=3.*zP(u,v);break;
case 1: z-=2.*max({zP(u,pivot),zP(pivot,u),zP(v,pivot),zP(pivot,v)});break;
case 2: z+=zP(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qy> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qP(matching(qn,0.,0.,min(qb,qz()+.014),QQ));
}
}
struct Node{
zj zu,zX;
int begin,end;
};
struct Edge{
int u,to;
zj qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qh<=qj&&upperLog<=qa.ze()+1e-11;
}
void zi(vector<Node>& qZ,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QN=[&](const qE& zo,zj=INF){
if(qM) qP(qE(zo.rbegin(),zo.rend()));
else qP(zo);
};
int end=qZ.size()-1;
qZ[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qD=qZ[i];
int qP=qD.begin;
for(int j=qD.begin;j<qD.end;++j){
Edge x=qe[j];
if(qZ[x.to].zX==INF)continue;
x.qH+=qZ[x.to].zX;
qD.zX=min(qD.zX,x.qH);
qe[qP++]=x;
}
qD.end=qP;
for(int j=qD.begin;j<qD.end;++j) qe[j].qH-=qD.zX;
}
if(qZ[0].zX>=INF)return;
const zj Ql=qj-zk-qZ[0].zX;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QN(qc,qj-Ql);
if(Ql<0)return;
vector<zj> QH(qZ.size(),INF);
QH[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qD=qZ[i];
int begin=qD.begin;
qD.begin=z4;
if(QH[i]<=Ql) for(int j=begin;j<qD.end;++j){
Edge x=qe[j];
zj qp=QH[i]+x.qH;
if(qp>Ql)continue;
QH[x.to]=min(QH[x.to],qp);
qe[z4++]=x;
}
qD.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zj lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qq);
auto zD=[&](int u,int v){
if(qM) swap(u,v);
return zr[u][v].qq/qn-rho*zr[u][v].zw;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qD=qZ[i];
for(int j=qD.begin;j<qD.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zD(x.u,qe[p].u));
x.value=qk-lambda*zb*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zj zO=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qD=qZ[i];
int Qn=qD.begin;
double qk=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zD(prevJob,qe[p].u);
if(d>qk){qk=d;Qn=p;}
}
const auto& x=qe[Qn];
zO+=x.qH;
qq+=zD(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zj left=Ql;
qc.clear();
int zc=n;
for(int i=0;i!=end;){
const Node& qD=qZ[i];
int Qn=-1;
double qk=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zD(zc,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Qn=p;
}
}
auto& x=qe[Qn];
qc.push_back(x.u);
left-=x.qH;
zc=x.u;
i=x.to;
}
QN(qc,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+qq
+zb*(double(Ql)-qj-lambda*zO+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Ql&&(lambda==1||zO==Ql) &&
qn!=max(1,Q+qa.qe.qq)&&pass<4){
qn=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Ql){
lo=lambda; lowGain=qq; lowCost=zO;
} else{
hi=lambda; highGain=qq; highCost=zO;
if(lambda==1||zO==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qb||Ql==0||qn<=1)return;
const double q0=log(qn)-1.+Q/qn-(qj-Ql)*zb;
double zE=qa.ze()-q0;
struct Label{ double zD; zj money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qD,int qT,zj cash,double qK)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qD==end){
if(qK>zE+1e-12){
QN(qc);
zE=qa.ze()-q0;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qZ[qD].begin;p<qZ[qD].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zD(qT,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zb<=zE+1e-12)continue;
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
zj rest=cash-x.qH;
double zF=qK+zD(qT,x.u)-x.qH*zb;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zD>=zF){dominated=true;break;}
if(z.money<=rest&&z.zD<=zF) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zF,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zF);
qc.pop_back();
}
};
explore(explore,0,n,Ql,0.);
}
void QD(double qb){
using Set=bitset<qy>;
if(qi&&n>16)return;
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
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qy];
uint64_t zx=913187;
for(int u=0;u<n;++u){
zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;
hashes[u]=zx;
}
vector<Prefix> qR(1),zR;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qw(65536,-1);
int q8=0;
for(int k=0;k<n;++k){
qE qL;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QU=qZ.size();
for(const auto& p:qR){
if((q8&255)==0&&(qz()>qb||qe.size()>680000||qZ.size()>240000))return;
qZ[q8].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z4[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q3[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qw[h]==k&&zR[table[h]].z4!=add) h=(h+1)&65535;
if(qw[h]!=k){
if(zR.size()>=25000)return;
qw[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
qZ.push_back({qZ[q8].zu+zy[u].zu,INF,0,0});
}
qe.push_back({u,QU+table[h],qZ[q8].zu*zy[u].zH,0});
}
qZ[q8].end=int(qe.size());
++q8;
}
if(zR.empty())return;
qR.swap(zR);
}
if(qz()<qb&&qR.size()==1) zi(qZ,qe,qb,false,true);
}
struct zN{
int Q1,Q6,QM,end;
};
struct zL{
qE qG;
int zM[qy];
zv qS[qy];
Sol value;
double qv=0;
zj Ql;
explicit zL(qE zo):qG(move(zo)),value(eval(qG)),Ql(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zM[u]=k;
qS[k+1]=qS[k]+zy[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q8(zN m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qG[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qG[k]])return false;
}
return true;
}
double test(zN m,double qm,Sol& qY,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qm;
if(!qi&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qm;
zj Qg=0;
if(!zq){
zv left=qS[b]-qS[a],middle=qS[c]-qS[b],right=qS[d]-qS[c];
Qg=zQ(left,middle+right)+zQ(middle,right);
}
zj qh=value.qh+Qg;
if(qh>Ql)return qm;
int QA=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zA=zr[QA][u]+zr[y][tail]-zr[QA][x]-zr[v][tail];
if(b==c) zA=zA+zr[v][x]-zr[y][u];
else{
int f=qG[b],l=qG[c-1];
zA=zA+zr[v][f]+zr[l][x]-zr[y][f]-zr[l][u];
}
double charge=Qg*zb+rho*zA.zw;
if(qh>qj||value.qh>qj)
charge+=qv*zb*(max(0LL,qh-qj)-max(0LL,value.qh-qj));
int q8=Q+value.qe.qq;
double gainChange=0;
if(zA.qq){
if(q8>0&&q8+zA.qq>0){
double r=double(zA.qq)/q8;
if(r-charge<=qm)return qm;
gainChange=log1p(r);
} else gainChange=zA.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qm||(!QK&&!Q8(m)))return qm;
qY={qh,value.qe+zA};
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
if(value.beats(qa)||value.qh<z5.qh) qP(qG);
}
void zY(double qb,int sweeps){
Ql=max(qj,value.qh);
qv=value.qh>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zt(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qb)return;
double qm=1e-13;
Sol qY;
zN qk{};
auto consider=[&](zN m){
Sol zF;
double d=test(m,qm,zF);
if(d>qm){
qm=d;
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
Ql=max(qj,value.qh);
}
}
}
}
};
vector<int> outE[qy],inE[qy];
void QS(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qz()<1.14;
if(pr&&!zq&&qj>=z5.qh&&qj-z5.qh<=qj/82)
QX=clamp(.047*qj/(qj-z5.qh+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qh<=qj)qn=max(qn*.8,double(Q+qa.qe.qq));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zy[i],zy[j])>0;});
int loc[qy];
zv cum[qy];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zy[s[i]];}
static float ql[qy][qy];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zr[i][j].zw-zr[i][j].qq/qn;
if(!zq){
zv p=zy[i]+zy[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zy[s[k]],p)>0) l=k+1;
else h=k;
}
zj d=zQ(zy[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zy[s[b]]);
if(loc[i]>loc[j])d+=zQ(zy[j],zy[i]);
z+=d*zb*.95*QX;
}
ql[i][j]=z;
}
if(pr){
QC([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},zq?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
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
zN propose(const zL& qc){
int i=zt(n),j=0;
unsigned kind=zt(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zt(wanted.size()),zt(wanted.size()));
j=qc.zM[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zt(kind>=6?min(33,n):7);
if(zt(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zt(n);
else{
int qB=min(n,kind<11?13:49);
j=i+zt(2*qB+1)-qB;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zt(min(z3/2,8));
int right=zt(2)?left:1+zt(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zt(min(z3-1,12));
int k=zt(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QW(zL& r,double temp){
int i=zt(n);
int len=1;
if(zt(3)) len+=zt(min(n-i,zt(3)?4:14));
int e=i+len;
const qE& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:z2[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zP=[&](int a,int b){
return zr[a][b].qq*slope-zr[a][b].zw*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zv load=r.qS[e]-r.qS[i];
double zd[qy];
zj spare=r.Ql-r.value.qh;
zd[i]=insert(r.at(i-1),r.at(e));
double qk=zd[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zj qp=zQ(r.qS[i]-r.qS[j],load);
zd[j]=qp<=spare?insert(r.at(j-1),u)-qp*zb:-1e80;
qk=max(qk,zd[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zj qp=zQ(load,r.qS[j+len]-r.qS[e]);
zd[j]=qp<=spare?insert(u,r.at(j+len))-qp*zb:-1e80;
qk=max(qk,zd[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zd[j]+9*temp>qk) sum+=exp((zd[j]-qk)/temp);
zd[j]=sum;
}
int j=lower_bound(zd+lo,zd+hi+1,z8()*sum)-zd;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zC(qE a,qE b,bool qg,double qb){
if(a==b||qz()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qy],ib[qy];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qR(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qy]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int q0=qZ.size();
qd.clear();
for(auto Q7:qR){
int x=Q7.x,y=Q7.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zv q4=zy[u];
if(qg) swap(q4.zu,q4.zH);
if(index[i]<q0){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zu+q4.zu,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zu*q4.zH,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qR.swap(qd);
}
zi(qZ,qe,qb,qg);
}
void bridge(zL& r,double temp){
int k=zt(n),u=r.qG[k];
bool qg=zt(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zt(adj.size()),zt(adj.size()))],j=r.zM[v];
if(qg) swap(k,j);
if(j==k+1)return;
zN qk{};
Sol pick;
double zI=temp*log(z8());
auto qN=[&](zN m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;qk=m;pick=val;}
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
void Zb(zL& qV,double qb,int qo){
double begin=qz();
if(qb<=begin)return;
bool qX=!zq&&z5.qh>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zq&&qi) heat*=.48;
if(!zq&&qi&&!qo) heat=.094/n;
if(!qX&&!zq&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qV.qG;
qV.Ql=qX&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zq?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qX){
qE qa=ans;
zC(qa,qV.qG,qo&1,min(qb,qz()+.006));
zC(checkpoint,qV.qG,!(qo&1),min(qb,qz()+.006));
checkpoint=qV.qG;
nextJoin+=.16;
}
qV.qv=5+200*t*t*t;
if(t>.83&&qV.value.qh>qj) qV=zL(ans);
if(t>.83) qV.Ql=qj;
if(!qX&&!zq){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QW(qV,temp*.92);
}
for(int q4=0,zB=qX||zq?1024:448;q4<zB;++q4){
zN move=propose(qV);
if(!move.end)continue;
Sol qY;
double za=temp*log(z8());
if(qV.test(move,za,qY)>za) qV.apply(move,qY);
}
}
}
qE Qq(qE ref,int qB,int qx,bool qM,double zH,
double bias,double qb,bool zT=false){
using zK=uint64_t;
if(qz()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qy],rel[qy],Qd[qy];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qM?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qB,qM?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qM?zr[v][u]:zr[u][v];
return n*(e.qq/qn-rho*e.zw);
};
double row[qy]={},col[qy]={};
for(int q4=0;q4<4&&bias>0;++q4){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qB-1);
int right=a==n?n:min(n,loc[a]+2*qB+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q4&1)?b:a,v=(q4&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qM?q3[v][u]:q3[u][v]))continue;
double z=worth(u,v)-((q4&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q4&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q2((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q2[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,zg;};
struct End{double qK;int u,zg;};
struct Group{zK qA;End qk,qt;};
vector<Zf> history;
history.reserve(2*qx*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zK(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qx*(4*qB+8)) size*=2;
vector<int> Q0(size,-1),qw(size,-1);
vector<zK> keys(size);
qd.reserve(qx*(qB+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,zf;};
vector<Proposal> list;
vector<int> zV;
int Qe=0;
if(zT){
qZ.reserve(n*qx+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qx*4));
list.reserve(qx*(qB+2));
zV.resize(qx*(qB+2)+1);
}
const double Ze=(qM?-1.:1.)*n*zH*zb;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zK need[64]={},zn[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zn[max(0,Qd[u]-k)]|=zK(1)<<p;
for(int a:(qM?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zn[d]|=zn[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zK z1=full&~g.qA;
zK qu=z1&released;
if(!(g.qA&1)) qu&=1;
for(int d=0;d<qB&&qu;++d){
zK Qm=z1&zn[d];
if(__builtin_popcountll(Qm)>=d+1){qu&=Qm;break;}
}
if(!qu)continue;
const double* a=&q2[g.qk.u*(n+1)];
const double* b=&q2[g.qt.u*(n+1)];
zv crossed;
while (qu){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zK bit=zK(1)<<p;
z1^=bit;
if(qu&bit){
qu^=bit;
if(!(need[p]&~g.qA)){
double s=g.qk.qK+a[u],t=g.qt.qK+b[u];
double value=max(s,t)-Ze*zQ(crossed,zy[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zg:g.qt.zg};
zK zf=(g.qA|bit)>>1;
int h=int((zf*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&qd[Q0[h]].qA!=zf) h=(h+1)&(size-1);
if(qw[h]!=k){
qw[h]=k;
keys[h]=zf;
Q0[h]=int(qd.size());
qd.push_back({zf,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qK>e.qk.qK){e.qt=e.qk;e.qk=end;}
else if(end.qK>e.qt.qK) e.qt=end;
}
if(zT) list.push_back({Qe+int(&g-qF.data()),u,Q0[h]});
}
}
crossed=crossed+zy[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qx){
nth_element(qd.begin(),qd.begin()+qx,qd.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zT){
zK Qf=(zK(1)<<qB)-1;
for(int i=qx;i<int(qd.size());++i) if(qd[i].qA==Qf){
swap(qd[i],qd[qx-1]);
break;
}
}
qd.resize(qx);
}
if(zT){
int q0=qZ.size();
qZ.resize(q0+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qw[h]!=k)return{};
zV[Q0[h]]=q0+i;
}
int it=0;
for(int j=Qe;j<q0;++j){
Node& qD=qZ[j];
qD.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zf];
if(to<0)continue;
int u=x.u;
zv q4=zy[u];
if(qM) swap(q4.zu,q4.zH);
qZ[to].zu=qD.zu+q4.zu;
qe.push_back({u,to,qD.zu*q4.zH,0});
}
qD.end=qe.size();
}
Qe=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zg});
e.zg=int(history.size())-1;
};
save(g.qk);
if(g.qt.qK>-1e75) save(g.qt);
}
qF.swap(qd);
}
qE qc;
for(int i=qF[0].qk.zg;i>=0;i=history[i].zg) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qP(qc);
if(zT&&qz()<qb) zi(qZ,qe,qb,qM);
return qc;
}
void bandSearch(qE q8,int w,double qb){
if(qz()>=qb||q8.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qy],qI[qy];
for(int k=0;k<n;++k) where[q8[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=q8[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qI[j-left]=qA;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qu=0;
for(int i=max(0,left);i<=right;++i){
int u=q8[i];
if(Lo[u]<=k&&k<=Hi[u]) qu|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
zj zu=qZ[id].zu;
unsigned q1=(qA&1)?qu&~qA:qu&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qI[j]&~qA)continue;
int u=q8[left+j],zf=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zf)>>w)>(w==7?2:1))continue;
if(lookup[zf]<nextLayer){
lookup[zf]=qZ.size();
qZ.push_back({zu+zy[u].zu,INF,0,0});
qd.push_back(zf);
}
qe.push_back({u,lookup[zf],zu*zy[u].zH,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zi(qZ,qe,qb);
}
void remix(const qE& qc,double qb,int Qv){
qE zh[2];
int run=1+zt(6),QT=0;
for(int u:qc){
if(!zt(run)) QT^=1;
zh[QT].push_back(u);
}
Qr(zh[0],zh[1],qb,Qv);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qh>qj;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z2;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zt(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qh>qj) qP(qW(qc,back,0));
}
for(int it=0;qa.qh>qj&&qz()<qb;++it){
if(!q7.empty()){
zL work(q7);
work.zY(min(qb,qz()+.08),12);
if(qa.qh>qj) bandSearch(q7,4,qb);
if(qa.qh>qj&&qz()<qb)
Qq(q7,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qh<=qj)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q7,qb,0);
}
if(qa.qh<=qj)return;
qE qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?z2[u]:pre[u];
if(!q1.empty()) qs[u]=q1[zt(q1.size())];
}
qE qc=contract(qs,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qE qY=qW(qc,dir,0);
qP(qY);
if(qa.qh<=qj)return;
if(!qY.empty()&&qz()<qb){
zL repair(qY);
repair.zY(min(qb,qz()+.04),8);
}
}
}
}
qE bundles(const qE& Qf,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qd;
double center;
bitset<qy> in,qT,qd;
};
vector<Block> q9(n);
int zU[qy],Qs[qy];
for(int k=0;k<n;++k){
int u=Qf[k];
zU[u]=u;
Qs[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qT=q3[u]; b.qd=succs[u];b.in.set(u);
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
double qK=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zA=qK-.5*(row+col);
double zG=zA+.27*qK+jitter*(z8()-.5);
zG-=.12*abs(Qs[u]-Qs[v])/n;
if(zG>.034) bids.emplace_back(-zG,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qT=pre;x.qd=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q9[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qW(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qy][qy];
static int qw=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qy]={},in[qy]={};
auto w=[&](int u,int v){
Link z=zr[u][v];return z.qq*denom-z.zw*rho;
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
double qn=heat/n;
int Qj[qy]={},Zd=0;
qE qF=ans;
double qT=qa.ze();
static float qp[qy][qy];
double ceilW[qy]={};
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)ceilW[i]=max(ceilW[i],double(qp[i][j]=w(i,j)));
static float qr[qy][qy];
vector<pair<int,int>> touched;
auto zB=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qp[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qF[k-1],v=qF[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qp[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q6=6;
zL QB(ans);
double QE=0;
while(qz()<stop){
double rent=0;
if(QX>1){
qT=QB.value.ze()-QE;
rent=(QX-1)*zb*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zL r=QB;
double zZ=QE,Qb=0;
qE branch;
double zS=-1e90;
double zz=qa.ze();
++tries;++qw;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zt(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zt(2);
double q5=qn*(.3+z8())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zt(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zt(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zt(n+1-l);
if(zt(2))cut+=l;
}
for(int z=op==1?2+zt(14):0;z>0;--z){
int k=1+zt(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qj+qj/800;
r.qv=3;
if(QX>1||(!narrow&&zt(8))){
struct Za{
zL r;
int Qm;
double qv;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Za> qR,QF;
qR.reserve(10);QF.reserve(10);
qR.push_back({QB,cut,QE});
double Qa=.81+.14*z8();
int Qk=4+zt(4);
static int Qc[qy][qy];
for(int z=0;z<min(Qx,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qm=qT-.24/n;
for(int j=0;j<int(qR.size());j++){
auto& qD=qR[j];auto& p=qD.r;
int k=qD.Qm;
Qc[p.at(k-1)][p.at(k)]=qw;
double q8=p.value.ze()-qD.qv;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qw)return;
zj Qg=mode==0?0:zQ(p.qS[b]-p.qS[a],p.qS[d]-p.qS[b]);
if(mode&&p.value.qh+Qg>qj)return;
double q=q8+qp[l][y]+qp[m][t]+qp[h][x]-qp[l][x]-qp[m][y]-qp[h][t]-Qg*zb;
double val=q+Qa*loss(u,v)-rent*(p.value.qh+Qg-QB.value.qh);
if(val+.3*q5<=qm)return;
val+=.3*q5*z8();
if(val<=qm)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qK)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qh+Qg,p.value.qe+zr[l][y]+zr[m][t]+zr[h][x]-zr[l][x]-zr[m][y]-zr[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qD.qv+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zM==num)num=min(num+1,Qk);
while(zM&&top[zM-1].qK<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qm=top[num-1].qK;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qy> F,G;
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
int leftAnchor=p.at(k-1),rightAnchor=p.at(k);
double center=q8-qp[leftAnchor][rightAnchor]-rent*(p.value.qh-QB.value.qh)+.3*q5;
alignas(16) float colRank[56],colGain[56],colTok[56],colFee[56];
for(int y=0;y<B;y++){
int v=b[y],g=p.at(v-1),d=p.at(v);
colRank[y]=v+(v<k?n+1:0);
colGain[y]=double(qp[g][rightAnchor])-qp[g][d]+.5*Qa*max(0.,in[d]);
if constexpr(mode==1){
zv r=p.qS[v]-p.qS[k];colTok[y]=r.zu;colFee[y]=r.zH;
}
}
for(int y=B;y%4;y++)colGain[y]=colTok[y]=colFee[y]=0,colRank[y]=-1;
for(int x=0;x<A;x++){
int u=a[x],g=p.at(u-1),d=p.at(u);
double row=qp[leftAnchor][d]-double(qp[g][d])+.5*Qa*max(0.,out[g])+(1-Qa)*ceilW[g];
__m128 zo=_mm_set1_ps(u+(u<k?n+1:0)),a0,a1;
double safety=2.e-8+3.e-6*(.002+100000.*denom);
if constexpr(mode==1){
zv r=p.qS[u]-p.qS[k];
a0=_mm_set1_ps(r.zu*(zb+rent));a1=_mm_set1_ps(r.zH*(zb+rent));
safety+=.0000007*(zb+rent)*(abs(r.zu)*p.qS[n].zH+abs(r.zH)*p.qS[n].zu);
}
__m128 za=_mm_set1_ps(qm-center-row-safety);
uint64_t candidates=0;
for(int y=0;y<B;y+=4){
__m128 z0=_mm_load_ps(colGain+y);
if constexpr(mode==1)z0=_mm_add_ps(z0,_mm_sub_ps(_mm_mul_ps(a0,_mm_load_ps(colFee+y)),_mm_mul_ps(a1,_mm_load_ps(colTok+y))));
__m128 ok=_mm_and_ps(_mm_cmpgt_ps(_mm_load_ps(colRank+y),zo),_mm_cmpge_ps(z0,za));
candidates|=uint64_t(_mm_movemask_ps(ok))<<y;
}
while(candidates){int y=__builtin_ctzll(candidates);candidates&=candidates-1;join(u,b[y]);}
}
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
if(zq)enumerate(integral_constant<int,0>{});
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QF.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QF.push_back({qR[p.who].r,p.qd,p.tax});
auto& row=QF.back().r;
row.apply(p.m,p.v);
double qK=p.v.ze()-p.tax-rent*(p.v.qh-QB.value.qh);
if(qK>max(zS,qT-.16/n)){zS=qK;branch=row.qG;Qb=p.tax;}
}
if(qa.ze()>zz+1e-12)break;
qR.swap(QF);
}
}else
for(int t=0;t<Qx&&qz()<stop;t++){
zN qk{};
Sol qY;
double high=-1e9,za=-(t?.62:.48)/n;
int qd=-1;
double zg=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zN QV{};
double bias=.019/n;
auto qN=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qw||ban[y][q]==qw)return;
double zA=qp[l][u]+qp[y][q]-qp[l][x]-qp[z][q];
if(b==c)zA+=qp[z][x]-qp[y][u];
else zA+=qp[z][r.qG[b]]+qp[r.qG[c-1]][x]-qp[y][r.qG[b]]-qp[r.qG[c-1]][u];
zv X=r.qS[b]-r.qS[a],Y=r.qS[c]-r.qS[b],Z=r.qS[d]-r.qS[c];
zj dc=zQ(X,Y+Z)+zQ(Y,Z);
zj qh=r.value.qh+dc;
if(qh>r.Ql)return;
double qq=zA-zb*(dc+3*(max(0LL,qh-qj)-max(0LL,r.value.qh-qj)));
if(qq<=za)return;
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
double ql=qq+min(floorGap,weak)*credit+q5*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zg){
third=qt;qt=zg;zg=ql;QV=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zt(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zd)return;
Qj[i]=Zd;zg=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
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
if(zg>-1e8){
double merit=zg+min(bias,.23*(zg-qt+(close?0:zg-third)));
if(merit>high){
high=merit;qk=QV;qY=ins;qd=send;
za=max(za,high-bias-floorGap*credit-q5);
}
}
};
++Zd;
int rad=narrow?17:close?7:zt(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QM,qk.end})ban[r.at(k-1)][r.at(k)]=qw;
auto [a,b,c,d]=qk;
auto qv=[&](int k){return qr[r.at(k-1)][r.at(k)];};
zZ-=qv(a)+qv(b)+qv(d)+(b==c?0:qv(c));
r.apply(qk,qY);
zZ+=qv(a)+qv(a+d-c)+qv(d)+(b==c?0:qv(a+d-b));
if(qa.ze()>zz+1e-12){break;}
if(t>=1&&r.value.qh<=qj&&r.value.ze()-zZ>zS&&r.value.ze()-zZ>qT-.175/n){
zS=r.value.ze()-zZ;Qb=zZ;branch=r.qG;
}
if(r.value.ze()<zz-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zC(ans,r.qG,zt(2),stop);
bool win=qa.ze()>zz+1e-12;
if(win){zW=0;q6=max(6,q6-2);}
else if(++zW%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qT?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qF=ans;QB=zL(ans);QE=zB(ans);qT=qa.ze()-QE;
}else if(zS+Qb>zz-.86/n&&zS>qT+drift*log(z8())){
qF=move(branch);qT=zS;QE=Qb;QB=zL(qF);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zt(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QE=zB(qF);qT=QB.value.ze()-QE;
}
}
reset();
}
void search(){
if(QJ()){Qo=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qz()+.75,zI*.35));
if(!qi) QD(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=hard-.02;
if(range>=n*95&&(qi||zq))qf=min(qf,qz()+.61);
if(qa.qh>qj) rescue(hard);
if(qa.qh>qj||qz()>=qf)return;
QS();
if(qi){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zq){
for(int t=0;t<3&&!Qo&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qP(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qo)return;
zL Zc(ans);
Zc.zY(min(qf,qz()+.14),16);
if(zq&&qi) zJ(min(qf,qz()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zS=!qi&&z3<75*n;
qE Qi=q7;
if(!qi&&z5.qh<qj-qj/200){
for(int q4=0;q4<4&&qz()<qf*.13;++q4){
qE qc=bundles(q4<2?q7:ans,.02+q4*.019,q4%2);
if(eval(qc).qh>qj)continue;
zL zx(qc);
qP(qc);
zx.zY(min(qf,qz()+.023),5);
zC(ans,zx.qG,q4%2,min(qf,qz()+.012));
}
}
double QY=qa.ze();
int zW=0;
for(int qo=0;qz()<qf;++qo){
if(qa.ze()>QY+1e-8){QY=qa.ze();zW=0;}
else ++zW;
if(zW>=5&&qz()>.94&&(n<=68||z3<=9*n))break;
bool qX=!zq&&z5.qh>=qj-qj/200;
if(zS&&!qX&&qz()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qk=min(qo%3==0?620:470,148000/n);
qE zx=Qq(ans,w,Qk,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zx).qh<=qj){
zL tune(zx);
tune.zY(min(qf,qz()+.03),5);
}
}
if(!qi&&qz()<qf){
int w=qX?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qX?.25:.12)));
}
if(qX&&!qi&&qz()<qf){
int qB=qo%3==0?14:qo%3==1?21:10;
int qx=min(520,106000/n);
Qq(qo%3==0?q7:ans,qB,qx,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qo&&!qi){
double qb=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zq&&qi&&qo) zJ(min(qf,qz()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qX||qi||qo>4)){
qE qt=(!qX&&!qi)?
bundles(q7,.1,zt(2)):qW(q7,zt(2),.6+z8()*2.);
Sol v=eval(qt);
if(v.qh<=qj){
qP(qt);
qc=move(qt);
} else if(qX) qc=q7;
}
if(qo&&qi&&qo%3==1){
qE qt=matching(max(1,Q+qa.qe.qq),zq?0.:5.,.02*z8(),min(qf,qz()+.12));
if(eval(qt).qh<=qj){
qP(qt);
qc=move(qt);
}
}
zL work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zq&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qi) slice*=.45;
if(zS&&!qX) slice*=.68;
double reserve=qi?0.:.10;
Zb(work,min(qf-reserve,qz()+slice),qo);
if(!qi&&qz()<qf){
double qb=min(qf,qz()+.050);
zC(ans,work.qG,qo&1,qb);
zC(ans,Qi,!(qo&1),qb);
zC(ans,old,qo&1,qb);
Qi=work.qG;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zL polish(ans);
polish.zY(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qh<=qj)Zg(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
