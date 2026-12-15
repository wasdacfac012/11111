#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zd = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qy = 501;
constexpr zd INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zI = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zs(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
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
zd qT(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zd value=0;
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
} zr;
struct Link{
int qq=0,zv=0;
Link operator+(Link b) const{ return{qq+b.qq,zv+b.zv}; }
Link operator-(Link b) const{ return{qq-b.qq,zv-b.zv}; }
};
struct zo{
zd zt=0,zH=0;
zo operator+(zo b) const{ return{zt+b.zt,zH+b.zH}; }
zo operator-(zo b) const{ return{zt-b.zt,zH-b.zH}; }
};
zd zM(zo a,zo b){ return b.zt*a.zH-a.zt*b.zH; }
int n,Q,Lo[qy],Hi[qy];
zd qj,zi;
double zm;
zo zx[qy];
Link zq[qy][qy];
qE pre[qy],z1[qy],topo;
bitset<qy> q2[qy],succs[qy];
bool qh=true,zp=true;
struct Sol{
zd qi=INF;
Link qe;
double zc() const{
return log(max(1e-100,double(Q+qe.qq))) - qi*zm - qe.zv*rho;
}
bool beats(const Sol& qt) const{
if(qi==INF)return false;
if(qi>qj||qt.qi>qj)return qi<qt.qi;
return zc()>qt.zc()+1e-13;
}
};
Sol qa,z4;
qE ans,q7;
bool readProblem(){
n=zr.qT();
if(n<1||n>=qy)return false;
zd Q4=zr.qT();
qj=zr.qT();
zm=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qT(true);
zx[i]={zr.qT(),zr.qT()};
zi+=Q4*zx[i].zH+zr.qT()*zx[i].zt;
if(zM(zx[i],zx[0])) zp=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qq=zr.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zv=zr.qT(true);
int m=zr.qT();
qh=(m==0);
while (m--){
int u=zr.qT()-1,v=zr.qT()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qO(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qT()-1;
Hi[u]=zr.qT()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qO[u]=pre[u].size();
if(!qO[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q2[u].count()));
for(int v:z1[u]){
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
Sol eval(const qE& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
zd context=0;
bitset<qy> Qi;
int za=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qi+=context*zx[u].zH;
context+=zx[u].zt;
value.qe=value.qe+zq[za][u];
za=u;
}
return value;
}
void qP(const qE& qc){
Sol v=eval(qc);
if(v.qi<z4.qi){
z4=v;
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
vector<zd> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qu[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q6[qA]=q6[qA&(qA-1)]+zx[__builtin_ctz(qA)].zt;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qu[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q6[qA]*zx[u].zH);
}
}
qE zA;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qu[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qd]+q6[qA]*zx[u].zH){
zA.push_back(u);
qA=qd;
break;
}
}
}
qP(zA);
if(n>11)return false;
zA.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qS)->void{
if((++calls&4095)==0&&qz()>zI*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qP(zA);
return;
}
for(int s=qu[zA.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qd=z3|(1<<u);
zd qi=cur.qi+q6[z3]*zx[u].zH;
if(qI[u]&~z3||qi+tail[qd]>qj)continue;
zA.push_back(u);
visit(visit,qd,{qi,cur.qe+zq[qS][u]},u);
zA.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qV(const qE& hint,bool qg,double focus){
vector<int> Qd(n),rel(n),QF(n),qO(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qd[u]=qg?n-1-Lo[u]:Hi[u];
++QF[Qd[u]];
qO[u]=(qg?z1[u]:pre[u]).size();
}
for(int i=0,zB=0;i<n;++i){
zB+=QF[i];
QF[i]=i+1-zB;
}
qE result;
int za=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double ql=-1e100;
for(int u=0;u<n;++u){
if(qO[u]||rel[u]>i||Qd[u]>bound)continue;
Link zQ=qg?zq[u][za]:zq[za][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qq/qn-rho*zQ.zv)+.04*z8());
if(bid>ql){ql=bid;pick=u;}
}
if(pick<0)return{};
qO[pick]=-1;
for(int v:(qg?pre[pick]:z1[pick])) --qO[v];
for(int j=i+1;j<Qd[pick];++j) --QF[j];
result.push_back(pick);
za=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qs(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qw)->bool{
for(int v:(qg?pre[u]:z1[u])) if(Qc[v]!=qw){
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
vector<zo> size(zx,zx+n);
vector<qE> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qE qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zd zz=u<0?0:zM(size[u],size[v]);
if(u<0||(qg?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qU:q9[qs[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qU.begin(),qU.end());
return qU;
}
void Qq(const qE& a,const qE& b,double zl,int Qu){
if(a.empty()||b.empty()||qz()>=zl)return;
const qE* zg[2]={&a,&b};
int QS[qy],where[qy],qI[qy]={};
int count[2]={int(a.size()),int(b.size())};
zd zt[2][qy]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zg[s])[j];
QS[u]=s;
where[u]=j;
zt[s][j+1]=zt[s][j]+zx[u].zt;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zB=(count[0]+1)*stride;
struct Step{ zd qH; int u,to; };
struct Cell{
zd low=INF;
Step move[2];
int qO=0;
};
vector<Cell> grid(zB);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zN=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zg[s])[index],to=at+(s?1:stride);
if(zN<Lo[u]||zN>Hi[u]||qI[u]>zN-index||grid[to].low==INF)continue;
zd qp=zx[u].zH*(zt[0][i]+zt[1][j])+grid[to].low;
state.low=min(state.low,qp);
state.move[state.qO++]={qp,u,to};
}
for(int k=0;k<state.qO;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zd Qv=qj-zi-grid[0].low;
qE qc;
for(int at=0;at!=zB-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qv<0)return;
vector<array<double,2>> value(zB);
double zG=1,low=1,high=0;
for(int it=0;it<Qu&&qz()<zl;++it){
double qn=max(1,Q+qa.qe.qq);
auto zQ=[&](int u,int v){ return zq[u][v].qq/qn-zq[u][v].zv*rho; };
for(int at=zB-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qO;++k){
const Step& x=cell.move[k];
const auto& ze=grid[x.to];
double future=ze.qO ? -1e100:0.;
for(int h=0;h<ze.qO;++h)
future=max(future,zQ(x.u,ze.move[h].u)+value[x.to][h]);
value[at][k]=future-zG*x.qH*zm;
}
}
int za=n;
zd qL=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zB-1;){
auto& cell=grid[at];
int k=0;
if(cell.qO==2){
k=value[at][1]+zQ(za,cell.move[1].u)>value[at][0]+zQ(za,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
za=x.u;
qc.push_back(za);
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
bool weave(qE zn,const qE& qd){
int a[3][qy],l[3]={},id[qy],at[qy],need[qy][3]={};
zd sum[3][qy]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zx[u].zt;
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
zd t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &ql=dp[z%M][i];ql=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qn-e.zv*rho;
if(d>ql){ql=d;from[z][i]=j;}
}
ql-=(t-zx[u].zt)*zx[u].zH*zm*zH;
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
if(r.qi>qj){zH*=10;continue;}
if(zH>1)return false;
if(qn==Q+r.qe.qq)return true;
qn=max(1,Q+r.qe.qq);
}
return false;
}
double qJ[2][qy],QW=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double za){
double QY[2][qy]={};
for(int h=0;h<Qu&&qz()<za;h++){
int a=h&1;
for(int i=0;i<n;i++){
double ql[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QY[1-a][j];
if(q<=ql[9])continue;
int k=9;
while(k&&q>ql[k-1])ql[k]=ql[k-1],k--;
ql[k]=q;
}
double v=ql[9];
for(int k=8;k>=0;k--)v+=(ql[k]-v)*Qx;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qJ,QY,sizeof QY);
}
void braid(qE zn,const qE& qd,int qx,double zH,double qb,bool rev,double Q2){
int m=zn.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qy],id[qy],Qd[qy],Qo[qy],Qt[qy]={};
qE zg[96];
zo suf[qy];
for(int i=0;i<m;i++){
auto& l=zg[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int za=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=za;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zo a=zx[u];if(rev)swap(a.zH,a.zt);
suf[u]=suf[za]+a;Qt[u]=Qt[za]+1;za=u;
}
}
static zd D[qy][qy],qH[qy][qy];
static double link[qy][qy];
double qn=max(1,Q+max(qa.qe.qq,60000*(n-1)));
zd q8=zi;
for(int i=0;i<m;i++)for(int u:zg[i]){
q8+=(suf[u].zt-suf[nx[u]].zt)*suf[nx[u]].zH;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q2[x])[y]||Qo[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zt-suf[nx[x]].zt)*suf[y].zH;
};
zd x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
q8+=D[zg[i][0]][zg[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qq/qn-e.zv*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q2[j][i]:q2[i][j])||Qo[i]+1>Qd[j]||Qo[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qy][qy],Z[qy][qy],P[qy][qy];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zm*n*zH;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q2[p])[q]||Qo[p]+1>Qd[q]||Qo[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zg[i].size())-1;a>=0;a--)for(int b=int(zg[j].size())-1;b>=0;b--){
int u=zg[i][a],v=zg[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qS,za;zd qp;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qx*n);
State first{};first.alt=nil;first.top={0,-1,n,q8};
for(int i=0;i<m;i++)first.Qz[i]=zg[i][0];
vector<State> qR(1,first),zR;
int size=1;while(size<2*m*qx)size*=2;
vector<int> qw(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qx);
uint64_t QO[qy],zw=67438199;
for(int i=0;i<n;i++){zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;QO[i]=zw;}
double Zd=zH*zm;
double bias[qy];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q2/n;
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qR.size());s++){
const auto& p=qR[s];auto a=p.Qz;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qg!=-1||Qd[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zd c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qp+c<=qj?p.top.val+link[p.top.za][u]:-1e90;
double y=p.alt.qp+c<=qj?p.alt.val+link[p.alt.za][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qS,u,q.qp+c};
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
zR.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zR[j];
t=qR[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->za});e->qS=hist.size()-1;
}
}
qR.swap(zR);
}
for(auto e:{qR[0].top,qR[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qS;k>=0;k=hist[k].qS)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QI(){
qE qm=topo;
stable_sort(qm.begin(),qm.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qV(qm,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qE qs=cover();
qE qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qs[u]<0) zn.push_back(u);
else qd[qs[u]]=u;
}
if(zn.size()==1)return qa.qi<=qj;
if(zn.size()==3&&weave(zn,qd))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zn.size();
int qx=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zn,qd,z?qx:qx/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qE zg[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) zg[s].push_back(u);
Qq(zg[0],zg[1],min(zI*.65,qz()+.25),22);
}
if(zp)return false;
qE z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zI*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q0=back?z1[u]:pre[u];
for(int p:q0){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qP(qV(qc,back,0));
qP(qV(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(qm.begin(),qm.end(),[](int x,int y){return zM(zx[x],zx[y])>0;});
qP(qV(qm,false,0));
qP(qV(qm,true,0));
return false;
}
bool Qn=false;
qE matching(double qn,double zH,double noise,double qb,const vector<qE>& pieces={}){
const bool q1=!pieces.empty();
int m=q1?int(pieces.size()):n+1;
auto expand=[&](const qE& qd){
qE qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q1) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qp=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qp(u,v)=1e10;continue;}
if(q1){
Link e=zq[pieces[u].back()][pieces[v].front()];
qp(u,v)=rho*e.zv-e.qq/qn;
continue;
}
double w=rho*zq[u][v].zv-zq[u][v].qq/qn;
if(u<n&&v<n){
if(q2[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zH*max(0LL,-zM(zx[u],zx[v]))*zm;
}
qp(u,v)=w+noise*z8()/n;
}
vector<int> zU(m,-1),qd(m,-1),qS(m);
vector<double> zj(m),qC(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zu=1e70)->bool{
fill(qC.begin(),qC.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zE=-1;
double QK=0;
while (u!=-1){
double q8=u==QH?0:QK-qp(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=q8+qp(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qC[j]){
qC[j]=d;
qS[j]=u;
}
if(v<0||qC[j]<qC[v]||(qC[j]==qC[v]&&zU[j]<0)) v=j;
}
if(v<0||qC[v]>1e60||qC[v]>zu+1e-12)return false;
QK=qC[v];
done[v]=1;
zE=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qC[j]-QK;
while (zE>=0){
u=qS[zE];
zU[zE]=u;
swap(qd[u],zE);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qb)return{};
if(!augment(row))return{};
}
if(zp&&zH==0&&noise==0&&qn==Q+qa.qe.qq){
double internal=0;
if(q1) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zq[qc[i-1]][qc[i]];
internal+=rho*e.zv-e.qq/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qw)->void{
if(qz()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qp(i,qd[i]);
double Q1=log(qn)-1.+Q/qn-sum-z4.qi*zm;
if(Q1<=qa.zc()+1e-12)return;
vector<int> cycle;
bitset<qy> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qi[u];u=qd[u]){
Qi.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qP(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zj;
int QN=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zu=qp(u,v)-zj[v]+Q1-qa.zc();
if(augment(u,zu)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zj=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q1&&leafBound<=qa.zc()+1e-11)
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
auto qN=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q3.push({qp(u,y)+qp(v,x)-qp(u,x)-qp(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zk>1){
if(qz()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zk;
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
int size=min(n-1,25+zs(min(n,120)));
int center=zs(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zq[u][v].qq/qn-rho*zq[u][v].zv);};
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
bitset<qy> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qP(matching(qn,0.,0.,min(qb,qz()+.014),QP));
}
}
struct Node{
zd zt,zX;
int begin,end;
};
struct Edge{
int u,to;
zd qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.zc()+1e-11;
}
void zh(vector<Node>& qY,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QM=[&](const qE& zA,zd=INF){
if(qM) qP(qE(zA.rbegin(),zA.rend()));
else qP(zA);
};
int end=qY.size()-1;
qY[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qD=qY[i];
int qP=qD.begin;
for(int j=qD.begin;j<qD.end;++j){
Edge x=qe[j];
if(qY[x.to].zX==INF)continue;
x.qH+=qY[x.to].zX;
qD.zX=min(qD.zX,x.qH);
qe[qP++]=x;
}
qD.end=qP;
for(int j=qD.begin;j<qD.end;++j) qe[j].qH-=qD.zX;
}
if(qY[0].zX>=INF)return;
const zd Qk=qj-zi-qY[0].zX;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QM(qc,qj-Qk);
if(Qk<0)return;
vector<zd> QG(qY.size(),INF);
QG[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qD=qY[i];
int begin=qD.begin;
qD.begin=z3;
if(QG[i]<=Qk) for(int j=begin;j<qD.end;++j){
Edge x=qe[j];
zd qp=QG[i]+x.qH;
if(qp>Qk)continue;
QG[x.to]=min(QG[x.to],qp);
qe[z3++]=x;
}
qD.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zd lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qq);
auto zD=[&](int u,int v){
if(qM) swap(u,v);
return zq[u][v].qq/qn-rho*zq[u][v].zv;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qD=qY[i];
for(int j=qD.begin;j<qD.end;++j){
Edge& x=qe[j];
const auto& dest=qY[x.to];
double ql=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
ql=max(ql,qe[p].value+zD(x.u,qe[p].u));
x.value=ql-lambda*zm*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zd zP=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qD=qY[i];
int Qm=qD.begin;
double ql=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zD(prevJob,qe[p].u);
if(d>ql){ql=d;Qm=p;}
}
const auto& x=qe[Qm];
zP+=x.qH;
qq+=zD(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zd left=Qk;
qc.clear();
int za=n;
for(int i=0;i!=end;){
const Node& qD=qY[i];
int Qm=-1;
double ql=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zD(za,qe[p].u);
if(d>ql&&qe[p].qH<=left){
ql=d;
Qm=p;
}
}
auto& x=qe[Qm];
qc.push_back(x.u);
left-=x.qH;
za=x.u;
i=x.to;
}
QM(qc,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+qq
+zm*(double(Qk)-qj-lambda*zP+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Qk&&(lambda==1||zP==Qk) &&
qn!=max(1,Q+qa.qe.qq)&&pass<4){
qn=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Qk){
lo=lambda; lowGain=qq; lowCost=zP;
} else{
hi=lambda; highGain=qq; highCost=zP;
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
if(lambda<=1||qz()>=qb||Qk==0||qn<=1)return;
const double qZ=log(qn)-1.+Q/qn-(qj-Qk)*zm;
double zE=qa.zc()-qZ;
struct Label{ double zD; zd money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qD,int qS,zd cash,double qK)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qD==end){
if(qK>zE+1e-12){
QM(qc);
zE=qa.zc()-qZ;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qY[qD].begin;p<qY[qD].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zD(qS,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zm<=zE+1e-12)continue;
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
zd rest=cash-x.qH;
double zF=qK+zD(qS,x.u)-x.qH*zm;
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
qc.push_back(x.u);
go(go,x.to,x.u,rest,zF);
qc.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QB(double qb){
using Set=bitset<qy>;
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
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qy];
uint64_t zw=913187;
for(int u=0;u<n;++u){
zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;
hashes[u]=zw;
}
vector<Prefix> qR(1),zR;
vector<Node> qY(1,{0,INF,0,0});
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
int QT=qY.size();
for(const auto& p:qR){
if((q8&255)==0&&(qz()>qb||qe.size()>680000||qY.size()>240000))return;
qY[q8].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z3[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(q2[u]&~p.z3).any())continue;
if(++branches>30)return;
Set add=p.z3;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qw[h]==k&&zR[table[h]].z3!=add) h=(h+1)&65535;
if(qw[h]!=k){
if(zR.size()>=25000)return;
qw[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
qY.push_back({qY[q8].zt+zx[u].zt,INF,0,0});
}
qe.push_back({u,QT+table[h],qY[q8].zt*zx[u].zH,0});
}
qY[q8].end=int(qe.size());
++q8;
}
if(zR.empty())return;
qR.swap(zR);
}
if(qz()<qb&&qR.size()==1) zh(qY,qe,qb,false,true);
}
struct zO{
int Q0,Q5,QL,end;
};
struct zL{
qE qG;
int zN[qy];
zo q3[qy];
Sol value;
double qv=0;
zd Qk;
explicit zL(qE zA):qG(move(zA)),value(eval(qG)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zN[u]=k;
q3[k+1]=q3[k]+zx[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q7(zO m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zN[v]>=b&&zN[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zN[v]>=b&&zN[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qG[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qG[k]])return false;
}
return true;
}
double test(zO m,double qk,Sol& qX,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qk;
if(!qh&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qk;
zd z5=0;
if(!zp){
zo left=q3[b]-q3[a],middle=q3[c]-q3[b],right=q3[d]-q3[c];
z5=zM(left,middle+right)+zM(middle,right);
}
zd qi=value.qi+z5;
if(qi>Qk)return qk;
int Qz=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zz=zq[Qz][u]+zq[y][tail]-zq[Qz][x]-zq[v][tail];
if(b==c) zz=zz+zq[v][x]-zq[y][u];
else{
int f=qG[b],l=qG[c-1];
zz=zz+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=z5*zm+rho*zz.zv;
if(qi>qj||value.qi>qj)
charge+=qv*zm*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int q8=Q+value.qe.qq;
double gainChange=0;
if(zz.qq){
if(q8>0&&q8+zz.qq>0){
double r=double(zz.qq)/q8;
if(r-charge<=qk)return qk;
gainChange=log1p(r);
} else gainChange=zz.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qk||(!QJ&&!Q7(m)))return qk;
qX={qi,value.qe+zz};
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
if(value.beats(qa)||value.qi<z4.qi) qP(qG);
}
void zY(double qb,int sweeps){
Qk=max(qj,value.qi);
qv=value.qi>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zs(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qb)return;
double qk=1e-13;
Sol qX;
zO ql{};
auto consider=[&](zO m){
Sol zF;
double d=test(m,qk,zF);
if(d>qk){
qk=d;
ql=m;
qX=zF;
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
if(ql.end){
apply(ql,qX);
Qk=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qy],inE[qy];
void QR(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qz()<1.14;
if(pr&&!zp&&qj>=z4.qi&&qj-z4.qi<=qj/82)
QW=clamp(.047*qj/(qj-z4.qi+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qn=max(qn*.8,double(Q+qa.qe.qq));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zM(zx[i],zx[j])>0;});
int loc[qy];
zo cum[qy];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zx[s[i]];}
static float qm[qy][qy];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zv-zq[i][j].qq/qn;
if(!zp){
zo p=zx[i]+zx[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zM(zx[s[k]],p)>0) l=k+1;
else h=k;
}
zd d=zM(zx[s[a]],cum[l]-cum[a+1])+zM(cum[b]-cum[l],zx[s[b]]);
if(loc[i]>loc[j])d+=zM(zx[j],zx[i]);
z+=d*zm*.95*QW;
}
qm[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any()?0.:-double(qm[i][j]);},zp?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qm[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any())continue;
ranks.emplace_back(qm[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zO propose(const zL& qc){
int i=zs(n),j=0;
unsigned kind=zs(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zs(wanted.size()),zs(wanted.size()));
j=qc.zN[wanted[z7]];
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
int qB=min(n,kind<11?13:49);
j=i+zs(2*qB+1)-qB;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z2=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zs(min(z2/2,8));
int right=zs(2)?left:1+zs(min(z2-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zs(min(z2-1,12));
int k=zs(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zL& r,double temp){
int i=zs(n);
int len=1;
if(zs(3)) len+=zs(min(n-i,zs(3)?4:14));
int e=i+len;
const qE& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zN[p]<i) lo=max(lo,r.zN[p]+1);
for(int s:z1[u]) if(r.zN[s]>=e) hi=min(hi,r.zN[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zQ=[&](int a,int b){
return zq[a][b].qq*slope-zq[a][b].zv*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zo load=r.q3[e]-r.q3[i];
double zb[qy];
zd spare=r.Qk-r.value.qi;
zb[i]=insert(r.at(i-1),r.at(e));
double ql=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zd qp=zM(r.q3[i]-r.q3[j],load);
zb[j]=qp<=spare?insert(r.at(j-1),u)-qp*zm:-1e80;
ql=max(ql,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zd qp=zM(load,r.q3[j+len]-r.q3[e]);
zb[j]=qp<=spare?insert(u,r.at(j+len))-qp*zm:-1e80;
ql=max(ql,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>ql) sum+=exp((zb[j]-ql)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z8()*sum)-zb;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zC(qE a,qE b,bool qg,double qb){
if(a==b||qz()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qy],ib[qy];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qR(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qy]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int qZ=qY.size();
qd.clear();
for(auto Q6:qR){
int x=Q6.x,y=Q6.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zN=qg?n-1-k:k;
if(zN<Lo[u]||zN>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zo q4=zx[u];
if(qg) swap(q4.zt,q4.zH);
if(index[i]<qZ){
index[i]=int(qY.size());
qY.push_back({qY[at].zt+q4.zt,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zt*q4.zH,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qd.empty())return;
qR.swap(qd);
}
zh(qY,qe,qb,qg);
}
void bridge(zL& r,double temp){
int k=zs(n),u=r.qG[k];
bool qg=zs(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zs(adj.size()),zs(adj.size()))],j=r.zN[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO ql{};
Sol pick;
double zI=temp*log(z8());
auto qN=[&](zO m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;ql=m;pick=val;}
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
if(ql.end) r.apply(ql,pick);
}
void Za(zL& qU,double qb,int qo){
double begin=qz();
if(qb<=begin)return;
bool qW=!zp&&z4.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zp&&qh) heat*=.48;
if(!zp&&qh&&!qo) heat=.094/n;
if(!qW&&!zp&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qU.qG;
qU.Qk=qW&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zp?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qW){
qE qa=ans;
zC(qa,qU.qG,qo&1,min(qb,qz()+.006));
zC(checkpoint,qU.qG,!(qo&1),min(qb,qz()+.006));
checkpoint=qU.qG;
nextJoin+=.16;
}
qU.qv=5+200*t*t*t;
if(t>.83&&qU.value.qi>qj) qU=zL(ans);
if(t>.83) qU.Qk=qj;
if(!qW&&!zp){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QV(qU,temp*.92);
}
for(int q4=0,zB=qW||zp?1024:448;q4<zB;++q4){
zO move=propose(qU);
if(!move.end)continue;
Sol qX;
double zu=temp*log(z8());
if(qU.test(move,zu,qX)>zu) qU.apply(move,qX);
}
}
}
qE Qp(qE ref,int qB,int qx,bool qM,double zH,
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
const Link& e=qM?zq[v][u]:zq[u][v];
return n*(e.qq/qn-rho*e.zv);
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
(qM?q2[v][u]:q2[u][v]))continue;
double z=worth(u,v)-((q4&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q4&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q1((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q1[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Ze{int u,zf;};
struct End{double qK;int u,zf;};
struct Group{zK qA;End ql,qt;};
vector<Ze> history;
history.reserve(2*qx*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zK(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qx*(4*qB+8)) size*=2;
vector<int> QZ(size,-1),qw(size,-1);
vector<zK> keys(size);
qd.reserve(qx*(qB+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,ze;};
vector<Proposal> list;
vector<int> zV;
int Qe=0;
if(zT){
qY.reserve(n*qx+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qx*4));
list.reserve(qx*(qB+2));
zV.resize(qx*(qB+2)+1);
}
const double Zd=(qM?-1.:1.)*n*zH*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zK need[64]={},zl[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zl[max(0,Qd[u]-k)]|=zK(1)<<p;
for(int a:(qM?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zK z0=full&~g.qA;
zK qu=z0&released;
if(!(g.qA&1)) qu&=1;
for(int d=0;d<qB&&qu;++d){
zK Ql=z0&zl[d];
if(__builtin_popcountll(Ql)>=d+1){qu&=Ql;break;}
}
if(!qu)continue;
const double* a=&q1[g.ql.u*(n+1)];
const double* b=&q1[g.qt.u*(n+1)];
zo crossed;
while (qu){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zK bit=zK(1)<<p;
z0^=bit;
if(qu&bit){
qu^=bit;
if(!(need[p]&~g.qA)){
double s=g.ql.qK+a[u],t=g.qt.qK+b[u];
double value=max(s,t)-Zd*zM(crossed,zx[u]);
if(k==n-1) value+=q1[u*(n+1)+n];
End end{value,u,s>=t?g.ql.zf:g.qt.zf};
zK ze=(g.qA|bit)>>1;
int h=int((ze*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&qd[QZ[h]].qA!=ze) h=(h+1)&(size-1);
if(qw[h]!=k){
qw[h]=k;
keys[h]=ze;
QZ[h]=int(qd.size());
qd.push_back({ze,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qK>e.ql.qK){e.qt=e.ql;e.ql=end;}
else if(end.qK>e.qt.qK) e.qt=end;
}
if(zT) list.push_back({Qe+int(&g-qF.data()),u,QZ[h]});
}
}
crossed=crossed+zx[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qx){
nth_element(qd.begin(),qd.begin()+qx,qd.end(),
[](const Group& a,const Group& b){return a.ql.qK>b.ql.qK;});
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
int qZ=qY.size();
qY.resize(qZ+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qw[h]!=k)return{};
zV[QZ[h]]=qZ+i;
}
int it=0;
for(int j=Qe;j<qZ;++j){
Node& qD=qY[j];
qD.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.ze];
if(to<0)continue;
int u=x.u;
zo q4=zx[u];
if(qM) swap(q4.zt,q4.zH);
qY[to].zt=qD.zt+q4.zt;
qe.push_back({u,to,qD.zt*q4.zH,0});
}
qD.end=qe.size();
}
Qe=qZ;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zf});
e.zf=int(history.size())-1;
};
save(g.ql);
if(g.qt.qK>-1e75) save(g.qt);
}
qF.swap(qd);
}
qE qc;
for(int i=qF[0].ql.zf;i>=0;i=history[i].zf) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qP(qc);
if(zT&&qz()<qb) zh(qY,qe,qb,qM);
return qc;
}
void bandSearch(qE q8,int w,double qb){
if(qz()>=qb||q8.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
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
int nextLayer=qY.size();
qd.clear();
unsigned qu=0;
for(int i=max(0,left);i<=right;++i){
int u=q8[i];
if(Lo[u]<=k&&k<=Hi[u]) qu|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zd zt=qY[id].zt;
unsigned q0=(qA&1)?qu&~qA:qu&1;
for(;q0;q0&=q0-1){
int j=__builtin_ctz(q0);
if(qI[j]&~qA)continue;
int u=q8[left+j],ze=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(ze)>>w)>(w==7?2:1))continue;
if(lookup[ze]<nextLayer){
lookup[ze]=qY.size();
qY.push_back({zt+zx[u].zt,INF,0,0});
qd.push_back(ze);
}
qe.push_back({u,lookup[ze],zt*zx[u].zH,0});
}
qY[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(qY,qe,qb);
}
void remix(const qE& qc,double qb,int Qu){
qE zg[2];
int run=1+zs(6),QS=0;
for(int u:qc){
if(!zs(run)) QS^=1;
zg[QS].push_back(u);
}
Qq(zg[0],zg[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qY=back?pre:z1;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zs(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qi>qj) qP(qV(qc,back,0));
}
for(int it=0;qa.qi>qj&&qz()<qb;++it){
if(!q7.empty()){
zL work(q7);
work.zY(min(qb,qz()+.08),12);
if(qa.qi>qj) bandSearch(q7,4,qb);
if(qa.qi>qj&&qz()<qb)
Qp(q7,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q7,qb,0);
}
if(qa.qi<=qj)return;
qE qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q0=back?z1[u]:pre[u];
if(!q0.empty()) qs[u]=q0[zs(q0.size())];
}
qE qc=contract(qs,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qE qX=qV(qc,dir,0);
qP(qX);
if(qa.qi<=qj)return;
if(!qX.empty()&&qz()<qb){
zL repair(qX);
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
bitset<qy> in,qS,qd;
};
vector<Block> q9(n);
int zU[qy],Qr[qy];
for(int k=0;k<n;++k){
int u=Qf[k];
zU[u]=u;
Qr[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qS=q2[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zq[u][v].qq/max(1.,Q+88000.*(n-1))-zq[u][v].zv*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qK=Qs(u,v);
double row=out[0]==v&&out.size()>1?Qs(u,out[1]):Qs(u,out[0]);
double col=in[0]==u&&in.size()>1?Qs(in[1],v):Qs(in[0],v);
double zz=qK-.5*(row+col);
double zG=zz+.27*qK+jitter*(z8()-.5);
zG-=.12*abs(Qr[u]-Qr[v])/n;
if(zG>.034) bids.emplace_back(-zG,u,v);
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
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qS=pre;x.qd=z1;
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
return qV(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qy][qy];
static int qw=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qy]={},in[qy]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qq*denom-z.zv*rho;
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
int z2=0; for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
bool narrow=z2<n*100;
double qn=heat/n;
int Qi[qy]={},Zc=0;
qE qF=ans;
double qS=qa.zc();
static float qp[qy][qy];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qp[i][j]=w(i,j);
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
zL QE(ans);
double QC=0;
while(qz()<stop){
double rent=0;
if(QW>1){
qS=QE.value.zc()-QC;
rent=(QW-1)*zm*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zL r=QE;
double zZ=QC,Qb=0;
qE branch;
double zS=-1e90;
double zy=qa.zc();
++tries;++qw;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zs(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zs(2);
double q5=qn*(.3+z8())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zs(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zN[list[zs(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zs(n+1-l);
if(zs(2))cut+=l;
}
for(int z=op==1?2+zs(14):0;z>0;--z){
int k=1+zs(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qj+qj/800;
r.qv=3;
if(QW>1||(!narrow&&zs(8))){
struct Q9{
zL r;
int Ql;
double qv;
};
struct Pick{
zO m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Q9> qR,QD;
qR.reserve(10);QD.reserve(10);
qR.push_back({QE,cut,QC});
double Qa=.81+.14*z8();
int Qj=4+zs(4);
static int Qc[qy][qy];
for(int z=0;z<min(Qw,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qk=qS-.24/n;
for(int j=0;j<int(qR.size());j++){
auto& qD=qR[j];auto& p=qD.r;
int k=qD.Ql;
Qc[p.at(k-1)][p.at(k)]=qw;
double q8=p.value.zc()-qD.qv;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qw)return;
zd z5=mode==0?0:zM(p.q3[b]-p.q3[a],p.q3[d]-p.q3[b]);
if(mode&&p.value.qi+z5>qj)return;
double q=q8+qp[l][y]+qp[m][t]+qp[h][x]-qp[l][x]-qp[m][y]-qp[h][t]-z5*zm;
double val=q+Qa*loss(u,v)-rent*(p.value.qi+z5-QE.value.qi);
if(val+.3*q5<=qk)return;
val+=.3*q5*z8();
if(val<=qk)return;
int zN=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zN=r;break;}
if(zN<num&&val<=top[zN].qK)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+z5,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qD.qv+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zN==num)num=min(num+1,Qj);
while(zN&&top[zN-1].qK<val){top[zN]=top[zN-1];zN--;}
top[zN]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qk=top[num-1].qK;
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
add(p.zN[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
add(1+p.zN[v],false);
if(B-r>=(z?10:15))break;
}
auto join=[&](int u,int v){
if(k<u&&u<v)push(k,u,v);
else if(u<v&&v<k)push(u,v,k);
else if(v<k&&k<u)push(v,k,u);
};
if(!z&&tries%4==1){
struct Y{int j;double g;zo r;};
Y col[qy];
int N=n+1;
int u=p.at(k-1),v=p.at(k);
double bound=q8-qp[u][v]+.3*q5+(1.-Qa)*100000.*denom+1.5e-8;
double tax=zm+rent;
for(int i=1;i<N;i++){
int j=(i+k)%N,l=p.at(j-1),r=p.at(j);
col[i]={j,qp[l][v]-double(qp[l][r])+.5*Qa*max(0.,in[r]),p.q3[j]-p.q3[k]};
}
for(int y=n;y>1;){
int t=y;
while(t>1&&y-t<15&&col[t-1].j<col[t].j)t--;
double mx=-1e12;
for(int i=t;i<=y;i++)mx=max(mx,col[i].g);
for(int i=1;i<y;i++){
int x=col[i].j,l=p.at(x-1),r=p.at(x);
double F=bound+double(qp[u][r])-qp[l][r]+.5*Qa*max(0.,out[l]);
zo a=col[i].r;
if constexpr(mode==1){
zo e=col[t].r,h=col[y].r;
zd minD=(a.zH<0?h.zt:e.zt)*a.zH-a.zt*(a.zt<0?e.zH:h.zH);
if(F+mx-minD*tax<=qk)continue;
}else if(F+mx<=qk)continue;
for(int j=max(t,i+1);j<=y;j++){
zd z5=mode==0?0:zM(a,col[j].r);
if(F+col[j].g-tax*z5>qk)join(x,col[j].j);
}
}
y=t-1;
}
}else{
for(int x=0;x<A;x++)for(int y=0;y<B;y++)join(a[x],b[y]);
for(int x=l;x<A;x++)for(int t=1;t<=h+1;t++){
int v=a[x]+t;
if(v<=n&&!G[v])join(a[x],v);
}
for(int y=r;y<B;y++)for(int t=1;t<=h+1;t++){
int u=b[y]-t;
if(u>=0&&!F[u])join(u,b[y]);
}
}
}else{
int L=z?7:10;
if(k){
int cnt=z?10:14;
for(int u:outE[p.qG[k-1]]){
int i=p.zN[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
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
if(zp)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qR[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qK=p.v.zc()-p.tax-rent*(p.v.qi-QE.value.qi);
if(qK>max(zS,qS-.16/n)){zS=qK;branch=row.qG;Qb=p.tax;}
}
if(qa.zc()>zy+1e-12)break;
qR.swap(QD);
}
}else
for(int t=0;t<Qw&&qz()<stop;t++){
zO ql{};
Sol qX;
double high=-1e9,zu=-(t?.62:.48)/n;
int qd=-1;
double zf=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zO QU{};
double bias=.019/n;
auto qN=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qw||ban[y][q]==qw)return;
double zz=qp[l][u]+qp[y][q]-qp[l][x]-qp[z][q];
if(b==c)zz+=qp[z][x]-qp[y][u];
else zz+=qp[z][r.qG[b]]+qp[r.qG[c-1]][x]-qp[y][r.qG[b]]-qp[r.qG[c-1]][u];
zo X=r.q3[b]-r.q3[a],Y=r.q3[c]-r.q3[b],Z=r.q3[d]-r.q3[c];
zd dc=zM(X,Y+Z)+zM(Y,Z);
zd qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qq=zz-zm*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qq<=zu)return;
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
double qm=qq+min(floorGap,weak)*credit+q5*z8();
Sol v;
if(qm+bias<high||qm<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qm>zf){
third=qt;qt=zf;zf=qm;QU=m;ins=v;send=carry;
}else if(qm>qt){third=qt;qt=qm;}
else third=qm;
};
const int H=close?2:zs(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zc)return;
Qi[i]=Zc;zf=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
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
if(zf>-1e8){
double merit=zf+min(bias,.23*(zf-qt+(close?0:zf-third)));
if(merit>high){
high=merit;ql=QU;qX=ins;qd=send;
zu=max(zu,high-bias-floorGap*credit-q5);
}
}
};
++Zc;
int rad=narrow?17:close?7:zs(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zN[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zN[v]+1);if(!--cnt)break;}}
if(!ql.end)break;
for(int k:{ql.Q0,ql.Q5,ql.QL,ql.end})ban[r.at(k-1)][r.at(k)]=qw;
auto [a,b,c,d]=ql;
auto qv=[&](int k){return qr[r.at(k-1)][r.at(k)];};
zZ-=qv(a)+qv(b)+qv(d)+(b==c?0:qv(c));
r.apply(ql,qX);
zZ+=qv(a)+qv(a+d-c)+qv(d)+(b==c?0:qv(a+d-b));
if(qa.zc()>zy+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.zc()-zZ>zS&&r.value.zc()-zZ>qS-.175/n){
zS=r.value.zc()-zZ;Qb=zZ;branch=r.qG;
}
if(r.value.zc()<zy-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zC(ans,r.qG,zs(2),stop);
bool win=qa.zc()>zy+1e-12;
if(win){zW=0;q6=max(6,q6-2);}
else if(++zW%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qS?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qF=ans;QE=zL(ans);QC=zB(ans);qS=qa.zc()-QC;
}else if(zS+Qb>zy-.86/n&&zS>qS+drift*log(z8())){
qF=move(branch);qS=zS;QC=Qb;QE=zL(qF);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double ql=-1e9;
for(int x=0;x<25;x++){
int j=1+zs(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>ql){ql=s;k=j;}
}
bump(k);
}
QC=zB(qF);qS=QE.value.zc()-QC;
}
}
reset();
}
void search(){
if(QI()){Qn=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qz()+.75,zI*.35));
if(!qh) QB(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zp))qf=min(qf,qz()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qz()>=qf)return;
QR();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zp){
for(int t=0;t<3&&!Qn&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qP(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qn)return;
zL Zb(ans);
Zb.zY(min(qf,qz()+.14),16);
if(zp&&qh) zJ(min(qf,qz()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zS=!qh&&z2<75*n;
qE Qh=q7;
if(!qh&&z4.qi<qj-qj/200){
for(int q4=0;q4<4&&qz()<qf*.13;++q4){
qE qc=bundles(q4<2?q7:ans,.02+q4*.019,q4%2);
if(eval(qc).qi>qj)continue;
zL zw(qc);
qP(qc);
zw.zY(min(qf,qz()+.023),5);
zC(ans,zw.qG,q4%2,min(qf,qz()+.012));
}
}
double QX=qa.zc();
int zW=0;
for(int qo=0;qz()<qf;++qo){
if(qa.zc()>QX+1e-8){QX=qa.zc();zW=0;}
else ++zW;
if(zW>=5&&qz()>.94&&(n<=68||z2<=9*n))break;
bool qW=!zp&&z4.qi>=qj-qj/200;
if(zS&&!qW&&qz()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qE zw=Qp(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zw).qi<=qj){
zL tune(zw);
tune.zY(min(qf,qz()+.03),5);
}
}
if(!qh&&qz()<qf){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qW?.25:.12)));
}
if(qW&&!qh&&qz()<qf){
int qB=qo%3==0?14:qo%3==1?21:10;
int qx=min(520,106000/n);
Qp(qo%3==0?q7:ans,qB,qx,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zp&&qh&&qo) zJ(min(qf,qz()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qW||qh||qo>4)){
qE qt=(!qW&&!qh)?
bundles(q7,.1,zs(2)):qV(q7,zs(2),.6+z8()*2.);
Sol v=eval(qt);
if(v.qi<=qj){
qP(qt);
qc=move(qt);
} else if(qW) qc=q7;
}
if(qo&&qh&&qo%3==1){
qE qt=matching(max(1,Q+qa.qe.qq),zp?0.:5.,.02*z8(),min(qf,qz()+.12));
if(eval(qt).qi<=qj){
qP(qt);
qc=move(qt);
}
}
zL work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zp&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qh) slice*=.45;
if(zS&&!qW) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qz()+slice),qo);
if(!qh&&qz()<qf){
double qb=min(qf,qz()+.050);
zC(ans,work.qG,qo&1,qb);
zC(ans,Qh,!(qo&1),qb);
zC(ans,old,qo&1,qb);
Qh=work.qG;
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
if(!Qn&&!settled()&&qa.qi<=qj)Zf(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
