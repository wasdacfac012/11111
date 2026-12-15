#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zb = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qw = 501;
constexpr zb INF = (1LL<<61);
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
int zg(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q1=0,size=0;
int qc(){
if(q1==size){
size=fread(buffer,1,sizeof buffer,stdin);
q1=0;
if(!size)return -1;
}
return buffer[q1++];
}
zb qV(bool QN=false){
int c=qc();
while (c>=0&&c<=' ') c=qc();
zb value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qc();
}
if(!QN)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qc(); c>='0'&&c<='9'; c=qc(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zr;
struct Link{
int qp=0,zv=0;
Link operator+(Link b) const{ return{qp+b.qp,zv+b.zv}; }
Link operator-(Link b) const{ return{qp-b.qp,zv-b.zv}; }
};
struct zB{
zb zt=0,zP=0;
zB operator+(zB b) const{ return{zt+b.zt,zP+b.zP}; }
zB operator-(zB b) const{ return{zt-b.zt,zP-b.zP}; }
};
zb zQ(zB a,zB b){ return b.zt*a.zP-a.zt*b.zP; }
int n,Q,Lo[qw],Hi[qw];
zb qj,zi;
double zm;
zB zp[qw];
Link zq[qw][qw];
qC pre[qw],z1[qw],topo;
bitset<qw> q4[qw],succs[qw];
bool qh=true,zo=true;
struct Sol{
zb qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zm - qe.zv*rho;
}
bool beats(const Sol& qt) const{
if(qi==INF)return false;
if(qi>qj||qt.qi>qj)return qi<qt.qi;
return za()>qt.za()+1e-13;
}
};
Sol qa,z4;
qC ans,q7;
bool readProblem(){
n=zr.qV();
if(n<1||n>=qw)return false;
zb Q4=zr.qV();
qj=zr.qV();
zm=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qV(true);
zp[i]={zr.qV(),zr.qV()};
zi+=Q4*zp[i].zP+zr.qV()*zp[i].zt;
if(zQ(zp[i],zp[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qp=zr.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zv=zr.qV(true);
int m=zr.qV();
qh=(m==0);
while (m--){
int u=zr.qV()-1,v=zr.qV()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qT(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qV()-1;
Hi[u]=zr.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qT[u]=pre[u].size();
if(!qT[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q4[u].count()));
for(int v:z1[u]){
q4[v]|=q4[u];
q4[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qT[v]) topo.push_back(v);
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
Sol eval(const qC& qd){
if(int(qd.size())!=n)return{};
Sol value{zi,{}};
zb context=0;
bitset<qw> Qj;
int qO=n;
for(int k=0;k<n;++k){
int u=qd[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qi+=context*zp[u].zP;
context+=zp[u].zt;
value.qe=value.qe+zq[qO][u];
qO=u;
}
return value;
}
void qP(const qC& qd){
Sol v=eval(qd);
if(v.qi<z4.qi){
z4=v;
q7=qd;
}
if(v.beats(qa)){
qa=v;
ans=qd;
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
for(int qA=1;qA<=all;++qA)
q6[qA]=q6[qA&(qA-1)]+zp[__builtin_ctz(qA)].zt;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qu[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q6[qA]*zp[u].zP);
}
}
qC zz;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qu[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qc=qA|(1<<u);
if(!(qJ[u]&~qA)&&tail[qA]==tail[qc]+q6[qA]*zp[u].zP){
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
auto dfs=[&](auto&& visit,int z3,Sol cur,int qS)->void{
if((++calls&4095)==0&&qx()>zH*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qP(zz);
return;
}
for(int s=qu[zz.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qc=z3|(1<<u);
zb qi=cur.qi+q6[z3]*zp[u].zP;
if(qJ[u]&~z3||qi+tail[qc]>qj)continue;
zz.push_back(u);
visit(visit,qc,{qi,cur.qe+zq[qS][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qC qX(const qC& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QF(n),qT(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QF[Qc[u]];
qT[u]=(qg?z1[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QF[i];
QF[i]=i+1-zA;
}
qC result;
int qO=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qT[u]||rel[u]>i||Qc[u]>bound)continue;
Link zO=qg?zq[u][qO]:zq[qO][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zO.qp/qm-rho*zO.zv)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qT[pick]=-1;
for(int v:(qg?pre[pick]:z1[pick])) --qT[v];
for(int j=i+1;j<Qc[pick];++j) --QF[j];
result.push_back(pick);
qO=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qC cover(bool qg=false){
qC qs(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qg?pre[u]:z1[u])) if(Qb[v]!=qy){
Qb[v]=qy;
if(qs[v]<0||self(self,qs[v],qy)){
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
vector<zB> size(zp,zp+n);
vector<qC> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qC qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
zb zy=u<0?0:zQ(size[u],size[v]);
if(u<0||(qg?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qW:q8[qs[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qr(const qC& a,const qC& b,double zl,int Qv){
if(a.empty()||b.empty()||qx()>=zl)return;
const qC* qI[2]={&a,&b};
int QS[qw],where[qw],qJ[qw]={};
int count[2]={int(a.size()),int(b.size())};
zb zt[2][qw]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*qI[s])[j];
QS[u]=s;
where[u]=j;
zt[s][j+1]=zt[s][j]+zp[u].zt;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zb qH; int u,to; };
struct Cell{
zb low=INF;
Step move[2];
int qT=0;
};
vector<Cell> grid(zA);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zL=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*qI[s])[index],to=at+(s?1:stride);
if(zL<Lo[u]||zL>Hi[u]||qJ[u]>zL-index||grid[to].low==INF)continue;
zb qr=zp[u].zP*(zt[0][i]+zt[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qT++]={qr,u,to};
}
for(int k=0;k<state.qT;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zb Qw=qj-zi-grid[0].low;
qC qd;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qd.push_back(move.u);
at=move.to;
}
qP(qd);
if(Qw<0)return;
vector<array<double,2>> value(zA);
double zG=1,low=1,high=0;
for(int it=0;it<Qv&&qx()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zO=[&](int u,int v){ return zq[u][v].qp/qm-zq[u][v].zv*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qT;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qT ? -1e100:0.;
for(int h=0;h<zc.qT;++h)
future=max(future,zO(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zG*x.qH*zm;
}
}
int qO=n;
zb qM=Qw;
qd.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qT==2){
k=value[at][1]+zO(qO,cell.move[1].u)>value[at][0]+zO(qO,cell.move[0].u);
if(cell.move[k].qH>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qH;
qO=x.u;
qd.push_back(qO);
at=x.to;
}
qP(qd);
if(constrained) low=zG;
else if(zG>1) high=zG;
else if(Q+qa.qe.qp==qm)break;
else continue;
zG=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zn,const qC& qc){
int a[3][qw],l[3]={},id[qw],at[qw],need[qw][3]={};
zb sum[3][qw]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qc[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zp[u].zt;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zP=1;
for(int pass=0;pass<9&&qx()<zH*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zH*.65)return false;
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
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zv*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zp[u].zt)*zp[u].zP*zm*zP;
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
if(r.qi>qj){zP*=10;continue;}
if(zP>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qK[2][qw],QK=1;
bool pr;
template<class F>void QB(F c,double Qy,int Qv,double qO){
double QY[2][qw]={};
for(int h=0;h<Qv&&qx()<qO;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qy;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qK,QY,sizeof QY);
}
void braid(qC zn,const qC& qc,int qz,double zP,double qb,bool rev,double Q2){
int m=zn.size();
if(m<2||m>96||qx()>=qb)return;
int nx[qw],id[qw],Qc[qw],Qp[qw],Qu[qw]={};
qC qI[96];
zB suf[qw];
for(int i=0;i<m;i++){
auto& l=qI[i];
for(int u=zn[i];u>=0;u=qc[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qO=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qO;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zB a=zp[u];if(rev)swap(a.zP,a.zt);
suf[u]=suf[qO]+a;Qu[u]=Qu[qO]+1;qO=u;
}
}
static zb D[qw][qw],qH[qw][qw];
static double link[qw][qw];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zb ze=zi;
for(int i=0;i<m;i++)for(int u:qI[i]){
ze+=(suf[u].zt-suf[nx[u]].zt)*suf[nx[u]].zP;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(qI[i].size())-1;a>=0;a--)for(int b=int(qI[j].size())-1;b>=0;b--){
int u=qI[i][a],v=qI[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q4[x])[y]||Qp[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zt-suf[nx[x]].zt)*suf[y].zP;
};
zb x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
ze+=D[qI[i][0]][qI[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qp/qm-e.zv*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q4[j][i]:q4[i][j])||Qp[i]+1>Qc[j]||Qp[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qw][qw],Z[qw][qw],P[qw][qw];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zm*n*zP;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q4[p])[q]||Qp[p]+1>Qc[q]||Qp[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(qI[i].size())-1;a>=0;a--)for(int b=int(qI[j].size())-1;b>=0;b--){
int u=qI[i][a],v=qI[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qS,qO;zb qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,ze};
for(int i=0;i<m;i++)first.QA[i]=qI[i][0];
vector<State> qU(1,first),zR;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qz);
uint64_t QO[qw],zw=67438199;
for(int i=0;i<n;i++){zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;QO[i]=zw;}
double Zd=zP*zm;
double bias[qw];
for(int u=0;u<n;u++)bias[u]=log(Qu[u])*Q2/n;
for(int k=0;k<n;k++){
if(qx()>qb)return;
buf.clear();
for(int s=0;s<int(qU.size());s++){
const auto& p=qU[s];auto a=p.QA;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qg!=-1||Qc[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qu[a[id[v]]]>=Qu[v]){ok=false;break;}
if(!ok)continue;
zb c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.qO][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.qO][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qS,u,q.qr+c};
uint64_t key=p.key^QO[u];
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
t=qU[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->qO});e->qS=hist.size()-1;
}
}
qU.swap(zR);
}
for(auto e:{qU[0].top,qU[0].alt})if(e.val>-1e80){
qC qd;
for(int k=e.qS;k>=0;k=hist[k].qS)qd.push_back(hist[k].u);
if(!rev)reverse(qd.begin(),qd.end());
qP(qd);
}
}
bool QI(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qX(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qC qs=cover();
qC qc(n,-1),zn;
for(int u=0;u<n;++u){
if(qs[u]<0) zn.push_back(u);
else qc[qs[u]]=u;
}
if(zn.size()==1)return qa.qi<=qj;
if(zn.size()==3&&weave(zn,qc))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zn.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qx()<1.6;z++){
braid(zn,qc,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qC qI[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qc[u]) qI[s].push_back(u);
Qr(qI[0],qI[1],min(zH*.65,qx()+.25),22);
}
if(zo)return false;
qC z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zH*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z1[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qC qd=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qd[i]]=i;
Sol v=eval(qd);
qP(qd);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qP(qX(qd,back,0));
qP(qX(qd,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zp[x],zp[y])>0;});
qP(qX(ql,false,0));
qP(qX(ql,true,0));
return false;
}
bool Qo=false;
qC matching(double qm,double zP,double noise,double qb,const vector<qC>& pieces={}){
const bool q3=!pieces.empty();
int m=q3?int(pieces.size()):n+1;
auto expand=[&](const qC& qc){
qC qd;
qd.reserve(n);
for(int u=qc[m-1];u!=m-1;u=qc[u]){
if(!q3) qd.push_back(u);
else qd.insert(qd.end(),pieces[u].begin(),pieces[u].end());
}
return qd;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q3){
Link e=zq[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zv-e.qp/qm;
continue;
}
double w=rho*zq[u][v].zv-zq[u][v].qp/qm;
if(u<n&&v<n){
if(q4[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zP*max(0LL,-zQ(zp[u],zp[v]))*zm;
}
qr(u,v)=w+noise*z8()/n;
}
vector<int> zU(m,-1),qc(m,-1),qS(m);
vector<double> zj(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zu=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zE=-1;
double z6=0;
while (u!=-1){
double ze=u==QH?0:z6-qr(u,qc[u])+zj[qc[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=ze+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qS[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zU[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zu+1e-12)return false;
z6=qD[v];
done[v]=1;
zE=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qD[j]-z6;
while (zE>=0){
u=qS[zE];
zU[zE]=u;
swap(qc[u],zE);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qb)return{};
if(!augment(row))return{};
}
if(zo&&zP==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q3) for(auto& qd:pieces) for(int i=1;i<int(qd.size());++i){
Link e=zq[qd[i-1]][qd[i]];
internal+=rho*e.zv-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qx)->void{
if(qx()>=qb||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qc[i]);
double Q1=log(qm)-1.+Q/qm-sum-z4.qi*zm;
if(Q1<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qw> Qj;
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
qP(expand(qc));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qc,oldOwner=zU;
auto oldPotential=zj;
int QN=0;
for(int u:cycle){
if(qx()>=qb||explored>40000){complete=false;break;}
int v=qc[u];
qc[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zu=qr(u,v)-zj[v]+Q1-qa.za();
if(augment(u,zu)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qc=oldNext;
zU=oldOwner;
zj=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qc[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q3&&leafBound<=qa.za()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z5(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(z5[i]<0){
for(int j=i;z5[j]<0;j=qc[j]) z5[j]=zk;
++zk;
}
priority_queue<Join> Q3;
auto qR=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qc[u],y=qc[v];
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qR(u,v);
while (zk>1){
if(qx()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z5[u]==z5[v]||qc[u]!=x||qc[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qc[u],qc[v]);
--zk;
for(int i=0;i<m;++i){ qR(u,i);qR(v,i); }
}
return expand(qc);
}
void zI(double qb){
if(n<12)return;
vector<double> z7(n);
qC cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zg(min(n,120)));
int center=zg(n),pivot=ans[center];
auto zO=[&](int u,int v){return n*(zq[u][v].qp/qm-rho*zq[u][v].zv);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z8();
switch (iter%4){
case 0: z+=3.*zO(u,v);break;
case 1: z-=2.*max({zO(u,pivot),zO(pivot,u),zO(v,pivot),zO(pivot,v)});break;
case 2: z+=zO(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qw> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qC> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qP(matching(qm,0.,0.,min(qb,qx()+.014),QP));
}
}
struct Node{
zb zt,zX;
int begin,end;
};
struct Edge{
int u,to;
zb qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.za()+1e-11;
}
void zh(vector<Node>& q0,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QM=[&](const qC& zz,zb=INF){
if(qN) qP(qC(zz.rbegin(),zz.rend()));
else qP(zz);
};
int end=q0.size()-1;
q0[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qE=q0[i];
int qP=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(q0[x.to].zX==INF)continue;
x.qH+=q0[x.to].zX;
qE.zX=min(qE.zX,x.qH);
qe[qP++]=x;
}
qE.end=qP;
for(int j=qE.begin;j<qE.end;++j) qe[j].qH-=qE.zX;
}
if(q0[0].zX>=INF)return;
const zb Ql=qj-zi-q0[0].zX;
qC qd;
qd.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qH) ++e;
qd.push_back(qe[e].u);
i=qe[e].to;
}
QM(qd,qj-Ql);
if(Ql<0)return;
vector<zb> QG(q0.size(),INF);
QG[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qE=q0[i];
int begin=qE.begin;
qE.begin=z3;
if(QG[i]<=Ql) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zb qr=QG[i]+x.qH;
if(qr>Ql)continue;
QG[x.to]=min(QG[x.to],qr);
qe[z3++]=x;
}
qE.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zb lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zD=[&](int u,int v){
if(qN) swap(u,v);
return zq[u][v].qp/qm-rho*zq[u][v].zv;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qx()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qx()>=qb)return;
const auto& qE=q0[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zD(x.u,qe[p].u));
x.value=qk-lambda*zm*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zb zN=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qE=q0[i];
int Qn=qE.begin;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zD(prevJob,qe[p].u);
if(d>qk){qk=d;Qn=p;}
}
const auto& x=qe[Qn];
zN+=x.qH;
qp+=zD(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zb left=Ql;
qd.clear();
int qO=n;
for(int i=0;i!=end;){
const Node& qE=q0[i];
int Qn=-1;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zD(qO,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Qn=p;
}
}
auto& x=qe[Qn];
qd.push_back(x.u);
left-=x.qH;
qO=x.u;
i=x.to;
}
QM(qd,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zm*(double(Ql)-qj-lambda*zN+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zN<=Ql&&(lambda==1||zN==Ql) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zN>Ql){
lo=lambda; lowGain=qp; lowCost=zN;
} else{
hi=lambda; highGain=qp; highCost=zN;
if(lambda==1||zN==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qx()>=qb||Ql==0||qm<=1)return;
const double q1=log(qm)-1.+Q/qm-(qj-Ql)*zm;
double zE=qa.za()-q1;
struct Label{ double zD; zb money; int qc; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qd.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qS,zb cash,double qL)->void{
if((++calls&2047)==0&&(qx()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qL>zE+1e-12){
QM(qd);
zE=qa.za()-q1;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q0[qE].begin;p<q0[qE].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zD(qS,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zm<=zE+1e-12)continue;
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
zb rest=cash-x.qH;
double zF=qL+zD(qS,x.u)-x.qH*zm;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zD>=zF){dominated=true;break;}
if(z.money<=rest&&z.zD<=zF) *link=z.qc;
else link=&z.qc;
}
if(dominated)continue;
labels.push_back({zF,rest,first[p]});
first[p]=int(labels.size())-1;
qd.push_back(x.u);
go(go,x.to,x.u,rest,zF);
qd.pop_back();
}
};
explore(explore,0,n,Ql,0.);
}
void QC(double qb){
using Set=bitset<qw>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qz=0;
for(int u=0;u<n;++u) qz+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qz);
}
if(peak>32&&n>20){
qC qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qw];
uint64_t zw=913187;
for(int u=0;u<n;++u){
zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;
hashes[u]=zw;
}
vector<Prefix> qU(1),zR;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int ze=0;
for(int k=0;k<n;++k){
qC qM;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QT=q0.size();
for(const auto& p:qU){
if((ze&255)==0&&(qx()>qb||qe.size()>680000||q0.size()>240000))return;
q0[ze].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z3[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(q4[u]&~p.z3).any())continue;
if(++branches>30)return;
Set add=p.z3;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zR[table[h]].z3!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zR.size()>=25000)return;
qy[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
q0.push_back({q0[ze].zt+zp[u].zt,INF,0,0});
}
qe.push_back({u,QT+table[h],q0[ze].zt*zp[u].zP,0});
}
q0[ze].end=int(qe.size());
++ze;
}
if(zR.empty())return;
qU.swap(zR);
}
if(qx()<qb&&qU.size()==1) zh(q0,qe,qb,false,true);
}
struct zM{
int Q0,Q5,QL,end;
};
struct zK{
qC qG;
int zL[qw];
zB zf[qw];
Sol value;
double qv=0;
zb Ql;
explicit zK(qC zz):qG(move(zz)),value(eval(qG)),Ql(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zL[u]=k;
zf[k+1]=zf[k]+zp[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q7(zM m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zL[v]>=b&&zL[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zL[v]>=b&&zL[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qG[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qG[k]])return false;
}
return true;
}
double test(zM m,double qn,Sol& qZ,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zb Qf=0;
if(!zo){
zB left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qf=zQ(left,middle+right)+zQ(middle,right);
}
zb qi=value.qi+Qf;
if(qi>Ql)return qn;
int QA=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zy=zq[QA][u]+zq[y][tail]-zq[QA][x]-zq[v][tail];
if(b==c) zy=zy+zq[v][x]-zq[y][u];
else{
int f=qG[b],l=qG[c-1];
zy=zy+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qf*zm+rho*zy.zv;
if(qi>qj||value.qi>qj)
charge+=qv*zm*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int ze=Q+value.qe.qp;
double gainChange=0;
if(zy.qp){
if(ze>0&&ze+zy.qp>0){
double r=double(zy.qp)/ze;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zy.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QJ&&!Q7(m)))return qn;
qZ={qi,value.qe+zy};
return deltaScore;
}
void apply(zM m,Sol qZ){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qZ;
if(value.beats(qa)||value.qi<z4.qi) qP(qG);
}
void zY(double qb,int sweeps){
Ql=max(qj,value.qi);
qv=value.qi>qj?1e9:0;
qC anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zg(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qb)return;
double qn=1e-13;
Sol qZ;
zM qk{};
auto consider=[&](zM m){
Sol zF;
double d=test(m,qn,zF);
if(d>qn){
qn=d;
qk=m;
qZ=zF;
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
apply(qk,qZ);
Ql=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qw],inE[qw];
void QR(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qx()<1.14;
if(pr&&!zo&&qj>=z4.qi&&qj-z4.qi<=qj/82)
QK=clamp(.047*qj/(qj-z4.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zp[i],zp[j])>0;});
int loc[qw];
zB cum[qw];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zp[s[i]];}
static float ql[qw][qw];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zv-zq[i][j].qp/qm;
if(!zo){
zB p=zp[i]+zp[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zp[s[k]],p)>0) l=k+1;
else h=k;
}
zb d=zQ(zp[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zp[s[b]]);
if(loc[i]>loc[j])d+=zQ(zp[j],zp[i]);
z+=d*zm*.95*QK;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q4[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q4[j]).any()?0.:-double(ql[i][j]);},zo?.34:.64,15,qx()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qK[0][i]+qK[1][j]);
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
zM propose(const zK& qd){
int i=zg(n),j=0;
unsigned kind=zg(16);
if(kind<8){
int u=qd.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zg(wanted.size()),zg(wanted.size()));
j=qd.zL[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zg(kind>=6?min(33,n):7);
if(zg(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zg(n);
else{
int qB=min(n,kind<11?13:49);
j=i+zg(2*qB+1)-qB;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z2=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zg(min(z2/2,8));
int right=zg(2)?left:1+zg(min(z2-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zg(min(z2-1,12));
int k=zg(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zK& r,double temp){
int i=zg(n);
int len=1;
if(zg(3)) len+=zg(min(n-i,zg(3)?4:14));
int e=i+len;
const qC& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zL[p]<i) lo=max(lo,r.zL[p]+1);
for(int s:z1[u]) if(r.zL[s]>=e) hi=min(hi,r.zL[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zO=[&](int a,int b){
return zq[a][b].qp*slope-zq[a][b].zv*rho;
};
auto insert=[&](int a,int b){
return zO(a,x)+zO(y,b)-zO(a,b);
};
zB load=r.zf[e]-r.zf[i];
double q9[qw];
zb spare=r.Ql-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zb qr=zQ(r.zf[i]-r.zf[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zm:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zb qr=zQ(load,r.zf[j+len]-r.zf[e]);
q9[j]=qr<=spare?insert(u,r.at(j+len))-qr*zm:-1e80;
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
zM m=j<i?zM{j,i,i,e}:zM{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zC(qC a,qC b,bool qg,double qb){
if(a==b||qx()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qw],ib[qw];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qU(1,{0,0}),qc;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qw]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qb)return;
int q1=q0.size();
qc.clear();
for(auto Q6:qU){
int x=Q6.x,y=Q6.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zL=qg?n-1-k:k;
if(zL<Lo[u]||zL>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zB q5=zp[u];
if(qg) swap(q5.zt,q5.zP);
if(index[i]<q1){
index[i]=int(q0.size());
q0.push_back({q0[at].zt+q5.zt,INF,0,0});
qc.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zt*q5.zP,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qc.empty())return;
qU.swap(qc);
}
zh(q0,qe,qb,qg);
}
void bridge(zK& r,double temp){
int k=zg(n),u=r.qG[k];
bool qg=zg(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zg(adj.size()),zg(adj.size()))],j=r.zL[v];
if(qg) swap(k,j);
if(j==k+1)return;
zM qk{};
Sol pick;
double zH=temp*log(z8());
auto qR=[&](zM m){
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
void Za(zK& qW,double qb,int qo){
double begin=qx();
if(qb<=begin)return;
bool qY=!zo&&z4.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zo&&qh) heat*=.48;
if(!zo&&qh&&!qo) heat=.094/n;
if(!qY&&!zo&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qW.qG;
qW.Ql=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qx()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zo?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qC qa=ans;
zC(qa,qW.qG,qo&1,min(qb,qx()+.006));
zC(checkpoint,qW.qG,!(qo&1),min(qb,qx()+.006));
checkpoint=qW.qG;
nextJoin+=.16;
}
qW.qv=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zK(ans);
if(t>.83) qW.Ql=qj;
if(!qY&&!zo){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QV(qW,temp*.92);
}
for(int q5=0,zA=qY||zo?1024:448;q5<zA;++q5){
zM move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zu=temp*log(z8());
if(qW.test(move,zu,qZ)>zu) qW.apply(move,qZ);
}
}
}
qC Qq(qC ref,int qB,int qz,bool qN,double zP,
double bias,double qb,bool zT=false){
using zJ=uint64_t;
if(qx()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qw],rel[qw],Qc[qw];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qN?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qB,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zq[v][u]:zq[u][v];
return n*(e.qp/qm-rho*e.zv);
};
double row[qw]={},col[qw]={};
for(int q5=0;q5<4&&bias>0;++q5){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qB-1);
int right=a==n?n:min(n,loc[a]+2*qB+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q5&1)?b:a,v=(q5&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qN?q4[v][u]:q4[u][v]))continue;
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
struct Ze{int u,zd;};
struct End{double qL;int u,zd;};
struct Group{zJ qA;End qk,qt;};
vector<Ze> history;
history.reserve(2*qz*n);
vector<Group> qF,qc;
const End empty{-1e80,n,-1};
qF.push_back({(zJ(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qB+8)) size*=2;
vector<int> QZ(size,-1),qy(size,-1);
vector<zJ> keys(size);
qc.reserve(qz*(qB+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zV;
int Qd=0;
if(zT){
q0.reserve(n*qz+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qB+2));
zV.resize(qz*(qB+2)+1);
}
const double Zd=(qN?-1.:1.)*n*zP*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zJ need[64]={},zl[64]={},released=0;
zJ full=(zJ(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zJ(1)<<p;
zl[max(0,Qc[u]-k)]|=zJ(1)<<p;
for(int a:(qN?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zJ(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zl[d]|=zl[d-1];
qc.clear();
list.clear();
for(const Group& g:qF){
zJ z0=full&~g.qA;
zJ qu=z0&released;
if(!(g.qA&1)) qu&=1;
for(int d=0;d<qB&&qu;++d){
zJ Qm=z0&zl[d];
if(__builtin_popcountll(Qm)>=d+1){qu&=Qm;break;}
}
if(!qu)continue;
const double* a=&q3[g.qk.u*(n+1)];
const double* b=&q3[g.qt.u*(n+1)];
zB crossed;
while (qu){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zJ bit=zJ(1)<<p;
z0^=bit;
if(qu&bit){
qu^=bit;
if(!(need[p]&~g.qA)){
double s=g.qk.qL+a[u],t=g.qt.qL+b[u];
double value=max(s,t)-Zd*zQ(crossed,zp[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zd:g.qt.zd};
zJ zc=(g.qA|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qc[QZ[h]].qA!=zc) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zc;
QZ[h]=int(qc.size());
qc.push_back({zc,end,empty});
} else{
auto& e=qc[QZ[h]];
if(end.qL>e.qk.qL){e.qt=e.qk;e.qk=end;}
else if(end.qL>e.qt.qL) e.qt=end;
}
if(zT) list.push_back({Qd+int(&g-qF.data()),u,QZ[h]});
}
}
crossed=crossed+zp[u];
}
}
if(qc.empty())return{};
if(int(qc.size())>qz){
nth_element(qc.begin(),qc.begin()+qz,qc.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zT){
zJ Qe=(zJ(1)<<qB)-1;
for(int i=qz;i<int(qc.size());++i) if(qc[i].qA==Qe){
swap(qc[i],qc[qz-1]);
break;
}
}
qc.resize(qz);
}
if(zT){
int q1=q0.size();
q0.resize(q1+qc.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qc.size());++i){
zJ key=qc[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zV[QZ[h]]=q1+i;
}
int it=0;
for(int j=Qd;j<q1;++j){
Node& qE=q0[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zc];
if(to<0)continue;
int u=x.u;
zB q5=zp[u];
if(qN) swap(q5.zt,q5.zP);
q0[to].zt=qE.zt+q5.zt;
qe.push_back({u,to,qE.zt*q5.zP,0});
}
qE.end=qe.size();
}
Qd=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qc){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.qk);
if(g.qt.qL>-1e75) save(g.qt);
}
qF.swap(qc);
}
qC qd;
for(int i=qF[0].qk.zd;i>=0;i=history[i].zd) qd.push_back(history[i].u);
if(!qN) reverse(qd.begin(),qd.end());
qP(qd);
if(zT&&qx()<qb) zh(q0,qe,qb,qN);
return qd;
}
void bandSearch(qC ze,int w,double qb){
if(qx()>=qb||ze.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qc;
vector<int> lookup(1<<(2*w),-1);
int where[qw],qJ[qw];
for(int k=0;k<n;++k) where[ze[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qx()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=ze[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qJ[j-left]=qA;
}
int nextLayer=q0.size();
qc.clear();
unsigned qu=0;
for(int i=max(0,left);i<=right;++i){
int u=ze[i];
if(Lo[u]<=k&&k<=Hi[u]) qu|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zb zt=q0[id].zt;
unsigned q2=(qA&1)?qu&~qA:qu&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qJ[j]&~qA)continue;
int u=ze[left+j],zc=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=q0.size();
q0.push_back({zt+zp[u].zt,INF,0,0});
qc.push_back(zc);
}
qe.push_back({u,lookup[zc],zt*zp[u].zP,0});
}
q0[id].end=qe.size();
}
masks.swap(qc);
if(qe.size()>800000||masks.empty())return;
}
zh(q0,qe,qb);
}
void remix(const qC& qd,double qb,int Qv){
qC qI[2];
int run=1+zg(6),QS=0;
for(int u:qd){
if(!zg(run)) QS^=1;
qI[QS].push_back(u);
}
Qr(qI[0],qI[1],qb,Qv);
}
void rescue(double qb){
for(int k=0;k<90&&qx()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z1;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zg(i+1)]);
}
qC qd=contract(cover(back),back,unique);
qP(qd);
if(qa.qi>qj) qP(qX(qd,back,0));
}
for(int it=0;qa.qi>qj&&qx()<qb;++it){
if(!q7.empty()){
zK work(q7);
work.zY(min(qb,qx()+.08),12);
if(qa.qi>qj) bandSearch(q7,4,qb);
if(qa.qi>qj&&qx()<qb)
Qq(q7,14+it%3*5,160,it%2,1e11,0.,min(qb,qx()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qx()<qb;++t) remix(q7,qb,0);
}
if(qa.qi<=qj)return;
qC qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z1[u]:pre[u];
if(!q2.empty()) qs[u]=q2[zg(q2.size())];
}
qC qd=contract(qs,back,unique);
qP(qd);
for(int dir=0;dir<2;++dir){
qC qZ=qX(qd,dir,0);
qP(qZ);
if(qa.qi<=qj)return;
if(!qZ.empty()&&qx()<qb){
zK repair(qZ);
repair.zY(min(qb,qx()+.04),8);
}
}
}
}
qC bundles(const qC& Qe,double jitter,bool inverse){
struct Block{
qC qd;
int rel,Qc;
double center;
bitset<qw> in,qS,qc;
};
vector<Block> q8(n);
int zU[qw],Qs[qw];
for(int k=0;k<n;++k){
int u=Qe[k];
zU[u]=u;
Qs[u]=k;
auto& b=q8[u];
b.qd={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qS=q4[u]; b.qc=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zq[u][v].qp/max(1.,Q+88000.*(n-1))-zq[u][v].zv*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qL=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zy=qL-.5*(row+col);
double zG=zy+.27*qL+jitter*(z8()-.5);
zG-=.12*abs(Qs[u]-Qs[v])/n;
if(zG>.034) bids.emplace_back(-zG,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qd.size(),sz=len+y.qd.size();
if(sz>30||x.qd.back()!=u||y.qd.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto z1=(x.qc|y.qc)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qd) zU[z]=a;
x.qd.insert(x.qd.end(),y.qd.begin(),y.qd.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qS=pre;x.qc=z1;
x.center+=y.center;
y.qd.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qd.empty())continue;
double k=b.center/b.qd.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qd.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qC hint;
for(auto [t,a]:sorted){
auto& qd=q8[a].qd;
hint.insert(hint.end(),qd.begin(),qd.end());
}
return qX(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qw][qw];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qw]={},in[qw]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qp*denom-z.zv*rho;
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
int z2=0; for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
bool narrow=z2<n*100;
double qm=heat/n;
int Qj[qw]={},Zc=0;
qC qF=ans;
double qS=qa.za();
static float qr[qw][qw];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qw][qw];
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
int zW=0,q6=6;
zK Qi(ans);
double QD=0;
while(qx()<stop){
double rent=0;
if(QK>1){
qS=Qi.value.za()-QD;
rent=(QK-1)*zm*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zK r=Qi;
double zZ=QD,Qa=0;
qC branch;
double zS=-1e90;
double zx=qa.za();
++tries;++qy;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zg(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zg(2);
double zs=qm*(.3+z8())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zg(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zL[list[zg(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zg(n+1-l);
if(zg(2))cut+=l;
}
for(int z=op==1?2+zg(14):0;z>0;--z){
int k=1+zg(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qj+qj/800;
r.qv=3;
if(n>=40&&tries%49==11&&qx()+.021<stop){
auto twin=[&](){
int z6=min(n,70+zg(79)),l=clamp(cut-z6/2,0,n-z6),h=l+z6;
qC qI[2];int id[qw],index[qw];
zb size[2][155][2]={};
int s=zg(2),mode=zg(3);
for(int i=l;i<h;i++){
int u=Qi.qG[i];
if(mode==0)s^=1;
else if(mode==1)s=zg(2);
else if(i>l&&zg(5)<2)s^=1;
id[u]=s;index[u]=qI[s].size();qI[s].push_back(u);
}
for(int i=0;i<2;i++){
for(int j=1;j<=int(qI[i].size());j++){
size[i][j][0]=size[i][j-1][0]+zp[qI[i][j-1]].zt;
if(j<int(qI[i].size()))size[i][j][1]=size[i][j-1][0]+zp[qI[i][j]].zt;
}
}
int a=qI[0].size(),b=qI[1].size();
if(!a||!b)return;
struct Cell{int qO,qS;double val;};
vector<Cell> table((a+1)*(b+1)*4*4,{-1,-1,-1e40});
auto key=[&](int i,int j,int f){return 4*(4*((b+1)*i+j)+f);};
table[0]={Qi.at(l-1),-1,0};
double mult=QK>1?QK:1;
for(int i=0;i<=a;i++)for(int j=0;j<=b;j++)for(int f=0;f<4;f++){
int t=key(i,j,f),k=l+i+j;
if(table[t].qO==-1)continue;
zb zt=size[0][i][f&1]+size[1][j][f>>1];
for(int z=0;z<2;z++){
int cnt=z?j:i,carry=(f>>z)&1;
for(int choose=0;choose<=1-carry;choose++){
int qc=cnt-carry+choose;
if(qc>=int(qI[z].size()))continue;
int u=qI[z][qc];
if(Lo[u]>k||Hi[u]<k)continue;
bool ok=true;
for(int v:pre[u])if(Qi.zL[v]>=l){
int g=id[v],num=g?j:i,idx=index[v];bool Zg=(f>>g)&1;
if(idx>=num-Zg&&(!Zg||idx!=num)){ok=false;break;}
}
if(!ok)continue;
int to=key(i+!z,j+z,f^((carry+choose)<<z));
double value=-zt*zp[u].zP*zm*mult,top=-1e80;int from=-1;
for(int d=t;d<t+4&&table[d].qO>=0;d++){
double v=table[d].val+w(table[d].qO,u);
if(v>top){from=d;top=v;}
}
int e=to;while(e<to+4&&table[e].qO>=0&&table[e].qO!=u)e++;
if(e<to+4&&top+value>table[e].val)table[e]={u,from,top+value};
}
}
}
int e=key(a,b,0);
for(int d=e;d<e+4&&table[d].qO>=0;d++){
qC x=Qi.qG;int j=h;
for(int q=d;q>0;q=table[q].qS)x[--j]=table[q].qO;
if(j==l)qP(x);
}
};
twin();
}
if(QK>1||(!narrow&&zg(8))){
struct Q9{
zK r;
int Qm;
double qv;
};
struct Pick{
zM m;Sol v;
int qc,who,u,vv;
double qL,tax;
};
vector<Q9> qU,QE;
qU.reserve(10);QE.reserve(10);
qU.push_back({Qi,cut,QD});
double QW=.81+.14*z8();
int Qk=4+zg(4);
static int Qb[qw][qw];
for(int z=0;z<min(Qx,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qn=qS-.24/n;
for(int j=0;j<int(qU.size());j++){
auto& qE=qU[j];auto& p=qE.r;
int k=qE.Qm;
Qb[p.at(k-1)][p.at(k)]=qy;
double ze=p.value.za()-qE.qv;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qy)return;
zb Qf=mode==0?0:zQ(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=ze+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qf*zm;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qf-Qi.value.qi);
if(val+.3*zs<=qn)return;
val+=.3*zs*z8();
if(val<=qn)return;
int zL=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zL=r;break;}
if(zL<num&&val<=top[zL].qL)return;
zM mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qv+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zL==num)num=min(num+1,Qk);
while(zL&&top[zL-1].qL<val){top[zL]=top[zL-1];zL--;}
top[zL]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qn=top[num-1].qL;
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
if(k)for(int v:outE[p.qG[k-1]]){
add(p.zL[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
add(1+p.zL[v],false);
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
int i=p.zL[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
int i=p.zL[u]+1;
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
if(zo)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qU[p.who].r,p.qc,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qL=p.v.za()-p.tax-rent*(p.v.qi-Qi.value.qi);
if(qL>max(zS,qS-.16/n)){zS=qL;branch=row.qG;Qa=p.tax;}
}
if(qa.za()>zx+1e-12)break;
qU.swap(QE);
}
}else
for(int t=0;t<Qx&&qx()<stop;t++){
zM qk{};
Sol qZ;
double high=-1e9,zu=-(t?.62:.48)/n;
int qc=-1;
double zd=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zM QU{};
double bias=.019/n;
auto qR=[&](zM m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zB X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zb dc=zQ(X,Y+Z)+zQ(Y,Z);
zb qi=r.value.qi+dc;
if(qi>r.Ql)return;
double qp=zy-zm*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zu)return;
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
double ql=qp+min(floorGap,weak)*credit+zs*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zd){
third=qt;qt=zd;zd=ql;QU=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zg(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zc)return;
Qj[i]=Zc;zd=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qR({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qG[a-k]]<b-k)break;
qR({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qG[a+k]]>a)continue;
qR({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qG[b-k-1]]<b-1)continue;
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
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qt+(close?0:zd-third)));
if(merit>high){
high=merit;qk=QU;qZ=ins;qc=send;
zu=max(zu,high-bias-floorGap*credit-zs);
}
}
};
++Zc;
int rad=narrow?17:close?7:zg(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zL[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zL[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QL,qk.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qk;
auto qv=[&](int k){return qq[r.at(k-1)][r.at(k)];};
zZ-=qv(a)+qv(b)+qv(d)+(b==c?0:qv(c));
r.apply(qk,qZ);
zZ+=qv(a)+qv(a+d-c)+qv(d)+(b==c?0:qv(a+d-b));
if(qa.za()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-zZ>zS&&r.value.za()-zZ>qS-.175/n){
zS=r.value.za()-zZ;Qa=zZ;branch=r.qG;
}
if(r.value.za()<zx-1./n)break;
cut=qc;
}
if(!qh&&tries%87==0)zC(ans,r.qG,zg(2),stop);
bool win=qa.za()>zx+1e-12;
if(win){zW=0;q6=max(6,q6-2);}
else if(++zW%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qS?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qF=ans;Qi=zK(ans);QD=zA(ans);qS=qa.za()-QD;
}else if(zS+Qa>zx-.86/n&&zS>qS+drift*log(z8())){
qF=move(branch);qS=zS;QD=Qa;Qi=zK(qF);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zg(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QD=zA(qF);qS=Qi.value.za()-QD;
}
}
reset();
}
void search(){
if(QI()){Qo=true;return;}
const double hard=zH-.015;
double qf=min(hard,max(qx()+.75,zH*.35));
if(!qh) QC(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zo))qf=min(qf,qx()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qx()>=qf)return;
QR();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zo){
for(int t=0;t<3&&!Qo&&qx()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qP(matching(denom,0.,0.,min(qf*.30,qx()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qo)return;
zK Zb(ans);
Zb.zY(min(qf,qx()+.14),16);
if(zo&&qh) zI(min(qf,qx()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zS=!qh&&z2<75*n;
qC Qh=q7;
if(!qh&&z4.qi<qj-qj/200){
for(int q5=0;q5<4&&qx()<qf*.13;++q5){
qC qd=bundles(q5<2?q7:ans,.02+q5*.019,q5%2);
if(eval(qd).qi>qj)continue;
zK zw(qd);
qP(qd);
zw.zY(min(qf,qx()+.023),5);
zC(ans,zw.qG,q5%2,min(qf,qx()+.012));
}
}
double QX=qa.za();
int zW=0;
for(int qo=0;qx()<qf;++qo){
if(qa.za()>QX+1e-8){QX=qa.za();zW=0;}
else ++zW;
if(zW>=5&&qx()>.94&&(n<=68||z2<=9*n))break;
bool qY=!zo&&z4.qi>=qj-qj/200;
if(zS&&!qY&&qx()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qk=min(qo%3==0?620:470,148000/n);
qC zw=Qq(ans,w,Qk,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qx()+.50),true);
if(eval(zw).qi<=qj){
zK tune(zw);
tune.zY(min(qf,qx()+.03),5);
}
}
if(!qh&&qx()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qx()+(qY?.25:.12)));
}
if(qY&&!qh&&qx()<qf){
int qB=qo%3==0?14:qo%3==1?21:10;
int qz=min(520,106000/n);
Qq(qo%3==0?q7:ans,qB,qz,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qx()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qx()+.035);
for(int k=0;k<3&&qx()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zo&&qh&&qo) zI(min(qf,qx()+.15));
qC old=ans;
qC qd=ans;
if(qo%4==2&&(qY||qh||qo>4)){
qC qt=(!qY&&!qh)?
bundles(q7,.1,zg(2)):qX(q7,zg(2),.6+z8()*2.);
Sol v=eval(qt);
if(v.qi<=qj){
qP(qt);
qd=move(qt);
} else if(qY) qd=q7;
}
if(qo&&qh&&qo%3==1){
qC qt=matching(max(1,Q+qa.qe.qp),zo?0.:5.,.02*z8(),min(qf,qx()+.12));
if(eval(qt).qi<=qj){
qP(qt);
qd=move(qt);
}
}
zK work(move(qd));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zS&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qx()+slice),qo);
if(!qh&&qx()<qf){
double qb=min(qf,qx()+.050);
zC(ans,work.qG,qo&1,qb);
zC(ans,Qh,!(qo&1),qb);
zC(ans,old,qo&1,qb);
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
if(!Qo&&!settled()&&qa.qi<=qj)Zf(zH-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
