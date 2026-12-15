#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zc = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qs = 501;
constexpr zc INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zy = 4.30;
double qv(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zr(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q1=0,size=0;
int qd(){
if(q1==size){
size=fread(buffer,1,sizeof buffer,stdin);
q1=0;
if(!size)return -1;
}
return buffer[q1++];
}
zc qU(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zc value=0;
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
} zp;
struct Link{
int qp=0,zu=0;
Link operator+(Link b) const{ return{qp+b.qp,zu+b.zu}; }
Link operator-(Link b) const{ return{qp-b.qp,zu-b.zu}; }
};
struct zC{
zc zB=0,zY=0;
zC operator+(zC b) const{ return{zB+b.zB,zY+b.zY}; }
zC operator-(zC b) const{ return{zB-b.zB,zY-b.zY}; }
};
zc zE(zC a,zC b){ return b.zB*a.zY-a.zB*b.zY; }
int n,Q,Lo[qs],Hi[qs];
zc qj,zi;
double zm;
zC zq[qs];
Link zo[qs][qs];
qE pre[qs],z1[qs],topo;
bitset<qs> qV[qs],succs[qs];
bool qg=true,ze=true;
struct Sol{
zc qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zm - qe.zu*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qj||qu.qi>qj)return qi<qu.qi;
return za()>qu.za()+1e-13;
}
};
Sol qa,z4;
qE ans,q6;
bool readProblem(){
n=zp.qU();
if(n<1||n>=qs)return false;
zc Q4=zp.qU();
qj=zp.qU();
zm=1./qj;
for(int i=0;i<n;++i){
Q+=zp.qU(true);
zq[i]={zp.qU(),zp.qU()};
zi+=Q4*zq[i].zY+zp.qU()*zq[i].zB;
if(zE(zq[i],zq[0])) ze=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].qp=zp.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].zu=zp.qU(true);
int m=zp.qU();
qg=(m==0);
while (m--){
int u=zp.qU()-1,v=zp.qU()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qO(n);
for(int u=0;u<n;++u){
Lo[u]=zp.qU()-1;
Hi[u]=zp.qU()-1;
qg &= Lo[u]==0&&Hi[u]==n-1;
qO[u]=pre[u].size();
if(!qO[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qV[u].count()));
for(int v:z1[u]){
qV[v]|=qV[u];
qV[v].set(u);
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
zc context=0;
bitset<qs> Qh;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zq[u].zY;
context+=zq[u].zB;
value.qe=value.qe+zo[q8][u];
q8=u;
}
return value;
}
void qP(const qE& qc){
Sol v=eval(qc);
if(v.qi<z4.qi){
z4=v;
q6=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qI(n),qw(n),q5(all+1);
vector<zc> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q5[qA]=q5[qA&(qA-1)]+zq[__builtin_ctz(qA)].zB;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qw[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q5[qA]*zq[u].zY);
}
}
qE zz;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qd]+q5[qA]*zq[u].zY){
zz.push_back(u);
qA=qd;
break;
}
}
}
qP(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qT)->void{
if((++calls&4095)==0&&qv()>zy*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qP(zz);
return;
}
for(int s=qw[zz.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qd=z3|(1<<u);
zc qi=cur.qi+q5[z3]*zq[u].zY;
if(qI[u]&~z3||qi+tail[qd]>qj)continue;
zz.push_back(u);
visit(visit,qd,{qi,cur.qe+zo[qT][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qX(const qE& hint,bool qh,double focus){
vector<int> Qc(n),rel(n),QE(n),qO(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qc[u]=qh?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qO[u]=(qh?z1[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QE[i];
QE[i]=i+1-zA;
}
qE result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double ql=-1e100;
for(int u=0;u<n;++u){
if(qO[u]||rel[u]>i||Qc[u]>bound)continue;
Link zP=qh?zo[u][q8]:zo[q8][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zu)+.04*z8());
if(bid>ql){ql=bid;pick=u;}
}
if(pick<0)return{};
qO[pick]=-1;
for(int v:(qh?pre[pick]:z1[pick])) --qO[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
q8=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qh=false){
qE qt(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qh?pre[u]:z1[u])) if(Qb[v]!=qy){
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
qE contract(qE qt,bool qh,bool& unique){
vector<zC> size(zq,zq+n);
vector<qE> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qE qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zc zx=u<0?0:zE(size[u],size[v]);
if(u<0||(qh?zx>0:zx<0)){
u=v;
tie=false;
} else if(!zx) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qW:q7[qt[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qh) reverse(qW.begin(),qW.end());
return qW;
}
void Qp(const qE& a,const qE& b,double zl,int Qt){
if(a.empty()||b.empty()||qv()>=zl)return;
const qE* zf[2]={&a,&b};
int QS[qs],where[qs],qI[qs]={};
int count[2]={int(a.size()),int(b.size())};
zc zB[2][qs]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zf[s])[j];
QS[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zq[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zc qH; int u,to; };
struct Cell{
zc low=INF;
Step move[2];
int qO=0;
};
vector<Cell> grid(zA);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zM=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zf[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qI[u]>zM-index||grid[to].low==INF)continue;
zc qr=zq[u].zY*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qO++]={qr,u,to};
}
for(int k=0;k<state.qO;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zc Qu=qj-zi-grid[0].low;
qE qc;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qu<0)return;
vector<array<double,2>> value(zA);
double zI=1,low=1,high=0;
for(int it=0;it<Qt&&qv()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zo[u][v].qp/qm-zo[u][v].zu*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qO;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qO ? -1e100:0.;
for(int h=0;h<zb.qO;++h)
future=max(future,zP(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qH*zm;
}
}
int q8=n;
zc qL=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qO==2){
k=value[at][1]+zP(q8,cell.move[1].u)>value[at][0]+zP(q8,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
q8=x.u;
qc.push_back(q8);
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
bool weave(qE zn,const qE& qd){
int a[3][qs],l[3]={},id[qs],at[qs],need[qs][3]={};
zc sum[3][qs]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zq[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zY=1;
for(int pass=0;pass<9&&qv()<zy*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qv()>zy*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zc t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &ql=dp[z%M][i];ql=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zo[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zu*rho;
if(d>ql){ql=d;from[z][i]=j;}
}
ql-=(t-zq[u].zB)*zq[u].zY*zm*zY;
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
if(r.qi>qj){zY*=10;continue;}
if(zY>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qs],QK=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double q8){
double QY[2][qs]={};
for(int h=0;h<Qt&&qv()<q8;h++){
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
for(int k=8;k>=0;k--)v+=(ql[k]-v)*Qw;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qJ,QY,sizeof QY);
}
void braid(qE zn,const qE& qd,int qz,double zY,double qb,bool rev,double Q2){
int m=zn.size();
if(m<2||m>96||qv()>=qb)return;
int nx[qs],id[qs],Qc[qs],Qn[qs],Qs[qs]={};
qE zf[96];
zC suf[qs];
for(int i=0;i<m;i++){
auto& l=zf[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zq[u];if(rev)swap(a.zY,a.zB);
suf[u]=suf[q8]+a;Qs[u]=Qs[q8]+1;q8=u;
}
}
static zc D[qs][qs],qH[qs][qs];
static double link[qs][qs];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zc zd=zi;
for(int i=0;i<m;i++)for(int u:zf[i]){
zd+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].zY;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qV[x])[y]||Qn[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].zY;
};
zc x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zd+=D[zf[i][0]][zf[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zo[v][u]:zo[u][v];
link[u][v]=e.qp/qm-e.zu*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?qV[j][i]:qV[i][j])||Qn[i]+1>Qc[j]||Qn[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qs][qs],Z[qs][qs],P[qs][qs];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zm*n*zY;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:qV[p])[q]||Qn[p]+1>Qc[q]||Qn[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,q8;zc qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.Qy[i]=zf[i][0];
vector<State> qR(1,first),zQ;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qz);
uint64_t QO[qs],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QO[i]=zv;}
double Zd=zY*zm;
double bias[qs];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qv()>qb)return;
buf.clear();
for(int s=0;s<int(qR.size());s++){
const auto& p=qR[s];auto a=p.Qy;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qf!=-1||Qc[a[i]]<k){Qf=-2;break;}
Qf=i;
}
if(Qf==-2)continue;
for(int i=Qf<0?0:Qf;i<(Qf<0?m:Qf+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zc c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qT,u,q.qr+c};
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
zQ.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zQ[j];
t=qR[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->q8});e->qT=hist.size()-1;
}
}
qR.swap(zQ);
}
for(auto e:{qR[0].top,qR[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QH(){
qE qk=topo;
stable_sort(qk.begin(),qk.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qX(qk,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qE qt=cover();
qE qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qt[u]<0) zn.push_back(u);
else qd[qt[u]]=u;
}
if(zn.size()==1)return qa.qi<=qj;
if(zn.size()==3&&weave(zn,qd))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zn.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qv()<1.6;z++){
braid(zn,qd,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qE zf[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) zf[s].push_back(u);
Qp(zf[0],zf[1],min(zy*.65,qv()+.25),22);
}
if(ze)return false;
qE z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qv()<zy*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z1[u]:pre[u];
for(int p:q2){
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
qP(qX(qc,back,0));
qP(qX(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(qk.begin(),qk.end(),[](int x,int y){return zE(zq[x],zq[y])>0;});
qP(qX(qk,false,0));
qP(qX(qk,true,0));
return false;
}
bool Qm=false;
qE matching(double qm,double zY,double noise,double qb,const vector<qE>& pieces={}){
const bool q3=!pieces.empty();
int m=q3?int(pieces.size()):n+1;
auto expand=[&](const qE& qd){
qE qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q3) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q3){
Link e=zo[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zu-e.qp/qm;
continue;
}
double w=rho*zo[u][v].zu-zo[u][v].qp/qm;
if(u<n&&v<n){
if(qV[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zY*max(0LL,-zE(zq[u],zq[v]))*zm;
}
qr(u,v)=w+noise*z8()/n;
}
vector<int> zT(m,-1),qd(m,-1),qT(m);
vector<double> zj(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zt=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zG=-1;
double QJ=0;
while (u!=-1){
double zd=u==QG?0:QJ-qr(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qT[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zT[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zt+1e-12)return false;
QJ=qD[v];
done[v]=1;
zG=v;
u=zT[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qD[j]-QJ;
while (zG>=0){
u=qT[zG];
zT[zG]=u;
swap(qd[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qv()>=qb)return{};
if(!augment(row))return{};
}
if(ze&&zY==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q3) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zo[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qv()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z4.qi*zm;
if(Q1<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qs> Qh;
for(int i=0;i<m;++i) if(!Qh[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qh[u];u=qd[u]){
Qh.set(u);
++size;
if(!locked[qd[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qP(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zT;
auto oldPotential=zj;
int QN=0;
for(int u:cycle){
if(qv()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zT[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zj[v]+Q1-qa.za();
if(augment(u,zt)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zT=oldOwner;
zj=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q3&&leafBound<=qa.za()+1e-11)
Qm=true;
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
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zk>1){
if(qv()>=qb||Q3.empty())return{};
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
for(int iter=0;qv()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zo[u][v].qp/qm-rho*zo[u][v].zu);};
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
bitset<qs> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qP(matching(qm,0.,0.,min(qb,qv()+.014),QP));
}
}
struct Node{
zc zB,zW;
int begin,end;
};
struct Edge{
int u,to;
zc qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.za()+1e-11;
}
void zh(vector<Node>& q0,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QM=[&](const qE& zz,zc=INF){
if(qM) qP(qE(zz.rbegin(),zz.rend()));
else qP(zz);
};
int end=q0.size()-1;
q0[end].zW=0;
for(int i=end-1;i>=0;--i){
Node& qB=q0[i];
int qP=qB.begin;
for(int j=qB.begin;j<qB.end;++j){
Edge x=qe[j];
if(q0[x.to].zW==INF)continue;
x.qH+=q0[x.to].zW;
qB.zW=min(qB.zW,x.qH);
qe[qP++]=x;
}
qB.end=qP;
for(int j=qB.begin;j<qB.end;++j) qe[j].qH-=qB.zW;
}
if(q0[0].zW>=INF)return;
const zc Qj=qj-zi-q0[0].zW;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QM(qc,qj-Qj);
if(Qj<0)return;
vector<zc> QF(q0.size(),INF);
QF[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qB=q0[i];
int begin=qB.begin;
qB.begin=z3;
if(QF[i]<=Qj) for(int j=begin;j<qB.end;++j){
Edge x=qe[j];
zc qr=QF[i]+x.qH;
if(qr>Qj)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z3++]=x;
}
qB.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zc lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zF=[&](int u,int v){
if(qM) swap(u,v);
return zo[u][v].qp/qm-rho*zo[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qv()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qv()>=qb)return;
const auto& qB=q0[i];
for(int j=qB.begin;j<qB.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double ql=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
ql=max(ql,qe[p].value+zF(x.u,qe[p].u));
x.value=ql-lambda*zm*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zc zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qB=q0[i];
int Ql=qB.begin;
double ql=-1e80;
for(int p=qB.begin;p<qB.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>ql){ql=d;Ql=p;}
}
const auto& x=qe[Ql];
zO+=x.qH;
qp+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zc left=Qj;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qB=q0[i];
int Ql=-1;
double ql=-1e80;
for(int p=qB.begin;p<qB.end;++p){
double d=qe[p].value+zF(q8,qe[p].u);
if(d>ql&&qe[p].qH<=left){
ql=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qH;
q8=x.u;
i=x.to;
}
QM(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zm*(double(Qj)-qj-lambda*zO+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Qj&&(lambda==1||zO==Qj) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Qj){
lo=lambda; lowGain=qp; lowCost=zO;
} else{
hi=lambda; highGain=qp; highCost=zO;
if(lambda==1||zO==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qv()>=qb||Qj==0||qm<=1)return;
const double q1=log(qm)-1.+Q/qm-(qj-Qj)*zm;
double zG=qa.za()-q1;
struct Label{ double zF; zc money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qB,int qT,zc cash,double qK)->void{
if((++calls&2047)==0&&(qv()>=qb||calls>=350000)){
stop=true;
return;
}
if(qB==end){
if(qK>zG+1e-12){
QM(qc);
zG=qa.za()-q1;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q0[qB].begin;p<q0[qB].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zF(qT,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zm<=zG+1e-12)continue;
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
zc rest=cash-x.qH;
double zH=qK+zF(qT,x.u)-x.qH*zm;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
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
explore(explore,0,n,Qj,0.);
}
void QA(double qb){
using Set=bitset<qs>;
if(qg&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qz=0;
for(int u=0;u<n;++u) qz+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qz);
}
if(peak>32&&n>20){
qE qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qs];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qR(1),zQ;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qE qL;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zQ.clear();
int QT=q0.size();
for(const auto& p:qR){
if((zd&255)==0&&(qv()>qb||qe.size()>680000||q0.size()>240000))return;
q0[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z3[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(qV[u]&~p.z3).any())continue;
if(++branches>30)return;
Set add=p.z3;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zQ[table[h]].z3!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zQ.size()>=25000)return;
qy[h]=k;
table[h]=int(zQ.size());
zQ.push_back({add,key});
q0.push_back({q0[zd].zB+zq[u].zB,INF,0,0});
}
qe.push_back({u,QT+table[h],q0[zd].zB*zq[u].zY,0});
}
q0[zd].end=int(qe.size());
++zd;
}
if(zQ.empty())return;
qR.swap(zQ);
}
if(qv()<qb&&qR.size()==1) zh(q0,qe,qb,false,true);
}
struct zN{
int Q0,Q5,QL,end;
};
struct zL{
qE qG;
int zM[qs];
zC zg[qs];
Sol value;
double qx=0;
zc Qj;
explicit zL(qE zz):qG(move(zz)),value(eval(qG)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zM[u]=k;
zg[k+1]=zg[k]+zq[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q7(zN m) const{
if(qg)return true;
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
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qG[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qG[k]])return false;
}
return true;
}
double test(zN m,double qn,Sol& qZ,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qg&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zc z5=0;
if(!ze){
zC left=zg[b]-zg[a],middle=zg[c]-zg[b],right=zg[d]-zg[c];
z5=zE(left,middle+right)+zE(middle,right);
}
zc qi=value.qi+z5;
if(qi>Qj)return qn;
int Qy=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zx=zo[Qy][u]+zo[y][tail]-zo[Qy][x]-zo[v][tail];
if(b==c) zx=zx+zo[v][x]-zo[y][u];
else{
int f=qG[b],l=qG[c-1];
zx=zx+zo[v][f]+zo[l][x]-zo[y][f]-zo[l][u];
}
double charge=z5*zm+rho*zx.zu;
if(qi>qj||value.qi>qj)
charge+=qx*zm*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zd=Q+value.qe.qp;
double gainChange=0;
if(zx.qp){
if(zd>0&&zd+zx.qp>0){
double r=double(zx.qp)/zd;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zx.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
qZ={qi,value.qe+zx};
return deltaScore;
}
void apply(zN m,Sol qZ){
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
void zX(double qb,int sweeps){
Qj=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qv()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qv()>=qb)return;
double qn=1e-13;
Sol qZ;
zN ql{};
auto consider=[&](zN m){
Sol zH;
double d=test(m,qn,zH);
if(d>qn){
qn=d;
ql=m;
qZ=zH;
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
apply(ql,qZ);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qs],inE[qs];
void QR(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qv()<1.14;
if(pr&&!ze&&qj>=z4.qi&&qj-z4.qi<=qj/82)
QK=clamp(.047*qj/(qj-z4.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zE(zq[i],zq[j])>0;});
int loc[qs];
zC cum[qs];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zq[s[i]];}
static float qk[qs][qs];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zo[i][j].zu-zo[i][j].qp/qm;
if(!ze){
zC p=zq[i]+zq[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zE(zq[s[k]],p)>0) l=k+1;
else h=k;
}
zc d=zE(zq[s[a]],cum[l]-cum[a+1])+zE(cum[b]-cum[l],zq[s[b]]);
if(loc[i]>loc[j])d+=zE(zq[j],zq[i]);
z+=d*zm*.95*QK;
}
qk[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return qV[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qV[j]).any()?0.:-double(qk[i][j]);},ze?.34:.64,15,qv()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qk[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
if(pr&&(ze||qg||QK>1)&&qv()+.16<zy){
static float field[2][qs][qs],incoming[2][qs][qs],qS[qs][qs],marginal[qs][qs];
struct Near{int qB;float factor;};
vector<Near> adjacent[2][qs];
for(int i=0;i<n;i++){
for(int a=0;a<2;a++){
vector<pair<float,int>> list;
for(int k=0;k<n;k++)if(k!=i){
int x=a?k:i,y=a?i:k;
if(qV[x][y]||Hi[x]+1<Lo[y]||Lo[x]+1>Hi[y]||(succs[x]&qV[y]).any())continue;
list.emplace_back(qk[x][y],k);
}
if(list.empty())continue;
int size=min(15,int(list.size()));
partial_sort(list.begin(),list.begin()+size,list.end());
for(int j=0;j<size;j++){
float w=exp((list[0].first-list[j].first)*n/.047);
adjacent[a][i].push_back({list[j].second,w});
}
}
double sum=0;
for(int k=Lo[i];k<=Hi[i];k++){
double c=0;
if(!ze){
int j=loc[i];zc z5=k<j?zE(cum[j]-cum[k],zq[i]):zE(zq[i],cum[k+1]-cum[j+1]);
c=QK*z5*zm*n;
}
sum+=qS[i][k]=exp(-min(10.,c/.117));
}
for(int k=Lo[i];k<=Hi[i];k++)field[0][i][k]=field[1][i][k]=marginal[i][k]=qS[i][k]/sum;
}
double toll[qs];fill(toll,toll+n,1.);
double until=qv()+.115;
for(int loop=0;loop<8&&qv()<until;loop++){
for(int a=0;a<2;a++)for(int i=0;i<n;i++){
float* ptr=incoming[a][i];int lo=Lo[i],hi=Hi[i];
fill(ptr+lo,ptr+hi+1,.22f/n);
for(auto [v,w]:adjacent[a][i]){
int d=a?-1:1;
int left=max(lo,Lo[v]-d),right=min(hi,Hi[v]-d);
for(int k=left;k<=right;k++)ptr[k]+=w*field[1-a][v][k+d];
}
}
double load[qs]={};
for(int i=0;i<n;i++){
double sum[3]={};int lo=Lo[i],hi=Hi[i];
double buffer[3][qs];
for(int k=lo;k<=hi;k++){
double d=qS[i][k]*toll[k];
sum[0]+=buffer[0][k]=d*incoming[1][i][k];
sum[1]+=buffer[1][k]=d*incoming[0][i][k];
sum[2]+=buffer[2][k]=buffer[1][k]*incoming[1][i][k];
}
for(int k=lo;k<=hi;k++){
for(int a=0;a<2;a++)field[a][i][k]=.37*field[a][i][k]+.63*buffer[a][k]/sum[a];
load[k]+=marginal[i][k]=buffer[2][k]/sum[2];
}
}
for(int t=0;t<n;t++)toll[t]=clamp(toll[t]*pow(1./max(.1,load[t]),.48),.004,240.);
}
for(int i=0;i<n;i++)for(auto [j,q]:adjacent[0][i]){
double matches=0;
for(int t=max(Lo[i],Lo[j]-1);t<=min(Hi[i],Hi[j]-1);t++)matches+=field[0][i][t]*field[1][j][t+1];
qk[i][j]-=.023*log(.25+matches*min(Hi[i]-Lo[i]+1,Hi[j]-Lo[j]+1))/n;
}
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qV[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qV[j]).any())continue;
ranks.emplace_back(qk[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zN propose(const zL& qc){
int i=zr(n),j=0;
unsigned kind=zr(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zr(wanted.size()),zr(wanted.size()));
j=qc.zM[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zr(kind>=6?min(33,n):7);
if(zr(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zr(n);
else{
int qC=min(n,kind<11?13:49);
j=i+zr(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z2=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zr(min(z2/2,8));
int right=zr(2)?left:1+zr(min(z2-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zr(min(z2-1,12));
int k=zr(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zL& r,double temp){
int i=zr(n);
int len=1;
if(zr(3)) len+=zr(min(n-i,zr(3)?4:14));
int e=i+len;
const qE& qG=r.qG;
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
return zo[a][b].qp*slope-zo[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zC load=r.zg[e]-r.zg[i];
double q9[qs];
zc spare=r.Qj-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double ql=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zc qr=zE(r.zg[i]-r.zg[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zm:-1e80;
ql=max(ql,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zc qr=zE(load,r.zg[j+len]-r.zg[e]);
q9[j]=qr<=spare?insert(u,r.at(j+len))-qr*zm:-1e80;
ql=max(ql,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>ql) sum+=exp((q9[j]-ql)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z8()*sum)-q9;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zD(qE a,qE b,bool qh,double qb){
if(a==b||qv()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qs],ib[qs];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qR(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qs]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qv()>=qb)return;
int q1=q0.size();
qd.clear();
for(auto Q6:qR){
int x=Q6.x,y=Q6.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qh?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q4=zq[u];
if(qh) swap(q4.zB,q4.zY);
if(index[i]<q1){
index[i]=int(q0.size());
q0.push_back({q0[at].zB+q4.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zB*q4.zY,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qd.empty())return;
qR.swap(qd);
}
zh(q0,qe,qb,qh);
}
void bridge(zL& r,double temp){
int k=zr(n),u=r.qG[k];
bool qh=zr(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zM[v];
if(qh) swap(k,j);
if(j==k+1)return;
zN ql{};
Sol pick;
double zy=temp*log(z8());
auto qN=[&](zN m){
Sol val;
double d=r.test(m,zy,val);
if(d>zy){zy=d;ql=m;pick=val;}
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
void Za(zL& qW,double qb,int qo){
double begin=qv();
if(qb<=begin)return;
bool qY=!ze&&z4.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(ze&&qg) heat*=.48;
if(!ze&&qg&&!qo) heat=.094/n;
if(!qY&&!ze&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qW.qG;
qW.Qj=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qv()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||ze?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qg&&!qY){
qE qa=ans;
zD(qa,qW.qG,qo&1,min(qb,qv()+.006));
zD(checkpoint,qW.qG,!(qo&1),min(qb,qv()+.006));
checkpoint=qW.qG;
nextJoin+=.16;
}
qW.qx=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zL(ans);
if(t>.83) qW.Qj=qj;
if(!qY&&!ze){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qg?10:52;
for(int k=0;k<moves;++k) QV(qW,temp*.92);
}
for(int q4=0,zA=qY||ze?1024:448;q4<zA;++q4){
zN move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zt=temp*log(z8());
if(qW.test(move,zt,qZ)>zt) qW.apply(move,qZ);
}
}
}
qE Qo(qE ref,int qC,int qz,bool qM,double zY,
double bias,double qb,bool zS=false){
using zK=uint64_t;
if(qv()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qs],rel[qs],Qc[qs];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qM?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qC,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zo[v][u]:zo[u][v];
return n*(e.qp/qm-rho*e.zu);
};
double row[qs]={},col[qs]={};
for(int q4=0;q4<4&&bias>0;++q4){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q4&1)?b:a,v=(q4&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qM?qV[v][u]:qV[u][v]))continue;
double z=worth(u,v)-((q4&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q4&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q3((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q3[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Ze{int u,qS;};
struct End{double qK;int u,qS;};
struct Group{zK qA;End ql,qu;};
vector<Ze> history;
history.reserve(2*qz*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zK(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qC+8)) size*=2;
vector<int> QZ(size,-1),qy(size,-1);
vector<zK> keys(size);
qd.reserve(qz*(qC+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zU;
int Qd=0;
if(zS){
q0.reserve(n*qz+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qC+2));
zU.resize(qz*(qC+2)+1);
}
const double Zd=(qM?-1.:1.)*n*zY*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qv()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zK need[64]={},zl[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zl[max(0,Qc[u]-k)]|=zK(1)<<p;
for(int a:(qM?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zK z0=full&~g.qA;
zK qw=z0&released;
if(!(g.qA&1)) qw&=1;
for(int d=0;d<qC&&qw;++d){
zK Qk=z0&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qw&=Qk;break;}
}
if(!qw)continue;
const double* a=&q3[g.ql.u*(n+1)];
const double* b=&q3[g.qu.u*(n+1)];
zC crossed;
while (qw){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zK bit=zK(1)<<p;
z0^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qA)){
double s=g.ql.qK+a[u],t=g.qu.qK+b[u];
double value=max(s,t)-Zd*zE(crossed,zq[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.ql.qS:g.qu.qS};
zK zb=(g.qA|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[QZ[h]].qA!=zb) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zb;
QZ[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qK>e.ql.qK){e.qu=e.ql;e.ql=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zS) list.push_back({Qd+int(&g-qF.data()),u,QZ[h]});
}
}
crossed=crossed+zq[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.ql.qK>b.ql.qK;});
if(zS){
zK Qe=(zK(1)<<qC)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qA==Qe){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zS){
int q1=q0.size();
q0.resize(q1+qd.size(),{0,INF,0,0});
fill(zU.begin(),zU.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zU[QZ[h]]=q1+i;
}
int it=0;
for(int j=Qd;j<q1;++j){
Node& qB=q0[j];
qB.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zU[x.zb];
if(to<0)continue;
int u=x.u;
zC q4=zq[u];
if(qM) swap(q4.zB,q4.zY);
q0[to].zB=qB.zB+q4.zB;
qe.push_back({u,to,qB.zB*q4.zY,0});
}
qB.end=qe.size();
}
Qd=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.qS});
e.qS=int(history.size())-1;
};
save(g.ql);
if(g.qu.qK>-1e75) save(g.qu);
}
qF.swap(qd);
}
qE qc;
for(int i=qF[0].ql.qS;i>=0;i=history[i].qS) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qP(qc);
if(zS&&qv()<qb) zh(q0,qe,qb,qM);
return qc;
}
void bandSearch(qE zd,int w,double qb){
if(qv()>=qb||zd.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qs],qI[qs];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qv()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qI[j-left]=qA;
}
int nextLayer=q0.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zc zB=q0[id].zB;
unsigned q2=(qA&1)?qw&~qA:qw&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qI[j]&~qA)continue;
int u=zd[left+j],zb=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=q0.size();
q0.push_back({zB+zq[u].zB,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zB*zq[u].zY,0});
}
q0[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(q0,qe,qb);
}
void remix(const qE& qc,double qb,int Qt){
qE zf[2];
int run=1+zr(6),QS=0;
for(int u:qc){
if(!zr(run)) QS^=1;
zf[QS].push_back(u);
}
Qp(zf[0],zf[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qv()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z1;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qi>qj) qP(qX(qc,back,0));
}
for(int it=0;qa.qi>qj&&qv()<qb;++it){
if(!q6.empty()){
zL work(q6);
work.zX(min(qb,qv()+.08),12);
if(qa.qi>qj) bandSearch(q6,4,qb);
if(qa.qi>qj&&qv()<qb)
Qo(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qv()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qv()<qb;++t) remix(q6,qb,0);
}
if(qa.qi<=qj)return;
qE qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z1[u]:pre[u];
if(!q2.empty()) qt[u]=q2[zr(q2.size())];
}
qE qc=contract(qt,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qE qZ=qX(qc,dir,0);
qP(qZ);
if(qa.qi<=qj)return;
if(!qZ.empty()&&qv()<qb){
zL repair(qZ);
repair.zX(min(qb,qv()+.04),8);
}
}
}
}
qE bundles(const qE& Qe,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qc;
double center;
bitset<qs> in,qT,qd;
};
vector<Block> q7(n);
int zT[qs],Qq[qs];
for(int k=0;k<n;++k){
int u=Qe[k];
zT[u]=u;
Qq[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qT=qV[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zo[u][v].qp/max(1.,Q+88000.*(n-1))-zo[u][v].zu*rho);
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
double zx=qK-.5*(row+col);
double zI=zx+.27*qK+jitter*(z8()-.5);
zI-=.12*abs(Qq[u]-Qq[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zT[u],b=zT[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qc) zT[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qT=pre;x.qd=z1;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q7[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qX(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qv()>=stop)return;
double begin=qv();
int tries=0;
static int ban[qs][qs];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qs]={},in[qs]={};
auto w=[&](int u,int v){
Link z=zo[u][v];return z.qp*denom-z.zu*rho;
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
double qm=heat/n;
int Qh[qs]={},Zc=0;
qE qF=ans;
double qT=qa.za();
static float qr[qs][qs];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qs][qs];
vector<pair<int,int>> touched;
auto zA=[&](const qE& a){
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
int zV=0,q5=6;
zL QD(ans);
double QB=0;
while(qv()<stop){
double rent=0;
if(QK>1){
qT=QD.value.za()-QB;
rent=(QK-1)*zm*clamp(6.2*(stop-qv())/(stop-begin)-.54,0.,1.);
}
zL r=QD;
double zZ=QB,Qa=0;
qE branch;
double zR=-1e90;
double zw=qa.za();
++tries;++qy;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zr(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qm*(.3+z8())*(1.25-.82*(qv()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zr(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zr(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zr(n+1-l);
if(zr(2))cut+=l;
}
for(int z=op==1?2+zr(14):0;z>0;--z){
int k=1+zr(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qx=3;
if(QK>1||(!narrow&&zr(8))){
struct Q9{
zL r;
int Qk;
double qx;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Q9> qR,QC;
qR.reserve(10);QC.reserve(10);
qR.push_back({QD,cut,QB});
double QW=.81+.14*z8();
int Qi=4+zr(4);
static int Qb[qs][qs];
for(int z=0;z<min(Qv,17)&&qv()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qR.size());j++){
auto& qB=qR[j];auto& p=qB.r;
int k=qB.Qk;
Qb[p.at(k-1)][p.at(k)]=qy;
double zd=p.value.za()-qB.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qy)return;
zc z5=mode==0?0:zE(p.zg[b]-p.zg[a],p.zg[d]-p.zg[b]);
if(mode&&p.value.qi+z5>qj)return;
double q=zd+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-z5*zm;
double val=q+QW*loss(u,v)-rent*(p.value.qi+z5-QD.value.qi);
if(val+.3*zs<=qn)return;
val+=.3*zs*z8();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qK)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+z5,p.value.qe+zo[l][y]+zo[m][t]+zo[h][x]-zo[l][x]-zo[m][y]-zo[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qB.qx+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zM==num)num=min(num+1,Qi);
while(zM&&top[zM-1].qK<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qK;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qs> F,G;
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
if(ze)enumerate(integral_constant<int,0>{});
else if(qg)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qR[p.who].r,p.qd,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qK=p.v.za()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qK>max(zR,qT-.16/n)){zR=qK;branch=row.qG;Qa=p.tax;}
}
if(qa.za()>zw+1e-12)break;
qR.swap(QC);
}
}else
for(int t=0;t<Qv&&qv()<stop;t++){
zN ql{};
Sol qZ;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double qS=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zN QU{};
double bias=.019/n;
auto qN=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zx=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zx+=qr[z][x]-qr[y][u];
else zx+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zC X=r.zg[b]-r.zg[a],Y=r.zg[c]-r.zg[b],Z=r.zg[d]-r.zg[c];
zc dc=zE(X,Y+Z)+zE(Y,Z);
zc qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qp=zx-zm*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zt)return;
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
double qk=qp+min(floorGap,weak)*credit+zs*z8();
Sol v;
if(qk+bias<high||qk<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qk>qS){
third=qu;qu=qS;qS=qk;QU=m;ins=v;send=carry;
}else if(qk>qu){third=qu;qu=qk;}
else third=qk;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zc)return;
Qh[i]=Zc;qS=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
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
if(qS>-1e8){
double merit=qS+min(bias,.23*(qS-qu+(close?0:qS-third)));
if(merit>high){
high=merit;ql=QU;qZ=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Zc;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!ql.end)break;
for(int k:{ql.Q0,ql.Q5,ql.QL,ql.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=ql;
auto qx=[&](int k){return qq[r.at(k-1)][r.at(k)];};
zZ-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(ql,qZ);
zZ+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.za()>zw+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-zZ>zR&&r.value.za()-zZ>qT-.175/n){
zR=r.value.za()-zZ;Qa=zZ;branch=r.qG;
}
if(r.value.za()<zw-1./n)break;
cut=qd;
}
if(!qg&&tries%87==0)zD(ans,r.qG,zr(2),stop);
bool win=qa.za()>zw+1e-12;
if(win){zV=0;q5=max(6,q5-2);}
else if(++zV%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zR>qT?2:.28);
if(win||zV>=340){
if(zV>=340||touched.size()>30)reset();
zV=0;qF=ans;QD=zL(ans);QB=zA(ans);qT=qa.za()-QB;
}else if(zR+Qa>zw-.86/n&&zR>qT+drift*log(z8())){
qF=move(branch);qT=zR;QB=Qa;QD=zL(qF);
}
if(zV&&zV%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double ql=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>ql){ql=s;k=j;}
}
bump(k);
}
QB=zA(qF);qT=QD.value.za()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zy-.015;
double qf=min(hard,max(qv()+.75,zy*.35));
if(!qg) QA(min(hard*.2,qv()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qg)qf=hard-.02;
if(range>=n*95&&(qg||ze))qf=min(qf,qv()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qv()>=qf)return;
QR();
if(qg){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(ze){
for(int t=0;t<3&&!Qm&&qv()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qP(matching(denom,0.,0.,min(qf*.30,qv()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zL Zb(ans);
Zb.zX(min(qf,qv()+.14),16);
if(ze&&qg) zJ(min(qf,qv()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zR=!qg&&z2<75*n;
qE Qg=q6;
if(!qg&&z4.qi<qj-qj/200){
for(int q4=0;q4<4&&qv()<qf*.13;++q4){
qE qc=bundles(q4<2?q6:ans,.02+q4*.019,q4%2);
if(eval(qc).qi>qj)continue;
zL zv(qc);
qP(qc);
zv.zX(min(qf,qv()+.023),5);
zD(ans,zv.qG,q4%2,min(qf,qv()+.012));
}
}
double QX=qa.za();
int zV=0;
for(int qo=0;qv()<qf;++qo){
if(qa.za()>QX+1e-8){QX=qa.za();zV=0;}
else ++zV;
if(zV>=5&&qv()>.94&&(n<=68||z2<=9*n))break;
bool qY=!ze&&z4.qi>=qj-qj/200;
if(zR&&!qY&&qv()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qE zv=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qv()+.50),true);
if(eval(zv).qi<=qj){
zL tune(zv);
tune.zX(min(qf,qv()+.03),5);
}
}
if(!qg&&qv()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qv()+(qY?.25:.12)));
}
if(qY&&!qg&&qv()<qf){
int qC=qo%3==0?14:qo%3==1?21:10;
int qz=min(520,106000/n);
Qo(qo%3==0?q6:ans,qC,qz,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qv()+.49),true);
}
if(qo&&!qg){
double qb=min(qf,qv()+.035);
for(int k=0;k<3&&qv()<qb;++k) remix(ans,qb,qY?10:2);
}
if(ze&&qg&&qo) zJ(min(qf,qv()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qY||qg||qo>4)){
qE qu=(!qY&&!qg)?
bundles(q6,.1,zr(2)):qX(q6,zr(2),.6+z8()*2.);
Sol v=eval(qu);
if(v.qi<=qj){
qP(qu);
qc=move(qu);
} else if(qY) qc=q6;
}
if(qo&&qg&&qo%3==1){
qE qu=matching(max(1,Q+qa.qe.qp),ze?0.:5.,.02*z8(),min(qf,qv()+.12));
if(eval(qu).qi<=qj){
qP(qu);
qc=move(qu);
}
}
zL work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!ze&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qg) slice*=.45;
if(zR&&!qY) slice*=.68;
double reserve=qg?0.:.10;
Za(work,min(qf-reserve,qv()+slice),qo);
if(!qg&&qv()<qf){
double qb=min(qf,qv()+.050);
zD(ans,work.qG,qo&1,qb);
zD(ans,Qg,!(qo&1),qb);
zD(ans,old,qo&1,qb);
Qg=work.qG;
}
if(qv()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zL polish(ans);
polish.zX(min(qf,qv()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zf(zy-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
