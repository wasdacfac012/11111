#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qI = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qE = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zI = 4.30;
double qD(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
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
size_t q0=0,size=0;
int qb(){
if(q0==size){
size=fread(buffer,1,sizeof buffer,stdin);
q0=0;
if(!size)return -1;
}
return buffer[q0++];
}
zh qT(bool QN=false){
int c=qb();
while (c>=0&&c<=' ') c=qb();
zh value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qb();
}
if(!QN)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qb(); c>='0'&&c<='9'; c=qb(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zq;
struct Link{
int qp=0,zu=0;
Link operator+(Link b) const{ return{qp+b.qp,zu+b.zu}; }
Link operator-(Link b) const{ return{qp-b.qp,zu-b.zu}; }
};
struct zC{
zh zB=0,zP=0;
zC operator+(zC b) const{ return{zB+b.zB,zP+b.zP}; }
zC operator-(zC b) const{ return{zB-b.zB,zP-b.zP}; }
};
zh zQ(zC a,zC b){ return b.zB*a.zP-a.zB*b.zP; }
int n,Q,Lo[qE],Hi[qE];
zh qj,zi;
double zo;
zC zw[qE];
Link zp[qE][qE];
qI pre[qE],zV[qE],topo;
bitset<qE> qZ[qE],succs[qE];
bool qh=true,zn=true;
struct Sol{
zh qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zo - qe.zu*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qj||qu.qi>qj)return qi<qu.qi;
return za()>qu.za()+1e-13;
}
};
Sol qa,z4;
qI ans,q6;
bool readProblem(){
n=zq.qT();
if(n<1||n>=qE)return false;
zh Q5=zq.qT();
qj=zq.qT();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qT(true);
zw[i]={zq.qT(),zq.qT()};
zi+=Q5*zw[i].zP+zq.qT()*zw[i].zB;
if(zQ(zw[i],zw[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qp=zq.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zu=zq.qT(true);
int m=zq.qT();
qh=(m==0);
while (m--){
int u=zq.qT()-1,v=zq.qT()-1;
zV[u].push_back(v);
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
Lo[u]=max(Lo[u],int(qZ[u].count()));
for(int v:zV[u]){
qZ[v]|=qZ[u];
qZ[v].set(u);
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
Sol eval(const qI& qd){
if(int(qd.size())!=n)return{};
Sol value{zi,{}};
zh context=0;
bitset<qE> Qh;
int q8=n;
for(int k=0;k<n;++k){
int u=qd[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zw[u].zP;
context+=zw[u].zB;
value.qe=value.qe+zp[q8][u];
q8=u;
}
return value;
}
void qP(const qI& qd){
Sol v=eval(qd);
if(v.qi<z4.qi){
z4=v;
q6=qd;
}
if(v.beats(qa)){
qa=v;
ans=qd;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qv(n),qz(n),q5(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qv[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qz[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q5[qB]=q5[qB&(qB-1)]+zw[__builtin_ctz(qB)].zB;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qz[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qv[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q5[qB]*zw[u].zP);
}
}
qI zz;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qz[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qb=qB|(1<<u);
if(!(qv[u]&~qB)&&tail[qB]==tail[qb]+q5[qB]*zw[u].zP){
zz.push_back(u);
qB=qb;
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
if((++calls&4095)==0&&qD()>zI*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qP(zz);
return;
}
for(int s=qz[zz.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qb=z3|(1<<u);
zh qi=cur.qi+q5[z3]*zw[u].zP;
if(qv[u]&~z3||qi+tail[qb]>qj)continue;
zz.push_back(u);
visit(visit,qb,{qi,cur.qe+zp[qS][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qI qV(const qI& hint,bool qg,double focus){
vector<int> z6(n),rel(n),QF(n),qO(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
z6[u]=qg?n-1-Lo[u]:Hi[u];
++QF[z6[u]];
qO[u]=(qg?zV[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QF[i];
QF[i]=i+1-zA;
}
qI result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qO[u]||rel[u]>i||z6[u]>bound)continue;
Link zO=qg?zp[u][q8]:zp[q8][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zO.qp/qm-rho*zO.zu)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qO[pick]=-1;
for(int v:(qg?pre[pick]:zV[pick])) --qO[v];
for(int j=i+1;j<z6[pick];++j) --QF[j];
result.push_back(pick);
q8=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qI cover(bool qg=false){
qI qs(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qC)->bool{
for(int v:(qg?pre[u]:zV[u])) if(Qb[v]!=qC){
Qb[v]=qC;
if(qs[v]<0||self(self,qs[v],qC)){
qs[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qs;
}
qI contract(qI qs,bool qg,bool& unique){
vector<zC> size(zw,zw+n);
vector<qI> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qI qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zh zy=u<0?0:zQ(size[u],size[v]);
if(u<0||(qg?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qU:q7[qs[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qU.begin(),qU.end());
return qU;
}
void Qp(const qI& a,const qI& b,double zl,int Qt){
if(a.empty()||b.empty()||qD()>=zl)return;
const qI* ze[2]={&a,&b};
int QS[qE],where[qE],qv[qE]={};
int count[2]={int(a.size()),int(b.size())};
zh zB[2][qE]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QS[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zw[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qv[u]=max(qv[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zh qt; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qO=0;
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
int u=(*ze[s])[index],to=at+(s?1:stride);
if(zL<Lo[u]||zL>Hi[u]||qv[u]>zL-index||grid[to].low==INF)continue;
zh qr=zw[u].zP*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qO++]={qr,u,to};
}
for(int k=0;k<state.qO;++k) state.move[k].qt-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qu=qj-zi-grid[0].low;
qI qd;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qt!=0];
qd.push_back(move.u);
at=move.to;
}
qP(qd);
if(Qu<0)return;
vector<array<double,2>> value(zA);
double zH=1,low=1,high=0;
for(int it=0;it<Qt&&qD()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zO=[&](int u,int v){ return zp[u][v].qp/qm-zp[u][v].zu*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qO;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qO ? -1e100:0.;
for(int h=0;h<zb.qO;++h)
future=max(future,zO(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qt*zo;
}
}
int q8=n;
zh qM=Qu;
qd.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qO==2){
k=value[at][1]+zO(q8,cell.move[1].u)>value[at][0]+zO(q8,cell.move[0].u);
if(cell.move[k].qt>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qt;
q8=x.u;
qd.push_back(q8);
at=x.to;
}
qP(qd);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qp==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qI zm,const qI& qb){
int a[3][qE],l[3]={},id[qE],at[qE],need[qE][3]={};
zh sum[3][qE]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zm[j];u>=0;u=qb[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zP=1;
for(int pass=0;pass<9&&qD()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qD()>zI*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zh t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zw[u].zB)*zw[u].zP*zo*zP;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qI q(n);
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
double qL[2][qE],QX=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double q8){
double QZ[2][qE]={};
for(int h=0;h<Qt&&qD()<q8;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qw;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qL,QZ,sizeof QZ);
}
void braid(qI zm,const qI& qb,int qy,double zP,double qc,bool rev,double Q3){
int m=zm.size();
if(m<2||m>96||qD()>=qc)return;
int nx[qE],id[qE],z6[qE],Qn[qE],Qs[qE]={};
qI ze[96];
zC suf[qE];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zm[i];u>=0;u=qb[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
z6[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zw[u];if(rev)swap(a.zP,a.zB);
suf[u]=suf[q8]+a;Qs[u]=Qs[q8]+1;q8=u;
}
}
static zh D[qE][qE],qt[qE][qE];
static double link[qE][qE];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zh zd=zi;
for(int i=0;i<m;i++)for(int u:ze[i]){
zd+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].zP;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qZ[x])[y]||Qn[x]>=z6[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].zP;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qt[u][v]=x-z;qt[v][u]=y-z;
}
zd+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qp/qm-e.zu*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?qZ[j][i]:qZ[i][j])||Qn[i]+1>z6[j]||Qn[j]>z6[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qE][qE],Z[qE][qE],P[qE][qE];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qt[x][y]*zo*n*zP;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:qZ[p])[q]||Qn[p]+1>z6[q]||Qn[q]>z6[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qS,q8;zh qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qy*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.Qy[i]=ze[i][0];
vector<State> qR(1,first),zR;
int size=1;while(size<2*m*qy)size*=2;
vector<int> qC(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qy);
uint64_t QO[qE],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QO[i]=zv;}
double Zg=zP*zo;
double bias[qE];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q3/n;
for(int k=0;k<n;k++){
if(qD()>qc)return;
buf.clear();
for(int s=0;s<int(qR.size());s++){
const auto& p=qR[s];auto a=p.Qy;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z6[a[i]]<=k){
if(Qf!=-1||z6[a[i]]<k){Qf=-2;break;}
Qf=i;
}
if(Qf==-2)continue;
for(int i=Qf<0?0:Qf;i<(Qf<0?m:Qf+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?zV[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qt[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zg+bias[u]-hold,q.qS,u,q.qr+c};
uint64_t key=p.key^QO[u];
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
if(int(buf.size())>qy){
nth_element(buf.begin(),buf.begin()+qy,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qy);
}
zR.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zR[j];
t=qR[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q8});e->qS=hist.size()-1;
}
}
qR.swap(zR);
}
for(auto e:{qR[0].top,qR[0].alt})if(e.val>-1e80){
qI qd;
for(int k=e.qS;k>=0;k=hist[k].qS)qd.push_back(hist[k].u);
if(!rev)reverse(qd.begin(),qd.end());
qP(qd);
}
}
bool QI(){
qI ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qV(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qI qs=cover();
qI qb(n,-1),zm;
for(int u=0;u<n;++u){
if(qs[u]<0) zm.push_back(u);
else qb[qs[u]]=u;
}
if(zm.size()==1)return qa.qi<=qj;
if(zm.size()==3&&weave(zm,qb))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zm.size();
int qy=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qD()<1.6;z++){
braid(zm,qb,z?qy:qy/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qI ze[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qb[u]) ze[s].push_back(u);
Qp(ze[0],ze[1],min(zI*.65,qD()+.25),22);
}
if(zn)return false;
qI z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qD()<zI*.25;++mode){
bool back=mode%2;
qI forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?zV[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qI qd=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qd[i]]=i;
Sol v=eval(qd);
qP(qd);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qP(qV(qd,back,0));
qP(qV(qd,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zw[x],zw[y])>0;});
qP(qV(ql,false,0));
qP(qV(ql,true,0));
return false;
}
bool Qm=false;
qI matching(double qm,double zP,double noise,double qc,const vector<qI>& pieces={}){
const bool q2=!pieces.empty();
int m=q2?int(pieces.size()):n+1;
auto expand=[&](const qI& qb){
qI qd;
qd.reserve(n);
for(int u=qb[m-1];u!=m-1;u=qb[u]){
if(!q2) qd.push_back(u);
else qd.insert(qd.end(),pieces[u].begin(),pieces[u].end());
}
return qd;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q2){
Link e=zp[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zu-e.qp/qm;
continue;
}
double w=rho*zp[u][v].zu-zp[u][v].qp/qm;
if(u<n&&v<n){
if(qZ[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zP*max(0LL,-zQ(zw[u],zw[v]))*zo;
}
qr(u,v)=w+noise*z8()/n;
}
vector<int> zU(m,-1),qb(m,-1),qS(m);
vector<double> zj(m),qG(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zt=1e70)->bool{
fill(qG.begin(),qG.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zF=-1;
double QK=0;
while (u!=-1){
double zd=u==QH?0:QK-qr(u,qb[u])+zj[qb[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qG[j]){
qG[j]=d;
qS[j]=u;
}
if(v<0||qG[j]<qG[v]||(qG[j]==qG[v]&&zU[j]<0)) v=j;
}
if(v<0||qG[v]>1e60||qG[v]>zt+1e-12)return false;
QK=qG[v];
done[v]=1;
zF=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qG[j]-QK;
while (zF>=0){
u=qS[zF];
zU[zF]=u;
swap(qb[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qD()>=qc)return{};
if(!augment(row))return{};
}
if(zn&&zP==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q2) for(auto& qd:pieces) for(int i=1;i<int(qd.size());++i){
Link e=zp[qd[i-1]][qd[i]];
internal+=rho*e.zu-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qv)->void{
if(qD()>=qc||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qb[i]);
double Q2=log(qm)-1.+Q/qm-sum-z4.qi*zo;
if(Q2<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qE> Qh;
for(int i=0;i<m;++i) if(!Qh[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qh[u];u=qb[u]){
Qh.set(u);
++size;
if(!locked[qb[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qP(expand(qb));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qb,oldOwner=zU;
auto oldPotential=zj;
int QN=0;
for(int u:cycle){
if(qD()>=qc||explored>40000){complete=false;break;}
int v=qb[u];
qb[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zj[v]+Q2-qa.za();
if(augment(u,zt)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qb=oldNext;
zU=oldOwner;
zj=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qb[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q2&&leafBound<=qa.za()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z5(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(z5[i]<0){
for(int j=i;z5[j]<0;j=qb[j]) z5[j]=zk;
++zk;
}
priority_queue<Join> Q4;
auto qN=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qb[u],y=qb[v];
Q4.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zk>1){
if(qD()>=qc||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z5[u]==z5[v]||qb[u]!=x||qb[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qb[u],qb[v]);
--zk;
for(int i=0;i<m;++i){ qN(u,i);qN(v,i); }
}
return expand(qb);
}
void zJ(double qc){
if(n<12)return;
vector<double> z7(n);
qI cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qD()<qc;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zO=[&](int u,int v){return n*(zp[u][v].qp/qm-rho*zp[u][v].zu);};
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
bitset<qE> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qI> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qP(matching(qm,0.,0.,min(qc,qD()+.014),QP));
}
}
struct Node{
zh zB,zY;
int begin,end;
};
struct Edge{
int u,to;
zh qt;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.za()+1e-11;
}
void zg(vector<Node>& qY,vector<Edge>& qe,double qc,bool qF=false,bool full=false){
auto QM=[&](const qI& zz,zh=INF){
if(qF) qP(qI(zz.rbegin(),zz.rend()));
else qP(zz);
};
int end=qY.size()-1;
qY[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qH=qY[i];
int qP=qH.begin;
for(int j=qH.begin;j<qH.end;++j){
Edge x=qe[j];
if(qY[x.to].zY==INF)continue;
x.qt+=qY[x.to].zY;
qH.zY=min(qH.zY,x.qt);
qe[qP++]=x;
}
qH.end=qP;
for(int j=qH.begin;j<qH.end;++j) qe[j].qt-=qH.zY;
}
if(qY[0].zY>=INF)return;
const zh Qj=qj-zi-qY[0].zY;
qI qd;
qd.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qt) ++e;
qd.push_back(qe[e].u);
i=qe[e].to;
}
QM(qd,qj-Qj);
if(Qj<0)return;
vector<zh> QG(qY.size(),INF);
QG[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qH=qY[i];
int begin=qH.begin;
qH.begin=z3;
if(QG[i]<=Qj) for(int j=begin;j<qH.end;++j){
Edge x=qe[j];
zh qr=QG[i]+x.qt;
if(qr>Qj)continue;
QG[x.to]=min(QG[x.to],qr);
qe[z3++]=x;
}
qH.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zE=[&](int u,int v){
if(qF) swap(u,v);
return zp[u][v].qp/qm-rho*zp[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qD()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qD()>=qc)return;
const auto& qH=qY[i];
for(int j=qH.begin;j<qH.end;++j){
Edge& x=qe[j];
const auto& dest=qY[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zE(x.u,qe[p].u));
x.value=qk-lambda*zo*x.qt;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zN=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qH=qY[i];
int Ql=qH.begin;
double qk=-1e80;
for(int p=qH.begin;p<qH.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zN+=x.qt;
qp+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Qj;
qd.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qH=qY[i];
int Ql=-1;
double qk=-1e80;
for(int p=qH.begin;p<qH.end;++p){
double d=qe[p].value+zE(q8,qe[p].u);
if(d>qk&&qe[p].qt<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qd.push_back(x.u);
left-=x.qt;
q8=x.u;
i=x.to;
}
QM(qd,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zo*(double(Qj)-qj-lambda*zN+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zN<=Qj&&(lambda==1||zN==Qj) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zN>Qj){
lo=lambda; lowGain=qp; lowCost=zN;
} else{
hi=lambda; highGain=qp; highCost=zN;
if(lambda==1||zN==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qD()>=qc||Qj==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qj-Qj)*zo;
double zF=qa.za()-q0;
struct Label{ double zE; zh money; int qb; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qd.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qH,int qS,zh cash,double qx)->void{
if((++calls&2047)==0&&(qD()>=qc||calls>=350000)){
stop=true;
return;
}
if(qH==end){
if(qx>zF+1e-12){
QM(qd);
zF=qa.za()-q0;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qY[qH].begin;p<qY[qH].end;++p){
const Edge& x=qe[p];
if(x.qt>cash)continue;
double value=zE(qS,x.u)+x.value;
if(qx+value+(lambda-1)*cash*zo<=zF+1e-12)continue;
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
zh rest=cash-x.qt;
double zG=qx+zE(qS,x.u)-x.qt*zo;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zE>=zG){dominated=true;break;}
if(z.money<=rest&&z.zE<=zG) *link=z.qb;
else link=&z.qb;
}
if(dominated)continue;
labels.push_back({zG,rest,first[p]});
first[p]=int(labels.size())-1;
qd.push_back(x.u);
go(go,x.to,x.u,rest,zG);
qd.pop_back();
}
};
explore(explore,0,n,Qj,0.);
}
void QB(double qc){
using Set=bitset<qE>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qy=0;
for(int u=0;u<n;++u) qy+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qy);
}
if(peak>32&&n>20){
qI qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qE];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qR(1),zR;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qC(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qI qM;
int z6=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++z6;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QT=qY.size();
for(const auto& p:qR){
if((zd&255)==0&&(qD()>qc||qe.size()>680000||qY.size()>240000))return;
qY[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z6;++j) if(!p.z3[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(qZ[u]&~p.z3).any())continue;
if(++branches>30)return;
Set add=p.z3;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qC[h]==k&&zR[table[h]].z3!=add) h=(h+1)&65535;
if(qC[h]!=k){
if(zR.size()>=25000)return;
qC[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
qY.push_back({qY[zd].zB+zw[u].zB,INF,0,0});
}
qe.push_back({u,QT+table[h],qY[zd].zB*zw[u].zP,0});
}
qY[zd].end=int(qe.size());
++zd;
}
if(zR.empty())return;
qR.swap(zR);
}
if(qD()<qc&&qR.size()==1) zg(qY,qe,qc,false,true);
}
struct zM{
int Q1,Q6,QL,end;
};
struct zK{
qI qK;
int zL[qE];
zC zf[qE];
Sol value;
double qA=0;
zh Qj;
explicit zK(qI zz):qK(move(zz)),value(eval(qK)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qK[k];
zL[u]=k;
zf[k+1]=zf[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qK[i]:n; }
bool Q9(zM m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qK[i];
if(i+d-b>Hi[u])return false;
for(int v:zV[u]) if(zL[v]>=b&&zL[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qK[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zL[v]>=b&&zL[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qK[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qK[k]])return false;
}
return true;
}
double test(zM m,double qn,Sol& qX,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qK[a]]||a<Lo[qK[c]]))return qn;
zh Qe=0;
if(!zn){
zC left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qe=zQ(left,middle+right)+zQ(middle,right);
}
zh qi=value.qi+Qe;
if(qi>Qj)return qn;
int Qy=at(a-1),tail=at(d),x=qK[a],y=qK[b-1],u=qK[c],v=qK[d-1];
Link zy=zp[Qy][u]+zp[y][tail]-zp[Qy][x]-zp[v][tail];
if(b==c) zy=zy+zp[v][x]-zp[y][u];
else{
int f=qK[b],l=qK[c-1];
zy=zy+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qe*zo+rho*zy.zu;
if(qi>qj||value.qi>qj)
charge+=qA*zo*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zd=Q+value.qe.qp;
double gainChange=0;
if(zy.qp){
if(zd>0&&zd+zy.qp>0){
double r=double(zy.qp)/zd;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zy.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QJ&&!Q9(m)))return qn;
qX={qi,value.qe+zy};
return deltaScore;
}
void apply(zM m,Sol qX){
auto [a,b,c,d]=m;
auto begin=qK.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qX;
if(value.beats(qa)||value.qi<z4.qi) qP(qK);
}
void zZ(double qc,int sweeps){
Qj=max(qj,value.qi);
qA=value.qi>qj?1e9:0;
qI anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qD()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qD()>=qc)return;
double qn=1e-13;
Sol qX;
zM qk{};
auto consider=[&](zM m){
Sol zG;
double d=test(m,qn,zG);
if(d>qn){
qn=d;
qk=m;
qX=zG;
}
};
int lo=Lo[qK[i]],hi=Hi[qK[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qK[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qK[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qK[j]]<=i) consider({i,end,j,j+len});
}
if(qk.end){
apply(qk,qX);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qE],inE[qE];
void QR(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qD()<1.14;
if(pr&&!zn&&qj>=z4.qi&&qj-z4.qi<=qj/82)
QX=clamp(.047*qj/(qj-z4.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qI s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zw[i],zw[j])>0;});
int loc[qE];
zC cum[qE];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qE][qE];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zu-zp[i][j].qp/qm;
if(!zn){
zC p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zQ(zw[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zQ(zw[j],zw[i]);
z+=d*zo*.95*QX;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return qZ[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qZ[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qD()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qZ[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qZ[j]).any())continue;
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
int i=zr(n),j=0;
unsigned kind=zr(16);
if(kind<8){
int u=qd.qK[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zr(wanted.size()),zr(wanted.size()));
j=qd.zL[wanted[z7]];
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
int qw=min(n,kind<11?13:49);
j=i+zr(2*qw+1)-qw;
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
void QV(zK& r,double temp){
int i=zr(n);
int len=1;
if(zr(3)) len+=zr(min(n-i,zr(3)?4:14));
int e=i+len;
const qI& qK=r.qK;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qK[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zL[p]<i) lo=max(lo,r.zL[p]+1);
for(int s:zV[u]) if(r.zL[s]>=e) hi=min(hi,r.zL[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qK[i],y=qK[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zO=[&](int a,int b){
return zp[a][b].qp*slope-zp[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zO(a,x)+zO(y,b)-zO(a,b);
};
zC load=r.zf[e]-r.zf[i];
double q9[qE];
zh spare=r.Qj-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qK[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qr=zQ(r.zf[i]-r.zf[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zo:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qK[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qr=zQ(load,r.zf[j+len]-r.zf[e]);
q9[j]=qr<=spare?insert(u,r.at(j+len))-qr*zo:-1e80;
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
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zD(qI a,qI b,bool qg,double qc){
if(a==b||qD()>=qc)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qE],ib[qE];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qR(1,{0,0}),qb;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qE]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qD()>=qc)return;
int q0=qY.size();
qb.clear();
for(auto Q8:qR){
int x=Q8.x,y=Q8.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zL=qg?n-1-k:k;
if(zL<Lo[u]||zL>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q3=zw[u];
if(qg) swap(q3.zB,q3.zP);
if(index[i]<q0){
index[i]=int(qY.size());
qY.push_back({qY[at].zB+q3.zB,INF,0,0});
qb.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zB*q3.zP,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qb.empty())return;
qR.swap(qb);
}
zg(qY,qe,qc,qg);
}
void bridge(zK& r,double temp){
int k=zr(n),u=r.qK[k];
bool qg=zr(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zL[v];
if(qg) swap(k,j);
if(j==k+1)return;
zM qk{};
Sol pick;
double zI=temp*log(z8());
auto qN=[&](zM m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;qk=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qK[i]]-i);
if(Lo[r.qK[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qK[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qK[i]])continue;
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
void Zc(zK& qU,double qc,int qo){
double begin=qD();
if(qc<=begin)return;
bool qW=!zn&&z4.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zn&&qh) heat*=.48;
if(!zn&&qh&&!qo) heat=.094/n;
if(!qW&&!zn&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qI checkpoint=qU.qK;
qU.Qj=qW&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qD()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zn?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qW){
qI qa=ans;
zD(qa,qU.qK,qo&1,min(qc,qD()+.006));
zD(checkpoint,qU.qK,!(qo&1),min(qc,qD()+.006));
checkpoint=qU.qK;
nextJoin+=.16;
}
qU.qA=5+200*t*t*t;
if(t>.83&&qU.value.qi>qj) qU=zK(ans);
if(t>.83) qU.Qj=qj;
if(!qW&&!zn){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QV(qU,temp*.92);
}
for(int q3=0,zA=qW||zn?1024:448;q3<zA;++q3){
zM move=propose(qU);
if(!move.end)continue;
Sol qX;
double zt=temp*log(z8());
if(qU.test(move,zt,qX)>zt) qU.apply(move,qX);
}
}
}
qI Qo(qI ref,int qw,int qy,bool qF,double zP,
double bias,double qc,bool zT=false){
using q4=uint64_t;
if(qD()>=qc||int(ref.size())!=n)return{};
if(qF) reverse(ref.begin(),ref.end());
int loc[qE],rel[qE],z6[qE];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qw,qF?n-1-Hi[u]:Lo[u]);
z6[u]=min(i+qw,qF?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qF?zp[v][u]:zp[u][v];
return n*(e.qp/qm-rho*e.zu);
};
double row[qE]={},col[qE]={};
for(int q3=0;q3<4&&bias>0;++q3){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qw-1);
int right=a==n?n:min(n,loc[a]+2*qw+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q3&1)?b:a,v=(q3&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(z6[u]<n-1)continue; }
else if(rel[u]+1>z6[v]||z6[u]+1<rel[v] ||
(qF?qZ[v][u]:qZ[u][v]))continue;
double z=worth(u,v)-((q3&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q3&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q2((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q2[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zh{int u,zc;};
struct End{double qx;int u,zc;};
constexpr double weights[]={-0.15796,0.638765,-0.103401,0.031464,0.314977,-0.780804,-0.930275,1.82963,0.0798485,-0.243671,0.10657,0.180452};
auto terminalFeatures=[&](int u,auto visit,double* f){
double first=-1.5,second=-1.5,third=-1.5,s=.0;
double p1=-1.5,p2=-1.5,p3=-1.5;
int c=0;
visit([&](int v,double Zd,double Q7){
double a=worth(u,v);
p1=max(p1,a-.5*Zd);p2=max(p2,a-Zd);
p3=max(p3,a-.73*Zd+.09*Q7);
s+=a;c++;
if(a>first)third=second,second=first,first=a;
else if(a>second)third=second,second=a;
else third=max(third,a);
});
if(c<2)second=first;
if(c<3)third=second;
double r=log(max(1,c));
double x[]={1.,first,second,third,s/max(1,c),p1,p2,p3,r,first*r,second*r,p2*r};
copy_n(x,12,f);
};
struct Group{q4 qB;End qk,qu;double qt=0;};
vector<Zh> history;
history.reserve(2*qy*n);
vector<Group> qJ,qb;
const End empty{-1e80,n,-1};
qJ.push_back({(q4(1)<<qw)-1,{0,n,-1},empty});
int size=1;
while (size<qy*(4*qw+8)) size*=2;
vector<int> Q0(size,-1),qC(size,-1);
vector<q4> keys(size);
qb.reserve(qy*(qw+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zW;
int Qc=0;
if(zT){
qY.reserve(n*qy+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qy*4));
list.reserve(qy*(qw+2));
zW.resize(qy*(qw+2)+1);
}
const double Zg=(qF?-1.:1.)*n*zP*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qD()>=qc)return{};
int left=k-qw,right=min(n-1,k+qw);
q4 need[64]={},zl[64]={},released=0;
q4 full=(q4(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=q4(1)<<p;
zl[max(0,z6[u]-k)]|=q4(1)<<p;
for(int a:(qF?zV[u]:pre[u]))
if(loc[a]>=left) need[p]|=q4(1)<<(loc[a]-left);
}
for(int d=1;d<=qw;++d) zl[d]|=zl[d-1];
qb.clear();
list.clear();
for(const Group& g:qJ){
q4 z1=full&~g.qB;
q4 qz=z1&released;
if(!(g.qB&1)) qz&=1;
for(int d=0;d<qw&&qz;++d){
q4 Qk=z1&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qz&=Qk;break;}
}
if(!qz)continue;
const double* a=&q2[g.qk.u*(n+1)];
const double* b=&q2[g.qu.u*(n+1)];
zC crossed;
while (qz){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
q4 bit=q4(1)<<p;
z1^=bit;
if(qz&bit){
qz^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qx+a[u],t=g.qu.qx+b[u];
double value=max(s,t)-Zg*zQ(crossed,zw[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qu.zc};
q4 zb=(g.qB|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qC[h]==k&&qb[Q0[h]].qB!=zb) h=(h+1)&(size-1);
if(qC[h]!=k){
qC[h]=k;
keys[h]=zb;
Q0[h]=int(qb.size());
qb.push_back({zb,end,empty});
} else{
auto& e=qb[Q0[h]];
if(end.qx>e.qk.qx){e.qu=e.qk;e.qk=end;}
else if(end.qx>e.qu.qx) e.qu=end;
}
if(zT) list.push_back({Qc+int(&g-qJ.data()),u,Q0[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qb.empty())return{};
if(int(qb.size())>qy){
if(zP<=1.25&&k+3<n){
int maxKeep=min(int(qb.size()),2*qy);
if(maxKeep<int(qb.size()))
nth_element(qb.begin(),qb.begin()+maxKeep,qb.end(),[](const Group& a,const Group& b){return a.qk.qx>b.qk.qx;});
q4 enabled=0,qv[64]={},before[64]={};
int l=k+1-qw,r=min(n-1,k+1+qw);
q4 all=(1ULL<<(r-l+1))-1;
for(int j=max(l,0);j<=r;j++){
int u=ref[j];
if(rel[u]<=k+1&&z6[u]>=k+1)enabled|=1ULL<<(j-l);
for(int v:(qF?zV[u]:pre[u]))if(loc[v]>=l)qv[j-l]|=1ULL<<(loc[v]-l);
for(int t=max(l,0);t<=r;t++)if(t!=j&&!(qF?qZ[u]:succs[u])[ref[t]])before[j-l]|=1ULL<<(t-l);
}
for(int i=0;i<maxKeep;i++){
auto &v=qb[i];q4 M=all&~v.qB,opts=M&enabled;
if(!(v.qB&1))opts&=1;
for(q4 a=M;a;a&=a-1){
int p=__builtin_ctzll(a);
if(z6[ref[p+l]]<=k+1)opts&=1ULL<<p;
if(qv[p]&M)opts&=~(1ULL<<p);
}
if(!opts){v.qt=-1e9;continue;}
double Zd[64]={};
for(q4 a=opts;a;a&=a-1){
int p=__builtin_ctzll(a);
for(q4 b=before[p]&M;b;b&=b-1)
Zd[p]=max(Zd[p],worth(ref[l+__builtin_ctzll(b)],ref[l+p]));
}
auto QA=[&](End e){
if(e.qx<-1e50)return -1e90;
double f[12];
terminalFeatures(e.u,[&](auto send){
for(q4 a=opts;a;a&=a-1){
int p=__builtin_ctzll(a),u=ref[l+p];
send(u,Zd[p],1./(z6[u]-k));
}
},f);
return e.qx+.74*(inner_product(f,f+12,weights,0.)-bias*row[e.u]);
};
v.qt=max(QA(v.qk),QA(v.qu))-v.qk.qx;
}
for(int i=maxKeep;i<int(qb.size());i++)qb[i].qt=-1e8;
}
nth_element(qb.begin(),qb.begin()+qy,qb.end(),
[](const Group& a,const Group& b){return a.qk.qx+a.qt>b.qk.qx+b.qt;});
if(zT){
q4 Qd=(q4(1)<<qw)-1;
for(int i=qy;i<int(qb.size());++i) if(qb[i].qB==Qd){
swap(qb[i],qb[qy-1]);
break;
}
}
qb.resize(qy);
}
if(zT){
int q0=qY.size();
qY.resize(q0+qb.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qb.size());++i){
q4 key=qb[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qC[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qC[h]!=k)return{};
zW[Q0[h]]=q0+i;
}
int it=0;
for(int j=Qc;j<q0;++j){
Node& qH=qY[j];
qH.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zb];
if(to<0)continue;
int u=x.u;
zC q3=zw[u];
if(qF) swap(q3.zB,q3.zP);
qY[to].zB=qH.zB+q3.zB;
qe.push_back({u,to,qH.zB*q3.zP,0});
}
qH.end=qe.size();
}
Qc=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qb){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qu.qx>-1e75) save(g.qu);
}
qJ.swap(qb);
}
qI qd;
for(int i=qJ[0].qk.zc;i>=0;i=history[i].zc) qd.push_back(history[i].u);
if(!qF) reverse(qd.begin(),qd.end());
qP(qd);
if(zT&&qD()<qc) zg(qY,qe,qc,qF);
return qd;
}
void bandSearch(qI zd,int w,double qc){
if(qD()>=qc||zd.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qb;
vector<int> lookup(1<<(2*w),-1);
int where[qE],qv[qE];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qD()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qv[j-left]=qB;
}
int nextLayer=qY.size();
qb.clear();
unsigned qz=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qz|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zh zB=qY[id].zB;
unsigned q1=(qB&1)?qz&~qB:qz&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qv[j]&~qB)continue;
int u=zd[left+j],zb=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=qY.size();
qY.push_back({zB+zw[u].zB,INF,0,0});
qb.push_back(zb);
}
qe.push_back({u,lookup[zb],zB*zw[u].zP,0});
}
qY[id].end=qe.size();
}
masks.swap(qb);
if(qe.size()>800000||masks.empty())return;
}
zg(qY,qe,qc);
}
void remix(const qI& qd,double qc,int Qt){
qI ze[2];
int run=1+zr(6),QS=0;
for(int u:qd){
if(!zr(run)) QS^=1;
ze[QS].push_back(u);
}
Qp(ze[0],ze[1],qc,Qt);
}
void rescue(double qc){
for(int k=0;k<90&&qD()<qc&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qY=back?pre:zV;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qI qd=contract(cover(back),back,unique);
qP(qd);
if(qa.qi>qj) qP(qV(qd,back,0));
}
for(int it=0;qa.qi>qj&&qD()<qc;++it){
if(!q6.empty()){
zK work(q6);
work.zZ(min(qc,qD()+.08),12);
if(qa.qi>qj) bandSearch(q6,4,qc);
if(qa.qi>qj&&qD()<qc)
Qo(q6,14+it%3*5,160,it%2,1e11,0.,min(qc,qD()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qD()<qc;++t) remix(q6,qc,0);
}
if(qa.qi<=qj)return;
qI qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?zV[u]:pre[u];
if(!q1.empty()) qs[u]=q1[zr(q1.size())];
}
qI qd=contract(qs,back,unique);
qP(qd);
for(int dir=0;dir<2;++dir){
qI qX=qV(qd,dir,0);
qP(qX);
if(qa.qi<=qj)return;
if(!qX.empty()&&qD()<qc){
zK repair(qX);
repair.zZ(min(qc,qD()+.04),8);
}
}
}
}
qI bundles(const qI& Qd,double jitter,bool inverse){
struct Block{
qI qd;
int rel,z6;
double center;
bitset<qE> in,qS,qb;
};
vector<Block> q7(n);
int zU[qE],Qq[qE];
for(int k=0;k<n;++k){
int u=Qd[k];
zU[u]=u;
Qq[u]=k;
auto& b=q7[u];
b.qd={u};
b.rel=Lo[u];b.z6=Hi[u];
b.qS=qZ[u]; b.qb=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zp[u][v].qp/max(1.,Q+88000.*(n-1))-zp[u][v].zu*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qx=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zy=qx-.5*(row+col);
double zH=zy+.27*qx+jitter*(z8()-.5);
zH-=.12*abs(Qq[u]-Qq[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qd.size(),sz=len+y.qd.size();
if(sz>30||x.qd.back()!=u||y.qd.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto zV=(x.qb|y.qb)&~all;
if((pre&zV).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.z6,y.z6-len,n-sz-int(zV.count())});
if(lo>hi)continue;
for(int z:y.qd) zU[z]=a;
x.qd.insert(x.qd.end(),y.qd.begin(),y.qd.end());
x.rel=lo;x.z6=hi;x.in=all;x.qS=pre;x.qb=zV;
x.center+=y.center;
y.qd.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q7[a];
if(b.qd.empty())continue;
double k=b.center/b.qd.size();
double place=.75*k+.25*(b.rel+b.z6+b.qd.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qI hint;
for(auto [t,a]:sorted){
auto& qd=q7[a].qd;
hint.insert(hint.end(),qd.begin(),qd.end());
}
return qV(hint,inverse,0);
}
void Zi(double stop,double heat){
if(n<6||qD()>=stop)return;
double begin=qD();
int tries=0;
static int ban[qE][qE];
static int qC=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qE]={},in[qE]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qp*denom-z.zu*rho;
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
int z2=0; for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
bool narrow=z2<n*100;
double qm=heat/n;
int Qh[qE]={},Zf=0;
qI qJ=ans;
double qS=qa.za();
static float qr[qE][qE];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qE][qE];
vector<pair<int,int>> touched;
auto zA=[&](const qI& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qJ[k-1],v=qJ[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q5=6;
zK QE(ans);
double QC=0;
while(qD()<stop){
double rent=0;
if(QX>1){
qS=QE.value.za()-QC;
rent=(QX-1)*zo*clamp(6.2*(stop-qD())/(stop-begin)-.54,0.,1.);
}
zK r=QE;
double z0=QC,Qa=0;
qI branch;
double zS=-1e90;
double zx=qa.za();
++tries;++qC;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zr(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qm*(.3+z8())*(1.25-.82*(qD()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zr(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zL[list[zr(min(7,int(list.size())))]];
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
r.qA=3;
if(QX>1||(!narrow&&zr(8))){
struct Zb{
zK r;
int Qk;
double qA;
};
struct Pick{
zM m;Sol v;
int qb,who,u,vv;
double qx,tax;
};
vector<Zb> qR,QD;
qR.reserve(10);QD.reserve(10);
qR.push_back({QE,cut,QC});
double QW=.81+.14*z8();
int Qi=4+zr(4);
static int Qb[qE][qE];
for(int z=0;z<min(Qv,17)&&qD()<stop;z++){
Pick top[10];int num=0;
double qn=qS-.24/n;
for(int j=0;j<int(qR.size());j++){
auto& qH=qR[j];auto& p=qH.r;
int k=qH.Qk;
Qb[p.at(k-1)][p.at(k)]=qC;
double zd=p.value.za()-qH.qA;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qK[a]]||Lo[p.qK[b]]>a)return;
int l=p.at(a-1),x=p.qK[a],m=p.qK[b-1],y=p.qK[b],h=p.qK[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qC)return;
zh Qe=mode==0?0:zQ(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qi+Qe>qj)return;
double q=zd+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qe*zo;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qe-QE.value.qi);
if(val+.3*zs<=qn)return;
val+=.3*zs*z8();
if(val<=qn)return;
int zL=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zL=r;break;}
if(zL<num&&val<=top[zL].qx)return;
zM mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qi+Qe,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qH.qA+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zL==num)num=min(num+1,Qi);
while(zL&&top[zL-1].qx<val){top[zL]=top[zL-1];zL--;}
top[zL]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qx;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qE> F,G;
F.set(k);G.set(k);
auto add=[&](int i,bool left){
if(i<0||i>n)return;
if(left&&!F[i])a[A++]=i,F.set(i);
if(!left&&!G[i])b[B++]=i,G.set(i);
};
int h=z?4:7;
for(int s=-h;s<=h;s++)add(k+s,true),add(k+s,false);
int l=A,r=B;
if(k)for(int v:outE[p.qK[k-1]]){
add(p.zL[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qK[k]]){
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
for(int u:outE[p.qK[k-1]]){
int i=p.zL[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qK[k]]){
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
if(zn)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qR[p.who].r,p.qb,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qx=p.v.za()-p.tax-rent*(p.v.qi-QE.value.qi);
if(qx>max(zS,qS-.16/n)){zS=qx;branch=row.qK;Qa=p.tax;}
}
if(qa.za()>zx+1e-12)break;
qR.swap(QD);
}
}else
for(int t=0;t<Qv&&qD()<stop;t++){
zM qk{};
Sol qX;
double high=-1e9,zt=-(t?.62:.48)/n;
int qb=-1;
double zc=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zM QU{};
double bias=.019/n;
auto qN=[&](zM m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qC||ban[y][q]==qC)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qK[b]]+qr[r.qK[c-1]][x]-qr[y][r.qK[b]]-qr[r.qK[c-1]][u];
zC X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zh dc=zQ(X,Y+Z)+zQ(Y,Z);
zh qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qp=zy-zo*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qC)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qK[b]]==qC||ban[r.qK[c-1]][x]==qC)return;
check(z,r.qK[b],a+d-c);check(r.qK[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zs*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qu;qu=zc;zc=ql;QU=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zf)return;
Qh[i]=Zf;zc=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qK[a],y=r.qK[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qK[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qK[a-k]]<b-k)break;
qN({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qK[a+k]]>a)continue;
qN({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qK[b-k-1]]<b-1)continue;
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
if(zc>-1e8){
double merit=zc+min(bias,.23*(zc-qu+(close?0:zc-third)));
if(merit>high){
high=merit;qk=QU;qX=ins;qb=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Zf;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qK[cut-1]]){scan(r.zL[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qK[cut]]){scan(r.zL[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QL,qk.end})ban[r.at(k-1)][r.at(k)]=qC;
auto [a,b,c,d]=qk;
auto qA=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z0-=qA(a)+qA(b)+qA(d)+(b==c?0:qA(c));
r.apply(qk,qX);
z0+=qA(a)+qA(a+d-c)+qA(d)+(b==c?0:qA(a+d-b));
if(qa.za()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-z0>zS&&r.value.za()-z0>qS-.175/n){
zS=r.value.za()-z0;Qa=z0;branch=r.qK;
}
if(r.value.za()<zx-1./n)break;
cut=qb;
}
if(!qh&&tries%87==0)zD(ans,r.qK,zr(2),stop);
bool win=qa.za()>zx+1e-12;
if(win){zX=0;q5=max(6,q5-2);}
else if(++zX%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qS?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qJ=ans;QE=zK(ans);QC=zA(ans);qS=qa.za()-QC;
}else if(zS+Qa>zx-.86/n&&zS>qS+drift*log(z8())){
qJ=move(branch);qS=zS;QC=Qa;QE=zK(qJ);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qJ[j-1],v=qJ[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zA(qJ);qS=QE.value.za()-QC;
}
}
reset();
}
void search(){
if(QI()){Qm=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qD()+.75,zI*.35));
if(!qh) QB(min(hard*.2,qD()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zn))qf=min(qf,qD()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qD()>=qf)return;
QR();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qm&&qD()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qP(matching(denom,0.,0.,min(qf*.30,qD()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zK Ze(ans);
Ze.zZ(min(qf,qD()+.14),16);
if(zn&&qh) zJ(min(qf,qD()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zS=!qh&&z2<75*n;
qI Qg=q6;
if(!qh&&z4.qi<qj-qj/200){
for(int q3=0;q3<4&&qD()<qf*.13;++q3){
qI qd=bundles(q3<2?q6:ans,.02+q3*.019,q3%2);
if(eval(qd).qi>qj)continue;
zK zv(qd);
qP(qd);
zv.zZ(min(qf,qD()+.023),5);
zD(ans,zv.qK,q3%2,min(qf,qD()+.012));
}
}
double QY=qa.za();
int zX=0;
for(int qo=0;qD()<qf;++qo){
if(qa.za()>QY+1e-8){QY=qa.za();zX=0;}
else ++zX;
if(zX>=5&&qD()>.94&&(n<=68||z2<=9*n))break;
bool qW=!zn&&z4.qi>=qj-qj/200;
if(zS&&!qW&&qD()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qI zv=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qD()+.50),true);
if(eval(zv).qi<=qj){
zK tune(zv);
tune.zZ(min(qf,qD()+.03),5);
}
}
if(!qh&&qD()<qf){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qD()+(qW?.25:.12)));
}
if(qW&&!qh&&qD()<qf){
int qw=qo%3==0?14:qo%3==1?21:10;
int qy=min(520,106000/n);
Qo(qo%3==0?q6:ans,qw,qy,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qD()+.49),true);
}
if(qo&&!qh){
double qc=min(qf,qD()+.035);
for(int k=0;k<3&&qD()<qc;++k) remix(ans,qc,qW?10:2);
}
if(zn&&qh&&qo) zJ(min(qf,qD()+.15));
qI old=ans;
qI qd=ans;
if(qo%4==2&&(qW||qh||qo>4)){
qI qu=(!qW&&!qh)?
bundles(q6,.1,zr(2)):qV(q6,zr(2),.6+z8()*2.);
Sol v=eval(qu);
if(v.qi<=qj){
qP(qu);
qd=move(qu);
} else if(qW) qd=q6;
}
if(qo&&qh&&qo%3==1){
qI qu=matching(max(1,Q+qa.qe.qp),zn?0.:5.,.02*z8(),min(qf,qD()+.12));
if(eval(qu).qi<=qj){
qP(qu);
qd=move(qu);
}
}
zK work(move(qd));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qh) slice*=.45;
if(zS&&!qW) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qf-reserve,qD()+slice),qo);
if(!qh&&qD()<qf){
double qc=min(qf,qD()+.050);
zD(ans,work.qK,qo&1,qc);
zD(ans,Qg,!(qo&1),qc);
zD(ans,old,qo&1,qc);
Qg=work.qK;
}
if(qD()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zK polish(ans);
polish.zZ(min(qf,qD()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zi(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
