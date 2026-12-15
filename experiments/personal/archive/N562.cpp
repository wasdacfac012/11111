#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qw = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q2 = Clock::now();
double zK = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q2).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zr(int count){ return (uint64_t(rng())*count)>>32; }
double z9(){ return (rng()+0.5)/4294967296.; }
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
zh qT(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zh value=0;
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
} zq;
struct Link{
int qp=0,zu=0;
Link operator+(Link b) const{ return{qp+b.qp,zu+b.zu}; }
Link operator-(Link b) const{ return{qp-b.qp,zu-b.zu}; }
};
struct zC{
zh zB=0,zZ=0;
zC operator+(zC b) const{ return{zB+b.zB,zZ+b.zZ}; }
zC operator-(zC b) const{ return{zB-b.zB,zZ-b.zZ}; }
};
zh zQ(zC a,zC b){ return b.zB*a.zZ-a.zB*b.zZ; }
int n,Q,Lo[qw],Hi[qw];
zh qj,zi;
double zm;
zC zw[qw];
Link zb[qw][qw];
qE pre[qw],z2[qw],topo;
bitset<qw> q3[qw],succs[qw];
bool qi=true,zp=true;
struct Sol{
zh qg=INF;
Link qe;
double qY() const{
return log(max(1e-100,double(Q+qe.qp))) - qg*zm - qe.zu*rho;
}
bool beats(const Sol& qu) const{
if(qg==INF)return false;
if(qg>qj||qu.qg>qj)return qg<qu.qg;
return qY()>qu.qY()+1e-13;
}
};
Sol qa,z5;
qE ans,q6;
bool readProblem(){
n=zq.qT();
if(n<1||n>=qw)return false;
zh Q6=zq.qT();
qj=zq.qT();
zm=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qT(true);
zw[i]={zq.qT(),zq.qT()};
zi+=Q6*zw[i].zZ+zq.qT()*zw[i].zB;
if(zQ(zw[i],zw[0])) zp=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zb[i][j].qp=zq.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zb[i][j].zu=zq.qT(true);
int m=zq.qT();
qi=(m==0);
while (m--){
int u=zq.qT()-1,v=zq.qT()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qT()-1;
Hi[u]=zq.qT()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:z2[u]){
q3[v]|=q3[u];
q3[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qP[v]) topo.push_back(v);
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
zh context=0;
bitset<qw> Qh;
int q9=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qg+=context*zw[u].zZ;
context+=zw[u].zB;
value.qe=value.qe+zb[q9][u];
q9=u;
}
return value;
}
void qR(const qE& qc){
Sol v=eval(qc);
if(v.qg<z5.qg){
z5=v;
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
vector<int> qI(n),qv(n),q5(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q5[qA]=q5[qA&(qA-1)]+zw[__builtin_ctz(qA)].zB;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qv[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q5[qA]*zw[u].zZ);
}
}
qE zA;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qd]+q5[qA]*zw[u].zZ){
zA.push_back(u);
qA=qd;
break;
}
}
}
qR(zA);
if(n>11)return false;
zA.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qS)->void{
if((++calls&4095)==0&&qz()>zK*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qR(zA);
return;
}
for(int s=qv[zA.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zh qg=cur.qg+q5[z4]*zw[u].zZ;
if(qI[u]&~z4||qg+tail[qd]>qj)continue;
zA.push_back(u);
visit(visit,qd,{qg,cur.qe+zb[qS][u]},u);
zA.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qV(const qE& hint,bool qh,double focus){
vector<int> Qc(n),rel(n),QE(n),qP(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qc[u]=qh?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qP[u]=(qh?z2[u]:pre[u]).size();
}
for(int i=0,zo=0;i<n;++i){
zo+=QE[i];
QE[i]=i+1-zo;
}
qE result;
int q9=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qc[u]>bound)continue;
Link zP=qh?zb[u][q9]:zb[q9][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zu)+.04*z9());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qh?pre[pick]:z2[pick])) --qP[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
q9=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qh=false){
qE qs(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qx)->bool{
for(int v:(qh?pre[u]:z2[u])) if(Qb[v]!=qx){
Qb[v]=qx;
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
qE contract(qE qs,bool qh,bool& unique){
vector<zC> size(zw,zw+n);
vector<qE> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qE qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
zh zy=u<0?0:zQ(size[u],size[v]);
if(u<0||(qh?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qU:q8[qs[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qh) reverse(qU.begin(),qU.end());
return qU;
}
void Qp(const qE& a,const qE& b,double zl,int Qt){
if(a.empty()||b.empty()||qz()>=zl)return;
const qE* ze[2]={&a,&b};
int QS[qw],where[qw],qI[qw]={};
int count[2]={int(a.size()),int(b.size())};
zh zB[2][qw]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QS[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zw[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zo=(count[0]+1)*stride;
struct Step{ zh qH; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zo);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zN=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*ze[s])[index],to=at+(s?1:stride);
if(zN<Lo[u]||zN>Hi[u]||qI[u]>zN-index||grid[to].low==INF)continue;
zh qr=zw[u].zZ*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qu=qj-zi-grid[0].low;
qE qc;
for(int at=0;at!=zo-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qu<0)return;
vector<array<double,2>> value(zo);
double zJ=1,low=1,high=0;
for(int it=0;it<Qt&&qz()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zb[u][v].qp/qm-zb[u][v].zu*rho; };
for(int at=zo-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qP ? -1e100:0.;
for(int h=0;h<zc.qP;++h)
future=max(future,zP(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qH*zm;
}
}
int q9=n;
zh qL=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zo-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zP(q9,cell.move[1].u)>value[at][0]+zP(q9,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
q9=x.u;
qc.push_back(q9);
at=x.to;
}
qR(qc);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qe.qp==qm)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zn,const qE& qd){
int a[3][qw],l[3]={},id[qw],at[qw],need[qw][3]={};
zh sum[3][qw]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zZ=1;
for(int pass=0;pass<9&&qz()<zK*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zK*.65)return false;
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
Link e=zb[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zw[u].zB)*zw[u].zZ*zm*zZ;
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
Sol r=eval(q);qR(q);
if(r.qg>qj){zZ*=10;continue;}
if(zZ>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qw],QY=1;
bool pr;
template<class F>void QA(F c,double Qw,int Qt,double q9){
double Q0[2][qw]={};
for(int h=0;h<Qt&&qz()<q9;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qw;
Q0[a][i]+=(v-Q0[a][i])*.76;
}
}
memcpy(qJ,Q0,sizeof Q0);
}
void braid(qE zn,const qE& qd,int qy,double zZ,double qb,bool rev,double Q4){
int m=zn.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qw],id[qw],Qc[qw],Qn[qw],Qs[qw]={};
qE ze[96];
zC suf[qw];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q9=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q9;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zw[u];if(rev)swap(a.zZ,a.zB);
suf[u]=suf[q9]+a;Qs[u]=Qs[q9]+1;q9=u;
}
}
static zh D[qw][qw],qH[qw][qw];
static double link[qw][qw];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zh q7=zi;
for(int i=0;i<m;i++)for(int u:ze[i]){
q7+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].zZ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qn[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].zZ;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
q7+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zb[v][u]:zb[u][v];
link[u][v]=e.qp/qm-e.zu*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qn[i]+1>Qc[j]||Qn[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qw][qw],Z[qw][qw],P[qw][qw];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zm*n*zZ;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||Qn[p]+1>Qc[q]||Qn[q]>Qc[p]+1)return -1e7;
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
struct End{double val;int qS,q9;zh qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qy*n);
State first{};first.alt=nil;first.top={0,-1,n,q7};
for(int i=0;i<m;i++)first.Qy[i]=ze[i][0];
vector<State> qN(1,first),zR;
int size=1;while(size<2*m*qy)size*=2;
vector<int> qx(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qy);
uint64_t QO[qw],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QO[i]=zv;}
double Zf=zZ*zm;
double bias[qw];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q4/n;
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qN.size());s++){
const auto& p=qN[s];auto a=p.Qy;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qf!=-1||Qc[a[i]]<k){Qf=-2;break;}
Qf=i;
}
if(Qf==-2)continue;
for(int i=Qf<0?0:Qf;i<(Qf<0?m:Qf+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.q9][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.q9][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zf+bias[u]-hold,q.qS,u,q.qr+c};
uint64_t key=p.key^QO[u];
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
zR.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zR[j];
t=qN[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q9});e->qS=hist.size()-1;
}
}
qN.swap(zR);
}
for(auto e:{qN[0].top,qN[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qS;k>=0;k=hist[k].qS)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QH(){
qE ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qV(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qg<=qj;
if(smallProblem())return true;
qE qs=cover();
qE qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qs[u]<0) zn.push_back(u);
else qd[qs[u]]=u;
}
if(zn.size()==1)return qa.qg<=qj;
if(zn.size()==3&&weave(zn,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zn.size();
int qy=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zn,qd,z?qy:qy/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qE ze[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) ze[s].push_back(u);
Qp(ze[0],ze[1],min(zK*.65,qz()+.25),22);
}
if(zp)return false;
qE z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zK*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?z2[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qg==qj&&unique)return true;
if(v.qg>qj){
qR(qV(qc,back,0));
qR(qV(qc,!back,0));
}
if(qa.qg<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zw[x],zw[y])>0;});
qR(qV(ql,false,0));
qR(qV(ql,true,0));
return false;
}
bool Qm=false;
qE matching(double qm,double zZ,double noise,double qb,const vector<qE>& pieces={}){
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
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q2){
Link e=zb[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zu-e.qp/qm;
continue;
}
double w=rho*zb[u][v].zu-zb[u][v].qp/qm;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zZ*max(0LL,-zQ(zw[u],zw[v]))*zm;
}
qr(u,v)=w+noise*z9()/n;
}
vector<int> zU(m,-1),qd(m,-1),qS(m);
vector<double> zj(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zt=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zH=-1;
double QJ=0;
while (u!=-1){
double q7=u==QG?0:QJ-qr(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=q7+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qS[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zU[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zt+1e-12)return false;
QJ=qD[v];
done[v]=1;
zH=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qD[j]-QJ;
while (zH>=0){
u=qS[zH];
zU[zH]=u;
swap(qd[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qb)return{};
if(!augment(row))return{};
}
if(zp&&zZ==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zb[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qv)->void{
if(qz()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q3=log(qm)-1.+Q/qm-sum-z5.qg*zm;
if(Q3<=qa.qY()+1e-12)return;
vector<int> cycle;
bitset<qw> Qh;
for(int i=0;i<m;++i) if(!Qh[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qh[u];u=qd[u]){
Qh.set(u);
++size;
if(!locked[qd[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qR(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zj;
int QN=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zj[v]+Q3-qa.qY();
if(augment(u,zt)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zj=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q2&&leafBound<=qa.qY()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z7(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(z7[i]<0){
for(int j=i;z7[j]<0;j=qd[j]) z7[j]=zk;
++zk;
}
priority_queue<Join> Q5;
auto qO=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qd[u],y=qd[v];
Q5.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qz()>=qb||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z7[u]==z7[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zL(double qb){
if(n<12)return;
vector<double> z8(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zb[u][v].qp/qm-rho*zb[u][v].zu);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z9();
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
bitset<qw> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qR(matching(qm,0.,0.,min(qb,qz()+.014),QP));
}
}
struct Node{
zh zB,zX;
int begin,end;
};
struct Edge{
int u,to;
zh qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qg<=qj&&upperLog<=qa.qY()+1e-11;
}
void zg(vector<Node>& qZ,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QL=[&](const qE& zA,zh=INF){
if(qM) qR(qE(zA.rbegin(),zA.rend()));
else qR(zA);
};
int end=qZ.size()-1;
qZ[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qB=qZ[i];
int qR=qB.begin;
for(int j=qB.begin;j<qB.end;++j){
Edge x=qe[j];
if(qZ[x.to].zX==INF)continue;
x.qH+=qZ[x.to].zX;
qB.zX=min(qB.zX,x.qH);
qe[qR++]=x;
}
qB.end=qR;
for(int j=qB.begin;j<qB.end;++j) qe[j].qH-=qB.zX;
}
if(qZ[0].zX>=INF)return;
const zh Qj=qj-zi-qZ[0].zX;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qj);
if(Qj<0)return;
vector<zh> QF(qZ.size(),INF);
QF[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qB=qZ[i];
int begin=qB.begin;
qB.begin=z4;
if(QF[i]<=Qj) for(int j=begin;j<qB.end;++j){
Edge x=qe[j];
zh qr=QF[i]+x.qH;
if(qr>Qj)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z4++]=x;
}
qB.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zG=[&](int u,int v){
if(qM) swap(u,v);
return zb[u][v].qp/qm-rho*zb[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qB=qZ[i];
for(int j=qB.begin;j<qB.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zG(x.u,qe[p].u));
x.value=qk-lambda*zm*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qB=qZ[i];
int Ql=qB.begin;
double qk=-1e80;
for(int p=qB.begin;p<qB.end;++p){
double d=qe[p].value+zG(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zO+=x.qH;
qp+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Qj;
qc.clear();
int q9=n;
for(int i=0;i!=end;){
const Node& qB=qZ[i];
int Ql=-1;
double qk=-1e80;
for(int p=qB.begin;p<qB.end;++p){
double d=qe[p].value+zG(q9,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qH;
q9=x.u;
i=x.to;
}
QL(qc,qj-left);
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
if(lambda<=1||qz()>=qb||Qj==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qj-Qj)*zm;
double zH=qa.qY()-q0;
struct Label{ double zG; zh money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qB,int qS,zh cash,double qK)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qB==end){
if(qK>zH+1e-12){
QL(qc);
zH=qa.qY()-q0;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=qZ[qB].begin;p<qZ[qB].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zG(qS,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zm<=zH+1e-12)continue;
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
zh rest=cash-x.qH;
double zI=qK+zG(qS,x.u)-x.qH*zm;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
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
explore(explore,0,n,Qj,0.);
}
void QB(double qb){
using Set=bitset<qw>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qy=0;
for(int u=0;u<n;++u) qy+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qy);
}
if(peak>32&&n>20){
qE qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qw];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qN(1),zR;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qx(65536,-1);
int q7=0;
for(int k=0;k<n;++k){
qE qL;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QT=qZ.size();
for(const auto& p:qN){
if((q7&255)==0&&(qz()>qb||qe.size()>680000||qZ.size()>240000))return;
qZ[q7].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z4[qL[j]]){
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
while (qx[h]==k&&zR[table[h]].z4!=add) h=(h+1)&65535;
if(qx[h]!=k){
if(zR.size()>=25000)return;
qx[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
qZ.push_back({qZ[q7].zB+zw[u].zB,INF,0,0});
}
qe.push_back({u,QT+table[h],qZ[q7].zB*zw[u].zZ,0});
}
qZ[q7].end=int(qe.size());
++q7;
}
if(zR.empty())return;
qN.swap(zR);
}
if(qz()<qb&&qN.size()==1) zg(qZ,qe,qb,false,true);
}
struct zD{
int Q2,Q7,QK,end;
};
struct zE{
qE qG;
int zN[qw];
zC zf[qw];
Sol value;
double qt=0;
zh Qj;
explicit zE(qE zA):qG(move(zA)),value(eval(qG)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zN[u]=k;
zf[k+1]=zf[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool QX(zD m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zN[v]>=b&&zN[v]<d)return false;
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
double test(zD m,double qn,Sol& qX,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qi&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zh z6=0;
if(!zp){
zC left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
z6=zQ(left,middle+right)+zQ(middle,right);
}
zh qg=value.qg+z6;
if(qg>Qj)return qn;
int Qy=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zy=zb[Qy][u]+zb[y][tail]-zb[Qy][x]-zb[v][tail];
if(b==c) zy=zy+zb[v][x]-zb[y][u];
else{
int f=qG[b],l=qG[c-1];
zy=zy+zb[v][f]+zb[l][x]-zb[y][f]-zb[l][u];
}
double charge=z6*zm+rho*zy.zu;
if(qg>qj||value.qg>qj)
charge+=qt*zm*(max(0LL,qg-qj)-max(0LL,value.qg-qj));
int q7=Q+value.qe.qp;
double gainChange=0;
if(zy.qp){
if(q7>0&&q7+zy.qp>0){
double r=double(zy.qp)/q7;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zy.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!QX(m)))return qn;
qX={qg,value.qe+zy};
return deltaScore;
}
void apply(zD m,Sol qX){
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
if(value.beats(qa)||value.qg<z5.qg) qR(qG);
}
void zY(double qb,int sweeps){
Qj=max(qj,value.qg);
qt=value.qg>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qb)return;
double qn=1e-13;
Sol qX;
zD qk{};
auto consider=[&](zD m){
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
Qj=max(qj,value.qg);
}
}
}
}
};
vector<int> outE[qw],inE[qw];
void QR(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qz()<1.14;
if(pr&&!zp&&qj>=z5.qg&&qj-z5.qg<=qj/82)
QY=clamp(.047*qj/(qj-z5.qg+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qg<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zw[i],zw[j])>0;});
int loc[qw];
zC cum[qw];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qw][qw];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zb[i][j].zu-zb[i][j].qp/qm;
if(!zp){
zC p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zQ(zw[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zQ(zw[j],zw[i]);
z+=d*zm*.95*QY;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},zp?.34:.64,15,qz()+.062);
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
zD propose(const zE& qc){
int i=zr(n),j=0;
unsigned kind=zr(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zr(wanted.size()),zr(wanted.size()));
j=qc.zN[wanted[z8]];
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
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zr(min(z3/2,8));
int right=zr(2)?left:1+zr(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zr(min(z3-1,12));
int k=zr(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zE& r,double temp){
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
for(int p:pre[u]) if(r.zN[p]<i) lo=max(lo,r.zN[p]+1);
for(int s:z2[u]) if(r.zN[s]>=e) hi=min(hi,r.zN[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zP=[&](int a,int b){
return zb[a][b].qp*slope-zb[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zC load=r.zf[e]-r.zf[i];
double za[qw];
zh spare=r.Qj-r.value.qg;
za[i]=insert(r.at(i-1),r.at(e));
double qk=za[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qr=zQ(r.zf[i]-r.zf[j],load);
za[j]=qr<=spare?insert(r.at(j-1),u)-qr*zm:-1e80;
qk=max(qk,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qr=zQ(load,r.zf[j+len]-r.zf[e]);
za[j]=qr<=spare?insert(u,r.at(j+len))-qr*zm:-1e80;
qk=max(qk,za[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(za[j]+9*temp>qk) sum+=exp((za[j]-qk)/temp);
za[j]=sum;
}
int j=lower_bound(za+lo,za+hi+1,z9()*sum)-za;
if(j==i||j>hi)return;
zD m=j<i?zD{j,i,i,e}:zD{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zF(qE a,qE b,bool qh,double qb){
if(a==b||qz()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qw],ib[qw];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qN(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qw]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int q0=qZ.size();
qd.clear();
for(auto Q8:qN){
int x=Q8.x,y=Q8.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zN=qh?n-1-k:k;
if(zN<Lo[u]||zN>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q4=zw[u];
if(qh) swap(q4.zB,q4.zZ);
if(index[i]<q0){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zB+q4.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zB*q4.zZ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qN.swap(qd);
}
zg(qZ,qe,qb,qh);
}
void bridge(zE& r,double temp){
int k=zr(n),u=r.qG[k];
bool qh=zr(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zN[v];
if(qh) swap(k,j);
if(j==k+1)return;
zD qk{};
Sol pick;
double zK=temp*log(z9());
auto qO=[&](zD m){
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
qO({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qO({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qO({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qO({j,k+1-h,k+1-h,k+1});
}
}
if(qk.end) r.apply(qk,pick);
}
void Zc(zE& qU,double qb,int qo){
double begin=qz();
if(qb<=begin)return;
bool qW=!zp&&z5.qg>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zp&&qi) heat*=.48;
if(!zp&&qi&&!qo) heat=.094/n;
if(!qW&&!zp&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qU.qG;
qU.Qj=qW&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zp?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qW){
qE qa=ans;
zF(qa,qU.qG,qo&1,min(qb,qz()+.006));
zF(checkpoint,qU.qG,!(qo&1),min(qb,qz()+.006));
checkpoint=qU.qG;
nextJoin+=.16;
}
qU.qt=5+200*t*t*t;
if(t>.83&&qU.value.qg>qj) qU=zE(ans);
if(t>.83) qU.Qj=qj;
if(!qW&&!zp){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QV(qU,temp*.92);
}
for(int q4=0,zo=qW||zp?1024:448;q4<zo;++q4){
zD move=propose(qU);
if(!move.end)continue;
Sol qX;
double zt=temp*log(z9());
if(qU.test(move,zt,qX)>zt) qU.apply(move,qX);
}
}
}
qE Qo(qE ref,int qC,int qy,bool qM,double zZ,
double bias,double qb,bool zT=false){
using zM=uint64_t;
if(qz()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qw],rel[qw],Qc[qw];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qM?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qC,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zb[v][u]:zb[u][v];
return n*(e.qp/qm-rho*e.zu);
};
double row[qw]={},col[qw]={};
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
struct Zg{int u,zd;};
struct End{double qK;int u,zd;};
struct Group{zM qA;End qk,qu;};
vector<Zg> history;
history.reserve(2*qy*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zM(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qy*(4*qC+8)) size*=2;
vector<int> Q1(size,-1),qx(size,-1);
vector<zM> keys(size);
qd.reserve(qy*(qC+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zV;
int Qd=0;
if(zT){
qZ.reserve(n*qy+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qy*4));
list.reserve(qy*(qC+2));
zV.resize(qy*(qC+2)+1);
}
const double Zf=(qM?-1.:1.)*n*zZ*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zM need[64]={},zl[64]={},released=0;
zM full=(zM(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zM(1)<<p;
zl[max(0,Qc[u]-k)]|=zM(1)<<p;
for(int a:(qM?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zM(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zM z1=full&~g.qA;
zM qv=z1&released;
if(!(g.qA&1)) qv&=1;
for(int d=0;d<qC&&qv;++d){
zM Qk=z1&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qv&=Qk;break;}
}
if(!qv)continue;
const double* a=&q2[g.qk.u*(n+1)];
const double* b=&q2[g.qu.u*(n+1)];
zC crossed;
while (qv){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zM bit=zM(1)<<p;
z1^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qA)){
double s=g.qk.qK+a[u],t=g.qu.qK+b[u];
double value=max(s,t)-Zf*zQ(crossed,zw[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zd:g.qu.zd};
zM zc=(g.qA|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&qd[Q1[h]].qA!=zc) h=(h+1)&(size-1);
if(qx[h]!=k){
qx[h]=k;
keys[h]=zc;
Q1[h]=int(qd.size());
qd.push_back({zc,end,empty});
} else{
auto& e=qd[Q1[h]];
if(end.qK>e.qk.qK){e.qu=e.qk;e.qk=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zT) list.push_back({Qd+int(&g-qF.data()),u,Q1[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qy){
nth_element(qd.begin(),qd.begin()+qy,qd.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zT){
zM Qe=(zM(1)<<qC)-1;
for(int i=qy;i<int(qd.size());++i) if(qd[i].qA==Qe){
swap(qd[i],qd[qy-1]);
break;
}
}
qd.resize(qy);
}
if(zT){
int q0=qZ.size();
qZ.resize(q0+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zM key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qx[h]!=k)return{};
zV[Q1[h]]=q0+i;
}
int it=0;
for(int j=Qd;j<q0;++j){
Node& qB=qZ[j];
qB.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zc];
if(to<0)continue;
int u=x.u;
zC q4=zw[u];
if(qM) swap(q4.zB,q4.zZ);
qZ[to].zB=qB.zB+q4.zB;
qe.push_back({u,to,qB.zB*q4.zZ,0});
}
qB.end=qe.size();
}
Qd=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.qk);
if(g.qu.qK>-1e75) save(g.qu);
}
qF.swap(qd);
}
qE qc;
for(int i=qF[0].qk.zd;i>=0;i=history[i].zd) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qR(qc);
if(zT&&qz()<qb) zg(qZ,qe,qb,qM);
return qc;
}
void bandSearch(qE q7,int w,double qb){
if(qz()>=qb||q7.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qw],qI[qw];
for(int k=0;k<n;++k) where[q7[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=q7[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qI[j-left]=qA;
}
int nextLayer=qZ.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=q7[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
zh zB=qZ[id].zB;
unsigned q1=(qA&1)?qv&~qA:qv&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qI[j]&~qA)continue;
int u=q7[left+j],zc=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=qZ.size();
qZ.push_back({zB+zw[u].zB,INF,0,0});
qd.push_back(zc);
}
qe.push_back({u,lookup[zc],zB*zw[u].zZ,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(qZ,qe,qb);
}
void remix(const qE& qc,double qb,int Qt){
qE ze[2];
int run=1+zr(6),QS=0;
for(int u:qc){
if(!zr(run)) QS^=1;
ze[QS].push_back(u);
}
Qp(ze[0],ze[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qg>qj;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z2;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qg>qj) qR(qV(qc,back,0));
}
for(int it=0;qa.qg>qj&&qz()<qb;++it){
if(!q6.empty()){
zE work(q6);
work.zY(min(qb,qz()+.08),12);
if(qa.qg>qj) bandSearch(q6,4,qb);
if(qa.qg>qj&&qz()<qb)
Qo(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qg<=qj)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q6,qb,0);
}
if(qa.qg<=qj)return;
qE qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?z2[u]:pre[u];
if(!q1.empty()) qs[u]=q1[zr(q1.size())];
}
qE qc=contract(qs,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qE qX=qV(qc,dir,0);
qR(qX);
if(qa.qg<=qj)return;
if(!qX.empty()&&qz()<qb){
zE repair(qX);
repair.zY(min(qb,qz()+.04),8);
}
}
}
}
qE bundles(const qE& Qe,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qc;
double center;
bitset<qw> in,qS,qd;
};
vector<Block> q8(n);
int zU[qw],Qq[qw];
for(int k=0;k<n;++k){
int u=Qe[k];
zU[u]=u;
Qq[u]=k;
auto& b=q8[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qS=q3[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zb[u][v].qp/max(1.,Q+88000.*(n-1))-zb[u][v].zu*rho);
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
double zy=qK-.5*(row+col);
double zJ=zy+.27*qK+jitter*(z9()-.5);
zJ-=.12*abs(Qq[u]-Qq[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qS=pre;x.qd=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q8[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q8[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qV(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qw][qw];
static int qx=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qw]={},in[qw]={};
auto w=[&](int u,int v){
Link z=zb[u][v];return z.qp*denom-z.zu*rho;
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
int Qh[qw]={},Ze=0;
qE qF=ans;
double qS=qa.qY();
static float qr[qw][qw],pure[qw][qw];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)pure[i][j]=qr[i][j]=w(i,j);
static float qq[qw][qw];
vector<pair<int,int>> touched;
auto zo=[&](const qE& a){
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
int zW=0,q5=6;
zE Qz(ans);
double QC=0;
while(qz()<stop){
double rent=0;
if(QY>1){
qS=Qz.value.qY()-QC;
rent=(QY-1)*zm*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zE r=Qz;
double z0=QC,zS=0;
qE branch;
double zz=-1e90;
double zx=qa.qY();
++tries;++qx;
int op=0;
double ticket=z9()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zr(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qm*(.3+z9())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zr(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zN[list[zr(min(7,int(list.size())))]];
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
r.qt=3;
if(QY>1||(!narrow&&zr(8))){
struct Zb{
zE r;
int Qk;
double qt;
};
struct Pick{
zD m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Zb> qN,QD;
qN.reserve(10);QD.reserve(10);
qN.push_back({Qz,cut,QC});
double QW=.81+.14*z9();
int Qi=4+zr(4);
static int Qb[qw][qw];
for(int z=0;z<min(Qv,17)&&qz()<stop;z++){
Pick top[10];int num=0;Sol master=qa;double unpaid=master.qY()-1e-8;int QM=-1;zD bestMove{};
double qn=qS-.24/n;
for(int j=0;j<int(qN.size());j++){
auto& qB=qN[j];auto& p=qB.r;
int k=qB.Qk;
Qb[p.at(k-1)][p.at(k)]=qx;
double q7=p.value.qY()-qB.qt;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
zh z6=mode==0?0:zQ(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qg+z6>qj)return;
double raw=pure[l][y]+pure[m][t]+pure[h][x]-pure[l][x]-pure[m][y]-pure[h][t]-z6*zm;
if(raw+q7+qB.qt>unpaid){
Sol real={p.value.qg+z6,p.value.qe+zb[l][y]+zb[m][t]+zb[h][x]-zb[l][x]-zb[m][y]-zb[h][t]};
zD mm{a,b,b,d};
if(real.beats(master)&&(mode==1||p.QX(mm))){
master=real;unpaid=master.qY()-1e-8;QM=j;bestMove=mm;
}
}
if(Qb[u][v]==qx)return;
double q=q7+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-z6*zm;
double val=q+QW*loss(u,v)-rent*(p.value.qg+z6-Qz.value.qg);
if(val+.3*zs<=qn)return;
val+=.3*zs*z9();
if(val<=qn)return;
int zN=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zN=r;break;}
if(zN<num&&val<=top[zN].qK)return;
zD mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.QX(mv))return;
tsol={p.value.qg+z6,p.value.qe+zb[l][y]+zb[m][t]+zb[h][x]-zb[l][x]-zb[m][y]-zb[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qB.qt+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zN==num)num=min(num+1,Qi);
while(zN&&top[zN-1].qK<val){top[zN]=top[zN-1];zN--;}
top[zN]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qK;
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
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(QM>=0){
zE recovered=qN[QM].r;recovered.apply(bestMove,master);
double Q9=master.qY()-zo(recovered.qG)-rent*(master.qg-Qz.value.qg);
if(Q9>max(zz,qS-.16/n)){zz=Q9;branch=recovered.qG;zS=zo(branch);}
break;
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qN[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qK=p.v.qY()-p.tax-rent*(p.v.qg-Qz.value.qg);
if(qK>max(zz,qS-.16/n)){zz=qK;branch=row.qG;zS=p.tax;}
}
if(qa.qY()>zx+1e-12)break;
qN.swap(QD);
}
}else
for(int t=0;t<Qv&&qz()<stop;t++){
zD qk{};
Sol qX;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zd=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zD QU{};
double bias=.019/n;
auto qO=[&](zD m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qx||ban[y][q]==qx)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zC X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zh dc=zQ(X,Y+Z)+zQ(Y,Z);
zh qg=r.value.qg+dc;
if(qg>r.Qj)return;
double qp=zy-zm*(dc+3*(max(0LL,qg-qj)-max(0LL,r.value.qg-qj)));
if(qp<=zt)return;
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
double ql=qp+min(floorGap,weak)*credit+zs*z9();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zd){
third=qu;qu=zd;zd=ql;QU=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Ze)return;
Qh[i]=Ze;zd=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qG[a-k]]<b-k)break;
qO({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qG[a+k]]>a)continue;
qO({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qG[b-k-1]]<b-1)continue;
qO({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qO({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qO({a,a+2,b,b+2});
if(!close){qO({a,a+1,b,b+2});qO({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qO({a,a+1,b,b+i});
qO({a,a+2,b,b+i});
if(b-a>i){qO({a,a+i,b,b+1});qO({a,a+i,b,b+i});}
}
}
}
}
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qu+(close?0:zd-third)));
if(merit>high){
high=merit;qk=QU;qX=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Ze;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zN[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zN[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q2,qk.Q7,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qx;
auto [a,b,c,d]=qk;
auto qt=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z0-=qt(a)+qt(b)+qt(d)+(b==c?0:qt(c));
r.apply(qk,qX);
z0+=qt(a)+qt(a+d-c)+qt(d)+(b==c?0:qt(a+d-b));
if(qa.qY()>zx+1e-12){break;}
if(t>=1&&r.value.qg<=qj&&r.value.qY()-z0>zz&&r.value.qY()-z0>qS-.175/n){
zz=r.value.qY()-z0;zS=z0;branch=r.qG;
}
if(r.value.qY()<zx-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zF(ans,r.qG,zr(2),stop);
bool win=qa.qY()>zx+1e-12;
if(win){zW=0;q5=max(6,q5-2);}
else if(++zW%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zz>qS?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qF=ans;Qz=zE(ans);QC=zo(ans);qS=qa.qY()-QC;
}else if(zz+zS>zx-.86/n&&zz>qS+drift*log(z9())){
qF=move(branch);qS=zz;QC=zS;Qz=zE(qF);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zo(qF);qS=Qz.value.qY()-QC;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zK-.015;
double qf=min(hard,max(qz()+.75,zK*.35));
if(!qi) QB(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=hard-.02;
if(range>=n*95&&(qi||zp))qf=min(qf,qz()+.61);
if(qa.qg>qj) rescue(hard);
if(qa.qg>qj||qz()>=qf)return;
QR();
if(qi){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zp){
for(int t=0;t<3&&!Qm&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zE Zd(ans);
Zd.zY(min(qf,qz()+.14),16);
if(zp&&qi) zL(min(qf,qz()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zz=!qi&&z3<75*n;
qE Qg=q6;
if(!qi&&z5.qg<qj-qj/200){
for(int q4=0;q4<4&&qz()<qf*.13;++q4){
qE qc=bundles(q4<2?q6:ans,.02+q4*.019,q4%2);
if(eval(qc).qg>qj)continue;
zE zv(qc);
qR(qc);
zv.zY(min(qf,qz()+.023),5);
zF(ans,zv.qG,q4%2,min(qf,qz()+.012));
}
}
double QZ=qa.qY();
int zW=0;
for(int qo=0;qz()<qf;++qo){
if(qa.qY()>QZ+1e-8){QZ=qa.qY();zW=0;}
else ++zW;
if(zW>=5&&qz()>.94&&(n<=68||z3<=9*n))break;
bool qW=!zp&&z5.qg>=qj-qj/200;
if(zz&&!qW&&qz()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qE zv=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zv).qg<=qj){
zE tune(zv);
tune.zY(min(qf,qz()+.03),5);
}
}
if(!qi&&qz()<qf){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qW?.25:.12)));
}
if(qW&&!qi&&qz()<qf){
int qC=qo%3==0?14:qo%3==1?21:10;
int qy=min(520,106000/n);
Qo(qo%3==0?q6:ans,qC,qy,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qo&&!qi){
double qb=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zp&&qi&&qo) zL(min(qf,qz()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qW||qi||qo>4)){
qE qu=(!qW&&!qi)?
bundles(q6,.1,zr(2)):qV(q6,zr(2),.6+z9()*2.);
Sol v=eval(qu);
if(v.qg<=qj){
qR(qu);
qc=move(qu);
} else if(qW) qc=q6;
}
if(qo&&qi&&qo%3==1){
qE qu=matching(max(1,Q+qa.qe.qp),zp?0.:5.,.02*z9(),min(qf,qz()+.12));
if(eval(qu).qg<=qj){
qR(qu);
qc=move(qu);
}
}
zE work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zp&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qi) slice*=.45;
if(zz&&!qW) slice*=.68;
double reserve=qi?0.:.10;
Zc(work,min(qf-reserve,qz()+slice),qo);
if(!qi&&qz()<qf){
double qb=min(qf,qz()+.050);
zF(ans,work.qG,qo&1,qb);
zF(ans,Qg,!(qo&1),qb);
zF(ans,old,qo&1,qb);
Qg=work.qG;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zE polish(ans);
polish.zY(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qg<=qj)Zh(zK-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
