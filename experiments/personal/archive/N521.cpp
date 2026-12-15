#include <bits/stdc++.h>
using namespace std;
namespace routing{
using q5 = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qt = 501;
constexpr q5 INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zs = 4.30;
double qx(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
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
size_t q1=0,size=0;
int qd(){
if(q1==size){
size=fread(buffer,1,sizeof buffer,stdin);
q1=0;
if(!size)return -1;
}
return buffer[q1++];
}
q5 qU(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
q5 value=0;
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
int qp=0,zx=0;
Link operator+(Link b) const{ return{qp+b.qp,zx+b.zx}; }
Link operator-(Link b) const{ return{qp-b.qp,zx-b.zx}; }
};
struct zv{
q5 zD=0,zZ=0;
zv operator+(zv b) const{ return{zD+b.zD,zZ+b.zZ}; }
zv operator-(zv b) const{ return{zD-b.zD,zZ-b.zZ}; }
};
q5 zp(zv a,zv b){ return b.zD*a.zZ-a.zD*b.zZ; }
int n,Q,Lo[qt],Hi[qt];
q5 qk,zi;
double zm;
zv q0[qt];
Link zq[qt][qt];
qE pre[qt],z2[qt],topo;
bitset<qt> qI[qt],succs[qt];
bool qh=true,zo=true;
struct Sol{
q5 qj=INF;
Link qe;
double zb() const{
return log(max(1e-100,double(Q+qe.qp))) - qj*zm - qe.zx*rho;
}
bool beats(const Sol& qu) const{
if(qj==INF)return false;
if(qj>qk||qu.qj>qk)return qj<qu.qj;
return zb()>qu.zb()+1e-13;
}
};
Sol qa,z5;
qE ans,q7;
bool readProblem(){
n=zr.qU();
if(n<1||n>=qt)return false;
q5 Q5=zr.qU();
qk=zr.qU();
zm=1./qk;
for(int i=0;i<n;++i){
Q+=zr.qU(true);
q0[i]={zr.qU(),zr.qU()};
zi+=Q5*q0[i].zZ+zr.qU()*q0[i].zD;
if(zp(q0[i],q0[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qp=zr.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zx=zr.qU(true);
int m=zr.qU();
qh=(m==0);
while (m--){
int u=zr.qU()-1,v=zr.qU()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qU()-1;
Hi[u]=zr.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qI[u].count()));
for(int v:z2[u]){
qI[v]|=qI[u];
qI[v].set(u);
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
q5 context=0;
bitset<qt> z9;
int q9=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||z9[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!z9[v])return{};
z9.set(u);
value.qj+=context*q0[u].zZ;
context+=q0[u].zD;
value.qe=value.qe+zq[q9][u];
q9=u;
}
return value;
}
void qR(const qE& qc){
Sol v=eval(qc);
if(v.qj<z5.qj){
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
vector<int> qJ(n),qv(n),q6(all+1);
vector<q5> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q6[qA]=q6[qA&(qA-1)]+q0[__builtin_ctz(qA)].zD;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qv[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q6[qA]*q0[u].zZ);
}
}
qE zB;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qJ[u]&~qA)&&tail[qA]==tail[qd]+q6[qA]*q0[u].zZ){
zB.push_back(u);
qA=qd;
break;
}
}
}
qR(zB);
if(n>11)return false;
zB.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qT)->void{
if((++calls&4095)==0&&qx()>zs*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qR(zB);
return;
}
for(int s=qv[zB.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
q5 qj=cur.qj+q6[z4]*q0[u].zZ;
if(qJ[u]&~z4||qj+tail[qd]>qk)continue;
zB.push_back(u);
visit(visit,qd,{qj,cur.qe+zq[qT][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qW(const qE& hint,bool qi,double focus){
vector<int> Qd(n),rel(n),QF(n),qP(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qi?n-1-k:k;
rel[u]=qi?n-1-Hi[u]:Lo[u];
Qd[u]=qi?n-1-Lo[u]:Hi[u];
++QF[Qd[u]];
qP[u]=(qi?z2[u]:pre[u]).size();
}
for(int i=0,zC=0;i<n;++i){
zC+=QF[i];
QF[i]=i+1-zC;
}
qE result;
int q9=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double ql=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qd[u]>bound)continue;
Link zQ=qi?zq[u][q9]:zq[q9][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qp/qm-rho*zQ.zx)+.04*z8());
if(bid>ql){ql=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qi?pre[pick]:z2[pick])) --qP[v];
for(int j=i+1;j<Qd[pick];++j) --QF[j];
result.push_back(pick);
q9=pick;
}
if(qi) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qi=false){
qE qs(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qi?pre[u]:z2[u])) if(Qc[v]!=qy){
Qc[v]=qy;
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
qE contract(qE qs,bool qi,bool& unique){
vector<zv> size(q0,q0+n);
vector<qE> q8(n);
for(int i=0;i<n;++i) q8[i]={i};
qE qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q8[v].empty()){
q5 zA=u<0?0:zp(size[u],size[v]);
if(u<0||(qi?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qV:q8[qs[u]];
dest.insert(dest.end(),q8[u].begin(),q8[u].end());
q8[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qi) reverse(qV.begin(),qV.end());
return qV;
}
void Qp(const qE& a,const qE& b,double zl,int Qu){
if(a.empty()||b.empty()||qx()>=zl)return;
const qE* zf[2]={&a,&b};
int QT[qt],where[qt],qJ[qt]={};
int count[2]={int(a.size()),int(b.size())};
q5 zD[2][qt]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zf[s])[j];
QT[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+q0[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zC=(count[0]+1)*stride;
struct Step{ q5 qH; int u,to; };
struct Cell{
q5 low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zC);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zN=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zf[s])[index],to=at+(s?1:stride);
if(zN<Lo[u]||zN>Hi[u]||qJ[u]>zN-index||grid[to].low==INF)continue;
q5 qr=q0[u].zZ*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
q5 Qv=qk-zi-grid[0].low;
qE qc;
for(int at=0;at!=zC-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qv<0)return;
vector<array<double,2>> value(zC);
double zI=1,low=1,high=0;
for(int it=0;it<Qu&&qx()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zQ=[&](int u,int v){ return zq[u][v].qp/qm-zq[u][v].zx*rho; };
for(int at=zC-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qP ? -1e100:0.;
for(int h=0;h<zc.qP;++h)
future=max(future,zQ(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zI*x.qH*zm;
}
}
int q9=n;
q5 qM=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zC-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zQ(q9,cell.move[1].u)>value[at][0]+zQ(q9,cell.move[0].u);
if(cell.move[k].qH>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qH;
q9=x.u;
qc.push_back(q9);
at=x.to;
}
qR(qc);
if(constrained) low=zI;
else if(zI>1) high=zI;
else if(Q+qa.qe.qp==qm)break;
else continue;
zI=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zn,const qE& qd){
int a[3][qt],l[3]={},id[qt],at[qt],need[qt][3]={};
q5 sum[3][qt]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+q0[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zZ=1;
for(int pass=0;pass<9&&qx()<zs*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zs*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
q5 t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &ql=dp[z%M][i];ql=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zx*rho;
if(d>ql){ql=d;from[z][i]=j;}
}
ql-=(t-q0[u].zD)*q0[u].zZ*zm*zZ;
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
if(r.qj>qk){zZ*=10;continue;}
if(zZ>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qK[2][qt],QS=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double q9){
double QZ[2][qt]={};
for(int h=0;h<Qu&&qx()<q9;h++){
int a=h&1;
for(int i=0;i<n;i++){
double ql[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QZ[1-a][j];
if(q<=ql[9])continue;
int k=9;
while(k&&q>ql[k-1])ql[k]=ql[k-1],k--;
ql[k]=q;
}
double v=ql[9];
for(int k=8;k>=0;k--)v+=(ql[k]-v)*Qx;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qK,QZ,sizeof QZ);
}
void braid(qE zn,const qE& qd,int qz,double zZ,double qb,bool rev,double Q3){
int m=zn.size();
if(m<2||m>96||qx()>=qb)return;
int nx[qt],id[qt],Qd[qt],Qn[qt],Qt[qt]={};
qE zf[96];
zv suf[qt];
for(int i=0;i<m;i++){
auto& l=zf[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q9=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q9;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zv a=q0[u];if(rev)swap(a.zZ,a.zD);
suf[u]=suf[q9]+a;Qt[u]=Qt[q9]+1;q9=u;
}
}
static q5 D[qt][qt],qH[qt][qt];
static double link[qt][qt];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
q5 ze=zi;
for(int i=0;i<m;i++)for(int u:zf[i]){
ze+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].zZ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qI[x])[y]||Qn[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].zZ;
};
q5 x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
ze+=D[zf[i][0]][zf[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qp/qm-e.zx*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?qI[j][i]:qI[i][j])||Qn[i]+1>Qd[j]||Qn[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qt][qt],Z[qt][qt],P[qt][qt];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zm*n*zZ;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:qI[p])[q]||Qn[p]+1>Qd[q]||Qn[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,q9;q5 qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,ze};
for(int i=0;i<m;i++)first.Qz[i]=zf[i][0];
vector<State> qS(1,first),zR;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qz);
uint64_t QO[qt],zy=67438199;
for(int i=0;i<n;i++){zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;QO[i]=zy;}
double Ze=zZ*zm;
double bias[qt];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q3/n;
for(int k=0;k<n;k++){
if(qx()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qz;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qg!=-1||Qd[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
q5 c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qk?p.top.val+link[p.top.q9][u]:-1e90;
double y=p.alt.qr+c<=qk?p.alt.val+link[p.alt.q9][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qT,u,q.qr+c};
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
t=qS[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->q9});e->qT=hist.size()-1;
}
}
qS.swap(zR);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QI(){
qE qf=topo;
stable_sort(qf.begin(),qf.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qW(qf,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qj<=qk;
if(smallProblem())return true;
qE qs=cover();
qE qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qs[u]<0) zn.push_back(u);
else qd[qs[u]]=u;
}
if(zn.size()==1)return qa.qj<=qk;
if(zn.size()==3&&weave(zn,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zn.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qx()<1.6;z++){
braid(zn,qd,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qE zf[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) zf[s].push_back(u);
Qp(zf[0],zf[1],min(zs*.65,qx()+.25),22);
}
if(zo)return false;
qE z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zs*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z2[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qj==qk&&unique)return true;
if(v.qj>qk){
qR(qW(qc,back,0));
qR(qW(qc,!back,0));
}
if(qa.qj<=qk&&mode>=2)break;
}
stable_sort(qf.begin(),qf.end(),[](int x,int y){return zp(q0[x],q0[y])>0;});
qR(qW(qf,false,0));
qR(qW(qf,true,0));
return false;
}
bool Qm=false;
qE matching(double qm,double zZ,double noise,double qb,const vector<qE>& pieces={}){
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
Link e=zq[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zx-e.qp/qm;
continue;
}
double w=rho*zq[u][v].zx-zq[u][v].qp/qm;
if(u<n&&v<n){
if(qI[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zZ*max(0LL,-zp(q0[u],q0[v]))*zm;
}
qr(u,v)=w+noise*z8()/n;
}
vector<int> zU(m,-1),qd(m,-1),qT(m);
vector<double> zj(m),qC(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zw=1e70)->bool{
fill(qC.begin(),qC.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zG=-1;
double QK=0;
while (u!=-1){
double ze=u==QH?0:QK-qr(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=ze+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qC[j]){
qC[j]=d;
qT[j]=u;
}
if(v<0||qC[j]<qC[v]||(qC[j]==qC[v]&&zU[j]<0)) v=j;
}
if(v<0||qC[v]>1e60||qC[v]>zw+1e-12)return false;
QK=qC[v];
done[v]=1;
zG=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qC[j]-QK;
while (zG>=0){
u=qT[zG];
zU[zG]=u;
swap(qd[u],zG);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qb)return{};
if(!augment(row))return{};
}
if(zo&&zZ==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q3) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zq[qc[i-1]][qc[i]];
internal+=rho*e.zx-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qw)->void{
if(qx()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q2=log(qm)-1.+Q/qm-sum-z5.qj*zm;
if(Q2<=qa.zb()+1e-12)return;
vector<int> cycle;
bitset<qt> z9;
for(int i=0;i<m;++i) if(!z9[i]){
int size=0;
vector<int> Qy;
for(int u=i;!z9[u];u=qd[u]){
z9.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qR(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zj;
int QN=0;
for(int u:cycle){
if(qx()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zw=qr(u,v)-zj[v]+Q2-qa.zb();
if(augment(u,zw)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zj=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q3&&leafBound<=qa.zb()+1e-11)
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
priority_queue<Join> Q4;
auto qO=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q4.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qx()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zK(double qb){
if(n<12)return;
vector<double> z7(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zt(min(n,120)));
int center=zt(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zq[u][v].qp/qm-rho*zq[u][v].zx);};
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
bitset<qt> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qR(matching(qm,0.,0.,min(qb,qx()+.014),QP));
}
}
struct Node{
q5 zD,zX;
int begin,end;
};
struct Edge{
int u,to;
q5 qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qj<=qk&&upperLog<=qa.zb()+1e-11;
}
void zh(vector<Node>& qZ,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QM=[&](const qE& zB,q5=INF){
if(qN) qR(qE(zB.rbegin(),zB.rend()));
else qR(zB);
};
int end=qZ.size()-1;
qZ[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qD=qZ[i];
int qR=qD.begin;
for(int j=qD.begin;j<qD.end;++j){
Edge x=qe[j];
if(qZ[x.to].zX==INF)continue;
x.qH+=qZ[x.to].zX;
qD.zX=min(qD.zX,x.qH);
qe[qR++]=x;
}
qD.end=qR;
for(int j=qD.begin;j<qD.end;++j) qe[j].qH-=qD.zX;
}
if(qZ[0].zX>=INF)return;
const q5 Qj=qk-zi-qZ[0].zX;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QM(qc,qk-Qj);
if(Qj<0)return;
vector<q5> QG(qZ.size(),INF);
QG[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qD=qZ[i];
int begin=qD.begin;
qD.begin=z4;
if(QG[i]<=Qj) for(int j=begin;j<qD.end;++j){
Edge x=qe[j];
q5 qr=QG[i]+x.qH;
if(qr>Qj)continue;
QG[x.to]=min(QG[x.to],qr);
qe[z4++]=x;
}
qD.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
q5 lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zF=[&](int u,int v){
if(qN) swap(u,v);
return zq[u][v].qp/qm-rho*zq[u][v].zx;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qx()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qx()>=qb)return;
const auto& qD=qZ[i];
for(int j=qD.begin;j<qD.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double ql=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
ql=max(ql,qe[p].value+zF(x.u,qe[p].u));
x.value=ql-lambda*zm*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
q5 zP=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qD=qZ[i];
int Ql=qD.begin;
double ql=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zF(prevJob,qe[p].u);
if(d>ql){ql=d;Ql=p;}
}
const auto& x=qe[Ql];
zP+=x.qH;
qp+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
q5 left=Qj;
qc.clear();
int q9=n;
for(int i=0;i!=end;){
const Node& qD=qZ[i];
int Ql=-1;
double ql=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zF(q9,qe[p].u);
if(d>ql&&qe[p].qH<=left){
ql=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qH;
q9=x.u;
i=x.to;
}
QM(qc,qk-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zm*(double(Qj)-qk-lambda*zP+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Qj&&(lambda==1||zP==Qj) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Qj){
lo=lambda; lowGain=qp; lowCost=zP;
} else{
hi=lambda; highGain=qp; highCost=zP;
if(lambda==1||zP==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qx()>=qb||Qj==0||qm<=1)return;
const double q1=log(qm)-1.+Q/qm-(qk-Qj)*zm;
double zG=qa.zb()-q1;
struct Label{ double zF; q5 money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qD,int qT,q5 cash,double qL)->void{
if((++calls&2047)==0&&(qx()>=qb||calls>=350000)){
stop=true;
return;
}
if(qD==end){
if(qL>zG+1e-12){
QM(qc);
zG=qa.zb()-q1;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=qZ[qD].begin;p<qZ[qD].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zF(qT,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zm<=zG+1e-12)continue;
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
q5 rest=cash-x.qH;
double zH=qL+zF(qT,x.u)-x.qH*zm;
bool dominated=false;
int *link=&first[p],z9=0;
while (*link>=0&&z9++<32){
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
void QB(double qb){
using Set=bitset<qt>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qz=0;
for(int u=0;u<n;++u) qz+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qz);
}
if(peak>32&&n>20){
qE qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qt];
uint64_t zy=913187;
for(int u=0;u<n;++u){
zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;
hashes[u]=zy;
}
vector<Prefix> qS(1),zR;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int ze=0;
for(int k=0;k<n;++k){
qE qM;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QU=qZ.size();
for(const auto& p:qS){
if((ze&255)==0&&(qx()>qb||qe.size()>680000||qZ.size()>240000))return;
qZ[ze].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z4[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(qI[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zR[table[h]].z4!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zR.size()>=25000)return;
qy[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
qZ.push_back({qZ[ze].zD+q0[u].zD,INF,0,0});
}
qe.push_back({u,QU+table[h],qZ[ze].zD*q0[u].zZ,0});
}
qZ[ze].end=int(qe.size());
++ze;
}
if(zR.empty())return;
qS.swap(zR);
}
if(qx()<qb&&qS.size()==1) zh(qZ,qe,qb,false,true);
}
struct zO{
int Q1,Q6,QL,end;
};
struct zM{
qE qG;
int zN[qt];
zv zg[qt];
Sol value;
double qw=0;
q5 Qj;
explicit zM(qE zB):qG(move(zB)),value(eval(qG)),Qj(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zN[u]=k;
zg[k+1]=zg[k]+q0[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q8(zO m) const{
if(qh)return true;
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
double test(zO m,double qn,Sol& qY,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
q5 zJ=0;
if(!zo){
zv left=zg[b]-zg[a],middle=zg[c]-zg[b],right=zg[d]-zg[c];
zJ=zp(left,middle+right)+zp(middle,right);
}
q5 qj=value.qj+zJ;
if(qj>Qj)return qn;
int Qz=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zA=zq[Qz][u]+zq[y][tail]-zq[Qz][x]-zq[v][tail];
if(b==c) zA=zA+zq[v][x]-zq[y][u];
else{
int f=qG[b],l=qG[c-1];
zA=zA+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=zJ*zm+rho*zA.zx;
if(qj>qk||value.qj>qk)
charge+=qw*zm*(max(0LL,qj-qk)-max(0LL,value.qj-qk));
int ze=Q+value.qe.qp;
double gainChange=0;
if(zA.qp){
if(ze>0&&ze+zA.qp>0){
double r=double(zA.qp)/ze;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zA.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QJ&&!Q8(m)))return qn;
qY={qj,value.qe+zA};
return deltaScore;
}
void apply(zO m,Sol qY){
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
if(value.beats(qa)||value.qj<z5.qj) qR(qG);
}
void zY(double qb,int sweeps){
Qj=max(qk,value.qj);
qw=value.qj>qk?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zt(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qb)return;
double qn=1e-13;
Sol qY;
zO ql{};
auto consider=[&](zO m){
Sol zH;
double d=test(m,qn,zH);
if(d>qn){
qn=d;
ql=m;
qY=zH;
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
apply(ql,qY);
Qj=max(qk,value.qj);
}
}
}
}
};
vector<int> outE[qt],inE[qt];
static double turnCost[qt][qt];void QR(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qx()<1.14;
if(pr&&!zo&&qk>=z5.qj&&qk-z5.qj<=qk/82)
QS=clamp(.047*qk/(qk-z5.qj+.001*qk),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qj<=qk)qm=max(qm*.8,double(Q+qa.qe.qp));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zp(q0[i],q0[j])>0;});
int loc[qt];
zv cum[qt];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+q0[s[i]];}
static float qf[qt][qt];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zx-zq[i][j].qp/qm;
if(!zo){
zv p=q0[i]+q0[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zp(q0[s[k]],p)>0) l=k+1;
else h=k;
}
q5 d=zp(q0[s[a]],cum[l]-cum[a+1])+zp(cum[b]-cum[l],q0[s[b]]);
if(loc[i]>loc[j])d+=zp(q0[j],q0[i]);
z+=d*zm*.95*QS;
}
qf[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return qI[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qI[j]).any()?0.:-double(qf[i][j]);},zo?.34:.64,15,qx()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qf[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qI[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qI[j]).any())continue;
ranks.emplace_back(qf[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
if(n>=55&&qx()+.11<zs){
double mult=zm*min(6.,QS);
auto area=[&](zv a){
int l=0,h=n;
while(l<h){
int m=(l+h)/2;
if(zp(q0[s[m]],a)>0)l=m+1;else h=m;
}
return zp(cum[l],a);
};
q5 Qr[qt];
for(int u=0;u<n;u++)Qr[u]=area(q0[u]);
static q5 d2[qt][qt];
for(int u=0;u<n;u++)for(int v=0;v<n;v++)
d2[u][v]=Qr[u]+Qr[v]-area(q0[u]+q0[v])+max(0LL,zp(q0[v],q0[u]));
int z9[qt]={};
auto process=[&](int u,int v){
if(z9[v]==u+1)return;
z9[v]=u+1;
auto& a=inE[u];auto& b=outE[v];
if(a.empty()||b.empty())return;
double ql=.079/n;
for(int i=0;i<min(5,int(a.size()));i++)for(int j=0;j<min(5,int(b.size()));j++){
int p=a[i],q=b[j];
if(p==q||p==v||q==u)continue;
if(!qh){
int lo=max({Lo[p],Lo[u]-1,Lo[v]-2,Lo[q]-3});
int hi=min({Hi[p],Hi[u]-1,Hi[v]-2,Hi[q]-3});
if(lo>hi||qI[p][q]||qI[p][v]||qI[u][q])continue;
auto middle=(succs[p]|succs[u]|succs[v])&(qI[u]|qI[v]|qI[q]);
middle.reset(u);middle.reset(v);
if(middle.any())continue;
}
int z[]={p,u,v,q};
zv t=q0[p]+q0[u]+q0[v]+q0[q];
q5 zJ=Qr[p]+Qr[u]+Qr[v]+Qr[q]-area(t)-d2[p][u]-d2[u][v]-d2[v][q];
for(int i=0;i<4;i++){
zJ+=max(0LL,zp(q0[z[i]],t));
for(int j=0;j<i;j++)zJ-=max(0LL,zp(q0[z[j]],q0[z[i]]));
}
double sacrifice=qf[p][u]-qf[a[0]][u]+qf[v][q]-qf[v][b[0]];
ql=min(ql,sacrifice+mult*zJ);
}
turnCost[u][v]=clamp(ql,-.083/n,.079/n);
};
for(int i=0;i<n;i++){
if(!(i%32)&&qx()+.04>zs)break;
for(int j:outE[i])process(i,j);
}
for(int u=0;u<n;u++)for(bool rev:{false,true}){
auto& row=rev?inE[u]:outE[u];
auto z=[&](int v){
int i=rev?v:u,j=rev?u:v;
return qf[i][j]+.68*turnCost[i][j];
};
stable_sort(row.begin(),row.end(),[&](int x,int y){return z(x)<z(y);});
}
}
}
zO propose(const zM& qc){
int i=zt(n),j=0;
unsigned kind=zt(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zt(wanted.size()),zt(wanted.size()));
j=qc.zN[wanted[z7]];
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
void QW(zM& r,double temp){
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
for(int p:pre[u]) if(r.zN[p]<i) lo=max(lo,r.zN[p]+1);
for(int s:z2[u]) if(r.zN[s]>=e) hi=min(hi,r.zN[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zQ=[&](int a,int b){
return zq[a][b].qp*slope-zq[a][b].zx*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zv load=r.zg[e]-r.zg[i];
double za[qt];
q5 spare=r.Qj-r.value.qj;
za[i]=insert(r.at(i-1),r.at(e));
double ql=za[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
q5 qr=zp(r.zg[i]-r.zg[j],load);
za[j]=qr<=spare?insert(r.at(j-1),u)-qr*zm:-1e80;
ql=max(ql,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
q5 qr=zp(load,r.zg[j+len]-r.zg[e]);
za[j]=qr<=spare?insert(u,r.at(j+len))-qr*zm:-1e80;
ql=max(ql,za[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(za[j]+9*temp>ql) sum+=exp((za[j]-ql)/temp);
za[j]=sum;
}
int j=lower_bound(za+lo,za+hi+1,z8()*sum)-za;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zE(qE a,qE b,bool qi,double qb){
if(a==b||qx()>=qb)return;
if(qi){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qt],ib[qt];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(12*n);
qe.reserve(20*n);
qZ.push_back({0,INF,0,0});
int index[qt]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qb)return;
int q1=qZ.size();
qd.clear();
for(auto Q7:qS){
int x=Q7.x,y=Q7.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zN=qi?n-1-k:k;
if(zN<Lo[u]||zN>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zv q4=q0[u];
if(qi) swap(q4.zD,q4.zZ);
if(index[i]<q1){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zD+q4.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zD*q4.zZ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zh(qZ,qe,qb,qi);
}
void bridge(zM& r,double temp){
int k=zt(n),u=r.qG[k];
bool qi=zt(2);
const auto& adj=qi?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zt(adj.size()),zt(adj.size()))],j=r.zN[v];
if(qi) swap(k,j);
if(j==k+1)return;
zO ql{};
Sol pick;
double zs=temp*log(z8());
auto qO=[&](zO m){
Sol val;
double d=r.test(m,zs,val);
if(d>zs){zs=d;ql=m;pick=val;}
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
if(ql.end) r.apply(ql,pick);
}
void Zb(zM& qV,double qb,int qo){
double begin=qx();
if(qb<=begin)return;
bool qX=!zo&&z5.qj>=qk-qk/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zo&&qh) heat*=.48;
if(!zo&&qh&&!qo) heat=.094/n;
if(!qX&&!zo&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qV.qG;
qV.Qj=qX&&qo%3!=0?qk+qk/500:qk;
for(;;){
double t=(qx()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zo?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qX){
qE qa=ans;
zE(qa,qV.qG,qo&1,min(qb,qx()+.006));
zE(checkpoint,qV.qG,!(qo&1),min(qb,qx()+.006));
checkpoint=qV.qG;
nextJoin+=.16;
}
qV.qw=5+200*t*t*t;
if(t>.83&&qV.value.qj>qk) qV=zM(ans);
if(t>.83) qV.Qj=qk;
if(!qX&&!zo){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QW(qV,temp*.92);
}
for(int q4=0,zC=qX||zo?1024:448;q4<zC;++q4){
zO move=propose(qV);
if(!move.end)continue;
Sol qY;
double zw=temp*log(z8());
if(qV.test(move,zw,qY)>zw) qV.apply(move,qY);
}
}
}
qE Qo(qE ref,int qB,int qz,bool qN,double zZ,
double bias,double qb,bool zT=false){
using zL=uint64_t;
if(qx()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qt],rel[qt],Qd[qt];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qN?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qB,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zq[v][u]:zq[u][v];
return n*(e.qp/qm-rho*e.zx);
};
double row[qt]={},col[qt]={};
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
(qN?qI[v][u]:qI[u][v]))continue;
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
struct Zf{int u,zd;};
struct End{double qL;int u,zd;};
struct Group{zL qA;End ql,qu;};
vector<Zf> history;
history.reserve(2*qz*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zL(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qB+8)) size*=2;
vector<int> Q0(size,-1),qy(size,-1);
vector<zL> keys(size);
qd.reserve(qz*(qB+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zV;
int Qe=0;
if(zT){
qZ.reserve(n*qz+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qB+2));
zV.resize(qz*(qB+2)+1);
}
const double Ze=(qN?-1.:1.)*n*zZ*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zL need[64]={},zl[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zl[max(0,Qd[u]-k)]|=zL(1)<<p;
for(int a:(qN?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zL z1=full&~g.qA;
zL qv=z1&released;
if(!(g.qA&1)) qv&=1;
for(int d=0;d<qB&&qv;++d){
zL Qk=z1&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qv&=Qk;break;}
}
if(!qv)continue;
const double* a=&q3[g.ql.u*(n+1)];
const double* b=&q3[g.qu.u*(n+1)];
zv crossed;
while (qv){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zL bit=zL(1)<<p;
z1^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qA)){
double s=g.ql.qL+a[u],t=g.qu.qL+b[u];
double value=max(s,t)-Ze*zp(crossed,q0[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.ql.zd:g.qu.zd};
zL zc=(g.qA|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[Q0[h]].qA!=zc) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zc;
Q0[h]=int(qd.size());
qd.push_back({zc,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qL>e.ql.qL){e.qu=e.ql;e.ql=end;}
else if(end.qL>e.qu.qL) e.qu=end;
}
if(zT) list.push_back({Qe+int(&g-qF.data()),u,Q0[h]});
}
}
crossed=crossed+q0[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.ql.qL>b.ql.qL;});
if(zT){
zL Qf=(zL(1)<<qB)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qA==Qf){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zT){
int q1=qZ.size();
qZ.resize(q1+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zV[Q0[h]]=q1+i;
}
int it=0;
for(int j=Qe;j<q1;++j){
Node& qD=qZ[j];
qD.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zc];
if(to<0)continue;
int u=x.u;
zv q4=q0[u];
if(qN) swap(q4.zD,q4.zZ);
qZ[to].zD=qD.zD+q4.zD;
qe.push_back({u,to,qD.zD*q4.zZ,0});
}
qD.end=qe.size();
}
Qe=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.ql);
if(g.qu.qL>-1e75) save(g.qu);
}
qF.swap(qd);
}
qE qc;
for(int i=qF[0].ql.zd;i>=0;i=history[i].zd) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qR(qc);
if(zT&&qx()<qb) zh(qZ,qe,qb,qN);
return qc;
}
void bandSearch(qE ze,int w,double qb){
if(qx()>=qb||ze.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qt],qJ[qt];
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
int nextLayer=qZ.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=ze[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
q5 zD=qZ[id].zD;
unsigned q2=(qA&1)?qv&~qA:qv&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qJ[j]&~qA)continue;
int u=ze[left+j],zc=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=qZ.size();
qZ.push_back({zD+q0[u].zD,INF,0,0});
qd.push_back(zc);
}
qe.push_back({u,lookup[zc],zD*q0[u].zZ,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(qZ,qe,qb);
}
void remix(const qE& qc,double qb,int Qu){
qE zf[2];
int run=1+zt(6),QT=0;
for(int u:qc){
if(!zt(run)) QT^=1;
zf[QT].push_back(u);
}
Qp(zf[0],zf[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qx()<qb&&qa.qj>qk;++k){
bool back=k%2,unique;
auto& qZ=back?pre:z2;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zt(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qj>qk) qR(qW(qc,back,0));
}
for(int it=0;qa.qj>qk&&qx()<qb;++it){
if(!q7.empty()){
zM work(q7);
work.zY(min(qb,qx()+.08),12);
if(qa.qj>qk) bandSearch(q7,4,qb);
if(qa.qj>qk&&qx()<qb)
Qo(q7,14+it%3*5,160,it%2,1e11,0.,min(qb,qx()+.25),true);
if(qa.qj<=qk)return;
for(int t=0;t<4&&qx()<qb;++t) remix(q7,qb,0);
}
if(qa.qj<=qk)return;
qE qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z2[u]:pre[u];
if(!q2.empty()) qs[u]=q2[zt(q2.size())];
}
qE qc=contract(qs,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qE qY=qW(qc,dir,0);
qR(qY);
if(qa.qj<=qk)return;
if(!qY.empty()&&qx()<qb){
zM repair(qY);
repair.zY(min(qb,qx()+.04),8);
}
}
}
}
qE bundles(const qE& Qf,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qd;
double center;
bitset<qt> in,qT,qd;
};
vector<Block> q8(n);
int zU[qt],Qq[qt];
for(int k=0;k<n;++k){
int u=Qf[k];
zU[u]=u;
Qq[u]=k;
auto& b=q8[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qT=qI[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zq[u][v].qp/max(1.,Q+88000.*(n-1))-zq[u][v].zx*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qL=Qs(u,v);
double row=out[0]==v&&out.size()>1?Qs(u,out[1]):Qs(u,out[0]);
double col=in[0]==u&&in.size()>1?Qs(in[1],v):Qs(in[0],v);
double zA=qL-.5*(row+col);
double zI=zA+.27*qL+jitter*(z8()-.5);
zI-=.12*abs(Qq[u]-Qq[v])/n;
if(zI>.034) bids.emplace_back(-zI,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q8[a];auto& y=q8[b];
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
auto& b=q8[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q8[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qW(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qt][qt];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qt]={},in[qt]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qp*denom-z.zx*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qK[0][i];
in[i]=.095*in[i]+1.81*qK[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v)+.31*turnCost[u][v];};
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qm=heat/n;
int z9[qt]={},Zd=0;
qE qF=ans;
double qT=qa.zb();
static float qr[qt][qt];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qt][qt];
vector<pair<int,int>> touched;
auto zC=[&](const qE& a){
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
zM QE(ans);
double QC=0;
while(qx()<stop){
double rent=0;
if(QS>1){
qT=QE.value.zb()-QC;
rent=(QS-1)*zm*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zM r=QE;
double z0=QC,Qb=0;
qE branch;
double zS=-1e90;
double zz=qa.zb();
++tries;++qy;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zt(q6);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zt(2);
double zu=qm*(.3+z8())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zt(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zN[list[zt(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zt(n+1-l);
if(zt(2))cut+=l;
}
for(int z=op==1?2+zt(14):0;z>0;--z){
int k=1+zt(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qk+qk/800;
r.qw=3;
if(QS>1||(!narrow&&zt(8))){
struct Za{
zM r;
int Qk;
double qw;
};
struct Pick{
zO m;Sol v;
int qd,who,u,vv;
double qL,tax;
};
vector<Za> qS,QD;
qS.reserve(10);QD.reserve(10);
qS.push_back({QE,cut,QC});
double QX=.81+.14*z8();
int Qi=4+zt(4);
static int Qc[qt][qt];
for(int z=0;z<min(Qw,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qD=qS[j];auto& p=qD.r;
int k=qD.Qk;
Qc[p.at(k-1)][p.at(k)]=qy;
double ze=p.value.zb()-qD.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qy)return;
q5 zJ=mode==0?0:zp(p.zg[b]-p.zg[a],p.zg[d]-p.zg[b]);
if(mode&&p.value.qj+zJ>qk)return;
double q=ze+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-zJ*zm;
double val=q+QX*loss(u,v)-rent*(p.value.qj+zJ-QE.value.qj);
if(val+.3*zu<=qn)return;
val+=.3*zu*z8();
if(val<=qn)return;
int zN=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zN=r;break;}
if(zN<num&&val<=top[zN].qL)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qj+zJ,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qD.qw+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zN==num)num=min(num+1,Qi);
while(zN&&top[zN-1].qL<val){top[zN]=top[zN-1];zN--;}
top[zN]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qL;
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
if(zo)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qL=p.v.zb()-p.tax-rent*(p.v.qj-QE.value.qj);
if(qL>max(zS,qT-.16/n)){zS=qL;branch=row.qG;Qb=p.tax;}
}
if(qa.zb()>zz+1e-12)break;
qS.swap(QD);
}
}else
for(int t=0;t<Qw&&qx()<stop;t++){
zO ql{};
Sol qY;
double high=-1e9,zw=-(t?.62:.48)/n;
int qd=-1;
double zd=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zO QV{};
double bias=.019/n;
auto qO=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zA=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zA+=qr[z][x]-qr[y][u];
else zA+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zv X=r.zg[b]-r.zg[a],Y=r.zg[c]-r.zg[b],Z=r.zg[d]-r.zg[c];
q5 dc=zp(X,Y+Z)+zp(Y,Z);
q5 qj=r.value.qj+dc;
if(qj>r.Qj)return;
double qp=zA-zm*(dc+3*(max(0LL,qj-qk)-max(0LL,r.value.qj-qk)));
if(qp<=zw)return;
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
double qf=qp+min(floorGap,weak)*credit+zu*z8();
Sol v;
if(qf+bias<high||qf<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qf>zd){
third=qu;qu=zd;zd=qf;QV=m;ins=v;send=carry;
}else if(qf>qu){third=qu;qu=qf;}
else third=qf;
};
const int H=close?2:zt(3)?4:9;
auto scan=[&](int i){
if(i==cut||z9[i]==Zd)return;
z9[i]=Zd;zd=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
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
high=merit;ql=QV;qY=ins;qd=send;
zw=max(zw,high-bias-floorGap*credit-zu);
}
}
};
++Zd;
int rad=narrow?17:close?7:zt(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zN[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zN[v]+1);if(!--cnt)break;}}
if(!ql.end)break;
for(int k:{ql.Q1,ql.Q6,ql.QL,ql.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=ql;
auto qw=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z0-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(ql,qY);
z0+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.zb()>zz+1e-12){break;}
if(t>=1&&r.value.qj<=qk&&r.value.zb()-z0>zS&&r.value.zb()-z0>qT-.175/n){
zS=r.value.zb()-z0;Qb=z0;branch=r.qG;
}
if(r.value.zb()<zz-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zE(ans,r.qG,zt(2),stop);
bool win=qa.zb()>zz+1e-12;
if(win){zW=0;q6=max(6,q6-2);}
else if(++zW%84==0)q6=min(19,q6+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qT?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qF=ans;QE=zM(ans);QC=zC(ans);qT=qa.zb()-QC;
}else if(zS+Qb>zz-.86/n&&zS>qT+drift*log(z8())){
qF=move(branch);qT=zS;QC=Qb;QE=zM(qF);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q6/7;z++){
int k=1;double ql=-1e9;
for(int x=0;x<25;x++){
int j=1+zt(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>ql){ql=s;k=j;}
}
bump(k);
}
QC=zC(qF);qT=QE.value.zb()-QC;
}
}
reset();
}
void search(){
if(QI()){Qm=true;return;}
const double hard=zs-.015;
double qg=min(hard,max(qx()+.75,zs*.35));
if(!qh) QB(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qg=hard-.02;
if(range>=n*95&&(qh||zo))qg=min(qg,qx()+.61);
if(qa.qj>qk) rescue(hard);
if(qa.qj>qk||qx()>=qg)return;
QR();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qg*.28));
if(zo){
for(int t=0;t<3&&!Qm&&qx()<qg*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qg*.30,qx()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zM Zc(ans);
Zc.zY(min(qg,qx()+.14),16);
if(zo&&qh) zK(min(qg,qx()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zS=!qh&&z3<75*n;
qE Qh=q7;
if(!qh&&z5.qj<qk-qk/200){
for(int q4=0;q4<4&&qx()<qg*.13;++q4){
qE qc=bundles(q4<2?q7:ans,.02+q4*.019,q4%2);
if(eval(qc).qj>qk)continue;
zM zy(qc);
qR(qc);
zy.zY(min(qg,qx()+.023),5);
zE(ans,zy.qG,q4%2,min(qg,qx()+.012));
}
}
double QY=qa.zb();
int zW=0;
for(int qo=0;qx()<qg;++qo){
if(qa.zb()>QY+1e-8){QY=qa.zb();zW=0;}
else ++zW;
if(zW>=5&&qx()>.94&&(n<=68||z3<=9*n))break;
bool qX=!zo&&z5.qj>=qk-qk/200;
if(zS&&!qX&&qx()<qg){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qE zy=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qg,qx()+.50),true);
if(eval(zy).qj<=qk){
zM tune(zy);
tune.zY(min(qg,qx()+.03),5);
}
}
if(!qh&&qx()<qg){
int w=qX?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qg,qx()+(qX?.25:.12)));
}
if(qX&&!qh&&qx()<qg){
int qB=qo%3==0?14:qo%3==1?21:10;
int qz=min(520,106000/n);
Qo(qo%3==0?q7:ans,qB,qz,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qg,qx()+.49),true);
}
if(qo&&!qh){
double qb=min(qg,qx()+.035);
for(int k=0;k<3&&qx()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zo&&qh&&qo) zK(min(qg,qx()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qX||qh||qo>4)){
qE qu=(!qX&&!qh)?
bundles(q7,.1,zt(2)):qW(q7,zt(2),.6+z8()*2.);
Sol v=eval(qu);
if(v.qj<=qk){
qR(qu);
qc=move(qu);
} else if(qX) qc=q7;
}
if(qo&&qh&&qo%3==1){
qE qu=matching(max(1,Q+qa.qe.qp),zo?0.:5.,.02*z8(),min(qg,qx()+.12));
if(eval(qu).qj<=qk){
qR(qu);
qc=move(qu);
}
}
zM work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qh) slice*=.45;
if(zS&&!qX) slice*=.68;
double reserve=qh?0.:.10;
Zb(work,min(qg-reserve,qx()+slice),qo);
if(!qh&&qx()<qg){
double qb=min(qg,qx()+.050);
zE(ans,work.qG,qo&1,qb);
zE(ans,Qh,!(qo&1),qb);
zE(ans,old,qo&1,qb);
Qh=work.qG;
}
if(qx()>=qg-reserve-.001&&reserve>0){
bandSearch(ans,4,qg);
break;
}
zM polish(ans);
polish.zY(min(qg,qx()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qj<=qk)Zg(zs-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
