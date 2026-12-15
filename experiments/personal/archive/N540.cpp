#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qA = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zL = 4.30;
double qB(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zu(int count){ return (uint64_t(rng())*count)>>32; }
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
zh qU(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zh value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qd();
}
if(!QM)return value;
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
int qp=0,zx=0;
Link operator+(Link b) const{ return{qp+b.qp,zx+b.zx}; }
Link operator-(Link b) const{ return{qp-b.qp,zx-b.zx}; }
};
struct zE{
zh zD=0,zZ=0;
zE operator+(zE b) const{ return{zD+b.zD,zZ+b.zZ}; }
zE operator-(zE b) const{ return{zD-b.zD,zZ-b.zZ}; }
};
zh zS(zE a,zE b){ return b.zD*a.zZ-a.zD*b.zZ; }
int n,Q,Lo[qA],Hi[qA];
zh qj,zi;
double zq;
zE zz[qA];
Link zr[qA][qA];
qE pre[qA],z2[qA],topo;
bitset<qA> q3[qA],succs[qA];
bool qh=true,zp=true;
struct Sol{
zh qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zq - qe.zx*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return za()>qv.za()+1e-13;
}
};
Sol qa,z5;
qE ans,q6;
bool readProblem(){
n=zs.qU();
if(n<1||n>=qA)return false;
zh Q4=zs.qU();
qj=zs.qU();
zq=1./qj;
for(int i=0;i<n;++i){
Q+=zs.qU(true);
zz[i]={zs.qU(),zs.qU()};
zi+=Q4*zz[i].zZ+zs.qU()*zz[i].zD;
if(zS(zz[i],zz[0])) zp=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].qp=zs.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].zx=zs.qU(true);
int m=zs.qU();
qh=(m==0);
while (m--){
int u=zs.qU()-1,v=zs.qU()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zs.qU()-1;
Hi[u]=zs.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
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
bitset<qA> Qh;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zz[u].zZ;
context+=zz[u].zD;
value.qe=value.qe+zr[q8][u];
q8=u;
}
return value;
}
void qR(const qE& qc){
Sol v=eval(qc);
if(v.qi<z5.qi){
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
vector<int> qJ(n),qw(n),q5(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q5[qC]=q5[qC&(qC-1)]+zz[__builtin_ctz(qC)].zD;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qw[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q5[qC]*zz[u].zZ);
}
}
qE zB;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qd=qC|(1<<u);
if(!(qJ[u]&~qC)&&tail[qC]==tail[qd]+q5[qC]*zz[u].zZ){
zB.push_back(u);
qC=qd;
break;
}
}
}
qR(zB);
if(n>11)return false;
zB.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qS)->void{
if((++calls&4095)==0&&qB()>zL*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qR(zB);
return;
}
for(int s=qw[zB.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zh qi=cur.qi+q5[z4]*zz[u].zZ;
if(qJ[u]&~z4||qi+tail[qd]>qj)continue;
zB.push_back(u);
visit(visit,qd,{qi,cur.qe+zr[qS][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qV(const qE& hint,bool qg,double focus){
vector<int> Qb(n),rel(n),QE(n),qP(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qb[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qb[u]];
qP[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zo=0;i<n;++i){
zo+=QE[i];
QE[i]=i+1-zo;
}
qE result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qb[u]>bound)continue;
Link zR=qg?zr[u][q8]:zr[q8][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qp/qm-rho*zR.zx)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qP[v];
for(int j=i+1;j<Qb[pick];++j) --QE[j];
result.push_back(pick);
q8=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qt(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qa[v]!=qy){
Qa[v]=qy;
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
qE contract(qE qt,bool qg,bool& unique){
vector<zE> size(zz,zz+n);
vector<qE> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qE qG;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zh zA=u<0?0:zS(size[u],size[v]);
if(u<0||(qg?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qG:q7[qt[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qg) reverse(qG.begin(),qG.end());
return qG;
}
void Qp(const qE& a,const qE& b,double zl,int Qt){
if(a.empty()||b.empty()||qB()>=zl)return;
const qE* ze[2]={&a,&b};
int QR[qA],where[qA],qJ[qA]={};
int count[2]={int(a.size()),int(b.size())};
zh zD[2][qA]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QR[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zz[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zo=(count[0]+1)*stride;
struct Step{ zh qI; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zo);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zO=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*ze[s])[index],to=at+(s?1:stride);
if(zO<Lo[u]||zO>Hi[u]||qJ[u]>zO-index||grid[to].low==INF)continue;
zh qs=zz[u].zZ*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qP++]={qs,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qv=qj-zi-grid[0].low;
qE qc;
for(int at=0;at!=zo-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qv<0)return;
vector<array<double,2>> value(zo);
double zK=1,low=1,high=0;
for(int it=0;it<Qt&&qB()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zR=[&](int u,int v){ return zr[u][v].qp/qm-zr[u][v].zx*rho; };
for(int at=zo-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qP ? -1e100:0.;
for(int h=0;h<zb.qP;++h)
future=max(future,zR(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zK*x.qI*zq;
}
}
int q8=n;
zh qM=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zo-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zR(q8,cell.move[1].u)>value[at][0]+zR(q8,cell.move[0].u);
if(cell.move[k].qI>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qI;
q8=x.u;
qc.push_back(q8);
at=x.to;
}
qR(qc);
if(constrained) low=zK;
else if(zK>1) high=zK;
else if(Q+qa.qe.qp==qm)break;
else continue;
zK=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zn,const qE& qd){
int a[3][qA],l[3]={},id[qA],at[qA],need[qA][3]={};
zh sum[3][qA]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zz[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zZ=1;
for(int pass=0;pass<9&&qB()<zL*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qB()>zL*.65)return false;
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
Link e=zr[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zx*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zz[u].zD)*zz[u].zZ*zq*zZ;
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
if(r.qi>qj){zZ*=10;continue;}
if(zZ>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qK[2][qA],QW=1;
bool pr;
template<class F>void QB(F c,double Qx,int Qt,double q8){
double QY[2][qA]={};
for(int h=0;h<Qt&&qB()<q8;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qx;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qK,QY,sizeof QY);
}
void braid(qE zn,const qE& qd,int qz,double zZ,double qb,bool rev,double Q2){
int m=zn.size();
if(m<2||m>96||qB()>=qb)return;
int nx[qA],id[qA],Qb[qA],Qn[qA],Qs[qA]={};
qE ze[96];
zE suf[qA];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zE a=zz[u];if(rev)swap(a.zZ,a.zD);
suf[u]=suf[q8]+a;Qs[u]=Qs[q8]+1;q8=u;
}
}
static zh D[qA][qA],qI[qA][qA];
static double link[qA][qA];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zh zd=zi;
for(int i=0;i<m;i++)for(int u:ze[i]){
zd+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].zZ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qn[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].zZ;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zd+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zr[v][u]:zr[u][v];
link[u][v]=e.qp/qm-e.zx*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qn[i]+1>Qb[j]||Qn[j]>Qb[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qA][qA],Z[qA][qA],P[qA][qA];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zq*n*zZ;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||Qn[p]+1>Qb[q]||Qn[q]>Qb[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qS,q8;zh qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.Qz[i]=ze[i][0];
vector<State> qT(1,first),zT;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qz);
uint64_t QN[qA],zy=67438199;
for(int i=0;i<n;i++){zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;QN[i]=zy;}
double Zd=zZ*zq;
double bias[qA];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qB()>qb)return;
buf.clear();
for(int s=0;s<int(qT.size());s++){
const auto& p=qT[s];auto a=p.Qz;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qb[a[i]]<=k){
if(Qf!=-1||Qb[a[i]]<k){Qf=-2;break;}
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
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qj?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qs+c<=qj?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qS,u,q.qs+c};
uint64_t key=p.key^QN[u];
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
zT.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zT[j];
t=qT[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q8});e->qS=hist.size()-1;
}
}
qT.swap(zT);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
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
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zn.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qB()<1.6;z++){
braid(zn,qd,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qE ze[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) ze[s].push_back(u);
Qp(ze[0],ze[1],min(zL*.65,qB()+.25),22);
}
if(zp)return false;
qE z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qB()<zL*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qt;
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
qR(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qV(qc,back,0));
qR(qV(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zS(zz[x],zz[y])>0;});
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
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q2){
Link e=zr[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zx-e.qp/qm;
continue;
}
double w=rho*zr[u][v].zx-zr[u][v].qp/qm;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zZ*max(0LL,-zS(zz[u],zz[v]))*zq;
}
qs(u,v)=w+noise*z8()/n;
}
vector<int> zV(m,-1),qd(m,-1),qS(m);
vector<double> zj(m),qu(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zw=1e70)->bool{
fill(qu.begin(),qu.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zI=-1;
double QJ=0;
while (u!=-1){
double zd=u==QG?0:QJ-qs(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qs(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qu[j]){
qu[j]=d;
qS[j]=u;
}
if(v<0||qu[j]<qu[v]||(qu[j]==qu[v]&&zV[j]<0)) v=j;
}
if(v<0||qu[v]>1e60||qu[v]>zw+1e-12)return false;
QJ=qu[v];
done[v]=1;
zI=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qu[j]-QJ;
while (zI>=0){
u=qS[zI];
zV[zI]=u;
swap(qd[u],zI);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qB()>=qb)return{};
if(!augment(row))return{};
}
if(zp&&zZ==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zr[qc[i-1]][qc[i]];
internal+=rho*e.zx-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qw)->void{
if(qB()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z5.qi*zq;
if(Q1<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qA> Qh;
for(int i=0;i<m;++i) if(!Qh[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qh[u];u=qd[u]){
Qh.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qR(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qB()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zw=qs(u,v)-zj[v]+Q1-qa.za();
if(augment(u,zw)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zj=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q2&&leafBound<=qa.za()+1e-11)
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
auto qO=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q3.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qB()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zM(double qb){
if(n<12)return;
vector<double> z7(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qB()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zu(min(n,120)));
int center=zu(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zr[u][v].qp/qm-rho*zr[u][v].zx);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z8();
switch (iter%4){
case 0: z+=3.*zR(u,v);break;
case 1: z-=2.*max({zR(u,pivot),zR(pivot,u),zR(v,pivot),zR(pivot,v)});break;
case 2: z+=zR(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qA> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qR(matching(qm,0.,0.,min(qb,qB()+.014),QO));
}
}
struct Node{
zh zD,zX;
int begin,end;
};
struct Edge{
int u,to;
zh qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.za()+1e-11;
}
void zg(vector<Node>& qY,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QL=[&](const qE& zB,zh=INF){
if(qN) qR(qE(zB.rbegin(),zB.rend()));
else qR(zB);
};
int end=qY.size()-1;
qY[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qF=qY[i];
int qR=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(qY[x.to].zX==INF)continue;
x.qI+=qY[x.to].zX;
qF.zX=min(qF.zX,x.qI);
qe[qR++]=x;
}
qF.end=qR;
for(int j=qF.begin;j<qF.end;++j) qe[j].qI-=qF.zX;
}
if(qY[0].zX>=INF)return;
const zh Qj=qj-zi-qY[0].zX;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qI) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qj);
if(Qj<0)return;
vector<zh> QF(qY.size(),INF);
QF[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qF=qY[i];
int begin=qF.begin;
qF.begin=z4;
if(QF[i]<=Qj) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zh qs=QF[i]+x.qI;
if(qs>Qj)continue;
QF[x.to]=min(QF[x.to],qs);
qe[z4++]=x;
}
qF.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zH=[&](int u,int v){
if(qN) swap(u,v);
return zr[u][v].qp/qm-rho*zr[u][v].zx;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qB()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qB()>=qb)return;
const auto& qF=qY[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=qY[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zH(x.u,qe[p].u));
x.value=qk-lambda*zq*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zQ=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qF=qY[i];
int Ql=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zH(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zQ+=x.qI;
qp+=zH(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Qj;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qF=qY[i];
int Ql=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zH(q8,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qI;
q8=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zq*(double(Qj)-qj-lambda*zQ+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qj&&(lambda==1||zQ==Qj) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Qj){
lo=lambda; lowGain=qp; lowCost=zQ;
} else{
hi=lambda; highGain=qp; highCost=zQ;
if(lambda==1||zQ==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qB()>=qb||Qj==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qj-Qj)*zq;
double zI=qa.za()-q0;
struct Label{ double zH; zh money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qS,zh cash,double qL)->void{
if((++calls&2047)==0&&(qB()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qL>zI+1e-12){
QL(qc);
zI=qa.za()-q0;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qY[qF].begin;p<qY[qF].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zH(qS,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zq<=zI+1e-12)continue;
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
zh rest=cash-x.qI;
double zJ=qL+zH(qS,x.u)-x.qI*zq;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zH>=zJ){dominated=true;break;}
if(z.money<=rest&&z.zH<=zJ) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zJ,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zJ);
qc.pop_back();
}
};
explore(explore,0,n,Qj,0.);
}
void QC(double qb){
using Set=bitset<qA>;
if(qh&&n>16)return;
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
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qA];
uint64_t zy=913187;
for(int u=0;u<n;++u){
zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;
hashes[u]=zy;
}
vector<Prefix> qT(1),zT;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qE qM;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QS=qY.size();
for(const auto& p:qT){
if((zd&255)==0&&(qB()>qb||qe.size()>680000||qY.size()>240000))return;
qY[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.z4[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q3[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zT[table[h]].z4!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zT.size()>=25000)return;
qy[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
qY.push_back({qY[zd].zD+zz[u].zD,INF,0,0});
}
qe.push_back({u,QS+table[h],qY[zd].zD*zz[u].zZ,0});
}
qY[zd].end=int(qe.size());
++zd;
}
if(zT.empty())return;
qT.swap(zT);
}
if(qB()<qb&&qT.size()==1) zg(qY,qe,qb,false,true);
}
struct zP{
int Q0,Q5,QK,end;
};
struct zF{
qE qH;
int zO[qA];
zE zf[qA];
Sol value;
double qx=0;
zh Qj;
explicit zF(qE zB):qH(move(zB)),value(eval(qH)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zO[u]=k;
zf[k+1]=zf[k]+zz[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q7(zP m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zO[v]>=b&&zO[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zO[v]>=b&&zO[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qH[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qH[k]])return false;
}
return true;
}
double test(zP m,double qn,Sol& qX,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zh Qe=0;
if(!zp){
zE left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qe=zS(left,middle+right)+zS(middle,right);
}
zh qi=value.qi+Qe;
if(qi>Qj)return qn;
int Qz=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zA=zr[Qz][u]+zr[y][tail]-zr[Qz][x]-zr[v][tail];
if(b==c) zA=zA+zr[v][x]-zr[y][u];
else{
int f=qH[b],l=qH[c-1];
zA=zA+zr[v][f]+zr[l][x]-zr[y][f]-zr[l][u];
}
double charge=Qe*zq+rho*zA.zx;
if(qi>qj||value.qi>qj)
charge+=qx*zq*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zd=Q+value.qe.qp;
double gainChange=0;
if(zA.qp){
if(zd>0&&zd+zA.qp>0){
double r=double(zA.qp)/zd;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zA.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
qX={qi,value.qe+zA};
return deltaScore;
}
void apply(zP m,Sol qX){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qX;
if(value.beats(qa)||value.qi<z5.qi) qR(qH);
}
void zY(double qb,int sweeps){
Qj=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qB()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zu(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qB()>=qb)return;
double qn=1e-13;
Sol qX;
zP qk{};
auto consider=[&](zP m){
Sol zJ;
double d=test(m,qn,zJ);
if(d>qn){
qn=d;
qk=m;
qX=zJ;
}
};
int lo=Lo[qH[i]],hi=Hi[qH[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qH[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qH[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qH[j]]<=i) consider({i,end,j,j+len});
}
if(qk.end){
apply(qk,qX);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qA],inE[qA];
void QQ(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qB()<1.14;
if(pr&&!zp&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QW=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zS(zz[i],zz[j])>0;});
int loc[qA];
zE cum[qA];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zz[s[i]];}
static float ql[qA][qA];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zr[i][j].zx-zr[i][j].qp/qm;
if(!zp){
zE p=zz[i]+zz[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zS(zz[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zS(zz[s[a]],cum[l]-cum[a+1])+zS(cum[b]-cum[l],zz[s[b]]);
if(loc[i]>loc[j])d+=zS(zz[j],zz[i]);
z+=d*zq*.95*QW;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},zp?.34:.64,15,qB()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qK[0][i]+qK[1][j]);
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
zP propose(const zF& qc){
int i=zu(n),j=0;
unsigned kind=zu(16);
if(kind<8){
int u=qc.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zu(wanted.size()),zu(wanted.size()));
j=qc.zO[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zu(kind>=6?min(33,n):7);
if(zu(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zu(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zu(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zu(min(z3/2,8));
int right=zu(2)?left:1+zu(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zu(min(z3-1,12));
int k=zu(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zF& r,double temp){
int i=zu(n);
int len=1;
if(zu(3)) len+=zu(min(n-i,zu(3)?4:14));
int e=i+len;
const qE& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zO[p]<i) lo=max(lo,r.zO[p]+1);
for(int s:z2[u]) if(r.zO[s]>=e) hi=min(hi,r.zO[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zR=[&](int a,int b){
return zr[a][b].qp*slope-zr[a][b].zx*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zE load=r.zf[e]-r.zf[i];
double q9[qA];
zh spare=r.Qj-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qs=zS(r.zf[i]-r.zf[j],load);
q9[j]=qs<=spare?insert(r.at(j-1),u)-qs*zq:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qs=zS(load,r.zf[j+len]-r.zf[e]);
q9[j]=qs<=spare?insert(u,r.at(j+len))-qs*zq:-1e80;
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
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zG(qE a,qE b,bool qg,double qb){
if(a==b||qB()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qA],ib[qA];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qT(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qA]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qB()>=qb)return;
int q0=qY.size();
qd.clear();
for(auto Q6:qT){
int x=Q6.x,y=Q6.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zO=qg?n-1-k:k;
if(zO<Lo[u]||zO>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zE q4=zz[u];
if(qg) swap(q4.zD,q4.zZ);
if(index[i]<q0){
index[i]=int(qY.size());
qY.push_back({qY[at].zD+q4.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zD*q4.zZ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qd.empty())return;
qT.swap(qd);
}
zg(qY,qe,qb,qg);
}
void bridge(zF& r,double temp){
int k=zu(n),u=r.qH[k];
bool qg=zu(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zu(adj.size()),zu(adj.size()))],j=r.zO[v];
if(qg) swap(k,j);
if(j==k+1)return;
zP qk{};
Sol pick;
double zL=temp*log(z8());
auto qO=[&](zP m){
Sol val;
double d=r.test(m,zL,val);
if(d>zL){zL=d;qk=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qH[i]]-i);
if(Lo[r.qH[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qH[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qH[i]])continue;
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
void Za(zF& qG,double qb,int qo){
double begin=qB();
if(qb<=begin)return;
bool qW=!zp&&z5.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zp&&qh) heat*=.48;
if(!zp&&qh&&!qo) heat=.094/n;
if(!qW&&!zp&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qG.qH;
qG.Qj=qW&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qB()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zp?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qW){
qE qa=ans;
zG(qa,qG.qH,qo&1,min(qb,qB()+.006));
zG(checkpoint,qG.qH,!(qo&1),min(qb,qB()+.006));
checkpoint=qG.qH;
nextJoin+=.16;
}
qG.qx=5+200*t*t*t;
if(t>.83&&qG.value.qi>qj) qG=zF(ans);
if(t>.83) qG.Qj=qj;
if(!qW&&!zp){
for(int k=0;k<100;++k) bridge(qG,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qG,temp*.92);
}
for(int q4=0,zo=qW||zp?1024:448;q4<zo;++q4){
zP move=propose(qG);
if(!move.end)continue;
Sol qX;
double zw=temp*log(z8());
if(qG.test(move,zw,qX)>zw) qG.apply(move,qX);
}
}
}
qE Qo(qE ref,int qD,int qz,bool qN,double zZ,
double bias,double qb,bool zU=false){
using zN=uint64_t;
if(qB()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qA],rel[qA],Qb[qA];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qN?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qD,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zr[v][u]:zr[u][v];
return n*(e.qp/qm-rho*e.zx);
};
double row[qA]={},col[qA]={};
for(int q4=0;q4<4&&bias>0;++q4){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q4&1)?b:a,v=(q4&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
(qN?q3[v][u]:q3[u][v]))continue;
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
struct Ze{int u,zc;};
struct End{double qL;int u,zc;};
struct Group{zN qC;End qk,qv;};
vector<Ze> history;
history.reserve(2*qz*n);
vector<Group> qq,qd;
const End empty{-1e80,n,-1};
qq.push_back({(zN(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qD+8)) size*=2;
vector<int> QZ(size,-1),qy(size,-1);
vector<zN> keys(size);
qd.reserve(qz*(qD+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zW;
int Qc=0;
if(zU){
qY.reserve(n*qz+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qD+2));
zW.resize(qz*(qD+2)+1);
}
const double Zd=(qN?-1.:1.)*n*zZ*zq;
for(int k=0;k<n;++k){
if((k&3)==0&&qB()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zN need[64]={},zl[64]={},released=0;
zN full=(zN(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zN(1)<<p;
zl[max(0,Qb[u]-k)]|=zN(1)<<p;
for(int a:(qN?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zN(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qq){
zN z1=full&~g.qC;
zN qw=z1&released;
if(!(g.qC&1)) qw&=1;
for(int d=0;d<qD&&qw;++d){
zN Qk=z1&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qw&=Qk;break;}
}
if(!qw)continue;
const double* a=&q2[g.qk.u*(n+1)];
const double* b=&q2[g.qv.u*(n+1)];
zE crossed;
while (qw){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zN bit=zN(1)<<p;
z1^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qC)){
double s=g.qk.qL+a[u],t=g.qv.qL+b[u];
double value=max(s,t)-Zd*zS(crossed,zz[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qv.zc};
zN zb=(g.qC|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[QZ[h]].qC!=zb) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zb;
QZ[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qL>e.qk.qL){e.qv=e.qk;e.qk=end;}
else if(end.qL>e.qv.qL) e.qv=end;
}
if(zU) list.push_back({Qc+int(&g-qq.data()),u,QZ[h]});
}
}
crossed=crossed+zz[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zU){
zN Qd=(zN(1)<<qD)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qC==Qd){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zU){
int q0=qY.size();
qY.resize(q0+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zN key=qd[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zW[QZ[h]]=q0+i;
}
int it=0;
for(int j=Qc;j<q0;++j){
Node& qF=qY[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zb];
if(to<0)continue;
int u=x.u;
zE q4=zz[u];
if(qN) swap(q4.zD,q4.zZ);
qY[to].zD=qF.zD+q4.zD;
qe.push_back({u,to,qF.zD*q4.zZ,0});
}
qF.end=qe.size();
}
Qc=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qv.qL>-1e75) save(g.qv);
}
qq.swap(qd);
}
qE qc;
for(int i=qq[0].qk.zc;i>=0;i=history[i].zc) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qR(qc);
if(zU&&qB()<qb) zg(qY,qe,qb,qN);
return qc;
}
void bandSearch(qE zd,int w,double qb){
if(qB()>=qb||zd.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qA],qJ[qA];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qB()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qJ[j-left]=qC;
}
int nextLayer=qY.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zh zD=qY[id].zD;
unsigned q1=(qC&1)?qw&~qC:qw&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qJ[j]&~qC)continue;
int u=zd[left+j],zb=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=qY.size();
qY.push_back({zD+zz[u].zD,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zD*zz[u].zZ,0});
}
qY[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(qY,qe,qb);
}
void remix(const qE& qc,double qb,int Qt){
qE ze[2];
int run=1+zu(6),QR=0;
for(int u:qc){
if(!zu(run)) QR^=1;
ze[QR].push_back(u);
}
Qp(ze[0],ze[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qB()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qY=back?pre:z2;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zu(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qV(qc,back,0));
}
for(int it=0;qa.qi>qj&&qB()<qb;++it){
if(!q6.empty()){
zF work(q6);
work.zY(min(qb,qB()+.08),12);
if(qa.qi>qj) bandSearch(q6,4,qb);
if(qa.qi>qj&&qB()<qb)
Qo(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qB()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qB()<qb;++t) remix(q6,qb,0);
}
if(qa.qi<=qj)return;
qE qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?z2[u]:pre[u];
if(!q1.empty()) qt[u]=q1[zu(q1.size())];
}
qE qc=contract(qt,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qE qX=qV(qc,dir,0);
qR(qX);
if(qa.qi<=qj)return;
if(!qX.empty()&&qB()<qb){
zF repair(qX);
repair.zY(min(qb,qB()+.04),8);
}
}
}
}
qE bundles(const qE& Qd,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qb;
double center;
bitset<qA> in,qS,qd;
};
vector<Block> q7(n);
int zV[qA],Qq[qA];
for(int k=0;k<n;++k){
int u=Qd[k];
zV[u]=u;
Qq[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qS=q3[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zr[u][v].qp/max(1.,Q+88000.*(n-1))-zr[u][v].zx*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qL=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zA=qL-.5*(row+col);
double zK=zA+.27*qL+jitter*(z8()-.5);
zK-=.12*abs(Qq[u]-Qq[v])/n;
if(zK>.034) bids.emplace_back(-zK,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qS=pre;x.qd=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q7[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qb+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qV(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qB()>=stop)return;
double begin=qB();
int tries=0;
static int ban[qA][qA];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qA]={},in[qA]={};
auto w=[&](int u,int v){
Link z=zr[u][v];return z.qp*denom-z.zx*rho;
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
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qm=heat/n;
int Qh[qA]={},Zc=0;
qE qq=ans;
double qS=qa.za();
static float qs[qA][qA];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qA][qA];
vector<pair<int,int>> touched;
auto zo=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qq[k-1],v=qq[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qs[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zC=0,q5=6;
zF QA(ans);
double Qu=0;
struct Camp{qE qG;double v;int dist,uses;};
vector<Camp> pool;
int addr[qA];
auto indexAns=[&](){
for(int i=0;i<n;i++)addr[ans[i]]=i+1==n?n:ans[i+1];
};
indexAns();
auto qu=[&](const qE&a){
int x=0;
for(int i=0;i<n;i++)x+=addr[a[i]]!=(i+1==n?n:a[i+1]);
return x;
};
while(qB()<stop){
double rent=0;
if(QW>1){
qS=QA.value.za()-Qu;
rent=(QW-1)*zq*clamp(6.2*(stop-qB())/(stop-begin)-.54,0.,1.);
}
zF r=QA;
double z0=Qu,zm=0;
qE branch;
double zt=-1e90;
double qZ=qa.za();
++tries;++qy;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zu(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zu(2);
double zv=qm*(.3+z8())*(1.25-.82*(qB()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zu(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zO[list[zu(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zu(n+1-l);
if(zu(2))cut+=l;
}
for(int z=op==1?2+zu(14):0;z>0;--z){
int k=1+zu(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qx=3;
if(QW>1||(!narrow&&zu(8))){
struct Q9{
zF r;
int Qk;
double qx;
};
struct Pick{
zP m;Sol v;
int qd,who,u,vv;
double qL,tax;
};
vector<Q9> qT,QD;
qT.reserve(10);QD.reserve(10);
qT.push_back({QA,cut,Qu});
double QV=.81+.14*z8();
int Qi=4+zu(4);
static int Qa[qA][qA];
for(int z=0;z<min(Qw,17)&&qB()<stop;z++){
Pick top[10];int num=0;
double qn=qS-.24/n;
for(int j=0;j<int(qT.size());j++){
auto& qF=qT[j];auto& p=qF.r;
int k=qF.Qk;
Qa[p.at(k-1)][p.at(k)]=qy;
double zd=p.value.za()-qF.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qy)return;
zh Qe=mode==0?0:zS(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qi+Qe>qj)return;
double q=zd+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qe*zq;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qe-QA.value.qi);
if(val+.3*zv<=qn)return;
val+=.3*zv*z8();
if(val<=qn)return;
int zO=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zO=r;break;}
if(zO<num&&val<=top[zO].qL)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qe,p.value.qe+zr[l][y]+zr[m][t]+zr[h][x]-zr[l][x]-zr[m][y]-zr[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qx+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zO==num)num=min(num+1,Qi);
while(zO&&top[zO-1].qL<val){top[zO]=top[zO-1];zO--;}
top[zO]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qL;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qA> F,G;
F.set(k);G.set(k);
auto add=[&](int i,bool left){
if(i<0||i>n)return;
if(left&&!F[i])a[A++]=i,F.set(i);
if(!left&&!G[i])b[B++]=i,G.set(i);
};
int h=z?4:7;
for(int s=-h;s<=h;s++)add(k+s,true),add(k+s,false);
int l=A,r=B;
if(k)for(int v:outE[p.qH[k-1]]){
add(p.zO[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zO[v],false);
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
for(int u:outE[p.qH[k-1]]){
int i=p.zO[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zO[u]+1;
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
QD.push_back({qT[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qL=p.v.za()-p.tax-rent*(p.v.qi-QA.value.qi);
if(qL>max(zt,qS-.16/n)){zt=qL;branch=row.qH;zm=p.tax;}
}
if(qa.za()>qZ+1e-12)break;
qT.swap(QD);
}
}else
for(int t=0;t<Qw&&qB()<stop;t++){
zP qk{};
Sol qX;
double high=-1e9,zw=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zP QT{};
double bias=.019/n;
auto qO=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zA=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zA+=qs[z][x]-qs[y][u];
else zA+=qs[z][r.qH[b]]+qs[r.qH[c-1]][x]-qs[y][r.qH[b]]-qs[r.qH[c-1]][u];
zE X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zh dc=zS(X,Y+Z)+zS(Y,Z);
zh qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qp=zA-zq*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zw)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qy)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qy||ban[r.qH[c-1]][x]==qy)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zv*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qv;qv=zc;zc=ql;QT=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zu(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zc)return;
Qh[i]=Zc;zc=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qH[a-k]]<b-k)break;
qO({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qH[a+k]]>a)continue;
qO({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qH[b-k-1]]<b-1)continue;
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
if(zc>-1e8){
double merit=zc+min(bias,.23*(zc-qv+(close?0:zc-third)));
if(merit>high){
high=merit;qk=QT;qX=ins;qd=send;
zw=max(zw,high-bias-floorGap*credit-zv);
}
}
};
++Zc;
int rad=narrow?17:close?7:zu(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zO[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zO[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z0-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,qX);
z0+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.za()>qZ+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-z0>zt&&r.value.za()-z0>qS-.175/n){
zt=r.value.za()-z0;zm=z0;branch=r.qH;
}
if(r.value.za()<qZ-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zG(ans,r.qH,zu(2),stop);
bool win=qa.za()>qZ+1e-12;
if(win){zC=0;q5=max(6,q5-2);}
else if(++zC%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zt>qS?2:.28);
if(win){
indexAns();
pool.clear();
}
if(!win&&zt+zm>qZ-.85/n&&!branch.empty()&&branch!=qq){
int d=qu(branch);
int c=min(14,d*180/max(n,180));
if(pool.empty())pool.resize(15,Camp{{},-1e90,0,0});
auto& row=pool[c];
if(zt+zm>row.v)row={branch,zt+zm,d,0};
}
if(!win&&zC&&zC%56==0&&!pool.empty()){
double maxv=-1e90;
int k=-1;
for(int i=0;i<int(pool.size());i++)if(!pool[i].qG.empty()&&pool[i].qG!=qq){
auto& a=pool[i];
double q=n*(a.v-qZ)+.13*log1p(a.dist)-.21*a.uses-zo(a.qG)*n;
if(q>maxv)maxv=q,k=i;
}
if(k>=0){
auto& x=pool[k];x.uses++;
qq=x.qG;QA=zF(qq);Qu=zo(qq);qS=x.v-Qu;
}
}else if(win||zC>=340){
if(zC>=340||touched.size()>30)reset();
zC=0;pool.clear();qq=ans;QA=zF(ans);Qu=zo(ans);qS=qa.za()-Qu;
}else if(zt+zm>qZ-.86/n&&zt>qS+drift*log(z8())){
qq=move(branch);qS=zt;Qu=zm;QA=zF(qq);
}
if(zC&&zC%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zu(n-1),u=qq[j-1],v=qq[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
Qu=zo(qq);qS=QA.value.za()-Qu;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zL-.015;
double qf=min(hard,max(qB()+.75,zL*.35));
if(!qh) QC(min(hard*.2,qB()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zp))qf=min(qf,qB()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qB()>=qf)return;
QQ();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zp){
for(int t=0;t<3&&!Qm&&qB()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qf*.30,qB()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zF Zb(ans);
Zb.zY(min(qf,qB()+.14),16);
if(zp&&qh) zM(min(qf,qB()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zt=!qh&&z3<75*n;
qE Qg=q6;
if(!qh&&z5.qi<qj-qj/200){
for(int q4=0;q4<4&&qB()<qf*.13;++q4){
qE qc=bundles(q4<2?q6:ans,.02+q4*.019,q4%2);
if(eval(qc).qi>qj)continue;
zF zy(qc);
qR(qc);
zy.zY(min(qf,qB()+.023),5);
zG(ans,zy.qH,q4%2,min(qf,qB()+.012));
}
}
double QX=qa.za();
int zC=0;
for(int qo=0;qB()<qf;++qo){
if(qa.za()>QX+1e-8){QX=qa.za();zC=0;}
else ++zC;
if(zC>=5&&qB()>.94&&(n<=68||z3<=9*n))break;
bool qW=!zp&&z5.qi>=qj-qj/200;
if(zt&&!qW&&qB()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qE zy=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qB()+.50),true);
if(eval(zy).qi<=qj){
zF tune(zy);
tune.zY(min(qf,qB()+.03),5);
}
}
if(!qh&&qB()<qf){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qB()+(qW?.25:.12)));
}
if(qW&&!qh&&qB()<qf){
int qD=qo%3==0?14:qo%3==1?21:10;
int qz=min(520,106000/n);
Qo(qo%3==0?q6:ans,qD,qz,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qB()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qB()+.035);
for(int k=0;k<3&&qB()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zp&&qh&&qo) zM(min(qf,qB()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qW||qh||qo>4)){
qE qv=(!qW&&!qh)?
bundles(q6,.1,zu(2)):qV(q6,zu(2),.6+z8()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qR(qv);
qc=move(qv);
} else if(qW) qc=q6;
}
if(qo&&qh&&qo%3==1){
qE qv=matching(max(1,Q+qa.qe.qp),zp?0.:5.,.02*z8(),min(qf,qB()+.12));
if(eval(qv).qi<=qj){
qR(qv);
qc=move(qv);
}
}
zF work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zp&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qh) slice*=.45;
if(zt&&!qW) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qB()+slice),qo);
if(!qh&&qB()<qf){
double qb=min(qf,qB()+.050);
zG(ans,work.qH,qo&1,qb);
zG(ans,Qg,!(qo&1),qb);
zG(ans,old,qo&1,qb);
Qg=work.qH;
}
if(qB()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zF polish(ans);
polish.zY(min(qf,qB()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zf(zL-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
