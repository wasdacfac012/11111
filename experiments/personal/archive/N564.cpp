#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zd = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qu = 501;
constexpr zd INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q2 = Clock::now();
double zI = 4.30;
double qx(){ return chrono::duration<double>(Clock::now()-Q2).count(); }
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
size_t q2=0,size=0;
int qd(){
if(q2==size){
size=fread(buffer,1,sizeof buffer,stdin);
q2=0;
if(!size)return -1;
}
return buffer[q2++];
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
int qp=0,zv=0;
Link operator+(Link b) const{ return{qp+b.qp,zv+b.zv}; }
Link operator-(Link b) const{ return{qp-b.qp,zv-b.zv}; }
};
struct zD{
zd zC=0,zQ=0;
zD operator+(zD b) const{ return{zC+b.zC,zQ+b.zQ}; }
zD operator-(zD b) const{ return{zC-b.zC,zQ-b.zQ}; }
};
zd zR(zD a,zD b){ return b.zC*a.zQ-a.zC*b.zQ; }
int n,Q,Lo[qu],Hi[qu];
zd qk,zh;
double zl;
zD zx[qu];
Link zq[qu][qu];
qC pre[qu],z2[qu],topo;
bitset<qu> q1[qu],succs[qu];
bool qh=true,zo=true;
struct Sol{
zd qj=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qp))) - qj*zl - qe.zv*rho;
}
bool beats(const Sol& qt) const{
if(qj==INF)return false;
if(qj>qk||qt.qj>qk)return qj<qt.qj;
return za()>qt.za()+1e-13;
}
};
Sol qa,z4;
qC ans,q6;
bool readProblem(){
n=zr.qT();
if(n<1||n>=qu)return false;
zd Q6=zr.qT();
qk=zr.qT();
zl=1./qk;
for(int i=0;i<n;++i){
Q+=zr.qT(true);
zx[i]={zr.qT(),zr.qT()};
zh+=Q6*zx[i].zQ+zr.qT()*zx[i].zC;
if(zR(zx[i],zx[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qp=zr.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zv=zr.qT(true);
int m=zr.qT();
qh=(m==0);
while (m--){
int u=zr.qT()-1,v=zr.qT()-1;
z2[u].push_back(v);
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
Lo[u]=max(Lo[u],int(q1[u].count()));
for(int v:z2[u]){
q1[v]|=q1[u];
q1[v].set(u);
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
Sol eval(const qC& qc){
if(int(qc.size())!=n)return{};
Sol value{zh,{}};
zd context=0;
bitset<qu> Qk;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qk[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qk[v])return{};
Qk.set(u);
value.qj+=context*zx[u].zQ;
context+=zx[u].zC;
value.qe=value.qe+zq[q8][u];
q8=u;
}
return value;
}
void qP(const qC& qc){
Sol v=eval(qc);
if(v.qj<z4.qj){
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
vector<int> qI(n),qv(n),q5(all+1);
vector<zd> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q5[qA]=q5[qA&(qA-1)]+zx[__builtin_ctz(qA)].zC;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qv[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q5[qA]*zx[u].zQ);
}
}
qC zA;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qd]+q5[qA]*zx[u].zQ){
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
auto dfs=[&](auto&& visit,int zp,Sol cur,int qS)->void{
if((++calls&4095)==0&&qx()>zI*.55) done=false;
if(!done)return;
if(zp==all){
if(cur.beats(qa)) qP(zA);
return;
}
for(int s=qv[zA.size()]&~zp;s;s&=s-1){
int u=__builtin_ctz(s),qd=zp|(1<<u);
zd qj=cur.qj+q5[zp]*zx[u].zQ;
if(qI[u]&~zp||qj+tail[qd]>qk)continue;
zA.push_back(u);
visit(visit,qd,{qj,cur.qe+zq[qS][u]},u);
zA.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qC qV(const qC& hint,bool qg,double focus){
vector<int> z9(n),rel(n),QF(n),qO(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
z9[u]=qg?n-1-Lo[u]:Hi[u];
++QF[z9[u]];
qO[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zB=0;i<n;++i){
zB+=QF[i];
QF[i]=i+1-zB;
}
qC result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qi=-1e100;
for(int u=0;u<n;++u){
if(qO[u]||rel[u]>i||z9[u]>bound)continue;
Link zP=qg?zq[u][q8]:zq[q8][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zv)+.04*z8());
if(bid>qi){qi=bid;pick=u;}
}
if(pick<0)return{};
qO[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qO[v];
for(int j=i+1;j<z9[pick];++j) --QF[j];
result.push_back(pick);
q8=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qC cover(bool qg=false){
qC qs(n,-1),Qd(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qd[v]!=qy){
Qd[v]=qy;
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
vector<zD> size(zx,zx+n);
vector<qC> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qC qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zd zz=u<0?0:zR(size[u],size[v]);
if(u<0||(qg?zz>0:zz<0)){
u=v;
tie=false;
} else if(!zz) tie=true;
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
void Qr(const qC& a,const qC& b,double zk,int Qu){
if(a.empty()||b.empty()||qx()>=zk)return;
const qC* qZ[2]={&a,&b};
int QS[qu],where[qu],qI[qu]={};
int count[2]={int(a.size()),int(b.size())};
zd zC[2][qu]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*qZ[s])[j];
QS[u]=s;
where[u]=j;
zC[s][j+1]=zC[s][j]+zx[u].zC;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zB=(count[0]+1)*stride;
struct Step{ zd qG; int u,to; };
struct Cell{
zd low=INF;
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
int u=(*qZ[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qI[u]>zM-index||grid[to].low==INF)continue;
zd qr=zx[u].zQ*(zC[0][i]+zC[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qO++]={qr,u,to};
}
for(int k=0;k<state.qO;++k) state.move[k].qG-=state.low;
}
}
if(grid[0].low==INF)return;
zd Qv=qk-zh-grid[0].low;
qC qc;
for(int at=0;at!=zB-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qG!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qv<0)return;
vector<array<double,2>> value(zB);
double zH=1,low=1,high=0;
for(int it=0;it<Qu&&qx()<zk;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zq[u][v].qp/qm-zq[u][v].zv*rho; };
for(int at=zB-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qO;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qO ? -1e100:0.;
for(int h=0;h<zb.qO;++h)
future=max(future,zP(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qG*zl;
}
}
int q8=n;
zd qL=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zB-1;){
auto& cell=grid[at];
int k=0;
if(cell.qO==2){
k=value[at][1]+zP(q8,cell.move[1].u)>value[at][0]+zP(q8,cell.move[0].u);
if(cell.move[k].qG>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qG;
q8=x.u;
qc.push_back(q8);
at=x.to;
}
qP(qc);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qp==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zn,const qC& qd){
int a[3][qu],l[3]={},id[qu],at[qu],need[qu][3]={};
zd sum[3][qu]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zx[u].zC;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zQ=1;
for(int pass=0;pass<9&&qx()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zI*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zd t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qi=dp[z%M][i];qi=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zv*rho;
if(d>qi){qi=d;from[z][i]=j;}
}
qi-=(t-zx[u].zC)*zx[u].zQ*zl*zQ;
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
if(r.qj>qk){zQ*=10;continue;}
if(zQ>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qJ[2][qu],QY=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double q8){
double Q0[2][qu]={};
for(int h=0;h<Qu&&qx()<q8;h++){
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
for(int k=8;k>=0;k--)v+=(qi[k]-v)*Qx;
Q0[a][i]+=(v-Q0[a][i])*.76;
}
}
memcpy(qJ,Q0,sizeof Q0);
}
void braid(qC zn,const qC& qd,int qz,double zQ,double qb,bool rev,double Q4){
int m=zn.size();
if(m<2||m>96||qx()>=qb)return;
int nx[qu],id[qu],z9[qu],Qb[qu],Qg[qu]={};
qC qZ[96];
zD suf[qu];
for(int i=0;i<m;i++){
auto& l=qZ[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
z9[u]=rev?n-1-Lo[u]:Hi[u];
Qb[u]=rev?n-1-Hi[u]:Lo[u];
zD a=zx[u];if(rev)swap(a.zQ,a.zC);
suf[u]=suf[q8]+a;Qg[u]=Qg[q8]+1;q8=u;
}
}
static zd D[qu][qu],qG[qu][qu];
static double link[qu][qu];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zd ze=zh;
for(int i=0;i<m;i++)for(int u:qZ[i]){
ze+=(suf[u].zC-suf[nx[u]].zC)*suf[nx[u]].zQ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(qZ[i].size())-1;a>=0;a--)for(int b=int(qZ[j].size())-1;b>=0;b--){
int u=qZ[i][a],v=qZ[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q1[x])[y]||Qb[x]>=z9[y])return INF;
return D[nx[x]][y]+(suf[x].zC-suf[nx[x]].zC)*suf[y].zQ;
};
zd x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qG[u][v]=x-z;qG[v][u]=y-z;
}
ze+=D[qZ[i][0]][qZ[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qp/qm-e.zv*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q1[j][i]:q1[i][j])||Qb[i]+1>z9[j]||Qb[j]>z9[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qu][qu],Z[qu][qu],P[qu][qu];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qG[x][y]*zl*n*zQ;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q1[p])[q]||Qb[p]+1>z9[q]||Qb[q]>z9[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(qZ[i].size())-1;a>=0;a--)for(int b=int(qZ[j].size())-1;b>=0;b--){
int u=qZ[i][a],v=qZ[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
int z5[25],qW[25],gid[25];fill(z5,z5+25,-1);
vector<array<short,4>> posterior;
if(efit&&m>=8&&!rev&&n>=160&&qx()+.35<qb){
static float tax[qu][qu],QU[qu][qu];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
tax[i][j]=min(200.,qG[i][j]*zl*zQ*n);
QU[i][j]=id[i]==id[j]||Qb[i]+1>z9[j]||Qb[j]>z9[i]+1||(rev?succs[i]:q1[i])[j]?0.:max(0.,n*link[i][j]-.119);
}
qC ids(m);iota(ids.begin(),ids.end(),0);
sort(ids.begin(),ids.end(),[&](int i,int j){return qZ[i].size()<qZ[j].size();});
int sizes[25]={};int zp=0;
posterior.reserve(4950000);
for(int g=0;g<m/4&&qx()+.11<qb;g++){
int h[4]={ids[g*2],ids[m-1-2*g],ids[g*2+1],ids[m-2-2*g]};
int stride[4],len[4];zd count=1;
for(int k=0;k<4;k++){stride[k]=int(count);len[k]=qZ[h[k]].size();count*=len[k]+1;}
if(zp+count>4950000)continue;
posterior.resize(zp+count);
vector<float> value(count+1,0);
for(int k=0;k<4;k++){gid[h[k]]=g;z5[h[k]]=zp;qW[h[k]]=stride[k];sizes[h[k]]=k;}
int u[4]={n,n,n,n};int z[4]={0,0,0,0};
for(int j=1;j<count;j++){
for(int k=0;k<4;k++){
if(++z[k]<=len[k]){u[k]=qZ[h[k]][len[k]-z[k]];break;}
z[k]=0;u[k]=n;
}
float c[4]={},qi=-1e20;
for(int k=0;k<4;k++)if(z[k]){
int x=u[k];float q=0;
for(int r=0;r<4;r++)if(r!=k)q+=tax[x][u[r]];
c[k]=q;qi=max(qi,value[j-stride[k]]-q);
}
for(int k=0;k<4;k++)if(z[k])for(int r=0;r<k;r++)if(z[r]){
int x=u[k],y=u[r];
float zm=max(QU[x][y]-tax[y][nx[x]]+tax[y][x],QU[y][x]-tax[x][nx[y]]+tax[x][y]);
qi=max(qi,value[j-stride[r]-stride[k]]+zm-c[r]-c[k]);
}
value[j]=qi;
for(int k=0;k<4;k++)if(z[k]){
double dv=qi-value[j-stride[k]],est=0;
for(int r=0;r<4;r++)if(r!=k)est+=P[u[k]][u[r]]*n;
posterior[zp+j][k]=short(clamp((.48*dv-est)*16000.,-3000.,3000.));
}
}
zp+=count;
}
for(int i=0;i<m;i++)if(z5[i]>=0)z5[i]=z5[i]*4+sizes[i];
}
struct End{double val;int qS,q8;zd qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,ze};
for(int i=0;i<m;i++)first.Qz[i]=qZ[i][0];
vector<State> qR(1,first),zS;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qz);
uint64_t QO[qu],zw=67438199;
for(int i=0;i<n;i++){zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;QO[i]=zw;}
double Zf=zQ*zl;
double bias[qu];
for(int u=0;u<n;u++)bias[u]=log(Qg[u])*Q4/n;
for(int k=0;k<n;k++){
if(qx()>qb)return;
buf.clear();
for(int s=0;s<int(qR.size());s++){
const auto& p=qR[s];auto a=p.Qz;
int indices[7]={};
if(!posterior.empty())for(int r=0;r<m;r++)if(z5[r]>=0)indices[gid[r]]+=Qg[a[r]]*qW[r];
int Qi=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z9[a[i]]<=k){
if(Qi!=-1||z9[a[i]]<k){Qi=-2;break;}
Qi=i;
}
if(Qi==-2)continue;
for(int i=Qi<0?0:Qi;i<(Qi<0?m:Qi+1);i++){
int u=a[i];if(u==n||Qb[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qg[a[id[v]]]>=Qg[v]){ok=false;break;}
if(!ok)continue;
zd c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qG[u][v];if(efit)hold+=P[u][v];
}
if(efit&&z5[i]>=0){
int idx=z5[i]/4+indices[gid[i]];
hold+=.48*posterior[idx][z5[i]%4]/(16000.*n);
}
double x=p.top.qr+c<=qk?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qr+c<=qk?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zf+bias[u]-hold,q.qS,u,q.qr+c};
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
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qR[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q8});e->qS=hist.size()-1;
}
}
qR.swap(zS);
}
for(auto e:{qR[0].top,qR[0].alt})if(e.val>-1e80){
qC qc;
for(int k=e.qS;k>=0;k=hist[k].qS)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QI(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qV(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qj<=qk;
if(smallProblem())return true;
qC qs=cover();
qC qd(n,-1),zn;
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
braid(zn,qd,z?qz:qz/3,z==2?1.1:1.,2.82,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qC qZ[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) qZ[s].push_back(u);
Qr(qZ[0],qZ[1],min(zI*.65,qx()+.25),22);
}
if(zo)return false;
qC z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zI*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z2[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qC qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qj==qk&&unique)return true;
if(v.qj>qk){
qP(qV(qc,back,0));
qP(qV(qc,!back,0));
}
if(qa.qj<=qk&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zR(zx[x],zx[y])>0;});
qP(qV(ql,false,0));
qP(qV(ql,true,0));
return false;
}
bool Qp=false;
qC matching(double qm,double zQ,double noise,double qb,const vector<qC>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qC& qd){
qC qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q4) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q4){
Link e=zq[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zv-e.qp/qm;
continue;
}
double w=rho*zq[u][v].zv-zq[u][v].qp/qm;
if(u<n&&v<n){
if(q1[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zQ*max(0LL,-zR(zx[u],zx[v]))*zl;
}
qr(u,v)=w+noise*z8()/n;
}
vector<int> zV(m,-1),qd(m,-1),qS(m);
vector<double> zi(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zu=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zF=-1;
double QK=0;
while (u!=-1){
double ze=u==QH?0:QK-qr(u,qd[u])+zi[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=ze+qr(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qS[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zV[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zu+1e-12)return false;
QK=qD[v];
done[v]=1;
zF=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qD[j]-QK;
while (zF>=0){
u=qS[zF];
zV[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qb)return{};
if(!augment(row))return{};
}
if(zo&&zQ==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q4) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zq[qc[i-1]][qc[i]];
internal+=rho*e.zv-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qw)->void{
if(qx()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q3=log(qm)-1.+Q/qm-sum-z4.qj*zl;
if(Q3<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qu> Qk;
for(int i=0;i<m;++i) if(!Qk[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qk[u];u=qd[u]){
Qk.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q3);
qP(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zi;
int QN=0;
for(int u:cycle){
if(qx()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zu=qr(u,v)-zi[v]+Q3-qa.za();
if(augment(u,zu)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zi=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q4&&leafBound<=qa.za()+1e-11)
Qp=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z6(m,-1);
int zj=0;
for(int i=0;i<m;++i) if(z6[i]<0){
for(int j=i;z6[j]<0;j=qd[j]) z6[j]=zj;
++zj;
}
priority_queue<Join> Q5;
auto qN=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q5.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zj>1){
if(qx()>=qb||Q5.empty())return{};
auto [loss,u,v,x,y]=Q5.top();
Q5.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zj;
for(int i=0;i<m;++i){ qN(u,i);qN(v,i); }
}
return expand(qd);
}
void zJ(double qb){
if(n<12)return;
vector<double> z7(n);
qC cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zs(min(n,120)));
int center=zs(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zq[u][v].qp/qm-rho*zq[u][v].zv);};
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
bitset<qu> split;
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
zd zC,zY;
int begin,end;
};
struct Edge{
int u,to;
zd qG;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qj<=qk&&upperLog<=qa.za()+1e-11;
}
void zg(vector<Node>& q0,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QM=[&](const qC& zA,zd=INF){
if(qM) qP(qC(zA.rbegin(),zA.rend()));
else qP(zA);
};
int end=q0.size()-1;
q0[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qE=q0[i];
int qP=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(q0[x.to].zY==INF)continue;
x.qG+=q0[x.to].zY;
qE.zY=min(qE.zY,x.qG);
qe[qP++]=x;
}
qE.end=qP;
for(int j=qE.begin;j<qE.end;++j) qe[j].qG-=qE.zY;
}
if(q0[0].zY>=INF)return;
const zd Qm=qk-zh-q0[0].zY;
qC qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qG) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QM(qc,qk-Qm);
if(Qm<0)return;
vector<zd> QG(q0.size(),INF);
QG[0]=0;
int zp=0;
for(int i=0;i<end;++i){
auto& qE=q0[i];
int begin=qE.begin;
qE.begin=zp;
if(QG[i]<=Qm) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zd qr=QG[i]+x.qG;
if(qr>Qm)continue;
QG[x.to]=min(QG[x.to],qr);
qe[zp++]=x;
}
qE.end=zp;
}
qe.resize(zp);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zd lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zm=[&](int u,int v){
if(qM) swap(u,v);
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
double qi=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qi=max(qi,qe[p].value+zm(x.u,qe[p].u));
x.value=qi-lambda*zl*x.qG;
}
}
lambdaUsed=lambda;
int prevJob=n;
zd zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qE=q0[i];
int Qo=qE.begin;
double qi=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zm(prevJob,qe[p].u);
if(d>qi){qi=d;Qo=p;}
}
const auto& x=qe[Qo];
zO+=x.qG;
qp+=zm(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zd left=Qm;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qE=q0[i];
int Qo=-1;
double qi=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zm(q8,qe[p].u);
if(d>qi&&qe[p].qG<=left){
qi=d;
Qo=p;
}
}
auto& x=qe[Qo];
qc.push_back(x.u);
left-=x.qG;
q8=x.u;
i=x.to;
}
QM(qc,qk-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zl*(double(Qm)-qk-lambda*zO+(lambda-1)*Qm);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Qm&&(lambda==1||zO==Qm) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Qm){
lo=lambda; lowGain=qp; lowCost=zO;
} else{
hi=lambda; highGain=qp; highCost=zO;
if(lambda==1||zO==Qm)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qx()>=qb||Qm==0||qm<=1)return;
const double q2=log(qm)-1.+Q/qm-(qk-Qm)*zl;
double zF=qa.za()-q2;
struct Label{ double zm; zd money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qS,zd cash,double qK)->void{
if((++calls&2047)==0&&(qx()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qK>zF+1e-12){
QM(qc);
zF=qa.za()-q2;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=q0[qE].begin;p<q0[qE].end;++p){
const Edge& x=qe[p];
if(x.qG>cash)continue;
double value=zm(qS,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zl<=zF+1e-12)continue;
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
zd rest=cash-x.qG;
double zG=qK+zm(qS,x.u)-x.qG*zl;
bool dominated=false;
int *link=&first[p],Qk=0;
while (*link>=0&&Qk++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zm>=zG){dominated=true;break;}
if(z.money<=rest&&z.zm<=zG) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zG,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zG);
qc.pop_back();
}
};
explore(explore,0,n,Qm,0.);
}
void QB(double qb){
using Set=bitset<qu>;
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
struct Prefix{ Set zp; uint64_t key; };
uint64_t hashes[qu];
uint64_t zw=913187;
for(int u=0;u<n;++u){
zw^=zw<<13;zw^=zw>>7;zw^=zw<<17;
hashes[u]=zw;
}
vector<Prefix> qR(1),zS;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int ze=0;
for(int k=0;k<n;++k){
qC qL;
int z9=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++z9;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QT=q0.size();
for(const auto& p:qR){
if((ze&255)==0&&(qx()>qb||qe.size()>680000||q0.size()>240000))return;
q0[ze].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z9;++j) if(!p.zp[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.zp[u]||(q1[u]&~p.zp).any())continue;
if(++branches>30)return;
Set add=p.zp;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zS[table[h]].zp!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zS.size()>=25000)return;
qy[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
q0.push_back({q0[ze].zC+zx[u].zC,INF,0,0});
}
qe.push_back({u,QT+table[h],q0[ze].zC*zx[u].zQ,0});
}
q0[ze].end=int(qe.size());
++ze;
}
if(zS.empty())return;
qR.swap(zS);
}
if(qx()<qb&&qR.size()==1) zg(q0,qe,qb,false,true);
}
struct zN{
int Q2,Q7,QL,end;
};
struct zL{
qC qH;
int zM[qu];
zD zf[qu];
Sol value;
double qw=0;
zd Qm;
explicit zL(qC zA):qH(move(zA)),value(eval(qH)),Qm(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zM[u]=k;
zf[k+1]=zf[k]+zx[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q9(zN m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qH[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qH[k]])return false;
}
return true;
}
double test(zN m,double qn,Sol& qY,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zd Qh=0;
if(!zo){
zD left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qh=zR(left,middle+right)+zR(middle,right);
}
zd qj=value.qj+Qh;
if(qj>Qm)return qn;
int Qz=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zz=zq[Qz][u]+zq[y][tail]-zq[Qz][x]-zq[v][tail];
if(b==c) zz=zz+zq[v][x]-zq[y][u];
else{
int f=qH[b],l=qH[c-1];
zz=zz+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qh*zl+rho*zz.zv;
if(qj>qk||value.qj>qk)
charge+=qw*zl*(max(0LL,qj-qk)-max(0LL,value.qj-qk));
int ze=Q+value.qe.qp;
double gainChange=0;
if(zz.qp){
if(ze>0&&ze+zz.qp>0){
double r=double(zz.qp)/ze;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zz.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QJ&&!Q9(m)))return qn;
qY={qj,value.qe+zz};
return deltaScore;
}
void apply(zN m,Sol qY){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qY;
if(value.beats(qa)||value.qj<z4.qj) qP(qH);
}
void zZ(double qb,int sweeps){
Qm=max(qk,value.qj);
qw=value.qj>qk?1e9:0;
qC anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zs(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qb)return;
double qn=1e-13;
Sol qY;
zN qi{};
auto consider=[&](zN m){
Sol zG;
double d=test(m,qn,zG);
if(d>qn){
qn=d;
qi=m;
qY=zG;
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
if(qi.end){
apply(qi,qY);
Qm=max(qk,value.qj);
}
}
}
}
};
vector<int> outE[qu],inE[qu];
void QR(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qx()<1.14;
if(pr&&!zo&&qk>=z4.qj&&qk-z4.qj<=qk/82)
QY=clamp(.047*qk/(qk-z4.qj+.001*qk),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qj<=qk)qm=max(qm*.8,double(Q+qa.qe.qp));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zR(zx[i],zx[j])>0;});
int loc[qu];
zD cum[qu];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zx[s[i]];}
static float ql[qu][qu];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zv-zq[i][j].qp/qm;
if(!zo){
zD p=zx[i]+zx[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zR(zx[s[k]],p)>0) l=k+1;
else h=k;
}
zd d=zR(zx[s[a]],cum[l]-cum[a+1])+zR(cum[b]-cum[l],zx[s[b]]);
if(loc[i]>loc[j])d+=zR(zx[j],zx[i]);
z+=d*zl*.95*QY;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q1[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q1[j]).any()?0.:-double(ql[i][j]);},zo?.34:.64,15,qx()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q1[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q1[j]).any())continue;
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
int i=zs(n),j=0;
unsigned kind=zs(16);
if(kind<8){
int u=qc.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zs(wanted.size()),zs(wanted.size()));
j=qc.zM[wanted[z7]];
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
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zs(min(z3/2,8));
int right=zs(2)?left:1+zs(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zs(min(z3-1,12));
int k=zs(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QW(zL& r,double temp){
int i=zs(n);
int len=1;
if(zs(3)) len+=zs(min(n-i,zs(3)?4:14));
int e=i+len;
const qC& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:z2[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zP=[&](int a,int b){
return zq[a][b].qp*slope-zq[a][b].zv*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zD load=r.zf[e]-r.zf[i];
double q9[qu];
zd spare=r.Qm-r.value.qj;
q9[i]=insert(r.at(i-1),r.at(e));
double qi=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zd qr=zR(r.zf[i]-r.zf[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zl:-1e80;
qi=max(qi,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zd qr=zR(load,r.zf[j+len]-r.zf[e]);
q9[j]=qr<=spare?insert(u,r.at(j+len))-qr*zl:-1e80;
qi=max(qi,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qi) sum+=exp((q9[j]-qi)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z8()*sum)-q9;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zE(qC a,qC b,bool qg,double qb){
if(a==b||qx()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qu],ib[qu];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qR(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qu]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qb)return;
int q2=q0.size();
qd.clear();
for(auto Q8:qR){
int x=Q8.x,y=Q8.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zD qW=zx[u];
if(qg) swap(qW.zC,qW.zQ);
if(index[i]<q2){
index[i]=int(q0.size());
q0.push_back({q0[at].zC+qW.zC,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zC*qW.zQ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qd.empty())return;
qR.swap(qd);
}
zg(q0,qe,qb,qg);
}
void bridge(zL& r,double temp){
int k=zs(n),u=r.qH[k];
bool qg=zs(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zs(adj.size()),zs(adj.size()))],j=r.zM[v];
if(qg) swap(k,j);
if(j==k+1)return;
zN qi{};
Sol pick;
double zI=temp*log(z8());
auto qN=[&](zN m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;qi=m;pick=val;}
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
if(qi.end) r.apply(qi,pick);
}
void Zc(zL& qU,double qb,int qo){
double begin=qx();
if(qb<=begin)return;
bool qX=!zo&&z4.qj>=qk-qk/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zo&&qh) heat*=.48;
if(!zo&&qh&&!qo) heat=.094/n;
if(!qX&&!zo&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qU.qH;
qU.Qm=qX&&qo%3!=0?qk+qk/500:qk;
for(;;){
double t=(qx()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zo?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qX){
qC qa=ans;
zE(qa,qU.qH,qo&1,min(qb,qx()+.006));
zE(checkpoint,qU.qH,!(qo&1),min(qb,qx()+.006));
checkpoint=qU.qH;
nextJoin+=.16;
}
qU.qw=5+200*t*t*t;
if(t>.83&&qU.value.qj>qk) qU=zL(ans);
if(t>.83) qU.Qm=qk;
if(!qX&&!zo){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QW(qU,temp*.92);
}
for(int qW=0,zB=qX||zo?1024:448;qW<zB;++qW){
zN move=propose(qU);
if(!move.end)continue;
Sol qY;
double zu=temp*log(z8());
if(qU.test(move,zu,qY)>zu) qU.apply(move,qY);
}
}
}
qC Qq(qC ref,int qB,int qz,bool qM,double zQ,
double bias,double qb,bool zU=false){
using zK=uint64_t;
if(qx()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qu],rel[qu],z9[qu];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qM?n-1-Hi[u]:Lo[u]);
z9[u]=min(i+qB,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zq[v][u]:zq[u][v];
return n*(e.qp/qm-rho*e.zv);
};
double row[qu]={},col[qu]={};
for(int qW=0;qW<4&&bias>0;++qW){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qB-1);
int right=a==n?n:min(n,loc[a]+2*qB+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(qW&1)?b:a,v=(qW&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(z9[u]<n-1)continue; }
else if(rel[u]+1>z9[v]||z9[u]+1<rel[v] ||
(qM?q1[v][u]:q1[u][v]))continue;
double z=worth(u,v)-((qW&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (qW&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zg{int u,zc;};
struct End{double qK;int u,zc;};
struct Group{zK qA;End qi,qt;};
vector<Zg> history;
history.reserve(2*qz*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zK(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qB+8)) size*=2;
vector<int> Q1(size,-1),qy(size,-1);
vector<zK> keys(size);
qd.reserve(qz*(qB+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zW;
int Qe=0;
if(zU){
q0.reserve(n*qz+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qB+2));
zW.resize(qz*(qB+2)+1);
}
const double Zf=(qM?-1.:1.)*n*zQ*zl;
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zK need[64]={},zk[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zk[max(0,z9[u]-k)]|=zK(1)<<p;
for(int a:(qM?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zk[d]|=zk[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zK z1=full&~g.qA;
zK qv=z1&released;
if(!(g.qA&1)) qv&=1;
for(int d=0;d<qB&&qv;++d){
zK Qn=z1&zk[d];
if(__builtin_popcountll(Qn)>=d+1){qv&=Qn;break;}
}
if(!qv)continue;
const double* a=&q4[g.qi.u*(n+1)];
const double* b=&q4[g.qt.u*(n+1)];
zD crossed;
while (qv){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zK bit=zK(1)<<p;
z1^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qA)){
double s=g.qi.qK+a[u],t=g.qt.qK+b[u];
double value=max(s,t)-Zf*zR(crossed,zx[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qi.zc:g.qt.zc};
zK zb=(g.qA|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[Q1[h]].qA!=zb) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zb;
Q1[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[Q1[h]];
if(end.qK>e.qi.qK){e.qt=e.qi;e.qi=end;}
else if(end.qK>e.qt.qK) e.qt=end;
}
if(zU) list.push_back({Qe+int(&g-qF.data()),u,Q1[h]});
}
}
crossed=crossed+zx[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.qi.qK>b.qi.qK;});
if(zU){
zK Qf=(zK(1)<<qB)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qA==Qf){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zU){
int q2=q0.size();
q0.resize(q2+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zW[Q1[h]]=q2+i;
}
int it=0;
for(int j=Qe;j<q2;++j){
Node& qE=q0[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zb];
if(to<0)continue;
int u=x.u;
zD qW=zx[u];
if(qM) swap(qW.zC,qW.zQ);
q0[to].zC=qE.zC+qW.zC;
qe.push_back({u,to,qE.zC*qW.zQ,0});
}
qE.end=qe.size();
}
Qe=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qi);
if(g.qt.qK>-1e75) save(g.qt);
}
qF.swap(qd);
}
qC qc;
for(int i=qF[0].qi.zc;i>=0;i=history[i].zc) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qP(qc);
if(zU&&qx()<qb) zg(q0,qe,qb,qM);
return qc;
}
void bandSearch(qC ze,int w,double qb){
if(qx()>=qb||ze.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qu],qI[qu];
for(int k=0;k<n;++k) where[ze[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qx()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=ze[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qI[j-left]=qA;
}
int nextLayer=q0.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=ze[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zd zC=q0[id].zC;
unsigned q3=(qA&1)?qv&~qA:qv&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qI[j]&~qA)continue;
int u=ze[left+j],zb=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=q0.size();
q0.push_back({zC+zx[u].zC,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zC*zx[u].zQ,0});
}
q0[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(q0,qe,qb);
}
void remix(const qC& qc,double qb,int Qu){
qC qZ[2];
int run=1+zs(6),QS=0;
for(int u:qc){
if(!zs(run)) QS^=1;
qZ[QS].push_back(u);
}
Qr(qZ[0],qZ[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qx()<qb&&qa.qj>qk;++k){
bool back=k%2,unique;
auto& q0=back?pre:z2;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zs(i+1)]);
}
qC qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qj>qk) qP(qV(qc,back,0));
}
for(int it=0;qa.qj>qk&&qx()<qb;++it){
if(!q6.empty()){
zL work(q6);
work.zZ(min(qb,qx()+.08),12);
if(qa.qj>qk) bandSearch(q6,4,qb);
if(qa.qj>qk&&qx()<qb)
Qq(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qx()+.25),true);
if(qa.qj<=qk)return;
for(int t=0;t<4&&qx()<qb;++t) remix(q6,qb,0);
}
if(qa.qj<=qk)return;
qC qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z2[u]:pre[u];
if(!q3.empty()) qs[u]=q3[zs(q3.size())];
}
qC qc=contract(qs,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qC qY=qV(qc,dir,0);
qP(qY);
if(qa.qj<=qk)return;
if(!qY.empty()&&qx()<qb){
zL repair(qY);
repair.zZ(min(qb,qx()+.04),8);
}
}
}
}
qC bundles(const qC& Qf,double jitter,bool inverse){
struct Block{
qC qc;
int rel,z9;
double center;
bitset<qu> in,qS,qd;
};
vector<Block> q7(n);
int zV[qu],Qs[qu];
for(int k=0;k<n;++k){
int u=Qf[k];
zV[u]=u;
Qs[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.z9=Hi[u];
b.qS=q1[u]; b.qd=succs[u];b.in.set(u);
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
double qK=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zz=qK-.5*(row+col);
double zH=zz+.27*qK+jitter*(z8()-.5);
zH-=.12*abs(Qs[u]-Qs[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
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
int hi=min({x.z9,y.z9-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.z9=hi;x.in=all;x.qS=pre;x.qd=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q7[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.z9+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qC hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qV(hint,inverse,0);
}
void Zh(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qu][qu];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qu]={},in[qu]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qp*denom-z.zv*rho;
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
int Qk[qu]={},Ze=0;
qC qF=ans;
double qS=qa.za();
static float qr[qu][qu];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qu][qu];
vector<pair<int,int>> touched;
auto zB=[&](const qC& a){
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
int zX=0,q5=6;
zL QE(ans);
double QC=0;
while(qx()<stop){
double rent=0;
if(QY>1){
qS=QE.value.za()-QC;
rent=(QY-1)*zl*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zL r=QE;
double z0=QC,Qc=0;
qC branch;
double zT=-1e90;
double zy=qa.za();
++tries;++qy;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zs(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zs(2);
double zt=qm*(.3+z8())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zs(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zs(min(7,int(list.size())))]];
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
r.Qm=qk+qk/800;
r.qw=3;
if(QY>1||(!narrow&&zs(8))){
struct Zb{
zL r;
int Qn;
double qw;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Zb> qR,QD;
qR.reserve(10);QD.reserve(10);
qR.push_back({QE,cut,QC});
double QX=.81+.14*z8();
int Ql=4+zs(4);
static int Qd[qu][qu];
for(int z=0;z<min(Qw,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qn=qS-.24/n;
for(int j=0;j<int(qR.size());j++){
auto& qE=qR[j];auto& p=qE.r;
int k=qE.Qn;
Qd[p.at(k-1)][p.at(k)]=qy;
double ze=p.value.za()-qE.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qd[u][v]==qy)return;
zd Qh=mode==0?0:zR(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qj+Qh>qk)return;
double q=ze+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qh*zl;
double val=q+QX*loss(u,v)-rent*(p.value.qj+Qh-QE.value.qj);
if(val+.3*zt<=qn)return;
val+=.3*zt*z8();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qK)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qj+Qh,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qw+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zM==num)num=min(num+1,Ql);
while(zM&&top[zM-1].qK<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Ql)qn=top[num-1].qK;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qu> F,G;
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
add(p.zM[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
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
for(int u:outE[p.qH[k-1]]){
int i=p.zM[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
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
if(zo)enumerate(integral_constant<int,0>{});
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
double qK=p.v.za()-p.tax-rent*(p.v.qj-QE.value.qj);
if(qK>max(zT,qS-.16/n)){zT=qK;branch=row.qH;Qc=p.tax;}
}
if(qa.za()>zy+1e-12)break;
qR.swap(QD);
}
}else
for(int t=0;t<Qw&&qx()<stop;t++){
zN qi{};
Sol qY;
double high=-1e9,zu=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zN QV{};
double bias=.019/n;
auto qN=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zz=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zz+=qr[z][x]-qr[y][u];
else zz+=qr[z][r.qH[b]]+qr[r.qH[c-1]][x]-qr[y][r.qH[b]]-qr[r.qH[c-1]][u];
zD X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zd dc=zR(X,Y+Z)+zR(Y,Z);
zd qj=r.value.qj+dc;
if(qj>r.Qm)return;
double qp=zz-zl*(dc+3*(max(0LL,qj-qk)-max(0LL,r.value.qj-qk)));
if(qp<=zu)return;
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
double ql=qp+min(floorGap,weak)*credit+zt*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qt;qt=zc;zc=ql;QV=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zs(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qk[i]==Ze)return;
Qk[i]=Ze;zc=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qH[a-k]]<b-k)break;
qN({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qH[a+k]]>a)continue;
qN({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qH[b-k-1]]<b-1)continue;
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
double merit=zc+min(bias,.23*(zc-qt+(close?0:zc-third)));
if(merit>high){
high=merit;qi=QV;qY=ins;qd=send;
zu=max(zu,high-bias-floorGap*credit-zt);
}
}
};
++Ze;
int rad=narrow?17:close?7:zs(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qi.end)break;
for(int k:{qi.Q2,qi.Q7,qi.QL,qi.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qi;
auto qw=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z0-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qi,qY);
z0+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.za()>zy+1e-12){break;}
if(t>=1&&r.value.qj<=qk&&r.value.za()-z0>zT&&r.value.za()-z0>qS-.175/n){
zT=r.value.za()-z0;Qc=z0;branch=r.qH;
}
if(r.value.za()<zy-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zE(ans,r.qH,zs(2),stop);
bool win=qa.za()>zy+1e-12;
if(win){zX=0;q5=max(6,q5-2);}
else if(++zX%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zT>qS?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qF=ans;QE=zL(ans);QC=zB(ans);qS=qa.za()-QC;
}else if(zT+Qc>zy-.86/n&&zT>qS+drift*log(z8())){
qF=move(branch);qS=zT;QC=Qc;QE=zL(qF);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qi=-1e9;
for(int x=0;x<25;x++){
int j=1+zs(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qi){qi=s;k=j;}
}
bump(k);
}
QC=zB(qF);qS=QE.value.za()-QC;
}
}
reset();
}
void search(){
if(QI()){Qp=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qx()+.75,zI*.35));
if(!qh) QB(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zo))qf=min(qf,qx()+.61);
if(qa.qj>qk) rescue(hard);
if(qa.qj>qk||qx()>=qf)return;
QR();
if(qh){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zo){
for(int t=0;t<3&&!Qp&&qx()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qP(matching(denom,0.,0.,min(qf*.30,qx()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qp)return;
zL Zd(ans);
Zd.zZ(min(qf,qx()+.14),16);
if(zo&&qh) zJ(min(qf,qx()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zT=!qh&&z3<75*n;
qC Qj=q6;
if(!qh&&z4.qj<qk-qk/200){
for(int qW=0;qW<4&&qx()<qf*.13;++qW){
qC qc=bundles(qW<2?q6:ans,.02+qW*.019,qW%2);
if(eval(qc).qj>qk)continue;
zL zw(qc);
qP(qc);
zw.zZ(min(qf,qx()+.023),5);
zE(ans,zw.qH,qW%2,min(qf,qx()+.012));
}
}
double QZ=qa.za();
int zX=0;
for(int qo=0;qx()<qf;++qo){
if(qa.za()>QZ+1e-8){QZ=qa.za();zX=0;}
else ++zX;
if(zX>=5&&qx()>.94&&(n<=68||z3<=9*n))break;
bool qX=!zo&&z4.qj>=qk-qk/200;
if(zT&&!qX&&qx()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Ql=min(qo%3==0?620:470,148000/n);
qC zw=Qq(ans,w,Ql,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qx()+.50),true);
if(eval(zw).qj<=qk){
zL tune(zw);
tune.zZ(min(qf,qx()+.03),5);
}
}
if(!qh&&qx()<qf){
int w=qX?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qx()+(qX?.25:.12)));
}
if(qX&&!qh&&qx()<qf){
int qB=qo%3==0?14:qo%3==1?21:10;
int qz=min(520,106000/n);
Qq(qo%3==0?q6:ans,qB,qz,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qx()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qx()+.035);
for(int k=0;k<3&&qx()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zo&&qh&&qo) zJ(min(qf,qx()+.15));
qC old=ans;
qC qc=ans;
if(qo%4==2&&(qX||qh||qo>4)){
qC qt=(!qX&&!qh)?
bundles(q6,.1,zs(2)):qV(q6,zs(2),.6+z8()*2.);
Sol v=eval(qt);
if(v.qj<=qk){
qP(qt);
qc=move(qt);
} else if(qX) qc=q6;
}
if(qo&&qh&&qo%3==1){
qC qt=matching(max(1,Q+qa.qe.qp),zo?0.:5.,.02*z8(),min(qf,qx()+.12));
if(eval(qt).qj<=qk){
qP(qt);
qc=move(qt);
}
}
zL work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qh) slice*=.45;
if(zT&&!qX) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qf-reserve,qx()+slice),qo);
if(!qh&&qx()<qf){
double qb=min(qf,qx()+.050);
zE(ans,work.qH,qo&1,qb);
zE(ans,Qj,!(qo&1),qb);
zE(ans,old,qo&1,qb);
Qj=work.qH;
}
if(qx()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zL polish(ans);
polish.zZ(min(qf,qx()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qp&&!settled()&&qa.qj<=qk)Zh(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
