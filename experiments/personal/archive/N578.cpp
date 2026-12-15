#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qG = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qy = 501;
constexpr zh INF = (1LL<<61);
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
} zq;
struct Link{
int ql=0,zt=0;
Link operator+(Link b) const{ return{ql+b.ql,zt+b.zt}; }
Link operator-(Link b) const{ return{ql-b.ql,zt-b.zt}; }
};
struct zB{
zh zA=0,zZ=0;
zB operator+(zB b) const{ return{zA+b.zA,zZ+b.zZ}; }
zB operator-(zB b) const{ return{zA-b.zA,zZ-b.zZ}; }
};
zh zQ(zB a,zB b){ return b.zA*a.zZ-a.zA*b.zZ; }
int n,Q,Lo[qy],Hi[qy];
zh qj,zi;
double zp;
zB zv[qy];
Link qZ[qy][qy];
qG pre[qy],z2[qy],topo;
bitset<qy> q5[qy],succs[qy];
bool qh=true,zo=true;
struct Sol{
zh qi=INF;
Link qe;
double zb() const{
return log(max(1e-100,double(Q+qe.ql))) - qi*zp - qe.zt*rho;
}
bool beats(const Sol& qt) const{
if(qi==INF)return false;
if(qi>qj||qt.qi>qj)return qi<qt.qi;
return zb()>qt.zb()+1e-13;
}
};
Sol qa,z5;
qG ans,q8;
bool readProblem(){
n=zq.qU();
if(n<1||n>=qy)return false;
zh Q4=zq.qU();
qj=zq.qU();
zp=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qU(true);
zv[i]={zq.qU(),zq.qU()};
zi+=Q4*zv[i].zZ+zq.qU()*zv[i].zA;
if(zQ(zv[i],zv[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) qZ[i][j].ql=zq.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) qZ[i][j].zt=zq.qU(true);
int m=zq.qU();
qh=(m==0);
while (m--){
int u=zq.qU()-1,v=zq.qU()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qU()-1;
Hi[u]=zq.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q5[u].count()));
for(int v:z2[u]){
q5[v]|=q5[u];
q5[v].set(u);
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
Sol eval(const qG& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
zh context=0;
bitset<qy> Qh;
int q4=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zv[u].zZ;
context+=zv[u].zA;
value.qe=value.qe+qZ[q4][u];
q4=u;
}
return value;
}
void qR(const qG& qc){
Sol v=eval(qc);
if(v.qi<z5.qi){
z5=v;
q8=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qu(n),qO(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qu[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
qO[qB]=qO[qB&(qB-1)]+zv[__builtin_ctz(qB)].zA;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qu[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+qO[qB]*zv[u].zZ);
}
}
qG zy;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qu[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qK[u]&~qB)&&tail[qB]==tail[qd]+qO[qB]*zv[u].zZ){
zy.push_back(u);
qB=qd;
break;
}
}
}
qR(zy);
if(n>11)return false;
zy.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qT)->void{
if((++calls&4095)==0&&qz()>zI*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qR(zy);
return;
}
for(int s=qu[zy.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zh qi=cur.qi+qO[z4]*zv[u].zZ;
if(qK[u]&~z4||qi+tail[qd]>qj)continue;
zy.push_back(u);
visit(visit,qd,{qi,cur.qe+qZ[qT][u]},u);
zy.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qG qW(const qG& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QE(n),qP(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qP[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zz=0;i<n;++i){
zz+=QE[i];
QE[i]=i+1-zz;
}
qG result;
int q4=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qc[u]>bound)continue;
Link zP=qg?qZ[u][q4]:qZ[q4][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zP.ql/qn-rho*zP.zt)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qP[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
q4=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qG cover(bool qg=false){
qG qq(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qw)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qb[v]!=qw){
Qb[v]=qw;
if(qq[v]<0||self(self,qq[v],qw)){
qq[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qq;
}
qG contract(qG qq,bool qg,bool& unique){
vector<zB> size(zv,zv+n);
vector<qG> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qG qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zh zx=u<0?0:zQ(size[u],size[v]);
if(u<0||(qg?zx>0:zx<0)){
u=v;
tie=false;
} else if(!zx) tie=true;
}
if(tie) unique=false;
auto& dest=qq[u]<0?qV:q9[qq[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qq[u]>=0) size[qq[u]]=size[qq[u]]+size[u];
for(int& p:qq) if(p==u) p=qq[u];
}
if(qg) reverse(qV.begin(),qV.end());
return qV;
}
void Qp(const qG& a,const qG& b,double zl,int Qt){
if(a.empty()||b.empty()||qz()>=zl)return;
const qG* ze[2]={&a,&b};
int QR[qy],where[qy],qK[qy]={};
int count[2]={int(a.size()),int(b.size())};
zh zA[2][qy]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QR[u]=s;
where[u]=j;
zA[s][j+1]=zA[s][j]+zv[u].zA;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zz=(count[0]+1)*stride;
struct Step{ zh qJ; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zz);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zM=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*ze[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qK[u]>zM-index||grid[to].low==INF)continue;
zh qs=zv[u].zZ*(zA[0][i]+zA[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qP++]={qs,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qu=qj-zi-grid[0].low;
qG qc;
for(int at=0;at!=zz-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qu<0)return;
vector<array<double,2>> value(zz);
double zG=1,low=1,high=0;
for(int it=0;it<Qt&&qz()<zl;++it){
double qn=max(1,Q+qa.qe.ql);
auto zP=[&](int u,int v){ return qZ[u][v].ql/qn-qZ[u][v].zt*rho; };
for(int at=zz-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qP ? -1e100:0.;
for(int h=0;h<zc.qP;++h)
future=max(future,zP(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-zG*x.qJ*zp;
}
}
int q4=n;
zh qM=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zz-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zP(q4,cell.move[1].u)>value[at][0]+zP(q4,cell.move[0].u);
if(cell.move[k].qJ>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qJ;
q4=x.u;
qc.push_back(q4);
at=x.to;
}
qR(qc);
if(constrained) low=zG;
else if(zG>1) high=zG;
else if(Q+qa.qe.ql==qn)break;
else continue;
zG=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qG zn,const qG& qd){
int a[3][qy],l[3]={},id[qy],at[qy],need[qy][3]={};
zh sum[3][qy]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zv[u].zA;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zZ=1;
for(int pass=0;pass<9&&qz()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zI*.65)return false;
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
Link e=qZ[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.ql/qn-e.zt*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zv[u].zA)*zv[u].zZ*zp*zZ;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qG q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qR(q);
if(r.qi>qj){zZ*=10;continue;}
if(zZ>1)return false;
if(qn==Q+r.qe.ql)return true;
qn=max(1,Q+r.qe.ql);
}
return false;
}
double qL[2][qy],QW=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double q4){
double QY[2][qy]={};
for(int h=0;h<Qt&&qz()<q4;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qw;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qL,QY,sizeof QY);
}
static inline double curvature(double pivot,double excess,double zH){
double half=max(1.,pivot+excess+zH*.5);
return -zH*(excess+.5*zH)/(pivot*half);
}
void braid(qG zn,const qG& qd,int qx,double zZ,double qb,bool rev,double Q2){
int m=zn.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qy],id[qy],Qc[qy],Qn[qy],Qs[qy]={};
qG ze[96];
zB suf[qy];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q4=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q4;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zB a=zv[u];if(rev)swap(a.zZ,a.zA);
suf[u]=suf[q4]+a;Qs[u]=Qs[q4]+1;q4=u;
}
}
static zh D[qy][qy],qJ[qy][qy];
static double link[qy][qy];
double qn=max(1,Q+max(qa.qe.ql,60000*(n-1)));
zh zd=zi;
for(int i=0;i<m;i++)for(int u:ze[i]){
zd+=(suf[u].zA-suf[nx[u]].zA)*suf[nx[u]].zZ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q5[x])[y]||Qn[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zA-suf[nx[x]].zA)*suf[y].zZ;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zd+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?qZ[v][u]:qZ[u][v];
link[u][v]=e.ql/qn-e.zt*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?q5[j][i]:q5[i][j])||Qn[i]+1>Qc[j]||Qn[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qy][qy],Z[qy][qy],P[qy][qy];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zp*n*zZ;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q5[p])[q]||Qn[p]+1>Qc[q]||Qn[q]>Qc[p]+1)return -1e7;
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
double expected=(qn-Q)/max(1,n-1);
struct End{double val;int qT,q4;zh qs;double error;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qx*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.Qy[i]=ze[i][0];
vector<State> qS(1,first),zR;
int size=1;while(size<2*m*qx)size*=2;
vector<int> qw(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qx);
uint64_t QN[qy],zu=67438199;
for(int i=0;i<n;i++){zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;QN[i]=zu;}
double Ze=zZ*zp;
double bias[qy];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qy;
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
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
auto dg=[&](int v){return v==n?0.:(rev?qZ[u][v].ql:qZ[v][u].ql)-expected;};
auto qA=[&](const End &e){
return e.qs+c<=qj?e.val+link[e.q4][u]+curvature(qn,e.error,dg(e.q4)):-1e90;
};
double x=qA(p.top),y=qA(p.alt);
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qT,u,q.qs+c,q.error+dg(q.q4)};
uint64_t key=p.key^QN[u];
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
t=qS[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->q4});e->qT=hist.size()-1;
}
}
qS.swap(zR);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qG qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QH(){
qG qm=topo;
stable_sort(qm.begin(),qm.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qW(qm,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qG qq=cover();
qG qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qq[u]<0) zn.push_back(u);
else qd[qq[u]]=u;
}
if(zn.size()==1)return qa.qi<=qj;
if(zn.size()==3&&weave(zn,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zn.size();
int qx=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zn,qd,z?qx:qx/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qG ze[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) ze[s].push_back(u);
Qp(ze[0],ze[1],min(zI*.65,qz()+.25),22);
}
if(zo)return false;
qG z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zI*.25;++mode){
bool back=mode%2;
qG forest(n,-1);
if(mode==0) forest=qq;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z2[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qG qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qW(qc,back,0));
qR(qW(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(qm.begin(),qm.end(),[](int x,int y){return zQ(zv[x],zv[y])>0;});
qR(qW(qm,false,0));
qR(qW(qm,true,0));
return false;
}
bool Qm=false;
qG matching(double qn,double zZ,double noise,double qb,const vector<qG>& pieces={}){
const bool q3=!pieces.empty();
int m=q3?int(pieces.size()):n+1;
auto expand=[&](const qG& qd){
qG qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q3) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q3){
Link e=qZ[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zt-e.ql/qn;
continue;
}
double w=rho*qZ[u][v].zt-qZ[u][v].ql/qn;
if(u<n&&v<n){
if(q5[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zZ*max(0LL,-zQ(zv[u],zv[v]))*zp;
}
qs(u,v)=w+noise*z8()/n;
}
vector<int> zU(m,-1),qd(m,-1),qT(m);
vector<double> zj(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zs=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zE=-1;
double QJ=0;
while (u!=-1){
double zd=u==QG?0:QJ-qs(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qs(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qT[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zU[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zs+1e-12)return false;
QJ=qE[v];
done[v]=1;
zE=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qE[j]-QJ;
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
if(zo&&zZ==0&&noise==0&&qn==Q+qa.qe.ql){
double internal=0;
if(q3) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=qZ[qc[i-1]][qc[i]];
internal+=rho*e.zt-e.ql/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qv)->void{
if(qz()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qd[i]);
double Q1=log(qn)-1.+Q/qn-sum-z5.qi*zp;
if(Q1<=qa.zb()+1e-12)return;
vector<int> cycle;
bitset<qy> Qh;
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
qR(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zs=qs(u,v)-zj[v]+Q1-qa.zb();
if(augment(u,zs)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zj=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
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
priority_queue<Join> Q3;
auto qN=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q3.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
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
qG cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qb;++iter){
double qn=max(1,Q+qa.qe.ql);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(qZ[u][v].ql/qn-rho*qZ[u][v].zt);};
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
vector<qG> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qR(matching(qn,0.,0.,min(qb,qz()+.014),QO));
}
}
struct Node{
zh zA,zX;
int begin,end;
};
struct Edge{
int u,to;
zh qJ;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.zb()+1e-11;
}
void zg(vector<Node>& q0,vector<Edge>& qe,double qb,bool qD=false,bool full=false){
auto QL=[&](const qG& zy,zh=INF){
if(qD) qR(qG(zy.rbegin(),zy.rend()));
else qR(zy);
};
int end=q0.size()-1;
q0[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qF=q0[i];
int qR=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(q0[x.to].zX==INF)continue;
x.qJ+=q0[x.to].zX;
qF.zX=min(qF.zX,x.qJ);
qe[qR++]=x;
}
qF.end=qR;
for(int j=qF.begin;j<qF.end;++j) qe[j].qJ-=qF.zX;
}
if(q0[0].zX>=INF)return;
const zh Qj=qj-zi-q0[0].zX;
qG qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qJ) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qj);
if(Qj<0)return;
vector<zh> QF(q0.size(),INF);
QF[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qF=q0[i];
int begin=qF.begin;
qF.begin=z4;
if(QF[i]<=Qj) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zh qs=QF[i]+x.qJ;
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
double qn=max(1,Q+qa.qe.ql);
auto zD=[&](int u,int v){
if(qD) swap(u,v);
return qZ[u][v].ql/qn-rho*qZ[u][v].zt;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qF=q0[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zD(x.u,qe[p].u));
x.value=qk-lambda*zp*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zO=0;
double ql=0;
for(int i=0;i!=end;){
const Node& qF=q0[i];
int Ql=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zD(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zO+=x.qJ;
ql+=zD(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Qj;
qc.clear();
int q4=n;
for(int i=0;i!=end;){
const Node& qF=q0[i];
int Ql=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zD(q4,qe[p].u);
if(d>qk&&qe[p].qJ<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qJ;
q4=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+ql
+zp*(double(Qj)-qj-lambda*zO+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Qj&&(lambda==1||zO==Qj) &&
qn!=max(1,Q+qa.qe.ql)&&pass<4){
qn=max(1,Q+qa.qe.ql);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Qj){
lo=lambda; lowGain=ql; lowCost=zO;
} else{
hi=lambda; highGain=ql; highCost=zO;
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
if(lambda<=1||qz()>=qb||Qj==0||qn<=1)return;
const double q1=log(qn)-1.+Q/qn-(qj-Qj)*zp;
double zE=qa.zb()-q1;
struct Label{ double zD; zh money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qT,zh cash,double qA)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qA>zE+1e-12){
QL(qc);
zE=qa.zb()-q1;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q0[qF].begin;p<q0[qF].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zD(qT,x.u)+x.value;
if(qA+value+(lambda-1)*cash*zp<=zE+1e-12)continue;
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
zh rest=cash-x.qJ;
double zF=qA+zD(qT,x.u)-x.qJ*zp;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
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
explore(explore,0,n,Qj,0.);
}
void QA(double qb){
using Set=bitset<qy>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qx=0;
for(int u=0;u<n;++u) qx+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qx);
}
if(peak>32&&n>20){
qG qq=cover();
if(count(qq.begin(),qq.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qy];
uint64_t zu=913187;
for(int u=0;u<n;++u){
zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;
hashes[u]=zu;
}
vector<Prefix> qS(1),zR;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qw(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qG qM;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QS=q0.size();
for(const auto& p:qS){
if((zd&255)==0&&(qz()>qb||qe.size()>680000||q0.size()>240000))return;
q0[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z4[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q5[u]&~p.z4).any())continue;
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
q0.push_back({q0[zd].zA+zv[u].zA,INF,0,0});
}
qe.push_back({u,QS+table[h],q0[zd].zA*zv[u].zZ,0});
}
q0[zd].end=int(qe.size());
++zd;
}
if(zR.empty())return;
qS.swap(zR);
}
if(qz()<qb&&qS.size()==1) zg(q0,qe,qb,false,true);
}
struct zN{
int Q0,Q5,QK,end;
};
struct zL{
qG qI;
int zM[qy];
zB zf[qy];
Sol value;
double qv=0;
zh Qj;
explicit zL(qG zy):qI(move(zy)),value(eval(qI)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zM[u]=k;
zf[k+1]=zf[k]+zv[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q8(zN m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qI[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qI[k]])return false;
}
return true;
}
double test(zN m,double qo,Sol& qY,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qo;
zh zH=0;
if(!zo){
zB left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
zH=zQ(left,middle+right)+zQ(middle,right);
}
zh qi=value.qi+zH;
if(qi>Qj)return qo;
int Qy=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zx=qZ[Qy][u]+qZ[y][tail]-qZ[Qy][x]-qZ[v][tail];
if(b==c) zx=zx+qZ[v][x]-qZ[y][u];
else{
int f=qI[b],l=qI[c-1];
zx=zx+qZ[v][f]+qZ[l][x]-qZ[y][f]-qZ[l][u];
}
double charge=zH*zp+rho*zx.zt;
if(qi>qj||value.qi>qj)
charge+=qv*zp*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zd=Q+value.qe.ql;
double gainChange=0;
if(zx.ql){
if(zd>0&&zd+zx.ql>0){
double r=double(zx.ql)/zd;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zx.ql>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QI&&!Q8(m)))return qo;
qY={qi,value.qe+zx};
return deltaScore;
}
void apply(zN m,Sol qY){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qY;
if(value.beats(qa)||value.qi<z5.qi) qR(qI);
}
void zY(double qb,int sweeps){
Qj=max(qj,value.qi);
qv=value.qi>qj?1e9:0;
qG anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qb)return;
double qo=1e-13;
Sol qY;
zN qk{};
auto consider=[&](zN m){
Sol zF;
double d=test(m,qo,zF);
if(d>qo){
qo=d;
qk=m;
qY=zF;
}
};
int lo=Lo[qI[i]],hi=Hi[qI[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qI[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qI[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qI[j]]<=i) consider({i,end,j,j+len});
}
if(qk.end){
apply(qk,qY);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qy],inE[qy];
void QQ(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qz()<1.14;
if(pr&&!zo&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QW=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qn=max(qn*.8,double(Q+qa.qe.ql));
qG s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zv[i],zv[j])>0;});
int loc[qy];
zB cum[qy];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zv[s[i]];}
static float qm[qy][qy];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*qZ[i][j].zt-qZ[i][j].ql/qn;
if(!zo){
zB p=zv[i]+zv[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zv[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zQ(zv[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zv[s[b]]);
if(loc[i]>loc[j])d+=zQ(zv[j],zv[i]);
z+=d*zp*.95*QW;
}
qm[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any()?0.:-double(qm[i][j]);},zo?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qm[i][j]+=.82*(qL[0][i]+qL[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any())continue;
ranks.emplace_back(qm[i][j],v);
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
int u=qc.qI[i];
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
void QU(zL& r,double temp){
int i=zr(n);
int len=1;
if(zr(3)) len+=zr(min(n-i,zr(3)?4:14));
int e=i+len;
const qG& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:z2[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.ql);
auto zP=[&](int a,int b){
return qZ[a][b].ql*slope-qZ[a][b].zt*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zB load=r.zf[e]-r.zf[i];
double za[qy];
zh spare=r.Qj-r.value.qi;
za[i]=insert(r.at(i-1),r.at(e));
double qk=za[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qs=zQ(r.zf[i]-r.zf[j],load);
za[j]=qs<=spare?insert(r.at(j-1),u)-qs*zp:-1e80;
qk=max(qk,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qs=zQ(load,r.zf[j+len]-r.zf[e]);
za[j]=qs<=spare?insert(u,r.at(j+len))-qs*zp:-1e80;
qk=max(qk,za[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(za[j]+9*temp>qk) sum+=exp((za[j]-qk)/temp);
za[j]=sum;
}
int j=lower_bound(za+lo,za+hi+1,z8()*sum)-za;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qY;
if(r.test(m,-1e50,qY,true)>-1e50) r.apply(m,qY);
}
void zC(qG a,qG b,bool qg,double qb){
if(a==b||qz()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qy],ib[qy];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qy]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int q1=q0.size();
qd.clear();
for(auto Q7:qS){
int x=Q7.x,y=Q7.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zB q6=zv[u];
if(qg) swap(q6.zA,q6.zZ);
if(index[i]<q1){
index[i]=int(q0.size());
q0.push_back({q0[at].zA+q6.zA,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zA*q6.zZ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zg(q0,qe,qb,qg);
}
void bridge(zL& r,double temp){
int k=zr(n),u=r.qI[k];
bool qg=zr(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zM[v];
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
int maxLeft=min(j-i,Hi[r.qI[i]]-i);
if(Lo[r.qI[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qI[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qI[i]])continue;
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
void Zb(zL& qV,double qb,int qp){
double begin=qz();
if(qb<=begin)return;
bool qX=!zo&&z5.qi>=qj-qj/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zo&&qh) heat*=.48;
if(!zo&&qh&&!qp) heat=.094/n;
if(!qX&&!zo&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qG checkpoint=qV.qI;
qV.Qj=qX&&qp%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||zo?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qX){
qG qa=ans;
zC(qa,qV.qI,qp&1,min(qb,qz()+.006));
zC(checkpoint,qV.qI,!(qp&1),min(qb,qz()+.006));
checkpoint=qV.qI;
nextJoin+=.16;
}
qV.qv=5+200*t*t*t;
if(t>.83&&qV.value.qi>qj) qV=zL(ans);
if(t>.83) qV.Qj=qj;
if(!qX&&!zo){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qV,temp*.92);
}
for(int q6=0,zz=qX||zo?1024:448;q6<zz;++q6){
zN move=propose(qV);
if(!move.end)continue;
Sol qY;
double zs=temp*log(z8());
if(qV.test(move,zs,qY)>zs) qV.apply(move,qY);
}
}
}
qG Qo(qG ref,int qC,int qx,bool qD,double zZ,
double bias,double qb,bool zT=false){
using zK=uint64_t;
if(qz()>=qb||int(ref.size())!=n)return{};
if(qD) reverse(ref.begin(),ref.end());
int loc[qy],rel[qy],Qc[qy];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qD?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qC,qD?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.ql);
auto worth=[&](int u,int v){
const Link& e=qD?qZ[v][u]:qZ[u][v];
return n*(e.ql/qn-rho*e.zt);
};
double row[qy]={},col[qy]={};
for(int q6=0;q6<4&&bias>0;++q6){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q6&1)?b:a,v=(q6&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qD?q5[v][u]:q5[u][v]))continue;
double z=worth(u,v)-((q6&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q6&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q3((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q3[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,zm;};
struct End{double qA;int u,zm;double error;};
int expected[qy]={};
for(int k=1;k<n;k++)expected[k]=qD?qZ[ref[k]][ref[k-1]].ql:qZ[ref[k-1]][ref[k]].ql;
double predicted=Q+accumulate(expected,expected+n,0);
predicted=max(1.,predicted);
struct Group{zK qB;End qk,qt;};
vector<Zf> history;
history.reserve(2*qx*n);
vector<Group> qH,qd;
const End empty{-1e80,n,-1};
qH.push_back({(zK(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qx*(4*qC+8)) size*=2;
vector<int> QZ(size,-1),qw(size,-1);
vector<zK> keys(size);
qd.reserve(qx*(qC+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zV;
int Qd=0;
if(zT){
q0.reserve(n*qx+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qx*4));
list.reserve(qx*(qC+2));
zV.resize(qx*(qC+2)+1);
}
const double Ze=(qD?-1.:1.)*n*zZ*zp;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zK need[64]={},zl[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zl[max(0,Qc[u]-k)]|=zK(1)<<p;
for(int a:(qD?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qH){
zK z1=full&~g.qB;
zK qu=z1&released;
if(!(g.qB&1)) qu&=1;
for(int d=0;d<qC&&qu;++d){
zK Qk=z1&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qu&=Qk;break;}
}
if(!qu)continue;
const double* a=&q3[g.qk.u*(n+1)];
const double* b=&q3[g.qt.u*(n+1)];
zB crossed;
while (qu){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zK bit=zK(1)<<p;
z1^=bit;
if(qu&bit){
qu^=bit;
if(!(need[p]&~g.qB)){
auto qO=[&](int from){return double((qD?qZ[u][from]:qZ[from][u]).ql-expected[k]);};
auto Q6=[&](End e){
double dg=qO(e.u);
return n*(curvature(predicted,e.error,dg)+dg*(1./predicted-1./qn));
};
double s=g.qk.qA+a[u]+Q6(g.qk),t=g.qt.qA+b[u]+Q6(g.qt);
const End &qq=s>=t?g.qk:g.qt;
double value=max(s,t)-Ze*zQ(crossed,zv[u]);
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,qq.zm,qq.error+qO(qq.u)};
zK zc=(g.qB|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&qd[QZ[h]].qB!=zc) h=(h+1)&(size-1);
if(qw[h]!=k){
qw[h]=k;
keys[h]=zc;
QZ[h]=int(qd.size());
qd.push_back({zc,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qA>e.qk.qA){e.qt=e.qk;e.qk=end;}
else if(end.qA>e.qt.qA) e.qt=end;
}
if(zT) list.push_back({Qd+int(&g-qH.data()),u,QZ[h]});
}
}
crossed=crossed+zv[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qx){
nth_element(qd.begin(),qd.begin()+qx,qd.end(),
[](const Group& a,const Group& b){return a.qk.qA>b.qk.qA;});
if(zT){
zK Qe=(zK(1)<<qC)-1;
for(int i=qx;i<int(qd.size());++i) if(qd[i].qB==Qe){
swap(qd[i],qd[qx-1]);
break;
}
}
qd.resize(qx);
}
if(zT){
int q1=q0.size();
q0.resize(q1+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qw[h]!=k)return{};
zV[QZ[h]]=q1+i;
}
int it=0;
for(int j=Qd;j<q1;++j){
Node& qF=q0[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zc];
if(to<0)continue;
int u=x.u;
zB q6=zv[u];
if(qD) swap(q6.zA,q6.zZ);
q0[to].zA=qF.zA+q6.zA;
qe.push_back({u,to,qF.zA*q6.zZ,0});
}
qF.end=qe.size();
}
Qd=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zm});
e.zm=int(history.size())-1;
};
save(g.qk);
if(g.qt.qA>-1e75) save(g.qt);
}
qH.swap(qd);
}
qG qc;
for(int i=qH[0].qk.zm;i>=0;i=history[i].zm) qc.push_back(history[i].u);
if(!qD) reverse(qc.begin(),qc.end());
qR(qc);
if(zT&&qz()<qb) zg(q0,qe,qb,qD);
return qc;
}
void bandSearch(qG zd,int w,double qb){
if(qz()>=qb||zd.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qy],qK[qy];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qK[j-left]=qB;
}
int nextLayer=q0.size();
qd.clear();
unsigned qu=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qu|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zh zA=q0[id].zA;
unsigned q2=(qB&1)?qu&~qB:qu&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qK[j]&~qB)continue;
int u=zd[left+j],zc=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=q0.size();
q0.push_back({zA+zv[u].zA,INF,0,0});
qd.push_back(zc);
}
qe.push_back({u,lookup[zc],zA*zv[u].zZ,0});
}
q0[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(q0,qe,qb);
}
void remix(const qG& qc,double qb,int Qt){
qG ze[2];
int run=1+zr(6),QR=0;
for(int u:qc){
if(!zr(run)) QR^=1;
ze[QR].push_back(u);
}
Qp(ze[0],ze[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z2;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qG qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qW(qc,back,0));
}
for(int it=0;qa.qi>qj&&qz()<qb;++it){
if(!q8.empty()){
zL work(q8);
work.zY(min(qb,qz()+.08),12);
if(qa.qi>qj) bandSearch(q8,4,qb);
if(qa.qi>qj&&qz()<qb)
Qo(q8,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q8,qb,0);
}
if(qa.qi<=qj)return;
qG qq(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z2[u]:pre[u];
if(!q2.empty()) qq[u]=q2[zr(q2.size())];
}
qG qc=contract(qq,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qG qY=qW(qc,dir,0);
qR(qY);
if(qa.qi<=qj)return;
if(!qY.empty()&&qz()<qb){
zL repair(qY);
repair.zY(min(qb,qz()+.04),8);
}
}
}
}
qG bundles(const qG& Qe,double jitter,bool inverse){
struct Block{
qG qc;
int rel,Qc;
double center;
bitset<qy> in,qT,qd;
};
vector<Block> q9(n);
int zU[qy],Qq[qy];
for(int k=0;k<n;++k){
int u=Qe[k];
zU[u]=u;
Qq[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qT=q5[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(qZ[u][v].ql/max(1.,Q+88000.*(n-1))-qZ[u][v].zt*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qA=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zx=qA-.5*(row+col);
double zG=zx+.27*qA+jitter*(z8()-.5);
zG-=.12*abs(Qq[u]-Qq[v])/n;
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
int hi=min({x.Qc,y.Qc-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qT=pre;x.qd=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qG hint;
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
double denom=1./max(1,Q+qa.qe.ql);
double out[qy]={},in[qy]={};
auto w=[&](int u,int v){
Link z=qZ[u][v];return z.ql*denom-z.zt*rho;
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
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qn=heat/n;
int Qh[qy]={},Zd=0;
qG qH=ans;
double qT=qa.zb();
static float qs[qy][qy];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qy][qy];
vector<pair<int,int>> touched;
auto zz=[&](const qG& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qH[k-1],v=qH[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qs[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,qO=6;
zL QD(ans);
double QB=0;
while(qz()<stop){
double rent=0;
if(QW>1){
qT=QD.value.zb()-QB;
rent=(QW-1)*zp*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zL r=QD;
double z0=QB,Qa=0;
qG branch;
double zS=-1e90;
double zw=qa.zb();
++tries;++qw;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zr(qO);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double q7=qn*(.3+z8())*(1.25-.82*(qz()-begin)/(stop-begin));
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
r.qv=3;
if(QW>1||(!narrow&&zr(8))){
struct Za{
zL r;
int Qk;
double qv;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qA,tax;
};
vector<Za> qS,QC;
qS.reserve(10);QC.reserve(10);
qS.push_back({QD,cut,QB});
double QV=.81+.14*z8();
int Qi=4+zr(4);
static int Qb[qy][qy];
for(int z=0;z<min(Qv,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qo=qT-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qF=qS[j];auto& p=qF.r;
int k=qF.Qk;
Qb[p.at(k-1)][p.at(k)]=qw;
double zd=p.value.zb()-qF.qv;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qw)return;
zh zH=mode==0?0:zQ(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qi+zH>qj)return;
double q=zd+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-zH*zp;
double val=q+QV*loss(u,v)-rent*(p.value.qi+zH-QD.value.qi);
if(val+.3*q7+.006/n<=qo)return;
int deltaGain=qZ[l][y].ql+qZ[m][t].ql+qZ[h][x].ql-qZ[l][x].ql-qZ[m][y].ql-qZ[h][t].ql;
val+=curvature(1./denom,Q+p.value.qe.ql-1./denom,deltaGain);
if(val+.3*q7<=qo)return;
val+=.3*q7*z8();
if(val<=qo)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qA)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qi+zH,p.value.qe+qZ[l][y]+qZ[m][t]+qZ[h][x]-qZ[l][x]-qZ[m][y]-qZ[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qv+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zM==num)num=min(num+1,Qi);
while(zM&&top[zM-1].qA<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qo=top[num-1].qA;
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
if(k)for(int v:outE[p.qI[k-1]]){
add(p.zM[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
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
for(int u:outE[p.qI[k-1]]){
int i=p.zM[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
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
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qA=p.v.zb()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qA>max(zS,qT-.16/n)){zS=qA;branch=row.qI;Qa=p.tax;}
}
if(qa.zb()>zw+1e-12)break;
qS.swap(QC);
}
}else
for(int t=0;t<Qv&&qz()<stop;t++){
zN qk{};
Sol qY;
double high=-1e9,zs=-(t?.62:.48)/n;
int qd=-1;
double zm=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zN QT{};
double bias=.019/n;
auto qN=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qw||ban[y][q]==qw)return;
double zx=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zx+=qs[z][x]-qs[y][u];
else zx+=qs[z][r.qI[b]]+qs[r.qI[c-1]][x]-qs[y][r.qI[b]]-qs[r.qI[c-1]][u];
zB X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zh dc=zQ(X,Y+Z)+zQ(Y,Z);
zh qi=r.value.qi+dc;
if(qi>r.Qj)return;
double ql=zx-zp*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(ql<=zs)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qw)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qI[b]]==qw||ban[r.qI[c-1]][x]==qw)return;
check(z,r.qI[b],a+d-c);check(r.qI[c-1],x,a+d-b);
}
double qm=ql+min(floorGap,weak)*credit+q7*z8();
Sol v;
if(qm+bias<high||qm<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qm>zm){
third=qt;qt=zm;zm=qm;QT=m;ins=v;send=carry;
}else if(qm>qt){third=qt;qt=qm;}
else third=qm;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zd)return;
Qh[i]=Zd;zm=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qN({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qN({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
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
if(zm>-1e8){
double merit=zm+min(bias,.23*(zm-qt+(close?0:zm-third)));
if(merit>high){
high=merit;qk=QT;qY=ins;qd=send;
zs=max(zs,high-bias-floorGap*credit-q7);
}
}
};
++Zd;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qw;
auto [a,b,c,d]=qk;
auto qv=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z0-=qv(a)+qv(b)+qv(d)+(b==c?0:qv(c));
r.apply(qk,qY);
z0+=qv(a)+qv(a+d-c)+qv(d)+(b==c?0:qv(a+d-b));
if(qa.zb()>zw+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.zb()-z0>zS&&r.value.zb()-z0>qT-.175/n){
zS=r.value.zb()-z0;Qa=z0;branch=r.qI;
}
if(r.value.zb()<zw-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zC(ans,r.qI,zr(2),stop);
bool win=qa.zb()>zw+1e-12;
if(win){zW=0;qO=max(6,qO-2);}
else if(++zW%84==0)qO=min(19,qO+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qT?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qH=ans;QD=zL(ans);QB=zz(ans);qT=qa.zb()-QB;
}else if(zS+Qa>zw-.86/n&&zS>qT+drift*log(z8())){
qH=move(branch);qT=zS;QB=Qa;QD=zL(qH);
}
if(zW&&zW%21==0){
for(int z=0;z<1+qO/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qH[j-1],v=qH[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QB=zz(qH);qT=QD.value.zb()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qz()+.75,zI*.35));
if(!qh) QA(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zo))qf=min(qf,qz()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qz()>=qf)return;
QQ();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zo){
for(int t=0;t<3&&!Qm&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.ql);
qR(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.ql==denom)break;
}
}
}
if(Qm)return;
zL Zc(ans);
Zc.zY(min(qf,qz()+.14),16);
if(zo&&qh) zJ(min(qf,qz()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zS=!qh&&z3<75*n;
qG Qg=q8;
if(!qh&&z5.qi<qj-qj/200){
for(int q6=0;q6<4&&qz()<qf*.13;++q6){
qG qc=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qc).qi>qj)continue;
zL zu(qc);
qR(qc);
zu.zY(min(qf,qz()+.023),5);
zC(ans,zu.qI,q6%2,min(qf,qz()+.012));
}
}
double QX=qa.zb();
int zW=0;
for(int qp=0;qz()<qf;++qp){
if(qa.zb()>QX+1e-8){QX=qa.zb();zW=0;}
else ++zW;
if(zW>=5&&qz()>.94&&(n<=68||z3<=9*n))break;
bool qX=!zo&&z5.qi>=qj-qj/200;
if(zS&&!qX&&qz()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qi=min(qp%3==0?620:470,148000/n);
qG zu=Qo(ans,w,Qi,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zu).qi<=qj){
zL tune(zu);
tune.zY(min(qf,qz()+.03),5);
}
}
if(!qh&&qz()<qf){
int w=qX?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qX?.25:.12)));
}
if(qX&&!qh&&qz()<qf){
int qC=qp%3==0?14:qp%3==1?21:10;
int qx=min(520,106000/n);
Qo(qp%3==0?q8:ans,qC,qx,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qp&&!qh){
double qb=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qX?10:2);
}
if(zo&&qh&&qp) zJ(min(qf,qz()+.15));
qG old=ans;
qG qc=ans;
if(qp%4==2&&(qX||qh||qp>4)){
qG qt=(!qX&&!qh)?
bundles(q8,.1,zr(2)):qW(q8,zr(2),.6+z8()*2.);
Sol v=eval(qt);
if(v.qi<=qj){
qR(qt);
qc=move(qt);
} else if(qX) qc=q8;
}
if(qp&&qh&&qp%3==1){
qG qt=matching(max(1,Q+qa.qe.ql),zo?0.:5.,.02*z8(),min(qf,qz()+.12));
if(eval(qt).qi<=qj){
qR(qt);
qc=move(qt);
}
}
zL work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qh) slice*=.45;
if(zS&&!qX) slice*=.68;
double reserve=qh?0.:.10;
Zb(work,min(qf-reserve,qz()+slice),qp);
if(!qh&&qz()<qf){
double qb=min(qf,qz()+.050);
zC(ans,work.qI,qp&1,qb);
zC(ans,Qg,!(qp&1),qb);
zC(ans,old,qp&1,qb);
Qg=work.qI;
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
if(!Qm&&!settled()&&qa.qi<=qj)Zg(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
