#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qt = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto QU = Clock::now();
double zK = 4.30;
double qv(){ return chrono::duration<double>(Clock::now()-QU).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zq(int count){ return (uint64_t(rng())*count)>>32; }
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
zh qU(bool QP=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zh value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qd();
}
if(!QP)return value;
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
int qn=0,zp=0;
Link operator+(Link b) const{ return{qn+b.qn,zp+b.zp}; }
Link operator-(Link b) const{ return{qn-b.qn,zp-b.zp}; }
};
struct zx{
zh zD=0,z1=0;
zx operator+(zx b) const{ return{zD+b.zD,z1+b.z1}; }
zx operator-(zx b) const{ return{zD-b.zD,z1-b.z1}; }
};
zh zN(zx a,zx b){ return b.zD*a.z1-a.zD*b.z1; }
int n,Q,Lo[qt],Hi[qt];
zh qk,zi;
double zm;
zx zw[qt];
Link zo[qt][qt];
qC pre[qt],zW[qt],topo;
bitset<qt> q3[qt],succs[qt];
bool qg=true,ze=true;
struct Sol{
zh qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qn))) - qi*zm - qe.zp*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qk||qu.qi>qk)return qi<qu.qi;
return za()>qu.za()+1e-13;
}
};
Sol qa,z5;
qC ans,q6;
bool readProblem(){
n=zr.qU();
if(n<1||n>=qt)return false;
zh Q8=zr.qU();
qk=zr.qU();
zm=1./qk;
for(int i=0;i<n;++i){
Q+=zr.qU(true);
zw[i]={zr.qU(),zr.qU()};
zi+=Q8*zw[i].z1+zr.qU()*zw[i].zD;
if(zN(zw[i],zw[0])) ze=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].qn=zr.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].zp=zr.qU(true);
int m=zr.qU();
qg=(m==0);
while (m--){
int u=zr.qU()-1,v=zr.qU()-1;
zW[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qU()-1;
Hi[u]=zr.qU()-1;
qg &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:zW[u]){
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
Sol eval(const qC& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
zh context=0;
bitset<qt> Qj;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qi+=context*zw[u].z1;
context+=zw[u].zD;
value.qe=value.qe+zo[q8][u];
q8=u;
}
return value;
}
void qR(const qC& qc){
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
vector<int> qI(n),qw(n),q5(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q5[qA]=q5[qA&(qA-1)]+zw[__builtin_ctz(qA)].zD;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qw[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q5[qA]*zw[u].z1);
}
}
qC zB;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qd]+q5[qA]*zw[u].z1){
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
if((++calls&4095)==0&&qv()>zK*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qR(zB);
return;
}
for(int s=qw[zB.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zh qi=cur.qi+q5[z4]*zw[u].z1;
if(qI[u]&~z4||qi+tail[qd]>qk)continue;
zB.push_back(u);
visit(visit,qd,{qi,cur.qe+zo[qT][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qC qW(const qC& hint,bool qh,double focus){
vector<int> Qc(n),rel(n),QG(n),qP(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qc[u]=qh?n-1-Lo[u]:Hi[u];
++QG[Qc[u]];
qP[u]=(qh?zW[u]:pre[u]).size();
}
for(int i=0,zC=0;i<n;++i){
zC+=QG[i];
QG[i]=i+1-zC;
}
qC result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qj=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qc[u]>bound)continue;
Link zR=qh?zo[u][q8]:zo[q8][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qn/qm-rho*zR.zp)+.04*z8());
if(bid>qj){qj=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qh?pre[pick]:zW[pick])) --qP[v];
for(int j=i+1;j<Qc[pick];++j) --QG[j];
result.push_back(pick);
q8=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qC cover(bool qh=false){
qC qs(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qh?pre[u]:zW[u])) if(Qb[v]!=qy){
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
qC contract(qC qs,bool qh,bool& unique){
vector<zx> size(zw,zw+n);
vector<qC> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qC qV;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zh zA=u<0?0:zN(size[u],size[v]);
if(u<0||(qh?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qV:q7[qs[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qh) reverse(qV.begin(),qV.end());
return qV;
}
void Qq(const qC& a,const qC& b,double zl,int Qv){
if(a.empty()||b.empty()||qv()>=zl)return;
const qC* zf[2]={&a,&b};
int QW[qt],where[qt],qI[qt]={};
int count[2]={int(a.size()),int(b.size())};
zh zD[2][qt]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zf[s])[j];
QW[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zw[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QW[u]!=QW[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zC=(count[0]+1)*stride;
struct Step{ zh qH; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zC);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zF=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zf[s])[index],to=at+(s?1:stride);
if(zF<Lo[u]||zF>Hi[u]||qI[u]>zF-index||grid[to].low==INF)continue;
zh qr=zw[u].z1*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qw=qk-zi-grid[0].low;
qC qc;
for(int at=0;at!=zC-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qw<0)return;
vector<array<double,2>> value(zC);
double zJ=1,low=1,high=0;
for(int it=0;it<Qv&&qv()<zl;++it){
double qm=max(1,Q+qa.qe.qn);
auto zR=[&](int u,int v){ return zo[u][v].qn/qm-zo[u][v].zp*rho; };
for(int at=zC-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qP ? -1e100:0.;
for(int h=0;h<zb.qP;++h)
future=max(future,zR(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qH*zm;
}
}
int q8=n;
zh qL=Qw;
qc.clear();
bool constrained=false;
for(int at=0;at!=zC-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zR(q8,cell.move[1].u)>value[at][0]+zR(q8,cell.move[0].u);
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
qR(qc);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qe.qn==qm)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zn,const qC& qd){
int a[3][qt],l[3]={},id[qt],at[qt],need[qt][3]={};
zh sum[3][qt]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z1=1;
for(int pass=0;pass<9&&qv()<zK*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qv()>zK*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zh t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qj=dp[z%M][i];qj=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zo[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qn/qm-e.zp*rho;
if(d>qj){qj=d;from[z][i]=j;}
}
qj-=(t-zw[u].zD)*zw[u].z1*zm*z1;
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
Sol r=eval(q);qR(q);
if(r.qi>qk){z1*=10;continue;}
if(z1>1)return false;
if(qm==Q+r.qe.qn)return true;
qm=max(1,Q+r.qe.qn);
}
return false;
}
double qJ[2][qt],Q1=1;
bool pr;
template<class F>void QB(F c,double Qy,int Qv,double q8){
double Q3[2][qt]={};
for(int h=0;h<Qv&&qv()<q8;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qj[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q3[1-a][j];
if(q<=qj[9])continue;
int k=9;
while(k&&q>qj[k-1])qj[k]=qj[k-1],k--;
qj[k]=q;
}
double v=qj[9];
for(int k=8;k>=0;k--)v+=(qj[k]-v)*Qy;
Q3[a][i]+=(v-Q3[a][i])*.76;
}
}
memcpy(qJ,Q3,sizeof Q3);
}
void braid(qC zn,const qC& qd,int qz,double z1,double qb,bool rev,double Q6){
int m=zn.size();
if(m<2||m>96||qv()>=qb)return;
int nx[qt],id[qt],Qc[qt],Qo[qt],Qu[qt]={};
qC zf[96];
zx suf[qt];
for(int i=0;i<m;i++){
auto& l=zf[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zx a=zw[u];if(rev)swap(a.z1,a.zD);
suf[u]=suf[q8]+a;Qu[u]=Qu[q8]+1;q8=u;
}
}
static zh D[qt][qt],qH[qt][qt];
static double link[qt][qt];
double qm=max(1,Q+max(qa.qe.qn,60000*(n-1)));
zh zd=zi;
for(int i=0;i<m;i++)for(int u:zf[i]){
zd+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].z1;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qo[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].z1;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zd+=D[zf[i][0]][zf[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zo[v][u]:zo[u][v];
link[u][v]=e.qn/qm-e.zp*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qo[i]+1>Qc[j]||Qo[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qt][qt],Z[qt][qt],P[qt][qt];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zm*n*z1;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||Qo[p]+1>Qc[q]||Qo[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,q8;zh qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Zd{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.QA[i]=zf[i][0];
vector<State> qS(1,first),zS;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Zd> buf;buf.reserve(m*qz);
uint64_t QQ[qt],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QQ[i]=zv;}
double Zh=z1*zm;
double bias[qt];
for(int u=0;u<n;u++)bias[u]=log(Qu[u])*Q6/n;
for(int k=0;k<n;k++){
if(qv()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.QA;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qh!=-1||Qc[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?zW[u]:pre[u]))if(Qu[a[id[v]]]>=Qu[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qk?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qr+c<=qk?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zh+bias[u]-hold,q.qT,u,q.qr+c};
uint64_t key=p.key^QQ[u];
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
t=qS[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->q8});e->qT=hist.size()-1;
}
}
qS.swap(zS);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qC qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QK(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qW(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qk;
if(smallProblem())return true;
qC qs=cover();
qC qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qs[u]<0) zn.push_back(u);
else qd[qs[u]]=u;
}
if(zn.size()==1)return qa.qi<=qk;
if(zn.size()==3&&weave(zn,qd))return true;
int zO=0;
for(int u=0;u<n;u++)zO+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&zO>60*n){
int m=zn.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qv()<1.6;z++){
braid(zn,qd,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qC zf[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) zf[s].push_back(u);
Qq(zf[0],zf[1],min(zK*.65,qv()+.25),22);
}
if(ze)return false;
qC z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qv()<zK*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?zW[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qC qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qk&&unique)return true;
if(v.qi>qk){
qR(qW(qc,back,0));
qR(qW(qc,!back,0));
}
if(qa.qi<=qk&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zN(zw[x],zw[y])>0;});
qR(qW(ql,false,0));
qR(qW(ql,true,0));
return false;
}
bool Qn=false;
qC matching(double qm,double z1,double noise,double qb,const vector<qC>& pieces={}){
const bool q2=!pieces.empty();
int m=q2?int(pieces.size()):n+1;
auto expand=[&](const qC& qd){
qC qc;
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
Link e=zo[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zp-e.qn/qm;
continue;
}
double w=rho*zo[u][v].zp-zo[u][v].qn/qm;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z1*max(0LL,-zN(zw[u],zw[v]))*zm;
}
qr(u,v)=w+noise*z8()/n;
}
vector<int> zV(m,-1),qd(m,-1),qT(m);
vector<double> zj(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zu=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zH=-1;
double QM=0;
while (u!=-1){
double zd=u==QI?0:QM-qr(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qT[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zV[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zu+1e-12)return false;
QM=qD[v];
done[v]=1;
zH=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qD[j]-QM;
while (zH>=0){
u=qT[zH];
zV[zH]=u;
swap(qd[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qv()>=qb)return{};
if(!augment(row))return{};
}
if(ze&&z1==0&&noise==0&&qm==Q+qa.qe.qn){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zo[qc[i-1]][qc[i]];
internal+=rho*e.zp-e.qn/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Zc=[&](auto&& dfs,int Qx)->void{
if(qv()>=qb||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q5=log(qm)-1.+Q/qm-sum-z5.qi*zm;
if(Q5<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qt> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> Qz;
for(int u=i;!Qj[u];u=qd[u]){
Qj.set(u);
++size;
if(!locked[qd[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q5);
qR(expand(qd));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zj;
int QP=0;
for(int u:cycle){
if(qv()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zu=qr(u,v)-zj[v]+Q5-qa.za();
if(augment(u,zu)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zj=oldPotential;
locked[v]=1;
++QP;
}
for(int k=0;k<QP;++k) locked[qd[cycle[k]]]=0;
};
Zc(Zc,0);
if(complete&&!q2&&leafBound<=qa.za()+1e-11)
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
priority_queue<Join> Q7;
auto qO=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q7.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qv()>=qb||Q7.empty())return{};
auto [loss,u,v,x,y]=Q7.top();
Q7.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zL(double qb){
if(n<12)return;
vector<double> z7(n);
qC cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qv()<qb;++iter){
double qm=max(1,Q+qa.qe.qn);
int size=min(n-1,25+zq(min(n,120)));
int center=zq(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zo[u][v].qn/qm-rho*zo[u][v].zp);};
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
bitset<qt> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qC> QS(1);
for(int i=0;i<n;++i){
if(split[i]) QS.emplace_back();
QS.back().push_back(ans[i]);
}
QS.push_back({n});
qR(matching(qm,0.,0.,min(qb,qv()+.014),QS));
}
}
struct Node{
zh zD,zZ;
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
return qa.qi<=qk&&upperLog<=qa.za()+1e-11;
}
void zg(vector<Node>& qZ,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QO=[&](const qC& zB,zh=INF){
if(qM) qR(qC(zB.rbegin(),zB.rend()));
else qR(zB);
};
int end=qZ.size()-1;
qZ[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qE=qZ[i];
int qR=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(qZ[x.to].zZ==INF)continue;
x.qH+=qZ[x.to].zZ;
qE.zZ=min(qE.zZ,x.qH);
qe[qR++]=x;
}
qE.end=qR;
for(int j=qE.begin;j<qE.end;++j) qe[j].qH-=qE.zZ;
}
if(qZ[0].zZ>=INF)return;
const zh zP=qk-zi-qZ[0].zZ;
qC qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qZ[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QO(qc,qk-zP);
if(zP<0)return;
vector<zh> QH(qZ.size(),INF);
QH[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qE=qZ[i];
int begin=qE.begin;
qE.begin=z4;
if(QH[i]<=zP) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zh qr=QH[i]+x.qH;
if(qr>zP)continue;
QH[x.to]=min(QH[x.to],qr);
qe[z4++]=x;
}
qE.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qn);
auto zG=[&](int u,int v){
if(qM) swap(u,v);
return zo[u][v].qn/qm-rho*zo[u][v].zp;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qv()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qv()>=qb)return;
const auto& qE=qZ[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=qZ[x.to];
double qj=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qj=max(qj,qe[p].value+zG(x.u,qe[p].u));
x.value=qj-lambda*zm*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zQ=0;
double qn=0;
for(int i=0;i!=end;){
const Node& qE=qZ[i];
int Qm=qE.begin;
double qj=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zG(prevJob,qe[p].u);
if(d>qj){qj=d;Qm=p;}
}
const auto& x=qe[Qm];
zQ+=x.qH;
qn+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=zP;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qE=qZ[i];
int Qm=-1;
double qj=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zG(q8,qe[p].u);
if(d>qj&&qe[p].qH<=left){
qj=d;
Qm=p;
}
}
auto& x=qe[Qm];
qc.push_back(x.u);
left-=x.qH;
q8=x.u;
i=x.to;
}
QO(qc,qk-left);
if(full){
double bound=log(qm)-1.+Q/qm+qn
+zm*(double(zP)-qk-lambda*zQ+(lambda-1)*zP);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=zP&&(lambda==1||zQ==zP) &&
qm!=max(1,Q+qa.qe.qn)&&pass<4){
qm=max(1,Q+qa.qe.qn);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>zP){
lo=lambda; lowGain=qn; lowCost=zQ;
} else{
hi=lambda; highGain=qn; highCost=zQ;
if(lambda==1||zQ==zP)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qv()>=qb||zP==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qk-zP)*zm;
double zH=qa.za()-q0;
struct Label{ double zG; zh money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qT,zh cash,double qK)->void{
if((++calls&2047)==0&&(qv()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qK>zH+1e-12){
QO(qc);
zH=qa.za()-q0;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qZ[qE].begin;p<qZ[qE].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zG(qT,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zm<=zH+1e-12)continue;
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
zh rest=cash-x.qH;
double zI=qK+zG(qT,x.u)-x.qH*zm;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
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
explore(explore,0,n,zP,0.);
}
void QC(double qb){
using Set=bitset<qt>;
if(qg&&n>16)return;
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
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qt];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qS(1),zS;
vector<Node> qZ(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qC qL;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QX=qZ.size();
for(const auto& p:qS){
if((zd&255)==0&&(qv()>qb||qe.size()>680000||qZ.size()>240000))return;
qZ[zd].begin=int(qe.size());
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
while (qy[h]==k&&zS[table[h]].z4!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zS.size()>=25000)return;
qy[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
qZ.push_back({qZ[zd].zD+zw[u].zD,INF,0,0});
}
qe.push_back({u,QX+table[h],qZ[zd].zD*zw[u].z1,0});
}
qZ[zd].end=int(qe.size());
++zd;
}
if(zS.empty())return;
qS.swap(zS);
}
if(qv()<qb&&qS.size()==1) zg(qZ,qe,qb,false,true);
}
struct zt{
int QU,Q9,QN,end;
};
struct zy{
qC qG;
int zF[qt];
zx qY[qt];
Sol value;
double qx=0;
zh zP;
explicit zy(qC zB):qG(move(zB)),value(eval(qG)),zP(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zF[u]=k;
qY[k+1]=qY[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Zb(zt m) const{
if(qg)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:zW[u]) if(zF[v]>=b&&zF[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zF[v]>=b&&zF[v]<c)return false;
}
int QT=(d-c)-(b-a);
if(QT>0){
for(int k=b;k<c;++k) if(k+QT>Hi[qG[k]])return false;
} else if(QT<0){
for(int k=b;k<c;++k) if(k+QT<Lo[qG[k]])return false;
}
return true;
}
double test(zt m,double qo,Sol& qN,bool QL=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qg&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qo;
zh Qg=0;
if(!ze){
zx left=qY[b]-qY[a],middle=qY[c]-qY[b],right=qY[d]-qY[c];
Qg=zN(left,middle+right)+zN(middle,right);
}
zh qi=value.qi+Qg;
if(qi>zP)return qo;
int QA=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zA=zo[QA][u]+zo[y][tail]-zo[QA][x]-zo[v][tail];
if(b==c) zA=zA+zo[v][x]-zo[y][u];
else{
int f=qG[b],l=qG[c-1];
zA=zA+zo[v][f]+zo[l][x]-zo[y][f]-zo[l][u];
}
double charge=Qg*zm+rho*zA.zp;
if(qi>qk||value.qi>qk)
charge+=qx*zm*(max(0LL,qi-qk)-max(0LL,value.qi-qk));
int zd=Q+value.qe.qn;
double gainChange=0;
if(zA.qn){
if(zd>0&&zd+zA.qn>0){
double r=double(zA.qn)/zd;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zA.qn>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QL&&!Zb(m)))return qo;
qN={qi,value.qe+zA};
return deltaScore;
}
void apply(zt m,Sol qN){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qN;
if(value.beats(qa)||value.qi<z5.qi) qR(qG);
}
void z0(double qb,int sweeps){
zP=max(qk,value.qi);
qx=value.qi>qk?1e9:0;
qC anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qv()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zq(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qv()>=qb)return;
double qo=1e-13;
Sol qN;
zt qj{};
auto consider=[&](zt m){
Sol zI;
double d=test(m,qo,zI);
if(d>qo){
qo=d;
qj=m;
qN=zI;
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
if(qj.end){
apply(qj,qN);
zP=max(qk,value.qi);
}
}
}
}
};
vector<int> outE[qt],inE[qt];
void QV(){
int zO=0;for(int i=0;i<n;i++)zO+=Hi[i]-Lo[i];
pr=zO>=70*n&&n>50&&qv()<1.14;
if(pr&&!ze&&qk>=z5.qi&&qk-z5.qi<=qk/82)
Q1=clamp(.047*qk/(qk-z5.qi+.001*qk),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qk)qm=max(qm*.8,double(Q+qa.qe.qn));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zN(zw[i],zw[j])>0;});
int loc[qt];
zx cum[qt];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qt][qt];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zo[i][j].zp-zo[i][j].qn/qm;
if(!ze){
zx p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zN(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zN(zw[s[a]],cum[l]-cum[a+1])+zN(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zN(zw[j],zw[i]);
z+=d*zm*.95*Q1;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},ze?.34:.64,15,qv()+.062);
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
zt propose(const zy& qc){
int i=zq(n),j=0;
unsigned kind=zq(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zq(wanted.size()),zq(wanted.size()));
j=qc.zF[wanted[z7]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zq(kind>=6?min(33,n):7);
if(zq(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zq(n);
else{
int qB=min(n,kind<11?13:49);
j=i+zq(2*qB+1)-qB;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int zO=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zq(min(zO/2,8));
int right=zq(2)?left:1+zq(min(zO-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zq(min(zO-1,12));
int k=zq(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QY(zy& r,double temp){
int i=zq(n);
int len=1;
if(zq(3)) len+=zq(min(n-i,zq(3)?4:14));
int e=i+len;
const qC& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zF[p]<i) lo=max(lo,r.zF[p]+1);
for(int s:zW[u]) if(r.zF[s]>=e) hi=min(hi,r.zF[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qn);
auto zR=[&](int a,int b){
return zo[a][b].qn*slope-zo[a][b].zp*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zx load=r.qY[e]-r.qY[i];
double q9[qt];
zh spare=r.zP-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qj=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qr=zN(r.qY[i]-r.qY[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zm:-1e80;
qj=max(qj,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qr=zN(load,r.qY[j+len]-r.qY[e]);
q9[j]=qr<=spare?insert(u,r.at(j+len))-qr*zm:-1e80;
qj=max(qj,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qj) sum+=exp((q9[j]-qj)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z8()*sum)-q9;
if(j==i||j>hi)return;
zt m=j<i?zt{j,i,i,e}:zt{i,e,e,j+len};
Sol qN;
if(r.test(m,-1e50,qN,true)>-1e50) r.apply(m,qN);
}
void zE(qC a,qC b,bool qh,double qb){
if(a==b||qv()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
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
if((k&15)==0&&qv()>=qb)return;
int q0=qZ.size();
qd.clear();
for(auto Za:qS){
int x=Za.x,y=Za.y;
qZ[at].begin=int(qe.size());
auto extend=[&](int u){
int zF=qh?n-1-k:k;
if(zF<Lo[u]||zF>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zx q4=zw[u];
if(qh) swap(q4.zD,q4.z1);
if(index[i]<q0){
index[i]=int(qZ.size());
qZ.push_back({qZ[at].zD+q4.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qZ[at].zD*q4.z1,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qZ[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zg(qZ,qe,qb,qh);
}
void bridge(zy& r,double temp){
int k=zq(n),u=r.qG[k];
bool qh=zq(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zq(adj.size()),zq(adj.size()))],j=r.zF[v];
if(qh) swap(k,j);
if(j==k+1)return;
zt qj{};
Sol pick;
double zK=temp*log(z8());
auto qO=[&](zt m){
Sol val;
double d=r.test(m,zK,val);
if(d>zK){zK=d;qj=m;pick=val;}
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
if(qj.end) r.apply(qj,pick);
}
void Ze(zy& qV,double qb,int qp){
double begin=qv();
if(qb<=begin)return;
bool qX=!ze&&z5.qi>=qk-qk/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(ze&&qg) heat*=.48;
if(!ze&&qg&&!qp) heat=.094/n;
if(!qX&&!ze&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qV.qG;
qV.zP=qX&&qp%3!=0?qk+qk/500:qk;
for(;;){
double t=(qv()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qX||ze?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qg&&!qX){
qC qa=ans;
zE(qa,qV.qG,qp&1,min(qb,qv()+.006));
zE(checkpoint,qV.qG,!(qp&1),min(qb,qv()+.006));
checkpoint=qV.qG;
nextJoin+=.16;
}
qV.qx=5+200*t*t*t;
if(t>.83&&qV.value.qi>qk) qV=zy(ans);
if(t>.83) qV.zP=qk;
if(!qX&&!ze){
for(int k=0;k<100;++k) bridge(qV,temp*.87);
int moves=qg?10:52;
for(int k=0;k<moves;++k) QY(qV,temp*.92);
}
for(int q4=0,zC=qX||ze?1024:448;q4<zC;++q4){
zt move=propose(qV);
if(!move.end)continue;
Sol qN;
double zu=temp*log(z8());
if(qV.test(move,zu,qN)>zu) qV.apply(move,qN);
}
}
}
qC Qp(qC ref,int qB,int qz,bool qM,double z1,
double bias,double qb,bool zU=false){
using zM=uint64_t;
if(qv()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qt],rel[qt],Qc[qt];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qM?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qB,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qn);
auto worth=[&](int u,int v){
const Link& e=qM?zo[v][u]:zo[u][v];
return n*(e.qn/qm-rho*e.zp);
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
struct Zi{int u,zc;};
struct End{double qK;int u,zc;};
struct Group{zM qA;End qj,qu;};
vector<Zi> history;
history.reserve(2*qz*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zM(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qB+8)) size*=2;
vector<int> Q4(size,-1),qy(size,-1);
vector<zM> keys(size);
qd.reserve(qz*(qB+2));
vector<Node> qZ;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zX;
int Qd=0;
if(zU){
qZ.reserve(n*qz+1);
qZ.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qB+2));
zX.resize(qz*(qB+2)+1);
}
const double Zh=(qM?-1.:1.)*n*z1*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qv()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zM need[64]={},zl[64]={},released=0;
zM full=(zM(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zM(1)<<p;
zl[max(0,Qc[u]-k)]|=zM(1)<<p;
for(int a:(qM?zW[u]:pre[u]))
if(loc[a]>=left) need[p]|=zM(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zM z3=full&~g.qA;
zM qw=z3&released;
if(!(g.qA&1)) qw&=1;
for(int d=0;d<qB&&qw;++d){
zM Ql=z3&zl[d];
if(__builtin_popcountll(Ql)>=d+1){qw&=Ql;break;}
}
if(!qw)continue;
const double* a=&q2[g.qj.u*(n+1)];
const double* b=&q2[g.qu.u*(n+1)];
zx crossed;
while (qw){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zM bit=zM(1)<<p;
z3^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qA)){
double s=g.qj.qK+a[u],t=g.qu.qK+b[u];
double value=max(s,t)-Zh*zN(crossed,zw[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qj.zc:g.qu.zc};
zM zb=(g.qA|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[Q4[h]].qA!=zb) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zb;
Q4[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[Q4[h]];
if(end.qK>e.qj.qK){e.qu=e.qj;e.qj=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zU) list.push_back({Qd+int(&g-qF.data()),u,Q4[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.qj.qK>b.qj.qK;});
if(zU){
zM Qf=(zM(1)<<qB)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qA==Qf){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zU){
int q0=qZ.size();
qZ.resize(q0+qd.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qd.size());++i){
zM key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zX[Q4[h]]=q0+i;
}
int it=0;
for(int j=Qd;j<q0;++j){
Node& qE=qZ[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.zb];
if(to<0)continue;
int u=x.u;
zx q4=zw[u];
if(qM) swap(q4.zD,q4.z1);
qZ[to].zD=qE.zD+q4.zD;
qe.push_back({u,to,qE.zD*q4.z1,0});
}
qE.end=qe.size();
}
Qd=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qj);
if(g.qu.qK>-1e75) save(g.qu);
}
qF.swap(qd);
}
qC qc;
for(int i=qF[0].qj.zc;i>=0;i=history[i].zc) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qR(qc);
if(zU&&qv()<qb) zg(qZ,qe,qb,qM);
return qc;
}
void bandSearch(qC zd,int w,double qb){
if(qv()>=qb||zd.empty())return;
vector<Node> qZ;
vector<Edge> qe;
qZ.reserve(65536);
qe.reserve(230000);
qZ.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qt],qI[qt];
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
int nextLayer=qZ.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
qZ[id].begin=qe.size();
zh zD=qZ[id].zD;
unsigned q1=(qA&1)?qw&~qA:qw&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qI[j]&~qA)continue;
int u=zd[left+j],zb=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=qZ.size();
qZ.push_back({zD+zw[u].zD,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zD*zw[u].z1,0});
}
qZ[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(qZ,qe,qb);
}
void remix(const qC& qc,double qb,int Qv){
qC zf[2];
int run=1+zq(6),QW=0;
for(int u:qc){
if(!zq(run)) QW^=1;
zf[QW].push_back(u);
}
Qq(zf[0],zf[1],qb,Qv);
}
void rescue(double qb){
for(int k=0;k<90&&qv()<qb&&qa.qi>qk;++k){
bool back=k%2,unique;
auto& qZ=back?pre:zW;
for(int u:topo){
auto& qe=qZ[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zq(i+1)]);
}
qC qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qk) qR(qW(qc,back,0));
}
for(int it=0;qa.qi>qk&&qv()<qb;++it){
if(!q6.empty()){
zy work(q6);
work.z0(min(qb,qv()+.08),12);
if(qa.qi>qk) bandSearch(q6,4,qb);
if(qa.qi>qk&&qv()<qb)
Qp(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qv()+.25),true);
if(qa.qi<=qk)return;
for(int t=0;t<4&&qv()<qb;++t) remix(q6,qb,0);
}
if(qa.qi<=qk)return;
qC qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?zW[u]:pre[u];
if(!q1.empty()) qs[u]=q1[zq(q1.size())];
}
qC qc=contract(qs,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qC qN=qW(qc,dir,0);
qR(qN);
if(qa.qi<=qk)return;
if(!qN.empty()&&qv()<qb){
zy repair(qN);
repair.z0(min(qb,qv()+.04),8);
}
}
}
}
qC bundles(const qC& Qf,double jitter,bool inverse){
struct Block{
qC qc;
int rel,Qc;
double center;
bitset<qt> in,qT,qd;
};
vector<Block> q7(n);
int zV[qt],Qr[qt];
for(int k=0;k<n;++k){
int u=Qf[k];
zV[u]=u;
Qr[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qT=q3[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zo[u][v].qn/max(1.,Q+88000.*(n-1))-zo[u][v].zp*rho);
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
double zJ=zA+.27*qK+jitter*(z8()-.5);
zJ-=.12*abs(Qr[u]-Qr[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto zW=(x.qd|y.qd)&~all;
if((pre&zW).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(zW.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qT=pre;x.qd=zW;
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
qC hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qW(hint,inverse,0);
}
void Zj(double stop,double heat){
if(n<6||qv()>=stop)return;
double begin=qv();
int tries=0;
static int ban[qt][qt];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qn);
double out[qt]={},in[qt]={};
auto w=[&](int u,int v){
Link z=zo[u][v];return z.qn*denom-z.zp*rho;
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
int zO=0; for(int i=0;i<n;i++)zO+=Hi[i]-Lo[i];
bool narrow=zO<n*100;
double qm=heat/n;
int Qj[qt]={},Zg=0;
qC qF=ans;
double qT=qa.za();
static float qr[qt][qt];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qt][qt];
vector<pair<int,int>> touched;
auto zC=[&](const qC& a){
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
int zY=0,q5=6;
zy QF(ans);
double QD=0;
while(qv()<stop){
double rent=0;
if(Q1>1){
qT=QF.value.za()-QD;
rent=(Q1-1)*zm*clamp(6.2*(stop-qv())/(stop-begin)-.54,0.,1.);
}
zy r=QF;
double z2=QD,Qa=0;
qC branch;
double zT=-1e90;
double zz=qa.za();
++tries;++qy;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zq(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zq(2);
double zs=qm*(.3+z8())*(1.25-.82*(qv()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zq(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zF[list[zq(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zq(n+1-l);
if(zq(2))cut+=l;
}
for(int z=op==1?2+zq(14):0;z>0;--z){
int k=1+zq(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.zP=qk+qk/800;
r.qx=3;
if(Q1>1||(!narrow&&zq(8))){
struct Zd{
zy r;
int Ql;
double qx;
};
struct Pick{
zt m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Zd> qS,QE;
qS.reserve(10);QE.reserve(10);
qS.push_back({QF,cut,QD});
double QZ=.81+.14*z8();
int Qk=4+zq(4);
static int Qb[qt][qt];
for(int z=0;z<min(Qx,17)&&qv()<stop;z++){
Pick top[10];int num=0;
double qo=qT-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qE=qS[j];auto& p=qE.r;
int k=qE.Ql;
Qb[p.at(k-1)][p.at(k)]=qy;
double zd=p.value.za()-qE.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qy)return;
zh Qg=mode==0?0:zN(p.qY[b]-p.qY[a],p.qY[d]-p.qY[b]);
if(mode&&p.value.qi+Qg>qk)return;
double q=zd+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qg*zm;
double val=q+QZ*loss(u,v)-rent*(p.value.qi+Qg-QF.value.qi);
if(val+.3*zs<=qo)return;
val+=.3*zs*z8();
if(val<=qo)return;
int zF=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zF=r;break;}
if(zF<num&&val<=top[zF].qK)return;
zt mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Zb(mv))return;
tsol={p.value.qi+Qg,p.value.qe+zo[l][y]+zo[m][t]+zo[h][x]-zo[l][x]-zo[m][y]-zo[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qx+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zF==num)num=min(num+1,Qk);
while(zF&&top[zF-1].qK<val){top[zF]=top[zF-1];zF--;}
top[zF]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qo=top[num-1].qK;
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
add(p.zF[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
add(1+p.zF[v],false);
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
int i=p.zF[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
int i=p.zF[u]+1;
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
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qK=p.v.za()-p.tax-rent*(p.v.qi-QF.value.qi);
if(qK>max(zT,qT-.16/n)){zT=qK;branch=row.qG;Qa=p.tax;}
}
if(qa.za()>zz+1e-12)break;
qS.swap(QE);
}
}else
for(int t=0;t<Qx&&qv()<stop;t++){
zt qj{};
Sol qN;
double high=-1e9,zu=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zt Qe{};
double bias=.019/n;
auto qO=[&](zt m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zA=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zA+=qr[z][x]-qr[y][u];
else zA+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zx X=r.qY[b]-r.qY[a],Y=r.qY[c]-r.qY[b],Z=r.qY[d]-r.qY[c];
zh dc=zN(X,Y+Z)+zN(Y,Z);
zh qi=r.value.qi+dc;
if(qi>r.zP)return;
double qn=zA-zm*(dc+3*(max(0LL,qi-qk)-max(0LL,r.value.qi-qk)));
if(qn<=zu)return;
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
double ql=qn+min(floorGap,weak)*credit+zs*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qu;qu=zc;zc=ql;Qe=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zq(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zg)return;
Qj[i]=Zg;zc=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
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
if(zc>-1e8){
double merit=zc+min(bias,.23*(zc-qu+(close?0:zc-third)));
if(merit>high){
high=merit;qj=Qe;qN=ins;qd=send;
zu=max(zu,high-bias-floorGap*credit-zs);
}
}
};
++Zg;
int rad=narrow?17:close?7:zq(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zF[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zF[v]+1);if(!--cnt)break;}}
if(!qj.end)break;
for(int k:{qj.QU,qj.Q9,qj.QN,qj.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qj;
auto qx=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z2-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qj,qN);
z2+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.za()>zz+1e-12){break;}
if(t>=1&&r.value.qi<=qk&&r.value.za()-z2>zT&&r.value.za()-z2>qT-.175/n){
zT=r.value.za()-z2;Qa=z2;branch=r.qG;
}
if(r.value.za()<zz-1./n)break;
cut=qd;
}
if(!qg&&tries%87==0)zE(ans,r.qG,zq(2),stop);
bool win=qa.za()>zz+1e-12;
if(win){zY=0;q5=max(6,q5-2);}
else if(++zY%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zT>qT?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qF=ans;QF=zy(ans);QD=zC(ans);qT=qa.za()-QD;
}else if(zT+Qa>zz-.86/n&&zT>qT+drift*log(z8())){
qF=move(branch);qT=zT;QD=Qa;QF=zy(qF);
}
if(zY&&zY%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qj=-1e9;
for(int x=0;x<25;x++){
int j=1+zq(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qj){qj=s;k=j;}
}
bump(k);
}
QD=zC(qF);qT=QF.value.za()-QD;
}
}
reset();
}
void centerExchange(zy& tour,double until){
using Real=double;
static Real Qs[qt][qt];
int zO=0;for(int i=0;i<n;i++)zO+=Hi[i]-Lo[i];
qC stack;
bool QJ[qt]={};
auto put=[&](int u){
if(u!=n&&!QJ[u]){QJ[u]=true;stack.push_back(u);}
};
int Q0=0;
while(qv()<until){
if(Q0){
tour=zy(ans);
for(int l=0;l<3+Q0%8;l++){
zt Qe{};Sol pick;double high=-1.e50;
for(int i=0;i<18;i++){
zt m=propose(tour);
if(!m.end)continue;
Sol val;double QR=tour.test(m,high,val);
if(QR>high)Qe=m,high=QR,pick=val;
}
if(Qe.end)tour.apply(Qe,pick);
}
}
Q0++;
Real denom=1./max(1.,Q+double(tour.value.qe.qn));
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)
Qs[i][j]=denom*zo[i][j].qn-rho*zo[i][j].zp;
for(int u:tour.qG)put(u);
for(int i=n-1;i>0;i--)swap(stack[i],stack[zq(i+1)]);
while(!stack.empty()&&qv()<until){
int center=stack.back();stack.pop_back();QJ[center]=false;
int b=tour.zF[center];
if(!b)continue;
zt qj{};Sol qN;double high=1.e-13;
int m=tour.at(b-1),y=center;
int low[qt];low[b]=n;
double right[qt];
int zP=n;
for(int d=b+1;d<=n;d++){
int h=tour.at(d-1),v=tour.at(d);
low[d]=min(low[d-1],d-1-Lo[h]);
if(!low[d]){zP=d-1;break;}
right[d]=Qs[m][v]-Qs[h][v]-Qs[m][y];
}
for(int a=b-1;a>=0&&zP>b;a--){
int x=tour.at(a),u=tour.at(a-1);
zP=min(zP,b+Hi[x]-a);
for(int s:zW[x])if(tour.zF[s]>=b)zP=min(zP,tour.zF[s]);
while(zP>b&&low[zP]<b-a)zP--;
double left=Qs[u][y]-Qs[u][x];
zx X=tour.qY[b]-tour.qY[a];
for(int d=zP;d>b;d--){
int h=tour.qG[d-1];
double qn=left+Qs[h][x]+right[d];
if(!ze)qn-=zN(X,tour.qY[d]-tour.qY[b])*zm;
if(qn<high-.017/n)continue;
zt cand{a,b,b,d};Sol test;
double val=tour.test(cand,high,test,true);
if(val>high){qN=test;qj=cand;high=val;}
}
if(high>.20/n&&b-a>8)break;
}
if(!qj.end)continue;
for(int k:{qj.QU,b,qj.end}){
put(tour.at(k-1));put(tour.at(k));
}
tour.apply(qj,qN);
}
}
}
void search(){
if(QK()){Qn=true;return;}
const double hard=zK-.015;
double qf=min(hard,max(qv()+.75,zK*.35));
if(!qg) QC(min(hard*.2,qv()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qg)qf=hard-.02;
if(range>=n*95&&(qg||ze))qf=min(qf,qv()+.61);
if(qa.qi>qk) rescue(hard);
if(qa.qi>qk||qv()>=qf)return;
QV();
if(qg){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(ze){
for(int t=0;t<3&&!Qn&&qv()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qn);
qR(matching(denom,0.,0.,min(qf*.30,qv()+.29)));
if(Q+qa.qe.qn==denom)break;
}
}
}
if(Qn)return;
zy Zf(ans);
Zf.z0(min(qf,qv()+.14),16);
if(ze&&qg) zL(min(qf,qv()+.65));
int zO=0;
for(int u=0;u<n;++u) zO+=Hi[u]-Lo[u];
bool zT=!qg&&zO<75*n;
qC Qi=q6;
if(!qg&&z5.qi<qk-qk/200){
for(int q4=0;q4<4&&qv()<qf*.13;++q4){
qC qc=bundles(q4<2?q6:ans,.02+q4*.019,q4%2);
if(eval(qc).qi>qk)continue;
zy zv(qc);
qR(qc);
zv.z0(min(qf,qv()+.023),5);
zE(ans,zv.qG,q4%2,min(qf,qv()+.012));
}
}
double Q2=qa.za();
int zY=0;
for(int qp=0;qv()<qf;++qp){
if(qa.za()>Q2+1e-8){Q2=qa.za();zY=0;}
else ++zY;
if(zY>=5&&qv()>.94&&(n<=68||zO<=9*n))break;
bool qX=!ze&&z5.qi>=qk-qk/200;
if(zT&&!qX&&qv()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qk=min(qp%3==0?620:470,148000/n);
qC zv=Qp(ans,w,Qk,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qv()+.50),true);
if(eval(zv).qi<=qk){
zy tune(zv);
tune.z0(min(qf,qv()+.03),5);
}
}
if(!qg&&qv()<qf){
int w=qX?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qv()+(qX?.25:.12)));
}
if(qX&&!qg&&qv()<qf){
int qB=qp%3==0?14:qp%3==1?21:10;
int qz=min(520,106000/n);
Qp(qp%3==0?q6:ans,qB,qz,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qv()+.49),true);
}
if(qp&&!qg){
double qb=min(qf,qv()+.035);
for(int k=0;k<3&&qv()<qb;++k) remix(ans,qb,qX?10:2);
}
if(ze&&qg&&qp) zL(min(qf,qv()+.15));
qC old=ans;
qC qc=ans;
if(qp%4==2&&(qX||qg||qp>4)){
qC qu=(!qX&&!qg)?
bundles(q6,.1,zq(2)):qW(q6,zq(2),.6+z8()*2.);
Sol v=eval(qu);
if(v.qi<=qk){
qR(qu);
qc=move(qu);
} else if(qX) qc=q6;
}
if(qp&&qg&&qp%3==1){
qC qu=matching(max(1,Q+qa.qe.qn),ze?0.:5.,.02*z8(),min(qf,qv()+.12));
if(eval(qu).qi<=qk){
qR(qu);
qc=move(qu);
}
}
zy work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!ze&&!qX) slice*=.62;
if(qX) slice*=.83;
if(qX&&!qg) slice*=.45;
if(zT&&!qX) slice*=.68;
double reserve=qg?0.:.10;
if((ze||qg)&&n>50)centerExchange(work,min(qf-reserve,qv()+slice));else Ze(work,min(qf-reserve,qv()+slice),qp);
if(!qg&&qv()<qf){
double qb=min(qf,qv()+.050);
zE(ans,work.qG,qp&1,qb);
zE(ans,Qi,!(qp&1),qb);
zE(ans,old,qp&1,qb);
Qi=work.qG;
}
if(qv()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zy polish(ans);
polish.z0(min(qf,qv()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qi<=qk)Zj(zK-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
