#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qz = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zI = 4.30;
double qy(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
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
int qd(){
if(q0==size){
size=fread(buffer,1,sizeof buffer,stdin);
q0=0;
if(!size)return -1;
}
return buffer[q0++];
}
zh qT(bool QM=false){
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
int qp=0,zu=0;
Link operator+(Link b) const{ return{qp+b.qp,zu+b.zu}; }
Link operator-(Link b) const{ return{qp-b.qp,zu-b.zu}; }
};
struct zC{
zh zB=0,z0=0;
zC operator+(zC b) const{ return{zB+b.zB,z0+b.z0}; }
zC operator-(zC b) const{ return{zB-b.zB,z0-b.z0}; }
};
zh zR(zC a,zC b){ return b.zB*a.z0-a.zB*b.z0; }
int n,Q,Lo[qz],Hi[qz];
zh qj,zi;
double zo;
zC zw[qz];
Link zp[qz][qz];
qE pre[qz],z3[qz],topo;
bitset<qz> q3[qz],succs[qz];
bool qh=true,zn=true;
struct Sol{
zh qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zo - qe.zu*rho;
}
bool beats(const Sol& qt) const{
if(qi==INF)return false;
if(qi>qj||qt.qi>qj)return qi<qt.qi;
return za()>qt.za()+1e-13;
}
};
Sol qa,z5;
qE ans,q6;
bool readProblem(){
n=zq.qT();
if(n<1||n>=qz)return false;
zh Q4=zq.qT();
qj=zq.qT();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qT(true);
zw[i]={zq.qT(),zq.qT()};
zi+=Q4*zw[i].z0+zq.qT()*zw[i].zB;
if(zR(zw[i],zw[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qp=zq.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zu=zq.qT(true);
int m=zq.qT();
qh=(m==0);
while (m--){
int u=zq.qT()-1,v=zq.qT()-1;
z3[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qT()-1;
Hi[u]=zq.qT()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:z3[u]){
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
bitset<qz> Qi;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qi+=context*zw[u].z0;
context+=zw[u].zB;
value.qe=value.qe+zp[q8][u];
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
vector<int> qJ(n),qu(n),q5(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qu[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q5[qA]=q5[qA&(qA-1)]+zw[__builtin_ctz(qA)].zB;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qu[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q5[qA]*zw[u].z0);
}
}
qE qZ;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qu[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qJ[u]&~qA)&&tail[qA]==tail[qd]+q5[qA]*zw[u].z0){
qZ.push_back(u);
qA=qd;
break;
}
}
}
qR(qZ);
if(n>11)return false;
qZ.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int zA,Sol cur,int qS)->void{
if((++calls&4095)==0&&qy()>zI*.55) done=false;
if(!done)return;
if(zA==all){
if(cur.beats(qa)) qR(qZ);
return;
}
for(int s=qu[qZ.size()]&~zA;s;s&=s-1){
int u=__builtin_ctz(s),qd=zA|(1<<u);
zh qi=cur.qi+q5[zA]*zw[u].z0;
if(qJ[u]&~zA||qi+tail[qd]>qj)continue;
qZ.push_back(u);
visit(visit,qd,{qi,cur.qe+zp[qS][u]},u);
qZ.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qV(const qE& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QE(n),qP(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qP[u]=(qg?z3[u]:pre[u]).size();
}
for(int i=0,zz=0;i<n;++i){
zz+=QE[i];
QE[i]=i+1-zz;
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
if(qP[u]||rel[u]>i||Qc[u]>bound)continue;
Link zQ=qg?zp[u][q8]:zp[q8][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qp/qm-rho*zQ.zu)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z3[pick])) --qP[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
q8=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qs(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qw)->bool{
for(int v:(qg?pre[u]:z3[u])) if(Qb[v]!=qw){
Qb[v]=qw;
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
vector<zC> size(zw,zw+n);
vector<qE> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qE qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zh zy=u<0?0:zR(size[u],size[v]);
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
void Qp(const qE& a,const qE& b,double zl,int Qt){
if(a.empty()||b.empty()||qy()>=zl)return;
const qE* ze[2]={&a,&b};
int QR[qz],where[qz],qJ[qz]={};
int count[2]={int(a.size()),int(b.size())};
zh zB[2][qz]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QR[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zw[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zz=(count[0]+1)*stride;
struct Step{ zh qI; int u,to; };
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
if(zM<Lo[u]||zM>Hi[u]||qJ[u]>zM-index||grid[to].low==INF)continue;
zh qr=zw[u].z0*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qu=qj-zi-grid[0].low;
qE qc;
for(int at=0;at!=zz-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qu<0)return;
vector<array<double,2>> value(zz);
double zH=1,low=1,high=0;
for(int it=0;it<Qt&&qy()<zl;++it){
double qm=max(1,Q+qa.qe.qp);
auto zQ=[&](int u,int v){ return zp[u][v].qp/qm-zp[u][v].zu*rho; };
for(int at=zz-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qP ? -1e100:0.;
for(int h=0;h<zb.qP;++h)
future=max(future,zQ(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qI*zo;
}
}
int q8=n;
zh qL=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zz-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zQ(q8,cell.move[1].u)>value[at][0]+zQ(q8,cell.move[0].u);
if(cell.move[k].qI>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qI;
q8=x.u;
qc.push_back(q8);
at=x.to;
}
qR(qc);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qp==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zm,const qE& qd){
int a[3][qz],l[3]={},id[qz],at[qz],need[qz][3]={};
zh sum[3][qz]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zm[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z0=1;
for(int pass=0;pass<9&&qy()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qy()>zI*.65)return false;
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
qk-=(t-zw[u].zB)*zw[u].z0*zo*z0;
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
if(r.qi>qj){z0*=10;continue;}
if(z0>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qK[2][qz],QW=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double q8){
double QY[2][qz]={};
for(int h=0;h<Qt&&qy()<q8;h++){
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
memcpy(qK,QY,sizeof QY);
}
void braid(qE zm,const qE& qd,int qx,double z0,double qb,bool rev,double Q2){
int m=zm.size();
if(m<2||m>96||qy()>=qb)return;
int nx[qz],id[qz],Qc[qz],Qn[qz],Qs[qz]={};
qE ze[96];
zC suf[qz];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zm[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zw[u];if(rev)swap(a.z0,a.zB);
suf[u]=suf[q8]+a;Qs[u]=Qs[q8]+1;q8=u;
}
}
static zh D[qz][qz],qI[qz][qz];
static double link[qz][qz];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zh zd=zi;
for(int i=0;i<m;i++)for(int u:ze[i]){
zd+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].z0;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qn[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].z0;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zd+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qp/qm-e.zu*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qn[i]+1>Qc[j]||Qn[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qz][qz],Z[qz][qz],P[qz][qz];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zo*n*z0;};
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
struct End{double val;int qS,q8;zh qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qx*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.Qy[i]=ze[i][0];
vector<State> qN(1,first),zS;
int size=1;while(size<2*m*qx)size*=2;
vector<int> qw(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qx);
uint64_t QN[qz],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QN[i]=zv;}
double Zd=z0*zo;
double bias[qz];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qy()>qb)return;
buf.clear();
for(int s=0;s<int(qN.size());s++){
const auto& p=qN[s];auto a=p.Qy;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qg!=-1||Qc[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z3[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qS,u,q.qr+c};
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
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qN[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q8});e->qS=hist.size()-1;
}
}
qN.swap(zS);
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
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qE qs=cover();
qE qd(n,-1),zm;
for(int u=0;u<n;++u){
if(qs[u]<0) zm.push_back(u);
else qd[qs[u]]=u;
}
if(zm.size()==1)return qa.qi<=qj;
if(zm.size()==3&&weave(zm,qd))return true;
int z4=0;
for(int u=0;u<n;u++)z4+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z4>60*n){
int m=zm.size();
int qx=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qy()<1.6;z++){
braid(zm,qd,z?qx:qx/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qE ze[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qd[u]) ze[s].push_back(u);
Qp(ze[0],ze[1],min(zI*.65,qy()+.25),22);
}
if(zn)return false;
qE z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qy()<zI*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?z3[u]:pre[u];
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
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zR(zw[x],zw[y])>0;});
qR(qV(ql,false,0));
qR(qV(ql,true,0));
return false;
}
bool Qm=false;
qE matching(double qm,double z0,double noise,double qb,const vector<qE>& pieces={}){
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
Link e=zp[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zu-e.qp/qm;
continue;
}
double w=rho*zp[u][v].zu-zp[u][v].qp/qm;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z0*max(0LL,-zR(zw[u],zw[v]))*zo;
}
qr(u,v)=w+noise*z8()/n;
}
vector<int> zV(m,-1),qd(m,-1),qS(m);
vector<double> zj(m),qC(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zt=1e70)->bool{
fill(qC.begin(),qC.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zF=-1;
double QJ=0;
while (u!=-1){
double zd=u==QG?0:QJ-qr(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qC[j]){
qC[j]=d;
qS[j]=u;
}
if(v<0||qC[j]<qC[v]||(qC[j]==qC[v]&&zV[j]<0)) v=j;
}
if(v<0||qC[v]>1e60||qC[v]>zt+1e-12)return false;
QJ=qC[v];
done[v]=1;
zF=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qC[j]-QJ;
while (zF>=0){
u=qS[zF];
zV[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qy()>=qb)return{};
if(!augment(row))return{};
}
if(zn&&z0==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qy()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z5.qi*zo;
if(Q1<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qz> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qi[u];u=qd[u]){
Qi.set(u);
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
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qy()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zj[v]+Q1-qa.za();
if(augment(u,zt)) dfs(dfs,Qv+1);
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
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qy()>=qb||Q3.empty())return{};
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
void zJ(double qb){
if(n<12)return;
vector<double> z7(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qy()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zp[u][v].qp/qm-rho*zp[u][v].zu);};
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
bitset<qz> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qR(matching(qm,0.,0.,min(qb,qy()+.014),QO));
}
}
struct Node{
zh zB,zY;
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
void zg(vector<Node>& qY,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QL=[&](const qE& qZ,zh=INF){
if(qM) qR(qE(qZ.rbegin(),qZ.rend()));
else qR(qZ);
};
int end=qY.size()-1;
qY[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qD=qY[i];
int qR=qD.begin;
for(int j=qD.begin;j<qD.end;++j){
Edge x=qe[j];
if(qY[x.to].zY==INF)continue;
x.qI+=qY[x.to].zY;
qD.zY=min(qD.zY,x.qI);
qe[qR++]=x;
}
qD.end=qR;
for(int j=qD.begin;j<qD.end;++j) qe[j].qI-=qD.zY;
}
if(qY[0].zY>=INF)return;
const zh Qk=qj-zi-qY[0].zY;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qI) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qk);
if(Qk<0)return;
vector<zh> QF(qY.size(),INF);
QF[0]=0;
int zA=0;
for(int i=0;i<end;++i){
auto& qD=qY[i];
int begin=qD.begin;
qD.begin=zA;
if(QF[i]<=Qk) for(int j=begin;j<qD.end;++j){
Edge x=qe[j];
zh qr=QF[i]+x.qI;
if(qr>Qk)continue;
QF[x.to]=min(QF[x.to],qr);
qe[zA++]=x;
}
qD.end=zA;
}
qe.resize(zA);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zE=[&](int u,int v){
if(qM) swap(u,v);
return zp[u][v].qp/qm-rho*zp[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qy()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qy()>=qb)return;
const auto& qD=qY[i];
for(int j=qD.begin;j<qD.end;++j){
Edge& x=qe[j];
const auto& dest=qY[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zE(x.u,qe[p].u));
x.value=qk-lambda*zo*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zP=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qD=qY[i];
int zO=qD.begin;
double qk=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qk){qk=d;zO=p;}
}
const auto& x=qe[zO];
zP+=x.qI;
qp+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Qk;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qD=qY[i];
int zO=-1;
double qk=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qe[p].value+zE(q8,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
zO=p;
}
}
auto& x=qe[zO];
qc.push_back(x.u);
left-=x.qI;
q8=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zo*(double(Qk)-qj-lambda*zP+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Qk&&(lambda==1||zP==Qk) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Qk){
lo=lambda; lowGain=qp; lowCost=zP;
} else{
hi=lambda; highGain=qp; highCost=zP;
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
if(lambda<=1||qy()>=qb||Qk==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qj-Qk)*zo;
double zF=qa.za()-q0;
struct Label{ double zE; zh money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qD,int qS,zh cash,double qG)->void{
if((++calls&2047)==0&&(qy()>=qb||calls>=350000)){
stop=true;
return;
}
if(qD==end){
if(qG>zF+1e-12){
QL(qc);
zF=qa.za()-q0;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qY[qD].begin;p<qY[qD].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zE(qS,x.u)+x.value;
if(qG+value+(lambda-1)*cash*zo<=zF+1e-12)continue;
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
double zG=qG+zE(qS,x.u)-x.qI*zo;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zE>=zG){dominated=true;break;}
if(z.money<=rest&&z.zE<=zG) *link=z.qd;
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
explore(explore,0,n,Qk,0.);
}
void QA(double qb){
using Set=bitset<qz>;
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
struct Prefix{ Set zA; uint64_t key; };
uint64_t hashes[qz];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qN(1),zS;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qw(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qE qL;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QS=qY.size();
for(const auto& p:qN){
if((zd&255)==0&&(qy()>qb||qe.size()>680000||qY.size()>240000))return;
qY[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.zA[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.zA[u]||(q3[u]&~p.zA).any())continue;
if(++branches>30)return;
Set add=p.zA;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qw[h]==k&&zS[table[h]].zA!=add) h=(h+1)&65535;
if(qw[h]!=k){
if(zS.size()>=25000)return;
qw[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
qY.push_back({qY[zd].zB+zw[u].zB,INF,0,0});
}
qe.push_back({u,QS+table[h],qY[zd].zB*zw[u].z0,0});
}
qY[zd].end=int(qe.size());
++zd;
}
if(zS.empty())return;
qN.swap(zS);
}
if(qy()<qb&&qN.size()==1) zg(qY,qe,qb,false,true);
}
struct zN{
int Q0,Q5,QK,end;
};
struct zL{
qE qH;
int zM[qz];
zC zf[qz];
Sol value;
double qv=0;
zh Qk;
explicit zL(qE qZ):qH(move(qZ)),value(eval(qH)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zM[u]=k;
zf[k+1]=zf[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q7(zN m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z3[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qH[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qH[k]])return false;
}
return true;
}
double test(zN m,double qn,Sol& qX,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zh Qf=0;
if(!zn){
zC left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qf=zR(left,middle+right)+zR(middle,right);
}
zh qi=value.qi+Qf;
if(qi>Qk)return qn;
int Qy=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zy=zp[Qy][u]+zp[y][tail]-zp[Qy][x]-zp[v][tail];
if(b==c) zy=zy+zp[v][x]-zp[y][u];
else{
int f=qH[b],l=qH[c-1];
zy=zy+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qf*zo+rho*zy.zu;
if(qi>qj||value.qi>qj)
charge+=qv*zo*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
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
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
qX={qi,value.qe+zy};
return deltaScore;
}
void apply(zN m,Sol qX){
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
void zZ(double qb,int sweeps){
Qk=max(qj,value.qi);
qv=value.qi>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qy()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qy()>=qb)return;
double qn=1e-13;
Sol qX;
zN qk{};
auto consider=[&](zN m){
Sol zG;
double d=test(m,qn,zG);
if(d>qn){
qn=d;
qk=m;
qX=zG;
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
Qk=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qz],inE[qz];
void QQ(){
int z4=0;for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
pr=z4>=70*n&&n>50&&qy()<1.14;
if(pr&&!zn&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QW=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zR(zw[i],zw[j])>0;});
int loc[qz];
zC cum[qz];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qz][qz];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zu-zp[i][j].qp/qm;
if(!zn){
zC p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zR(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zR(zw[s[a]],cum[l]-cum[a+1])+zR(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zR(zw[j],zw[i]);
z+=d*zo*.95*QW;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qy()+.062);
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
zN propose(const zL& qc){
int i=zr(n),j=0;
unsigned kind=zr(16);
if(kind<8){
int u=qc.qH[i];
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
int qB=min(n,kind<11?13:49);
j=i+zr(2*qB+1)-qB;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z4=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zr(min(z4/2,8));
int right=zr(2)?left:1+zr(min(z4-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zr(min(z4-1,12));
int k=zr(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zL& r,double temp){
int i=zr(n);
int len=1;
if(zr(3)) len+=zr(min(n-i,zr(3)?4:14));
int e=i+len;
const qE& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:z3[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zQ=[&](int a,int b){
return zp[a][b].qp*slope-zp[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zC load=r.zf[e]-r.zf[i];
double q9[qz];
zh spare=r.Qk-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qr=zR(r.zf[i]-r.zf[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zo:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qr=zR(load,r.zf[j+len]-r.zf[e]);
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
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zD(qE a,qE b,bool qg,double qb){
if(a==b||qy()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qz],ib[qz];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qN(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qz]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qy()>=qb)return;
int q0=qY.size();
qd.clear();
for(auto Q6:qN){
int x=Q6.x,y=Q6.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q4=zw[u];
if(qg) swap(q4.zB,q4.z0);
if(index[i]<q0){
index[i]=int(qY.size());
qY.push_back({qY[at].zB+q4.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zB*q4.z0,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qd.empty())return;
qN.swap(qd);
}
zg(qY,qe,qb,qg);
}
void bridge(zL& r,double temp){
int k=zr(n),u=r.qH[k];
bool qg=zr(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zM[v];
if(qg) swap(k,j);
if(j==k+1)return;
zN qk{};
Sol pick;
double zI=temp*log(z8());
auto qO=[&](zN m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;qk=m;pick=val;}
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
void Za(zL& qU,double qb,int qo){
double begin=qy();
if(qb<=begin)return;
bool qW=!zn&&z5.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zn&&qh) heat*=.48;
if(!zn&&qh&&!qo) heat=.094/n;
if(!qW&&!zn&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qU.qH;
qU.Qk=qW&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qy()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zn?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qW){
qE qa=ans;
zD(qa,qU.qH,qo&1,min(qb,qy()+.006));
zD(checkpoint,qU.qH,!(qo&1),min(qb,qy()+.006));
checkpoint=qU.qH;
nextJoin+=.16;
}
qU.qv=5+200*t*t*t;
if(t>.83&&qU.value.qi>qj) qU=zL(ans);
if(t>.83) qU.Qk=qj;
if(!qW&&!zn){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qU,temp*.92);
}
for(int q4=0,zz=qW||zn?1024:448;q4<zz;++q4){
zN move=propose(qU);
if(!move.end)continue;
Sol qX;
double zt=temp*log(z8());
if(qU.test(move,zt,qX)>zt) qU.apply(move,qX);
}
}
}
qE Qo(qE ref,int qB,int qx,bool qM,double z0,
double bias,double qb,bool zU=false){
using zK=uint64_t;
if(qy()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qz],rel[qz],Qc[qz];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qM?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qB,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zp[v][u]:zp[u][v];
return n*(e.qp/qm-rho*e.zu);
};
double row[qz]={},col[qz]={};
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
struct Ze{int u,zc;};
struct End{double qG;int u,zc;};
struct Group{zK qA;End qk,qt;};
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
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zW;
int Qd=0;
if(zU){
qY.reserve(n*qx+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qx*4));
list.reserve(qx*(qB+2));
zW.resize(qx*(qB+2)+1);
}
const double Zd=(qM?-1.:1.)*n*z0*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qy()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zK need[64]={},zl[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zl[max(0,Qc[u]-k)]|=zK(1)<<p;
for(int a:(qM?z3[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zK z2=full&~g.qA;
zK qu=z2&released;
if(!(g.qA&1)) qu&=1;
for(int d=0;d<qB&&qu;++d){
zK Ql=z2&zl[d];
if(__builtin_popcountll(Ql)>=d+1){qu&=Ql;break;}
}
if(!qu)continue;
const double* a=&q2[g.qk.u*(n+1)];
const double* b=&q2[g.qt.u*(n+1)];
zC crossed;
while (qu){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zK bit=zK(1)<<p;
z2^=bit;
if(qu&bit){
qu^=bit;
if(!(need[p]&~g.qA)){
double s=g.qk.qG+a[u],t=g.qt.qG+b[u];
double value=max(s,t)-Zd*zR(crossed,zw[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qt.zc};
zK zb=(g.qA|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&qd[QZ[h]].qA!=zb) h=(h+1)&(size-1);
if(qw[h]!=k){
qw[h]=k;
keys[h]=zb;
QZ[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qG>e.qk.qG){e.qt=e.qk;e.qk=end;}
else if(end.qG>e.qt.qG) e.qt=end;
}
if(zU) list.push_back({Qd+int(&g-qF.data()),u,QZ[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qx){
nth_element(qd.begin(),qd.begin()+qx,qd.end(),
[](const Group& a,const Group& b){return a.qk.qG>b.qk.qG;});
if(zU){
zK Qe=(zK(1)<<qB)-1;
for(int i=qx;i<int(qd.size());++i) if(qd[i].qA==Qe){
swap(qd[i],qd[qx-1]);
break;
}
}
qd.resize(qx);
}
if(zU){
int q0=qY.size();
qY.resize(q0+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qw[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qw[h]!=k)return{};
zW[QZ[h]]=q0+i;
}
int it=0;
for(int j=Qd;j<q0;++j){
Node& qD=qY[j];
qD.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zb];
if(to<0)continue;
int u=x.u;
zC q4=zw[u];
if(qM) swap(q4.zB,q4.z0);
qY[to].zB=qD.zB+q4.zB;
qe.push_back({u,to,qD.zB*q4.z0,0});
}
qD.end=qe.size();
}
Qd=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qt.qG>-1e75) save(g.qt);
}
qF.swap(qd);
}
qE qc;
for(int i=qF[0].qk.zc;i>=0;i=history[i].zc) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qR(qc);
if(zU&&qy()<qb) zg(qY,qe,qb,qM);
return qc;
}
void bandSearch(qE zd,int w,double qb){
if(qy()>=qb||zd.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qz],qJ[qz];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qy()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qJ[j-left]=qA;
}
int nextLayer=qY.size();
qd.clear();
unsigned qu=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qu|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zh zB=qY[id].zB;
unsigned q1=(qA&1)?qu&~qA:qu&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qJ[j]&~qA)continue;
int u=zd[left+j],zb=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=qY.size();
qY.push_back({zB+zw[u].zB,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zB*zw[u].z0,0});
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
int run=1+zr(6),QR=0;
for(int u:qc){
if(!zr(run)) QR^=1;
ze[QR].push_back(u);
}
Qp(ze[0],ze[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qy()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qY=back?pre:z3;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qV(qc,back,0));
}
for(int it=0;qa.qi>qj&&qy()<qb;++it){
if(!q6.empty()){
zL work(q6);
work.zZ(min(qb,qy()+.08),12);
if(qa.qi>qj) bandSearch(q6,4,qb);
if(qa.qi>qj&&qy()<qb)
Qo(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qy()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qy()<qb;++t) remix(q6,qb,0);
}
if(qa.qi<=qj)return;
qE qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?z3[u]:pre[u];
if(!q1.empty()) qs[u]=q1[zr(q1.size())];
}
qE qc=contract(qs,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qE qX=qV(qc,dir,0);
qR(qX);
if(qa.qi<=qj)return;
if(!qX.empty()&&qy()<qb){
zL repair(qX);
repair.zZ(min(qb,qy()+.04),8);
}
}
}
}
qE bundles(const qE& Qe,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qc;
double center;
bitset<qz> in,qS,qd;
};
vector<Block> q7(n);
int zV[qz],Qq[qz];
for(int k=0;k<n;++k){
int u=Qe[k];
zV[u]=u;
Qq[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qS=q3[u]; b.qd=succs[u];b.in.set(u);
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
double qG=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zy=qG-.5*(row+col);
double zH=zy+.27*qG+jitter*(z8()-.5);
zH-=.12*abs(Qq[u]-Qq[v])/n;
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
auto z3=(x.qd|y.qd)&~all;
if((pre&z3).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z3.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qS=pre;x.qd=z3;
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
return qV(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qy()>=stop)return;
double begin=qy();
int tries=0;
static int ban[qz][qz];
static int qw=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qz]={},in[qz]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qp*denom-z.zu*rho;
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
int z4=0; for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
bool narrow=z4<n*100;
double qm=heat/n;
int Qi[qz]={},Zc=0;
qE qF=ans;
double qS=qa.za();
static float qr[qz][qz];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qz][qz];
vector<pair<int,int>> touched;
auto zz=[&](const qE& a){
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
zL QD(ans);
double QB=0;
while(qy()<stop){
double rent=0;
if(QW>1){
qS=QD.value.za()-QB;
rent=(QW-1)*zo*clamp(6.2*(stop-qy())/(stop-begin)-.54,0.,1.);
}
zL r=QD;
double z1=QB,Qa=0;
qE branch;
double zT=-1e90;
double zx=qa.za();
++tries;++qw;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zr(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qm*(.3+z8())*(1.25-.82*(qy()-begin)/(stop-begin));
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
r.Qk=qj+qj/800;
r.qv=3;
if(QW>1||(!narrow&&zr(8))){
struct Q9{
zL r;
int Ql;
double qv;bitset<256> pathKey;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qG,tax;
};
vector<Q9> qN,QC;
qN.reserve(10);QC.reserve(10);
qN.push_back({QD,cut,QB});
double QV=.81+.14*z8();
int take=4+zr(4);int Qj=take+(tries%3?5:0);
static int Qb[qz][qz];
for(int z=0;z<min(Qv,17)&&qy()<stop;z++){
Pick top[18];int num=0;
double qn=qS-.24/n;
for(int j=0;j<int(qN.size());j++){
auto& qD=qN[j];auto& p=qD.r;
int k=qD.Ql;
Qb[p.at(k-1)][p.at(k)]=qw;
double zd=p.value.za()-qD.qv;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qw)return;
zh Qf=mode==0?0:zR(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=zd+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qf*zo;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qf-QD.value.qi);
if(val+.3*zs<=qn)return;
val+=.3*zs*z8();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qG)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qD.qv+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zM==num)num=min(num+1,Qj);
while(zM&&top[zM-1].qG<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qG;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qz> F,G;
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
if(zn)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
bitset<256> pattern[18];
for(int i=0;i<num;i++){
auto& x=top[i];auto& t=qN[x.who];auto& sig=pattern[i];
sig=t.pathKey;
auto toggle=[&](int a,int b){
unsigned int h=(t.r.at(a-1)*509U+t.r.at(b))*2654435761U;
sig[h>>24]=!sig[h>>24];
};
auto [a,b,c,d]=x.m;
toggle(a,a);toggle(b,b);toggle(d,d);
toggle(a,b);toggle(b,d);toggle(d,a);
}
if(num>take){
double row[18][18]={},diag[18],qm[18];bool zA[18]={};
int qZ[10];
for(int j=0;j<num;j++)diag[j]=1.,qm[j]=1./sqrt(max(1.,double(pattern[j].count())));
for(int k=0;k<take;k++){
int zO=-1;double qk=-1e90;
for(int j=0;j<num;j++)if(!zA[j]){
double v=top[j].qG+.079/n*log(max(.01,diag[j]));
if(v>qk)zO=j,qk=v;
}
int i=qZ[k]=zO;zA[i]=true;
double d=1./sqrt(max(.01,diag[i]));
for(int j=0;j<num;j++)if(!zA[j]){
double v=.86*(pattern[i]&pattern[j]).count()*qm[i]*qm[j]
+.047*(top[i].u==top[j].u)+.047*(top[i].vv==top[j].vv);
for(int a=0;a<k;a++)v-=row[i][a]*row[j][a];
row[j][k]=v*d;diag[j]-=row[j][k]*row[j][k];
}
}
for(int i=0;i<take;i++){
int j=qZ[i];
swap(top[i],top[j]);swap(pattern[i],pattern[j]);
for(int h=i+1;h<take;h++)if(qZ[h]==i)qZ[h]=j;
}
num=take;
}
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qN[p.who].r,p.qd,p.tax,pattern[j]});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qG=p.v.za()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qG>max(zT,qS-.16/n)){zT=qG;branch=row.qH;Qa=p.tax;}
}
if(qa.za()>zx+1e-12)break;
qN.swap(QC);
}
}else
for(int t=0;t<Qv&&qy()<stop;t++){
zN qk{};
Sol qX;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zN QT{};
double bias=.019/n;
auto qO=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qw||ban[y][q]==qw)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qH[b]]+qr[r.qH[c-1]][x]-qr[y][r.qH[b]]-qr[r.qH[c-1]][u];
zC X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zh dc=zR(X,Y+Z)+zR(Y,Z);
zh qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qp=zy-zo*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qw)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qw||ban[r.qH[c-1]][x]==qw)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zs*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qt;qt=zc;zc=ql;QT=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zc)return;
Qi[i]=Zc;zc=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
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
double merit=zc+min(bias,.23*(zc-qt+(close?0:zc-third)));
if(merit>high){
high=merit;qk=QT;qX=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Zc;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qw;
auto [a,b,c,d]=qk;
auto qv=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z1-=qv(a)+qv(b)+qv(d)+(b==c?0:qv(c));
r.apply(qk,qX);
z1+=qv(a)+qv(a+d-c)+qv(d)+(b==c?0:qv(a+d-b));
if(qa.za()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-z1>zT&&r.value.za()-z1>qS-.175/n){
zT=r.value.za()-z1;Qa=z1;branch=r.qH;
}
if(r.value.za()<zx-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zD(ans,r.qH,zr(2),stop);
bool win=qa.za()>zx+1e-12;
if(win){zX=0;q5=max(6,q5-2);}
else if(++zX%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zT>qS?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qF=ans;QD=zL(ans);QB=zz(ans);qS=qa.za()-QB;
}else if(zT+Qa>zx-.86/n&&zT>qS+drift*log(z8())){
qF=move(branch);qS=zT;QB=Qa;QD=zL(qF);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QB=zz(qF);qS=QD.value.za()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qy()+.75,zI*.35));
if(!qh) QA(min(hard*.2,qy()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zn))qf=min(qf,qy()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qy()>=qf)return;
QQ();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qm&&qy()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qf*.30,qy()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zL Zb(ans);
Zb.zZ(min(qf,qy()+.14),16);
if(zn&&qh) zJ(min(qf,qy()+.65));
int z4=0;
for(int u=0;u<n;++u) z4+=Hi[u]-Lo[u];
bool zT=!qh&&z4<75*n;
qE Qh=q6;
if(!qh&&z5.qi<qj-qj/200){
for(int q4=0;q4<4&&qy()<qf*.13;++q4){
qE qc=bundles(q4<2?q6:ans,.02+q4*.019,q4%2);
if(eval(qc).qi>qj)continue;
zL zv(qc);
qR(qc);
zv.zZ(min(qf,qy()+.023),5);
zD(ans,zv.qH,q4%2,min(qf,qy()+.012));
}
}
double QX=qa.za();
int zX=0;
for(int qo=0;qy()<qf;++qo){
if(qa.za()>QX+1e-8){QX=qa.za();zX=0;}
else ++zX;
if(zX>=5&&qy()>.94&&(n<=68||z4<=9*n))break;
bool qW=!zn&&z5.qi>=qj-qj/200;
if(zT&&!qW&&qy()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qE zv=Qo(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qy()+.50),true);
if(eval(zv).qi<=qj){
zL tune(zv);
tune.zZ(min(qf,qy()+.03),5);
}
}
if(!qh&&qy()<qf){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qy()+(qW?.25:.12)));
}
if(qW&&!qh&&qy()<qf){
int qB=qo%3==0?14:qo%3==1?21:10;
int qx=min(520,106000/n);
Qo(qo%3==0?q6:ans,qB,qx,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qy()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qy()+.035);
for(int k=0;k<3&&qy()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zn&&qh&&qo) zJ(min(qf,qy()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qW||qh||qo>4)){
qE qt=(!qW&&!qh)?
bundles(q6,.1,zr(2)):qV(q6,zr(2),.6+z8()*2.);
Sol v=eval(qt);
if(v.qi<=qj){
qR(qt);
qc=move(qt);
} else if(qW) qc=q6;
}
if(qo&&qh&&qo%3==1){
qE qt=matching(max(1,Q+qa.qe.qp),zn?0.:5.,.02*z8(),min(qf,qy()+.12));
if(eval(qt).qi<=qj){
qR(qt);
qc=move(qt);
}
}
zL work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qh) slice*=.45;
if(zT&&!qW) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qy()+slice),qo);
if(!qh&&qy()<qf){
double qb=min(qf,qy()+.050);
zD(ans,work.qH,qo&1,qb);
zD(ans,Qh,!(qo&1),qb);
zD(ans,old,qo&1,qb);
Qh=work.qH;
}
if(qy()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zL polish(ans);
polish.zZ(min(qf,qy()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zf(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
