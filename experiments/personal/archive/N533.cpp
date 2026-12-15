#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qG = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qw = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zI = 4.30;
double qC(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zq(int count){ return (uint64_t(rng())*count)>>32; }
double z7(){ return (rng()+0.5)/4294967296.; }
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
zh qV(bool QM=false){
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
} zp;
struct Link{
int qp=0,zt=0;
Link operator+(Link b) const{ return{qp+b.qp,zt+b.zt}; }
Link operator-(Link b) const{ return{qp-b.qp,zt-b.zt}; }
};
struct zC{
zh zB=0,zP=0;
zC operator+(zC b) const{ return{zB+b.zB,zP+b.zP}; }
zC operator-(zC b) const{ return{zB-b.zB,zP-b.zP}; }
};
zh zQ(zC a,zC b){ return b.zB*a.zP-a.zB*b.zP; }
int n,Q,Lo[qw],Hi[qw];
zh qj,zi;
double zn;
zC zv[qw];
Link zo[qw][qw];
qG pre[qw],z1[qw],topo;
bitset<qw> qP[qw],succs[qw];
bool qh=true,zm=true;
struct Sol{
zh qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zn - qe.zt*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qj||qu.qi>qj)return qi<qu.qi;
return za()>qu.za()+1e-13;
}
};
Sol qa,z4;
qG ans,q6;
bool readProblem(){
n=zp.qV();
if(n<1||n>=qw)return false;
zh Q4=zp.qV();
qj=zp.qV();
zn=1./qj;
for(int i=0;i<n;++i){
Q+=zp.qV(true);
zv[i]={zp.qV(),zp.qV()};
zi+=Q4*zv[i].zP+zp.qV()*zv[i].zB;
if(zQ(zv[i],zv[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].qp=zp.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].zt=zp.qV(true);
int m=zp.qV();
qh=(m==0);
while (m--){
int u=zp.qV()-1,v=zp.qV()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zp.qV()-1;
Hi[u]=zp.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qP[u].count()));
for(int v:z1[u]){
qP[v]|=qP[u];
qP[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qR[v]) topo.push_back(v);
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
bitset<qw> Qh;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zv[u].zP;
context+=zv[u].zB;
value.qe=value.qe+zo[q8][u];
q8=u;
}
return value;
}
void qS(const qG& qc){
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
vector<int> qK(n),qx(n),q5(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qx[i]|=1<<u;
}
for(int qv=1;qv<=all;++qv)
q5[qv]=q5[qv&(qv-1)]+zv[__builtin_ctz(qv)].zB;
tail[all]=0;
for(int qv=all-1;qv>=0;--qv){
for(int s=qx[__builtin_popcount(qv)]&~qv;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qv))
tail[qv]=min(tail[qv],tail[qv|(1<<u)]+q5[qv]*zv[u].zP);
}
}
qG zz;
int qv=0;
for(int k=0;k<n;++k){
for(int s=qx[k]&~qv;s;s&=s-1){
int u=__builtin_ctz(s),qd=qv|(1<<u);
if(!(qK[u]&~qv)&&tail[qv]==tail[qd]+q5[qv]*zv[u].zP){
zz.push_back(u);
qv=qd;
break;
}
}
}
qS(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z3,Sol cur,int qU)->void{
if((++calls&4095)==0&&qC()>zI*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qS(zz);
return;
}
for(int s=qx[zz.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qd=z3|(1<<u);
zh qi=cur.qi+q5[z3]*zv[u].zP;
if(qK[u]&~z3||qi+tail[qd]>qj)continue;
zz.push_back(u);
visit(visit,qd,{qi,cur.qe+zo[qU][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qG qX(const qG& hint,bool qg,double focus){
vector<int> z8(n),rel(n),QE(n),qR(n),z6(n);
for(int k=0;k<n;++k){
int u=hint[k];
z6[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
z8[u]=qg?n-1-Lo[u]:Hi[u];
++QE[z8[u]];
qR[u]=(qg?z1[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QE[i];
QE[i]=i+1-zA;
}
qG result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qR[u]||rel[u]>i||z8[u]>bound)continue;
Link zO=qg?zo[u][q8]:zo[q8][u];
double bid=-double(z6[u])/n;
if(focus>0)
bid+=focus*(n*(zO.qp/qm-rho*zO.zt)+.04*z7());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qg?pre[pick]:z1[pick])) --qR[v];
for(int j=i+1;j<z8[pick];++j) --QE[j];
result.push_back(pick);
q8=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qG cover(bool qg=false){
qG qs(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qg?pre[u]:z1[u])) if(Qb[v]!=qA){
Qb[v]=qA;
if(qs[v]<0||self(self,qs[v],qA)){
qs[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qs;
}
qG contract(qG qs,bool qg,bool& unique){
vector<zC> size(zv,zv+n);
vector<qG> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qG qW;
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
auto& dest=qs[u]<0?qW:q7[qs[u]];
dest.insert(dest.end(),q7[u].begin(),q7[u].end());
q7[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qp(const qG& a,const qG& b,double zk,int Qt){
if(a.empty()||b.empty()||qC()>=zk)return;
const qG* ze[2]={&a,&b};
int QR[qw],where[qw],qK[qw]={};
int count[2]={int(a.size()),int(b.size())};
zh zB[2][qw]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QR[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zv[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zh qJ; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qR=0;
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
if(zL<Lo[u]||zL>Hi[u]||qK[u]>zL-index||grid[to].low==INF)continue;
zh qr=zv[u].zP*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qR++]={qr,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qu=qj-zi-grid[0].low;
qG qc;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qc.push_back(move.u);
at=move.to;
}
qS(qc);
if(Qu<0)return;
vector<array<double,2>> value(zA);
double zH=1,low=1,high=0;
for(int it=0;it<Qt&&qC()<zk;++it){
double qm=max(1,Q+qa.qe.qp);
auto zO=[&](int u,int v){ return zo[u][v].qp/qm-zo[u][v].zt*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qR ? -1e100:0.;
for(int h=0;h<zb.qR;++h)
future=max(future,zO(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qJ*zn;
}
}
int q8=n;
zh qN=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zO(q8,cell.move[1].u)>value[at][0]+zO(q8,cell.move[0].u);
if(cell.move[k].qJ>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qJ;
q8=x.u;
qc.push_back(q8);
at=x.to;
}
qS(qc);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qp==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qG zl,const qG& qd){
int a[3][qw],l[3]={},id[qw],at[qw],need[qw][3]={};
zh sum[3][qw]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zl[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zv[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zP=1;
for(int pass=0;pass<9&&qC()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qC()>zI*.65)return false;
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
Link e=zo[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zt*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zv[u].zB)*zv[u].zP*zn*zP;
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
Sol r=eval(q);qS(q);
if(r.qi>qj){zP*=10;continue;}
if(zP>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qL[2][qw],QW=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double q8){
double QY[2][qw]={};
for(int h=0;h<Qt&&qC()<q8;h++){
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
void braid(qG zl,const qG& qd,int qB,double zP,double qb,bool rev,double Q2){
int m=zl.size();
if(m<2||m>96||qC()>=qb)return;
int nx[qw],id[qw],z8[qw],Qn[qw],Qs[qw]={};
qG ze[96];
zC suf[qw];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zl[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
z8[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zv[u];if(rev)swap(a.zP,a.zB);
suf[u]=suf[q8]+a;Qs[u]=Qs[q8]+1;q8=u;
}
}
static zh D[qw][qw],qJ[qw][qw];
static double link[qw][qw];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zh zd=zi;
for(int i=0;i<m;i++)for(int u:ze[i]){
zd+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].zP;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qP[x])[y]||Qn[x]>=z8[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].zP;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zd+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zo[v][u]:zo[u][v];
link[u][v]=e.qp/qm-e.zt*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?qP[j][i]:qP[i][j])||Qn[i]+1>z8[j]||Qn[j]>z8[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qw][qw],Z[qw][qw],P[qw][qw];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zn*n*zP;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:qP[p])[q]||Qn[p]+1>z8[q]||Qn[q]>z8[p]+1)return -1e7;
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
struct End{double val;int qU,q8;zh qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qU,u;};
vector<Record> hist;hist.reserve(2*qB*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.Qy[i]=ze[i][0];
vector<State> qT(1,first),zR;
int size=1;while(size<2*m*qB)size*=2;
vector<int> qA(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qB);
uint64_t QN[qw],zu=67438199;
for(int i=0;i<n;i++){zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;QN[i]=zu;}
double Zd=zP*zn;
double bias[qw];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qC()>qb)return;
buf.clear();
for(int s=0;s<int(qT.size());s++){
const auto& p=qT[s];auto a=p.Qy;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z8[a[i]]<=k){
if(Qf!=-1||z8[a[i]]<k){Qf=-2;break;}
Qf=i;
}
if(Qf==-2)continue;
for(int i=Qf<0?0:Qf;i<(Qf<0?m:Qf+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.q8][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.q8][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qU,u,q.qr+c};
uint64_t key=p.key^QN[u];
int h=key&(size-1);
while(qA[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;who[h]=buf.size();
buf.push_back({key,e,nil,s,i,e.val});
}else{
auto& b=buf[who[h]];
if(e.val>b.top.val){b.alt=b.top;b.top=e;b.merit=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}
if(buf.empty())return;
if(int(buf.size())>qB){
nth_element(buf.begin(),buf.begin()+qB,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qB);
}
zR.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zR[j];
t=qT[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qU,e->q8});e->qU=hist.size()-1;
}
}
qT.swap(zR);
}
for(auto e:{qT[0].top,qT[0].alt})if(e.val>-1e80){
qG qc;
for(int k=e.qU;k>=0;k=hist[k].qU)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qS(qc);
}
}
bool QH(){
qG ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qS(qX(ql,false,0));
qS(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qG qs=cover();
qG qd(n,-1),zl;
for(int u=0;u<n;++u){
if(qs[u]<0) zl.push_back(u);
else qd[qs[u]]=u;
}
if(zl.size()==1)return qa.qi<=qj;
if(zl.size()==3&&weave(zl,qd))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zl.size()>=4&&int(zl.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zl.size();
int qB=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qC()<1.6;z++){
braid(zl,qd,z?qB:qB/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zl.size()==2){
qG ze[2];
for(int s=0;s<2;++s)
for(int u=zl[s];u>=0;u=qd[u]) ze[s].push_back(u);
Qp(ze[0],ze[1],min(zI*.65,qC()+.25),22);
}
if(zm)return false;
qG z6(n);
for(int k=0;k<n;++k) z6[topo[k]]=k;
for(int mode=0;mode<14&&qC()<zI*.25;++mode){
bool back=mode%2;
qG forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q2=back?z1[u]:pre[u];
for(int p:q2){
int& old=forest[u];
if(old<0||(back?z6[p]<z6[old]:z6[p]>z6[old])) old=p;
}
}
bool unique=false;
qG qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z6[qc[i]]=i;
Sol v=eval(qc);
qS(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qS(qX(qc,back,0));
qS(qX(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zv[x],zv[y])>0;});
qS(qX(ql,false,0));
qS(qX(ql,true,0));
return false;
}
bool Qm=false;
qG matching(double qm,double zP,double noise,double qb,const vector<qG>& pieces={}){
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
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q3){
Link e=zo[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zt-e.qp/qm;
continue;
}
double w=rho*zo[u][v].zt-zo[u][v].qp/qm;
if(u<n&&v<n){
if(qP[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zP*max(0LL,-zQ(zv[u],zv[v]))*zn;
}
qr(u,v)=w+noise*z7()/n;
}
vector<int> zU(m,-1),qd(m,-1),qU(m);
vector<double> qz(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zs=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zF=-1;
double QJ=0;
while (u!=-1){
double zd=u==QG?0:QJ-qr(u,qd[u])+qz[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qr(u,j)-qz[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qU[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zU[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zs+1e-12)return false;
QJ=qE[v];
done[v]=1;
zF=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) qz[j]+=qE[j]-QJ;
while (zF>=0){
u=qU[zF];
zU[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qC()>=qb)return{};
if(!augment(row))return{};
}
if(zm&&zP==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q3) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zo[qc[i-1]][qc[i]];
internal+=rho*e.zt-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qC()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z4.qi*zn;
if(Q1<=qa.za()+1e-12)return;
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
leafBound=max(leafBound,Q1);
qS(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=qz;
int QM=0;
for(int u:cycle){
if(qC()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zs=qr(u,v)-qz[v]+Q1-qa.za();
if(augment(u,zs)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
qz=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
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
vector<int> z5(m,-1);
int zj=0;
for(int i=0;i<m;++i) if(z5[i]<0){
for(int j=i;z5[j]<0;j=qd[j]) z5[j]=zj;
++zj;
}
priority_queue<Join> Q3;
auto qO=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qd[u],y=qd[v];
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zj>1){
if(qC()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z5[u]==z5[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qd[u],qd[v]);
--zj;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zJ(double qb){
if(n<12)return;
vector<double> z6(n);
qG cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qC()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zq(min(n,120)));
int center=zq(n),pivot=ans[center];
auto zO=[&](int u,int v){return n*(zo[u][v].qp/qm-rho*zo[u][v].zt);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z7();
switch (iter%4){
case 0: z+=3.*zO(u,v);break;
case 1: z-=2.*max({zO(u,pivot),zO(pivot,u),zO(v,pivot),zO(pivot,v)});break;
case 2: z+=zO(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z6[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z6[a]<z6[b];});
bitset<qw> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qG> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qS(matching(qm,0.,0.,min(qb,qC()+.014),QO));
}
}
struct Node{
zh zB,zX;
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
return qa.qi<=qj&&upperLog<=qa.za()+1e-11;
}
void zg(vector<Node>& q0,vector<Edge>& qe,double qb,bool qD=false,bool full=false){
auto QL=[&](const qG& zz,zh=INF){
if(qD) qS(qG(zz.rbegin(),zz.rend()));
else qS(zz);
};
int end=q0.size()-1;
q0[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qF=q0[i];
int qS=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(q0[x.to].zX==INF)continue;
x.qJ+=q0[x.to].zX;
qF.zX=min(qF.zX,x.qJ);
qe[qS++]=x;
}
qF.end=qS;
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
int z3=0;
for(int i=0;i<end;++i){
auto& qF=q0[i];
int begin=qF.begin;
qF.begin=z3;
if(QF[i]<=Qj) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zh qr=QF[i]+x.qJ;
if(qr>Qj)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z3++]=x;
}
qF.end=z3;
}
qe.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zE=[&](int u,int v){
if(qD) swap(u,v);
return zo[u][v].qp/qm-rho*zo[u][v].zt;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qC()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qC()>=qb)return;
const auto& qF=q0[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zE(x.u,qe[p].u));
x.value=qk-lambda*zn*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zN=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qF=q0[i];
int Ql=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zN+=x.qJ;
qp+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Qj;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qF=q0[i];
int Ql=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zE(q8,qe[p].u);
if(d>qk&&qe[p].qJ<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qJ;
q8=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zn*(double(Qj)-qj-lambda*zN+(lambda-1)*Qj);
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
if(lambda<=1||qC()>=qb||Qj==0||qm<=1)return;
const double q1=log(qm)-1.+Q/qm-(qj-Qj)*zn;
double zF=qa.za()-q1;
struct Label{ double zE; zh money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qU,zh cash,double qM)->void{
if((++calls&2047)==0&&(qC()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qM>zF+1e-12){
QL(qc);
zF=qa.za()-q1;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q0[qF].begin;p<q0[qF].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zE(qU,x.u)+x.value;
if(qM+value+(lambda-1)*cash*zn<=zF+1e-12)continue;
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
double zG=qM+zE(qU,x.u)-x.qJ*zn;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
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
explore(explore,0,n,Qj,0.);
}
void QA(double qb){
using Set=bitset<qw>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qB=0;
for(int u=0;u<n;++u) qB+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qB);
}
if(peak>32&&n>20){
qG qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qw];
uint64_t zu=913187;
for(int u=0;u<n;++u){
zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;
hashes[u]=zu;
}
vector<Prefix> qT(1),zR;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qG qN;
int z8=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++z8;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QS=q0.size();
for(const auto& p:qT){
if((zd&255)==0&&(qC()>qb||qe.size()>680000||q0.size()>240000))return;
q0[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z8;++j) if(!p.z3[qN[j]]){
if(forced>=0){ forced=-2;break; }
forced=qN[j];
}
int branches=0;
if(forced!=-2) for(int u:qN){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(qP[u]&~p.z3).any())continue;
if(++branches>30)return;
Set add=p.z3;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&zR[table[h]].z3!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zR.size()>=25000)return;
qA[h]=k;
table[h]=int(zR.size());
zR.push_back({add,key});
q0.push_back({q0[zd].zB+zv[u].zB,INF,0,0});
}
qe.push_back({u,QS+table[h],q0[zd].zB*zv[u].zP,0});
}
q0[zd].end=int(qe.size());
++zd;
}
if(zR.empty())return;
qT.swap(zR);
}
if(qC()<qb&&qT.size()==1) zg(q0,qe,qb,false,true);
}
struct zM{
int Q0,Q5,QK,end;
};
struct zK{
qG qI;
int zL[qw];
zC zf[qw];
Sol value;
double qy=0;
zh Qj;
explicit zK(qG zz):qI(move(zz)),value(eval(qI)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zL[u]=k;
zf[k+1]=zf[k]+zv[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q7(zM m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zL[v]>=b&&zL[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zL[v]>=b&&zL[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qI[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qI[k]])return false;
}
return true;
}
double test(zM m,double qn,Sol& qZ,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qn;
zh Qe=0;
if(!zm){
zC left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qe=zQ(left,middle+right)+zQ(middle,right);
}
zh qi=value.qi+Qe;
if(qi>Qj)return qn;
int Qy=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zy=zo[Qy][u]+zo[y][tail]-zo[Qy][x]-zo[v][tail];
if(b==c) zy=zy+zo[v][x]-zo[y][u];
else{
int f=qI[b],l=qI[c-1];
zy=zy+zo[v][f]+zo[l][x]-zo[y][f]-zo[l][u];
}
double charge=Qe*zn+rho*zy.zt;
if(qi>qj||value.qi>qj)
charge+=qy*zn*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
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
qZ={qi,value.qe+zy};
return deltaScore;
}
void apply(zM m,Sol qZ){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qZ;
if(value.beats(qa)||value.qi<z4.qi) qS(qI);
}
void zY(double qb,int sweeps){
Qj=max(qj,value.qi);
qy=value.qi>qj?1e9:0;
qG anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qC()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zq(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qC()>=qb)return;
double qn=1e-13;
Sol qZ;
zM qk{};
auto consider=[&](zM m){
Sol zG;
double d=test(m,qn,zG);
if(d>qn){
qn=d;
qk=m;
qZ=zG;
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
apply(qk,qZ);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qw],inE[qw];
void QQ(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qC()<1.14;
if(pr&&!zm&&qj>=z4.qi&&qj-z4.qi<=qj/82)
QW=clamp(.047*qj/(qj-z4.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qG s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zv[i],zv[j])>0;});
int loc[qw];
zC cum[qw];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zv[s[i]];}
static float ql[qw][qw];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zo[i][j].zt-zo[i][j].qp/qm;
if(!zm){
zC p=zv[i]+zv[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zQ(zv[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zQ(zv[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zv[s[b]]);
if(loc[i]>loc[j])d+=zQ(zv[j],zv[i]);
z+=d*zn*.95*QW;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return qP[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qP[j]).any()?0.:-double(ql[i][j]);},zm?.34:.64,15,qC()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qP[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qP[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zM propose(const zK& qc){
int i=zq(n),j=0;
unsigned kind=zq(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z6=min(zq(wanted.size()),zq(wanted.size()));
j=qc.zL[wanted[z6]];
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
int qt=min(n,kind<11?13:49);
j=i+zq(2*qt+1)-qt;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z2=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zq(min(z2/2,8));
int right=zq(2)?left:1+zq(min(z2-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zq(min(z2-1,12));
int k=zq(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zK& r,double temp){
int i=zq(n);
int len=1;
if(zq(3)) len+=zq(min(n-i,zq(3)?4:14));
int e=i+len;
const qG& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zL[p]<i) lo=max(lo,r.zL[p]+1);
for(int s:z1[u]) if(r.zL[s]>=e) hi=min(hi,r.zL[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zO=[&](int a,int b){
return zo[a][b].qp*slope-zo[a][b].zt*rho;
};
auto insert=[&](int a,int b){
return zO(a,x)+zO(y,b)-zO(a,b);
};
zC load=r.zf[e]-r.zf[i];
double q9[qw];
zh spare=r.Qj-r.value.qi;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qr=zQ(r.zf[i]-r.zf[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zn:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qr=zQ(load,r.zf[j+len]-r.zf[e]);
q9[j]=qr<=spare?insert(u,r.at(j+len))-qr*zn:-1e80;
qk=max(qk,q9[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q9[j]+9*temp>qk) sum+=exp((q9[j]-qk)/temp);
q9[j]=sum;
}
int j=lower_bound(q9+lo,q9+hi+1,z7()*sum)-q9;
if(j==i||j>hi)return;
zM m=j<i?zM{j,i,i,e}:zM{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zD(qG a,qG b,bool qg,double qb){
if(a==b||qC()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qw],ib[qw];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qT(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qw]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qC()>=qb)return;
int q1=q0.size();
qd.clear();
for(auto Q6:qT){
int x=Q6.x,y=Q6.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zL=qg?n-1-k:k;
if(zL<Lo[u]||zL>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q4=zv[u];
if(qg) swap(q4.zB,q4.zP);
if(index[i]<q1){
index[i]=int(q0.size());
q0.push_back({q0[at].zB+q4.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zB*q4.zP,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qd.empty())return;
qT.swap(qd);
}
zg(q0,qe,qb,qg);
}
void bridge(zK& r,double temp){
int k=zq(n),u=r.qI[k];
bool qg=zq(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zq(adj.size()),zq(adj.size()))],j=r.zL[v];
if(qg) swap(k,j);
if(j==k+1)return;
zM qk{};
Sol pick;
double zI=temp*log(z7());
auto qO=[&](zM m){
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
void Za(zK& qW,double qb,int qo){
double begin=qC();
if(qb<=begin)return;
bool qY=!zm&&z4.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zm&&qh) heat*=.48;
if(!zm&&qh&&!qo) heat=.094/n;
if(!qY&&!zm&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qG checkpoint=qW.qI;
qW.Qj=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qC()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zm?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qG qa=ans;
zD(qa,qW.qI,qo&1,min(qb,qC()+.006));
zD(checkpoint,qW.qI,!(qo&1),min(qb,qC()+.006));
checkpoint=qW.qI;
nextJoin+=.16;
}
qW.qy=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zK(ans);
if(t>.83) qW.Qj=qj;
if(!qY&&!zm){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qW,temp*.92);
}
for(int q4=0,zA=qY||zm?1024:448;q4<zA;++q4){
zM move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zs=temp*log(z7());
if(qW.test(move,zs,qZ)>zs) qW.apply(move,qZ);
}
}
}
qG Qo(qG ref,int qt,int qB,bool qD,double zP,
double bias,double qb,bool zT=false){
using zw=uint64_t;
if(qC()>=qb||int(ref.size())!=n)return{};
if(qD) reverse(ref.begin(),ref.end());
int loc[qw],rel[qw],z8[qw];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qt,qD?n-1-Hi[u]:Lo[u]);
z8[u]=min(i+qt,qD?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qD?zo[v][u]:zo[u][v];
return n*(e.qp/qm-rho*e.zt);
};
double row[qw]={},col[qw]={};
for(int q4=0;q4<4&&bias>0;++q4){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qt-1);
int right=a==n?n:min(n,loc[a]+2*qt+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q4&1)?b:a,v=(q4&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(z8[u]<n-1)continue; }
else if(rel[u]+1>z8[v]||z8[u]+1<rel[v] ||
(qD?qP[v][u]:qP[u][v]))continue;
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
bool bridgeCost=bias>0&&zP<1.15;
unsigned char scoreBorder[qw][qw]={};int balanceCut[qw]={};
if(bridgeCost){
for(int j=0;j<n;j++)for(int l=max(0,j-2*qt-1);l<j;l++){
int x=ref[j],y=ref[l];
auto at=[&](int a,int b){
if(rel[a]+1>z8[b]||z8[a]+1<rel[b]||(qD?qP[b][a]:qP[a][b])||(qD?(qP[a]&succs[b]):(succs[a]&qP[b])).any())return 0.;
double q=worth(a,b)-row[a]-col[b];
return max(0.,q+.042);
};
int z=min(7,int(53*max(at(x,y),at(y,x))+.5));
scoreBorder[j][l]=scoreBorder[l][j]=z;
balanceCut[l]+=z;balanceCut[j]+=z;
}
}
struct Ze{int u,zc;};
struct End{double qM;int u,zc;};
struct Group{zw qv;End qk,qu;};
vector<Ze> history;
history.reserve(2*qB*n);
vector<Group> qH,qd;
const End empty{-1e80,n,-1};
qH.push_back({(zw(1)<<qt)-1,{0,n,-1},empty});
int size=1;
while (size<qB*(4*qt+8)) size*=2;
vector<int> QZ(size,-1),qA(size,-1);
vector<zw> keys(size);
qd.reserve(qB*(qt+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zV;
int Qc=0;
if(zT){
q0.reserve(n*qB+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qB*4));
list.reserve(qB*(qt+2));
zV.resize(qB*(qt+2)+1);
}
const double Zd=(qD?-1.:1.)*n*zP*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qC()>=qb)return{};
int left=k-qt,right=min(n-1,k+qt);
zw need[64]={},zk[64]={},released=0;
zw full=(zw(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zw(1)<<p;
zk[max(0,z8[u]-k)]|=zw(1)<<p;
for(int a:(qD?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zw(1)<<(loc[a]-left);
}
for(int d=1;d<=qt;++d) zk[d]|=zk[d-1];
zw qz[64][3]={};int owed[64]={};
if(bridgeCost)for(int j=max(0,left);j<=right;j++){
int u=j-left;owed[u]=balanceCut[j];
for(int l=max(0,j-2*qt-1);l<=right;l++){
int z=scoreBorder[j][l];if(!z)continue;
if(l<left)owed[u]-=2*z;
else for(int h=0;h<3;h++)qz[u][h]|=zw(z>>h&1)<<(l-left);
}
}
qd.clear();
list.clear();
for(const Group& g:qH){
zw z0=full&~g.qv;
zw qx=z0&released;
if(!(g.qv&1)) qx&=1;
for(int d=0;d<qt&&qx;++d){
zw Qk=z0&zk[d];
if(__builtin_popcountll(Qk)>=d+1){qx&=Qk;break;}
}
if(!qx)continue;
const double* a=&q3[g.qk.u*(n+1)];
const double* b=&q3[g.qu.u*(n+1)];
zC crossed;
while (qx){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zw bit=zw(1)<<p;
z0^=bit;
if(qx&bit){
qx^=bit;
if(!(need[p]&~g.qv)){
double s=g.qk.qM+a[u],t=g.qu.qM+b[u];
double value=max(s,t)-Zd*zQ(crossed,zv[u]);
if(bridgeCost){
int x=__builtin_popcountll(g.qv&qz[p][0])+2*__builtin_popcountll(g.qv&qz[p][1])+4*__builtin_popcountll(g.qv&qz[p][2]);
value-=(owed[p]-2*x)*.0069;
}
if(k==n-1) value+=q3[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qu.zc};
zw zb=(g.qv|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qd[QZ[h]].qv!=zb) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zb;
QZ[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qM>e.qk.qM){e.qu=e.qk;e.qk=end;}
else if(end.qM>e.qu.qM) e.qu=end;
}
if(zT) list.push_back({Qc+int(&g-qH.data()),u,QZ[h]});
}
}
crossed=crossed+zv[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qB){
nth_element(qd.begin(),qd.begin()+qB,qd.end(),
[](const Group& a,const Group& b){return a.qk.qM>b.qk.qM;});
if(zT){
zw Qd=(zw(1)<<qt)-1;
for(int i=qB;i<int(qd.size());++i) if(qd[i].qv==Qd){
swap(qd[i],qd[qB-1]);
break;
}
}
qd.resize(qB);
}
if(zT){
int q1=q0.size();
q0.resize(q1+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zw key=qd[i].qv;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zV[QZ[h]]=q1+i;
}
int it=0;
for(int j=Qc;j<q1;++j){
Node& qF=q0[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.zb];
if(to<0)continue;
int u=x.u;
zC q4=zv[u];
if(qD) swap(q4.zB,q4.zP);
q0[to].zB=qF.zB+q4.zB;
qe.push_back({u,to,qF.zB*q4.zP,0});
}
qF.end=qe.size();
}
Qc=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qu.qM>-1e75) save(g.qu);
}
qH.swap(qd);
}
qG qc;
for(int i=qH[0].qk.zc;i>=0;i=history[i].zc) qc.push_back(history[i].u);
if(!qD) reverse(qc.begin(),qc.end());
qS(qc);
if(zT&&qC()<qb) zg(q0,qe,qb,qD);
return qc;
}
void bandSearch(qG zd,int w,double qb){
if(qC()>=qb||zd.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qw],qK[qw];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qC()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qv=0;
for(int p:pre[u]) if(where[p]>=left) qv|=1<<(where[p]-left);
qK[j-left]=qv;
}
int nextLayer=q0.size();
qd.clear();
unsigned qx=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qx|=1u<<(i-left);
}
for(int qv:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zh zB=q0[id].zB;
unsigned q2=(qv&1)?qx&~qv:qx&1;
for(;q2;q2&=q2-1){
int j=__builtin_ctz(q2);
if(qK[j]&~qv)continue;
int u=zd[left+j],zb=(qv|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=q0.size();
q0.push_back({zB+zv[u].zB,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zB*zv[u].zP,0});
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
int run=1+zq(6),QR=0;
for(int u:qc){
if(!zq(run)) QR^=1;
ze[QR].push_back(u);
}
Qp(ze[0],ze[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qC()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z1;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zq(i+1)]);
}
qG qc=contract(cover(back),back,unique);
qS(qc);
if(qa.qi>qj) qS(qX(qc,back,0));
}
for(int it=0;qa.qi>qj&&qC()<qb;++it){
if(!q6.empty()){
zK work(q6);
work.zY(min(qb,qC()+.08),12);
if(qa.qi>qj) bandSearch(q6,4,qb);
if(qa.qi>qj&&qC()<qb)
Qo(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qC()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qC()<qb;++t) remix(q6,qb,0);
}
if(qa.qi<=qj)return;
qG qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q2=back?z1[u]:pre[u];
if(!q2.empty()) qs[u]=q2[zq(q2.size())];
}
qG qc=contract(qs,back,unique);
qS(qc);
for(int dir=0;dir<2;++dir){
qG qZ=qX(qc,dir,0);
qS(qZ);
if(qa.qi<=qj)return;
if(!qZ.empty()&&qC()<qb){
zK repair(qZ);
repair.zY(min(qb,qC()+.04),8);
}
}
}
}
qG bundles(const qG& Qd,double jitter,bool inverse){
struct Block{
qG qc;
int rel,z8;
double center;
bitset<qw> in,qU,qd;
};
vector<Block> q7(n);
int zU[qw],Qq[qw];
for(int k=0;k<n;++k){
int u=Qd[k];
zU[u]=u;
Qq[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.z8=Hi[u];
b.qU=qP[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zo[u][v].qp/max(1.,Q+88000.*(n-1))-zo[u][v].zt*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qM=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zy=qM-.5*(row+col);
double zH=zy+.27*qM+jitter*(z7()-.5);
zH-=.12*abs(Qq[u]-Qq[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zU[u],b=zU[v];
if(a==b)continue;
auto& x=q7[a];auto& y=q7[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qU&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qU|y.qU)&~all;
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.z8,y.z8-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qc) zU[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.z8=hi;x.in=all;x.qU=pre;x.qd=z1;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q7[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.z8+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qG hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qX(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qC()>=stop)return;
double begin=qC();
int tries=0;
static int ban[qw][qw];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qw]={},in[qw]={};
auto w=[&](int u,int v){
Link z=zo[u][v];return z.qp*denom-z.zt*rho;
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
int Qh[qw]={},Zc=0;
qG qH=ans;
double qU=qa.za();
static float qr[qw][qw];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qw][qw];
vector<pair<int,int>> touched;
auto zA=[&](const qG& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qH[k-1],v=qH[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q5=6;
zK QD(ans);
double QB=0;
while(qC()<stop){
double rent=0;
if(QW>1){
qU=QD.value.za()-QB;
rent=(QW-1)*zn*clamp(6.2*(stop-qC())/(stop-begin)-.54,0.,1.);
}
zK r=QD;
double zZ=QB,Qa=0;
qG branch;
double zS=-1e90;
double zx=qa.za();
++tries;++qA;
int op=0;
double ticket=z7()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zq(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zq(2);
double zr=qm*(.3+z7())*(1.25-.82*(qC()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zq(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zL[list[zq(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zq(n+1-l);
if(zq(2))cut+=l;
}
for(int z=op==1?2+zq(14):0;z>0;--z){
int k=1+zq(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qy=3;
if(QW>1||(!narrow&&zq(8))){
struct Q9{
zK r;
int Qk;
double qy;
};
struct Pick{
zM m;Sol v;
int qd,who,u,vv;
double qM,tax;
};
vector<Q9> qT,QC;
qT.reserve(10);QC.reserve(10);
qT.push_back({QD,cut,QB});
double QV=.81+.14*z7();
int Qi=4+zq(4);
static int Qb[qw][qw];
for(int z=0;z<min(Qv,17)&&qC()<stop;z++){
Pick top[10];int num=0;
double qn=qU-.24/n;
for(int j=0;j<int(qT.size());j++){
auto& qF=qT[j];auto& p=qF.r;
int k=qF.Qk;
Qb[p.at(k-1)][p.at(k)]=qA;
double zd=p.value.za()-qF.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qA)return;
zh Qe=mode==0?0:zQ(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qi+Qe>qj)return;
double q=zd+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qe*zn;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qe-QD.value.qi);
if(val+.3*zr<=qn)return;
val+=.3*zr*z7();
if(val<=qn)return;
int zL=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zL=r;break;}
if(zL<num&&val<=top[zL].qM)return;
zM mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qe,p.value.qe+zo[l][y]+zo[m][t]+zo[h][x]-zo[l][x]-zo[m][y]-zo[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qy+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zL==num)num=min(num+1,Qi);
while(zL&&top[zL-1].qM<val){top[zL]=top[zL-1];zL--;}
top[zL]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qM;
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
if(k)for(int v:outE[p.qI[k-1]]){
add(p.zL[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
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
for(int u:outE[p.qI[k-1]]){
int i=p.zL[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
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
if(zm)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qT[p.who].r,p.qd,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qM=p.v.za()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qM>max(zS,qU-.16/n)){zS=qM;branch=row.qI;Qa=p.tax;}
}
if(qa.za()>zx+1e-12)break;
qT.swap(QC);
}
}else
for(int t=0;t<Qv&&qC()<stop;t++){
zM qk{};
Sol qZ;
double high=-1e9,zs=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zM QT{};
double bias=.019/n;
auto qO=[&](zM m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qI[b]]+qr[r.qI[c-1]][x]-qr[y][r.qI[b]]-qr[r.qI[c-1]][u];
zC X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zh dc=zQ(X,Y+Z)+zQ(Y,Z);
zh qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qp=zy-zn*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zs)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qA)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qI[b]]==qA||ban[r.qI[c-1]][x]==qA)return;
check(z,r.qI[b],a+d-c);check(r.qI[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zr*z7();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qu;qu=zc;zc=ql;QT=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zq(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zc)return;
Qh[i]=Zc;zc=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qO({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qO({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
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
high=merit;qk=QT;qZ=ins;qd=send;
zs=max(zs,high-bias-floorGap*credit-zr);
}
}
};
++Zc;
int rad=narrow?17:close?7:zq(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zL[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zL[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qk;
auto qy=[&](int k){return qq[r.at(k-1)][r.at(k)];};
zZ-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(qk,qZ);
zZ+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.za()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.za()-zZ>zS&&r.value.za()-zZ>qU-.175/n){
zS=r.value.za()-zZ;Qa=zZ;branch=r.qI;
}
if(r.value.za()<zx-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zD(ans,r.qI,zq(2),stop);
bool win=qa.za()>zx+1e-12;
if(win){zW=0;q5=max(6,q5-2);}
else if(++zW%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qU?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qH=ans;QD=zK(ans);QB=zA(ans);qU=qa.za()-QB;
}else if(zS+Qa>zx-.86/n&&zS>qU+drift*log(z7())){
qH=move(branch);qU=zS;QB=Qa;QD=zK(qH);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zq(n-1),u=qH[j-1],v=qH[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QB=zA(qH);qU=QD.value.za()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qC()+.75,zI*.35));
if(!qh) QA(min(hard*.2,qC()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zm))qf=min(qf,qC()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qC()>=qf)return;
QQ();
if(qh){
qS(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zm){
for(int t=0;t<3&&!Qm&&qC()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qS(matching(denom,0.,0.,min(qf*.30,qC()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zK Zb(ans);
Zb.zY(min(qf,qC()+.14),16);
if(zm&&qh) zJ(min(qf,qC()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zS=!qh&&z2<75*n;
qG Qg=q6;
if(!qh&&z4.qi<qj-qj/200){
for(int q4=0;q4<4&&qC()<qf*.13;++q4){
qG qc=bundles(q4<2?q6:ans,.02+q4*.019,q4%2);
if(eval(qc).qi>qj)continue;
zK zu(qc);
qS(qc);
zu.zY(min(qf,qC()+.023),5);
zD(ans,zu.qI,q4%2,min(qf,qC()+.012));
}
}
double QX=qa.za();
int zW=0;
for(int qo=0;qC()<qf;++qo){
if(qa.za()>QX+1e-8){QX=qa.za();zW=0;}
else ++zW;
if(zW>=5&&qC()>.94&&(n<=68||z2<=9*n))break;
bool qY=!zm&&z4.qi>=qj-qj/200;
if(zS&&!qY&&qC()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qG zu=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qC()+.50),true);
if(eval(zu).qi<=qj){
zK tune(zu);
tune.zY(min(qf,qC()+.03),5);
}
}
if(!qh&&qC()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qC()+(qY?.25:.12)));
}
if(qY&&!qh&&qC()<qf){
int qt=qo%3==0?14:qo%3==1?21:10;
int qB=min(520,106000/n);
Qo(qo%3==0?q6:ans,qt,qB,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qC()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qC()+.035);
for(int k=0;k<3&&qC()<qb;++k) remix(ans,qb,qY?10:2);
}
if(zm&&qh&&qo) zJ(min(qf,qC()+.15));
qG old=ans;
qG qc=ans;
if(qo%4==2&&(qY||qh||qo>4)){
qG qu=(!qY&&!qh)?
bundles(q6,.1,zq(2)):qX(q6,zq(2),.6+z7()*2.);
Sol v=eval(qu);
if(v.qi<=qj){
qS(qu);
qc=move(qu);
} else if(qY) qc=q6;
}
if(qo&&qh&&qo%3==1){
qG qu=matching(max(1,Q+qa.qe.qp),zm?0.:5.,.02*z7(),min(qf,qC()+.12));
if(eval(qu).qi<=qj){
qS(qu);
qc=move(qu);
}
}
zK work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zS&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qC()+slice),qo);
if(!qh&&qC()<qf){
double qb=min(qf,qC()+.050);
zD(ans,work.qI,qo&1,qb);
zD(ans,Qg,!(qo&1),qb);
zD(ans,old,qo&1,qb);
Qg=work.qI;
}
if(qC()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zK polish(ans);
polish.zY(min(qf,qC()+.06),8);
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
