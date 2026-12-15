#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qB = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qz = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zK = 4.30;
double qw(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zm(int count){ return (uint64_t(rng())*count)>>32; }
double z5(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t qO=0,size=0;
int qc(){
if(qO==size){
size=fread(buffer,1,sizeof buffer,stdin);
qO=0;
if(!size)return -1;
}
return buffer[qO++];
}
zh qW(bool QN=false){
int c=qc();
while (c>=0&&c<=' ') c=qc();
zh value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qc();
}
if(!QN)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qc(); c>='0'&&c<='9'; c=qc(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zs;
struct Link{
int qq=0,zw=0;
Link operator+(Link b) const{ return{qq+b.qq,zw+b.zw}; }
Link operator-(Link b) const{ return{qq-b.qq,zw-b.zw}; }
};
struct zy{
zh zq=0,zO=0;
zy operator+(zy b) const{ return{zq+b.zq,zO+b.zO}; }
zy operator-(zy b) const{ return{zq-b.zq,zO-b.zO}; }
};
zh zS(zy a,zy b){ return b.zq*a.zO-a.zq*b.zO; }
int n,Q,Lo[qz],Hi[qz];
zh qj,zi;
double zp;
zy zv[qz];
Link zr[qz][qz];
qB pre[qz],z4[qz],topo;
bitset<qz> q5[qz],succs[qz];
bool qh=true,zo=true;
struct Sol{
zh qi=INF;
Link qf;
double zc() const{
return log(max(1e-100,double(Q+qf.qq))) - qi*zp - qf.zw*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return zc()>qv.zc()+1e-13;
}
};
Sol qa,z9;
qB ans,q8;
bool readProblem(){
n=zs.qW();
if(n<1||n>=qz)return false;
zh Q5=zs.qW();
qj=zs.qW();
zp=1./qj;
for(int i=0;i<n;++i){
Q+=zs.qW(true);
zv[i]={zs.qW(),zs.qW()};
zi+=Q5*zv[i].zO+zs.qW()*zv[i].zq;
if(zS(zv[i],zv[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].qq=zs.qW(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].zw=zs.qW(true);
int m=zs.qW();
qh=(m==0);
while (m--){
int u=zs.qW()-1,v=zs.qW()-1;
z4[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qS(n);
for(int u=0;u<n;++u){
Lo[u]=zs.qW()-1;
Hi[u]=zs.qW()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qS[u]=pre[u].size();
if(!qS[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q5[u].count()));
for(int v:z4[u]){
q5[v]|=q5[u];
q5[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qS[v]) topo.push_back(v);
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
Sol eval(const qB& qe){
if(int(qe.size())!=n)return{};
Sol value{zi,{}};
zh context=0;
bitset<qz> z6;
int za=n;
for(int k=0;k<n;++k){
int u=qe[k];
if(u<0||u>=n||z6[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!z6[v])return{};
z6.set(u);
value.qi+=context*zv[u].zO;
context+=zv[u].zq;
value.qf=value.qf+zr[za][u];
za=u;
}
return value;
}
void qT(const qB& qe){
Sol v=eval(qe);
if(v.qi<z9.qi){
z9=v;
q8=qe;
}
if(v.beats(qa)){
qa=v;
ans=qe;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qJ(n),qx(n),q7(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qx[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q7[qC]=q7[qC&(qC-1)]+zv[__builtin_ctz(qC)].zq;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qx[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q7[qC]*zv[u].zO);
}
}
qB zB;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qx[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qc=qC|(1<<u);
if(!(qJ[u]&~qC)&&tail[qC]==tail[qc]+q7[qC]*zv[u].zO){
zB.push_back(u);
qC=qc;
break;
}
}
}
qT(zB);
if(n>11)return false;
zB.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z8,Sol cur,int qU)->void{
if((++calls&4095)==0&&qw()>zK*.55) done=false;
if(!done)return;
if(z8==all){
if(cur.beats(qa)) qT(zB);
return;
}
for(int s=qx[zB.size()]&~z8;s;s&=s-1){
int u=__builtin_ctz(s),qc=z8|(1<<u);
zh qi=cur.qi+q7[z8]*zv[u].zO;
if(qJ[u]&~z8||qi+tail[qc]>qj)continue;
zB.push_back(u);
visit(visit,qc,{qi,cur.qf+zr[qU][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qB qY(const qB& hint,bool qd,double focus){
vector<int> Qd(n),rel(n),QE(n),qS(n),zC(n);
for(int k=0;k<n;++k){
int u=hint[k];
zC[u]=qd?n-1-k:k;
rel[u]=qd?n-1-Hi[u]:Lo[u];
Qd[u]=qd?n-1-Lo[u]:Hi[u];
++QE[Qd[u]];
qS[u]=(qd?z4[u]:pre[u]).size();
}
for(int i=0,zD=0;i<n;++i){
zD+=QE[i];
QE[i]=i+1-zD;
}
qB result;
int za=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qS[u]||rel[u]>i||Qd[u]>bound)continue;
Link zR=qd?zr[u][za]:zr[za][u];
double bid=-double(zC[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qq/qn-rho*zR.zw)+.04*z5());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qS[pick]=-1;
for(int v:(qd?pre[pick]:z4[pick])) --qS[v];
for(int j=i+1;j<Qd[pick];++j) --QE[j];
result.push_back(pick);
za=pick;
}
if(qd) reverse(result.begin(),result.end());
return result;
}
qB cover(bool qd=false){
qB qt(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qd?pre[u]:z4[u])) if(Qc[v]!=qA){
Qc[v]=qA;
if(qt[v]<0||self(self,qt[v],qA)){
qt[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qt;
}
qB contract(qB qt,bool qd,bool& unique){
vector<zy> size(zv,zv+n);
vector<qB> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qB qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zh zA=u<0?0:zS(size[u],size[v]);
if(u<0||(qd?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qX:q9[qt[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qd) reverse(qX.begin(),qX.end());
return qX;
}
void Qp(const qB& a,const qB& b,double zl,int Qt){
if(a.empty()||b.empty()||qw()>=zl)return;
const qB* q2[2]={&a,&b};
int QT[qz],where[qz],qJ[qz]={};
int count[2]={int(a.size()),int(b.size())};
zh zq[2][qz]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*q2[s])[j];
QT[u]=s;
where[u]=j;
zq[s][j+1]=zq[s][j]+zv[u].zq;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QT[u]!=QT[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zD=(count[0]+1)*stride;
struct Step{ zh qH; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qS=0;
};
vector<Cell> grid(zD);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zF=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*q2[s])[index],to=at+(s?1:stride);
if(zF<Lo[u]||zF>Hi[u]||qJ[u]>zF-index||grid[to].low==INF)continue;
zh qs=zv[u].zO*(zq[0][i]+zq[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qS++]={qs,u,to};
}
for(int k=0;k<state.qS;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qu=qj-zi-grid[0].low;
qB qe;
for(int at=0;at!=zD-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qe.push_back(move.u);
at=move.to;
}
qT(qe);
if(Qu<0)return;
vector<array<double,2>> value(zD);
double zJ=1,low=1,high=0;
for(int it=0;it<Qt&&qw()<zl;++it){
double qn=max(1,Q+qa.qf.qq);
auto zR=[&](int u,int v){ return zr[u][v].qq/qn-zr[u][v].zw*rho; };
for(int at=zD-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qS;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qS ? -1e100:0.;
for(int h=0;h<zd.qS;++h)
future=max(future,zR(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qH*zp;
}
}
int za=n;
zh qM=Qu;
qe.clear();
bool constrained=false;
for(int at=0;at!=zD-1;){
auto& cell=grid[at];
int k=0;
if(cell.qS==2){
k=value[at][1]+zR(za,cell.move[1].u)>value[at][0]+zR(za,cell.move[0].u);
if(cell.move[k].qH>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qH;
za=x.u;
qe.push_back(za);
at=x.to;
}
qT(qe);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qf.qq==qn)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qB zn,const qB& qc){
int a[3][qz],l[3]={},id[qz],at[qz],need[qz][3]={};
zh sum[3][qz]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qc[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zv[u].zq;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zO=1;
for(int pass=0;pass<9&&qw()<zK*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qw()>zK*.65)return false;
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
double d=(!k?0:p[j])+e.qq/qn-e.zw*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zv[u].zq)*zv[u].zO*zp*zO;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qB q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qT(q);
if(r.qi>qj){zO*=10;continue;}
if(zO>1)return false;
if(qn==Q+r.qf.qq)return true;
qn=max(1,Q+r.qf.qq);
}
return false;
}
double qK[2][qz],QY=1;
bool pr;
template<class F>void QA(F c,double Qw,int Qt,double za){
double Q0[2][qz]={};
for(int h=0;h<Qt&&qw()<za;h++){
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
memcpy(qK,Q0,sizeof Q0);
}
void braid(qB zn,const qB& qc,int qp,double zO,double qb,bool rev,double Q3){
int m=zn.size();
if(m<2||m>96||qw()>=qb)return;
int nx[qz],id[qz],Qd[qz],Qn[qz],Qs[qz]={};
qB q2[96];
zy suf[qz];
for(int i=0;i<m;i++){
auto& l=q2[i];
for(int u=zn[i];u>=0;u=qc[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int za=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=za;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zy a=zv[u];if(rev)swap(a.zO,a.zq);
suf[u]=suf[za]+a;Qs[u]=Qs[za]+1;za=u;
}
}
static zh D[qz][qz],qH[qz][qz];
static double link[qz][qz];
double qn=max(1,Q+max(qa.qf.qq,60000*(n-1)));
zh zf=zi;
for(int i=0;i<m;i++)for(int u:q2[i]){
zf+=(suf[u].zq-suf[nx[u]].zq)*suf[nx[u]].zO;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(q2[i].size())-1;a>=0;a--)for(int b=int(q2[j].size())-1;b>=0;b--){
int u=q2[i][a],v=q2[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q5[x])[y]||Qn[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zq-suf[nx[x]].zq)*suf[y].zO;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zf+=D[q2[i][0]][q2[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zr[v][u]:zr[u][v];
link[u][v]=e.qq/qn-e.zw*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q5[j][i]:q5[i][j])||Qn[i]+1>Qd[j]||Qn[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qz][qz],Z[qz][qz],P[qz][qz];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zp*n*zO;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q5[p])[q]||Qn[p]+1>Qd[q]||Qn[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(q2[i].size())-1;a>=0;a--)for(int b=int(q2[j].size())-1;b>=0;b--){
int u=q2[i][a],v=q2[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qU,za;zh qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qU,u;};
vector<Record> hist;hist.reserve(2*qp*n);
State first{};first.alt=nil;first.top={0,-1,n,zf};
for(int i=0;i<m;i++)first.Qy[i]=q2[i][0];
vector<State> qI(1,first),zT;
int size=1;while(size<2*m*qp)size*=2;
vector<int> qA(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qp);
uint64_t QO[qz],zx=67438199;
for(int i=0;i<n;i++){zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;QO[i]=zx;}
double Ze=zO*zp;
double bias[qz];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q3/n;
for(int k=0;k<n;k++){
if(qw()>qb)return;
buf.clear();
for(int s=0;s<int(qI.size());s++){
const auto& p=qI[s];auto a=p.Qy;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qh!=-1||Qd[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z4[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qj?p.top.val+link[p.top.za][u]:-1e90;
double y=p.alt.qs+c<=qj?p.alt.val+link[p.alt.za][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qU,u,q.qs+c};
uint64_t key=p.key^QO[u];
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
if(int(buf.size())>qp){
nth_element(buf.begin(),buf.begin()+qp,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qp);
}
zT.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zT[j];
t=qI[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qU,e->za});e->qU=hist.size()-1;
}
}
qI.swap(zT);
}
for(auto e:{qI[0].top,qI[0].alt})if(e.val>-1e80){
qB qe;
for(int k=e.qU;k>=0;k=hist[k].qU)qe.push_back(hist[k].u);
if(!rev)reverse(qe.begin(),qe.end());
qT(qe);
}
}
bool QI(){
qB ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qT(qY(ql,false,0));
qT(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qB qt=cover();
qB qc(n,-1),zn;
for(int u=0;u<n;++u){
if(qt[u]<0) zn.push_back(u);
else qc[qt[u]]=u;
}
if(zn.size()==1)return qa.qi<=qj;
if(zn.size()==3&&weave(zn,qc))return true;
int z7=0;
for(int u=0;u<n;u++)z7+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z7>60*n){
int m=zn.size();
int qp=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qw()<1.6;z++){
braid(zn,qc,z?qp:qp/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qB q2[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qc[u]) q2[s].push_back(u);
Qp(q2[0],q2[1],min(zK*.65,qw()+.25),22);
}
if(zo)return false;
qB zC(n);
for(int k=0;k<n;++k) zC[topo[k]]=k;
for(int mode=0;mode<14&&qw()<zK*.25;++mode){
bool back=mode%2;
qB forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z4[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?zC[p]<zC[old]:zC[p]>zC[old])) old=p;
}
}
bool unique=false;
qB qe=contract(forest,back,unique);
for(int i=0;i<n;++i) zC[qe[i]]=i;
Sol v=eval(qe);
qT(qe);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qT(qY(qe,back,0));
qT(qY(qe,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zS(zv[x],zv[y])>0;});
qT(qY(ql,false,0));
qT(qY(ql,true,0));
return false;
}
bool Qm=false;
qB matching(double qn,double zO,double noise,double qb,const vector<qB>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qB& qc){
qB qe;
qe.reserve(n);
for(int u=qc[m-1];u!=m-1;u=qc[u]){
if(!q4) qe.push_back(u);
else qe.insert(qe.end(),pieces[u].begin(),pieces[u].end());
}
return qe;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q4){
Link e=zr[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zw-e.qq/qn;
continue;
}
double w=rho*zr[u][v].zw-zr[u][v].qq/qn;
if(u<n&&v<n){
if(q5[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zO*max(0LL,-zS(zv[u],zv[v]))*zp;
}
qs(u,v)=w+noise*z5()/n;
}
vector<int> zX(m,-1),qc(m,-1),qU(m);
vector<double> zj(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zu=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zH=-1;
double QK=0;
while (u!=-1){
double zf=u==QH?0:QK-qs(u,qc[u])+zj[qc[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zf+qs(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qU[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zX[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zu+1e-12)return false;
QK=qE[v];
done[v]=1;
zH=v;
u=zX[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qE[j]-QK;
while (zH>=0){
u=qU[zH];
zX[zH]=u;
swap(qc[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qw()>=qb)return{};
if(!augment(row))return{};
}
if(zo&&zO==0&&noise==0&&qn==Q+qa.qf.qq){
double internal=0;
if(q4) for(auto& qe:pieces) for(int i=1;i<int(qe.size());++i){
Link e=zr[qe[i-1]][qe[i]];
internal+=rho*e.zw-e.qq/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qv)->void{
if(qw()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qc[i]);
double Q2=log(qn)-1.+Q/qn-sum-z9.qi*zp;
if(Q2<=qa.zc()+1e-12)return;
vector<int> cycle;
bitset<qz> z6;
for(int i=0;i<m;++i) if(!z6[i]){
int size=0;
vector<int> Qx;
for(int u=i;!z6[u];u=qc[u]){
z6.set(u);
++size;
if(!locked[qc[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qT(expand(qc));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qc,oldOwner=zX;
auto oldPotential=zj;
int QN=0;
for(int u:cycle){
if(qw()>=qb||explored>40000){complete=false;break;}
int v=qc[u];
qc[u]=zX[v]=-1;
forbidden[u*m+v]=1;
double zu=qs(u,v)-zj[v]+Q2-qa.zc();
if(augment(u,zu)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qc=oldNext;
zX=oldOwner;
zj=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qc[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q4&&leafBound<=qa.zc()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> Qa(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(Qa[i]<0){
for(int j=i;Qa[j]<0;j=qc[j]) Qa[j]=zk;
++zk;
}
priority_queue<Join> Q4;
auto qR=[&](int u,int v){
if(Qa[u]==Qa[v])return;
int x=qc[u],y=qc[v];
Q4.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qR(u,v);
while (zk>1){
if(qw()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(Qa[u]==Qa[v]||qc[u]!=x||qc[v]!=y)continue;
int old=Qa[v];
for(int& id:Qa) if(id==old) id=Qa[u];
swap(qc[u],qc[v]);
--zk;
for(int i=0;i<m;++i){ qR(u,i);qR(v,i); }
}
return expand(qc);
}
void zL(double qb){
if(n<12)return;
vector<double> zC(n);
qB cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qw()<qb;++iter){
double qn=max(1,Q+qa.qf.qq);
int size=min(n-1,25+zm(min(n,120)));
int center=zm(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zr[u][v].qq/qn-rho*zr[u][v].zw);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z5();
switch (iter%4){
case 0: z+=3.*zR(u,v);break;
case 1: z-=2.*max({zR(u,pivot),zR(pivot,u),zR(v,pivot),zR(pivot,v)});break;
case 2: z+=zR(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
zC[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return zC[a]<zC[b];});
bitset<qz> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qB> QQ(1);
for(int i=0;i<n;++i){
if(split[i]) QQ.emplace_back();
QQ.back().push_back(ans[i]);
}
QQ.push_back({n});
qT(matching(qn,0.,0.,min(qb,qw()+.014),QQ));
}
}
struct Node{
zh zq,z0;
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
return qa.qi<=qj&&upperLog<=qa.zc()+1e-11;
}
void qZ(vector<Node>& qP,vector<Edge>& qf,double qb,bool qN=false,bool full=false){
auto QM=[&](const qB& zB,zh=INF){
if(qN) qT(qB(zB.rbegin(),zB.rend()));
else qT(zB);
};
int end=qP.size()-1;
qP[end].z0=0;
for(int i=end-1;i>=0;--i){
Node& qF=qP[i];
int qT=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qf[j];
if(qP[x.to].z0==INF)continue;
x.qH+=qP[x.to].z0;
qF.z0=min(qF.z0,x.qH);
qf[qT++]=x;
}
qF.end=qT;
for(int j=qF.begin;j<qF.end;++j) qf[j].qH-=qF.z0;
}
if(qP[0].z0>=INF)return;
const zh Qj=qj-zi-qP[0].z0;
qB qe;
qe.reserve(n);
for(int i=0;i!=end;){
int e=qP[i].begin;
while (qf[e].qH) ++e;
qe.push_back(qf[e].u);
i=qf[e].to;
}
QM(qe,qj-Qj);
if(Qj<0)return;
vector<zh> QG(qP.size(),INF);
QG[0]=0;
int z8=0;
for(int i=0;i<end;++i){
auto& qF=qP[i];
int begin=qF.begin;
qF.begin=z8;
if(QG[i]<=Qj) for(int j=begin;j<qF.end;++j){
Edge x=qf[j];
zh qs=QG[i]+x.qH;
if(qs>Qj)continue;
QG[x.to]=min(QG[x.to],qs);
qf[z8++]=x;
}
qF.end=z8;
}
qf.resize(z8);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qf.qq);
auto zG=[&](int u,int v){
if(qN) swap(u,v);
return zr[u][v].qq/qn-rho*zr[u][v].zw;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qw()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qw()>=qb)return;
const auto& qF=qP[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qf[j];
const auto& dest=qP[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qf[p].value+zG(x.u,qf[p].u));
x.value=qk-lambda*zp*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zQ=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qF=qP[i];
int Ql=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qf[p].value+zG(prevJob,qf[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qf[Ql];
zQ+=x.qH;
qq+=zG(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Qj;
qe.clear();
int za=n;
for(int i=0;i!=end;){
const Node& qF=qP[i];
int Ql=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qf[p].value+zG(za,qf[p].u);
if(d>qk&&qf[p].qH<=left){
qk=d;
Ql=p;
}
}
auto& x=qf[Ql];
qe.push_back(x.u);
left-=x.qH;
za=x.u;
i=x.to;
}
QM(qe,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+qq
+zp*(double(Qj)-qj-lambda*zQ+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qj&&(lambda==1||zQ==Qj) &&
qn!=max(1,Q+qa.qf.qq)&&pass<4){
qn=max(1,Q+qa.qf.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Qj){
lo=lambda; lowGain=qq; lowCost=zQ;
} else{
hi=lambda; highGain=qq; highCost=zQ;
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
if(lambda<=1||qw()>=qb||Qj==0||qn<=1)return;
const double qO=log(qn)-1.+Q/qn-(qj-Qj)*zp;
double zH=qa.zc()-qO;
struct Label{ double zG; zh money; int qc; };
vector<int> first(qf.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qe.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qU,zh cash,double qL)->void{
if((++calls&2047)==0&&(qw()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qL>zH+1e-12){
QM(qe);
zH=qa.zc()-qO;
}
return;
}
pair<double,int> qV[64];
int count=0;
for(int p=qP[qF].begin;p<qP[qF].end;++p){
const Edge& x=qf[p];
if(x.qH>cash)continue;
double value=zG(qU,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zp<=zH+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&qV[j-1].first<value){
qV[j]=qV[j-1];
--j;
}
qV[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=qV[k].second;
const Edge& x=qf[p];
zh rest=cash-x.qH;
double zI=qL+zG(qU,x.u)-x.qH*zp;
bool dominated=false;
int *link=&first[p],z6=0;
while (*link>=0&&z6++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zG>=zI){dominated=true;break;}
if(z.money<=rest&&z.zG<=zI) *link=z.qc;
else link=&z.qc;
}
if(dominated)continue;
labels.push_back({zI,rest,first[p]});
first[p]=int(labels.size())-1;
qe.push_back(x.u);
go(go,x.to,x.u,rest,zI);
qe.pop_back();
}
};
explore(explore,0,n,Qj,0.);
}
void QB(double qb){
using Set=bitset<qz>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qp=0;
for(int u=0;u<n;++u) qp+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qp);
}
if(peak>32&&n>20){
qB qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z8; uint64_t key; };
uint64_t hashes[qz];
uint64_t zx=913187;
for(int u=0;u<n;++u){
zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;
hashes[u]=zx;
}
vector<Prefix> qI(1),zT;
vector<Node> qP(1,{0,INF,0,0});
vector<Edge> qf;
vector<int> table(65536,-1),qA(65536,-1);
int zf=0;
for(int k=0;k<n;++k){
qB qM;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QU=qP.size();
for(const auto& p:qI){
if((zf&255)==0&&(qw()>qb||qf.size()>680000||qP.size()>240000))return;
qP[zf].begin=int(qf.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z8[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z8[u]||(q5[u]&~p.z8).any())continue;
if(++branches>30)return;
Set add=p.z8;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&zT[table[h]].z8!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zT.size()>=25000)return;
qA[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
qP.push_back({qP[zf].zq+zv[u].zq,INF,0,0});
}
qf.push_back({u,QU+table[h],qP[zf].zq*zv[u].zO,0});
}
qP[zf].end=int(qf.size());
++zf;
}
if(zT.empty())return;
qI.swap(zT);
}
if(qw()<qb&&qI.size()==1) qZ(qP,qf,qb,false,true);
}
struct zP{
int Q1,Q6,QL,end;
};
struct zN{
qB qG;
int zF[qz];
zy zg[qz];
Sol value;
double qy=0;
zh Qj;
explicit zN(qB zB):qG(move(zB)),value(eval(qG)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zF[u]=k;
zg[k+1]=zg[k]+zv[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q8(zP m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z4[u]) if(zF[v]>=b&&zF[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zF[v]>=b&&zF[v]<c)return false;
}
int QR=(d-c)-(b-a);
if(QR>0){
for(int k=b;k<c;++k) if(k+QR>Hi[qG[k]])return false;
} else if(QR<0){
for(int k=b;k<c;++k) if(k+QR<Lo[qG[k]])return false;
}
return true;
}
double test(zP m,double qo,Sol& q1,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qo;
zh Qg=0;
if(!zo){
zy left=zg[b]-zg[a],middle=zg[c]-zg[b],right=zg[d]-zg[c];
Qg=zS(left,middle+right)+zS(middle,right);
}
zh qi=value.qi+Qg;
if(qi>Qj)return qo;
int Qy=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zA=zr[Qy][u]+zr[y][tail]-zr[Qy][x]-zr[v][tail];
if(b==c) zA=zA+zr[v][x]-zr[y][u];
else{
int f=qG[b],l=qG[c-1];
zA=zA+zr[v][f]+zr[l][x]-zr[y][f]-zr[l][u];
}
double charge=Qg*zp+rho*zA.zw;
if(qi>qj||value.qi>qj)
charge+=qy*zp*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zf=Q+value.qf.qq;
double gainChange=0;
if(zA.qq){
if(zf>0&&zf+zA.qq>0){
double r=double(zA.qq)/zf;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zA.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QJ&&!Q8(m)))return qo;
q1={qi,value.qf+zA};
return deltaScore;
}
void apply(zP m,Sol q1){
auto [a,b,c,d]=m;
auto begin=qG.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q1;
if(value.beats(qa)||value.qi<z9.qi) qT(qG);
}
void z1(double qb,int sweeps){
Qj=max(qj,value.qi);
qy=value.qi>qj?1e9:0;
qB anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qw()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zm(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qw()>=qb)return;
double qo=1e-13;
Sol q1;
zP qk{};
auto consider=[&](zP m){
Sol zI;
double d=test(m,qo,zI);
if(d>qo){
qo=d;
qk=m;
q1=zI;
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
apply(qk,q1);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qz],inE[qz];
void QS(){
int z7=0;for(int i=0;i<n;i++)z7+=Hi[i]-Lo[i];
pr=z7>=70*n&&n>50&&qw()<1.14;
if(pr&&!zo&&qj>=z9.qi&&qj-z9.qi<=qj/82)
QY=clamp(.047*qj/(qj-z9.qi+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qn=max(qn*.8,double(Q+qa.qf.qq));
qB s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zS(zv[i],zv[j])>0;});
int loc[qz];
zy cum[qz];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zv[s[i]];}
static float ql[qz][qz];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zr[i][j].zw-zr[i][j].qq/qn;
if(!zo){
zy p=zv[i]+zv[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zS(zv[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zS(zv[s[a]],cum[l]-cum[a+1])+zS(cum[b]-cum[l],zv[s[b]]);
if(loc[i]>loc[j])d+=zS(zv[j],zv[i]);
z+=d*zp*.95*QY;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any()?0.:-double(ql[i][j]);},zo?.34:.64,15,qw()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zP propose(const zN& qe){
int i=zm(n),j=0;
unsigned kind=zm(16);
if(kind<8){
int u=qe.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int zC=min(zm(wanted.size()),zm(wanted.size()));
j=qe.zF[wanted[zC]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zm(kind>=6?min(33,n):7);
if(zm(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zm(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zm(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z7=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zm(min(z7/2,8));
int right=zm(2)?left:1+zm(min(z7-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zm(min(z7-1,12));
int k=zm(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QW(zN& r,double temp){
int i=zm(n);
int len=1;
if(zm(3)) len+=zm(min(n-i,zm(3)?4:14));
int e=i+len;
const qB& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zF[p]<i) lo=max(lo,r.zF[p]+1);
for(int s:z4[u]) if(r.zF[s]>=e) hi=min(hi,r.zF[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qf.qq);
auto zR=[&](int a,int b){
return zr[a][b].qq*slope-zr[a][b].zw*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zy load=r.zg[e]-r.zg[i];
double zb[qz];
zh spare=r.Qj-r.value.qi;
zb[i]=insert(r.at(i-1),r.at(e));
double qk=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qs=zS(r.zg[i]-r.zg[j],load);
zb[j]=qs<=spare?insert(r.at(j-1),u)-qs*zp:-1e80;
qk=max(qk,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qs=zS(load,r.zg[j+len]-r.zg[e]);
zb[j]=qs<=spare?insert(u,r.at(j+len))-qs*zp:-1e80;
qk=max(qk,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qk) sum+=exp((zb[j]-qk)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z5()*sum)-zb;
if(j==i||j>hi)return;
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol q1;
if(r.test(m,-1e50,q1,true)>-1e50) r.apply(m,q1);
}
void zE(qB a,qB b,bool qd,double qb){
if(a==b||qw()>=qb)return;
if(qd){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qz],ib[qz];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qI(1,{0,0}),qc;
vector<Node> qP;
vector<Edge> qf;
qP.reserve(12*n);
qf.reserve(20*n);
qP.push_back({0,INF,0,0});
int index[qz]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qw()>=qb)return;
int qO=qP.size();
qc.clear();
for(auto Q7:qI){
int x=Q7.x,y=Q7.y;
qP[at].begin=int(qf.size());
auto extend=[&](int u){
int zF=qd?n-1-k:k;
if(zF<Lo[u]||zF>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zy q6=zv[u];
if(qd) swap(q6.zq,q6.zO);
if(index[i]<qO){
index[i]=int(qP.size());
qP.push_back({qP[at].zq+q6.zq,INF,0,0});
qc.push_back({i,j});
}
qf.push_back({u,index[i],qP[at].zq*q6.zO,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qP[at++].end=int(qf.size());
}
if(qc.empty())return;
qI.swap(qc);
}
qZ(qP,qf,qb,qd);
}
void bridge(zN& r,double temp){
int k=zm(n),u=r.qG[k];
bool qd=zm(2);
const auto& adj=qd?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zm(adj.size()),zm(adj.size()))],j=r.zF[v];
if(qd) swap(k,j);
if(j==k+1)return;
zP qk{};
Sol pick;
double zK=temp*log(z5());
auto qR=[&](zP m){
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
qR({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qR({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qR({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qR({j,k+1-h,k+1-h,k+1});
}
}
if(qk.end) r.apply(qk,pick);
}
void Zb(zN& qX,double qb,int qm){
double begin=qw();
if(qb<=begin)return;
bool q0=!zo&&z9.qi>=qj-qj/200;
double heat=(qm%3==0?.15:qm%3==1?.075:.24)/n;
if(zo&&qh) heat*=.48;
if(!zo&&qh&&!qm) heat=.094/n;
if(!q0&&!zo&&qm) heat=(qm%3==1?.054:qm%3==2?.082:.117)/n;
double nextJoin=.15;
qB checkpoint=qX.qG;
qX.Qj=q0&&qm%3!=0?qj+qj/500:qj;
for(;;){
double t=(qw()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((q0||zo?-4.35:qm?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!q0){
qB qa=ans;
zE(qa,qX.qG,qm&1,min(qb,qw()+.006));
zE(checkpoint,qX.qG,!(qm&1),min(qb,qw()+.006));
checkpoint=qX.qG;
nextJoin+=.16;
}
qX.qy=5+200*t*t*t;
if(t>.83&&qX.value.qi>qj) qX=zN(ans);
if(t>.83) qX.Qj=qj;
if(!q0&&!zo){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QW(qX,temp*.92);
}
for(int q6=0,zD=q0||zo?1024:448;q6<zD;++q6){
zP move=propose(qX);
if(!move.end)continue;
Sol q1;
double zu=temp*log(z5());
if(qX.test(move,zu,q1)>zu) qX.apply(move,q1);
}
}
}
qB Qo(qB ref,int qD,int qp,bool qN,double zO,
double bias,double qb,bool zV=false){
using zM=uint64_t;
if(qw()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qz],rel[qz],Qd[qz];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qN?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qD,qN?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qf.qq);
auto worth=[&](int u,int v){
const Link& e=qN?zr[v][u]:zr[u][v];
return n*(e.qq/qn-rho*e.zw);
};
double row[qz]={},col[qz]={};
for(int q6=0;q6<4&&bias>0;++q6){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q6&1)?b:a,v=(q6&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qN?q5[v][u]:q5[u][v]))continue;
double z=worth(u,v)-((q6&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q6&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q4((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q4[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,ze;};
struct End{double qL;int u,ze;};
struct Group{zM qC;End qk,qv;};
vector<Zf> history;
history.reserve(2*qp*n);
vector<Group> qu,qc;
const End empty{-1e80,n,-1};
qu.push_back({(zM(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qp*(4*qD+8)) size*=2;
vector<int> QF(size,-1),qA(size,-1);
vector<zM> keys(size);
qc.reserve(qp*(qD+2));
vector<Node> qP;
vector<Edge> qf;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zY;
int Qe=0;
if(zV){
qP.reserve(n*qp+1);
qP.push_back({0,INF,0,0});
qf.reserve(min(650000,n*qp*4));
list.reserve(qp*(qD+2));
zY.resize(qp*(qD+2)+1);
}
const double Ze=(qN?-1.:1.)*n*zO*zp;
for(int k=0;k<n;++k){
if((k&3)==0&&qw()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zM need[64]={},zl[64]={},released=0;
zM full=(zM(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zM(1)<<p;
zl[max(0,Qd[u]-k)]|=zM(1)<<p;
for(int a:(qN?z4[u]:pre[u]))
if(loc[a]>=left) need[p]|=zM(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zl[d]|=zl[d-1];
qc.clear();
list.clear();
for(const Group& g:qu){
zM z3=full&~g.qC;
zM qx=z3&released;
if(!(g.qC&1)) qx&=1;
for(int d=0;d<qD&&qx;++d){
zM Qk=z3&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qx&=Qk;break;}
}
if(!qx)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qv.u*(n+1)];
zy crossed;
while (qx){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zM bit=zM(1)<<p;
z3^=bit;
if(qx&bit){
qx^=bit;
if(!(need[p]&~g.qC)){
double s=g.qk.qL+a[u],t=g.qv.qL+b[u];
double value=max(s,t)-Ze*zS(crossed,zv[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.ze:g.qv.ze};
zM zd=(g.qC|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qc[QF[h]].qC!=zd) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zd;
QF[h]=int(qc.size());
qc.push_back({zd,end,empty});
} else{
auto& e=qc[QF[h]];
if(end.qL>e.qk.qL){e.qv=e.qk;e.qk=end;}
else if(end.qL>e.qv.qL) e.qv=end;
}
if(zV) list.push_back({Qe+int(&g-qu.data()),u,QF[h]});
}
}
crossed=crossed+zv[u];
}
}
if(qc.empty())return{};
if(int(qc.size())>qp){
nth_element(qc.begin(),qc.begin()+qp,qc.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zV){
zM Qf=(zM(1)<<qD)-1;
for(int i=qp;i<int(qc.size());++i) if(qc[i].qC==Qf){
swap(qc[i],qc[qp-1]);
break;
}
}
qc.resize(qp);
}
if(zV){
int qO=qP.size();
qP.resize(qO+qc.size(),{0,INF,0,0});
fill(zY.begin(),zY.end(),-1);
for(int i=0;i<int(qc.size());++i){
zM key=qc[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zY[QF[h]]=qO+i;
}
int it=0;
for(int j=Qe;j<qO;++j){
Node& qF=qP[j];
qF.begin=qf.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zY[x.zd];
if(to<0)continue;
int u=x.u;
zy q6=zv[u];
if(qN) swap(q6.zq,q6.zO);
qP[to].zq=qF.zq+q6.zq;
qf.push_back({u,to,qF.zq*q6.zO,0});
}
qF.end=qf.size();
}
Qe=qO;
if(qf.size()>850000)return{};
}
for(auto& g:qc){
auto save=[&](End& e){
history.push_back({e.u,e.ze});
e.ze=int(history.size())-1;
};
save(g.qk);
if(g.qv.qL>-1e75) save(g.qv);
}
qu.swap(qc);
}
qB qe;
for(int i=qu[0].qk.ze;i>=0;i=history[i].ze) qe.push_back(history[i].u);
if(!qN) reverse(qe.begin(),qe.end());
qT(qe);
if(zV&&qw()<qb) qZ(qP,qf,qb,qN);
return qe;
}
void bandSearch(qB zf,int w,double qb){
if(qw()>=qb||zf.empty())return;
vector<Node> qP;
vector<Edge> qf;
qP.reserve(65536);
qf.reserve(230000);
qP.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qc;
vector<int> lookup(1<<(2*w),-1);
int where[qz],qJ[qz];
for(int k=0;k<n;++k) where[zf[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qw()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zf[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qJ[j-left]=qC;
}
int nextLayer=qP.size();
qc.clear();
unsigned qx=0;
for(int i=max(0,left);i<=right;++i){
int u=zf[i];
if(Lo[u]<=k&&k<=Hi[u]) qx|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
qP[id].begin=qf.size();
zh zq=qP[id].zq;
unsigned q3=(qC&1)?qx&~qC:qx&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qJ[j]&~qC)continue;
int u=zf[left+j],zd=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=qP.size();
qP.push_back({zq+zv[u].zq,INF,0,0});
qc.push_back(zd);
}
qf.push_back({u,lookup[zd],zq*zv[u].zO,0});
}
qP[id].end=qf.size();
}
masks.swap(qc);
if(qf.size()>800000||masks.empty())return;
}
qZ(qP,qf,qb);
}
void remix(const qB& qe,double qb,int Qt){
qB q2[2];
int run=1+zm(6),QT=0;
for(int u:qe){
if(!zm(run)) QT^=1;
q2[QT].push_back(u);
}
Qp(q2[0],q2[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qw()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qP=back?pre:z4;
for(int u:topo){
auto& qf=qP[u];
for(int i=int(qf.size())-1;i>0;--i) swap(qf[i],qf[zm(i+1)]);
}
qB qe=contract(cover(back),back,unique);
qT(qe);
if(qa.qi>qj) qT(qY(qe,back,0));
}
for(int it=0;qa.qi>qj&&qw()<qb;++it){
if(!q8.empty()){
zN work(q8);
work.z1(min(qb,qw()+.08),12);
if(qa.qi>qj) bandSearch(q8,4,qb);
if(qa.qi>qj&&qw()<qb)
Qo(q8,14+it%3*5,160,it%2,1e11,0.,min(qb,qw()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qw()<qb;++t) remix(q8,qb,0);
}
if(qa.qi<=qj)return;
qB qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z4[u]:pre[u];
if(!q3.empty()) qt[u]=q3[zm(q3.size())];
}
qB qe=contract(qt,back,unique);
qT(qe);
for(int dir=0;dir<2;++dir){
qB q1=qY(qe,dir,0);
qT(q1);
if(qa.qi<=qj)return;
if(!q1.empty()&&qw()<qb){
zN repair(q1);
repair.z1(min(qb,qw()+.04),8);
}
}
}
}
qB bundles(const qB& Qf,double jitter,bool inverse){
struct Block{
qB qe;
int rel,Qd;
double center;
bitset<qz> in,qU,qc;
};
vector<Block> q9(n);
int zX[qz],Qq[qz];
for(int k=0;k<n;++k){
int u=Qf[k];
zX[u]=u;
Qq[u]=k;
auto& b=q9[u];
b.qe={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qU=q5[u]; b.qc=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zr[u][v].qq/max(1.,Q+88000.*(n-1))-zr[u][v].zw*rho);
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
double zJ=zA+.27*qL+jitter*(z5()-.5);
zJ-=.12*abs(Qq[u]-Qq[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zX[u],b=zX[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qe.size(),sz=len+y.qe.size();
if(sz>30||x.qe.back()!=u||y.qe.front()!=v||(x.qU&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qU|y.qU)&~all;
auto z4=(x.qc|y.qc)&~all;
if((pre&z4).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z4.count())});
if(lo>hi)continue;
for(int z:y.qe) zX[z]=a;
x.qe.insert(x.qe.end(),y.qe.begin(),y.qe.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qU=pre;x.qc=z4;
x.center+=y.center;
y.qe.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qe.empty())continue;
double k=b.center/b.qe.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qe.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qB hint;
for(auto [t,a]:sorted){
auto& qe=q9[a].qe;
hint.insert(hint.end(),qe.begin(),qe.end());
}
return qY(hint,inverse,0);
}
void triad(qB a,qB b,qB c,bool qd,double qb){
if(qw()>=qb||a==b||b==c||a==c)return;
array<qB*,3> QP{&a,&b,&c};
int zC[3][qz];
for(int j=0;j<3;j++){
qB& q2=*QP[j];
if(qd)reverse(q2.begin(),q2.end());
for(int i=0;i<n;i++)zC[j][q2[i]]=i;
}
const int qp=80;
struct Face{int f[3];};
struct Try{int u,QF;};
struct Point{Face z;int key;float merit;};
vector<Node> qP;vector<Edge> edges;
qP.reserve(n*qp+1);edges.reserve(n*qp*3);
qP.push_back({0,INF,0,0});
vector<Face> qI(1),out;
vector<Try> qV;
vector<Point> qc;
int begin=0,z6[1024]={},id[1024],who[3*qp+2];
for(int k=0;k<n;k++){
if((k&31)==0&&qw()>=qb)return;
int qO=qP.size(),zF=qd?n-1-k:k;
qc.clear();qV.clear();
for(auto &p:qI){
int u0[3]={a[p.f[0]],b[p.f[1]],c[p.f[2]]};
for(int j=0;j<3;j++){
int u=u0[j];
if((j&&u==u0[0])||(j==2&&u==u0[1])||zF<Lo[u]||zF>Hi[u])continue;
Face q=p;int key=0,top=0;
for(int l=0;l<3;l++){
int& r=q.f[l];
while(r<n){
int v=(*QP[l])[r];
if(v!=u&&zC[0][v]>=p.f[0]&&zC[1][v]>=p.f[1]&&zC[2][v]>=p.f[2])break;
r++;
}
key=key*qz+r;top=max(top,r);
}
int h=(unsigned(key)*2654435761u)>>22;
while(z6[h]==k+1&&qc[id[h]].key!=key)h=(h+1)&1023;
if(z6[h]!=k+1){
z6[h]=k+1;id[h]=qc.size();
qc.push_back({q,key,top==k+1?1e6f:float(top+18*z5())});
}
qV.push_back({u,id[h]});
}
qV.push_back({-1,-1});
}
if(qc.empty())return;
int sortid[3*qp+2],size=qc.size();
iota(sortid,sortid+size,0);fill_n(who,size,-1);
if(size>qp){
nth_element(sortid,sortid+qp,sortid+size,[&](int i,int j){return qc[i].merit>qc[j].merit;});
size=qp;
}
out.resize(size);
for(int i=0;i<size;i++){
int j=sortid[i];
out[i]=qc[j].z;who[j]=qP.size();qP.push_back({0,INF,0,0});
}
int cursor=0;
for(int i=begin;i<qO;i++){
auto &v=qP[i];v.begin=edges.size();
for(;qV[cursor].u>=0;cursor++){
auto [u,QF]=qV[cursor];
int dst=who[QF];if(dst<0)continue;
zy x=zv[u];
if(qd)swap(x.zq,x.zO);
qP[dst].zq=v.zq+x.zq;
edges.push_back({u,dst,v.zq*x.zO,0});
}
cursor++;
v.end=edges.size();
}
begin=qO;out.swap(qI);
}
qZ(qP,edges,qb,qd);
}
void Zg(double stop,double heat){
if(n<6||qw()>=stop)return;
double begin=qw();
int tries=0;
static int ban[qz][qz];
static int qA=0;
double denom=1./max(1,Q+qa.qf.qq);
double out[qz]={},in[qz]={};
auto w=[&](int u,int v){
Link z=zr[u][v];return z.qq*denom-z.zw*rho;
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
int z7=0; for(int i=0;i<n;i++)z7+=Hi[i]-Lo[i];
bool narrow=z7<n*100;
double qn=heat/n;
int z6[qz]={},Zd=0;
qB qu=ans;
double qU=qa.zc();
static float qs[qz][qz];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qz][qz];
vector<pair<int,int>> touched;
auto zD=[&](const qB& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qu[k-1],v=qu[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qs[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zZ=0,q7=6;
zN Qz(ans);
vector<qB> heritage{ans};
double QC=0;
while(qw()<stop){
double rent=0;
if(QY>1){
qU=Qz.value.zc()-QC;
rent=(QY-1)*zp*clamp(6.2*(stop-qw())/(stop-begin)-.54,0.,1.);
}
zN r=Qz;
double z2=QC,Qb=0;
qB branch;
double zU=-1e90;
double zz=qa.zc();
++tries;++qA;
int op=0;
double ticket=z5()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zm(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zm(2);
double zt=qn*(.3+z5())*(1.25-.82*(qw()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zm(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zF[list[zm(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zm(n+1-l);
if(zm(2))cut+=l;
}
for(int z=op==1?2+zm(14):0;z>0;--z){
int k=1+zm(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qy=3;
if(QY>1||(!narrow&&zm(8))){
struct Za{
zN r;
int Qk;
double qy;
};
struct Pick{
zP m;Sol v;
int qc,who,u,vv;
double qL,tax;
};
vector<Za> qI,QD;
qI.reserve(10);QD.reserve(10);
qI.push_back({Qz,cut,QC});
double QX=.81+.14*z5();
int Qi=4+zm(4);
static int Qc[qz][qz];
for(int z=0;z<min(Qv,17)&&qw()<stop;z++){
Pick top[10];int num=0;
double qo=qU-.24/n;
for(int j=0;j<int(qI.size());j++){
auto& qF=qI[j];auto& p=qF.r;
int k=qF.Qk;
Qc[p.at(k-1)][p.at(k)]=qA;
double zf=p.value.zc()-qF.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qA)return;
zh Qg=mode==0?0:zS(p.zg[b]-p.zg[a],p.zg[d]-p.zg[b]);
if(mode&&p.value.qi+Qg>qj)return;
double q=zf+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qg*zp;
double val=q+QX*loss(u,v)-rent*(p.value.qi+Qg-Qz.value.qi);
if(val+.3*zt<=qo)return;
val+=.3*zt*z5();
if(val<=qo)return;
int zF=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zF=r;break;}
if(zF<num&&val<=top[zF].qL)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qi+Qg,p.value.qf+zr[l][y]+zr[m][t]+zr[h][x]-zr[l][x]-zr[m][y]-zr[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qy+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zF==num)num=min(num+1,Qi);
while(zF&&top[zF-1].qL<val){top[zF]=top[zF-1];zF--;}
top[zF]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qo=top[num-1].qL;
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
if(zo)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qI[p.who].r,p.qc,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qL=p.v.zc()-p.tax-rent*(p.v.qi-Qz.value.qi);
if(qL>max(zU,qU-.16/n)){zU=qL;branch=row.qG;Qb=p.tax;}
}
if(qa.zc()>zz+1e-12)break;
qI.swap(QD);
}
}else
for(int t=0;t<Qv&&qw()<stop;t++){
zP qk{};
Sol q1;
double high=-1e9,zu=-(t?.62:.48)/n;
int qc=-1;
double ze=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zP QV{};
double bias=.019/n;
auto qR=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zA=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zA+=qs[z][x]-qs[y][u];
else zA+=qs[z][r.qG[b]]+qs[r.qG[c-1]][x]-qs[y][r.qG[b]]-qs[r.qG[c-1]][u];
zy X=r.zg[b]-r.zg[a],Y=r.zg[c]-r.zg[b],Z=r.zg[d]-r.zg[c];
zh dc=zS(X,Y+Z)+zS(Y,Z);
zh qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qq=zA-zp*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qq<=zu)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qA)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qG[b]]==qA||ban[r.qG[c-1]][x]==qA)return;
check(z,r.qG[b],a+d-c);check(r.qG[c-1],x,a+d-b);
}
double ql=qq+min(floorGap,weak)*credit+zt*z5();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>ze){
third=qv;qv=ze;ze=ql;QV=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zm(3)?4:9;
auto scan=[&](int i){
if(i==cut||z6[i]==Zd)return;
z6[i]=Zd;ze=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qR({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qG[a-k]]<b-k)break;
qR({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qG[a+k]]>a)continue;
qR({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qG[b-k-1]]<b-1)continue;
qR({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qR({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qR({a,a+2,b,b+2});
if(!close){qR({a,a+1,b,b+2});qR({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qR({a,a+1,b,b+i});
qR({a,a+2,b,b+i});
if(b-a>i){qR({a,a+i,b,b+1});qR({a,a+i,b,b+i});}
}
}
}
}
if(ze>-1e8){
double merit=ze+min(bias,.23*(ze-qv+(close?0:ze-third)));
if(merit>high){
high=merit;qk=QV;q1=ins;qc=send;
zu=max(zu,high-bias-floorGap*credit-zt);
}
}
};
++Zd;
int rad=narrow?17:close?7:zm(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zF[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zF[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QL,qk.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qk;
auto qy=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z2-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(qk,q1);
z2+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.zc()>zz+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.zc()-z2>zU&&r.value.zc()-z2>qU-.175/n){
zU=r.value.zc()-z2;Qb=z2;branch=r.qG;
}
if(r.value.zc()<zz-1./n)break;
cut=qc;
}
if(!qh&&tries%87==0)zE(ans,r.qG,zm(2),stop);
if(tries%52==13&&n>60&&Qz.value.qi<=qj){
if(heritage.back()!=qu){
if(heritage.size()>=19)heritage.erase(heritage.begin()+zm(8));
heritage.push_back(qu);
}
if(heritage.size()>=3&&tries%104==65&&qw()+.009<stop){
int x=zm(heritage.size()-1);
triad(ans,heritage[x],qu,zm(2),min(stop,qw()+.0085));
}
}
bool win=qa.zc()>zz+1e-12;
if(win){zZ=0;q7=max(6,q7-2);}
else if(++zZ%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zU>qU?2:.28);
if(win||zZ>=340){
if(zZ>=340||touched.size()>30)reset();
zZ=0;qu=ans;Qz=zN(ans);QC=zD(ans);qU=qa.zc()-QC;
}else if(zU+Qb>zz-.86/n&&zU>qU+drift*log(z5())){
qu=move(branch);qU=zU;QC=Qb;Qz=zN(qu);
}
if(zZ&&zZ%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zm(n-1),u=qu[j-1],v=qu[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zD(qu);qU=Qz.value.zc()-QC;
}
}
reset();
}
void search(){
if(QI()){Qm=true;return;}
const double hard=zK-.015;
double qg=min(hard,max(qw()+.75,zK*.35));
if(!qh) QB(min(hard*.2,qw()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qg=hard-.02;
if(range>=n*95&&(qh||zo))qg=min(qg,qw()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qw()>=qg)return;
QS();
if(qh){
qT(matching(max(1.,Q+91000.*(n-1)),0.,0.,qg*.28));
if(zo){
for(int t=0;t<3&&!Qm&&qw()<qg*.30;++t){
int denom=max(1,Q+qa.qf.qq);
qT(matching(denom,0.,0.,min(qg*.30,qw()+.29)));
if(Q+qa.qf.qq==denom)break;
}
}
}
if(Qm)return;
zN Zc(ans);
Zc.z1(min(qg,qw()+.14),16);
if(zo&&qh) zL(min(qg,qw()+.65));
int z7=0;
for(int u=0;u<n;++u) z7+=Hi[u]-Lo[u];
bool zU=!qh&&z7<75*n;
qB zW=q8;
if(!qh&&z9.qi<qj-qj/200){
for(int q6=0;q6<4&&qw()<qg*.13;++q6){
qB qe=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qe).qi>qj)continue;
zN zx(qe);
qT(qe);
zx.z1(min(qg,qw()+.023),5);
zE(ans,zx.qG,q6%2,min(qg,qw()+.012));
}
}
double QZ=qa.zc();
int zZ=0;
for(int qm=0;qw()<qg;++qm){
if(qa.zc()>QZ+1e-8){QZ=qa.zc();zZ=0;}
else ++zZ;
if(zZ>=5&&qw()>.94&&(n<=68||z7<=9*n))break;
bool q0=!zo&&z9.qi>=qj-qj/200;
if(zU&&!q0&&qw()<qg){
int w=qm%3==0?15:qm%3==1?10:22;
int Qi=min(qm%3==0?620:470,148000/n);
qB zx=Qo(ans,w,Qi,qm%2,qm%3==1?.72:1.,qm%3==1?.2:.78,
min(qg,qw()+.50),true);
if(eval(zx).qi<=qj){
zN tune(zx);
tune.z1(min(qg,qw()+.03),5);
}
}
if(!qh&&qw()<qg){
int w=q0?5:(qm%3==0?4:qm%3==1?7:9);
bandSearch(ans,w,min(qg,qw()+(q0?.25:.12)));
}
if(q0&&!qh&&qw()<qg){
int qD=qm%3==0?14:qm%3==1?21:10;
int qp=min(520,106000/n);
Qo(qm%3==0?q8:ans,qD,qp,qm%2,
max(1.,marginal*(qm%2?.90:1.04)),qm%3==0?.0:.35,
min(qg,qw()+.49),true);
}
if(qm&&!qh){
double qb=min(qg,qw()+.035);
for(int k=0;k<3&&qw()<qb;++k) remix(ans,qb,q0?10:2);
}
if(zo&&qh&&qm) zL(min(qg,qw()+.15));
qB old=ans;
qB qe=ans;
if(qm%4==2&&(q0||qh||qm>4)){
qB qv=(!q0&&!qh)?
bundles(q8,.1,zm(2)):qY(q8,zm(2),.6+z5()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qT(qv);
qe=move(qv);
} else if(q0) qe=q8;
}
if(qm&&qh&&qm%3==1){
qB qv=matching(max(1,Q+qa.qf.qq),zo?0.:5.,.02*z5(),min(qg,qw()+.12));
if(eval(qv).qi<=qj){
qT(qv);
qe=move(qv);
}
}
zN work(move(qe));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!q0) slice*=.62;
if(q0) slice*=.83;
if(q0&&!qh) slice*=.45;
if(zU&&!q0) slice*=.68;
double reserve=qh?0.:.10;
Zb(work,min(qg-reserve,qw()+slice),qm);
if(!qh&&qw()<qg){
double qb=min(qg,qw()+.050);
zE(ans,work.qG,qm&1,qb);
if(qm%2)
triad(ans,zW,work.qG,qm&2,qb);
else zE(ans,zW,!(qm&1),qb);
zE(ans,old,qm&1,qb);
zW=work.qG;
}
if(qw()>=qg-reserve-.001&&reserve>0){
bandSearch(ans,4,qg);
break;
}
zN polish(ans);
polish.z1(min(qg,qw()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zg(zK-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
