#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qA = 501;
constexpr zg INF = (1LL<<61);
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
size_t qZ=0,size=0;
int qd(){
if(qZ==size){
size=fread(buffer,1,sizeof buffer,stdin);
qZ=0;
if(!size)return -1;
}
return buffer[qZ++];
}
zg qT(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zg value=0;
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
zg zB=0,zZ=0;
zC operator+(zC b) const{ return{zB+b.zB,zZ+b.zZ}; }
zC operator-(zC b) const{ return{zB-b.zB,zZ-b.zZ}; }
};
zg zQ(zC a,zC b){ return b.zB*a.zZ-a.zB*b.zZ; }
int n,Q,Lo[qA],Hi[qA];
zg qj,zh;
double zo;
zC zw[qA];
Link zp[qA][qA];
qF pre[qA],z2[qA],topo;
bitset<qA> q2[qA],succs[qA];
bool qi=true,zn=true;
struct Sol{
zg qh=INF;
Link qe;
double q4() const{
return log(max(1e-100,double(Q+qe.qp))) - qh*zo - qe.zu*rho;
}
bool beats(const Sol& qt) const{
if(qh==INF)return false;
if(qh>qj||qt.qh>qj)return qh<qt.qh;
return q4()>qt.q4()+1e-13;
}
};
Sol qa,z5;
qF ans,q6;
bool readProblem(){
n=zq.qT();
if(n<1||n>=qA)return false;
zg Q4=zq.qT();
qj=zq.qT();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=zq.qT(true);
zw[i]={zq.qT(),zq.qT()};
zh+=Q4*zw[i].zZ+zq.qT()*zw[i].zB;
if(zQ(zw[i],zw[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qp=zq.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zu=zq.qT(true);
int m=zq.qT();
qi=(m==0);
while (m--){
int u=zq.qT()-1,v=zq.qT()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qO(n);
for(int u=0;u<n;++u){
Lo[u]=zq.qT()-1;
Hi[u]=zq.qT()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
qO[u]=pre[u].size();
if(!qO[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q2[u].count()));
for(int v:z2[u]){
q2[v]|=q2[u];
q2[v].set(u);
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
Sol eval(const qF& qc){
if(int(qc.size())!=n)return{};
Sol value{zh,{}};
zg context=0;
bitset<qA> Qi;
int q8=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qh+=context*zw[u].zZ;
context+=zw[u].zB;
value.qe=value.qe+zp[q8][u];
q8=u;
}
return value;
}
void qP(const qF& qc){
Sol v=eval(qc);
if(v.qh<z5.qh){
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
vector<int> qJ(n),qv(n),q5(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q5[qB]=q5[qB&(qB-1)]+zw[__builtin_ctz(qB)].zB;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qv[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q5[qB]*zw[u].zZ);
}
}
qF zz;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qJ[u]&~qB)&&tail[qB]==tail[qd]+q5[qB]*zw[u].zZ){
zz.push_back(u);
qB=qd;
break;
}
}
}
qP(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qS)->void{
if((++calls&4095)==0&&qz()>zI*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qP(zz);
return;
}
for(int s=qv[zz.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zg qh=cur.qh+q5[z4]*zw[u].zZ;
if(qJ[u]&~z4||qh+tail[qd]>qj)continue;
zz.push_back(u);
visit(visit,qd,{qh,cur.qe+zp[qS][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qF qV(const qF& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QE(n),qO(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qO[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QE[i];
QE[i]=i+1-zA;
}
qF result;
int q8=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qO[u]||rel[u]>i||Qc[u]>bound)continue;
Link zP=qg?zp[u][q8]:zp[q8][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qp/qm-rho*zP.zu)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qO[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qO[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
q8=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qg=false){
qF qs(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qx)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qb[v]!=qx){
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
qF contract(qF qs,bool qg,bool& unique){
vector<zC> size(zw,zw+n);
vector<qF> q7(n);
for(int i=0;i<n;++i) q7[i]={i};
qF qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q7[v].empty()){
zg zy=u<0?0:zQ(size[u],size[v]);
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
void Qp(const qF& a,const qF& b,double zk,int Qt){
if(a.empty()||b.empty()||qz()>=zk)return;
const qF* zd[2]={&a,&b};
int QR[qA],where[qA],qJ[qA]={};
int count[2]={int(a.size()),int(b.size())};
zg zB[2][qA]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zd[s])[j];
QR[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zw[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zg qI; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qO=0;
};
vector<Cell> grid(zA);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zM=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zd[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qJ[u]>zM-index||grid[to].low==INF)continue;
zg qr=zw[u].zZ*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qO++]={qr,u,to};
}
for(int k=0;k<state.qO;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qu=qj-zh-grid[0].low;
qF qc;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qu<0)return;
vector<array<double,2>> value(zA);
double zH=1,low=1,high=0;
for(int it=0;it<Qt&&qz()<zk;++it){
double qm=max(1,Q+qa.qe.qp);
auto zP=[&](int u,int v){ return zp[u][v].qp/qm-zp[u][v].zu*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qO;++k){
const Step& x=cell.move[k];
const auto& za=grid[x.to];
double future=za.qO ? -1e100:0.;
for(int h=0;h<za.qO;++h)
future=max(future,zP(x.u,za.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qI*zo;
}
}
int q8=n;
zg qL=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qO==2){
k=value[at][1]+zP(q8,cell.move[1].u)>value[at][0]+zP(q8,cell.move[0].u);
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
qP(qc);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qp==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zm,const qF& qd){
int a[3][qA],l[3]={},id[qA],at[qA],need[qA][3]={};
zg sum[3][qA]={};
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
double qm=max(1,Q+70000*(n-1)),zZ=1;
for(int pass=0;pass<9&&qz()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zI*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zg t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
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
qk-=(t-zw[u].zB)*zw[u].zZ*zo*zZ;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qF q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qP(q);
if(r.qh>qj){zZ*=10;continue;}
if(zZ>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qK[2][qA],QW=1;
bool pr;
template<class F>void QA(F c,double Qw,int Qt,double q8){
double QY[2][qA]={};
for(int h=0;h<Qt&&qz()<q8;h++){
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
void braid(qF zm,const qF& qd,int qy,double zZ,double qb,bool rev,double Q2){
int m=zm.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qA],id[qA],Qc[qA],zl[qA],Qs[qA]={};
qF zd[96];
zC suf[qA];
for(int i=0;i<m;i++){
auto& l=zd[i];
for(int u=zm[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q8=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q8;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
zl[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zw[u];if(rev)swap(a.zZ,a.zB);
suf[u]=suf[q8]+a;Qs[u]=Qs[q8]+1;q8=u;
}
}
static zg D[qA][qA],qI[qA][qA];
static double link[qA][qA];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zg zc=zh;
for(int i=0;i<m;i++)for(int u:zd[i]){
zc+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].zZ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q2[x])[y]||zl[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].zZ;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zc+=D[zd[i][0]][zd[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qp/qm-e.zu*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q2[j][i]:q2[i][j])||zl[i]+1>Qc[j]||zl[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qA][qA],Z[qA][qA],P[qA][qA];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zo*n*zZ;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q2[p])[q]||zl[p]+1>Qc[q]||zl[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qS,q8;zg qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qy*n);
State first{};first.alt=nil;first.top={0,-1,n,zc};
for(int i=0;i<m;i++)first.Qy[i]=zd[i][0];
vector<State> qR(1,first),zR;
int size=1;while(size<2*m*qy)size*=2;
vector<int> qx(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qy);
uint64_t QN[qA],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QN[i]=zv;}
double Zd=zZ*zo;
double bias[qA];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qR.size());s++){
const auto& p=qR[s];auto a=p.Qy;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qg!=-1||Qc[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||zl[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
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
t=qR[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q8});e->qS=hist.size()-1;
}
}
qR.swap(zR);
}
for(auto e:{qR[0].top,qR[0].alt})if(e.val>-1e80){
qF qc;
for(int k=e.qS;k>=0;k=hist[k].qS)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QH(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qV(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qh<=qj;
if(smallProblem())return true;
qF qs=cover();
qF qd(n,-1),zm;
for(int u=0;u<n;++u){
if(qs[u]<0) zm.push_back(u);
else qd[qs[u]]=u;
}
if(zm.size()==1)return qa.qh<=qj;
if(zm.size()==3&&weave(zm,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zm.size();
int qy=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zm,qd,z?qy:qy/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qF zd[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qd[u]) zd[s].push_back(u);
Qp(zd[0],zd[1],min(zI*.65,qz()+.25),22);
}
if(zn)return false;
qF z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zI*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q0=back?z2[u]:pre[u];
for(int p:q0){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qF qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qh==qj&&unique)return true;
if(v.qh>qj){
qP(qV(qc,back,0));
qP(qV(qc,!back,0));
}
if(qa.qh<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zQ(zw[x],zw[y])>0;});
qP(qV(ql,false,0));
qP(qV(ql,true,0));
return false;
}
bool Qn=false;
qF matching(double qm,double zZ,double noise,double qb,const vector<qF>& pieces={}){
const bool q1=!pieces.empty();
int m=q1?int(pieces.size()):n+1;
auto expand=[&](const qF& qd){
qF qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q1) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qr=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qr(u,v)=1e10;continue;}
if(q1){
Link e=zp[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zu-e.qp/qm;
continue;
}
double w=rho*zp[u][v].zu-zp[u][v].qp/qm;
if(u<n&&v<n){
if(q2[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zZ*max(0LL,-zQ(zw[u],zw[v]))*zo;
}
qr(u,v)=w+noise*z8()/n;
}
vector<int> zU(m,-1),qd(m,-1),qS(m);
vector<double> zi(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zt=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zF=-1;
double QJ=0;
while (u!=-1){
double zc=u==QG?0:QJ-qr(u,qd[u])+zi[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zc+qr(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qS[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zU[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zt+1e-12)return false;
QJ=qD[v];
done[v]=1;
zF=v;
u=zU[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qD[j]-QJ;
while (zF>=0){
u=qS[zF];
zU[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qb)return{};
if(!augment(row))return{};
}
if(zn&&zZ==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q1) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qz()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z5.qh*zo;
if(Q1<=qa.q4()+1e-12)return;
vector<int> cycle;
bitset<qA> Qi;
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
qP(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zU;
auto oldPotential=zi;
int QM=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zU[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zi[v]+Q1-qa.q4();
if(augment(u,zt)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zU=oldOwner;
zi=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q1&&leafBound<=qa.q4()+1e-11)
Qn=true;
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
priority_queue<Join> Q3;
auto qN=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q3.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zj>1){
if(qz()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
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
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zp[u][v].qp/qm-rho*zp[u][v].zu);};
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
bitset<qA> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qP(matching(qm,0.,0.,min(qb,qz()+.014),QO));
}
}
struct Node{
zg zB,zX;
int begin,end;
};
struct Edge{
int u,to;
zg qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qh<=qj&&upperLog<=qa.q4()+1e-11;
}
void zf(vector<Node>& qY,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QL=[&](const qF& zz,zg=INF){
if(qM) qP(qF(zz.rbegin(),zz.rend()));
else qP(zz);
};
int end=qY.size()-1;
qY[end].zX=0;
for(int i=end-1;i>=0;--i){
Node& qE=qY[i];
int qP=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(qY[x.to].zX==INF)continue;
x.qI+=qY[x.to].zX;
qE.zX=min(qE.zX,x.qI);
qe[qP++]=x;
}
qE.end=qP;
for(int j=qE.begin;j<qE.end;++j) qe[j].qI-=qE.zX;
}
if(qY[0].zX>=INF)return;
const zg Qk=qj-zh-qY[0].zX;
qF qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qI) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qk);
if(Qk<0)return;
vector<zg> QF(qY.size(),INF);
QF[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qE=qY[i];
int begin=qE.begin;
qE.begin=z4;
if(QF[i]<=Qk) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zg qr=QF[i]+x.qI;
if(qr>Qk)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z4++]=x;
}
qE.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zE=[&](int u,int v){
if(qM) swap(u,v);
return zp[u][v].qp/qm-rho*zp[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qE=qY[i];
for(int j=qE.begin;j<qE.end;++j){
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
zg zO=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qE=qY[i];
int Qm=qE.begin;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zO+=x.qI;
qp+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Qk;
qc.clear();
int q8=n;
for(int i=0;i!=end;){
const Node& qE=qY[i];
int Qm=-1;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zE(q8,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qc.push_back(x.u);
left-=x.qI;
q8=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zo*(double(Qk)-qj-lambda*zO+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Qk&&(lambda==1||zO==Qk) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Qk){
lo=lambda; lowGain=qp; lowCost=zO;
} else{
hi=lambda; highGain=qp; highCost=zO;
if(lambda==1||zO==Qk)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qb||Qk==0||qm<=1)return;
const double qZ=log(qm)-1.+Q/qm-(qj-Qk)*zo;
double zF=qa.q4()-qZ;
struct Label{ double zE; zg money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qS,zg cash,double qu)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qu>zF+1e-12){
QL(qc);
zF=qa.q4()-qZ;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qY[qE].begin;p<qY[qE].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zE(qS,x.u)+x.value;
if(qu+value+(lambda-1)*cash*zo<=zF+1e-12)continue;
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
zg rest=cash-x.qI;
double zG=qu+zE(qS,x.u)-x.qI*zo;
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
void QB(double qb){
using Set=bitset<qA>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qy=0;
for(int u=0;u<n;++u) qy+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qy);
}
if(peak>32&&n>20){
qF qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qA];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qR(1),zR;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qx(65536,-1);
int zc=0;
for(int k=0;k<n;++k){
qF qL;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zR.clear();
int QS=qY.size();
for(const auto& p:qR){
if((zc&255)==0&&(qz()>qb||qe.size()>680000||qY.size()>240000))return;
qY[zc].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z4[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q2[u]&~p.z4).any())continue;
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
qY.push_back({qY[zc].zB+zw[u].zB,INF,0,0});
}
qe.push_back({u,QS+table[h],qY[zc].zB*zw[u].zZ,0});
}
qY[zc].end=int(qe.size());
++zc;
}
if(zR.empty())return;
qR.swap(zR);
}
if(qz()<qb&&qR.size()==1) zf(qY,qe,qb,false,true);
}
struct zN{
int Q0,Q5,QK,end;
};
struct zL{
qF qH;
int zM[qA];
zC ze[qA];
Sol value;
double qw=0;
zg Qk;
explicit zL(qF zz):qH(move(zz)),value(eval(qH)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zM[u]=k;
ze[k+1]=ze[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q7(zN m) const{
if(qi)return true;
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
if(!qi&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zg Qf=0;
if(!zn){
zC left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qf=zQ(left,middle+right)+zQ(middle,right);
}
zg qh=value.qh+Qf;
if(qh>Qk)return qn;
int Qy=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zy=zp[Qy][u]+zp[y][tail]-zp[Qy][x]-zp[v][tail];
if(b==c) zy=zy+zp[v][x]-zp[y][u];
else{
int f=qH[b],l=qH[c-1];
zy=zy+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qf*zo+rho*zy.zu;
if(qh>qj||value.qh>qj)
charge+=qw*zo*(max(0LL,qh-qj)-max(0LL,value.qh-qj));
int zc=Q+value.qe.qp;
double gainChange=0;
if(zy.qp){
if(zc>0&&zc+zy.qp>0){
double r=double(zy.qp)/zc;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zy.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
qX={qh,value.qe+zy};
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
if(value.beats(qa)||value.qh<z5.qh) qP(qH);
}
void zY(double qb,int sweeps){
Qk=max(qj,value.qh);
qw=value.qh>qj?1e9:0;
qF anchors(n);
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
Qk=max(qj,value.qh);
}
}
}
}
};
vector<int> outE[qA],inE[qA];
void QQ(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qz()<1.14;
if(pr&&!zn&&qj>=z5.qh&&qj-z5.qh<=qj/82)
QW=clamp(.047*qj/(qj-z5.qh+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qh<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zQ(zw[i],zw[j])>0;});
int loc[qA];
zC cum[qA];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qA][qA];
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
zg d=zQ(zw[s[a]],cum[l]-cum[a+1])+zQ(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zQ(zw[j],zw[i]);
z+=d*zo*.95*QW;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any())continue;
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
const qF& qH=r.qH;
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
return zp[a][b].qp*slope-zp[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zC load=r.ze[e]-r.ze[i];
double q9[qA];
zg spare=r.Qk-r.value.qh;
q9[i]=insert(r.at(i-1),r.at(e));
double qk=q9[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qr=zQ(r.ze[i]-r.ze[j],load);
q9[j]=qr<=spare?insert(r.at(j-1),u)-qr*zo:-1e80;
qk=max(qk,q9[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qr=zQ(load,r.ze[j+len]-r.ze[e]);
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
void zD(qF a,qF b,bool qg,double qb){
if(a==b||qz()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qA],ib[qA];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qR(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qA]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int qZ=qY.size();
qd.clear();
for(auto Q6:qR){
int x=Q6.x,y=Q6.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q3=zw[u];
if(qg) swap(q3.zB,q3.zZ);
if(index[i]<qZ){
index[i]=int(qY.size());
qY.push_back({qY[at].zB+q3.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zB*q3.zZ,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qd.empty())return;
qR.swap(qd);
}
zf(qY,qe,qb,qg);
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
auto qN=[&](zN m){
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
void Za(zL& qU,double qb,int qo){
double begin=qz();
if(qb<=begin)return;
bool qW=!zn&&z5.qh>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zn&&qi) heat*=.48;
if(!zn&&qi&&!qo) heat=.094/n;
if(!qW&&!zn&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qU.qH;
qU.Qk=qW&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zn?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qW){
qF qa=ans;
zD(qa,qU.qH,qo&1,min(qb,qz()+.006));
zD(checkpoint,qU.qH,!(qo&1),min(qb,qz()+.006));
checkpoint=qU.qH;
nextJoin+=.16;
}
qU.qw=5+200*t*t*t;
if(t>.83&&qU.value.qh>qj) qU=zL(ans);
if(t>.83) qU.Qk=qj;
if(!qW&&!zn){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QU(qU,temp*.92);
}
for(int q3=0,zA=qW||zn?1024:448;q3<zA;++q3){
zN move=propose(qU);
if(!move.end)continue;
Sol qX;
double zt=temp*log(z8());
if(qU.test(move,zt,qX)>zt) qU.apply(move,qX);
}
}
}
qF Qo(qF ref,int qC,int qy,bool qM,double zZ,
double bias,double qb,bool zT=false){
using zK=uint64_t;
if(qz()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qA],rel[qA],Qc[qA];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qM?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qC,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qM?zp[v][u]:zp[u][v];
return n*(e.qp/qm-rho*e.zu);
};
double row[qA]={},col[qA]={};
for(int q3=0;q3<4&&bias>0;++q3){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qC-1);
int right=a==n?n:min(n,loc[a]+2*qC+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q3&1)?b:a,v=(q3&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qM?q2[v][u]:q2[u][v]))continue;
double z=worth(u,v)-((q3&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q3&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q1((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q1[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Ze{int u,zb;};
struct End{double qu;int u,zb;};
struct Group{zK qB;End qk,qt;};
vector<Ze> history;
history.reserve(2*qy*n);
vector<Group> qG,qd;
const End empty{-1e80,n,-1};
qG.push_back({(zK(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qy*(4*qC+8)) size*=2;
vector<int> QZ(size,-1),qx(size,-1);
vector<zK> keys(size);
qd.reserve(qy*(qC+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,za;};
vector<Proposal> list;
vector<int> zV;
int Qd=0;
if(zT){
qY.reserve(n*qy+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qy*4));
list.reserve(qy*(qC+2));
zV.resize(qy*(qC+2)+1);
}
const double Zd=(qM?-1.:1.)*n*zZ*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zK need[64]={},zk[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zk[max(0,Qc[u]-k)]|=zK(1)<<p;
for(int a:(qM?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zk[d]|=zk[d-1];
qd.clear();
list.clear();
for(const Group& g:qG){
zK z1=full&~g.qB;
zK qv=z1&released;
if(!(g.qB&1)) qv&=1;
for(int d=0;d<qC&&qv;++d){
zK Ql=z1&zk[d];
if(__builtin_popcountll(Ql)>=d+1){qv&=Ql;break;}
}
if(!qv)continue;
const double* a=&q1[g.qk.u*(n+1)];
const double* b=&q1[g.qt.u*(n+1)];
zC crossed;
while (qv){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zK bit=zK(1)<<p;
z1^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qu+a[u],t=g.qt.qu+b[u];
double value=max(s,t)-Zd*zQ(crossed,zw[u]);
if(k==n-1) value+=q1[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zb:g.qt.zb};
zK za=(g.qB|bit)>>1;
int h=int((za*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&qd[QZ[h]].qB!=za) h=(h+1)&(size-1);
if(qx[h]!=k){
qx[h]=k;
keys[h]=za;
QZ[h]=int(qd.size());
qd.push_back({za,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qu>e.qk.qu){e.qt=e.qk;e.qk=end;}
else if(end.qu>e.qt.qu) e.qt=end;
}
if(zT) list.push_back({Qd+int(&g-qG.data()),u,QZ[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qy){
nth_element(qd.begin(),qd.begin()+qy,qd.end(),
[](const Group& a,const Group& b){return a.qk.qu>b.qk.qu;});
if(zT){
zK Qe=(zK(1)<<qC)-1;
for(int i=qy;i<int(qd.size());++i) if(qd[i].qB==Qe){
swap(qd[i],qd[qy-1]);
break;
}
}
qd.resize(qy);
}
if(zT){
int qZ=qY.size();
qY.resize(qZ+qd.size(),{0,INF,0,0});
fill(zV.begin(),zV.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qx[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qx[h]!=k)return{};
zV[QZ[h]]=qZ+i;
}
int it=0;
for(int j=Qd;j<qZ;++j){
Node& qE=qY[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zV[x.za];
if(to<0)continue;
int u=x.u;
zC q3=zw[u];
if(qM) swap(q3.zB,q3.zZ);
qY[to].zB=qE.zB+q3.zB;
qe.push_back({u,to,qE.zB*q3.zZ,0});
}
qE.end=qe.size();
}
Qd=qZ;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zb});
e.zb=int(history.size())-1;
};
save(g.qk);
if(g.qt.qu>-1e75) save(g.qt);
}
qG.swap(qd);
}
qF qc;
for(int i=qG[0].qk.zb;i>=0;i=history[i].zb) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qP(qc);
if(zT&&qz()<qb) zf(qY,qe,qb,qM);
return qc;
}
void bandSearch(qF zc,int w,double qb){
if(qz()>=qb||zc.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qA],qJ[qA];
for(int k=0;k<n;++k) where[zc[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zc[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qJ[j-left]=qB;
}
int nextLayer=qY.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zc[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zg zB=qY[id].zB;
unsigned q0=(qB&1)?qv&~qB:qv&1;
for(;q0;q0&=q0-1){
int j=__builtin_ctz(q0);
if(qJ[j]&~qB)continue;
int u=zc[left+j],za=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(za)>>w)>(w==7?2:1))continue;
if(lookup[za]<nextLayer){
lookup[za]=qY.size();
qY.push_back({zB+zw[u].zB,INF,0,0});
qd.push_back(za);
}
qe.push_back({u,lookup[za],zB*zw[u].zZ,0});
}
qY[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zf(qY,qe,qb);
}
void remix(const qF& qc,double qb,int Qt){
qF zd[2];
int run=1+zr(6),QR=0;
for(int u:qc){
if(!zr(run)) QR^=1;
zd[QR].push_back(u);
}
Qp(zd[0],zd[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qh>qj;++k){
bool back=k%2,unique;
auto& qY=back?pre:z2;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qF qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qh>qj) qP(qV(qc,back,0));
}
for(int it=0;qa.qh>qj&&qz()<qb;++it){
if(!q6.empty()){
zL work(q6);
work.zY(min(qb,qz()+.08),12);
if(qa.qh>qj) bandSearch(q6,4,qb);
if(qa.qh>qj&&qz()<qb)
Qo(q6,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qh<=qj)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q6,qb,0);
}
if(qa.qh<=qj)return;
qF qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q0=back?z2[u]:pre[u];
if(!q0.empty()) qs[u]=q0[zr(q0.size())];
}
qF qc=contract(qs,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qF qX=qV(qc,dir,0);
qP(qX);
if(qa.qh<=qj)return;
if(!qX.empty()&&qz()<qb){
zL repair(qX);
repair.zY(min(qb,qz()+.04),8);
}
}
}
}
qF bundles(const qF& Qe,double jitter,bool inverse){
struct Block{
qF qc;
int rel,Qc;
double center;
bitset<qA> in,qS,qd;
};
vector<Block> q7(n);
int zU[qA],Qq[qA];
for(int k=0;k<n;++k){
int u=Qe[k];
zU[u]=u;
Qq[u]=k;
auto& b=q7[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qS=q2[u]; b.qd=succs[u];b.in.set(u);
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
double qu=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zy=qu-.5*(row+col);
double zH=zy+.27*qu+jitter*(z8()-.5);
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
auto& b=q7[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qF hint;
for(auto [t,a]:sorted){
auto& qc=q7[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qV(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qA][qA];
static int qx=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qA]={},in[qA]={};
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
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qm=heat/n;
int Qi[qA]={},Zc=0;
qF qG=ans;
double qS=qa.q4();
static float qr[qA][qA];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qA][qA];
vector<pair<int,int>> touched;
auto zA=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qG[k-1],v=qG[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zW=0,q5=6;
zL Qz(ans);
double QC=0;
while(qz()<stop){
double rent=0;
if(QW>1){
qS=Qz.value.q4()-QC;
rent=(QW-1)*zo*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zL r=Qz;
double z0=QC,Qa=0;
qF branch;
double zS=-1e90;
double zx=qa.q4();
++tries;++qx;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zr(q5);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qm*(.3+z8())*(1.25-.82*(qz()-begin)/(stop-begin));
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
r.qw=3;
if(QW>1||(!narrow&&zr(8))){
struct Q9{
zL r;
int Ql;
double qw;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qu,tax;
};
vector<Q9> qR,QD;
qR.reserve(10);QD.reserve(10);
qR.push_back({Qz,cut,QC});
double QV=.81+.14*z8();
int keepCount=4+zr(4);int Qj=keepCount+5;
static int Qb[qA][qA];
for(int z=0;z<min(Qv,17)&&qz()<stop;z++){
Pick top[14];int num=0;
double qn=qS-.24/n;
for(int j=0;j<int(qR.size());j++){
auto& qE=qR[j];auto& p=qE.r;
int k=qE.Ql;
Qb[p.at(k-1)][p.at(k)]=qx;
double zc=p.value.q4()-qE.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qx)return;
zg Qf=mode==0?0:zQ(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qh+Qf>qj)return;
double q=zc+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qf*zo;
double val=q+QV*loss(u,v)-rent*(p.value.qh+Qf-Qz.value.qh);
if(val+.3*zs<=qn)return;
val+=.3*zs*z8();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qu)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qh+Qf,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qw+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zM==num)num=min(num+1,Qj);
while(zM&&top[zM-1].qu<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qu;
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
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
if(num>keepCount){
double real[16],zl[16];int front[16]={};
for(int i=0;i<num;i++){
auto& a=top[i];
real[i]=a.v.q4()-a.tax;
zl[i]=real[i]+1.16*loss(a.u,a.vv)-rent*(a.v.qh-Qz.value.qh);
}
for(int h=0;h<num;h++){
bool done=true;
for(int i=0;i<num;i++)if(!front[i]){
bool dominated=false;
for(int j=0;j<num;j++)if(i!=j&&(!front[j]||front[j]==h+1)&&real[j]>=real[i]&&zl[j]>=zl[i]&&(real[j]>real[i]||zl[j]>zl[i])){
dominated=true;break;
}
if(dominated)done=false;
else front[i]=h+1;
}
if(done)break;
}
for(int i=0;i<num;i++)top[i].qu-=.043/n*(front[i]-1);
int first=0,second=0;
for(int i=1;i<num;i++){
if(real[i]>real[first])first=i;
if(zl[i]>zl[second])second=i;
}
top[first].qu+=.069/n;top[second].qu+=.032/n;
partial_sort(top,top+keepCount,top+num,[](auto& a,auto& b){return a.qu>b.qu;});
num=keepCount;
}
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qR[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qu=p.v.q4()-p.tax-rent*(p.v.qh-Qz.value.qh);
if(qu>max(zS,qS-.16/n)){zS=qu;branch=row.qH;Qa=p.tax;}
}
if(qa.q4()>zx+1e-12)break;
qR.swap(QD);
}
}else
for(int t=0;t<Qv&&qz()<stop;t++){
zN qk{};
Sol qX;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zb=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zN QT{};
double bias=.019/n;
auto qN=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qx||ban[y][q]==qx)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qH[b]]+qr[r.qH[c-1]][x]-qr[y][r.qH[b]]-qr[r.qH[c-1]][u];
zC X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zQ(X,Y+Z)+zQ(Y,Z);
zg qh=r.value.qh+dc;
if(qh>r.Qk)return;
double qp=zy-zo*(dc+3*(max(0LL,qh-qj)-max(0LL,r.value.qh-qj)));
if(qp<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qx)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qx||ban[r.qH[c-1]][x]==qx)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qp+min(floorGap,weak)*credit+zs*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zb){
third=qt;qt=zb;zb=ql;QT=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zc)return;
Qi[i]=Zc;zb=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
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
if(zb>-1e8){
double merit=zb+min(bias,.23*(zb-qt+(close?0:zb-third)));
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
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qx;
auto [a,b,c,d]=qk;
auto qw=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z0-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qk,qX);
z0+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.q4()>zx+1e-12){break;}
if(t>=1&&r.value.qh<=qj&&r.value.q4()-z0>zS&&r.value.q4()-z0>qS-.175/n){
zS=r.value.q4()-z0;Qa=z0;branch=r.qH;
}
if(r.value.q4()<zx-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zD(ans,r.qH,zr(2),stop);
bool win=qa.q4()>zx+1e-12;
if(win){zW=0;q5=max(6,q5-2);}
else if(++zW%84==0)q5=min(19,q5+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zS>qS?2:.28);
if(win||zW>=340){
if(zW>=340||touched.size()>30)reset();
zW=0;qG=ans;Qz=zL(ans);QC=zA(ans);qS=qa.q4()-QC;
}else if(zS+Qa>zx-.86/n&&zS>qS+drift*log(z8())){
qG=move(branch);qS=zS;QC=Qa;Qz=zL(qG);
}
if(zW&&zW%21==0){
for(int z=0;z<1+q5/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zA(qG);qS=Qz.value.q4()-QC;
}
}
reset();
}
void search(){
if(QH()){Qn=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qz()+.75,zI*.35));
if(!qi) QB(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=hard-.02;
if(range>=n*95&&(qi||zn))qf=min(qf,qz()+.61);
if(qa.qh>qj) rescue(hard);
if(qa.qh>qj||qz()>=qf)return;
QQ();
if(qi){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qn&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qP(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qn)return;
zL Zb(ans);
Zb.zY(min(qf,qz()+.14),16);
if(zn&&qi) zJ(min(qf,qz()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zS=!qi&&z3<75*n;
qF Qh=q6;
if(!qi&&z5.qh<qj-qj/200){
for(int q3=0;q3<4&&qz()<qf*.13;++q3){
qF qc=bundles(q3<2?q6:ans,.02+q3*.019,q3%2);
if(eval(qc).qh>qj)continue;
zL zv(qc);
qP(qc);
zv.zY(min(qf,qz()+.023),5);
zD(ans,zv.qH,q3%2,min(qf,qz()+.012));
}
}
double QX=qa.q4();
int zW=0;
for(int qo=0;qz()<qf;++qo){
if(qa.q4()>QX+1e-8){QX=qa.q4();zW=0;}
else ++zW;
if(zW>=5&&qz()>.94&&(n<=68||z3<=9*n))break;
bool qW=!zn&&z5.qh>=qj-qj/200;
if(zS&&!qW&&qz()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qF zv=Qo(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zv).qh<=qj){
zL tune(zv);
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
if(zn&&qi&&qo) zJ(min(qf,qz()+.15));
qF old=ans;
qF qc=ans;
if(qo%4==2&&(qW||qi||qo>4)){
qF qt=(!qW&&!qi)?
bundles(q6,.1,zr(2)):qV(q6,zr(2),.6+z8()*2.);
Sol v=eval(qt);
if(v.qh<=qj){
qP(qt);
qc=move(qt);
} else if(qW) qc=q6;
}
if(qo&&qi&&qo%3==1){
qF qt=matching(max(1,Q+qa.qe.qp),zn?0.:5.,.02*z8(),min(qf,qz()+.12));
if(eval(qt).qh<=qj){
qP(qt);
qc=move(qt);
}
}
zL work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qi) slice*=.45;
if(zS&&!qW) slice*=.68;
double reserve=qi?0.:.10;
Za(work,min(qf-reserve,qz()+slice),qo);
if(!qi&&qz()<qf){
double qb=min(qf,qz()+.050);
zD(ans,work.qH,qo&1,qb);
zD(ans,Qh,!(qo&1),qb);
zD(ans,old,qo&1,qb);
Qh=work.qH;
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
if(!Qn&&!settled()&&qa.qh<=qj)Zf(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
