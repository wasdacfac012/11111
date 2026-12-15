#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qv = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zz = 4.30;
double qw(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zr(int count){ return (uint64_t(rng())*count)>>32; }
double z7(){ return (rng()+0.5)/4294967296.; }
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
int qq=0,zu=0;
Link operator+(Link b) const{ return{qq+b.qq,zu+b.zu}; }
Link operator-(Link b) const{ return{qq-b.qq,zu-b.zu}; }
};
struct zD{
zh zC=0,zY=0;
zD operator+(zD b) const{ return{zC+b.zC,zY+b.zY}; }
zD operator-(zD b) const{ return{zC-b.zC,zY-b.zY}; }
};
zh zP(zD a,zD b){ return b.zC*a.zY-a.zC*b.zY; }
int n,Q,Lo[qv],Hi[qv];
zh qk,zi;
double zo;
zD zw[qv];
Link zp[qv][qv];
qE pre[qv],z1[qv],topo;
bitset<qv> q2[qv],succs[qv];
bool qi=true,zn=true;
struct Sol{
zh qj=INF;
Link qf;
double za() const{
return log(max(1e-100,double(Q+qf.qq))) - qj*zo - qf.zu*rho;
}
bool beats(const Sol& qu) const{
if(qj==INF)return false;
if(qj>qk||qu.qj>qk)return qj<qu.qj;
return za()>qu.za()+1e-13;
}
};
Sol qa,z4;
qE ans,q5;
bool readProblem(){
n=zq.qT();
if(n<1||n>=qv)return false;
zh Q4=zq.qT();
qk=zq.qT();
zo=1./qk;
for(int i=0;i<n;++i){
Q+=zq.qT(true);
zw[i]={zq.qT(),zq.qT()};
zi+=Q4*zw[i].zY+zq.qT()*zw[i].zC;
if(zP(zw[i],zw[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qq=zq.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zu=zq.qT(true);
int m=zq.qT();
qi=(m==0);
while (m--){
int u=zq.qT()-1,v=zq.qT()-1;
z1[u].push_back(v);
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
for(int v:z1[u]){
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
Sol eval(const qE& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
zh context=0;
bitset<qv> Qi;
int q7=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qj+=context*zw[u].zY;
context+=zw[u].zC;
value.qf=value.qf+zp[q7][u];
q7=u;
}
return value;
}
void qP(const qE& qc){
Sol v=eval(qc);
if(v.qj<z4.qj){
z4=v;
q5=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qI(n),qx(n),q4(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qx[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q4[qA]=q4[qA&(qA-1)]+zw[__builtin_ctz(qA)].zC;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qx[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q4[qA]*zw[u].zY);
}
}
qE zA;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qx[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qI[u]&~qA)&&tail[qA]==tail[qd]+q4[qA]*zw[u].zY){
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
auto dfs=[&](auto&& visit,int z3,Sol cur,int qS)->void{
if((++calls&4095)==0&&qw()>zz*.55) done=false;
if(!done)return;
if(z3==all){
if(cur.beats(qa)) qP(zA);
return;
}
for(int s=qx[zA.size()]&~z3;s;s&=s-1){
int u=__builtin_ctz(s),qd=z3|(1<<u);
zh qj=cur.qj+q4[z3]*zw[u].zY;
if(qI[u]&~z3||qj+tail[qd]>qk)continue;
zA.push_back(u);
visit(visit,qd,{qj,cur.qf+zp[qS][u]},u);
zA.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qV(const qE& hint,bool qh,double focus){
vector<int> Qc(n),rel(n),QE(n),qO(n),z6(n);
for(int k=0;k<n;++k){
int u=hint[k];
z6[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qc[u]=qh?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qO[u]=(qh?z1[u]:pre[u]).size();
}
for(int i=0,zB=0;i<n;++i){
zB+=QE[i];
QE[i]=i+1-zB;
}
qE result;
int q7=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double ql=-1e100;
for(int u=0;u<n;++u){
if(qO[u]||rel[u]>i||Qc[u]>bound)continue;
Link zO=qh?zp[u][q7]:zp[q7][u];
double bid=-double(z6[u])/n;
if(focus>0)
bid+=focus*(n*(zO.qq/qm-rho*zO.zu)+.04*z7());
if(bid>ql){ql=bid;pick=u;}
}
if(pick<0)return{};
qO[pick]=-1;
for(int v:(qh?pre[pick]:z1[pick])) --qO[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
q7=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qh=false){
qE qt(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qz)->bool{
for(int v:(qh?pre[u]:z1[u])) if(Qb[v]!=qz){
Qb[v]=qz;
if(qt[v]<0||self(self,qt[v],qz)){
qt[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qt;
}
qE contract(qE qt,bool qh,bool& unique){
vector<zD> size(zw,zw+n);
vector<qE> q6(n);
for(int i=0;i<n;++i) q6[i]={i};
qE qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q6[v].empty()){
zh zy=u<0?0:zP(size[u],size[v]);
if(u<0||(qh?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qU:q6[qt[u]];
dest.insert(dest.end(),q6[u].begin(),q6[u].end());
q6[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qh) reverse(qU.begin(),qU.end());
return qU;
}
void Qp(const qE& a,const qE& b,double zl,int Qt){
if(a.empty()||b.empty()||qw()>=zl)return;
const qE* ze[2]={&a,&b};
int QR[qv],where[qv],qI[qv]={};
int count[2]={int(a.size()),int(b.size())};
zh zC[2][qv]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QR[u]=s;
where[u]=j;
zC[s][j+1]=zC[s][j]+zw[u].zC;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zB=(count[0]+1)*stride;
struct Step{ zh qH; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qO=0;
};
vector<Cell> grid(zB);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zL=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*ze[s])[index],to=at+(s?1:stride);
if(zL<Lo[u]||zL>Hi[u]||qI[u]>zL-index||grid[to].low==INF)continue;
zh qs=zw[u].zY*(zC[0][i]+zC[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qO++]={qs,u,to};
}
for(int k=0;k<state.qO;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qu=qk-zi-grid[0].low;
qE qc;
for(int at=0;at!=zB-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qu<0)return;
vector<array<double,2>> value(zB);
double zH=1,low=1,high=0;
for(int it=0;it<Qt&&qw()<zl;++it){
double qm=max(1,Q+qa.qf.qq);
auto zO=[&](int u,int v){ return zp[u][v].qq/qm-zp[u][v].zu*rho; };
for(int at=zB-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qO;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qO ? -1e100:0.;
for(int h=0;h<zb.qO;++h)
future=max(future,zO(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qH*zo;
}
}
int q7=n;
zh qL=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zB-1;){
auto& cell=grid[at];
int k=0;
if(cell.qO==2){
k=value[at][1]+zO(q7,cell.move[1].u)>value[at][0]+zO(q7,cell.move[0].u);
if(cell.move[k].qH>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qH;
q7=x.u;
qc.push_back(q7);
at=x.to;
}
qP(qc);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qf.qq==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zm,const qE& qd){
int a[3][qv],l[3]={},id[qv],at[qv],need[qv][3]={};
zh sum[3][qv]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zm[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zC;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zY=1;
for(int pass=0;pass<9&&qw()<zz*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qw()>zz*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zh t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &ql=dp[z%M][i];ql=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qm-e.zu*rho;
if(d>ql){ql=d;from[z][i]=j;}
}
ql-=(t-zw[u].zC)*zw[u].zY*zo*zY;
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
Sol r=eval(q);qP(q);
if(r.qj>qk){zY*=10;continue;}
if(zY>1)return false;
if(qm==Q+r.qf.qq)return true;
qm=max(1,Q+r.qf.qq);
}
return false;
}
double qJ[2][qv],QW=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double q7){
double QY[2][qv]={};
for(int h=0;h<Qt&&qw()<q7;h++){
int a=h&1;
for(int i=0;i<n;i++){
double ql[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QY[1-a][j];
if(q<=ql[9])continue;
int k=9;
while(k&&q>ql[k-1])ql[k]=ql[k-1],k--;
ql[k]=q;
}
double v=ql[9];
for(int k=8;k>=0;k--)v+=(ql[k]-v)*Qw;
QY[a][i]+=(v-QY[a][i])*.76;
}
}
memcpy(qJ,QY,sizeof QY);
}
void braid(qE zm,const qE& qd,int qp,double zY,double qb,bool rev,double Q2){
int m=zm.size();
if(m<2||m>96||qw()>=qb)return;
int nx[qv],id[qv],Qc[qv],Qn[qv],Qs[qv]={};
qE ze[96];
zD suf[qv];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zm[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q7=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q7;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zD a=zw[u];if(rev)swap(a.zY,a.zC);
suf[u]=suf[q7]+a;Qs[u]=Qs[q7]+1;q7=u;
}
}
static zh D[qv][qv],qH[qv][qv];
static double link[qv][qv];
double qm=max(1,Q+max(qa.qf.qq,60000*(n-1)));
zh zd=zi;
for(int i=0;i<m;i++)for(int u:ze[i]){
zd+=(suf[u].zC-suf[nx[u]].zC)*suf[nx[u]].zY;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q2[x])[y]||Qn[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zC-suf[nx[x]].zC)*suf[y].zY;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
zd+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qq/qm-e.zu*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?q2[j][i]:q2[i][j])||Qn[i]+1>Qc[j]||Qn[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qv][qv],Z[qv][qv],P[qv][qv];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zo*n*zY;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q2[p])[q]||Qn[p]+1>Qc[q]||Qn[q]>Qc[p]+1)return -1e7;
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
struct End{double val;int qS,q7;zh qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qp*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.Qy[i]=ze[i][0];
vector<State> qR(1,first),zQ;
int size=1;while(size<2*m*qp)size*=2;
vector<int> qz(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qp);
uint64_t QN[qv],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QN[i]=zv;}
double Zd=zY*zo;
double bias[qv];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qw()>qb)return;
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
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qk?p.top.val+link[p.top.q7][u]:-1e90;
double y=p.alt.qs+c<=qk?p.alt.val+link[p.alt.q7][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qS,u,q.qs+c};
uint64_t key=p.key^QN[u];
int h=key&(size-1);
while(qz[h]==k&&buf[who[h]].key!=key)h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;who[h]=buf.size();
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
zQ.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zQ[j];
t=qR[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q7});e->qS=hist.size()-1;
}
}
qR.swap(zQ);
}
for(auto e:{qR[0].top,qR[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qS;k>=0;k=hist[k].qS)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QH(){
qE qe=topo;
stable_sort(qe.begin(),qe.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qV(qe,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qj<=qk;
if(smallProblem())return true;
qE qt=cover();
qE qd(n,-1),zm;
for(int u=0;u<n;++u){
if(qt[u]<0) zm.push_back(u);
else qd[qt[u]]=u;
}
if(zm.size()==1)return qa.qj<=qk;
if(zm.size()==3&&weave(zm,qd))return true;
int z2=0;
for(int u=0;u<n;u++)z2+=Hi[u]-Lo[u];
if(zm.size()>=4&&int(zm.size())<=min(96,max(24,n/6))&&z2>60*n){
int m=zm.size();
int qp=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qw()<1.6;z++){
braid(zm,qd,z?qp:qp/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zm.size()==2){
qE ze[2];
for(int s=0;s<2;++s)
for(int u=zm[s];u>=0;u=qd[u]) ze[s].push_back(u);
Qp(ze[0],ze[1],min(zz*.65,qw()+.25),22);
}
if(zn)return false;
qE z6(n);
for(int k=0;k<n;++k) z6[topo[k]]=k;
for(int mode=0;mode<14&&qw()<zz*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q0=back?z1[u]:pre[u];
for(int p:q0){
int& old=forest[u];
if(old<0||(back?z6[p]<z6[old]:z6[p]>z6[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z6[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qj==qk&&unique)return true;
if(v.qj>qk){
qP(qV(qc,back,0));
qP(qV(qc,!back,0));
}
if(qa.qj<=qk&&mode>=2)break;
}
stable_sort(qe.begin(),qe.end(),[](int x,int y){return zP(zw[x],zw[y])>0;});
qP(qV(qe,false,0));
qP(qV(qe,true,0));
return false;
}
bool Qm=false;
qE matching(double qm,double zY,double noise,double qb,const vector<qE>& pieces={}){
const bool q1=!pieces.empty();
int m=q1?int(pieces.size()):n+1;
auto expand=[&](const qE& qd){
qE qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q1) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q1){
Link e=zp[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zu-e.qq/qm;
continue;
}
double w=rho*zp[u][v].zu-zp[u][v].qq/qm;
if(u<n&&v<n){
if(q2[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zY*max(0LL,-zP(zw[u],zw[v]))*zo;
}
qs(u,v)=w+noise*z7()/n;
}
vector<int> zT(m,-1),qd(m,-1),qS(m);
vector<double> zj(m),qC(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zt=1e70)->bool{
fill(qC.begin(),qC.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,q9=-1;
double QJ=0;
while (u!=-1){
double zd=u==QG?0:QJ-qs(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zd+qs(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qC[j]){
qC[j]=d;
qS[j]=u;
}
if(v<0||qC[j]<qC[v]||(qC[j]==qC[v]&&zT[j]<0)) v=j;
}
if(v<0||qC[v]>1e60||qC[v]>zt+1e-12)return false;
QJ=qC[v];
done[v]=1;
q9=v;
u=zT[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qC[j]-QJ;
while (q9>=0){
u=qS[q9];
zT[q9]=u;
swap(qd[u],q9);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qw()>=qb)return{};
if(!augment(row))return{};
}
if(zn&&zY==0&&noise==0&&qm==Q+qa.qf.qq){
double internal=0;
if(q1) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qq/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qw()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z4.qj*zo;
if(Q1<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qv> Qi;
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
auto oldNext=qd,oldOwner=zT;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qw()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zT[v]=-1;
forbidden[u*m+v]=1;
double zt=qs(u,v)-zj[v]+Q1-qa.za();
if(augment(u,zt)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zT=oldOwner;
zj=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q1&&leafBound<=qa.za()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z5(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(z5[i]<0){
for(int j=i;z5[j]<0;j=qd[j]) z5[j]=zk;
++zk;
}
priority_queue<Join> Q3;
auto qN=[&](int u,int v){
if(z5[u]==z5[v])return;
int x=qd[u],y=qd[v];
Q3.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qN(u,v);
while (zk>1){
if(qw()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z5[u]==z5[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z5[v];
for(int& id:z5) if(id==old) id=z5[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qN(u,i);qN(v,i); }
}
return expand(qd);
}
void zI(double qb){
if(n<12)return;
vector<double> z6(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qw()<qb;++iter){
double qm=max(1,Q+qa.qf.qq);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zO=[&](int u,int v){return n*(zp[u][v].qq/qm-rho*zp[u][v].zu);};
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
bitset<qv> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qP(matching(qm,0.,0.,min(qb,qw()+.014),QO));
}
}
struct Node{
zh zC,zW;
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
return qa.qj<=qk&&upperLog<=qa.za()+1e-11;
}
void zg(vector<Node>& qY,vector<Edge>& qf,double qb,bool qM=false,bool full=false){
auto QL=[&](const qE& zA,zh=INF){
if(qM) qP(qE(zA.rbegin(),zA.rend()));
else qP(zA);
};
int end=qY.size()-1;
qY[end].zW=0;
for(int i=end-1;i>=0;--i){
Node& qD=qY[i];
int qP=qD.begin;
for(int j=qD.begin;j<qD.end;++j){
Edge x=qf[j];
if(qY[x.to].zW==INF)continue;
x.qH+=qY[x.to].zW;
qD.zW=min(qD.zW,x.qH);
qf[qP++]=x;
}
qD.end=qP;
for(int j=qD.begin;j<qD.end;++j) qf[j].qH-=qD.zW;
}
if(qY[0].zW>=INF)return;
const zh z8=qk-zi-qY[0].zW;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qf[e].qH) ++e;
qc.push_back(qf[e].u);
i=qf[e].to;
}
QL(qc,qk-z8);
if(z8<0)return;
vector<zh> QF(qY.size(),INF);
QF[0]=0;
int z3=0;
for(int i=0;i<end;++i){
auto& qD=qY[i];
int begin=qD.begin;
qD.begin=z3;
if(QF[i]<=z8) for(int j=begin;j<qD.end;++j){
Edge x=qf[j];
zh qs=QF[i]+x.qH;
if(qs>z8)continue;
QF[x.to]=min(QF[x.to],qs);
qf[z3++]=x;
}
qD.end=z3;
}
qf.resize(z3);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qf.qq);
auto zF=[&](int u,int v){
if(qM) swap(u,v);
return zp[u][v].qq/qm-rho*zp[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qw()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qw()>=qb)return;
const auto& qD=qY[i];
for(int j=qD.begin;j<qD.end;++j){
Edge& x=qf[j];
const auto& dest=qY[x.to];
double ql=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
ql=max(ql,qf[p].value+zF(x.u,qf[p].u));
x.value=ql-lambda*zo*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zN=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qD=qY[i];
int Ql=qD.begin;
double ql=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qf[p].value+zF(prevJob,qf[p].u);
if(d>ql){ql=d;Ql=p;}
}
const auto& x=qf[Ql];
zN+=x.qH;
qq+=zF(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=z8;
qc.clear();
int q7=n;
for(int i=0;i!=end;){
const Node& qD=qY[i];
int Ql=-1;
double ql=-1e80;
for(int p=qD.begin;p<qD.end;++p){
double d=qf[p].value+zF(q7,qf[p].u);
if(d>ql&&qf[p].qH<=left){
ql=d;
Ql=p;
}
}
auto& x=qf[Ql];
qc.push_back(x.u);
left-=x.qH;
q7=x.u;
i=x.to;
}
QL(qc,qk-left);
if(full){
double bound=log(qm)-1.+Q/qm+qq
+zo*(double(z8)-qk-lambda*zN+(lambda-1)*z8);
upperLog=min(upperLog,bound);
if(settled())return;
if(zN<=z8&&(lambda==1||zN==z8) &&
qm!=max(1,Q+qa.qf.qq)&&pass<4){
qm=max(1,Q+qa.qf.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zN>z8){
lo=lambda; lowGain=qq; lowCost=zN;
} else{
hi=lambda; highGain=qq; highCost=zN;
if(lambda==1||zN==z8)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qw()>=qb||z8==0||qm<=1)return;
const double qZ=log(qm)-1.+Q/qm-(qk-z8)*zo;
double q9=qa.za()-qZ;
struct Label{ double zF; zh money; int qd; };
vector<int> first(qf.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qD,int qS,zh cash,double qK)->void{
if((++calls&2047)==0&&(qw()>=qb||calls>=350000)){
stop=true;
return;
}
if(qD==end){
if(qK>q9+1e-12){
QL(qc);
q9=qa.za()-qZ;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=qY[qD].begin;p<qY[qD].end;++p){
const Edge& x=qf[p];
if(x.qH>cash)continue;
double value=zF(qS,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zo<=q9+1e-12)continue;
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
const Edge& x=qf[p];
zh rest=cash-x.qH;
double zG=qK+zF(qS,x.u)-x.qH*zo;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zF>=zG){dominated=true;break;}
if(z.money<=rest&&z.zF<=zG) *link=z.qd;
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
explore(explore,0,n,z8,0.);
}
void QA(double qb){
using Set=bitset<qv>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qp=0;
for(int u=0;u<n;++u) qp+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qp);
}
if(peak>32&&n>20){
qE qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z3; uint64_t key; };
uint64_t hashes[qv];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qR(1),zQ;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qf;
vector<int> table(65536,-1),qz(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qE qL;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zQ.clear();
int QS=qY.size();
for(const auto& p:qR){
if((zd&255)==0&&(qw()>qb||qf.size()>680000||qY.size()>240000))return;
qY[zd].begin=int(qf.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z3[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z3[u]||(q2[u]&~p.z3).any())continue;
if(++branches>30)return;
Set add=p.z3;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qz[h]==k&&zQ[table[h]].z3!=add) h=(h+1)&65535;
if(qz[h]!=k){
if(zQ.size()>=25000)return;
qz[h]=k;
table[h]=int(zQ.size());
zQ.push_back({add,key});
qY.push_back({qY[zd].zC+zw[u].zC,INF,0,0});
}
qf.push_back({u,QS+table[h],qY[zd].zC*zw[u].zY,0});
}
qY[zd].end=int(qf.size());
++zd;
}
if(zQ.empty())return;
qR.swap(zQ);
}
if(qw()<qb&&qR.size()==1) zg(qY,qf,qb,false,true);
}
struct zM{
int Q0,Q5,QK,end;
};
struct zK{
qE qG;
int zL[qv];
zD zf[qv];
Sol value;
double qy=0;
zh z8;
explicit zK(qE zA):qG(move(zA)),value(eval(qG)),z8(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zL[u]=k;
zf[k+1]=zf[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q7(zM m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z1[u]) if(zL[v]>=b&&zL[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qG[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zL[v]>=b&&zL[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qG[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qG[k]])return false;
}
return true;
}
double test(zM m,double qn,Sol& qX,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qi&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qn;
zh Qf=0;
if(!zn){
zD left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qf=zP(left,middle+right)+zP(middle,right);
}
zh qj=value.qj+Qf;
if(qj>z8)return qn;
int Qy=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zy=zp[Qy][u]+zp[y][tail]-zp[Qy][x]-zp[v][tail];
if(b==c) zy=zy+zp[v][x]-zp[y][u];
else{
int f=qG[b],l=qG[c-1];
zy=zy+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qf*zo+rho*zy.zu;
if(qj>qk||value.qj>qk)
charge+=qy*zo*(max(0LL,qj-qk)-max(0LL,value.qj-qk));
int zd=Q+value.qf.qq;
double gainChange=0;
if(zy.qq){
if(zd>0&&zd+zy.qq>0){
double r=double(zy.qq)/zd;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zy.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
qX={qj,value.qf+zy};
return deltaScore;
}
void apply(zM m,Sol qX){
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
if(value.beats(qa)||value.qj<z4.qj) qP(qG);
}
void zX(double qb,int sweeps){
z8=max(qk,value.qj);
qy=value.qj>qk?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qw()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qw()>=qb)return;
double qn=1e-13;
Sol qX;
zM ql{};
auto consider=[&](zM m){
Sol zG;
double d=test(m,qn,zG);
if(d>qn){
qn=d;
ql=m;
qX=zG;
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
apply(ql,qX);
z8=max(qk,value.qj);
}
}
}
}
};
vector<int> outE[qv],inE[qv];
void QQ(){
int z2=0;for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
pr=z2>=70*n&&n>50&&qw()<1.14;
if(pr&&!zn&&qk>=z4.qj&&qk-z4.qj<=qk/82)
QW=clamp(.047*qk/(qk-z4.qj+.001*qk),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qj<=qk)qm=max(qm*.8,double(Q+qa.qf.qq));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zP(zw[i],zw[j])>0;});
int loc[qv];
zD cum[qv];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float qe[qv][qv];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zu-zp[i][j].qq/qm;
if(!zn){
zD p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zP(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zP(zw[s[a]],cum[l]-cum[a+1])+zP(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zP(zw[j],zw[i]);
z+=d*zo*.95*QW;
}
qe[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any()?0.:-double(qe[i][j]);},zn?.34:.64,15,qw()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qe[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any())continue;
ranks.emplace_back(qe[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
if(pr&&qw()+.1<zz){
const int qp=(n+19)/20,tot=(n+qp-1)/qp;
struct Piece{unsigned short a,b,k;float x;};
struct EdgeFlow{int i,j,a,b;};
vector<Piece> cells;
vector<EdgeFlow> edges;
static bool has[qv][qv];
cells.reserve(30*n*24);
auto put=[&](int i,int j,int l,int r,double e){
if(has[i][j]||r<l)return;
has[i][j]=1;
int a=cells.size();
for(int t=l;t<=r;){
int k=i==n?0:(t-1)/qp,h=j==n?0:t/qp;
int to=i==n||j==n?t+1:min({r+1,(k+1)*qp+1,(h+1)*qp});
float x=exp(clamp(e/.037,-11.,6.))*(to-t)/(r-l+1.);
cells.push_back({(unsigned short)(20*i+k),(unsigned short)(20*j+h),(unsigned short)(j==n?tot:h),x});
t=to;
}
edges.push_back({i,j,a,int(cells.size())});
};
for(int u=0;u<n;u++){
for(int h=0;h<2;h++)for(int v:h?inE[u]:outE[u]){
int i=h?v:u,j=h?u:v;
put(i,j,max(Lo[i]+1,Lo[j]),min(Hi[i]+1,Hi[j]),-n*qe[i][j]-.11);
}
if(!Lo[u])put(n,u,0,0,0.);
if(Hi[u]==n-1)put(u,n,n,n,0.);
}
static double first[qv*20],second[qv*20],z8[21];
double until=qw()+.105;
for(int z=0;z<23&&qw()<until;z++){
fill_n(first,20*(n+1),1e-8);
fill_n(second,20*(n+1),1e-8);
fill_n(z8,21,1e-7);
for(auto &q:cells){
first[q.a]+=q.x;second[q.b]+=q.x;z8[q.k]+=q.x;
}
for(int i=0;i<=n;i++){
double q9[20],sum=0;
for(int k=0;k<20;k++){
int id=i*20+k;sum+=q9[k]=sqrt(first[id]*second[id]);
}
for(int k=0;k<20;k++){
int id=i*20+k;double w=q9[k]/sum;
first[id]=sqrt(w/first[id]);second[id]=sqrt(w/second[id]);
}
}
for(int k=0;k<=tot;k++)z8[k]=pow((k==tot?1:min(qp,n-k*qp))/z8[k],.17);
for(auto &q:cells)q.x=clamp(q.x*first[q.a]*second[q.b]*z8[q.k],1e-19,5.);
}
for(auto [i,j,a,b]:edges)if(i<n&&j<n){
double f=0;for(int k=a;k<b;k++)f+=cells[k].x;
qe[i][j]-=.028/n*log(.065+f);
}
for(int i=0;i<n;i++)for(int h=0;h<2;h++){
auto &list=h?inE[i]:outE[i];
sort(list.begin(),list.end(),[&](int j,int k){return h?qe[j][i]<qe[k][i]:qe[i][j]<qe[i][k];});
}
}
}
zM propose(const zK& qc){
int i=zr(n),j=0;
unsigned kind=zr(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z6=min(zr(wanted.size()),zr(wanted.size()));
j=qc.zL[wanted[z6]];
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
int z2=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zr(min(z2/2,8));
int right=zr(2)?left:1+zr(min(z2-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zr(min(z2-1,12));
int k=zr(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zK& r,double temp){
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
for(int p:pre[u]) if(r.zL[p]<i) lo=max(lo,r.zL[p]+1);
for(int s:z1[u]) if(r.zL[s]>=e) hi=min(hi,r.zL[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qf.qq);
auto zO=[&](int a,int b){
return zp[a][b].qq*slope-zp[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zO(a,x)+zO(y,b)-zO(a,b);
};
zD load=r.zf[e]-r.zf[i];
double q8[qv];
zh spare=r.z8-r.value.qj;
q8[i]=insert(r.at(i-1),r.at(e));
double ql=q8[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qs=zP(r.zf[i]-r.zf[j],load);
q8[j]=qs<=spare?insert(r.at(j-1),u)-qs*zo:-1e80;
ql=max(ql,q8[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qs=zP(load,r.zf[j+len]-r.zf[e]);
q8[j]=qs<=spare?insert(u,r.at(j+len))-qs*zo:-1e80;
ql=max(ql,q8[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q8[j]+9*temp>ql) sum+=exp((q8[j]-ql)/temp);
q8[j]=sum;
}
int j=lower_bound(q8+lo,q8+hi+1,z7()*sum)-q8;
if(j==i||j>hi)return;
zM m=j<i?zM{j,i,i,e}:zM{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zE(qE a,qE b,bool qh,double qb){
if(a==b||qw()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qv],ib[qv];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qR(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qf;
qY.reserve(12*n);
qf.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qv]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qw()>=qb)return;
int qZ=qY.size();
qd.clear();
for(auto Q6:qR){
int x=Q6.x,y=Q6.y;
qY[at].begin=int(qf.size());
auto extend=[&](int u){
int zL=qh?n-1-k:k;
if(zL<Lo[u]||zL>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zD q3=zw[u];
if(qh) swap(q3.zC,q3.zY);
if(index[i]<qZ){
index[i]=int(qY.size());
qY.push_back({qY[at].zC+q3.zC,INF,0,0});
qd.push_back({i,j});
}
qf.push_back({u,index[i],qY[at].zC*q3.zY,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qf.size());
}
if(qd.empty())return;
qR.swap(qd);
}
zg(qY,qf,qb,qh);
}
void bridge(zK& r,double temp){
int k=zr(n),u=r.qG[k];
bool qh=zr(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zr(adj.size()),zr(adj.size()))],j=r.zL[v];
if(qh) swap(k,j);
if(j==k+1)return;
zM ql{};
Sol pick;
double zz=temp*log(z7());
auto qN=[&](zM m){
Sol val;
double d=r.test(m,zz,val);
if(d>zz){zz=d;ql=m;pick=val;}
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
if(ql.end) r.apply(ql,pick);
}
void Za(zK& qU,double qb,int qo){
double begin=qw();
if(qb<=begin)return;
bool qW=!zn&&z4.qj>=qk-qk/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zn&&qi) heat*=.48;
if(!zn&&qi&&!qo) heat=.094/n;
if(!qW&&!zn&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qU.qG;
qU.z8=qW&&qo%3!=0?qk+qk/500:qk;
for(;;){
double t=(qw()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zn?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qW){
qE qa=ans;
zE(qa,qU.qG,qo&1,min(qb,qw()+.006));
zE(checkpoint,qU.qG,!(qo&1),min(qb,qw()+.006));
checkpoint=qU.qG;
nextJoin+=.16;
}
qU.qy=5+200*t*t*t;
if(t>.83&&qU.value.qj>qk) qU=zK(ans);
if(t>.83) qU.z8=qk;
if(!qW&&!zn){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QU(qU,temp*.92);
}
for(int q3=0,zB=qW||zn?1024:448;q3<zB;++q3){
zM move=propose(qU);
if(!move.end)continue;
Sol qX;
double zt=temp*log(z7());
if(qU.test(move,zt,qX)>zt) qU.apply(move,qX);
}
}
}
qE Qo(qE ref,int qB,int qp,bool qM,double zY,
double bias,double qb,bool zS=false){
using zJ=uint64_t;
if(qw()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qv],rel[qv],Qc[qv];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qM?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qB,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qf.qq);
auto worth=[&](int u,int v){
const Link& e=qM?zp[v][u]:zp[u][v];
return n*(e.qq/qm-rho*e.zu);
};
double row[qv]={},col[qv]={};
for(int q3=0;q3<4&&bias>0;++q3){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qB-1);
int right=a==n?n:min(n,loc[a]+2*qB+2);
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
struct Ze{int u,zc;};
struct End{double qK;int u,zc;};
struct Group{zJ qA;End ql,qu;};
vector<Ze> history;
history.reserve(2*qp*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zJ(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qp*(4*qB+8)) size*=2;
vector<int> QZ(size,-1),qz(size,-1);
vector<zJ> keys(size);
qd.reserve(qp*(qB+2));
vector<Node> qY;
vector<Edge> qf;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zU;
int Qd=0;
if(zS){
qY.reserve(n*qp+1);
qY.push_back({0,INF,0,0});
qf.reserve(min(650000,n*qp*4));
list.reserve(qp*(qB+2));
zU.resize(qp*(qB+2)+1);
}
const double Zd=(qM?-1.:1.)*n*zY*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qw()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zJ need[64]={},zl[64]={},released=0;
zJ full=(zJ(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zJ(1)<<p;
zl[max(0,Qc[u]-k)]|=zJ(1)<<p;
for(int a:(qM?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zJ(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zJ z0=full&~g.qA;
zJ qx=z0&released;
if(!(g.qA&1)) qx&=1;
for(int d=0;d<qB&&qx;++d){
zJ Qk=z0&zl[d];
if(__builtin_popcountll(Qk)>=d+1){qx&=Qk;break;}
}
if(!qx)continue;
const double* a=&q1[g.ql.u*(n+1)];
const double* b=&q1[g.qu.u*(n+1)];
zD crossed;
while (qx){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zJ bit=zJ(1)<<p;
z0^=bit;
if(qx&bit){
qx^=bit;
if(!(need[p]&~g.qA)){
double s=g.ql.qK+a[u],t=g.qu.qK+b[u];
double value=max(s,t)-Zd*zP(crossed,zw[u]);
if(k==n-1) value+=q1[u*(n+1)+n];
End end{value,u,s>=t?g.ql.zc:g.qu.zc};
zJ zb=(g.qA|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&qd[QZ[h]].qA!=zb) h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;
keys[h]=zb;
QZ[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qK>e.ql.qK){e.qu=e.ql;e.ql=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zS) list.push_back({Qd+int(&g-qF.data()),u,QZ[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qp){
nth_element(qd.begin(),qd.begin()+qp,qd.end(),
[](const Group& a,const Group& b){return a.ql.qK>b.ql.qK;});
if(zS){
zJ Qe=(zJ(1)<<qB)-1;
for(int i=qp;i<int(qd.size());++i) if(qd[i].qA==Qe){
swap(qd[i],qd[qp-1]);
break;
}
}
qd.resize(qp);
}
if(zS){
int qZ=qY.size();
qY.resize(qZ+qd.size(),{0,INF,0,0});
fill(zU.begin(),zU.end(),-1);
for(int i=0;i<int(qd.size());++i){
zJ key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qz[h]!=k)return{};
zU[QZ[h]]=qZ+i;
}
int it=0;
for(int j=Qd;j<qZ;++j){
Node& qD=qY[j];
qD.begin=qf.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zU[x.zb];
if(to<0)continue;
int u=x.u;
zD q3=zw[u];
if(qM) swap(q3.zC,q3.zY);
qY[to].zC=qD.zC+q3.zC;
qf.push_back({u,to,qD.zC*q3.zY,0});
}
qD.end=qf.size();
}
Qd=qZ;
if(qf.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.ql);
if(g.qu.qK>-1e75) save(g.qu);
}
qF.swap(qd);
}
qE qc;
for(int i=qF[0].ql.zc;i>=0;i=history[i].zc) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qP(qc);
if(zS&&qw()<qb) zg(qY,qf,qb,qM);
return qc;
}
void bandSearch(qE zd,int w,double qb){
if(qw()>=qb||zd.empty())return;
vector<Node> qY;
vector<Edge> qf;
qY.reserve(65536);
qf.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qv],qI[qv];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qw()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qI[j-left]=qA;
}
int nextLayer=qY.size();
qd.clear();
unsigned qx=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qx|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
qY[id].begin=qf.size();
zh zC=qY[id].zC;
unsigned q0=(qA&1)?qx&~qA:qx&1;
for(;q0;q0&=q0-1){
int j=__builtin_ctz(q0);
if(qI[j]&~qA)continue;
int u=zd[left+j],zb=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=qY.size();
qY.push_back({zC+zw[u].zC,INF,0,0});
qd.push_back(zb);
}
qf.push_back({u,lookup[zb],zC*zw[u].zY,0});
}
qY[id].end=qf.size();
}
masks.swap(qd);
if(qf.size()>800000||masks.empty())return;
}
zg(qY,qf,qb);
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
for(int k=0;k<90&&qw()<qb&&qa.qj>qk;++k){
bool back=k%2,unique;
auto& qY=back?pre:z1;
for(int u:topo){
auto& qf=qY[u];
for(int i=int(qf.size())-1;i>0;--i) swap(qf[i],qf[zr(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qj>qk) qP(qV(qc,back,0));
}
for(int it=0;qa.qj>qk&&qw()<qb;++it){
if(!q5.empty()){
zK work(q5);
work.zX(min(qb,qw()+.08),12);
if(qa.qj>qk) bandSearch(q5,4,qb);
if(qa.qj>qk&&qw()<qb)
Qo(q5,14+it%3*5,160,it%2,1e11,0.,min(qb,qw()+.25),true);
if(qa.qj<=qk)return;
for(int t=0;t<4&&qw()<qb;++t) remix(q5,qb,0);
}
if(qa.qj<=qk)return;
qE qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q0=back?z1[u]:pre[u];
if(!q0.empty()) qt[u]=q0[zr(q0.size())];
}
qE qc=contract(qt,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qE qX=qV(qc,dir,0);
qP(qX);
if(qa.qj<=qk)return;
if(!qX.empty()&&qw()<qb){
zK repair(qX);
repair.zX(min(qb,qw()+.04),8);
}
}
}
}
qE bundles(const qE& Qe,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qc;
double center;
bitset<qv> in,qS,qd;
};
vector<Block> q6(n);
int zT[qv],Qq[qv];
for(int k=0;k<n;++k){
int u=Qe[k];
zT[u]=u;
Qq[u]=k;
auto& b=q6[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qS=q2[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zp[u][v].qq/max(1.,Q+88000.*(n-1))-zp[u][v].zu*rho);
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
double zH=zy+.27*qK+jitter*(z7()-.5);
zH-=.12*abs(Qq[u]-Qq[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zT[u],b=zT[v];
if(a==b)continue;
auto& x=q6[a];auto& y=q6[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto z1=(x.qd|y.qd)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qc) zT[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qS=pre;x.qd=z1;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q6[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q6[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qV(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qw()>=stop)return;
double begin=qw();
int tries=0;
static int ban[qv][qv];
static int qz=0;
double denom=1./max(1,Q+qa.qf.qq);
double out[qv]={},in[qv]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qq*denom-z.zu*rho;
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
int z2=0; for(int i=0;i<n;i++)z2+=Hi[i]-Lo[i];
bool narrow=z2<n*100;
double qm=heat/n;
int Qi[qv]={},Zc=0;
qE qF=ans;
double qS=qa.za();
static float qs[qv][qv];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qv][qv];
vector<pair<int,int>> touched;
auto zB=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qF[k-1],v=qF[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qs[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zV=0,q4=6;
zK QD(ans);
double QB=0;
while(qw()<stop){
double rent=0;
if(QW>1){
qS=QD.value.za()-QB;
rent=(QW-1)*zo*clamp(6.2*(stop-qw())/(stop-begin)-.54,0.,1.);
}
zK r=QD;
double zZ=QB,Qa=0;
qE branch;
double zR=-1e90;
double zx=qa.za();
++tries;++qz;
int op=0;
double ticket=z7()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zr(q4);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qm*(.3+z7())*(1.25-.82*(qw()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zr(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zL[list[zr(min(7,int(list.size())))]];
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
r.z8=qk+qk/800;
r.qy=3;
if(QW>1||(!narrow&&zr(8))){
struct Q9{
zK r;
int Qk;
double qy;
};
struct Pick{
zM m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Q9> qR,QC;
qR.reserve(10);QC.reserve(10);
qR.push_back({QD,cut,QB});
double QV=.81+.14*z7();
int Qj=4+zr(4);
static int Qb[qv][qv];
for(int z=0;z<min(Qv,17)&&qw()<stop;z++){
Pick top[10];int num=0;
double qn=qS-.24/n;
for(int j=0;j<int(qR.size());j++){
auto& qD=qR[j];auto& p=qD.r;
int k=qD.Qk;
Qb[p.at(k-1)][p.at(k)]=qz;
double zd=p.value.za()-qD.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qz)return;
zh Qf=mode==0?0:zP(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qj+Qf>qk)return;
double q=zd+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qf*zo;
double val=q+QV*loss(u,v)-rent*(p.value.qj+Qf-QD.value.qj);
if(val+.3*zs<=qn)return;
val+=.3*zs*z7();
if(val<=qn)return;
int zL=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zL=r;break;}
if(zL<num&&val<=top[zL].qK)return;
zM mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qj+Qf,p.value.qf+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qD.qy+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zL==num)num=min(num+1,Qj);
while(zL&&top[zL-1].qK<val){top[zL]=top[zL-1];zL--;}
top[zL]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qK;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qv> F,G;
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
add(p.zL[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qG[k]]){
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
for(int u:outE[p.qG[k-1]]){
int i=p.zL[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qG[k]]){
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
if(zn)enumerate(integral_constant<int,0>{});
else if(qi)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qR[p.who].r,p.qd,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qK=p.v.za()-p.tax-rent*(p.v.qj-QD.value.qj);
if(qK>max(zR,qS-.16/n)){zR=qK;branch=row.qG;Qa=p.tax;}
}
if(qa.za()>zx+1e-12)break;
qR.swap(QC);
}
}else
for(int t=0;t<Qv&&qw()<stop;t++){
zM ql{};
Sol qX;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zM QT{};
double bias=.019/n;
auto qN=[&](zM m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qz||ban[y][q]==qz)return;
double zy=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zy+=qs[z][x]-qs[y][u];
else zy+=qs[z][r.qG[b]]+qs[r.qG[c-1]][x]-qs[y][r.qG[b]]-qs[r.qG[c-1]][u];
zD X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zh dc=zP(X,Y+Z)+zP(Y,Z);
zh qj=r.value.qj+dc;
if(qj>r.z8)return;
double qq=zy-zo*(dc+3*(max(0LL,qj-qk)-max(0LL,r.value.qj-qk)));
if(qq<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qz)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qG[b]]==qz||ban[r.qG[c-1]][x]==qz)return;
check(z,r.qG[b],a+d-c);check(r.qG[c-1],x,a+d-b);
}
double qe=qq+min(floorGap,weak)*credit+zs*z7();
Sol v;
if(qe+bias<high||qe<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qe>zc){
third=qu;qu=zc;zc=qe;QT=m;ins=v;send=carry;
}else if(qe>qu){third=qu;qu=qe;}
else third=qe;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zc)return;
Qi[i]=Zc;zc=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qN({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qG[a-k]]<b-k)break;
qN({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qG[a+k]]>a)continue;
qN({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qG[b-k-1]]<b-1)continue;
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
double merit=zc+min(bias,.23*(zc-qu+(close?0:zc-third)));
if(merit>high){
high=merit;ql=QT;qX=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Zc;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zL[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zL[v]+1);if(!--cnt)break;}}
if(!ql.end)break;
for(int k:{ql.Q0,ql.Q5,ql.QK,ql.end})ban[r.at(k-1)][r.at(k)]=qz;
auto [a,b,c,d]=ql;
auto qy=[&](int k){return qr[r.at(k-1)][r.at(k)];};
zZ-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(ql,qX);
zZ+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.za()>zx+1e-12){break;}
if(t>=1&&r.value.qj<=qk&&r.value.za()-zZ>zR&&r.value.za()-zZ>qS-.175/n){
zR=r.value.za()-zZ;Qa=zZ;branch=r.qG;
}
if(r.value.za()<zx-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zE(ans,r.qG,zr(2),stop);
bool win=qa.za()>zx+1e-12;
if(win){zV=0;q4=max(6,q4-2);}
else if(++zV%84==0)q4=min(19,q4+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zR>qS?2:.28);
if(win||zV>=340){
if(zV>=340||touched.size()>30)reset();
zV=0;qF=ans;QD=zK(ans);QB=zB(ans);qS=qa.za()-QB;
}else if(zR+Qa>zx-.86/n&&zR>qS+drift*log(z7())){
qF=move(branch);qS=zR;QB=Qa;QD=zK(qF);
}
if(zV&&zV%21==0){
for(int z=0;z<1+q4/7;z++){
int k=1;double ql=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>ql){ql=s;k=j;}
}
bump(k);
}
QB=zB(qF);qS=QD.value.za()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zz-.015;
double qg=min(hard,max(qw()+.75,zz*.35));
if(!qi) QA(min(hard*.2,qw()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qg=hard-.02;
if(range>=n*95&&(qi||zn))qg=min(qg,qw()+.61);
if(qa.qj>qk) rescue(hard);
if(qa.qj>qk||qw()>=qg)return;
QQ();
if(qi){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qg*.28));
if(zn){
for(int t=0;t<3&&!Qm&&qw()<qg*.30;++t){
int denom=max(1,Q+qa.qf.qq);
qP(matching(denom,0.,0.,min(qg*.30,qw()+.29)));
if(Q+qa.qf.qq==denom)break;
}
}
}
if(Qm)return;
zK Zb(ans);
Zb.zX(min(qg,qw()+.14),16);
if(zn&&qi) zI(min(qg,qw()+.65));
int z2=0;
for(int u=0;u<n;++u) z2+=Hi[u]-Lo[u];
bool zR=!qi&&z2<75*n;
qE Qh=q5;
if(!qi&&z4.qj<qk-qk/200){
for(int q3=0;q3<4&&qw()<qg*.13;++q3){
qE qc=bundles(q3<2?q5:ans,.02+q3*.019,q3%2);
if(eval(qc).qj>qk)continue;
zK zv(qc);
qP(qc);
zv.zX(min(qg,qw()+.023),5);
zE(ans,zv.qG,q3%2,min(qg,qw()+.012));
}
}
double QX=qa.za();
int zV=0;
for(int qo=0;qw()<qg;++qo){
if(qa.za()>QX+1e-8){QX=qa.za();zV=0;}
else ++zV;
if(zV>=5&&qw()>.94&&(n<=68||z2<=9*n))break;
bool qW=!zn&&z4.qj>=qk-qk/200;
if(zR&&!qW&&qw()<qg){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qE zv=Qo(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qg,qw()+.50),true);
if(eval(zv).qj<=qk){
zK tune(zv);
tune.zX(min(qg,qw()+.03),5);
}
}
if(!qi&&qw()<qg){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qg,qw()+(qW?.25:.12)));
}
if(qW&&!qi&&qw()<qg){
int qB=qo%3==0?14:qo%3==1?21:10;
int qp=min(520,106000/n);
Qo(qo%3==0?q5:ans,qB,qp,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qg,qw()+.49),true);
}
if(qo&&!qi){
double qb=min(qg,qw()+.035);
for(int k=0;k<3&&qw()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zn&&qi&&qo) zI(min(qg,qw()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qW||qi||qo>4)){
qE qu=(!qW&&!qi)?
bundles(q5,.1,zr(2)):qV(q5,zr(2),.6+z7()*2.);
Sol v=eval(qu);
if(v.qj<=qk){
qP(qu);
qc=move(qu);
} else if(qW) qc=q5;
}
if(qo&&qi&&qo%3==1){
qE qu=matching(max(1,Q+qa.qf.qq),zn?0.:5.,.02*z7(),min(qg,qw()+.12));
if(eval(qu).qj<=qk){
qP(qu);
qc=move(qu);
}
}
zK work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qi) slice*=.45;
if(zR&&!qW) slice*=.68;
double reserve=qi?0.:.10;
Za(work,min(qg-reserve,qw()+slice),qo);
if(!qi&&qw()<qg){
double qb=min(qg,qw()+.050);
zE(ans,work.qG,qo&1,qb);
zE(ans,Qh,!(qo&1),qb);
zE(ans,old,qo&1,qb);
Qh=work.qG;
}
if(qw()>=qg-reserve-.001&&reserve>0){
bandSearch(ans,4,qg);
break;
}
zK polish(ans);
polish.zX(min(qg,qw()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qj<=qk)Zf(zz-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
