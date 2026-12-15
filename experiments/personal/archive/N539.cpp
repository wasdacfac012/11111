#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zd = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qB = 501;
constexpr zd INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zN = 4.30;
double qx(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zk(int count){ return (uint64_t(rng())*count)>>32; }
double z5(){ return (rng()+0.5)/4294967296.; }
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
zd qV(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zd value=0;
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
int qq=0,zy=0;
Link operator+(Link b) const{ return{qq+b.qq,zy+b.zy}; }
Link operator-(Link b) const{ return{qq-b.qq,zy-b.zy}; }
};
struct zw{
zd zG=0,z1=0;
zw operator+(zw b) const{ return{zG+b.zG,z1+b.z1}; }
zw operator-(zw b) const{ return{zG-b.zG,z1-b.z1}; }
};
zd zR(zw a,zw b){ return b.zG*a.z1-a.zG*b.z1; }
int n,Q,Lo[qB],Hi[qB];
zd qj,zi;
double zo;
zw zt[qB];
Link zr[qB][qB];
qE pre[qB],z4[qB],topo;
bitset<qB> q5[qB],succs[qB];
bool qi=true,zn=true;
struct Sol{
zd qh=INF;
Link qe;
double q2() const{
return log(max(1e-100,double(Q+qe.qq))) - qh*zo - qe.zy*rho;
}
bool beats(const Sol& qw) const{
if(qh==INF)return false;
if(qh>qj||qw.qh>qj)return qh<qw.qh;
return q2()>qw.q2()+1e-13;
}
};
Sol qa,z7;
qE ans,q8;
bool readProblem(){
n=zs.qV();
if(n<1||n>=qB)return false;
zd Q4=zs.qV();
qj=zs.qV();
zo=1./qj;
for(int i=0;i<n;++i){
Q+=zs.qV(true);
zt[i]={zs.qV(),zs.qV()};
zi+=Q4*zt[i].z1+zs.qV()*zt[i].zG;
if(zR(zt[i],zt[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].qq=zs.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zr[i][j].zy=zs.qV(true);
int m=zs.qV();
qi=(m==0);
while (m--){
int u=zs.qV()-1,v=zs.qV()-1;
z4[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qS(n);
for(int u=0;u<n;++u){
Lo[u]=zs.qV()-1;
Hi[u]=zs.qV()-1;
qi &= Lo[u]==0&&Hi[u]==n-1;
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
Sol eval(const qE& qb){
if(int(qb.size())!=n)return{};
Sol value{zi,{}};
zd context=0;
bitset<qB> Qh;
int qU=n;
for(int k=0;k<n;++k){
int u=qb[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qh+=context*zt[u].z1;
context+=zt[u].zG;
value.qe=value.qe+zr[qU][u];
qU=u;
}
return value;
}
void qP(const qE& qb){
Sol v=eval(qb);
if(v.qh<z7.qh){
z7=v;
q8=qb;
}
if(v.beats(qa)){
qa=v;
ans=qb;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qJ(n),qy(n),q7(all+1);
vector<zd> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qy[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q7[qC]=q7[qC&(qC-1)]+zt[__builtin_ctz(qC)].zG;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qy[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q7[qC]*zt[u].z1);
}
}
qE zE;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qy[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qd=qC|(1<<u);
if(!(qJ[u]&~qC)&&tail[qC]==tail[qd]+q7[qC]*zt[u].z1){
zE.push_back(u);
qC=qd;
break;
}
}
}
qP(zE);
if(n>11)return false;
zE.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int zF,Sol cur,int qT)->void{
if((++calls&4095)==0&&qx()>zN*.55) done=false;
if(!done)return;
if(zF==all){
if(cur.beats(qa)) qP(zE);
return;
}
for(int s=qy[zE.size()]&~zF;s;s&=s-1){
int u=__builtin_ctz(s),qd=zF|(1<<u);
zd qh=cur.qh+q7[zF]*zt[u].z1;
if(qJ[u]&~zF||qh+tail[qd]>qj)continue;
zE.push_back(u);
visit(visit,qd,{qh,cur.qe+zr[qT][u]},u);
zE.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qX(const qE& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QE(n),qS(n),z9(n);
for(int k=0;k<n;++k){
int u=hint[k];
z9[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qS[u]=(qg?z4[u]:pre[u]).size();
}
for(int i=0,zq=0;i<n;++i){
zq+=QE[i];
QE[i]=i+1-zq;
}
qE result;
int qU=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qS[u]||rel[u]>i||Qc[u]>bound)continue;
Link zU=qg?zr[u][qU]:zr[qU][u];
double bid=-double(z9[u])/n;
if(focus>0)
bid+=focus*(n*(zU.qq/qm-rho*zU.zy)+.04*z5());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qS[pick]=-1;
for(int v:(qg?pre[pick]:z4[pick])) --qS[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
qU=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qv(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qg?pre[u]:z4[u])) if(Qb[v]!=qA){
Qb[v]=qA;
if(qv[v]<0||self(self,qv[v],qA)){
qv[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qv;
}
qE contract(qE qv,bool qg,bool& unique){
vector<zw> size(zt,zt+n);
vector<qE> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qE qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zd zB=u<0?0:zR(size[u],size[v]);
if(u<0||(qg?zB>0:zB<0)){
u=v;
tie=false;
} else if(!zB) tie=true;
}
if(tie) unique=false;
auto& dest=qv[u]<0?qW:q9[qv[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qv[u]>=0) size[qv[u]]=size[qv[u]]+size[u];
for(int& p:qv) if(p==u) p=qv[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qp(const qE& a,const qE& b,double zm,int Qt){
if(a.empty()||b.empty()||qx()>=zm)return;
const qE* zf[2]={&a,&b};
int QR[qB],where[qB],qJ[qB]={};
int count[2]={int(a.size()),int(b.size())};
zd zG[2][qB]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zf[s])[j];
QR[u]=s;
where[u]=j;
zG[s][j+1]=zG[s][j]+zt[u].zG;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zq=(count[0]+1)*stride;
struct Step{ zd qI; int u,to; };
struct Cell{
zd low=INF;
Step move[2];
int qS=0;
};
vector<Cell> grid(zq);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zu=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zf[s])[index],to=at+(s?1:stride);
if(zu<Lo[u]||zu>Hi[u]||qJ[u]>zu-index||grid[to].low==INF)continue;
zd qp=zt[u].z1*(zG[0][i]+zG[1][j])+grid[to].low;
state.low=min(state.low,qp);
state.move[state.qS++]={qp,u,to};
}
for(int k=0;k<state.qS;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zd Qu=qj-zi-grid[0].low;
qE qb;
for(int at=0;at!=zq-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qb.push_back(move.u);
at=move.to;
}
qP(qb);
if(Qu<0)return;
vector<array<double,2>> value(zq);
double zL=1,low=1,high=0;
for(int it=0;it<Qt&&qx()<zm;++it){
double qm=max(1,Q+qa.qe.qq);
auto zU=[&](int u,int v){ return zr[u][v].qq/qm-zr[u][v].zy*rho; };
for(int at=zq-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qS;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qS ? -1e100:0.;
for(int h=0;h<zb.qS;++h)
future=max(future,zU(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zL*x.qI*zo;
}
}
int qU=n;
zd qM=Qu;
qb.clear();
bool constrained=false;
for(int at=0;at!=zq-1;){
auto& cell=grid[at];
int k=0;
if(cell.qS==2){
k=value[at][1]+zU(qU,cell.move[1].u)>value[at][0]+zU(qU,cell.move[0].u);
if(cell.move[k].qI>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qI;
qU=x.u;
qb.push_back(qU);
at=x.to;
}
qP(qb);
if(constrained) low=zL;
else if(zL>1) high=zL;
else if(Q+qa.qe.qq==qm)break;
else continue;
zL=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zp,const qE& qd){
int a[3][qB],l[3]={},id[qB],at[qB],need[qB][3]={};
zd sum[3][qB]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zp[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zt[u].zG;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z1=1;
for(int pass=0;pass<9&&qx()<zN*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zN*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zd t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zr[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qm-e.zy*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zt[u].zG)*zt[u].z1*zo*z1;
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
if(r.qh>qj){z1*=10;continue;}
if(z1>1)return false;
if(qm==Q+r.qe.qq)return true;
qm=max(1,Q+r.qe.qq);
}
return false;
}
double qK[2][qB],QW=1;
bool pr;
template<class F>void QA(F c,double Qw,int Qt,double qU){
double QY[2][qB]={};
for(int h=0;h<Qt&&qx()<qU;h++){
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
void braid(qE zp,const qE& qd,int qr,double z1,double qc,bool rev,double Q2){
int m=zp.size();
if(m<2||m>96||qx()>=qc)return;
int nx[qB],id[qB],Qc[qB],Qn[qB],Qs[qB]={};
qE zf[96];
zw suf[qB];
for(int i=0;i<m;i++){
auto& l=zf[i];
for(int u=zp[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int qU=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=qU;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zw a=zt[u];if(rev)swap(a.z1,a.zG);
suf[u]=suf[qU]+a;Qs[u]=Qs[qU]+1;qU=u;
}
}
static zd D[qB][qB],qI[qB][qB];
static double link[qB][qB];
double qm=max(1,Q+max(qa.qe.qq,60000*(n-1)));
zd ze=zi;
for(int i=0;i<m;i++)for(int u:zf[i]){
ze+=(suf[u].zG-suf[nx[u]].zG)*suf[nx[u]].z1;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q5[x])[y]||Qn[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zG-suf[nx[x]].zG)*suf[y].z1;
};
zd x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
ze+=D[zf[i][0]][zf[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zr[v][u]:zr[u][v];
link[u][v]=e.qq/qm-e.zy*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q5[j][i]:q5[i][j])||Qn[i]+1>Qc[j]||Qn[j]>Qc[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qB][qB],Z[qB][qB],P[qB][qB];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zo*n*z1;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q5[p])[q]||Qn[p]+1>Qc[q]||Qn[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,qU;zd qp;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qr*n);
State first{};first.alt=nil;first.top={0,-1,n,ze};
for(int i=0;i<m;i++)first.Qy[i]=zf[i][0];
vector<State> qu(1,first),qO;
int size=1;while(size<2*m*qr)size*=2;
vector<int> qA(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qr);
uint64_t QN[qB],zz=67438199;
for(int i=0;i<n;i++){zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;QN[i]=zz;}
double Zd=z1*zo;
double bias[qB];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qx()>qc)return;
buf.clear();
for(int s=0;s<int(qu.size());s++){
const auto& p=qu[s];auto a=p.Qy;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qf!=-1||Qc[a[i]]<k){Qf=-2;break;}
Qf=i;
}
if(Qf==-2)continue;
for(int i=Qf<0?0:Qf;i<(Qf<0?m:Qf+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z4[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zd c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qp+c<=qj?p.top.val+link[p.top.qU][u]:-1e90;
double y=p.alt.qp+c<=qj?p.alt.val+link[p.alt.qU][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qT,u,q.qp+c};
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
if(int(buf.size())>qr){
nth_element(buf.begin(),buf.begin()+qr,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qr);
}
qO.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=qO[j];
t=qu[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->qU});e->qT=hist.size()-1;
}
}
qu.swap(qO);
}
for(auto e:{qu[0].top,qu[0].alt})if(e.val>-1e80){
qE qb;
for(int k=e.qT;k>=0;k=hist[k].qT)qb.push_back(hist[k].u);
if(!rev)reverse(qb.begin(),qb.end());
qP(qb);
}
}
bool QH(){
qE ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qX(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qh<=qj;
if(smallProblem())return true;
qE qv=cover();
qE qd(n,-1),zp;
for(int u=0;u<n;++u){
if(qv[u]<0) zp.push_back(u);
else qd[qv[u]]=u;
}
if(zp.size()==1)return qa.qh<=qj;
if(zp.size()==3&&weave(zp,qd))return true;
int z6=0;
for(int u=0;u<n;u++)z6+=Hi[u]-Lo[u];
if(zp.size()>=4&&int(zp.size())<=min(96,max(24,n/6))&&z6>60*n){
int m=zp.size();
int qr=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qx()<1.6;z++){
braid(zp,qd,z?qr:qr/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zp.size()==2){
qE zf[2];
for(int s=0;s<2;++s)
for(int u=zp[s];u>=0;u=qd[u]) zf[s].push_back(u);
Qp(zf[0],zf[1],min(zN*.65,qx()+.25),22);
}
if(zn)return false;
qE z9(n);
for(int k=0;k<n;++k) z9[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zN*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qv;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z4[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z9[p]<z9[old]:z9[p]>z9[old])) old=p;
}
}
bool unique=false;
qE qb=contract(forest,back,unique);
for(int i=0;i<n;++i) z9[qb[i]]=i;
Sol v=eval(qb);
qP(qb);
if(v.qh==qj&&unique)return true;
if(v.qh>qj){
qP(qX(qb,back,0));
qP(qX(qb,!back,0));
}
if(qa.qh<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zR(zt[x],zt[y])>0;});
qP(qX(ql,false,0));
qP(qX(ql,true,0));
return false;
}
bool Qm=false;
qE matching(double qm,double z1,double noise,double qc,const vector<qE>& pieces={}){
const bool q4=!pieces.empty();
int m=q4?int(pieces.size()):n+1;
auto expand=[&](const qE& qd){
qE qb;
qb.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q4) qb.push_back(u);
else qb.insert(qb.end(),pieces[u].begin(),pieces[u].end());
}
return qb;
};
vector<double> costs(m*m);
auto qp=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qp(u,v)=1e10;continue;}
if(q4){
Link e=zr[pieces[u].back()][pieces[v].front()];
qp(u,v)=rho*e.zy-e.qq/qm;
continue;
}
double w=rho*zr[u][v].zy-zr[u][v].qq/qm;
if(u<n&&v<n){
if(q5[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z1*max(0LL,-zR(zt[u],zt[v]))*zo;
}
qp(u,v)=w+noise*z5()/n;
}
vector<int> zW(m,-1),qd(m,-1),qT(m);
vector<double> zj(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zx=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zJ=-1;
double QJ=0;
while (u!=-1){
double ze=u==QG?0:QJ-qp(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=ze+qp(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qT[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zW[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zx+1e-12)return false;
QJ=qF[v];
done[v]=1;
zJ=v;
u=zW[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qF[j]-QJ;
while (zJ>=0){
u=qT[zJ];
zW[zJ]=u;
swap(qd[u],zJ);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qc)return{};
if(!augment(row))return{};
}
if(zn&&z1==0&&noise==0&&qm==Q+qa.qe.qq){
double internal=0;
if(q4) for(auto& qb:pieces) for(int i=1;i<int(qb.size());++i){
Link e=zr[qb[i-1]][qb[i]];
internal+=rho*e.zy-e.qq/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qv)->void{
if(qx()>=qc||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qp(i,qd[i]);
double Q1=log(qm)-1.+Q/qm-sum-z7.qh*zo;
if(Q1<=qa.q2()+1e-12)return;
vector<int> cycle;
bitset<qB> Qh;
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
qP(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zW;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qx()>=qc||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zW[v]=-1;
forbidden[u*m+v]=1;
double zx=qp(u,v)-zj[v]+Q1-qa.q2();
if(augment(u,zx)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zW=oldOwner;
zj=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q4&&leafBound<=qa.q2()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z8(m,-1);
int zl=0;
for(int i=0;i<m;++i) if(z8[i]<0){
for(int j=i;z8[j]<0;j=qd[j]) z8[j]=zl;
++zl;
}
priority_queue<Join> Q3;
auto qR=[&](int u,int v){
if(z8[u]==z8[v])return;
int x=qd[u],y=qd[v];
Q3.push({qp(u,y)+qp(v,x)-qp(u,x)-qp(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qR(u,v);
while (zl>1){
if(qx()>=qc||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z8[u]==z8[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z8[v];
for(int& id:z8) if(id==old) id=z8[u];
swap(qd[u],qd[v]);
--zl;
for(int i=0;i<m;++i){ qR(u,i);qR(v,i); }
}
return expand(qd);
}
void zO(double qc){
if(n<12)return;
vector<double> z9(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qc;++iter){
double qm=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zk(min(n,120)));
int center=zk(n),pivot=ans[center];
auto zU=[&](int u,int v){return n*(zr[u][v].qq/qm-rho*zr[u][v].zy);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z5();
switch (iter%4){
case 0: z+=3.*zU(u,v);break;
case 1: z-=2.*max({zU(u,pivot),zU(pivot,u),zU(v,pivot),zU(pivot,v)});break;
case 2: z+=zU(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z9[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z9[a]<z9[b];});
bitset<qB> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qP(matching(qm,0.,0.,min(qc,qx()+.014),QO));
}
}
struct Node{
zd zG,zZ;
int begin,end;
};
struct Edge{
int u,to;
zd qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qh<=qj&&upperLog<=qa.q2()+1e-11;
}
void zh(vector<Node>& q0,vector<Edge>& qe,double qc,bool qN=false,bool full=false){
auto QL=[&](const qE& zE,zd=INF){
if(qN) qP(qE(zE.rbegin(),zE.rend()));
else qP(zE);
};
int end=q0.size()-1;
q0[end].zZ=0;
for(int i=end-1;i>=0;--i){
Node& qG=q0[i];
int qP=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qe[j];
if(q0[x.to].zZ==INF)continue;
x.qI+=q0[x.to].zZ;
qG.zZ=min(qG.zZ,x.qI);
qe[qP++]=x;
}
qG.end=qP;
for(int j=qG.begin;j<qG.end;++j) qe[j].qI-=qG.zZ;
}
if(q0[0].zZ>=INF)return;
const zd Qj=qj-zi-q0[0].zZ;
qE qb;
qb.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qI) ++e;
qb.push_back(qe[e].u);
i=qe[e].to;
}
QL(qb,qj-Qj);
if(Qj<0)return;
vector<zd> QF(q0.size(),INF);
QF[0]=0;
int zF=0;
for(int i=0;i<end;++i){
auto& qG=q0[i];
int begin=qG.begin;
qG.begin=zF;
if(QF[i]<=Qj) for(int j=begin;j<qG.end;++j){
Edge x=qe[j];
zd qp=QF[i]+x.qI;
if(qp>Qj)continue;
QF[x.to]=min(QF[x.to],qp);
qe[zF++]=x;
}
qG.end=zF;
}
qe.resize(zF);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zd lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qq);
auto zI=[&](int u,int v){
if(qN) swap(u,v);
return zr[u][v].qq/qm-rho*zr[u][v].zy;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qx()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qx()>=qc)return;
const auto& qG=q0[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zI(x.u,qe[p].u));
x.value=qk-lambda*zo*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zd zT=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qG=q0[i];
int Ql=qG.begin;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zI(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zT+=x.qI;
qq+=zI(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zd left=Qj;
qb.clear();
int qU=n;
for(int i=0;i!=end;){
const Node& qG=q0[i];
int Ql=-1;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zI(qU,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qb.push_back(x.u);
left-=x.qI;
qU=x.u;
i=x.to;
}
QL(qb,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qq
+zo*(double(Qj)-qj-lambda*zT+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zT<=Qj&&(lambda==1||zT==Qj) &&
qm!=max(1,Q+qa.qe.qq)&&pass<4){
qm=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zT>Qj){
lo=lambda; lowGain=qq; lowCost=zT;
} else{
hi=lambda; highGain=qq; highCost=zT;
if(lambda==1||zT==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qx()>=qc||Qj==0||qm<=1)return;
const double q1=log(qm)-1.+Q/qm-(qj-Qj)*zo;
double zJ=qa.q2()-q1;
struct Label{ double zI; zd money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qb.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qT,zd cash,double qL)->void{
if((++calls&2047)==0&&(qx()>=qc||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qL>zJ+1e-12){
QL(qb);
zJ=qa.q2()-q1;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=q0[qG].begin;p<q0[qG].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zI(qT,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zo<=zJ+1e-12)continue;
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
zd rest=cash-x.qI;
double zK=qL+zI(qT,x.u)-x.qI*zo;
bool dominated=false;
int *link=&first[p],Qh=0;
while (*link>=0&&Qh++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zI>=zK){dominated=true;break;}
if(z.money<=rest&&z.zI<=zK) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zK,rest,first[p]});
first[p]=int(labels.size())-1;
qb.push_back(x.u);
go(go,x.to,x.u,rest,zK);
qb.pop_back();
}
};
explore(explore,0,n,Qj,0.);
}
void QB(double qc){
using Set=bitset<qB>;
if(qi&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qr=0;
for(int u=0;u<n;++u) qr+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qr);
}
if(peak>32&&n>20){
qE qv=cover();
if(count(qv.begin(),qv.end(),-1)>4)return;
}
struct Prefix{ Set zF; uint64_t key; };
uint64_t hashes[qB];
uint64_t zz=913187;
for(int u=0;u<n;++u){
zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;
hashes[u]=zz;
}
vector<Prefix> qu(1),qO;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int ze=0;
for(int k=0;k<n;++k){
qE qM;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
qO.clear();
int QS=q0.size();
for(const auto& p:qu){
if((ze&255)==0&&(qx()>qc||qe.size()>680000||q0.size()>240000))return;
q0[ze].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.zF[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.zF[u]||(q5[u]&~p.zF).any())continue;
if(++branches>30)return;
Set add=p.zF;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&qO[table[h]].zF!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(qO.size()>=25000)return;
qA[h]=k;
table[h]=int(qO.size());
qO.push_back({add,key});
q0.push_back({q0[ze].zG+zt[u].zG,INF,0,0});
}
qe.push_back({u,QS+table[h],q0[ze].zG*zt[u].z1,0});
}
q0[ze].end=int(qe.size());
++ze;
}
if(qO.empty())return;
qu.swap(qO);
}
if(qx()<qc&&qu.size()==1) zh(q0,qe,qc,false,true);
}
struct zS{
int Q0,Q5,QK,end;
};
struct zQ{
qE qH;
int zu[qB];
zw zg[qB];
Sol value;
double qz=0;
zd Qj;
explicit zQ(qE zE):qH(move(zE)),value(eval(qH)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zu[u]=k;
zg[k+1]=zg[k]+zt[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q7(zS m) const{
if(qi)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z4[u]) if(zu[v]>=b&&zu[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zu[v]>=b&&zu[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qH[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qH[k]])return false;
}
return true;
}
double test(zS m,double qn,Sol& qZ,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qi&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zd zM=0;
if(!zn){
zw left=zg[b]-zg[a],middle=zg[c]-zg[b],right=zg[d]-zg[c];
zM=zR(left,middle+right)+zR(middle,right);
}
zd qh=value.qh+zM;
if(qh>Qj)return qn;
int Qy=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zB=zr[Qy][u]+zr[y][tail]-zr[Qy][x]-zr[v][tail];
if(b==c) zB=zB+zr[v][x]-zr[y][u];
else{
int f=qH[b],l=qH[c-1];
zB=zB+zr[v][f]+zr[l][x]-zr[y][f]-zr[l][u];
}
double charge=zM*zo+rho*zB.zy;
if(qh>qj||value.qh>qj)
charge+=qz*zo*(max(0LL,qh-qj)-max(0LL,value.qh-qj));
int ze=Q+value.qe.qq;
double gainChange=0;
if(zB.qq){
if(ze>0&&ze+zB.qq>0){
double r=double(zB.qq)/ze;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zB.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q7(m)))return qn;
qZ={qh,value.qe+zB};
return deltaScore;
}
void apply(zS m,Sol qZ){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qZ;
if(value.beats(qa)||value.qh<z7.qh) qP(qH);
}
void z0(double qc,int sweeps){
Qj=max(qj,value.qh);
qz=value.qh>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zk(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qc)return;
double qn=1e-13;
Sol qZ;
zS qk{};
auto consider=[&](zS m){
Sol zK;
double d=test(m,qn,zK);
if(d>qn){
qn=d;
qk=m;
qZ=zK;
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
apply(qk,qZ);
Qj=max(qj,value.qh);
}
}
}
}
};
vector<int> outE[qB],inE[qB];
void QQ(){
int z6=0;for(int i=0;i<n;i++)z6+=Hi[i]-Lo[i];
pr=z6>=70*n&&n>50&&qx()<1.14;
if(pr&&!zn&&qj>=z7.qh&&qj-z7.qh<=qj/82)
QW=clamp(.047*qj/(qj-z7.qh+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qh<=qj)qm=max(qm*.8,double(Q+qa.qe.qq));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zR(zt[i],zt[j])>0;});
int loc[qB];
zw cum[qB];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zt[s[i]];}
static float ql[qB][qB];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zr[i][j].zy-zr[i][j].qq/qm;
if(!zn){
zw p=zt[i]+zt[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zR(zt[s[k]],p)>0) l=k+1;
else h=k;
}
zd d=zR(zt[s[a]],cum[l]-cum[a+1])+zR(cum[b]-cum[l],zt[s[b]]);
if(loc[i]>loc[j])d+=zR(zt[j],zt[i]);
z+=d*zo*.95*QW;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qx()+.062);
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
zS propose(const zQ& qb){
int i=zk(n),j=0;
unsigned kind=zk(16);
if(kind<8){
int u=qb.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z9=min(zk(wanted.size()),zk(wanted.size()));
j=qb.zu[wanted[z9]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zk(kind>=6?min(33,n):7);
if(zk(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zk(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zk(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z6=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zk(min(z6/2,8));
int right=zk(2)?left:1+zk(min(z6-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zk(min(z6-1,12));
int k=zk(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zQ& r,double temp){
int i=zk(n);
int len=1;
if(zk(3)) len+=zk(min(n-i,zk(3)?4:14));
int e=i+len;
const qE& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zu[p]<i) lo=max(lo,r.zu[p]+1);
for(int s:z4[u]) if(r.zu[s]>=e) hi=min(hi,r.zu[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qq);
auto zU=[&](int a,int b){
return zr[a][b].qq*slope-zr[a][b].zy*rho;
};
auto insert=[&](int a,int b){
return zU(a,x)+zU(y,b)-zU(a,b);
};
zw load=r.zg[e]-r.zg[i];
double za[qB];
zd spare=r.Qj-r.value.qh;
za[i]=insert(r.at(i-1),r.at(e));
double qk=za[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zd qp=zR(r.zg[i]-r.zg[j],load);
za[j]=qp<=spare?insert(r.at(j-1),u)-qp*zo:-1e80;
qk=max(qk,za[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zd qp=zR(load,r.zg[j+len]-r.zg[e]);
za[j]=qp<=spare?insert(u,r.at(j+len))-qp*zo:-1e80;
qk=max(qk,za[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(za[j]+9*temp>qk) sum+=exp((za[j]-qk)/temp);
za[j]=sum;
}
int j=lower_bound(za+lo,za+hi+1,z5()*sum)-za;
if(j==i||j>hi)return;
zS m=j<i?zS{j,i,i,e}:zS{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zH(qE a,qE b,bool qg,double qc){
if(a==b||qx()>=qc)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qB],ib[qB];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qu(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qB]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qc)return;
int q1=q0.size();
qd.clear();
for(auto Q6:qu){
int x=Q6.x,y=Q6.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zu=qg?n-1-k:k;
if(zu<Lo[u]||zu>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zw q6=zt[u];
if(qg) swap(q6.zG,q6.z1);
if(index[i]<q1){
index[i]=int(q0.size());
q0.push_back({q0[at].zG+q6.zG,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zG*q6.z1,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qd.empty())return;
qu.swap(qd);
}
zh(q0,qe,qc,qg);
}
void bridge(zQ& r,double temp){
int k=zk(n),u=r.qH[k];
bool qg=zk(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zk(adj.size()),zk(adj.size()))],j=r.zu[v];
if(qg) swap(k,j);
if(j==k+1)return;
zS qk{};
Sol pick;
double zN=temp*log(z5());
auto qR=[&](zS m){
Sol val;
double d=r.test(m,zN,val);
if(d>zN){zN=d;qk=m;pick=val;}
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
void Za(zQ& qW,double qc,int qo){
double begin=qx();
if(qc<=begin)return;
bool qY=!zn&&z7.qh>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zn&&qi) heat*=.48;
if(!zn&&qi&&!qo) heat=.094/n;
if(!qY&&!zn&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qW.qH;
qW.Qj=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qx()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zn?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qi&&!qY){
qE qa=ans;
zH(qa,qW.qH,qo&1,min(qc,qx()+.006));
zH(checkpoint,qW.qH,!(qo&1),min(qc,qx()+.006));
checkpoint=qW.qH;
nextJoin+=.16;
}
qW.qz=5+200*t*t*t;
if(t>.83&&qW.value.qh>qj) qW=zQ(ans);
if(t>.83) qW.Qj=qj;
if(!qY&&!zn){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qi?10:52;
for(int k=0;k<moves;++k) QU(qW,temp*.92);
}
for(int q6=0,zq=qY||zn?1024:448;q6<zq;++q6){
zS move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zx=temp*log(z5());
if(qW.test(move,zx,qZ)>zx) qW.apply(move,qZ);
}
}
}
qE Qo(qE ref,int qD,int qr,bool qN,double z1,
double bias,double qc,bool zV=false){
using zP=uint64_t;
if(qx()>=qc||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qB],rel[qB],Qc[qB];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qN?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qD,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qN?zr[v][u]:zr[u][v];
return n*(e.qq/qm-rho*e.zy);
};
double row[qB]={},col[qB]={};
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
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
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
struct Ze{int u,zc;};
struct End{double qL;int u,zc;};
struct Group{zP qC;End qk,qw;};
vector<Ze> history;
history.reserve(2*qr*n);
vector<Group> qt,qd;
const End empty{-1e80,n,-1};
qt.push_back({(zP(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qr*(4*qD+8)) size*=2;
vector<int> QZ(size,-1),qA(size,-1);
vector<zP> keys(size);
qd.reserve(qr*(qD+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zX;
int Qd=0;
if(zV){
q0.reserve(n*qr+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qr*4));
list.reserve(qr*(qD+2));
zX.resize(qr*(qD+2)+1);
}
const double Zd=(qN?-1.:1.)*n*z1*zo;
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qc)return{};
int left=k-qD,right=min(n-1,k+qD);
zP need[64]={},zm[64]={},released=0;
zP full=(zP(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zP(1)<<p;
zm[max(0,Qc[u]-k)]|=zP(1)<<p;
for(int a:(qN?z4[u]:pre[u]))
if(loc[a]>=left) need[p]|=zP(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zm[d]|=zm[d-1];
qd.clear();
list.clear();
for(const Group& g:qt){
zP z3=full&~g.qC;
zP qy=z3&released;
if(!(g.qC&1)) qy&=1;
for(int d=0;d<qD&&qy;++d){
zP Qk=z3&zm[d];
if(__builtin_popcountll(Qk)>=d+1){qy&=Qk;break;}
}
if(!qy)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qw.u*(n+1)];
zw crossed;
while (qy){
int p=__builtin_ctzll(z3);
int u=ref[left+p];
zP bit=zP(1)<<p;
z3^=bit;
if(qy&bit){
qy^=bit;
if(!(need[p]&~g.qC)){
double s=g.qk.qL+a[u],t=g.qw.qL+b[u];
double value=max(s,t)-Zd*zR(crossed,zt[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zc:g.qw.zc};
zP zb=(g.qC|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qd[QZ[h]].qC!=zb) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zb;
QZ[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qL>e.qk.qL){e.qw=e.qk;e.qk=end;}
else if(end.qL>e.qw.qL) e.qw=end;
}
if(zV) list.push_back({Qd+int(&g-qt.data()),u,QZ[h]});
}
}
crossed=crossed+zt[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qr){
nth_element(qd.begin(),qd.begin()+qr,qd.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zV){
zP Qe=(zP(1)<<qD)-1;
for(int i=qr;i<int(qd.size());++i) if(qd[i].qC==Qe){
swap(qd[i],qd[qr-1]);
break;
}
}
qd.resize(qr);
}
if(zV){
int q1=q0.size();
q0.resize(q1+qd.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qd.size());++i){
zP key=qd[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zX[QZ[h]]=q1+i;
}
int it=0;
for(int j=Qd;j<q1;++j){
Node& qG=q0[j];
qG.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.zb];
if(to<0)continue;
int u=x.u;
zw q6=zt[u];
if(qN) swap(q6.zG,q6.z1);
q0[to].zG=qG.zG+q6.zG;
qe.push_back({u,to,qG.zG*q6.z1,0});
}
qG.end=qe.size();
}
Qd=q1;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qk);
if(g.qw.qL>-1e75) save(g.qw);
}
qt.swap(qd);
}
qE qb;
for(int i=qt[0].qk.zc;i>=0;i=history[i].zc) qb.push_back(history[i].u);
if(!qN) reverse(qb.begin(),qb.end());
qP(qb);
if(zV&&qx()<qc) zh(q0,qe,qc,qN);
return qb;
}
void bandSearch(qE ze,int w,double qc){
if(qx()>=qc||ze.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qB],qJ[qB];
for(int k=0;k<n;++k) where[ze[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qx()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=ze[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qJ[j-left]=qC;
}
int nextLayer=q0.size();
qd.clear();
unsigned qy=0;
for(int i=max(0,left);i<=right;++i){
int u=ze[i];
if(Lo[u]<=k&&k<=Hi[u]) qy|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zd zG=q0[id].zG;
unsigned q3=(qC&1)?qy&~qC:qy&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qJ[j]&~qC)continue;
int u=ze[left+j],zb=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=q0.size();
q0.push_back({zG+zt[u].zG,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zG*zt[u].z1,0});
}
q0[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(q0,qe,qc);
}
void remix(const qE& qb,double qc,int Qt){
qE zf[2];
int run=1+zk(6),QR=0;
for(int u:qb){
if(!zk(run)) QR^=1;
zf[QR].push_back(u);
}
Qp(zf[0],zf[1],qc,Qt);
}
void rescue(double qc){
for(int k=0;k<90&&qx()<qc&&qa.qh>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z4;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zk(i+1)]);
}
qE qb=contract(cover(back),back,unique);
qP(qb);
if(qa.qh>qj) qP(qX(qb,back,0));
}
for(int it=0;qa.qh>qj&&qx()<qc;++it){
if(!q8.empty()){
zQ work(q8);
work.z0(min(qc,qx()+.08),12);
if(qa.qh>qj) bandSearch(q8,4,qc);
if(qa.qh>qj&&qx()<qc)
Qo(q8,14+it%3*5,160,it%2,1e11,0.,min(qc,qx()+.25),true);
if(qa.qh<=qj)return;
for(int t=0;t<4&&qx()<qc;++t) remix(q8,qc,0);
}
if(qa.qh<=qj)return;
qE qv(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z4[u]:pre[u];
if(!q3.empty()) qv[u]=q3[zk(q3.size())];
}
qE qb=contract(qv,back,unique);
qP(qb);
for(int dir=0;dir<2;++dir){
qE qZ=qX(qb,dir,0);
qP(qZ);
if(qa.qh<=qj)return;
if(!qZ.empty()&&qx()<qc){
zQ repair(qZ);
repair.z0(min(qc,qx()+.04),8);
}
}
}
}
qE bundles(const qE& Qe,double jitter,bool inverse){
struct Block{
qE qb;
int rel,Qc;
double center;
bitset<qB> in,qT,qd;
};
vector<Block> q9(n);
int zW[qB],Qq[qB];
for(int k=0;k<n;++k){
int u=Qe[k];
zW[u]=u;
Qq[u]=k;
auto& b=q9[u];
b.qb={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qT=q5[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zr[u][v].qq/max(1.,Q+88000.*(n-1))-zr[u][v].zy*rho);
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
double zB=qL-.5*(row+col);
double zL=zB+.27*qL+jitter*(z5()-.5);
zL-=.12*abs(Qq[u]-Qq[v])/n;
if(zL>.034) bids.emplace_back(-zL,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zW[u],b=zW[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qb.size(),sz=len+y.qb.size();
if(sz>30||x.qb.back()!=u||y.qb.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z4=(x.qd|y.qd)&~all;
if((pre&z4).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z4.count())});
if(lo>hi)continue;
for(int z:y.qb) zW[z]=a;
x.qb.insert(x.qb.end(),y.qb.begin(),y.qb.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qT=pre;x.qd=z4;
x.center+=y.center;
y.qb.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qb.empty())continue;
double k=b.center/b.qb.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qb.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qb=q9[a].qb;
hint.insert(hint.end(),qb.begin(),qb.end());
}
return qX(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qB][qB];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qB]={},in[qB]={};
auto w=[&](int u,int v){
Link z=zr[u][v];return z.qq*denom-z.zy*rho;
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
int z6=0; for(int i=0;i<n;i++)z6+=Hi[i]-Lo[i];
bool narrow=z6<n*100;
double qm=heat/n;
int Qh[qB]={},Zc=0;
qE qt=ans;
double qT=qa.q2();
static float qp[qB][qB];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qp[i][j]=w(i,j);
static float qs[qB][qB];
vector<pair<int,int>> touched;
auto zq=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qs[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qs[u][v]=0;qp[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qt[k-1],v=qt[k];
if(!qs[u][v])touched.push_back({u,v});
qs[u][v]+=.064/n;qp[u][v]=w(u,v)-qs[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zY=0,q7=6;
zQ Qz(ans);
double QC=0;
while(qx()<stop){
double rent=0;
if(QW>1){
qT=Qz.value.q2()-QC;
rent=(QW-1)*zo*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zQ r=Qz;
double z2=QC,zD=0;
qE branch;
double zC=-1e90;
double zA=qa.q2();
++tries;++qA;
int op=0;
double ticket=z5()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zk(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zk(2);
double zv=qm*(.3+z5())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zk(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zu[list[zk(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zk(n+1-l);
if(zk(2))cut+=l;
}
for(int z=op==1?2+zk(14):0;z>0;--z){
int k=1+zk(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qz=3;
if(n>=42&&tries%79==18&&qx()+.015<stop){
auto relay=[&](){
int m=min(n,21+zk(43)),L=clamp(cut-zk(m),0,n-m);
int z=3+zk(2),qr=76+zk(32);
using U=unsigned long long;
struct W{
U zF[4];
zw sum[4];
int lo[4],hi[4],cnt[4],first[4],end[4];
zd zM;
double value,merit;
};
vector<W> qu(1),qO;
qO.reserve(qr*z);
for(int i=0;i<z;i++){
qu[0].lo[i]=L;
qu[0].hi[i]=L+m;
qu[0].first[i]=qu[0].end[i]=n;
}
qu[0].hi[0]=L;
double norm=(zn?.41:.33)/n;
U need[64]={};
for(int k=0;k<m;k++){
for(int v:pre[qt[L+k]])if(r.zu[v]>=L)need[k]|=1ULL<<(r.zu[v]-L);
}
int left=r.at(L-1),right=r.at(L+m);
for(int k=0;k<m&&!qu.empty()&&qx()<stop;k++){
int u=qt[L+k];
qO.clear();
for(auto& t:qu){
U forbidden=0;
zw excess;
for(int j=z-1;j>=0;j--){
if(need[k]&forbidden)break;
W b=t;
excess=excess+t.sum[j];
forbidden|=t.zF[j];
int cnt=b.cnt[j]++;
b.lo[j]=max(b.lo[j],Lo[u]-cnt);
b.hi[j]=min(b.hi[j],Hi[u]-cnt);
if(b.lo[j]>b.hi[j])continue;
int zu=L;bool ok=true;
for(int i=0;i<z;i++){
if(b.lo[i]>zu){
if(i==0){ok=false;break;}
zu=b.lo[i];
}
if(zu>b.hi[i]){ok=false;break;}
zu+=b.cnt[i];
}
if(!ok||zu>L+m)continue;
b.zF[j]|=1ULL<<k;
b.zM+=zR(excess-t.sum[j],zt[u]);
b.sum[j]=b.sum[j]+zt[u];
if(!cnt)b.first[j]=u;
else b.value+=qp[b.end[j]][u];
b.end[j]=u;
double val=b.value-b.zM*(zo+rent);
if(k+1==m){
if(Qz.value.qh+b.zM>qj)continue;
int qU=left;
for(int i=0;i<z;i++)if(b.cnt[i]){
val+=qp[qU][b.first[i]];qU=b.end[i];
}
val+=qp[qU][right];
}else{
for(int i=0;i<z;i++)if(b.cnt[i])val+=i==0?qp[left][b.first[i]]:norm+.25*in[b.first[i]];
val+=.066/n*z5();
}
b.merit=val;
qO.push_back(b);
}
}
if(int(qO.size())>qr){
nth_element(qO.begin(),qO.begin()+qr,qO.end(),[](auto&a,auto&b){return a.merit>b.merit;});
qO.resize(qr);
}
qu.swap(qO);
}
if(qx()>=stop)return;
for(auto &s:qu){
qE qb=qt;
int p=L;
for(int j=0;j<z;j++){
if(p<s.lo[j]||p>s.hi[j])break;
for(U a=s.zF[j];a;a&=a-1)qb[p++]=qt[L+__builtin_ctzll(a)];
}
if(p!=L+m)continue;
Sol u=eval(qb);
if(u.qh<=qj&&u.q2()-zq(qb)>max(zC,qT-.12/n)){
qP(qb);zD=zq(qb);zC=u.q2()-zD;branch=move(qb);
}
}
};
relay();
}
if(QW>1||(!narrow&&zk(8))){
struct Q9{
zQ r;
int Qk;
double qz;
};
struct Pick{
zS m;Sol v;
int qd,who,u,vv;
double qL,tax;
};
vector<Q9> qu,QD;
qu.reserve(10);QD.reserve(10);
qu.push_back({Qz,cut,QC});
double QV=.81+.14*z5();
int Qi=4+zk(4);
static int Qb[qB][qB];
for(int z=0;z<min(Qv,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qu.size());j++){
auto& qG=qu[j];auto& p=qG.r;
int k=qG.Qk;
Qb[p.at(k-1)][p.at(k)]=qA;
double ze=p.value.q2()-qG.qz;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qA)return;
zd zM=mode==0?0:zR(p.zg[b]-p.zg[a],p.zg[d]-p.zg[b]);
if(mode&&p.value.qh+zM>qj)return;
double q=ze+qp[l][y]+qp[m][t]+qp[h][x]-qp[l][x]-qp[m][y]-qp[h][t]-zM*zo;
double val=q+QV*loss(u,v)-rent*(p.value.qh+zM-Qz.value.qh);
if(val+.3*zv<=qn)return;
val+=.3*zv*z5();
if(val<=qn)return;
int zu=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zu=r;break;}
if(zu<num&&val<=top[zu].qL)return;
zS mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qh+zM,p.value.qe+zr[l][y]+zr[m][t]+zr[h][x]-zr[l][x]-zr[m][y]-zr[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qz+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t];
if(zu==num)num=min(num+1,Qi);
while(zu&&top[zu-1].qL<val){top[zu]=top[zu-1];zu--;}
top[zu]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qL;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qB> F,G;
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
add(p.zu[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zu[v],false);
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
int i=p.zu[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zu[u]+1;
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
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qu[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qL=p.v.q2()-p.tax-rent*(p.v.qh-Qz.value.qh);
if(qL>max(zC,qT-.16/n)){zC=qL;branch=row.qH;zD=p.tax;}
}
if(qa.q2()>zA+1e-12)break;
qu.swap(QD);
}
}else
for(int t=0;t<Qv&&qx()<stop;t++){
zS qk{};
Sol qZ;
double high=-1e9,zx=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qw=-1e9,third=-1e9;
Sol ins;int send=0;zS QT{};
double bias=.019/n;
auto qR=[&](zS m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zB=qp[l][u]+qp[y][q]-qp[l][x]-qp[z][q];
if(b==c)zB+=qp[z][x]-qp[y][u];
else zB+=qp[z][r.qH[b]]+qp[r.qH[c-1]][x]-qp[y][r.qH[b]]-qp[r.qH[c-1]][u];
zw X=r.zg[b]-r.zg[a],Y=r.zg[c]-r.zg[b],Z=r.zg[d]-r.zg[c];
zd dc=zR(X,Y+Z)+zR(Y,Z);
zd qh=r.value.qh+dc;
if(qh>r.Qj)return;
double qq=zB-zo*(dc+3*(max(0LL,qh-qj)-max(0LL,r.value.qh-qj)));
if(qq<=zx)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qA)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qA||ban[r.qH[c-1]][x]==qA)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qq+min(floorGap,weak)*credit+zv*z5();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qw;qw=zc;zc=ql;QT=m;ins=v;send=carry;
}else if(ql>qw){third=qw;qw=ql;}
else third=ql;
};
const int H=close?2:zk(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zc)return;
Qh[i]=Zc;zc=qw=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qR({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qH[a-k]]<b-k)break;
qR({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qH[a+k]]>a)continue;
qR({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qH[b-k-1]]<b-1)continue;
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
if(zc>-1e8){
double merit=zc+min(bias,.23*(zc-qw+(close?0:zc-third)));
if(merit>high){
high=merit;qk=QT;qZ=ins;qd=send;
zx=max(zx,high-bias-floorGap*credit-zv);
}
}
};
++Zc;
int rad=narrow?17:close?7:zk(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zu[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zu[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qk;
auto qz=[&](int k){return qs[r.at(k-1)][r.at(k)];};
z2-=qz(a)+qz(b)+qz(d)+(b==c?0:qz(c));
r.apply(qk,qZ);
z2+=qz(a)+qz(a+d-c)+qz(d)+(b==c?0:qz(a+d-b));
if(qa.q2()>zA+1e-12){break;}
if(t>=1&&r.value.qh<=qj&&r.value.q2()-z2>zC&&r.value.q2()-z2>qT-.175/n){
zC=r.value.q2()-z2;zD=z2;branch=r.qH;
}
if(r.value.q2()<zA-1./n)break;
cut=qd;
}
if(!qi&&tries%87==0)zH(ans,r.qH,zk(2),stop);
bool win=qa.q2()>zA+1e-12;
if(win){zY=0;q7=max(6,q7-2);}
else if(++zY%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zC>qT?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qt=ans;Qz=zQ(ans);QC=zq(ans);qT=qa.q2()-QC;
}else if(zC+zD>zA-.86/n&&zC>qT+drift*log(z5())){
qt=move(branch);qT=zC;QC=zD;Qz=zQ(qt);
}
if(zY&&zY%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zk(n-1),u=qt[j-1],v=qt[j];
double s=(.04/n+loss(u,v))/(1+30*n*qs[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zq(qt);qT=Qz.value.q2()-QC;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zN-.015;
double qf=min(hard,max(qx()+.75,zN*.35));
if(!qi) QB(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qi)qf=hard-.02;
if(range>=n*95&&(qi||zn))qf=min(qf,qx()+.61);
if(qa.qh>qj) rescue(hard);
if(qa.qh>qj||qx()>=qf)return;
QQ();
if(qi){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qm&&qx()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qP(matching(denom,0.,0.,min(qf*.30,qx()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qm)return;
zQ Zb(ans);
Zb.z0(min(qf,qx()+.14),16);
if(zn&&qi) zO(min(qf,qx()+.65));
int z6=0;
for(int u=0;u<n;++u) z6+=Hi[u]-Lo[u];
bool zC=!qi&&z6<75*n;
qE Qg=q8;
if(!qi&&z7.qh<qj-qj/200){
for(int q6=0;q6<4&&qx()<qf*.13;++q6){
qE qb=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qb).qh>qj)continue;
zQ zz(qb);
qP(qb);
zz.z0(min(qf,qx()+.023),5);
zH(ans,zz.qH,q6%2,min(qf,qx()+.012));
}
}
double QX=qa.q2();
int zY=0;
for(int qo=0;qx()<qf;++qo){
if(qa.q2()>QX+1e-8){QX=qa.q2();zY=0;}
else ++zY;
if(zY>=5&&qx()>.94&&(n<=68||z6<=9*n))break;
bool qY=!zn&&z7.qh>=qj-qj/200;
if(zC&&!qY&&qx()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qE zz=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qx()+.50),true);
if(eval(zz).qh<=qj){
zQ tune(zz);
tune.z0(min(qf,qx()+.03),5);
}
}
if(!qi&&qx()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qx()+(qY?.25:.12)));
}
if(qY&&!qi&&qx()<qf){
int qD=qo%3==0?14:qo%3==1?21:10;
int qr=min(520,106000/n);
Qo(qo%3==0?q8:ans,qD,qr,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qx()+.49),true);
}
if(qo&&!qi){
double qc=min(qf,qx()+.035);
for(int k=0;k<3&&qx()<qc;++k) remix(ans,qc,qY?10:2);
}
if(zn&&qi&&qo) zO(min(qf,qx()+.15));
qE old=ans;
qE qb=ans;
if(qo%4==2&&(qY||qi||qo>4)){
qE qw=(!qY&&!qi)?
bundles(q8,.1,zk(2)):qX(q8,zk(2),.6+z5()*2.);
Sol v=eval(qw);
if(v.qh<=qj){
qP(qw);
qb=move(qw);
} else if(qY) qb=q8;
}
if(qo&&qi&&qo%3==1){
qE qw=matching(max(1,Q+qa.qe.qq),zn?0.:5.,.02*z5(),min(qf,qx()+.12));
if(eval(qw).qh<=qj){
qP(qw);
qb=move(qw);
}
}
zQ work(move(qb));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qi) slice*=.45;
if(zC&&!qY) slice*=.68;
double reserve=qi?0.:.10;
Za(work,min(qf-reserve,qx()+slice),qo);
if(!qi&&qx()<qf){
double qc=min(qf,qx()+.050);
zH(ans,work.qH,qo&1,qc);
zH(ans,Qg,!(qo&1),qc);
zH(ans,old,qo&1,qc);
Qg=work.qH;
}
if(qx()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zQ polish(ans);
polish.z0(min(qf,qx()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qh<=qj)Zf(zN-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
