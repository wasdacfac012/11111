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
double zH = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zq(int count){ return (uint64_t(rng())*count)>>32; }
double z2(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t qZ=0,size=0;
int qc(){
if(qZ==size){
size=fread(buffer,1,sizeof buffer,stdin);
qZ=0;
if(!size)return -1;
}
return buffer[qZ++];
}
zg qT(bool Qf=false){
int c=qc();
while (c>=0&&c<=' ') c=qc();
zg value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qc();
}
if(!Qf)return value;
value*=1000;
if(c=='.'){
int place=100;
for(c=qc(); c>='0'&&c<='9'; c=qc(),place/=10)
value+=place*(c-'0');
}
return value;
}
} zp;
struct Link{
int qq=0,zt=0;
Link operator+(Link b) const{ return{qq+b.qq,zt+b.zt}; }
Link operator-(Link b) const{ return{qq-b.qq,zt-b.zt}; }
};
struct zB{
zg zA=0,zY=0;
zB operator+(zB b) const{ return{zA+b.zA,zY+b.zY}; }
zB operator-(zB b) const{ return{zA-b.zA,zY-b.zY}; }
};
zg zP(zB a,zB b){ return b.zA*a.zY-a.zA*b.zY; }
int n,Q,Lo[qA],Hi[qA];
zg qj,zh;
double zn;
zB zv[qA];
Link zo[qA][qA];
qF pre[qA],z1[qA],topo;
bitset<qA> q2[qA],succs[qA];
bool qh=true,zm=true;
struct Sol{
zg qi=INF;
Link qe;
double q9() const{
return log(max(1e-100,double(Q+qe.qq))) - qi*zn - qe.zt*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return q9()>qv.q9()+1e-13;
}
};
Sol qa,z5;
qF ans,q5;
bool readProblem(){
n=zp.qT();
if(n<1||n>=qA)return false;
zg Q4=zp.qT();
qj=zp.qT();
zn=1./qj;
for(int i=0;i<n;++i){
Q+=zp.qT(true);
zv[i]={zp.qT(),zp.qT()};
zh+=Q4*zv[i].zY+zp.qT()*zv[i].zA;
if(zP(zv[i],zv[0])) zm=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].qq=zp.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zo[i][j].zt=zp.qT(true);
int m=zp.qT();
qh=(m==0);
while (m--){
int u=zp.qT()-1,v=zp.qT()-1;
z1[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zp.qT()-1;
Hi[u]=zp.qT()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q2[u].count()));
for(int v:z1[u]){
q2[v]|=q2[u];
q2[v].set(u);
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
Sol eval(const qF& qd){
if(int(qd.size())!=n)return{};
Sol value{zh,{}};
zg context=0;
bitset<qA> Qi;
int q7=n;
for(int k=0;k<n;++k){
int u=qd[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qi+=context*zv[u].zY;
context+=zv[u].zA;
value.qe=value.qe+zo[q7][u];
q7=u;
}
return value;
}
void qu(const qF& qd){
Sol v=eval(qd);
if(v.qi<z5.qi){
z5=v;
q5=qd;
}
if(v.beats(qa)){
qa=v;
ans=qd;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qw(n),q4(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q4[qB]=q4[qB&(qB-1)]+zv[__builtin_ctz(qB)].zA;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qw[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q4[qB]*zv[u].zY);
}
}
qF zy;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qc=qB|(1<<u);
if(!(qK[u]&~qB)&&tail[qB]==tail[qc]+q4[qB]*zv[u].zY){
zy.push_back(u);
qB=qc;
break;
}
}
}
qu(zy);
if(n>11)return false;
zy.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qS)->void{
if((++calls&4095)==0&&qz()>zH*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qu(zy);
return;
}
for(int s=qw[zy.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qc=z4|(1<<u);
zg qi=cur.qi+q4[z4]*zv[u].zY;
if(qK[u]&~z4||qi+tail[qc]>qj)continue;
zy.push_back(u);
visit(visit,qc,{qi,cur.qe+zo[qS][u]},u);
zy.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zh,{}},n);
return done;
}
qF qV(const qF& hint,bool qg,double focus){
vector<int> Qb(n),rel(n),QF(n),qP(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qb[u]=qg?n-1-Lo[u]:Hi[u];
++QF[Qb[u]];
qP[u]=(qg?z1[u]:pre[u]).size();
}
for(int i=0,zz=0;i<n;++i){
zz+=QF[i];
QF[i]=i+1-zz;
}
qF result;
int q7=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qb[u]>bound)continue;
Link zO=qg?zo[u][q7]:zo[q7][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zO.qq/qm-rho*zO.zt)+.04*z2());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z1[pick])) --qP[v];
for(int j=i+1;j<Qb[pick];++j) --QF[j];
result.push_back(pick);
q7=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qg=false){
qF qt(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qg?pre[u]:z1[u])) if(Qa[v]!=qy){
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
qF contract(qF qt,bool qg,bool& unique){
vector<zB> size(zv,zv+n);
vector<qF> q6(n);
for(int i=0;i<n;++i) q6[i]={i};
qF qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q6[v].empty()){
zg zx=u<0?0:zP(size[u],size[v]);
if(u<0||(qg?zx>0:zx<0)){
u=v;
tie=false;
} else if(!zx) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qU:q6[qt[u]];
dest.insert(dest.end(),q6[u].begin(),q6[u].end());
q6[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qg) reverse(qU.begin(),qU.end());
return qU;
}
void Qq(const qF& a,const qF& b,double zk,int Qu){
if(a.empty()||b.empty()||qz()>=zk)return;
const qF* zd[2]={&a,&b};
int QR[qA],where[qA],qK[qA]={};
int count[2]={int(a.size()),int(b.size())};
zg zA[2][qA]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zd[s])[j];
QR[u]=s;
where[u]=j;
zA[s][j+1]=zA[s][j]+zv[u].zA;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zz=(count[0]+1)*stride;
struct Step{ zg qJ; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zz);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zL=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zd[s])[index],to=at+(s?1:stride);
if(zL<Lo[u]||zL>Hi[u]||qK[u]>zL-index||grid[to].low==INF)continue;
zg qs=zv[u].zY*(zA[0][i]+zA[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qP++]={qs,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qv=qj-zh-grid[0].low;
qF qd;
for(int at=0;at!=zz-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qd.push_back(move.u);
at=move.to;
}
qu(qd);
if(Qv<0)return;
vector<array<double,2>> value(zz);
double zG=1,low=1,high=0;
for(int it=0;it<Qu&&qz()<zk;++it){
double qm=max(1,Q+qa.qe.qq);
auto zO=[&](int u,int v){ return zo[u][v].qq/qm-zo[u][v].zt*rho; };
for(int at=zz-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& za=grid[x.to];
double future=za.qP ? -1e100:0.;
for(int h=0;h<za.qP;++h)
future=max(future,zO(x.u,za.move[h].u)+value[x.to][h]);
value[at][k]=future-zG*x.qJ*zn;
}
}
int q7=n;
zg qM=Qv;
qd.clear();
bool constrained=false;
for(int at=0;at!=zz-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zO(q7,cell.move[1].u)>value[at][0]+zO(q7,cell.move[0].u);
if(cell.move[k].qJ>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qJ;
q7=x.u;
qd.push_back(q7);
at=x.to;
}
qu(qd);
if(constrained) low=zG;
else if(zG>1) high=zG;
else if(Q+qa.qe.qq==qm)break;
else continue;
zG=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zl,const qF& qc){
int a[3][qA],l[3]={},id[qA],at[qA],need[qA][3]={};
zg sum[3][qA]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zl[j];u>=0;u=qc[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zv[u].zA;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zY=1;
for(int pass=0;pass<9&&qz()<zH*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zH*.65)return false;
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
Link e=zo[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qq/qm-e.zt*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zv[u].zA)*zv[u].zY*zn*zY;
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
Sol r=eval(q);qu(q);
if(r.qi>qj){zY*=10;continue;}
if(zY>1)return false;
if(qm==Q+r.qe.qq)return true;
qm=max(1,Q+r.qe.qq);
}
return false;
}
double qL[2][qA],QW=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double q7){
double QY[2][qA]={};
for(int h=0;h<Qu&&qz()<q7;h++){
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
memcpy(qL,QY,sizeof QY);
}
template<class List,class F> void resample(List& v,int qn,double invTemp,F f){
int m=v.size(),qu=max(1,qn*3/5);
if(m<=qn||qn<5)return;
auto cmp=[&](const auto& a,const auto& b){return f(a)>f(b);};
nth_element(v.begin(),v.begin()+qu,v.end(),cmp);
int len=min(m,3*qn);
if(len<m)nth_element(v.begin()+qu,v.begin()+len,v.end(),cmp);
double qm=f(v[qu]);
for(int j=qu;j<len;j++)qm=max(qm,double(f(v[j])));
vector<double> w(len-qu);
double sum=0;
for(int j=qu;j<len;j++){
double z=max(-16.,invTemp*(f(v[j])-qm));
double x=1./(1.-.0625*z);
x*=x;x*=x;x*=x;x*=x;
sum+=w[j-qu]=x;
}
int wanted=qn-qu;
double q=wanted/sum;
for(int rep=0;rep<12;rep++){
int Qf=0;double free=0;
for(double x:w)if(x*q>=1)Qf++;else free+=x;
if(free<=1e-12||Qf>=wanted)break;
double y=(wanted-Qf)/free;
if(y<=q*(1+1e-10))break;
q=y;
}
double draw=z2();
int z=qu;
for(int i=qu;i<len&&z<qn;i++){
draw+=min(1.,w[i-qu]*q);
if(draw>=1.||qn-z==len-i){
draw-=1.;
if(i!=z)swap(v[i],v[z]);
z++;
}
}
}
void braid(qF zl,const qF& qc,int qn,double zY,double qb,bool rev,double Q2){
int m=zl.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qA],id[qA],Qb[qA],Qo[qA],Qt[qA]={};
qF zd[96];
zB suf[qA];
for(int i=0;i<m;i++){
auto& l=zd[i];
for(int u=zl[i];u>=0;u=qc[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q7=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q7;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zB a=zv[u];if(rev)swap(a.zY,a.zA);
suf[u]=suf[q7]+a;Qt[u]=Qt[q7]+1;q7=u;
}
}
static zg D[qA][qA],qJ[qA][qA];
static double link[qA][qA];
double qm=max(1,Q+max(qa.qe.qq,60000*(n-1)));
zg zc=zh;
for(int i=0;i<m;i++)for(int u:zd[i]){
zc+=(suf[u].zA-suf[nx[u]].zA)*suf[nx[u]].zY;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q2[x])[y]||Qo[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zA-suf[nx[x]].zA)*suf[y].zY;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zc+=D[zd[i][0]][zd[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zo[v][u]:zo[u][v];
link[u][v]=e.qq/qm-e.zt*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q2[j][i]:q2[i][j])||Qo[i]+1>Qb[j]||Qo[j]>Qb[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qA][qA],Z[qA][qA],P[qA][qA];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zn*n*zY;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q2[p])[q]||Qo[p]+1>Qb[q]||Qo[q]>Qb[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zd[i].size())-1;a>=0;a--)for(int b=int(zd[j].size())-1;b>=0;b--){
int u=zd[i][a],v=zd[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qS,q7;zg qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qn*n);
State first{};first.alt=nil;first.top={0,-1,n,zc};
for(int i=0;i<m;i++)first.Qz[i]=zd[i][0];
vector<State> qR(1,first),zQ;
int size=1;while(size<2*m*qn)size*=2;
vector<int> qy(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qn);
uint64_t QN[qA],zu=67438199;
for(int i=0;i<n;i++){zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;QN[i]=zu;}
double Zd=zY*zn;
double bias[qA];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q2/n;
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qR.size());s++){
const auto& p=qR[s];auto a=p.Qz;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qb[a[i]]<=k){
if(Qg!=-1||Qb[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z1[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qj?p.top.val+link[p.top.q7][u]:-1e90;
double y=p.alt.qs+c<=qj?p.alt.val+link[p.alt.q7][u]:-1e90;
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
if(int(buf.size())>qn){
if(efit&&k%6==2)resample(buf,qn,n/.034,[](auto&a){return a.merit;});
else nth_element(buf.begin(),buf.begin()+qn,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qn);
}
zQ.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zQ[j];
t=qR[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q7});e->qS=hist.size()-1;
}
}
qR.swap(zQ);
}
for(auto e:{qR[0].top,qR[0].alt})if(e.val>-1e80){
qF qd;
for(int k=e.qS;k>=0;k=hist[k].qS)qd.push_back(hist[k].u);
if(!rev)reverse(qd.begin(),qd.end());
qu(qd);
}
}
bool QI(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qu(qV(ql,false,0));
qu(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qF qt=cover();
qF qc(n,-1),zl;
for(int u=0;u<n;++u){
if(qt[u]<0) zl.push_back(u);
else qc[qt[u]]=u;
}
if(zl.size()==1)return qa.qi<=qj;
if(zl.size()==3&&weave(zl,qc))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zl.size()>=4&&int(zl.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zl.size();
int qn=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zl,qc,z?qn:qn/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zl.size()==2){
qF zd[2];
for(int s=0;s<2;++s)
for(int u=zl[s];u>=0;u=qc[u]) zd[s].push_back(u);
Qq(zd[0],zd[1],min(zH*.65,qz()+.25),22);
}
if(zm)return false;
qF z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zH*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q0=back?z1[u]:pre[u];
for(int p:q0){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qF qd=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qd[i]]=i;
Sol v=eval(qd);
qu(qd);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qu(qV(qd,back,0));
qu(qV(qd,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zP(zv[x],zv[y])>0;});
qu(qV(ql,false,0));
qu(qV(ql,true,0));
return false;
}
bool Qn=false;
qF matching(double qm,double zY,double noise,double qb,const vector<qF>& pieces={}){
const bool q1=!pieces.empty();
int m=q1?int(pieces.size()):n+1;
auto expand=[&](const qF& qc){
qF qd;
qd.reserve(n);
for(int u=qc[m-1];u!=m-1;u=qc[u]){
if(!q1) qd.push_back(u);
else qd.insert(qd.end(),pieces[u].begin(),pieces[u].end());
}
return qd;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q1){
Link e=zo[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zt-e.qq/qm;
continue;
}
double w=rho*zo[u][v].zt-zo[u][v].qq/qm;
if(u<n&&v<n){
if(q2[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zY*max(0LL,-zP(zv[u],zv[v]))*zn;
}
qs(u,v)=w+noise*z2()/n;
}
vector<int> zT(m,-1),qc(m,-1),qS(m);
vector<double> zi(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zs=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zE=-1;
double QK=0;
while (u!=-1){
double zc=u==QH?0:QK-qs(u,qc[u])+zi[qc[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zc+qs(u,j)-zi[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qS[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zT[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zs+1e-12)return false;
QK=qD[v];
done[v]=1;
zE=v;
u=zT[v];
}
for(int j=0;j<m;++j) if(done[j]) zi[j]+=qD[j]-QK;
while (zE>=0){
u=qS[zE];
zT[zE]=u;
swap(qc[u],zE);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qb)return{};
if(!augment(row))return{};
}
if(zm&&zY==0&&noise==0&&qm==Q+qa.qe.qq){
double internal=0;
if(q1) for(auto& qd:pieces) for(int i=1;i<int(qd.size());++i){
Link e=zo[qd[i-1]][qd[i]];
internal+=rho*e.zt-e.qq/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qw)->void{
if(qz()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qc[i]);
double Q1=log(qm)-1.+Q/qm-sum-z5.qi*zn;
if(Q1<=qa.q9()+1e-12)return;
vector<int> cycle;
bitset<qA> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qi[u];u=qc[u]){
Qi.set(u);
++size;
if(!locked[qc[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qu(expand(qc));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qc,oldOwner=zT;
auto oldPotential=zi;
int Qf=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qc[u];
qc[u]=zT[v]=-1;
forbidden[u*m+v]=1;
double zs=qs(u,v)-zi[v]+Q1-qa.q9();
if(augment(u,zs)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qc=oldNext;
zT=oldOwner;
zi=oldPotential;
locked[v]=1;
++Qf;
}
for(int k=0;k<Qf;++k) locked[qc[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q1&&leafBound<=qa.q9()+1e-11)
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
for(int j=i;z6[j]<0;j=qc[j]) z6[j]=zj;
++zj;
}
priority_queue<Join> Q3;
auto qO=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qc[u],y=qc[v];
Q3.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zj>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zj>1){
if(qz()>=qb||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z6[u]==z6[v]||qc[u]!=x||qc[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qc[u],qc[v]);
--zj;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qc);
}
void zI(double qb){
if(n<12)return;
vector<double> z7(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qb;++iter){
double qm=max(1,Q+qa.qe.qq);
int size=min(n-1,25+zq(min(n,120)));
int center=zq(n),pivot=ans[center];
auto zO=[&](int u,int v){return n*(zo[u][v].qq/qm-rho*zo[u][v].zt);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z2();
switch (iter%4){
case 0: z+=3.*zO(u,v);break;
case 1: z-=2.*max({zO(u,pivot),zO(pivot,u),zO(v,pivot),zO(pivot,v)});break;
case 2: z+=zO(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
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
qu(matching(qm,0.,0.,min(qb,qz()+.014),QO));
}
}
struct Node{
zg zA,zW;
int begin,end;
};
struct Edge{
int u,to;
zg qJ;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.q9()+1e-11;
}
void zf(vector<Node>& qY,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QM=[&](const qF& zy,zg=INF){
if(qN) qu(qF(zy.rbegin(),zy.rend()));
else qu(zy);
};
int end=qY.size()-1;
qY[end].zW=0;
for(int i=end-1;i>=0;--i){
Node& qE=qY[i];
int qu=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(qY[x.to].zW==INF)continue;
x.qJ+=qY[x.to].zW;
qE.zW=min(qE.zW,x.qJ);
qe[qu++]=x;
}
qE.end=qu;
for(int j=qE.begin;j<qE.end;++j) qe[j].qJ-=qE.zW;
}
if(qY[0].zW>=INF)return;
const zg Qk=qj-zh-qY[0].zW;
qF qd;
qd.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qJ) ++e;
qd.push_back(qe[e].u);
i=qe[e].to;
}
QM(qd,qj-Qk);
if(Qk<0)return;
vector<zg> QG(qY.size(),INF);
QG[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qE=qY[i];
int begin=qE.begin;
qE.begin=z4;
if(QG[i]<=Qk) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zg qs=QG[i]+x.qJ;
if(qs>Qk)continue;
QG[x.to]=min(QG[x.to],qs);
qe[z4++]=x;
}
qE.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qq);
auto zD=[&](int u,int v){
if(qN) swap(u,v);
return zo[u][v].qq/qm-rho*zo[u][v].zt;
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
qk=max(qk,qe[p].value+zD(x.u,qe[p].u));
x.value=qk-lambda*zn*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zN=0;
double qq=0;
for(int i=0;i!=end;){
const Node& qE=qY[i];
int Qm=qE.begin;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zD(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zN+=x.qJ;
qq+=zD(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Qk;
qd.clear();
int q7=n;
for(int i=0;i!=end;){
const Node& qE=qY[i];
int Qm=-1;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zD(q7,qe[p].u);
if(d>qk&&qe[p].qJ<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qd.push_back(x.u);
left-=x.qJ;
q7=x.u;
i=x.to;
}
QM(qd,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qq
+zn*(double(Qk)-qj-lambda*zN+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zN<=Qk&&(lambda==1||zN==Qk) &&
qm!=max(1,Q+qa.qe.qq)&&pass<4){
qm=max(1,Q+qa.qe.qq);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zN>Qk){
lo=lambda; lowGain=qq; lowCost=zN;
} else{
hi=lambda; highGain=qq; highCost=zN;
if(lambda==1||zN==Qk)break;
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
const double qZ=log(qm)-1.+Q/qm-(qj-Qk)*zn;
double zE=qa.q9()-qZ;
struct Label{ double zD; zg money; int qc; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qd.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qS,zg cash,double qH)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qH>zE+1e-12){
QM(qd);
zE=qa.q9()-qZ;
}
return;
}
pair<double,int> z8[64];
int count=0;
for(int p=qY[qE].begin;p<qY[qE].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zD(qS,x.u)+x.value;
if(qH+value+(lambda-1)*cash*zn<=zE+1e-12)continue;
if(count==64)break;
int j=count++;
while (j&&z8[j-1].first<value){
z8[j]=z8[j-1];
--j;
}
z8[j]={value,p};
}
for(int k=0;k<count&&!stop;++k){
int p=z8[k].second;
const Edge& x=qe[p];
zg rest=cash-x.qJ;
double zF=qH+zD(qS,x.u)-x.qJ*zn;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zD>=zF){dominated=true;break;}
if(z.money<=rest&&z.zD<=zF) *link=z.qc;
else link=&z.qc;
}
if(dominated)continue;
labels.push_back({zF,rest,first[p]});
first[p]=int(labels.size())-1;
qd.push_back(x.u);
go(go,x.to,x.u,rest,zF);
qd.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QB(double qb){
using Set=bitset<qA>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qn=0;
for(int u=0;u<n;++u) qn+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qn);
}
if(peak>32&&n>20){
qF qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qA];
uint64_t zu=913187;
for(int u=0;u<n;++u){
zu^=zu<<13;zu^=zu>>7;zu^=zu<<17;
hashes[u]=zu;
}
vector<Prefix> qR(1),zQ;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int zc=0;
for(int k=0;k<n;++k){
qF qM;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zQ.clear();
int QS=qY.size();
for(const auto& p:qR){
if((zc&255)==0&&(qz()>qb||qe.size()>680000||qY.size()>240000))return;
qY[zc].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.z4[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(q2[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zQ[table[h]].z4!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zQ.size()>=25000)return;
qy[h]=k;
table[h]=int(zQ.size());
zQ.push_back({add,key});
qY.push_back({qY[zc].zA+zv[u].zA,INF,0,0});
}
qe.push_back({u,QS+table[h],qY[zc].zA*zv[u].zY,0});
}
qY[zc].end=int(qe.size());
++zc;
}
if(zQ.empty())return;
qR.swap(zQ);
}
if(qz()<qb&&qR.size()==1) zf(qY,qe,qb,false,true);
}
struct zM{
int Q0,Q5,QL,end;
};
struct zK{
qF qI;
int zL[qA];
zB ze[qA];
Sol value;
double qx=0;
zg Qk;
explicit zK(qF zy):qI(move(zy)),value(eval(qI)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zL[u]=k;
ze[k+1]=ze[k]+zv[u];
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
double test(zM m,double qo,Sol& qX,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qo;
zg Qe=0;
if(!zm){
zB left=ze[b]-ze[a],middle=ze[c]-ze[b],right=ze[d]-ze[c];
Qe=zP(left,middle+right)+zP(middle,right);
}
zg qi=value.qi+Qe;
if(qi>Qk)return qo;
int Qz=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zx=zo[Qz][u]+zo[y][tail]-zo[Qz][x]-zo[v][tail];
if(b==c) zx=zx+zo[v][x]-zo[y][u];
else{
int f=qI[b],l=qI[c-1];
zx=zx+zo[v][f]+zo[l][x]-zo[y][f]-zo[l][u];
}
double charge=Qe*zn+rho*zx.zt;
if(qi>qj||value.qi>qj)
charge+=qx*zn*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zc=Q+value.qe.qq;
double gainChange=0;
if(zx.qq){
if(zc>0&&zc+zx.qq>0){
double r=double(zx.qq)/zc;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zx.qq>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QJ&&!Q7(m)))return qo;
qX={qi,value.qe+zx};
return deltaScore;
}
void apply(zM m,Sol qX){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qX;
if(value.beats(qa)||value.qi<z5.qi) qu(qI);
}
void zX(double qb,int sweeps){
Qk=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zq(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qb)return;
double qo=1e-13;
Sol qX;
zM qk{};
auto consider=[&](zM m){
Sol zF;
double d=test(m,qo,zF);
if(d>qo){
qo=d;
qk=m;
qX=zF;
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
apply(qk,qX);
Qk=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qA],inE[qA];
void QQ(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qz()<1.14;
if(pr&&!zm&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QW=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qq));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zP(zv[i],zv[j])>0;});
int loc[qA];
zB cum[qA];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zv[s[i]];}
static float ql[qA][qA];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zo[i][j].zt-zo[i][j].qq/qm;
if(!zm){
zB p=zv[i]+zv[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zP(zv[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zP(zv[s[a]],cum[l]-cum[a+1])+zP(cum[b]-cum[l],zv[s[b]]);
if(loc[i]>loc[j])d+=zP(zv[j],zv[i]);
z+=d*zn*.95*QW;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any()?0.:-double(ql[i][j]);},zm?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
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
zM propose(const zK& qd){
int i=zq(n),j=0;
unsigned kind=zq(16);
if(kind<8){
int u=qd.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zq(wanted.size()),zq(wanted.size()));
j=qd.zL[wanted[z7]];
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
int qC=min(n,kind<11?13:49);
j=i+zq(2*qC+1)-qC;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zq(min(z3/2,8));
int right=zq(2)?left:1+zq(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zq(min(z3-1,12));
int k=zq(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QU(zK& r,double temp){
int i=zq(n);
int len=1;
if(zq(3)) len+=zq(min(n-i,zq(3)?4:14));
int e=i+len;
const qF& qI=r.qI;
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
const double slope=1./max(1,Q+r.value.qe.qq);
auto zO=[&](int a,int b){
return zo[a][b].qq*slope-zo[a][b].zt*rho;
};
auto insert=[&](int a,int b){
return zO(a,x)+zO(y,b)-zO(a,b);
};
zB load=r.ze[e]-r.ze[i];
double q8[qA];
zg spare=r.Qk-r.value.qi;
q8[i]=insert(r.at(i-1),r.at(e));
double qk=q8[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qs=zP(r.ze[i]-r.ze[j],load);
q8[j]=qs<=spare?insert(r.at(j-1),u)-qs*zn:-1e80;
qk=max(qk,q8[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qs=zP(load,r.ze[j+len]-r.ze[e]);
q8[j]=qs<=spare?insert(u,r.at(j+len))-qs*zn:-1e80;
qk=max(qk,q8[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q8[j]+9*temp>qk) sum+=exp((q8[j]-qk)/temp);
q8[j]=sum;
}
int j=lower_bound(q8+lo,q8+hi+1,z2()*sum)-q8;
if(j==i||j>hi)return;
zM m=j<i?zM{j,i,i,e}:zM{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zC(qF a,qF b,bool qg,double qb){
if(a==b||qz()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qA],ib[qA];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qR(1,{0,0}),qc;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qA]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int qZ=qY.size();
qc.clear();
for(auto Q6:qR){
int x=Q6.x,y=Q6.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zL=qg?n-1-k:k;
if(zL<Lo[u]||zL>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zB q3=zv[u];
if(qg) swap(q3.zA,q3.zY);
if(index[i]<qZ){
index[i]=int(qY.size());
qY.push_back({qY[at].zA+q3.zA,INF,0,0});
qc.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zA*q3.zY,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qc.empty())return;
qR.swap(qc);
}
zf(qY,qe,qb,qg);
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
double zH=temp*log(z2());
auto qO=[&](zM m){
Sol val;
double d=r.test(m,zH,val);
if(d>zH){zH=d;qk=m;pick=val;}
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
void Za(zK& qU,double qb,int qp){
double begin=qz();
if(qb<=begin)return;
bool qW=!zm&&z5.qi>=qj-qj/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zm&&qh) heat*=.48;
if(!zm&&qh&&!qp) heat=.094/n;
if(!qW&&!zm&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qU.qI;
qU.Qk=qW&&qp%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zm?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qW){
qF qa=ans;
zC(qa,qU.qI,qp&1,min(qb,qz()+.006));
zC(checkpoint,qU.qI,!(qp&1),min(qb,qz()+.006));
checkpoint=qU.qI;
nextJoin+=.16;
}
qU.qx=5+200*t*t*t;
if(t>.83&&qU.value.qi>qj) qU=zK(ans);
if(t>.83) qU.Qk=qj;
if(!qW&&!zm){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qU,temp*.92);
}
for(int q3=0,zz=qW||zm?1024:448;q3<zz;++q3){
zM move=propose(qU);
if(!move.end)continue;
Sol qX;
double zs=temp*log(z2());
if(qU.test(move,zs,qX)>zs) qU.apply(move,qX);
}
}
}
qF Qp(qF ref,int qC,int qn,bool qN,double zY,
double bias,double qb,bool zS=false){
using zJ=uint64_t;
if(qz()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qA],rel[qA],Qb[qA];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qC,qN?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qC,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qq);
auto worth=[&](int u,int v){
const Link& e=qN?zo[v][u]:zo[u][v];
return n*(e.qq/qm-rho*e.zt);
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
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
(qN?q2[v][u]:q2[u][v]))continue;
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
struct End{double qH;int u,zb;};
struct Group{zJ qB;End qk,qv;};
vector<Ze> history;
history.reserve(2*qn*n);
vector<Group> qG,qc;
const End empty{-1e80,n,-1};
qG.push_back({(zJ(1)<<qC)-1,{0,n,-1},empty});
int size=1;
while (size<qn*(4*qC+8)) size*=2;
vector<int> QZ(size,-1),qy(size,-1);
vector<zJ> keys(size);
qc.reserve(qn*(qC+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,za;};
vector<Proposal> list;
vector<int> zU;
int Qc=0;
if(zS){
qY.reserve(n*qn+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qn*4));
list.reserve(qn*(qC+2));
zU.resize(qn*(qC+2)+1);
}
const double Zd=(qN?-1.:1.)*n*zY*zn;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qC,right=min(n-1,k+qC);
zJ need[64]={},zk[64]={},released=0;
zJ full=(zJ(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zJ(1)<<p;
zk[max(0,Qb[u]-k)]|=zJ(1)<<p;
for(int a:(qN?z1[u]:pre[u]))
if(loc[a]>=left) need[p]|=zJ(1)<<(loc[a]-left);
}
for(int d=1;d<=qC;++d) zk[d]|=zk[d-1];
qc.clear();
list.clear();
for(const Group& g:qG){
zJ z0=full&~g.qB;
zJ qw=z0&released;
if(!(g.qB&1)) qw&=1;
for(int d=0;d<qC&&qw;++d){
zJ Ql=z0&zk[d];
if(__builtin_popcountll(Ql)>=d+1){qw&=Ql;break;}
}
if(!qw)continue;
const double* a=&q1[g.qk.u*(n+1)];
const double* b=&q1[g.qv.u*(n+1)];
zB crossed;
while (qw){
int p=__builtin_ctzll(z0);
int u=ref[left+p];
zJ bit=zJ(1)<<p;
z0^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qH+a[u],t=g.qv.qH+b[u];
double value=max(s,t)-Zd*zP(crossed,zv[u]);
if(k==n-1) value+=q1[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zb:g.qv.zb};
zJ za=(g.qB|bit)>>1;
int h=int((za*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qc[QZ[h]].qB!=za) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=za;
QZ[h]=int(qc.size());
qc.push_back({za,end,empty});
} else{
auto& e=qc[QZ[h]];
if(end.qH>e.qk.qH){e.qv=e.qk;e.qk=end;}
else if(end.qH>e.qv.qH) e.qv=end;
}
if(zS) list.push_back({Qc+int(&g-qG.data()),u,QZ[h]});
}
}
crossed=crossed+zv[u];
}
}
if(qc.empty())return{};
if(int(qc.size())>qn){
if(k%6==3)resample(qc,qn,1./.046,[](auto&a){return a.qk.qH;});
else nth_element(qc.begin(),qc.begin()+qn,qc.end(),
[](const Group& a,const Group& b){return a.qk.qH>b.qk.qH;});
if(zS){
zJ Qd=(zJ(1)<<qC)-1;
for(int i=qn;i<int(qc.size());++i) if(qc[i].qB==Qd){
swap(qc[i],qc[qn-1]);
break;
}
}
qc.resize(qn);
}
if(zS){
int qZ=qY.size();
qY.resize(qZ+qc.size(),{0,INF,0,0});
fill(zU.begin(),zU.end(),-1);
for(int i=0;i<int(qc.size());++i){
zJ key=qc[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zU[QZ[h]]=qZ+i;
}
int it=0;
for(int j=Qc;j<qZ;++j){
Node& qE=qY[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zU[x.za];
if(to<0)continue;
int u=x.u;
zB q3=zv[u];
if(qN) swap(q3.zA,q3.zY);
qY[to].zA=qE.zA+q3.zA;
qe.push_back({u,to,qE.zA*q3.zY,0});
}
qE.end=qe.size();
}
Qc=qZ;
if(qe.size()>850000)return{};
}
for(auto& g:qc){
auto save=[&](End& e){
history.push_back({e.u,e.zb});
e.zb=int(history.size())-1;
};
save(g.qk);
if(g.qv.qH>-1e75) save(g.qv);
}
qG.swap(qc);
}
qF qd;
for(int i=qG[0].qk.zb;i>=0;i=history[i].zb) qd.push_back(history[i].u);
if(!qN) reverse(qd.begin(),qd.end());
qu(qd);
if(zS&&qz()<qb) zf(qY,qe,qb,qN);
return qd;
}
void bandSearch(qF zc,int w,double qb){
if(qz()>=qb||zc.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qc;
vector<int> lookup(1<<(2*w),-1);
int where[qA],qK[qA];
for(int k=0;k<n;++k) where[zc[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zc[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qK[j-left]=qB;
}
int nextLayer=qY.size();
qc.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zc[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zg zA=qY[id].zA;
unsigned q0=(qB&1)?qw&~qB:qw&1;
for(;q0;q0&=q0-1){
int j=__builtin_ctz(q0);
if(qK[j]&~qB)continue;
int u=zc[left+j],za=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(za)>>w)>(w==7?2:1))continue;
if(lookup[za]<nextLayer){
lookup[za]=qY.size();
qY.push_back({zA+zv[u].zA,INF,0,0});
qc.push_back(za);
}
qe.push_back({u,lookup[za],zA*zv[u].zY,0});
}
qY[id].end=qe.size();
}
masks.swap(qc);
if(qe.size()>800000||masks.empty())return;
}
zf(qY,qe,qb);
}
void remix(const qF& qd,double qb,int Qu){
qF zd[2];
int run=1+zq(6),QR=0;
for(int u:qd){
if(!zq(run)) QR^=1;
zd[QR].push_back(u);
}
Qq(zd[0],zd[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qY=back?pre:z1;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zq(i+1)]);
}
qF qd=contract(cover(back),back,unique);
qu(qd);
if(qa.qi>qj) qu(qV(qd,back,0));
}
for(int it=0;qa.qi>qj&&qz()<qb;++it){
if(!q5.empty()){
zK work(q5);
work.zX(min(qb,qz()+.08),12);
if(qa.qi>qj) bandSearch(q5,4,qb);
if(qa.qi>qj&&qz()<qb)
Qp(q5,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q5,qb,0);
}
if(qa.qi<=qj)return;
qF qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q0=back?z1[u]:pre[u];
if(!q0.empty()) qt[u]=q0[zq(q0.size())];
}
qF qd=contract(qt,back,unique);
qu(qd);
for(int dir=0;dir<2;++dir){
qF qX=qV(qd,dir,0);
qu(qX);
if(qa.qi<=qj)return;
if(!qX.empty()&&qz()<qb){
zK repair(qX);
repair.zX(min(qb,qz()+.04),8);
}
}
}
}
qF bundles(const qF& Qd,double jitter,bool inverse){
struct Block{
qF qd;
int rel,Qb;
double center;
bitset<qA> in,qS,qc;
};
vector<Block> q6(n);
int zT[qA],Qr[qA];
for(int k=0;k<n;++k){
int u=Qd[k];
zT[u]=u;
Qr[u]=k;
auto& b=q6[u];
b.qd={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qS=q2[u]; b.qc=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zo[u][v].qq/max(1.,Q+88000.*(n-1))-zo[u][v].zt*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qH=Qs(u,v);
double row=out[0]==v&&out.size()>1?Qs(u,out[1]):Qs(u,out[0]);
double col=in[0]==u&&in.size()>1?Qs(in[1],v):Qs(in[0],v);
double zx=qH-.5*(row+col);
double zG=zx+.27*qH+jitter*(z2()-.5);
zG-=.12*abs(Qr[u]-Qr[v])/n;
if(zG>.034) bids.emplace_back(-zG,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zT[u],b=zT[v];
if(a==b)continue;
auto& x=q6[a];auto& y=q6[b];
int len=x.qd.size(),sz=len+y.qd.size();
if(sz>30||x.qd.back()!=u||y.qd.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto z1=(x.qc|y.qc)&~all;
if((pre&z1).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z1.count())});
if(lo>hi)continue;
for(int z:y.qd) zT[z]=a;
x.qd.insert(x.qd.end(),y.qd.begin(),y.qd.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qS=pre;x.qc=z1;
x.center+=y.center;
y.qd.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q6[a];
if(b.qd.empty())continue;
double k=b.center/b.qd.size();
double place=.75*k+.25*(b.rel+b.Qb+b.qd.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qF hint;
for(auto [t,a]:sorted){
auto& qd=q6[a].qd;
hint.insert(hint.end(),qd.begin(),qd.end());
}
return qV(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qA][qA];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qq);
double out[qA]={},in[qA]={};
auto w=[&](int u,int v){
Link z=zo[u][v];return z.qq*denom-z.zt*rho;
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
double qm=heat/n;
int Qi[qA]={},Zc=0;
qF qG=ans;
double qS=qa.q9();
static float qs[qA][qA];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qA][qA];
vector<pair<int,int>> touched;
auto zz=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qr[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qr[u][v]=0;qs[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qG[k-1],v=qG[k];
if(!qr[u][v])touched.push_back({u,v});
qr[u][v]+=.064/n;qs[u][v]=w(u,v)-qr[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zV=0,q4=6;
zK QE(ans);
double QC=0;
while(qz()<stop){
double rent=0;
if(QW>1){
qS=QE.value.q9()-QC;
rent=(QW-1)*zn*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zK r=QE;
double zZ=QC,z9=0;
qF branch;
double zR=-1e90;
double zw=qa.q9();
++tries;++qy;
int op=0;
double ticket=z2()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zq(q4);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zq(2);
double zr=qm*(.3+z2())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zq(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zL[list[zq(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zq(n+1-l);
if(zq(2))cut+=l;
}
for(int z=op==1?2+zq(14):0;z>0;--z){
int k=1+zq(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qj+qj/800;
r.qx=3;
if(QW>1||(!narrow&&zq(8))){
struct Q9{
zK r;
int Ql;
double qx;
};
struct Pick{
zM m;Sol v;
int qc,who,u,vv;
double qH,tax;
};
vector<Q9> qR,QD;
qR.reserve(10);QD.reserve(10);
qR.push_back({QE,cut,QC});
double QV=.81+.14*z2();
int Qj=4+zq(4);
static int Qa[qA][qA];
for(int z=0;z<min(Qw,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qo=qS-.24/n;
for(int j=0;j<int(qR.size());j++){
auto& qE=qR[j];auto& p=qE.r;
int k=qE.Ql;
Qa[p.at(k-1)][p.at(k)]=qy;
double zc=p.value.q9()-qE.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qy)return;
zg Qe=mode==0?0:zP(p.ze[b]-p.ze[a],p.ze[d]-p.ze[b]);
if(mode&&p.value.qi+Qe>qj)return;
double q=zc+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qe*zn;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qe-QE.value.qi);
if(val+.3*zr<=qo)return;
val+=.3*zr*z2();
if(val<=qo)return;
int zL=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zL=r;break;}
if(zL<num&&val<=top[zL].qH)return;
zM mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qe,p.value.qe+zo[l][y]+zo[m][t]+zo[h][x]-zo[l][x]-zo[m][y]-zo[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qx+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zL==num)num=min(num+1,Qj);
while(zL&&top[zL-1].qH<val){top[zL]=top[zL-1];zL--;}
top[zL]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qo=top[num-1].qH;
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
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qR[p.who].r,p.qc,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qH=p.v.q9()-p.tax-rent*(p.v.qi-QE.value.qi);
if(qH>max(zR,qS-.16/n)){zR=qH;branch=row.qI;z9=p.tax;}
}
if(qa.q9()>zw+1e-12)break;
qR.swap(QD);
}
}else
for(int t=0;t<Qw&&qz()<stop;t++){
zM qk{};
Sol qX;
double high=-1e9,zs=-(t?.62:.48)/n;
int qc=-1;
double zb=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zM QT{};
double bias=.019/n;
auto qO=[&](zM m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zx=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zx+=qs[z][x]-qs[y][u];
else zx+=qs[z][r.qI[b]]+qs[r.qI[c-1]][x]-qs[y][r.qI[b]]-qs[r.qI[c-1]][u];
zB X=r.ze[b]-r.ze[a],Y=r.ze[c]-r.ze[b],Z=r.ze[d]-r.ze[c];
zg dc=zP(X,Y+Z)+zP(Y,Z);
zg qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qq=zx-zn*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qq<=zs)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qy)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qI[b]]==qy||ban[r.qI[c-1]][x]==qy)return;
check(z,r.qI[b],a+d-c);check(r.qI[c-1],x,a+d-b);
}
double ql=qq+min(floorGap,weak)*credit+zr*z2();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zb){
third=qv;qv=zb;zb=ql;QT=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zq(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zc)return;
Qi[i]=Zc;zb=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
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
if(zb>-1e8){
double merit=zb+min(bias,.23*(zb-qv+(close?0:zb-third)));
if(merit>high){
high=merit;qk=QT;qX=ins;qc=send;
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
for(int k:{qk.Q0,qk.Q5,qk.QL,qk.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qr[r.at(k-1)][r.at(k)];};
zZ-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,qX);
zZ+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.q9()>zw+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.q9()-zZ>zR&&r.value.q9()-zZ>qS-.175/n){
zR=r.value.q9()-zZ;z9=zZ;branch=r.qI;
}
if(r.value.q9()<zw-1./n)break;
cut=qc;
}
if(!qh&&tries%87==0)zC(ans,r.qI,zq(2),stop);
bool win=qa.q9()>zw+1e-12;
if(win){zV=0;q4=max(6,q4-2);}
else if(++zV%84==0)q4=min(19,q4+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zR>qS?2:.28);
if(win||zV>=340){
if(zV>=340||touched.size()>30)reset();
zV=0;qG=ans;QE=zK(ans);QC=zz(ans);qS=qa.q9()-QC;
}else if(zR+z9>zw-.86/n&&zR>qS+drift*log(z2())){
qG=move(branch);qS=zR;QC=z9;QE=zK(qG);
}
if(zV&&zV%21==0){
for(int z=0;z<1+q4/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zq(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zz(qG);qS=QE.value.q9()-QC;
}
}
reset();
}
void search(){
if(QI()){Qn=true;return;}
const double hard=zH-.015;
double qf=min(hard,max(qz()+.75,zH*.35));
if(!qh) QB(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zm))qf=min(qf,qz()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qz()>=qf)return;
QQ();
if(qh){
qu(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zm){
for(int t=0;t<3&&!Qn&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qq);
qu(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qq==denom)break;
}
}
}
if(Qn)return;
zK Zb(ans);
Zb.zX(min(qf,qz()+.14),16);
if(zm&&qh) zI(min(qf,qz()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zR=!qh&&z3<75*n;
qF Qh=q5;
if(!qh&&z5.qi<qj-qj/200){
for(int q3=0;q3<4&&qz()<qf*.13;++q3){
qF qd=bundles(q3<2?q5:ans,.02+q3*.019,q3%2);
if(eval(qd).qi>qj)continue;
zK zu(qd);
qu(qd);
zu.zX(min(qf,qz()+.023),5);
zC(ans,zu.qI,q3%2,min(qf,qz()+.012));
}
}
double QX=qa.q9();
int zV=0;
for(int qp=0;qz()<qf;++qp){
if(qa.q9()>QX+1e-8){QX=qa.q9();zV=0;}
else ++zV;
if(zV>=5&&qz()>.94&&(n<=68||z3<=9*n))break;
bool qW=!zm&&z5.qi>=qj-qj/200;
if(zR&&!qW&&qz()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qj=min(qp%3==0?620:470,148000/n);
qF zu=Qp(ans,w,Qj,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zu).qi<=qj){
zK tune(zu);
tune.zX(min(qf,qz()+.03),5);
}
}
if(!qh&&qz()<qf){
int w=qW?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qW?.25:.12)));
}
if(qW&&!qh&&qz()<qf){
int qC=qp%3==0?14:qp%3==1?21:10;
int qn=min(520,106000/n);
Qp(qp%3==0?q5:ans,qC,qn,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qp&&!qh){
double qb=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zm&&qh&&qp) zI(min(qf,qz()+.15));
qF old=ans;
qF qd=ans;
if(qp%4==2&&(qW||qh||qp>4)){
qF qv=(!qW&&!qh)?
bundles(q5,.1,zq(2)):qV(q5,zq(2),.6+z2()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qu(qv);
qd=move(qv);
} else if(qW) qd=q5;
}
if(qp&&qh&&qp%3==1){
qF qv=matching(max(1,Q+qa.qe.qq),zm?0.:5.,.02*z2(),min(qf,qz()+.12));
if(eval(qv).qi<=qj){
qu(qv);
qd=move(qv);
}
}
zK work(move(qd));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zm&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qh) slice*=.45;
if(zR&&!qW) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qz()+slice),qp);
if(!qh&&qz()<qf){
double qb=min(qf,qz()+.050);
zC(ans,work.qI,qp&1,qb);
zC(ans,Qh,!(qp&1),qb);
zC(ans,old,qp&1,qb);
Qh=work.qI;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zK polish(ans);
polish.zX(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qi<=qj)Zf(zH-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
