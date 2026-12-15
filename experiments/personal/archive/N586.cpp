#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zf = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qw = 501;
constexpr zf INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q0 = Clock::now();
double zL = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q0).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zb(int count){ return (uint64_t(rng())*count)>>32; }
double z3(){ return (rng()+0.5)/4294967296.; }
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
zf qV(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zf value=0;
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
} zu;
struct Link{
int qs=0,zx=0;
Link operator+(Link b) const{ return{qs+b.qs,zx+b.zx}; }
Link operator-(Link b) const{ return{qs-b.qs,zx-b.zx}; }
};
struct zA{
zf zz=0,zK=0;
zA operator+(zA b) const{ return{zz+b.zz,zK+b.zK}; }
zA operator-(zA b) const{ return{zz-b.zz,zK-b.zK}; }
};
zf zS(zA a,zA b){ return b.zz*a.zK-a.zz*b.zK; }
int n,Q,Lo[qw],Hi[qw];
zf qj,zl;
double zp;
zA zs[qw];
Link zt[qw][qw];
qE pre[qw],z2[qw],topo;
bitset<qw> q5[qw],succs[qw];
bool qh=true,zr=true;
struct Sol{
zf qi=INF;
Link qe;
double ze() const{
return log(max(1e-100,double(Q+qe.qs))) - qi*zp - qe.zx*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return ze()>qv.ze()+1e-13;
}
};
Sol qa,z6;
qE ans,q9;
bool readProblem(){
n=zu.qV();
if(n<1||n>=qw)return false;
zf Q4=zu.qV();
qj=zu.qV();
zp=1./qj;
for(int i=0;i<n;++i){
Q+=zu.qV(true);
zs[i]={zu.qV(),zu.qV()};
zl+=Q4*zs[i].zK+zu.qV()*zs[i].zz;
if(zS(zs[i],zs[0])) zr=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zt[i][j].qs=zu.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zt[i][j].zx=zu.qV(true);
int m=zu.qV();
qh=(m==0);
while (m--){
int u=zu.qV()-1,v=zu.qV()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qT(n);
for(int u=0;u<n;++u){
Lo[u]=zu.qV()-1;
Hi[u]=zu.qV()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qT[u]=pre[u].size();
if(!qT[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q5[u].count()));
for(int v:z2[u]){
q5[v]|=q5[u];
q5[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);
if(!--qT[v]) topo.push_back(v);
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
Sol value{zl,{}};
zf context=0;
bitset<qw> Qi;
int q1=n;
for(int k=0;k<n;++k){
int u=qb[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qi+=context*zs[u].zK;
context+=zs[u].zz;
value.qe=value.qe+zt[q1][u];
q1=u;
}
return value;
}
void qR(const qE& qb){
Sol v=eval(qb);
if(v.qi<z6.qi){
z6=v;
q9=qb;
}
if(v.beats(qa)){
qa=v;
ans=qb;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qK(n),qx(n),q8(all+1);
vector<zf> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qx[i]|=1<<u;
}
for(int qq=1;qq<=all;++qq)
q8[qq]=q8[qq&(qq-1)]+zs[__builtin_ctz(qq)].zz;
tail[all]=0;
for(int qq=all-1;qq>=0;--qq){
for(int s=qx[__builtin_popcount(qq)]&~qq;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qK[u]&~qq))
tail[qq]=min(tail[qq],tail[qq|(1<<u)]+q8[qq]*zs[u].zK);
}
}
qE zD;
int qq=0;
for(int k=0;k<n;++k){
for(int s=qx[k]&~qq;s;s&=s-1){
int u=__builtin_ctz(s),qd=qq|(1<<u);
if(!(qK[u]&~qq)&&tail[qq]==tail[qd]+q8[qq]*zs[u].zK){
zD.push_back(u);
qq=qd;
break;
}
}
}
qR(zD);
if(n>11)return false;
zD.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z5,Sol cur,int qP)->void{
if((++calls&4095)==0&&qz()>zL*.55) done=false;
if(!done)return;
if(z5==all){
if(cur.beats(qa)) qR(zD);
return;
}
for(int s=qx[zD.size()]&~z5;s;s&=s-1){
int u=__builtin_ctz(s),qd=z5|(1<<u);
zf qi=cur.qi+q8[z5]*zs[u].zK;
if(qK[u]&~z5||qi+tail[qd]>qj)continue;
zD.push_back(u);
visit(visit,qd,{qi,cur.qe+zt[qP][u]},u);
zD.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zl,{}},n);
return done;
}
qE qX(const qE& hint,bool qg,double focus){
vector<int> Qc(n),rel(n),QE(n),qT(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qc[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qT[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,q7=0;i<n;++i){
q7+=QE[i];
QE[i]=i+1-q7;
}
qE result;
int q1=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qT[u]||rel[u]>i||Qc[u]>bound)continue;
Link zR=qg?zt[u][q1]:zt[q1][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qs/qn-rho*zR.zx)+.04*z3());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qT[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qT[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
q1=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qr(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qb[v]!=qA){
Qb[v]=qA;
if(qr[v]<0||self(self,qr[v],qA)){
qr[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qr;
}
qE contract(qE qr,bool qg,bool& unique){
vector<zA> size(zs,zs+n);
vector<qE> za(n);
for(int i=0;i<n;++i) za[i]={i};
qE qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!za[v].empty()){
zf zC=u<0?0:zS(size[u],size[v]);
if(u<0||(qg?zC>0:zC<0)){
u=v;
tie=false;
} else if(!zC) tie=true;
}
if(tie) unique=false;
auto& dest=qr[u]<0?qW:za[qr[u]];
dest.insert(dest.end(),za[u].begin(),za[u].end());
za[u].clear();
if(qr[u]>=0) size[qr[u]]=size[qr[u]]+size[u];
for(int& p:qr) if(p==u) p=qr[u];
}
if(qg) reverse(qW.begin(),qW.end());
return qW;
}
void Qp(const qE& a,const qE& b,double zo,int Qu){
if(a.empty()||b.empty()||qz()>=zo)return;
const qE* zj[2]={&a,&b};
int QS[qw],where[qw],qK[qw]={};
int count[2]={int(a.size()),int(b.size())};
zf zz[2][qw]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zj[s])[j];
QS[u]=s;
where[u]=j;
zz[s][j+1]=zz[s][j]+zs[u].zz;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qK[u]=max(qK[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,q7=(count[0]+1)*stride;
struct Step{ zf qJ; int u,to; };
struct Cell{
zf low=INF;
Step move[2];
int qT=0;
};
vector<Cell> grid(q7);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zE=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zj[s])[index],to=at+(s?1:stride);
if(zE<Lo[u]||zE>Hi[u]||qK[u]>zE-index||grid[to].low==INF)continue;
zf qu=zs[u].zK*(zz[0][i]+zz[1][j])+grid[to].low;
state.low=min(state.low,qu);
state.move[state.qT++]={qu,u,to};
}
for(int k=0;k<state.qT;++k) state.move[k].qJ-=state.low;
}
}
if(grid[0].low==INF)return;
zf Qv=qj-zl-grid[0].low;
qE qb;
for(int at=0;at!=q7-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qJ!=0];
qb.push_back(move.u);
at=move.to;
}
qR(qb);
if(Qv<0)return;
vector<array<double,2>> value(q7);
double zJ=1,low=1,high=0;
for(int it=0;it<Qu&&qz()<zo;++it){
double qn=max(1,Q+qa.qe.qs);
auto zR=[&](int u,int v){ return zt[u][v].qs/qn-zt[u][v].zx*rho; };
for(int at=q7-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qT;++k){
const Step& x=cell.move[k];
const auto& zg=grid[x.to];
double future=zg.qT ? -1e100:0.;
for(int h=0;h<zg.qT;++h)
future=max(future,zR(x.u,zg.move[h].u)+value[x.to][h]);
value[at][k]=future-zJ*x.qJ*zp;
}
}
int q1=n;
zf qM=Qv;
qb.clear();
bool constrained=false;
for(int at=0;at!=q7-1;){
auto& cell=grid[at];
int k=0;
if(cell.qT==2){
k=value[at][1]+zR(q1,cell.move[1].u)>value[at][0]+zR(q1,cell.move[0].u);
if(cell.move[k].qJ>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qJ;
q1=x.u;
qb.push_back(q1);
at=x.to;
}
qR(qb);
if(constrained) low=zJ;
else if(zJ>1) high=zJ;
else if(Q+qa.qe.qs==qn)break;
else continue;
zJ=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zq,const qE& qd){
int a[3][qw],l[3]={},id[qw],at[qw],need[qw][3]={};
zf sum[3][qw]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zq[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zs[u].zz;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zK=1;
for(int pass=0;pass<9&&qz()<zL*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zL*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zf t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zt[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qs/qn-e.zx*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zs[u].zz)*zs[u].zK*zp*zK;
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
if(r.qi>qj){zK*=10;continue;}
if(zK>1)return false;
if(qn==Q+r.qe.qs)return true;
qn=max(1,Q+r.qe.qs);
}
return false;
}
double qL[2][qw],QR=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double q1){
double QY[2][qw]={};
for(int h=0;h<Qu&&qz()<q1;h++){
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
void braid(qE zq,const qE& qd,int qB,double zK,double qc,bool rev,double Q2){
int m=zq.size();
if(m<2||m>96||qz()>=qc)return;
int nx[qw],id[qw],Qc[qw],Qn[qw],Qs[qw]={};
qE zj[96];
zA suf[qw];
for(int i=0;i<m;i++){
auto& l=zj[i];
for(int u=zq[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q1=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q1;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zA a=zs[u];if(rev)swap(a.zK,a.zz);
suf[u]=suf[q1]+a;Qs[u]=Qs[q1]+1;q1=u;
}
}
static zf D[qw][qw],qJ[qw][qw];
static double link[qw][qw];
double qn=max(1,Q+max(qa.qe.qs,60000*(n-1)));
zf zi=zl;
for(int i=0;i<m;i++)for(int u:zj[i]){
zi+=(suf[u].zz-suf[nx[u]].zz)*suf[nx[u]].zK;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zj[i].size())-1;a>=0;a--)for(int b=int(zj[j].size())-1;b>=0;b--){
int u=zj[i][a],v=zj[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q5[x])[y]||Qn[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zz-suf[nx[x]].zz)*suf[y].zK;
};
zf x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qJ[u][v]=x-z;qJ[v][u]=y-z;
}
zi+=D[zj[i][0]][zj[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zt[v][u]:zt[u][v];
link[u][v]=e.qs/qn-e.zx*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?q5[j][i]:q5[i][j])||Qn[i]+1>Qc[j]||Qn[j]>Qc[i]+1?0.:link[i][j];},.175,6,qc);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qL[0][i]+qL[1][j]);
}
static double A[qw][qw],Z[qw][qw],P[qw][qw];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qJ[x][y]*zp*n*zK;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:q5[p])[q]||Qn[p]+1>Qc[q]||Qn[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zj[i].size())-1;a>=0;a--)for(int b=int(zj[j].size())-1;b>=0;b--){
int u=zj[i][a],v=zj[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qP,q1;zf qu;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Q9{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qP,u;};
vector<Record> hist;hist.reserve(2*qB*n);
State first{};first.alt=nil;first.top={0,-1,n,zi};
for(int i=0;i<m;i++)first.Qz[i]=zj[i][0];
vector<State> qU(1,first),zT;
int size=1;while(size<2*m*qB)size*=2;
vector<int> qA(size,-1),who(size);
vector<Q9> buf;buf.reserve(m*qB);
uint64_t QN[qw],zy=67438199;
for(int i=0;i<n;i++){zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;QN[i]=zy;}
double Zd=zK*zp;
double bias[qw];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q2/n;
for(int k=0;k<n;k++){
if(qz()>qc)return;
buf.clear();
for(int s=0;s<int(qU.size());s++){
const auto& p=qU[s];auto a=p.Qz;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qg!=-1||Qc[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zf c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qJ[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qu+c<=qj?p.top.val+link[p.top.q1][u]:-1e90;
double y=p.alt.qu+c<=qj?p.alt.val+link[p.alt.q1][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zd+bias[u]-hold,q.qP,u,q.qu+c};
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
zT.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zT[j];
t=qU[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qP,e->q1});e->qP=hist.size()-1;
}
}
qU.swap(zT);
}
for(auto e:{qU[0].top,qU[0].alt})if(e.val>-1e80){
qE qb;
for(int k=e.qP;k>=0;k=hist[k].qP)qb.push_back(hist[k].u);
if(!rev)reverse(qb.begin(),qb.end());
qR(qb);
}
}
bool QH(){
qE ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qX(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qE qr=cover();
qE qd(n,-1),zq;
for(int u=0;u<n;++u){
if(qr[u]<0) zq.push_back(u);
else qd[qr[u]]=u;
}
if(zq.size()==1)return qa.qi<=qj;
if(zq.size()==3&&weave(zq,qd))return true;
int z4=0;
for(int u=0;u<n;u++)z4+=Hi[u]-Lo[u];
if(zq.size()>=4&&int(zq.size())<=min(96,max(24,n/6))&&z4>60*n){
int m=zq.size();
int qB=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zq,qd,z?qB:qB/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zq.size()==2){
qE zj[2];
for(int s=0;s<2;++s)
for(int u=zq[s];u>=0;u=qd[u]) zj[s].push_back(u);
Qp(zj[0],zj[1],min(zL*.65,qz()+.25),22);
}
if(zr)return false;
qE z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zL*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qr;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q3=back?z2[u]:pre[u];
for(int p:q3){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qE qb=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qb[i]]=i;
Sol v=eval(qb);
qR(qb);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qX(qb,back,0));
qR(qX(qb,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zS(zs[x],zs[y])>0;});
qR(qX(ql,false,0));
qR(qX(ql,true,0));
return false;
}
bool Qm=false;
qE matching(double qn,double zK,double noise,double qc,const vector<qE>& pieces={}){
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
auto qu=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qu(u,v)=1e10;continue;}
if(q4){
Link e=zt[pieces[u].back()][pieces[v].front()];
qu(u,v)=rho*e.zx-e.qs/qn;
continue;
}
double w=rho*zt[u][v].zx-zt[u][v].qs/qn;
if(u<n&&v<n){
if(q5[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zK*max(0LL,-zS(zs[u],zs[v]))*zp;
}
qu(u,v)=w+noise*z3()/n;
}
vector<int> qO(m,-1),qd(m,-1),qP(m);
vector<double> zm(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zw=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zd=-1;
double QJ=0;
while (u!=-1){
double zi=u==QG?0:QJ-qu(u,qd[u])+zm[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zi+qu(u,j)-zm[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qP[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&qO[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zw+1e-12)return false;
QJ=qF[v];
done[v]=1;
zd=v;
u=qO[v];
}
for(int j=0;j<m;++j) if(done[j]) zm[j]+=qF[j]-QJ;
while (zd>=0){
u=qP[zd];
qO[zd]=u;
swap(qd[u],zd);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qc)return{};
if(!augment(row))return{};
}
if(zr&&zK==0&&noise==0&&qn==Q+qa.qe.qs){
double internal=0;
if(q4) for(auto& qb:pieces) for(int i=1;i<int(qb.size());++i){
Link e=zt[qb[i-1]][qb[i]];
internal+=rho*e.zx-e.qs/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q8=[&](auto&& dfs,int Qw)->void{
if(qz()>=qc||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qu(i,qd[i]);
double Q1=log(qn)-1.+Q/qn-sum-z6.qi*zp;
if(Q1<=qa.ze()+1e-12)return;
vector<int> cycle;
bitset<qw> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qi[u];u=qd[u]){
Qi.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q1);
qR(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=qO;
auto oldPotential=zm;
int QM=0;
for(int u:cycle){
if(qz()>=qc||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=qO[v]=-1;
forbidden[u*m+v]=1;
double zw=qu(u,v)-zm[v]+Q1-qa.ze();
if(augment(u,zw)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
qO=oldOwner;
zm=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q8(Q8,0);
if(complete&&!q4&&leafBound<=qa.ze()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z7(m,-1);
int zn=0;
for(int i=0;i<m;++i) if(z7[i]<0){
for(int j=i;z7[j]<0;j=qd[j]) z7[j]=zn;
++zn;
}
priority_queue<Join> Q3;
auto qS=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qd[u],y=qd[v];
Q3.push({qu(u,y)+qu(v,x)-qu(u,x)-qu(v,y),u,v,x,y});
};
if(zn>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qS(u,v);
while (zn>1){
if(qz()>=qc||Q3.empty())return{};
auto [loss,u,v,x,y]=Q3.top();
Q3.pop();
if(z7[u]==z7[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qd[u],qd[v]);
--zn;
for(int i=0;i<m;++i){ qS(u,i);qS(v,i); }
}
return expand(qd);
}
void zM(double qc){
if(n<12)return;
vector<double> z8(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qc;++iter){
double qn=max(1,Q+qa.qe.qs);
int size=min(n-1,25+zb(min(n,120)));
int center=zb(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(zt[u][v].qs/qn-rho*zt[u][v].zx);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z3();
switch (iter%4){
case 0: z+=3.*zR(u,v);break;
case 1: z-=2.*max({zR(u,pivot),zR(pivot,u),zR(v,pivot),zR(pivot,v)});break;
case 2: z+=zR(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z8[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z8[a]<z8[b];});
bitset<qw> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qR(matching(qn,0.,0.,min(qc,qz()+.014),QO));
}
}
struct Node{
zf zz,zY;
int begin,end;
};
struct Edge{
int u,to;
zf qJ;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.ze()+1e-11;
}
void zk(vector<Node>& q0,vector<Edge>& qe,double qc,bool qN=false,bool full=false){
auto QL=[&](const qE& zD,zf=INF){
if(qN) qR(qE(zD.rbegin(),zD.rend()));
else qR(zD);
};
int end=q0.size()-1;
q0[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qG=q0[i];
int qR=qG.begin;
for(int j=qG.begin;j<qG.end;++j){
Edge x=qe[j];
if(q0[x.to].zY==INF)continue;
x.qJ+=q0[x.to].zY;
qG.zY=min(qG.zY,x.qJ);
qe[qR++]=x;
}
qG.end=qR;
for(int j=qG.begin;j<qG.end;++j) qe[j].qJ-=qG.zY;
}
if(q0[0].zY>=INF)return;
const zf Qk=qj-zl-q0[0].zY;
qE qb;
qb.reserve(n);
for(int i=0;i!=end;){
int e=q0[i].begin;
while (qe[e].qJ) ++e;
qb.push_back(qe[e].u);
i=qe[e].to;
}
QL(qb,qj-Qk);
if(Qk<0)return;
vector<zf> QF(q0.size(),INF);
QF[0]=0;
int z5=0;
for(int i=0;i<end;++i){
auto& qG=q0[i];
int begin=qG.begin;
qG.begin=z5;
if(QF[i]<=Qk) for(int j=begin;j<qG.end;++j){
Edge x=qe[j];
zf qu=QF[i]+x.qJ;
if(qu>Qk)continue;
QF[x.to]=min(QF[x.to],qu);
qe[z5++]=x;
}
qG.end=z5;
}
qe.resize(z5);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zf lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qs);
auto zH=[&](int u,int v){
if(qN) swap(u,v);
return zt[u][v].qs/qn-rho*zt[u][v].zx;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qc;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qc)return;
const auto& qG=q0[i];
for(int j=qG.begin;j<qG.end;++j){
Edge& x=qe[j];
const auto& dest=q0[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zH(x.u,qe[p].u));
x.value=qk-lambda*zp*x.qJ;
}
}
lambdaUsed=lambda;
int prevJob=n;
zf zQ=0;
double qs=0;
for(int i=0;i!=end;){
const Node& qG=q0[i];
int zF=qG.begin;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zH(prevJob,qe[p].u);
if(d>qk){qk=d;zF=p;}
}
const auto& x=qe[zF];
zQ+=x.qJ;
qs+=zH(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zf left=Qk;
qb.clear();
int q1=n;
for(int i=0;i!=end;){
const Node& qG=q0[i];
int zF=-1;
double qk=-1e80;
for(int p=qG.begin;p<qG.end;++p){
double d=qe[p].value+zH(q1,qe[p].u);
if(d>qk&&qe[p].qJ<=left){
qk=d;
zF=p;
}
}
auto& x=qe[zF];
qb.push_back(x.u);
left-=x.qJ;
q1=x.u;
i=x.to;
}
QL(qb,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+qs
+zp*(double(Qk)-qj-lambda*zQ+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Qk&&(lambda==1||zQ==Qk) &&
qn!=max(1,Q+qa.qe.qs)&&pass<4){
qn=max(1,Q+qa.qe.qs);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Qk){
lo=lambda; lowGain=qs; lowCost=zQ;
} else{
hi=lambda; highGain=qs; highCost=zQ;
if(lambda==1||zQ==Qk)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qc||Qk==0||qn<=1)return;
const double q2=log(qn)-1.+Q/qn-(qj-Qk)*zp;
double zd=qa.ze()-q2;
struct Label{ double zH; zf money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qb.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qG,int qP,zf cash,double qC)->void{
if((++calls&2047)==0&&(qz()>=qc||calls>=350000)){
stop=true;
return;
}
if(qG==end){
if(qC>zd+1e-12){
QL(qb);
zd=qa.ze()-q2;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q0[qG].begin;p<q0[qG].end;++p){
const Edge& x=qe[p];
if(x.qJ>cash)continue;
double value=zH(qP,x.u)+x.value;
if(qC+value+(lambda-1)*cash*zp<=zd+1e-12)continue;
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
zf rest=cash-x.qJ;
double zI=qC+zH(qP,x.u)-x.qJ*zp;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zH>=zI){dominated=true;break;}
if(z.money<=rest&&z.zH<=zI) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zI,rest,first[p]});
first[p]=int(labels.size())-1;
qb.push_back(x.u);
go(go,x.to,x.u,rest,zI);
qb.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QB(double qc){
using Set=bitset<qw>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qB=0;
for(int u=0;u<n;++u) qB+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qB);
}
if(peak>32&&n>20){
qE qr=cover();
if(count(qr.begin(),qr.end(),-1)>4)return;
}
struct Prefix{ Set z5; uint64_t key; };
uint64_t hashes[qw];
uint64_t zy=913187;
for(int u=0;u<n;++u){
zy^=zy<<13;zy^=zy>>7;zy^=zy<<17;
hashes[u]=zy;
}
vector<Prefix> qU(1),zT;
vector<Node> q0(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int zi=0;
for(int k=0;k<n;++k){
qE qM;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QT=q0.size();
for(const auto& p:qU){
if((zi&255)==0&&(qz()>qc||qe.size()>680000||q0.size()>240000))return;
q0[zi].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z5[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z5[u]||(q5[u]&~p.z5).any())continue;
if(++branches>30)return;
Set add=p.z5;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&zT[table[h]].z5!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zT.size()>=25000)return;
qA[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
q0.push_back({q0[zi].zz+zs[u].zz,INF,0,0});
}
qe.push_back({u,QT+table[h],q0[zi].zz*zs[u].zK,0});
}
q0[zi].end=int(qe.size());
++zi;
}
if(zT.empty())return;
qU.swap(zT);
}
if(qz()<qc&&qU.size()==1) zk(q0,qe,qc,false,true);
}
struct zP{
int Q0,Q5,QK,end;
};
struct zO{
qE qI;
int zE[qw];
zA qZ[qw];
Sol value;
double qy=0;
zf Qk;
explicit zO(qE zD):qI(move(zD)),value(eval(qI)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zE[u]=k;
qZ[k+1]=qZ[k]+zs[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q7(zP m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zE[v]>=b&&zE[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zE[v]>=b&&zE[v]<c)return false;
}
int QP=(d-c)-(b-a);
if(QP>0){
for(int k=b;k<c;++k) if(k+QP>Hi[qI[k]])return false;
} else if(QP<0){
for(int k=b;k<c;++k) if(k+QP<Lo[qI[k]])return false;
}
return true;
}
double test(zP m,double qo,Sol& qH,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qo;
zf Qf=0;
if(!zr){
zA left=qZ[b]-qZ[a],middle=qZ[c]-qZ[b],right=qZ[d]-qZ[c];
Qf=zS(left,middle+right)+zS(middle,right);
}
zf qi=value.qi+Qf;
if(qi>Qk)return qo;
int Qz=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zC=zt[Qz][u]+zt[y][tail]-zt[Qz][x]-zt[v][tail];
if(b==c) zC=zC+zt[v][x]-zt[y][u];
else{
int f=qI[b],l=qI[c-1];
zC=zC+zt[v][f]+zt[l][x]-zt[y][f]-zt[l][u];
}
double charge=Qf*zp+rho*zC.zx;
if(qi>qj||value.qi>qj)
charge+=qy*zp*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zi=Q+value.qe.qs;
double gainChange=0;
if(zC.qs){
if(zi>0&&zi+zC.qs>0){
double r=double(zC.qs)/zi;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zC.qs>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QI&&!Q7(m)))return qo;
qH={qi,value.qe+zC};
return deltaScore;
}
void apply(zP m,Sol qH){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qH;
if(value.beats(qa)||value.qi<z6.qi) qR(qI);
}
void zZ(double qc,int sweeps){
Qk=max(qj,value.qi);
qy=value.qi>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qc;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zb(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qc)return;
double qo=1e-13;
Sol qH;
zP qk{};
auto consider=[&](zP m){
Sol zI;
double d=test(m,qo,zI);
if(d>qo){
qo=d;
qk=m;
qH=zI;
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
apply(qk,qH);
Qk=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qw],inE[qw];
void QQ(){
int z4=0;for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
pr=z4>=70*n&&n>50&&qz()<1.14;
if(pr&&!zr&&qj>=z6.qi&&qj-z6.qi<=qj/82)
QR=clamp(.047*qj/(qj-z6.qi+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qn=max(qn*.8,double(Q+qa.qe.qs));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zS(zs[i],zs[j])>0;});
int loc[qw];
zA cum[qw];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zs[s[i]];}
static float ql[qw][qw];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zt[i][j].zx-zt[i][j].qs/qn;
if(!zr){
zA p=zs[i]+zs[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zS(zs[s[k]],p)>0) l=k+1;
else h=k;
}
zf d=zS(zs[s[a]],cum[l]-cum[a+1])+zS(cum[b]-cum[l],zs[s[b]]);
if(loc[i]>loc[j])d+=zS(zs[j],zs[i]);
z+=d*zp*.95*QR;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return q5[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q5[j]).any()?0.:-double(ql[i][j]);},zr?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qL[0][i]+qL[1][j]);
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
zP propose(const zO& qb){
int i=zb(n),j=0;
unsigned kind=zb(16);
if(kind<8){
int u=qb.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zb(wanted.size()),zb(wanted.size()));
j=qb.zE[wanted[z8]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zb(kind>=6?min(33,n):7);
if(zb(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zb(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zb(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z4=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zb(min(z4/2,8));
int right=zb(2)?left:1+zb(min(z4-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zb(min(z4-1,12));
int k=zb(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zO& r,double temp){
int i=zb(n);
int len=1;
if(zb(3)) len+=zb(min(n-i,zb(3)?4:14));
int e=i+len;
const qE& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zE[p]<i) lo=max(lo,r.zE[p]+1);
for(int s:z2[u]) if(r.zE[s]>=e) hi=min(hi,r.zE[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qs);
auto zR=[&](int a,int b){
return zt[a][b].qs*slope-zt[a][b].zx*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zA load=r.qZ[e]-r.qZ[i];
double zc[qw];
zf spare=r.Qk-r.value.qi;
zc[i]=insert(r.at(i-1),r.at(e));
double qk=zc[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zf qu=zS(r.qZ[i]-r.qZ[j],load);
zc[j]=qu<=spare?insert(r.at(j-1),u)-qu*zp:-1e80;
qk=max(qk,zc[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zf qu=zS(load,r.qZ[j+len]-r.qZ[e]);
zc[j]=qu<=spare?insert(u,r.at(j+len))-qu*zp:-1e80;
qk=max(qk,zc[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zc[j]+9*temp>qk) sum+=exp((zc[j]-qk)/temp);
zc[j]=sum;
}
int j=lower_bound(zc+lo,zc+hi+1,z3()*sum)-zc;
if(j==i||j>hi)return;
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol qH;
if(r.test(m,-1e50,qH,true)>-1e50) r.apply(m,qH);
}
void zG(qE a,qE b,bool qg,double qc){
if(a==b||qz()>=qc)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qw],ib[qw];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qU(1,{0,0}),qd;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(12*n);
qe.reserve(20*n);
q0.push_back({0,INF,0,0});
int index[qw]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qc)return;
int q2=q0.size();
qd.clear();
for(auto Q6:qU){
int x=Q6.x,y=Q6.y;
q0[at].begin=int(qe.size());
auto extend=[&](int u){
int zE=qg?n-1-k:k;
if(zE<Lo[u]||zE>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zA q6=zs[u];
if(qg) swap(q6.zz,q6.zK);
if(index[i]<q2){
index[i]=int(q0.size());
q0.push_back({q0[at].zz+q6.zz,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q0[at].zz*q6.zK,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q0[at++].end=int(qe.size());
}
if(qd.empty())return;
qU.swap(qd);
}
zk(q0,qe,qc,qg);
}
void bridge(zO& r,double temp){
int k=zb(n),u=r.qI[k];
bool qg=zb(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zb(adj.size()),zb(adj.size()))],j=r.zE[v];
if(qg) swap(k,j);
if(j==k+1)return;
zP qk{};
Sol pick;
double zL=temp*log(z3());
auto qS=[&](zP m){
Sol val;
double d=r.test(m,zL,val);
if(d>zL){zL=d;qk=m;pick=val;}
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
qS({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qS({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qS({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qS({j,k+1-h,k+1-h,k+1});
}
}
if(qk.end) r.apply(qk,pick);
}
void Za(zO& qW,double qc,int qp){
double begin=qz();
if(qc<=begin)return;
bool qY=!zr&&z6.qi>=qj-qj/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zr&&qh) heat*=.48;
if(!zr&&qh&&!qp) heat=.094/n;
if(!qY&&!zr&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qW.qI;
qW.Qk=qY&&qp%3!=0?qj+qj/500:qj;
for(;;){
double t=(qz()-begin)/(qc-begin);
if(t>=1.)break;
double temp=heat*exp((qY||zr?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qY){
qE qa=ans;
zG(qa,qW.qI,qp&1,min(qc,qz()+.006));
zG(checkpoint,qW.qI,!(qp&1),min(qc,qz()+.006));
checkpoint=qW.qI;
nextJoin+=.16;
}
qW.qy=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zO(ans);
if(t>.83) qW.Qk=qj;
if(!qY&&!zr){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QV(qW,temp*.92);
}
for(int q6=0,q7=qY||zr?1024:448;q6<q7;++q6){
zP move=propose(qW);
if(!move.end)continue;
Sol qH;
double zw=temp*log(z3());
if(qW.test(move,zw,qH)>zw) qW.apply(move,qH);
}
}
}
qE Qo(qE ref,int qD,int qB,bool qN,double zK,
double bias,double qc,bool zV=false){
using zN=uint64_t;
if(qz()>=qc||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qw],rel[qw],Qc[qw];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qN?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qD,qN?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qs);
auto worth=[&](int u,int v){
const Link& e=qN?zt[v][u]:zt[u][v];
return n*(e.qs/qn-rho*e.zx);
};
double row[qw]={},col[qw]={};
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
struct Ze{int u,zh;};
struct End{double qC;int u,zh;};
struct Group{zN qq;End qk,qv;};
vector<Ze> history;
history.reserve(2*qB*n);
vector<Group> qm,qd;
const End empty{-1e80,n,-1};
qm.push_back({(zN(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qB*(4*qD+8)) size*=2;
vector<int> QZ(size,-1),qA(size,-1);
vector<zN> keys(size);
qd.reserve(qB*(qD+2));
vector<Node> q0;
vector<Edge> qe;
struct Proposal{int from,u,zg;};
vector<Proposal> list;
vector<int> zW;
int Qd=0;
if(zV){
q0.reserve(n*qB+1);
q0.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qB*4));
list.reserve(qB*(qD+2));
zW.resize(qB*(qD+2)+1);
}
const double Zd=(qN?-1.:1.)*n*zK*zp;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qc)return{};
int left=k-qD,right=min(n-1,k+qD);
zN need[64]={},zo[64]={},released=0;
zN full=(zN(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zN(1)<<p;
zo[max(0,Qc[u]-k)]|=zN(1)<<p;
for(int a:(qN?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zN(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zo[d]|=zo[d-1];
qd.clear();
list.clear();
for(const Group& g:qm){
zN z1=full&~g.qq;
zN qx=z1&released;
if(!(g.qq&1)) qx&=1;
for(int d=0;d<qD&&qx;++d){
zN Ql=z1&zo[d];
if(__builtin_popcountll(Ql)>=d+1){qx&=Ql;break;}
}
if(!qx)continue;
const double* a=&q4[g.qk.u*(n+1)];
const double* b=&q4[g.qv.u*(n+1)];
zA crossed;
while (qx){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zN bit=zN(1)<<p;
z1^=bit;
if(qx&bit){
qx^=bit;
if(!(need[p]&~g.qq)){
double s=g.qk.qC+a[u],t=g.qv.qC+b[u];
double value=max(s,t)-Zd*zS(crossed,zs[u]);
if(k==n-1) value+=q4[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zh:g.qv.zh};
zN zg=(g.qq|bit)>>1;
int h=int((zg*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qd[QZ[h]].qq!=zg) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zg;
QZ[h]=int(qd.size());
qd.push_back({zg,end,empty});
} else{
auto& e=qd[QZ[h]];
if(end.qC>e.qk.qC){e.qv=e.qk;e.qk=end;}
else if(end.qC>e.qv.qC) e.qv=end;
}
if(zV) list.push_back({Qd+int(&g-qm.data()),u,QZ[h]});
}
}
crossed=crossed+zs[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qB){
nth_element(qd.begin(),qd.begin()+qB,qd.end(),
[](const Group& a,const Group& b){return a.qk.qC>b.qk.qC;});
if(zV){
zN Qe=(zN(1)<<qD)-1;
for(int i=qB;i<int(qd.size());++i) if(qd[i].qq==Qe){
swap(qd[i],qd[qB-1]);
break;
}
}
qd.resize(qB);
}
if(zV){
int q2=q0.size();
q0.resize(q2+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zN key=qd[i].qq;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zW[QZ[h]]=q2+i;
}
int it=0;
for(int j=Qd;j<q2;++j){
Node& qG=q0[j];
qG.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zg];
if(to<0)continue;
int u=x.u;
zA q6=zs[u];
if(qN) swap(q6.zz,q6.zK);
q0[to].zz=qG.zz+q6.zz;
qe.push_back({u,to,qG.zz*q6.zK,0});
}
qG.end=qe.size();
}
Qd=q2;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zh});
e.zh=int(history.size())-1;
};
save(g.qk);
if(g.qv.qC>-1e75) save(g.qv);
}
qm.swap(qd);
}
qE qb;
for(int i=qm[0].qk.zh;i>=0;i=history[i].zh) qb.push_back(history[i].u);
if(!qN) reverse(qb.begin(),qb.end());
qR(qb);
if(zV&&qz()<qc) zk(q0,qe,qc,qN);
return qb;
}
void bandSearch(qE zi,int w,double qc){
if(qz()>=qc||zi.empty())return;
vector<Node> q0;
vector<Edge> qe;
q0.reserve(65536);
qe.reserve(230000);
q0.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qw],qK[qw];
for(int k=0;k<n;++k) where[zi[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qc)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zi[j];
int qq=0;
for(int p:pre[u]) if(where[p]>=left) qq|=1<<(where[p]-left);
qK[j-left]=qq;
}
int nextLayer=q0.size();
qd.clear();
unsigned qx=0;
for(int i=max(0,left);i<=right;++i){
int u=zi[i];
if(Lo[u]<=k&&k<=Hi[u]) qx|=1u<<(i-left);
}
for(int qq:masks){
int id=startLayer++;
q0[id].begin=qe.size();
zf zz=q0[id].zz;
unsigned q3=(qq&1)?qx&~qq:qx&1;
for(;q3;q3&=q3-1){
int j=__builtin_ctz(q3);
if(qK[j]&~qq)continue;
int u=zi[left+j],zg=(qq|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zg)>>w)>(w==7?2:1))continue;
if(lookup[zg]<nextLayer){
lookup[zg]=q0.size();
q0.push_back({zz+zs[u].zz,INF,0,0});
qd.push_back(zg);
}
qe.push_back({u,lookup[zg],zz*zs[u].zK,0});
}
q0[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zk(q0,qe,qc);
}
void remix(const qE& qb,double qc,int Qu){
qE zj[2];
int run=1+zb(6),QS=0;
for(int u:qb){
if(!zb(run)) QS^=1;
zj[QS].push_back(u);
}
Qp(zj[0],zj[1],qc,Qu);
}
void rescue(double qc){
for(int k=0;k<90&&qz()<qc&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q0=back?pre:z2;
for(int u:topo){
auto& qe=q0[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zb(i+1)]);
}
qE qb=contract(cover(back),back,unique);
qR(qb);
if(qa.qi>qj) qR(qX(qb,back,0));
}
for(int it=0;qa.qi>qj&&qz()<qc;++it){
if(!q9.empty()){
zO work(q9);
work.zZ(min(qc,qz()+.08),12);
if(qa.qi>qj) bandSearch(q9,4,qc);
if(qa.qi>qj&&qz()<qc)
Qo(q9,14+it%3*5,160,it%2,1e11,0.,min(qc,qz()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qz()<qc;++t) remix(q9,qc,0);
}
if(qa.qi<=qj)return;
qE qr(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q3=back?z2[u]:pre[u];
if(!q3.empty()) qr[u]=q3[zb(q3.size())];
}
qE qb=contract(qr,back,unique);
qR(qb);
for(int dir=0;dir<2;++dir){
qE qH=qX(qb,dir,0);
qR(qH);
if(qa.qi<=qj)return;
if(!qH.empty()&&qz()<qc){
zO repair(qH);
repair.zZ(min(qc,qz()+.04),8);
}
}
}
}
qE bundles(const qE& Qe,double jitter,bool inverse){
struct Block{
qE qb;
int rel,Qc;
double center;
bitset<qw> in,qP,qd;
};
vector<Block> za(n);
int qO[qw],Qq[qw];
for(int k=0;k<n;++k){
int u=Qe[k];
qO[u]=u;
Qq[u]=k;
auto& b=za[u];
b.qb={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qP=q5[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zt[u][v].qs/max(1.,Q+88000.*(n-1))-zt[u][v].zx*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qC=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zC=qC-.5*(row+col);
double zJ=zC+.27*qC+jitter*(z3()-.5);
zJ-=.12*abs(Qq[u]-Qq[v])/n;
if(zJ>.034) bids.emplace_back(-zJ,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=qO[u],b=qO[v];
if(a==b)continue;
auto& x=za[a];auto& y=za[b];
int len=x.qb.size(),sz=len+y.qb.size();
if(sz>30||x.qb.back()!=u||y.qb.front()!=v||(x.qP&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qP|y.qP)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qb) qO[z]=a;
x.qb.insert(x.qb.end(),y.qb.begin(),y.qb.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qP=pre;x.qd=z2;
x.center+=y.center;
y.qb.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=za[a];
if(b.qb.empty())continue;
double k=b.center/b.qb.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qb.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qb=za[a].qb;
hint.insert(hint.end(),qb.begin(),qb.end());
}
return qX(hint,inverse,0);
}
void Zf(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qw][qw];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qs);
double out[qw]={},in[qw]={};
auto w=[&](int u,int v){
Link z=zt[u][v];return z.qs*denom-z.zx*rho;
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
int z4=0; for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
bool narrow=z4<n*100;
double qn=heat/n;
int Qi[qw]={},Zc=0;
qE qm=ans;
double qP=qa.ze();
static float qu[qw][qw];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qu[i][j]=w(i,j);
static float qt[qw][qw];
vector<pair<int,int>> touched;
auto q7=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qt[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qt[u][v]=0;qu[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qm[k-1],v=qm[k];
if(!qt[u][v])touched.push_back({u,v});
qt[u][v]+=.064/n;qu[u][v]=w(u,v)-qt[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q8=6;
zO Qt(ans);
double QC=0;
while(qz()<stop){
double rent=0;
if(QR>1){
qP=Qt.value.ze()-QC;
rent=(QR-1)*zp*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zO r=Qt;
double z0=QC,Qa=0;
qE branch;
double zU=-1e90;
double zB=qa.ze();
++tries;++qA;
int op=0;
double ticket=z3()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zb(q8);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zb(2);
double zv=qn*(.3+z3())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zb(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zE[list[zb(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zb(n+1-l);
if(zb(2))cut+=l;
}
for(int z=op==1?2+zb(14):0;z>0;--z){
int k=1+zb(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qk=qj+qj/800;
r.qy=3;
if(tries%277==62&&n>=56&&qz()+.041<stop){
auto mobile=[&](){
qE block[8],spine;
int qO[qw],place[qw],cnt=6+zb(3);
fill(qO,qO+n,-1);
int zd=clamp(cut,0,n-1);
for(int i=0;i<cnt;i++){
double qC=-1.e80;int a=0,b=0;
for(int qH=0;qH<21;qH++){
int zE=qH%3?zd:zb(n);
int lo=max(0,zE-zb(4)),hi=min(n,zE+1+zb(4));
bool okay=true;
for(int j=lo;j<hi;j++)if(qO[qm[j]]!=-1)okay=false;
if(!okay)continue;
int u=Qt.at(lo-1),v=Qt.at(hi);
double d=loss(u,qm[lo])+loss(qm[hi-1],v)-.6*loss(u,v)+z3()*.18/n;
if(qH%3)d+=.10/n;
if(d>qC)qC=d,a=lo,b=hi;
}
if(a==b)return;
for(int j=a;j<b;j++)block[i].push_back(qm[j]),qO[qm[j]]=i;
const auto& adj=zb(2)?outE[qm[b-1]]:inE[qm[a]];
zd=adj.empty()?zb(n):Qt.zE[adj[zb(min(5,int(adj.size())))]];
}
zf qZ[qw]={};
for(int x:qm)if(qO[x]<0){
place[x]=spine.size();
spine.push_back(x);qZ[spine.size()]=qZ[spine.size()-1]+zs[x].zz;
}
int m=spine.size(),all=1<<cnt;
int need[8]={},before[8]={},req[qw]={},lo[8]={},hi[8];
zA sum[8],q7[256];int size[256]={};
for(int i=0;i<cnt;i++){
hi[i]=n;
for(int j=0;j<int(block[i].size());j++){
int u=block[i][j];sum[i]=sum[i]+zs[u];
lo[i]=max(lo[i],Lo[u]-j);hi[i]=min(hi[i],Hi[u]-j);
for(int v:pre[u]){
if(qO[v]<0)before[i]=max(before[i],place[v]+1);
else if(qO[v]!=i)need[i]|=1<<qO[v];
}
}
}
for(int t=0;t<m;t++)for(int v:pre[spine[t]])if(qO[v]>=0)req[t]|=1<<qO[v];
for(int s=1;s<all;s++){
int j=__builtin_ctz(s);
size[s]=size[s&(s-1)]+block[j].size();
q7[s]=q7[s&(s-1)]+sum[j];
}
int stride=cnt+1;
vector<unsigned char> qr((m+1)*all*stride,255);
double dp[2][256][9];
for(auto& row:dp)for(int i=0;i<all;i++)fill(row[i],row[i]+stride,-1.e80);
dp[0][0][cnt]=0;
double mult=zp*QR;
for(int t=0;t<=m;t++){
if((t&15)==0&&qz()>=stop)return;
for(int qq=0;qq<all;qq++){
int k=t+size[qq];
double value=(qZ[t]+q7[qq].zz)*mult;
auto &row=dp[t&1][qq];
auto relax=[&](int j,int dest,int qd,int u,zf zK){
auto &to=dp[qd&1][dest][j];
double qk=-1.e80;int zF=-1;
for(int r=0;r<=cnt;r++)if(row[r]>-1.e70){
int q1=r<cnt?block[r].back():(t?spine[t-1]:n);
double g=row[r]+w(q1,u);
if(g>qk)qk=g,zF=r;
}
double s=qk-value*zK;
if(zF>=0&&s>to){
to=s;qr[(qd*all+dest)*stride+j]=zF;
}
};
if(t<m&&(req[t]&~qq)==0&&Lo[spine[t]]<=k&&k<=Hi[spine[t]])relax(cnt,qq,t+1,spine[t],zs[spine[t]].zK);
for(int body=(all-1)^qq;body;body&=body-1){
int i=__builtin_ctz(body);
if(lo[i]<=k&&hi[i]>=k&&before[i]<=t&&!(need[i]&~qq))
relax(i,qq|(1<<i),t,block[i][0],sum[i].zK);
}
}
if(t<m)for(int s=0;s<all;s++)fill(dp[t&1][s],dp[t&1][s]+stride,-1.e80);
}
for(int r=0;r<=cnt;r++)if(dp[m&1][all-1][r]>-1.e70){
int t=m,qq=all-1,u=r;
qE qb;
while(t||qq){
int qP=qr[(t*all+qq)*stride+u];
if(qP==255)return;
if(u==cnt)qb.push_back(spine[--t]);
else{qb.insert(qb.end(),block[u].rbegin(),block[u].rend());qq^=1<<u;}
u=qP;
}
reverse(qb.begin(),qb.end());qR(qb);
}
};
mobile();
}
if(QR>1||(!narrow&&zb(8))){
struct Q9{
zO r;
int Ql;
double qy;
};
struct Pick{
zP m;Sol v;
int qd,who,u,vv;
double qC,tax;
};
vector<Q9> qU,QD;
qU.reserve(10);QD.reserve(10);
qU.push_back({Qt,cut,QC});
double QW=.81+.14*z3();
int Qj=4+zb(4);
static int Qb[qw][qw];
for(int z=0;z<min(Qw,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qo=qP-.24/n;
for(int j=0;j<int(qU.size());j++){
auto& qG=qU[j];auto& p=qG.r;
int k=qG.Ql;
Qb[p.at(k-1)][p.at(k)]=qA;
double zi=p.value.ze()-qG.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qA)return;
zf Qf=mode==0?0:zS(p.qZ[b]-p.qZ[a],p.qZ[d]-p.qZ[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=zi+qu[l][y]+qu[m][t]+qu[h][x]-qu[l][x]-qu[m][y]-qu[h][t]-Qf*zp;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qf-Qt.value.qi);
if(val+.3*zv<=qo)return;
val+=.3*zv*z3();
if(val<=qo)return;
int zE=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zE=r;break;}
if(zE<num&&val<=top[zE].qC)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q7(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zt[l][y]+zt[m][t]+zt[h][x]-zt[l][x]-zt[m][y]-zt[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qG.qy+qt[l][y]+qt[m][t]+qt[h][x]-qt[l][x]-qt[m][y]-qt[h][t];
if(zE==num)num=min(num+1,Qj);
while(zE&&top[zE-1].qC<val){top[zE]=top[zE-1];zE--;}
top[zE]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qo=top[num-1].qC;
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
add(p.zE[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
add(1+p.zE[v],false);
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
int i=p.zE[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
int i=p.zE[u]+1;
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
if(zr)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qU[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qC=p.v.ze()-p.tax-rent*(p.v.qi-Qt.value.qi);
if(qC>max(zU,qP-.16/n)){zU=qC;branch=row.qI;Qa=p.tax;}
}
if(qa.ze()>zB+1e-12)break;
qU.swap(QD);
}
}else
for(int t=0;t<Qw&&qz()<stop;t++){
zP qk{};
Sol qH;
double high=-1e9,zw=-(t?.62:.48)/n;
int qd=-1;
double zh=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zP QU{};
double bias=.019/n;
auto qS=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zC=qu[l][u]+qu[y][q]-qu[l][x]-qu[z][q];
if(b==c)zC+=qu[z][x]-qu[y][u];
else zC+=qu[z][r.qI[b]]+qu[r.qI[c-1]][x]-qu[y][r.qI[b]]-qu[r.qI[c-1]][u];
zA X=r.qZ[b]-r.qZ[a],Y=r.qZ[c]-r.qZ[b],Z=r.qZ[d]-r.qZ[c];
zf dc=zS(X,Y+Z)+zS(Y,Z);
zf qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qs=zC-zp*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qs<=zw)return;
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
double ql=qs+min(floorGap,weak)*credit+zv*z3();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zh){
third=qv;qv=zh;zh=ql;QU=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zb(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Zc)return;
Qi[i]=Zc;zh=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qz=r.at(a-1),tail=r.at(b);
int x=r.qI[a],y=r.qI[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qI[b+k-1]]>a+k-1)break;
qS({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qz]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qI[a-k]]<b-k)break;
qS({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qI[a+k]]>a)continue;
qS({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qI[b-k-1]]<b-1)continue;
qS({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qS({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qS({a,a+2,b,b+2});
if(!close){qS({a,a+1,b,b+2});qS({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qS({a,a+1,b,b+i});
qS({a,a+2,b,b+i});
if(b-a>i){qS({a,a+i,b,b+1});qS({a,a+i,b,b+i});}
}
}
}
}
if(zh>-1e8){
double merit=zh+min(bias,.23*(zh-qv+(close?0:zh-third)));
if(merit>high){
high=merit;qk=QU;qH=ins;qd=send;
zw=max(zw,high-bias-floorGap*credit-zv);
}
}
};
++Zc;
int rad=narrow?17:close?7:zb(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zE[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zE[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q0,qk.Q5,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qk;
auto qy=[&](int k){return qt[r.at(k-1)][r.at(k)];};
z0-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(qk,qH);
z0+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.ze()>zB+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.ze()-z0>zU&&r.value.ze()-z0>qP-.175/n){
zU=r.value.ze()-z0;Qa=z0;branch=r.qI;
}
if(r.value.ze()<zB-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zG(ans,r.qI,zb(2),stop);
bool win=qa.ze()>zB+1e-12;
if(win){zX=0;q8=max(6,q8-2);}
else if(++zX%84==0)q8=min(19,q8+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zU>qP?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qm=ans;Qt=zO(ans);QC=q7(ans);qP=qa.ze()-QC;
}else if(zU+Qa>zB-.86/n&&zU>qP+drift*log(z3())){
qm=move(branch);qP=zU;QC=Qa;Qt=zO(qm);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q8/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zb(n-1),u=qm[j-1],v=qm[j];
double s=(.04/n+loss(u,v))/(1+30*n*qt[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=q7(qm);qP=Qt.value.ze()-QC;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zL-.015;
double qf=min(hard,max(qz()+.75,zL*.35));
if(!qh) QB(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zr))qf=min(qf,qz()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qz()>=qf)return;
QQ();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zr){
for(int t=0;t<3&&!Qm&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qs);
qR(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qs==denom)break;
}
}
}
if(Qm)return;
zO Zb(ans);
Zb.zZ(min(qf,qz()+.14),16);
if(zr&&qh) zM(min(qf,qz()+.65));
int z4=0;
for(int u=0;u<n;++u) z4+=Hi[u]-Lo[u];
bool zU=!qh&&z4<75*n;
qE Qh=q9;
if(!qh&&z6.qi<qj-qj/200){
for(int q6=0;q6<4&&qz()<qf*.13;++q6){
qE qb=bundles(q6<2?q9:ans,.02+q6*.019,q6%2);
if(eval(qb).qi>qj)continue;
zO zy(qb);
qR(qb);
zy.zZ(min(qf,qz()+.023),5);
zG(ans,zy.qI,q6%2,min(qf,qz()+.012));
}
}
double QX=qa.ze();
int zX=0;
for(int qp=0;qz()<qf;++qp){
if(qa.ze()>QX+1e-8){QX=qa.ze();zX=0;}
else ++zX;
if(zX>=5&&qz()>.94&&(n<=68||z4<=9*n))break;
bool qY=!zr&&z6.qi>=qj-qj/200;
if(zU&&!qY&&qz()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qj=min(qp%3==0?620:470,148000/n);
qE zy=Qo(ans,w,Qj,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zy).qi<=qj){
zO tune(zy);
tune.zZ(min(qf,qz()+.03),5);
}
}
if(!qh&&qz()<qf){
int w=qY?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qY?.25:.12)));
}
if(qY&&!qh&&qz()<qf){
int qD=qp%3==0?14:qp%3==1?21:10;
int qB=min(520,106000/n);
Qo(qp%3==0?q9:ans,qD,qB,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qp&&!qh){
double qc=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qc;++k) remix(ans,qc,qY?10:2);
}
if(zr&&qh&&qp) zM(min(qf,qz()+.15));
qE old=ans;
qE qb=ans;
if(qp%4==2&&(qY||qh||qp>4)){
qE qv=(!qY&&!qh)?
bundles(q9,.1,zb(2)):qX(q9,zb(2),.6+z3()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qR(qv);
qb=move(qv);
} else if(qY) qb=q9;
}
if(qp&&qh&&qp%3==1){
qE qv=matching(max(1,Q+qa.qe.qs),zr?0.:5.,.02*z3(),min(qf,qz()+.12));
if(eval(qv).qi<=qj){
qR(qv);
qb=move(qv);
}
}
zO work(move(qb));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zr&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qh) slice*=.45;
if(zU&&!qY) slice*=.68;
double reserve=qh?0.:.10;
Za(work,min(qf-reserve,qz()+slice),qp);
if(!qh&&qz()<qf){
double qc=min(qf,qz()+.050);
zG(ans,work.qI,qp&1,qc);
zG(ans,Qh,!(qp&1),qc);
zG(ans,old,qp&1,qc);
Qh=work.qI;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zO polish(ans);
polish.zZ(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zf(zL-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
