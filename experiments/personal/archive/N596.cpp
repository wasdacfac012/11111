#include <bits/stdc++.h>
using namespace std;
namespace routing{
using za = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qC = 501;
constexpr za INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zJ = 4.30;
double qz(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zn(int count){ return (uint64_t(rng())*count)>>32; }
double z9(){ return (rng()+0.5)/4294967296.; }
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
za qT(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
za value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qd();
}
if(!QN)return value;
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
int qs=0,zw=0;
Link operator+(Link b) const{ return{qs+b.qs,zw+b.zw}; }
Link operator-(Link b) const{ return{qs-b.qs,zw-b.zw}; }
};
struct zy{
za zu=0,zI=0;
zy operator+(zy b) const{ return{zu+b.zu,zI+b.zI}; }
zy operator-(zy b) const{ return{zu-b.zu,zI-b.zI}; }
};
za zR(zy a,zy b){ return b.zu*a.zI-a.zu*b.zI; }
int n,Q,Lo[qC],Hi[qC];
za qk,zi;
double zm;
zy zc[qC];
Link zq[qC][qC];
qE pre[qC],z2[qC],topo;
bitset<qC> qZ[qC],succs[qC];
bool qh=true,zp=true;
struct Sol{
za qi=INF;
Link qe;
double q9() const{
return log(max(1e-100,double(Q+qe.qs))) - qi*zm - qe.zw*rho;
}
bool beats(const Sol& qw) const{
if(qi==INF)return false;
if(qi>qk||qw.qi>qk)return qi<qw.qi;
return q9()>qw.q9()+1e-13;
}
};
Sol qa,z6;
qE ans,q5;
bool readProblem(){
n=zr.qT();
if(n<1||n>=qC)return false;
za Q5=zr.qT();
qk=zr.qT();
zm=1./qk;
for(int i=0;i<n;++i){
Q+=zr.qT(true);
zc[i]={zr.qT(),zr.qT()};
zi+=Q5*zc[i].zI+zr.qT()*zc[i].zu;
if(zR(zc[i],zc[0])) zp=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].qs=zr.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zq[i][j].zw=zr.qT(true);
int m=zr.qT();
qh=(m==0);
while (m--){
int u=zr.qT()-1,v=zr.qT()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qR(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qT()-1;
Hi[u]=zr.qT()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qR[u]=pre[u].size();
if(!qR[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qZ[u].count()));
for(int v:z2[u]){
qZ[v]|=qZ[u];
qZ[v].set(u);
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
Sol eval(const qE& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
za context=0;
bitset<qC> z3;
int q7=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||z3[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!z3[v])return{};
z3.set(u);
value.qi+=context*zc[u].zI;
context+=zc[u].zu;
value.qe=value.qe+zq[q7][u];
q7=u;
}
return value;
}
void qO(const qE& qc){
Sol v=eval(qc);
if(v.qi<z6.qi){
z6=v;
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
vector<int> qJ(n),qx(n),q4(all+1);
vector<za> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qx[i]|=1<<u;
}
for(int qq=1;qq<=all;++qq)
q4[qq]=q4[qq&(qq-1)]+zc[__builtin_ctz(qq)].zu;
tail[all]=0;
for(int qq=all-1;qq>=0;--qq){
for(int s=qx[__builtin_popcount(qq)]&~qq;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qq))
tail[qq]=min(tail[qq],tail[qq|(1<<u)]+q4[qq]*zc[u].zI);
}
}
qE zB;
int qq=0;
for(int k=0;k<n;++k){
for(int s=qx[k]&~qq;s;s&=s-1){
int u=__builtin_ctz(s),qd=qq|(1<<u);
if(!(qJ[u]&~qq)&&tail[qq]==tail[qd]+q4[qq]*zc[u].zI){
zB.push_back(u);
qq=qd;
break;
}
}
}
qO(zB);
if(n>11)return false;
zB.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z5,Sol cur,int qS)->void{
if((++calls&4095)==0&&qz()>zJ*.55) done=false;
if(!done)return;
if(z5==all){
if(cur.beats(qa)) qO(zB);
return;
}
for(int s=qx[zB.size()]&~z5;s;s&=s-1){
int u=__builtin_ctz(s),qd=z5|(1<<u);
za qi=cur.qi+q4[z5]*zc[u].zI;
if(qJ[u]&~z5||qi+tail[qd]>qk)continue;
zB.push_back(u);
visit(visit,qd,{qi,cur.qe+zq[qS][u]},u);
zB.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qE qV(const qE& hint,bool qg,double focus){
vector<int> Qd(n),rel(n),QE(n),qR(n),z8(n);
for(int k=0;k<n;++k){
int u=hint[k];
z8[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qd[u]=qg?n-1-Lo[u]:Hi[u];
++QE[Qd[u]];
qR[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zC=0;i<n;++i){
zC+=QE[i];
QE[i]=i+1-zC;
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
if(qR[u]||rel[u]>i||Qd[u]>bound)continue;
Link zQ=qg?zq[u][q7]:zq[q7][u];
double bid=-double(z8[u])/n;
if(focus>0)
bid+=focus*(n*(zQ.qs/qm-rho*zQ.zw)+.04*z9());
if(bid>ql){ql=bid;pick=u;}
}
if(pick<0)return{};
qR[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qR[v];
for(int j=i+1;j<Qd[pick];++j) --QE[j];
result.push_back(pick);
q7=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qg=false){
qE qv(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qc[v]!=qA){
Qc[v]=qA;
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
vector<zy> size(zc,zc+n);
vector<qE> q6(n);
for(int i=0;i<n;++i) q6[i]={i};
qE qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q6[v].empty()){
za zA=u<0?0:zR(size[u],size[v]);
if(u<0||(qg?zA>0:zA<0)){
u=v;
tie=false;
} else if(!zA) tie=true;
}
if(tie) unique=false;
auto& dest=qv[u]<0?qU:q6[qv[u]];
dest.insert(dest.end(),q6[u].begin(),q6[u].end());
q6[u].clear();
if(qv[u]>=0) size[qv[u]]=size[qv[u]]+size[u];
for(int& p:qv) if(p==u) p=qv[u];
}
if(qg) reverse(qU.begin(),qU.end());
return qU;
}
void Qr(const qE& a,const qE& b,double zl,int Qv){
if(a.empty()||b.empty()||qz()>=zl)return;
const qE* zf[2]={&a,&b};
int QS[qC],where[qC],qJ[qC]={};
int count[2]={int(a.size()),int(b.size())};
za zu[2][qC]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zf[s])[j];
QS[u]=s;
where[u]=j;
zu[s][j+1]=zu[s][j]+zc[u].zu;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zC=(count[0]+1)*stride;
struct Step{ za qI; int u,to; };
struct Cell{
za low=INF;
Step move[2];
int qR=0;
};
vector<Cell> grid(zC);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zN=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zf[s])[index],to=at+(s?1:stride);
if(zN<Lo[u]||zN>Hi[u]||qJ[u]>zN-index||grid[to].low==INF)continue;
za qr=zc[u].zI*(zu[0][i]+zu[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qR++]={qr,u,to};
}
for(int k=0;k<state.qR;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
za Qw=qk-zi-grid[0].low;
qE qc;
for(int at=0;at!=zC-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qc.push_back(move.u);
at=move.to;
}
qO(qc);
if(Qw<0)return;
vector<array<double,2>> value(zC);
double zH=1,low=1,high=0;
for(int it=0;it<Qv&&qz()<zl;++it){
double qm=max(1,Q+qa.qe.qs);
auto zQ=[&](int u,int v){ return zq[u][v].qs/qm-zq[u][v].zw*rho; };
for(int at=zC-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qR;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qR ? -1e100:0.;
for(int h=0;h<zb.qR;++h)
future=max(future,zQ(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qI*zm;
}
}
int q7=n;
za qM=Qw;
qc.clear();
bool constrained=false;
for(int at=0;at!=zC-1;){
auto& cell=grid[at];
int k=0;
if(cell.qR==2){
k=value[at][1]+zQ(q7,cell.move[1].u)>value[at][0]+zQ(q7,cell.move[0].u);
if(cell.move[k].qI>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qI;
q7=x.u;
qc.push_back(q7);
at=x.to;
}
qO(qc);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qs==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zo,const qE& qd){
int a[3][qC],l[3]={},id[qC],at[qC],need[qC][3]={};
za sum[3][qC]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zc[u].zu;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zI=1;
for(int pass=0;pass<9&&qz()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qz()>zJ*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
za t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &ql=dp[z%M][i];ql=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zq[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qs/qm-e.zw*rho;
if(d>ql){ql=d;from[z][i]=j;}
}
ql-=(t-zc[u].zu)*zc[u].zI*zm*zI;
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
Sol r=eval(q);qO(q);
if(r.qi>qk){zI*=10;continue;}
if(zI>1)return false;
if(qm==Q+r.qe.qs)return true;
qm=max(1,Q+r.qe.qs);
}
return false;
}
double qK[2][qC],QX=1;
bool pr;
template<class F>void QB(F c,double Qy,int Qv,double q7){
double QZ[2][qC]={};
for(int h=0;h<Qv&&qz()<q7;h++){
int a=h&1;
for(int i=0;i<n;i++){
double ql[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QZ[1-a][j];
if(q<=ql[9])continue;
int k=9;
while(k&&q>ql[k-1])ql[k]=ql[k-1],k--;
ql[k]=q;
}
double v=ql[9];
for(int k=8;k>=0;k--)v+=(ql[k]-v)*Qy;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qK,QZ,sizeof QZ);
}
void braid(qE zo,const qE& qd,int qB,double zI,double qb,bool rev,double Q3){
int m=zo.size();
if(m<2||m>96||qz()>=qb)return;
int nx[qC],id[qC],Qd[qC],Qp[qC],Qu[qC]={};
qE zf[96];
zy suf[qC];
for(int i=0;i<m;i++){
auto& l=zf[i];
for(int u=zo[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q7=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q7;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zy a=zc[u];if(rev)swap(a.zI,a.zu);
suf[u]=suf[q7]+a;Qu[u]=Qu[q7]+1;q7=u;
}
}
static za D[qC][qC],qI[qC][qC];
static double link[qC][qC];
double qm=max(1,Q+max(qa.qe.qs,60000*(n-1)));
za ze=zi;
for(int i=0;i<m;i++)for(int u:zf[i]){
ze+=(suf[u].zu-suf[nx[u]].zu)*suf[nx[u]].zI;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qZ[x])[y]||Qp[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zu-suf[nx[x]].zu)*suf[y].zI;
};
za x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
ze+=D[zf[i][0]][zf[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zq[v][u]:zq[u][v];
link[u][v]=e.qs/qm-e.zw*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?qZ[j][i]:qZ[i][j])||Qp[i]+1>Qd[j]||Qp[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qC][qC],Z[qC][qC],P[qC][qC];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zm*n*zI;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:qZ[p])[q]||Qp[p]+1>Qd[q]||Qp[q]>Qd[p]+1)return -1e7;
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
struct End{double val;int qS,q7;za qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qB*n);
State first{};first.alt=nil;first.top={0,-1,n,ze};
for(int i=0;i<m;i++)first.QA[i]=zf[i][0];
vector<State> qu(1,first),zS;
int size=1;while(size<2*m*qB)size*=2;
vector<int> qA(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qB);
uint64_t QO[qC],zx=67438199;
for(int i=0;i<n;i++){zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;QO[i]=zx;}
double Ze=zI*zm;
double bias[qC];
for(int u=0;u<n;u++)bias[u]=log(Qu[u])*Q3/n;
for(int k=0;k<n;k++){
if(qz()>qb)return;
buf.clear();
for(int s=0;s<int(qu.size());s++){
const auto& p=qu[s];auto a=p.QA;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qh!=-1||Qd[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qu[a[id[v]]]>=Qu[v]){ok=false;break;}
if(!ok)continue;
za c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qk?p.top.val+link[p.top.q7][u]:-1e90;
double y=p.alt.qr+c<=qk?p.alt.val+link[p.alt.q7][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qS,u,q.qr+c};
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
if(int(buf.size())>qB){
nth_element(buf.begin(),buf.begin()+qB,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qB);
}
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qu[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q7});e->qS=hist.size()-1;
}
}
qu.swap(zS);
}
for(auto e:{qu[0].top,qu[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qS;k>=0;k=hist[k].qS)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qO(qc);
}
}
bool QH(){
qE qj=topo;
stable_sort(qj.begin(),qj.end(),[](int x,int y){return Hi[x]<Hi[y];});
qO(qV(qj,false,0));
qO(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qk;
if(smallProblem())return true;
qE qv=cover();
qE qd(n,-1),zo;
for(int u=0;u<n;++u){
if(qv[u]<0) zo.push_back(u);
else qd[qv[u]]=u;
}
if(zo.size()==1)return qa.qi<=qk;
if(zo.size()==3&&weave(zo,qd))return true;
int z4=0;
for(int u=0;u<n;u++)z4+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z4>60*n){
int m=zo.size();
int qB=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qz()<1.6;z++){
braid(zo,qd,z?qB:qB/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qE zf[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qd[u]) zf[s].push_back(u);
Qr(zf[0],zf[1],min(zJ*.65,qz()+.25),22);
}
if(zp)return false;
qE z8(n);
for(int k=0;k<n;++k) z8[topo[k]]=k;
for(int mode=0;mode<14&&qz()<zJ*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qv;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?z2[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z8[p]<z8[old]:z8[p]>z8[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z8[qc[i]]=i;
Sol v=eval(qc);
qO(qc);
if(v.qi==qk&&unique)return true;
if(v.qi>qk){
qO(qV(qc,back,0));
qO(qV(qc,!back,0));
}
if(qa.qi<=qk&&mode>=2)break;
}
stable_sort(qj.begin(),qj.end(),[](int x,int y){return zR(zc[x],zc[y])>0;});
qO(qV(qj,false,0));
qO(qV(qj,true,0));
return false;
}
bool Qo=false;
qE matching(double qm,double zI,double noise,double qb,const vector<qE>& pieces={}){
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
Link e=zq[pieces[u].back()][pieces[v].front()];
qr(u,v)=rho*e.zw-e.qs/qm;
continue;
}
double w=rho*zq[u][v].zw-zq[u][v].qs/qm;
if(u<n&&v<n){
if(qZ[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zI*max(0LL,-zR(zc[u],zc[v]))*zm;
}
qr(u,v)=w+noise*z9()/n;
}
vector<int> zV(m,-1),qd(m,-1),qS(m);
vector<double> zj(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zv=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zF=-1;
double QJ=0;
while (u!=-1){
double ze=u==QG?0:QJ-qr(u,qd[u])+zj[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=ze+qr(u,j)-zj[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qS[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zV[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zv+1e-12)return false;
QJ=qF[v];
done[v]=1;
zF=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qF[j]-QJ;
while (zF>=0){
u=qS[zF];
zV[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qz()>=qb)return{};
if(!augment(row))return{};
}
if(zp&&zI==0&&noise==0&&qm==Q+qa.qe.qs){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zq[qc[i-1]][qc[i]];
internal+=rho*e.zw-e.qs/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qx)->void{
if(qz()>=qb||Qx>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q2=log(qm)-1.+Q/qm-sum-z6.qi*zm;
if(Q2<=qa.q9()+1e-12)return;
vector<int> cycle;
bitset<qC> z3;
for(int i=0;i<m;++i) if(!z3[i]){
int size=0;
vector<int> Qz;
for(int u=i;!z3[u];u=qd[u]){
z3.set(u);
++size;
if(!locked[qd[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qO(expand(qd));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zj;
int QN=0;
for(int u:cycle){
if(qz()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zv=qr(u,v)-zj[v]+Q2-qa.q9();
if(augment(u,zv)) dfs(dfs,Qx+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zj=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q2&&leafBound<=qa.q9()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z7(m,-1);
int zk=0;
for(int i=0;i<m;++i) if(z7[i]<0){
for(int j=i;z7[j]<0;j=qd[j]) z7[j]=zk;
++zk;
}
priority_queue<Join> Q4;
auto qP=[&](int u,int v){
if(z7[u]==z7[v])return;
int x=qd[u],y=qd[v];
Q4.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qP(u,v);
while (zk>1){
if(qz()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z7[u]==z7[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z7[v];
for(int& id:z7) if(id==old) id=z7[u];
swap(qd[u],qd[v]);
--zk;
for(int i=0;i<m;++i){ qP(u,i);qP(v,i); }
}
return expand(qd);
}
void zK(double qb){
if(n<12)return;
vector<double> z8(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qz()<qb;++iter){
double qm=max(1,Q+qa.qe.qs);
int size=min(n-1,25+zn(min(n,120)));
int center=zn(n),pivot=ans[center];
auto zQ=[&](int u,int v){return n*(zq[u][v].qs/qm-rho*zq[u][v].zw);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z9();
switch (iter%4){
case 0: z+=3.*zQ(u,v);break;
case 1: z-=2.*max({zQ(u,pivot),zQ(pivot,u),zQ(v,pivot),zQ(pivot,v)});break;
case 2: z+=zQ(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z8[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z8[a]<z8[b];});
bitset<qC> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qO(matching(qm,0.,0.,min(qb,qz()+.014),QP));
}
}
struct Node{
za zu,zY;
int begin,end;
};
struct Edge{
int u,to;
za qI;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qk&&upperLog<=qa.q9()+1e-11;
}
void zh(vector<Node>& qY,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QL=[&](const qE& zB,za=INF){
if(qN) qO(qE(zB.rbegin(),zB.rend()));
else qO(zB);
};
int end=qY.size()-1;
qY[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qp=qY[i];
int qO=qp.begin;
for(int j=qp.begin;j<qp.end;++j){
Edge x=qe[j];
if(qY[x.to].zY==INF)continue;
x.qI+=qY[x.to].zY;
qp.zY=min(qp.zY,x.qI);
qe[qO++]=x;
}
qp.end=qO;
for(int j=qp.begin;j<qp.end;++j) qe[j].qI-=qp.zY;
}
if(qY[0].zY>=INF)return;
const za Ql=qk-zi-qY[0].zY;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qI) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qk-Ql);
if(Ql<0)return;
vector<za> QF(qY.size(),INF);
QF[0]=0;
int z5=0;
for(int i=0;i<end;++i){
auto& qp=qY[i];
int begin=qp.begin;
qp.begin=z5;
if(QF[i]<=Ql) for(int j=begin;j<qp.end;++j){
Edge x=qe[j];
za qr=QF[i]+x.qI;
if(qr>Ql)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z5++]=x;
}
qp.end=z5;
}
qe.resize(z5);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
za lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qs);
auto zE=[&](int u,int v){
if(qN) swap(u,v);
return zq[u][v].qs/qm-rho*zq[u][v].zw;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qz()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qz()>=qb)return;
const auto& qp=qY[i];
for(int j=qp.begin;j<qp.end;++j){
Edge& x=qe[j];
const auto& dest=qY[x.to];
double ql=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
ql=max(ql,qe[p].value+zE(x.u,qe[p].u));
x.value=ql-lambda*zm*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
za zP=0;
double qs=0;
for(int i=0;i!=end;){
const Node& qp=qY[i];
int Qn=qp.begin;
double ql=-1e80;
for(int p=qp.begin;p<qp.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>ql){ql=d;Qn=p;}
}
const auto& x=qe[Qn];
zP+=x.qI;
qs+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
za left=Ql;
qc.clear();
int q7=n;
for(int i=0;i!=end;){
const Node& qp=qY[i];
int Qn=-1;
double ql=-1e80;
for(int p=qp.begin;p<qp.end;++p){
double d=qe[p].value+zE(q7,qe[p].u);
if(d>ql&&qe[p].qI<=left){
ql=d;
Qn=p;
}
}
auto& x=qe[Qn];
qc.push_back(x.u);
left-=x.qI;
q7=x.u;
i=x.to;
}
QL(qc,qk-left);
if(full){
double bound=log(qm)-1.+Q/qm+qs
+zm*(double(Ql)-qk-lambda*zP+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zP<=Ql&&(lambda==1||zP==Ql) &&
qm!=max(1,Q+qa.qe.qs)&&pass<4){
qm=max(1,Q+qa.qe.qs);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zP>Ql){
lo=lambda; lowGain=qs; lowCost=zP;
} else{
hi=lambda; highGain=qs; highCost=zP;
if(lambda==1||zP==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qz()>=qb||Ql==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qk-Ql)*zm;
double zF=qa.q9()-q0;
struct Label{ double zE; za money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qp,int qS,za cash,double qL)->void{
if((++calls&2047)==0&&(qz()>=qb||calls>=350000)){
stop=true;
return;
}
if(qp==end){
if(qL>zF+1e-12){
QL(qc);
zF=qa.q9()-q0;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=qY[qp].begin;p<qY[qp].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zE(qS,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zm<=zF+1e-12)continue;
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
za rest=cash-x.qI;
double zG=qL+zE(qS,x.u)-x.qI*zm;
bool dominated=false;
int *link=&first[p],z3=0;
while (*link>=0&&z3++<32){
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
explore(explore,0,n,Ql,0.);
}
void QC(double qb){
using Set=bitset<qC>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qB=0;
for(int u=0;u<n;++u) qB+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qB);
}
if(peak>32&&n>20){
qE qv=cover();
if(count(qv.begin(),qv.end(),-1)>4)return;
}
struct Prefix{ Set z5; uint64_t key; };
uint64_t hashes[qC];
uint64_t zx=913187;
for(int u=0;u<n;++u){
zx^=zx<<13;zx^=zx>>7;zx^=zx<<17;
hashes[u]=zx;
}
vector<Prefix> qu(1),zS;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int ze=0;
for(int k=0;k<n;++k){
qE qM;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QT=qY.size();
for(const auto& p:qu){
if((ze&255)==0&&(qz()>qb||qe.size()>680000||qY.size()>240000))return;
qY[ze].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z5[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z5[u]||(qZ[u]&~p.z5).any())continue;
if(++branches>30)return;
Set add=p.z5;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&zS[table[h]].z5!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(zS.size()>=25000)return;
qA[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
qY.push_back({qY[ze].zu+zc[u].zu,INF,0,0});
}
qe.push_back({u,QT+table[h],qY[ze].zu*zc[u].zI,0});
}
qY[ze].end=int(qe.size());
++ze;
}
if(zS.empty())return;
qu.swap(zS);
}
if(qz()<qb&&qu.size()==1) zh(qY,qe,qb,false,true);
}
struct zO{
int Q1,Q6,QK,end;
};
struct zM{
qE qH;
int zN[qC];
zy zg[qC];
Sol value;
double qy=0;
za Ql;
explicit zM(qE zB):qH(move(zB)),value(eval(qH)),Ql(qk){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zN[u]=k;
zg[k+1]=zg[k]+zc[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Q8(zO m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zN[v]>=b&&zN[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zN[v]>=b&&zN[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qH[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qH[k]])return false;
}
return true;
}
double test(zO m,double qn,Sol& qX,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
za Qg=0;
if(!zp){
zy left=zg[b]-zg[a],middle=zg[c]-zg[b],right=zg[d]-zg[c];
Qg=zR(left,middle+right)+zR(middle,right);
}
za qi=value.qi+Qg;
if(qi>Ql)return qn;
int QA=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zA=zq[QA][u]+zq[y][tail]-zq[QA][x]-zq[v][tail];
if(b==c) zA=zA+zq[v][x]-zq[y][u];
else{
int f=qH[b],l=qH[c-1];
zA=zA+zq[v][f]+zq[l][x]-zq[y][f]-zq[l][u];
}
double charge=Qg*zm+rho*zA.zw;
if(qi>qk||value.qi>qk)
charge+=qy*zm*(max(0LL,qi-qk)-max(0LL,value.qi-qk));
int ze=Q+value.qe.qs;
double gainChange=0;
if(zA.qs){
if(ze>0&&ze+zA.qs>0){
double r=double(zA.qs)/ze;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zA.qs>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q8(m)))return qn;
qX={qi,value.qe+zA};
return deltaScore;
}
void apply(zO m,Sol qX){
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
if(value.beats(qa)||value.qi<z6.qi) qO(qH);
}
void zZ(double qb,int sweeps){
Ql=max(qk,value.qi);
qy=value.qi>qk?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qz()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zn(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qz()>=qb)return;
double qn=1e-13;
Sol qX;
zO ql{};
auto consider=[&](zO m){
Sol zG;
double d=test(m,qn,zG);
if(d>qn){
qn=d;
ql=m;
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
if(ql.end){
apply(ql,qX);
Ql=max(qk,value.qi);
}
}
}
}
};
vector<int> outE[qC],inE[qC];
void QR(){
int z4=0;for(int i=0;i<n;i++)z4+=Hi[i]-Lo[i];
pr=z4>=70*n&&n>50&&qz()<1.14;
if(pr&&!zp&&qk>=z6.qi&&qk-z6.qi<=qk/82)
QX=clamp(.047*qk/(qk-z6.qi+.001*qk),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qk)qm=max(qm*.8,double(Q+qa.qe.qs));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zR(zc[i],zc[j])>0;});
int loc[qC];
zy cum[qC];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zc[s[i]];}
static float qj[qC][qC];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zq[i][j].zw-zq[i][j].qs/qm;
if(!zp){
zy p=zc[i]+zc[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zR(zc[s[k]],p)>0) l=k+1;
else h=k;
}
za d=zR(zc[s[a]],cum[l]-cum[a+1])+zR(cum[b]-cum[l],zc[s[b]]);
if(loc[i]>loc[j])d+=zR(zc[j],zc[i]);
z+=d*zm*.95*QX;
}
qj[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return qZ[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qZ[j]).any()?0.:-double(qj[i][j]);},zp?.34:.64,15,qz()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)qj[i][j]+=.82*(qK[0][i]+qK[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qZ[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qZ[j]).any())continue;
ranks.emplace_back(qj[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zO propose(const zM& qc){
int i=zn(n),j=0;
unsigned kind=zn(16);
if(kind<8){
int u=qc.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z8=min(zn(wanted.size()),zn(wanted.size()));
j=qc.zN[wanted[z8]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zn(kind>=6?min(33,n):7);
if(zn(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zn(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zn(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z4=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zn(min(z4/2,8));
int right=zn(2)?left:1+zn(min(z4-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zn(min(z4-1,12));
int k=zn(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zM& r,double temp){
int i=zn(n);
int len=1;
if(zn(3)) len+=zn(min(n-i,zn(3)?4:14));
int e=i+len;
const qE& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zN[p]<i) lo=max(lo,r.zN[p]+1);
for(int s:z2[u]) if(r.zN[s]>=e) hi=min(hi,r.zN[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qs);
auto zQ=[&](int a,int b){
return zq[a][b].qs*slope-zq[a][b].zw*rho;
};
auto insert=[&](int a,int b){
return zQ(a,x)+zQ(y,b)-zQ(a,b);
};
zy load=r.zg[e]-r.zg[i];
double q8[qC];
za spare=r.Ql-r.value.qi;
q8[i]=insert(r.at(i-1),r.at(e));
double ql=q8[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
za qr=zR(r.zg[i]-r.zg[j],load);
q8[j]=qr<=spare?insert(r.at(j-1),u)-qr*zm:-1e80;
ql=max(ql,q8[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
za qr=zR(load,r.zg[j+len]-r.zg[e]);
q8[j]=qr<=spare?insert(u,r.at(j+len))-qr*zm:-1e80;
ql=max(ql,q8[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q8[j]+9*temp>ql) sum+=exp((q8[j]-ql)/temp);
q8[j]=sum;
}
int j=lower_bound(q8+lo,q8+hi+1,z9()*sum)-q8;
if(j==i||j>hi)return;
zO m=j<i?zO{j,i,i,e}:zO{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zD(qE a,qE b,bool qg,double qb){
if(a==b||qz()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qC],ib[qC];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qu(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qC]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qz()>=qb)return;
int q0=qY.size();
qd.clear();
for(auto Q7:qu){
int x=Q7.x,y=Q7.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zN=qg?n-1-k:k;
if(zN<Lo[u]||zN>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zy q3=zc[u];
if(qg) swap(q3.zu,q3.zI);
if(index[i]<q0){
index[i]=int(qY.size());
qY.push_back({qY[at].zu+q3.zu,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zu*q3.zI,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qd.empty())return;
qu.swap(qd);
}
zh(qY,qe,qb,qg);
}
void bridge(zM& r,double temp){
int k=zn(n),u=r.qH[k];
bool qg=zn(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zn(adj.size()),zn(adj.size()))],j=r.zN[v];
if(qg) swap(k,j);
if(j==k+1)return;
zO ql{};
Sol pick;
double zJ=temp*log(z9());
auto qP=[&](zO m){
Sol val;
double d=r.test(m,zJ,val);
if(d>zJ){zJ=d;ql=m;pick=val;}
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
qP({i,i+t,j,j+s});
}
}
}
for(int h=1;h<=min(11,i);++h) qP({i-h,i,i,j});
} else{
for(int h=1;h<=min(14,(k-j+2)/2);++h){
qP({j,j+h,j+h,k+1});
if(k+1-j!=2*h) qP({j,k+1-h,k+1-h,k+1});
}
}
if(ql.end) r.apply(ql,pick);
}
void Zb(zM& qU,double qb,int qo){
double begin=qz();
if(qb<=begin)return;
bool qW=!zp&&z6.qi>=qk-qk/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zp&&qh) heat*=.48;
if(!zp&&qh&&!qo) heat=.094/n;
if(!qW&&!zp&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qU.qH;
qU.Ql=qW&&qo%3!=0?qk+qk/500:qk;
for(;;){
double t=(qz()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zp?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qW){
qE qa=ans;
zD(qa,qU.qH,qo&1,min(qb,qz()+.006));
zD(checkpoint,qU.qH,!(qo&1),min(qb,qz()+.006));
checkpoint=qU.qH;
nextJoin+=.16;
}
qU.qy=5+200*t*t*t;
if(t>.83&&qU.value.qi>qk) qU=zM(ans);
if(t>.83) qU.Ql=qk;
if(!qW&&!zp){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QV(qU,temp*.92);
}
for(int q3=0,zC=qW||zp?1024:448;q3<zC;++q3){
zO move=propose(qU);
if(!move.end)continue;
Sol qX;
double zv=temp*log(z9());
if(qU.test(move,zv,qX)>zv) qU.apply(move,qX);
}
}
}
qE Qq(qE ref,int qD,int qB,bool qN,double zI,
double bias,double qb,bool zU=false){
using zL=uint64_t;
if(qz()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qC],rel[qC],Qd[qC];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qN?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qD,qN?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qs);
auto worth=[&](int u,int v){
const Link& e=qN?zq[v][u]:zq[u][v];
return n*(e.qs/qm-rho*e.zw);
};
double row[qC]={},col[qC]={};
for(int q3=0;q3<4&&bias>0;++q3){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q3&1)?b:a,v=(q3&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qN?qZ[v][u]:qZ[u][v]))continue;
double z=worth(u,v)-((q3&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q3&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q2((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q2[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,zd;};
struct End{double qL;int u,zd;};
struct Group{zL qq;End ql,qw;};
vector<Zf> history;
history.reserve(2*qB*n);
vector<Group> qG,qd;
const End empty{-1e80,n,-1};
qG.push_back({(zL(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qB*(4*qD+8)) size*=2;
vector<int> Q0(size,-1),qA(size,-1);
vector<zL> keys(size);
qd.reserve(qB*(qD+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zW;
int Qe=0;
if(zU){
qY.reserve(n*qB+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qB*4));
list.reserve(qB*(qD+2));
zW.resize(qB*(qD+2)+1);
}
const double Ze=(qN?-1.:1.)*n*zI*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qz()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zL need[64]={},zl[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zl[max(0,Qd[u]-k)]|=zL(1)<<p;
for(int a:(qN?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qG){
zL z1=full&~g.qq;
zL qx=z1&released;
if(!(g.qq&1)) qx&=1;
for(int d=0;d<qD&&qx;++d){
zL Qm=z1&zl[d];
if(__builtin_popcountll(Qm)>=d+1){qx&=Qm;break;}
}
if(!qx)continue;
const double* a=&q2[g.ql.u*(n+1)];
const double* b=&q2[g.qw.u*(n+1)];
zy crossed;
while (qx){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zL bit=zL(1)<<p;
z1^=bit;
if(qx&bit){
qx^=bit;
if(!(need[p]&~g.qq)){
double s=g.ql.qL+a[u],t=g.qw.qL+b[u];
double value=max(s,t)-Ze*zR(crossed,zc[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.ql.zd:g.qw.zd};
zL zb=(g.qq|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qd[Q0[h]].qq!=zb) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zb;
Q0[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qL>e.ql.qL){e.qw=e.ql;e.ql=end;}
else if(end.qL>e.qw.qL) e.qw=end;
}
if(zU) list.push_back({Qe+int(&g-qG.data()),u,Q0[h]});
}
}
crossed=crossed+zc[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qB){
nth_element(qd.begin(),qd.begin()+qB,qd.end(),
[](const Group& a,const Group& b){return a.ql.qL>b.ql.qL;});
if(zU){
zL Qf=(zL(1)<<qD)-1;
for(int i=qB;i<int(qd.size());++i) if(qd[i].qq==Qf){
swap(qd[i],qd[qB-1]);
break;
}
}
qd.resize(qB);
}
if(zU){
int q0=qY.size();
qY.resize(q0+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qq;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zW[Q0[h]]=q0+i;
}
int it=0;
for(int j=Qe;j<q0;++j){
Node& qp=qY[j];
qp.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zb];
if(to<0)continue;
int u=x.u;
zy q3=zc[u];
if(qN) swap(q3.zu,q3.zI);
qY[to].zu=qp.zu+q3.zu;
qe.push_back({u,to,qp.zu*q3.zI,0});
}
qp.end=qe.size();
}
Qe=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.ql);
if(g.qw.qL>-1e75) save(g.qw);
}
qG.swap(qd);
}
qE qc;
for(int i=qG[0].ql.zd;i>=0;i=history[i].zd) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qO(qc);
if(zU&&qz()<qb) zh(qY,qe,qb,qN);
return qc;
}
void bandSearch(qE ze,int w,double qb){
if(qz()>=qb||ze.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qC],qJ[qC];
for(int k=0;k<n;++k) where[ze[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qz()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=ze[j];
int qq=0;
for(int p:pre[u]) if(where[p]>=left) qq|=1<<(where[p]-left);
qJ[j-left]=qq;
}
int nextLayer=qY.size();
qd.clear();
unsigned qx=0;
for(int i=max(0,left);i<=right;++i){
int u=ze[i];
if(Lo[u]<=k&&k<=Hi[u]) qx|=1u<<(i-left);
}
for(int qq:masks){
int id=startLayer++;
qY[id].begin=qe.size();
za zu=qY[id].zu;
unsigned q1=(qq&1)?qx&~qq:qx&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qJ[j]&~qq)continue;
int u=ze[left+j],zb=(qq|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=qY.size();
qY.push_back({zu+zc[u].zu,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zu*zc[u].zI,0});
}
qY[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(qY,qe,qb);
}
void remix(const qE& qc,double qb,int Qv){
qE zf[2];
int run=1+zn(6),QS=0;
for(int u:qc){
if(!zn(run)) QS^=1;
zf[QS].push_back(u);
}
Qr(zf[0],zf[1],qb,Qv);
}
void rescue(double qb){
for(int k=0;k<90&&qz()<qb&&qa.qi>qk;++k){
bool back=k%2,unique;
auto& qY=back?pre:z2;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zn(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qO(qc);
if(qa.qi>qk) qO(qV(qc,back,0));
}
for(int it=0;qa.qi>qk&&qz()<qb;++it){
if(!q5.empty()){
zM work(q5);
work.zZ(min(qb,qz()+.08),12);
if(qa.qi>qk) bandSearch(q5,4,qb);
if(qa.qi>qk&&qz()<qb)
Qq(q5,14+it%3*5,160,it%2,1e11,0.,min(qb,qz()+.25),true);
if(qa.qi<=qk)return;
for(int t=0;t<4&&qz()<qb;++t) remix(q5,qb,0);
}
if(qa.qi<=qk)return;
qE qv(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?z2[u]:pre[u];
if(!q1.empty()) qv[u]=q1[zn(q1.size())];
}
qE qc=contract(qv,back,unique);
qO(qc);
for(int dir=0;dir<2;++dir){
qE qX=qV(qc,dir,0);
qO(qX);
if(qa.qi<=qk)return;
if(!qX.empty()&&qz()<qb){
zM repair(qX);
repair.zZ(min(qb,qz()+.04),8);
}
}
}
}
qE bundles(const qE& Qf,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qd;
double center;
bitset<qC> in,qS,qd;
};
vector<Block> q6(n);
int zV[qC],Qs[qC];
for(int k=0;k<n;++k){
int u=Qf[k];
zV[u]=u;
Qs[u]=k;
auto& b=q6[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qS=qZ[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qt=[&](int u,int v){
return n*(zq[u][v].qs/max(1.,Q+88000.*(n-1))-zq[u][v].zw*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qL=Qt(u,v);
double row=out[0]==v&&out.size()>1?Qt(u,out[1]):Qt(u,out[0]);
double col=in[0]==u&&in.size()>1?Qt(in[1],v):Qt(in[0],v);
double zA=qL-.5*(row+col);
double zH=zA+.27*qL+jitter*(z9()-.5);
zH-=.12*abs(Qs[u]-Qs[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q6[a];auto& y=q6[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qS=pre;x.qd=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q6[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qc.size()-1)*.5;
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
void Zg(double stop,double heat){
if(n<6||qz()>=stop)return;
double begin=qz();
int tries=0;
static int ban[qC][qC];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qs);
double out[qC]={},in[qC]={};
auto w=[&](int u,int v){
Link z=zq[u][v];return z.qs*denom-z.zw*rho;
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
int z3[qC]={},Zd=0;
qE qG=ans;
double qS=qa.q9();
static float qr[qC][qC];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qt[qC][qC];
vector<pair<int,int>> touched;
auto zC=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qt[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qt[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qG[k-1],v=qG[k];
if(!qt[u][v])touched.push_back({u,v});
qt[u][v]+=.064/n;qr[u][v]=w(u,v)-qt[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q4=6;
zM Qj(ans);
double QD=0;
while(qz()<stop){
double rent=0;
if(QX>1){
qS=Qj.value.q9()-QD;
rent=(QX-1)*zm*clamp(6.2*(stop-qz())/(stop-begin)-.54,0.,1.);
}
zM r=Qj;
double z0=QD,Qb=0;
qE branch;
double zT=-1e90;
double zz=qa.q9();
++tries;++qA;
int op=0;
double ticket=z9()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qx=4+zn(q4);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zn(2);
double zt=qm*(.3+z9())*(1.25-.82*(qz()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zn(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zN[list[zn(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qx);
cut=zn(n+1-l);
if(zn(2))cut+=l;
}
for(int z=op==1?2+zn(14):0;z>0;--z){
int k=1+zn(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qk+qk/800;
r.qy=3;
if(n>=45&&tries%100==33&&qz()+.016<stop){
auto experiment=[&](){
int m=16+zn(14),a=clamp(cut-zn(m/2)-m/4,0,n-m);
auto qp=[&](int j){return Qj.qH[a+j];};
unsigned before[30]={},QM[30]={};
za smaller[30][30];
for(int i=0;i<m;i++)for(int j=0;j<m;j++){
int x=qp(i),y=qp(j);
if(qZ[x][y])before[i]|=1u<<j,QM[j]|=1u<<i;
smaller[i][j]=min(zc[x].zu*zc[y].zI,zc[y].zu*zc[x].zI);
}
struct Cell{
int l,h,f,b,id,who,k;
unsigned qq,lt,rt;
zy sum;
double val,qj;
};
vector<Cell> qu,zs;
vector<pair<int,int>> track;
double tax=(zm+rent);
int x=m/3+zn(m/3);
int u=qp(x);
qu.push_back({max(Lo[u],a),min(Hi[u],a+m-1),x,x,0,-1,x,1u<<x,before[x],QM[x],zc[u],0.,0.});
track.emplace_back(-1,x);
unsigned full=(1u<<m)-1;
double c[30][30];
for(int i=0;i<m;i++)for(int j=0;j<m;j++)c[i][j]=qr[qp(i)][qp(j)]-.5*(out[qp(i)]+in[qp(j)]);
for(int d=1;d<m&&qz()<stop;d++){
zs.clear();
for(auto &r:qu){
for(unsigned bits=full^r.qq;bits;bits&=bits-1){
int j=__builtin_ctz(bits),v=qp(j);
unsigned qq=r.qq|(1u<<j),lt=(r.lt|before[j])&~qq,rt=(r.rt|QM[j])&~qq;
if(lt&rt)continue;
za z=0;
for(unsigned t=r.qq;t;t&=t-1)z+=smaller[j][__builtin_ctz(t)];
for(int s=0;s<2;s++){
if((s?before[j]:QM[j])&r.qq)continue;
int l=max({a+__builtin_popcount(lt),r.l-s,Lo[v]-(s?0:d)});
int h=min({a+m-d-1-__builtin_popcount(rt),r.h-s,Hi[v]-(s?0:d)});
if(l>h)continue;
int f=s?j:r.f,b=s?r.b:j;
double val=r.val+(s?c[j][r.f]:c[r.b][j])-tax*((s?zc[v].zu*r.sum.zI:zc[v].zI*r.sum.zu)-z);
double pr=val;
if(d==m-1)pr+=qr[Qj.at(a-1)][qp(f)]+qr[qp(b)][Qj.at(a+m)]-.5*(in[qp(f)]+out[qp(b)]);
zs.push_back({l,h,f,b,0,r.id,s?~j:j,qq,lt,rt,r.sum+zc[v],val,pr});
}
}
}
if(zs.empty())return;
int q=min<int>(zs.size(),230);
partial_sort(zs.begin(),zs.begin()+q,zs.end(),[](const Cell &x,const Cell &y){return x.qj>y.qj;});
qu.clear();
for(int i=0;i<q&&qu.size()<32;i++){
auto &u=zs[i];
int z3=0;
for(auto &v:qu)if(u.qq==v.qq){
if((u.f==v.f&&u.b==v.b)||++z3>=4){z3=5;break;}
}
if(z3==5)continue;
u.id=track.size();
track.emplace_back(u.who,u.k);
qu.push_back(u);
}
}
if(qu.empty()||qu[0].qq!=full)return;
for(auto &c:qu){
qE v=Qj.qH;
int i=a,j=a+m;
for(int k=c.id;k!=-1;k=track[k].first){
int t=track[k].second;
if(t<0)v[i++]=qp(~t);else v[--j]=qp(t);
}
qO(v);
if(eval(v).qi<=qk)break;
}
};
experiment();
}
if(QX>1||(!narrow&&zn(8))){
struct Za{
zM r;
int Qm;
double qy;
};
struct Pick{
zO m;Sol v;
int qd,who,u,vv;
double qL,tax;
};
vector<Za> qu,zs;
qu.reserve(10);zs.reserve(10);
qu.push_back({Qj,cut,QD});
double QW=.81+.14*z9();
int Qk=4+zn(4);
static int Qc[qC][qC];
for(int z=0;z<min(Qx,17)&&qz()<stop;z++){
Pick top[10];int num=0;
double qn=qS-.24/n;
for(int j=0;j<int(qu.size());j++){
auto& qp=qu[j];auto& p=qp.r;
int k=qp.Qm;
Qc[p.at(k-1)][p.at(k)]=qA;
double ze=p.value.q9()-qp.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qA)return;
za Qg=mode==0?0:zR(p.zg[b]-p.zg[a],p.zg[d]-p.zg[b]);
if(mode&&p.value.qi+Qg>qk)return;
double q=ze+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qg*zm;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qg-Qj.value.qi);
if(val+.3*zt<=qn)return;
val+=.3*zt*z9();
if(val<=qn)return;
int zN=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zN=r;break;}
if(zN<num&&val<=top[zN].qL)return;
zO mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qi+Qg,p.value.qe+zq[l][y]+zq[m][t]+zq[h][x]-zq[l][x]-zq[m][y]-zq[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qp.qy+qt[l][y]+qt[m][t]+qt[h][x]-qt[l][x]-qt[m][y]-qt[h][t];
if(zN==num)num=min(num+1,Qk);
while(zN&&top[zN-1].qL<val){top[zN]=top[zN-1];zN--;}
top[zN]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qn=top[num-1].qL;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qC> F,G;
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
add(p.zN[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zN[v],false);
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
int i=p.zN[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zN[u]+1;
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
if(zp)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
zs.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
zs.push_back({qu[p.who].r,p.qd,p.tax});
auto& row=zs.back().r;
row.apply(p.m,p.v);
double qL=p.v.q9()-p.tax-rent*(p.v.qi-Qj.value.qi);
if(qL>max(zT,qS-.16/n)){zT=qL;branch=row.qH;Qb=p.tax;}
}
if(qa.q9()>zz+1e-12)break;
qu.swap(zs);
}
}else
for(int t=0;t<Qx&&qz()<stop;t++){
zO ql{};
Sol qX;
double high=-1e9,zv=-(t?.62:.48)/n;
int qd=-1;
double zd=-1e9,qw=-1e9,third=-1e9;
Sol ins;int send=0;zO QU{};
double bias=.019/n;
auto qP=[&](zO m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zA=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zA+=qr[z][x]-qr[y][u];
else zA+=qr[z][r.qH[b]]+qr[r.qH[c-1]][x]-qr[y][r.qH[b]]-qr[r.qH[c-1]][u];
zy X=r.zg[b]-r.zg[a],Y=r.zg[c]-r.zg[b],Z=r.zg[d]-r.zg[c];
za dc=zR(X,Y+Z)+zR(Y,Z);
za qi=r.value.qi+dc;
if(qi>r.Ql)return;
double qs=zA-zm*(dc+3*(max(0LL,qi-qk)-max(0LL,r.value.qi-qk)));
if(qs<=zv)return;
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
double qj=qs+min(floorGap,weak)*credit+zt*z9();
Sol v;
if(qj+bias<high||qj<=third||r.test(m,-1e50,v)<=-1e50)return;
if(qj>zd){
third=qw;qw=zd;zd=qj;QU=m;ins=v;send=carry;
}else if(qj>qw){third=qw;qw=qj;}
else third=qj;
};
const int H=close?2:zn(3)?4:9;
auto scan=[&](int i){
if(i==cut||z3[i]==Zd)return;
z3[i]=Zd;zd=qw=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qP({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qH[a-k]]<b-k)break;
qP({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qH[a+k]]>a)continue;
qP({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qH[b-k-1]]<b-1)continue;
qP({a,b-k,b-k,b});
}
}
if(b<n&&Lo[tail]<=a&&Hi[x]>=b){
qP({a,a+1,b,b+1});
if(b-a>2&&b+1<n){
qP({a,a+2,b,b+2});
if(!close){qP({a,a+1,b,b+2});qP({a,a+2,b,b+1});}
if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){
qP({a,a+1,b,b+i});
qP({a,a+2,b,b+i});
if(b-a>i){qP({a,a+i,b,b+1});qP({a,a+i,b,b+i});}
}
}
}
}
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qw+(close?0:zd-third)));
if(merit>high){
high=merit;ql=QU;qX=ins;qd=send;
zv=max(zv,high-bias-floorGap*credit-zt);
}
}
};
++Zd;
int rad=narrow?17:close?7:zn(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zN[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zN[v]+1);if(!--cnt)break;}}
if(!ql.end)break;
for(int k:{ql.Q1,ql.Q6,ql.QK,ql.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=ql;
auto qy=[&](int k){return qt[r.at(k-1)][r.at(k)];};
z0-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(ql,qX);
z0+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.q9()>zz+1e-12){break;}
if(t>=1&&r.value.qi<=qk&&r.value.q9()-z0>zT&&r.value.q9()-z0>qS-.175/n){
zT=r.value.q9()-z0;Qb=z0;branch=r.qH;
}
if(r.value.q9()<zz-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zD(ans,r.qH,zn(2),stop);
bool win=qa.q9()>zz+1e-12;
if(win){zX=0;q4=max(6,q4-2);}
else if(++zX%84==0)q4=min(19,q4+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zT>qS?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qG=ans;Qj=zM(ans);QD=zC(ans);qS=qa.q9()-QD;
}else if(zT+Qb>zz-.86/n&&zT>qS+drift*log(z9())){
qG=move(branch);qS=zT;QD=Qb;Qj=zM(qG);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q4/7;z++){
int k=1;double ql=-1e9;
for(int x=0;x<25;x++){
int j=1+zn(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qt[u][v]);
if(s>ql){ql=s;k=j;}
}
bump(k);
}
QD=zC(qG);qS=Qj.value.q9()-QD;
}
}
reset();
}
void search(){
if(QH()){Qo=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qz()+.75,zJ*.35));
if(!qh) QC(min(hard*.2,qz()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zp))qf=min(qf,qz()+.61);
if(qa.qi>qk) rescue(hard);
if(qa.qi>qk||qz()>=qf)return;
QR();
if(qh){
qO(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zp){
for(int t=0;t<3&&!Qo&&qz()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qs);
qO(matching(denom,0.,0.,min(qf*.30,qz()+.29)));
if(Q+qa.qe.qs==denom)break;
}
}
}
if(Qo)return;
zM Zc(ans);
Zc.zZ(min(qf,qz()+.14),16);
if(zp&&qh) zK(min(qf,qz()+.65));
int z4=0;
for(int u=0;u<n;++u) z4+=Hi[u]-Lo[u];
bool zT=!qh&&z4<75*n;
qE Qi=q5;
if(!qh&&z6.qi<qk-qk/200){
for(int q3=0;q3<4&&qz()<qf*.13;++q3){
qE qc=bundles(q3<2?q5:ans,.02+q3*.019,q3%2);
if(eval(qc).qi>qk)continue;
zM zx(qc);
qO(qc);
zx.zZ(min(qf,qz()+.023),5);
zD(ans,zx.qH,q3%2,min(qf,qz()+.012));
}
}
double QY=qa.q9();
int zX=0;
for(int qo=0;qz()<qf;++qo){
if(qa.q9()>QY+1e-8){QY=qa.q9();zX=0;}
else ++zX;
if(zX>=5&&qz()>.94&&(n<=68||z4<=9*n))break;
bool qW=!zp&&z6.qi>=qk-qk/200;
if(zT&&!qW&&qz()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qk=min(qo%3==0?620:470,148000/n);
qE zx=Qq(ans,w,Qk,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qz()+.50),true);
if(eval(zx).qi<=qk){
zM tune(zx);
tune.zZ(min(qf,qz()+.03),5);
}
}
if(!qh&&qz()<qf){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qz()+(qW?.25:.12)));
}
if(qW&&!qh&&qz()<qf){
int qD=qo%3==0?14:qo%3==1?21:10;
int qB=min(520,106000/n);
Qq(qo%3==0?q5:ans,qD,qB,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qz()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qz()+.035);
for(int k=0;k<3&&qz()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zp&&qh&&qo) zK(min(qf,qz()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qW||qh||qo>4)){
qE qw=(!qW&&!qh)?
bundles(q5,.1,zn(2)):qV(q5,zn(2),.6+z9()*2.);
Sol v=eval(qw);
if(v.qi<=qk){
qO(qw);
qc=move(qw);
} else if(qW) qc=q5;
}
if(qo&&qh&&qo%3==1){
qE qw=matching(max(1,Q+qa.qe.qs),zp?0.:5.,.02*z9(),min(qf,qz()+.12));
if(eval(qw).qi<=qk){
qO(qw);
qc=move(qw);
}
}
zM work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zp&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qh) slice*=.45;
if(zT&&!qW) slice*=.68;
double reserve=qh?0.:.10;
Zb(work,min(qf-reserve,qz()+slice),qo);
if(!qh&&qz()<qf){
double qb=min(qf,qz()+.050);
zD(ans,work.qH,qo&1,qb);
zD(ans,Qi,!(qo&1),qb);
zD(ans,old,qo&1,qb);
Qi=work.qH;
}
if(qz()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.zZ(min(qf,qz()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qi<=qk)Zg(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
