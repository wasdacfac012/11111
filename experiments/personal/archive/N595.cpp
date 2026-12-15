#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zi = long long;
using qE = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qu = 501;
constexpr zi INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zH = 4.30;
double qx(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zs(int count){ return (uint64_t(rng())*count)>>32; }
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
zi qT(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zi value=0;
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
} zr;
struct Link{
int qp=0,zu=0;
Link operator+(Link b) const{ return{qp+b.qp,zu+b.zu}; }
Link operator-(Link b) const{ return{qp-b.qp,zu-b.zu}; }
};
struct zC{
zi zB=0,zX=0;
zC operator+(zC b) const{ return{zB+b.zB,zX+b.zX}; }
zC operator-(zC b) const{ return{zB-b.zB,zX-b.zX}; }
};
zi zP(zC a,zC b){ return b.zB*a.zX-a.zB*b.zX; }
int n,Q,Lo[qu],Hi[qu];
zi qj,zj;
double zq;
zC zw[qu];
Link zp[qu][qu];
qE pre[qu],z0[qu],topo;
bitset<qu> q3[qu],succs[qu];
bool qg=true,zn=true;
struct Sol{
zi qi=INF;
Link qe;
double q6() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zq - qe.zu*rho;
}
bool beats(const Sol& qt) const{
if(qi==INF)return false;
if(qi>qj||qt.qi>qj)return qi<qt.qi;
return q6()>qt.q6()+1e-13;
}
};
Sol qa,z3;
qE ans,q8;
bool readProblem(){
n=zr.qT();
if(n<1||n>=qu)return false;
zi Q5=zr.qT();
qj=zr.qT();
zq=1./qj;
for(int i=0;i<n;++i){
Q+=zr.qT(true);
zw[i]={zr.qT(),zr.qT()};
zj+=Q5*zw[i].zX+zr.qT()*zw[i].zB;
if(zP(zw[i],zw[0])) zn=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qp=zr.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zu=zr.qT(true);
int m=zr.qT();
qg=(m==0);
while (m--){
int u=zr.qT()-1,v=zr.qT()-1;
z0[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zr.qT()-1;
Hi[u]=zr.qT()-1;
qg &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q3[u].count()));
for(int v:z0[u]){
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
Sol value{zj,{}};
zi context=0;
bitset<qu> Qh;
int za=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qh[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qh[v])return{};
Qh.set(u);
value.qi+=context*zw[u].zX;
context+=zw[u].zB;
value.qe=value.qe+zp[za][u];
za=u;
}
return value;
}
void qR(const qE& qc){
Sol v=eval(qc);
if(v.qi<z3.qi){
z3=v;
q8=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qJ(n),qv(n),q7(all+1);
vector<zi> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qB=1;qB<=all;++qB)
q7[qB]=q7[qB&(qB-1)]+zw[__builtin_ctz(qB)].zB;
tail[all]=0;
for(int qB=all-1;qB>=0;--qB){
for(int s=qv[__builtin_popcount(qB)]&~qB;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qB))
tail[qB]=min(tail[qB],tail[qB|(1<<u)]+q7[qB]*zw[u].zX);
}
}
qE zz;
int qB=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qB;s;s&=s-1){
int u=__builtin_ctz(s),qd=qB|(1<<u);
if(!(qJ[u]&~qB)&&tail[qB]==tail[qd]+q7[qB]*zw[u].zX){
zz.push_back(u);
qB=qd;
break;
}
}
}
qR(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z2,Sol cur,int qI)->void{
if((++calls&4095)==0&&qx()>zH*.55) done=false;
if(!done)return;
if(z2==all){
if(cur.beats(qa)) qR(zz);
return;
}
for(int s=qv[zz.size()]&~z2;s;s&=s-1){
int u=__builtin_ctz(s),qd=z2|(1<<u);
zi qi=cur.qi+q7[z2]*zw[u].zX;
if(qJ[u]&~z2||qi+tail[qd]>qj)continue;
zz.push_back(u);
visit(visit,qd,{qi,cur.qe+zp[qI][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zj,{}},n);
return done;
}
qE qV(const qE& hint,bool qh,double focus){
vector<int> Qb(n),rel(n),QE(n),qP(n),z6(n);
for(int k=0;k<n;++k){
int u=hint[k];
z6[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qb[u]=qh?n-1-Lo[u]:Hi[u];
++QE[Qb[u]];
qP[u]=(qh?z0[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QE[i];
QE[i]=i+1-zA;
}
qE result;
int za=n;
double qn=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qb[u]>bound)continue;
Link zO=qh?zp[u][za]:zp[za][u];
double bid=-double(z6[u])/n;
if(focus>0)
bid+=focus*(n*(zO.qp/qn-rho*zO.zu)+.04*z7());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qh?pre[pick]:z0[pick])) --qP[v];
for(int j=i+1;j<Qb[pick];++j) --QE[j];
result.push_back(pick);
za=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qE cover(bool qh=false){
qE qs(n,-1),Qa(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qh?pre[u]:z0[u])) if(Qa[v]!=qy){
Qa[v]=qy;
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
qE contract(qE qs,bool qh,bool& unique){
vector<zC> size(zw,zw+n);
vector<qE> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qE qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zi zy=u<0?0:zP(size[u],size[v]);
if(u<0||(qh?zy>0:zy<0)){
u=v;
tie=false;
} else if(!zy) tie=true;
}
if(tie) unique=false;
auto& dest=qs[u]<0?qU:q9[qs[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qs[u]>=0) size[qs[u]]=size[qs[u]]+size[u];
for(int& p:qs) if(p==u) p=qs[u];
}
if(qh) reverse(qU.begin(),qU.end());
return qU;
}
void Qp(const qE& a,const qE& b,double zm,int Qt){
if(a.empty()||b.empty()||qx()>=zm)return;
const qE* zf[2]={&a,&b};
int QR[qu],where[qu],qJ[qu]={};
int count[2]={int(a.size()),int(b.size())};
zi zB[2][qu]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zf[s])[j];
QR[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zw[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zi qH; int u,to; };
struct Cell{
zi low=INF;
Step move[2];
int qP=0;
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
int u=(*zf[s])[index],to=at+(s?1:stride);
if(zL<Lo[u]||zL>Hi[u]||qJ[u]>zL-index||grid[to].low==INF)continue;
zi qr=zw[u].zX*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qH-=state.low;
}
}
if(grid[0].low==INF)return;
zi Qu=qj-zj-grid[0].low;
qE qc;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qH!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qu<0)return;
vector<array<double,2>> value(zA);
double q0=1,low=1,high=0;
for(int it=0;it<Qt&&qx()<zm;++it){
double qn=max(1,Q+qa.qe.qp);
auto zO=[&](int u,int v){ return zp[u][v].qp/qn-zp[u][v].zu*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zc=grid[x.to];
double future=zc.qP ? -1e100:0.;
for(int h=0;h<zc.qP;++h)
future=max(future,zO(x.u,zc.move[h].u)+value[x.to][h]);
value[at][k]=future-q0*x.qH*zq;
}
}
int za=n;
zi qM=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zO(za,cell.move[1].u)>value[at][0]+zO(za,cell.move[0].u);
if(cell.move[k].qH>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qH;
za=x.u;
qc.push_back(za);
at=x.to;
}
qR(qc);
if(constrained) low=q0;
else if(q0>1) high=q0;
else if(Q+qa.qe.qp==qn)break;
else continue;
q0=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qE zo,const qE& qd){
int a[3][qu],l[3]={},id[qu],at[qu],need[qu][3]={};
zi sum[3][qu]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zo[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qn=max(1,Q+70000*(n-1)),zX=1;
for(int pass=0;pass<9&&qx()<zH*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zH*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zi t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qn-e.zu*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zw[u].zB)*zw[u].zX*zq*zX;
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
if(r.qi>qj){zX*=10;continue;}
if(zX>1)return false;
if(qn==Q+r.qe.qp)return true;
qn=max(1,Q+r.qe.qp);
}
return false;
}
double qK[2][qu],QX=1;
bool pr;
template<class F>void QB(F c,double Qw,int Qt,double za){
double QZ[2][qu]={};
for(int h=0;h<Qt&&qx()<za;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qk[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QZ[1-a][j];
if(q<=qk[9])continue;
int k=9;
while(k&&q>qk[k-1])qk[k]=qk[k-1],k--;
qk[k]=q;
}
double v=qk[9];
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qw;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qK,QZ,sizeof QZ);
}
void braid(qE zo,const qE& qd,int qz,double zX,double qb,bool rev,double Q3){
int m=zo.size();
if(m<2||m>96||qx()>=qb)return;
int nx[qu],id[qu],Qb[qu],Qn[qu],Qs[qu]={};
qE zf[96];
zC suf[qu];
for(int i=0;i<m;i++){
auto& l=zf[i];
for(int u=zo[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int za=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=za;id[u]=i;
Qb[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zw[u];if(rev)swap(a.zX,a.zB);
suf[u]=suf[za]+a;Qs[u]=Qs[za]+1;za=u;
}
}
static zi D[qu][qu],qH[qu][qu];
static double link[qu][qu];
double qn=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zi ze=zj;
for(int i=0;i<m;i++)for(int u:zf[i]){
ze+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].zX;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zf[i].size())-1;a>=0;a--)for(int b=int(zf[j].size())-1;b>=0;b--){
int u=zf[i][a],v=zf[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q3[x])[y]||Qn[x]>=Qb[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].zX;
};
zi x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qH[u][v]=x-z;qH[v][u]=y-z;
}
ze+=D[zf[i][0]][zf[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qp/qn-e.zu*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q3[j][i]:q3[i][j])||Qn[i]+1>Qb[j]||Qn[j]>Qb[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qK[0][i]+qK[1][j]);
}
static double A[qu][qu],Z[qu][qu],P[qu][qu];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qH[x][y]*zq*n*zX;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q3[p])[q]||Qn[p]+1>Qb[q]||Qn[q]>Qb[p]+1)return -1e7;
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
struct End{double val;int qI,za;zi qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qI,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,ze};
for(int i=0;i<m;i++)first.Qy[i]=zf[i][0];
vector<State> qS(1,first),zQ;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qz);
uint64_t QN[qu],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QN[i]=zv;}
double Ze=zX*zq;
double bias[qu];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q3/n;
for(int k=0;k<n;k++){
if(qx()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qy;
int Qf=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qb[a[i]]<=k){
if(Qf!=-1||Qb[a[i]]<k){Qf=-2;break;}
Qf=i;
}
if(Qf==-2)continue;
for(int i=Qf<0?0:Qf;i<(Qf<0?m:Qf+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z0[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zi c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qH[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qj?p.top.val+link[p.top.za][u]:-1e90;
double y=p.alt.qr+c<=qj?p.alt.val+link[p.alt.za][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qI,u,q.qr+c};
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
if(int(buf.size())>qz){
nth_element(buf.begin(),buf.begin()+qz,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qz);
}
zQ.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zQ[j];
t=qS[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qI,e->za});e->qI=hist.size()-1;
}
}
qS.swap(zQ);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qE qc;
for(int k=e.qI;k>=0;k=hist[k].qI)qc.push_back(hist[k].u);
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
qE qd(n,-1),zo;
for(int u=0;u<n;++u){
if(qs[u]<0) zo.push_back(u);
else qd[qs[u]]=u;
}
if(zo.size()==1)return qa.qi<=qj;
if(zo.size()==3&&weave(zo,qd))return true;
int z1=0;
for(int u=0;u<n;u++)z1+=Hi[u]-Lo[u];
if(zo.size()>=4&&int(zo.size())<=min(96,max(24,n/6))&&z1>60*n){
int m=zo.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qx()<1.6;z++){
braid(zo,qd,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zo.size()==2){
qE zf[2];
for(int s=0;s<2;++s)
for(int u=zo[s];u>=0;u=qd[u]) zf[s].push_back(u);
Qp(zf[0],zf[1],min(zH*.65,qx()+.25),22);
}
if(zn)return false;
qE z6(n);
for(int k=0;k<n;++k) z6[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zH*.25;++mode){
bool back=mode%2;
qE forest(n,-1);
if(mode==0) forest=qs;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?z0[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z6[p]<z6[old]:z6[p]>z6[old])) old=p;
}
}
bool unique=false;
qE qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z6[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qV(qc,back,0));
qR(qV(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zP(zw[x],zw[y])>0;});
qR(qV(ql,false,0));
qR(qV(ql,true,0));
return false;
}
bool Qm=false;
qE matching(double qn,double zX,double noise,double qb,const vector<qE>& pieces={}){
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
qr(u,v)=rho*e.zu-e.qp/qn;
continue;
}
double w=rho*zp[u][v].zu-zp[u][v].qp/qn;
if(u<n&&v<n){
if(q3[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zX*max(0LL,-zP(zw[u],zw[v]))*zq;
}
qr(u,v)=w+noise*z7()/n;
}
vector<int> zS(m,-1),qd(m,-1),qI(m);
vector<double> zk(m),qF(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zt=1e70)->bool{
fill(qF.begin(),qF.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zF=-1;
double QJ=0;
while (u!=-1){
double ze=u==QG?0:QJ-qr(u,qd[u])+zk[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=ze+qr(u,j)-zk[j];
if(!forbidden[u*m+j]&&d<qF[j]){
qF[j]=d;
qI[j]=u;
}
if(v<0||qF[j]<qF[v]||(qF[j]==qF[v]&&zS[j]<0)) v=j;
}
if(v<0||qF[v]>1e60||qF[v]>zt+1e-12)return false;
QJ=qF[v];
done[v]=1;
zF=v;
u=zS[v];
}
for(int j=0;j<m;++j) if(done[j]) zk[j]+=qF[j]-QJ;
while (zF>=0){
u=qI[zF];
zS[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qb)return{};
if(!augment(row))return{};
}
if(zn&&zX==0&&noise==0&&qn==Q+qa.qe.qp){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qp/qn;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qv)->void{
if(qx()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q2=log(qn)-1.+Q/qn-sum-z3.qi*zq;
if(Q2<=qa.q6()+1e-12)return;
vector<int> cycle;
bitset<qu> Qh;
for(int i=0;i<m;++i) if(!Qh[i]){
int size=0;
vector<int> Qx;
for(int u=i;!Qh[u];u=qd[u]){
Qh.set(u);
++size;
if(!locked[qd[u]]) Qx.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qR(expand(qd));
return;
}
if(Qx.empty())return;
if(cycle.empty()||Qx.size()<cycle.size()) cycle=move(Qx);
}
auto oldNext=qd,oldOwner=zS;
auto oldPotential=zk;
int QM=0;
for(int u:cycle){
if(qx()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zS[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zk[v]+Q2-qa.q6();
if(augment(u,zt)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zS=oldOwner;
zk=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q2&&leafBound<=qa.q6()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z4(m,-1);
int zl=0;
for(int i=0;i<m;++i) if(z4[i]<0){
for(int j=i;z4[j]<0;j=qd[j]) z4[j]=zl;
++zl;
}
priority_queue<Join> Q4;
auto qO=[&](int u,int v){
if(z4[u]==z4[v])return;
int x=qd[u],y=qd[v];
Q4.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zl>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zl>1){
if(qx()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z4[u]==z4[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z4[v];
for(int& id:z4) if(id==old) id=z4[u];
swap(qd[u],qd[v]);
--zl;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zI(double qb){
if(n<12)return;
vector<double> z6(n);
qE cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qb;++iter){
double qn=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zs(min(n,120)));
int center=zs(n),pivot=ans[center];
auto zO=[&](int u,int v){return n*(zp[u][v].qp/qn-rho*zp[u][v].zu);};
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
bitset<qu> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qE> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qR(matching(qn,0.,0.,min(qb,qx()+.014),QO));
}
}
struct Node{
zi zB,zV;
int begin,end;
};
struct Edge{
int u,to;
zi qH;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.q6()+1e-11;
}
void zh(vector<Node>& qY,vector<Edge>& qe,double qb,bool qN=false,bool full=false){
auto QL=[&](const qE& zz,zi=INF){
if(qN) qR(qE(zz.rbegin(),zz.rend()));
else qR(zz);
};
int end=qY.size()-1;
qY[end].zV=0;
for(int i=end-1;i>=0;--i){
Node& qC=qY[i];
int qR=qC.begin;
for(int j=qC.begin;j<qC.end;++j){
Edge x=qe[j];
if(qY[x.to].zV==INF)continue;
x.qH+=qY[x.to].zV;
qC.zV=min(qC.zV,x.qH);
qe[qR++]=x;
}
qC.end=qR;
for(int j=qC.begin;j<qC.end;++j) qe[j].qH-=qC.zV;
}
if(qY[0].zV>=INF)return;
const zi Qj=qj-zj-qY[0].zV;
qE qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qH) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qj);
if(Qj<0)return;
vector<zi> QF(qY.size(),INF);
QF[0]=0;
int z2=0;
for(int i=0;i<end;++i){
auto& qC=qY[i];
int begin=qC.begin;
qC.begin=z2;
if(QF[i]<=Qj) for(int j=begin;j<qC.end;++j){
Edge x=qe[j];
zi qr=QF[i]+x.qH;
if(qr>Qj)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z2++]=x;
}
qC.end=z2;
}
qe.resize(z2);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zi lowCost=-1,highCost=-1;
double qn=max(1,Q+qa.qe.qp);
auto zE=[&](int u,int v){
if(qN) swap(u,v);
return zp[u][v].qp/qn-rho*zp[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qx()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qx()>=qb)return;
const auto& qC=qY[i];
for(int j=qC.begin;j<qC.end;++j){
Edge& x=qe[j];
const auto& dest=qY[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zE(x.u,qe[p].u));
x.value=qk-lambda*zq*x.qH;
}
}
lambdaUsed=lambda;
int prevJob=n;
zi zN=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qC=qY[i];
int Ql=qC.begin;
double qk=-1e80;
for(int p=qC.begin;p<qC.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zN+=x.qH;
qp+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zi left=Qj;
qc.clear();
int za=n;
for(int i=0;i!=end;){
const Node& qC=qY[i];
int Ql=-1;
double qk=-1e80;
for(int p=qC.begin;p<qC.end;++p){
double d=qe[p].value+zE(za,qe[p].u);
if(d>qk&&qe[p].qH<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qH;
za=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qn)-1.+Q/qn+qp
+zq*(double(Qj)-qj-lambda*zN+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zN<=Qj&&(lambda==1||zN==Qj) &&
qn!=max(1,Q+qa.qe.qp)&&pass<4){
qn=max(1,Q+qa.qe.qp);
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
if(lambda<=1||qx()>=qb||Qj==0||qn<=1)return;
const double qZ=log(qn)-1.+Q/qn-(qj-Qj)*zq;
double zF=qa.q6()-qZ;
struct Label{ double zE; zi money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qC,int qI,zi cash,double qL)->void{
if((++calls&2047)==0&&(qx()>=qb||calls>=350000)){
stop=true;
return;
}
if(qC==end){
if(qL>zF+1e-12){
QL(qc);
zF=qa.q6()-qZ;
}
return;
}
pair<double,int> z8[64];
int count=0;
for(int p=qY[qC].begin;p<qY[qC].end;++p){
const Edge& x=qe[p];
if(x.qH>cash)continue;
double value=zE(qI,x.u)+x.value;
if(qL+value+(lambda-1)*cash*zq<=zF+1e-12)continue;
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
zi rest=cash-x.qH;
double zG=qL+zE(qI,x.u)-x.qH*zq;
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
void QC(double qb){
using Set=bitset<qu>;
if(qg&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qz=0;
for(int u=0;u<n;++u) qz+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qz);
}
if(peak>32&&n>20){
qE qs=cover();
if(count(qs.begin(),qs.end(),-1)>4)return;
}
struct Prefix{ Set z2; uint64_t key; };
uint64_t hashes[qu];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qS(1),zQ;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int ze=0;
for(int k=0;k<n;++k){
qE qM;
int Qb=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qb;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zQ.clear();
int QS=qY.size();
for(const auto& p:qS){
if((ze&255)==0&&(qx()>qb||qe.size()>680000||qY.size()>240000))return;
qY[ze].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qb;++j) if(!p.z2[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z2[u]||(q3[u]&~p.z2).any())continue;
if(++branches>30)return;
Set add=p.z2;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zQ[table[h]].z2!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zQ.size()>=25000)return;
qy[h]=k;
table[h]=int(zQ.size());
zQ.push_back({add,key});
qY.push_back({qY[ze].zB+zw[u].zB,INF,0,0});
}
qe.push_back({u,QS+table[h],qY[ze].zB*zw[u].zX,0});
}
qY[ze].end=int(qe.size());
++ze;
}
if(zQ.empty())return;
qS.swap(zQ);
}
if(qx()<qb&&qS.size()==1) zh(qY,qe,qb,false,true);
}
struct zM{
int Q1,Q6,QK,end;
};
struct zK{
qE qG;
int zL[qu];
zC zg[qu];
Sol value;
double qw=0;
zi Qj;
explicit zK(qE zz):qG(move(zz)),value(eval(qG)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qG[k];
zL[u]=k;
zg[k+1]=zg[k]+zw[u];
}
}
int at(int i) const{ return i>=0&&i<n?qG[i]:n; }
bool Q8(zM m) const{
if(qg)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qG[i];
if(i+d-b>Hi[u])return false;
for(int v:z0[u]) if(zL[v]>=b&&zL[v]<d)return false;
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
double test(zM m,double qm,Sol& qX,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qm;
if(!qg&&(a+d-b>Hi[qG[a]]||a<Lo[qG[c]]))return qm;
zi Qe=0;
if(!zn){
zC left=zg[b]-zg[a],middle=zg[c]-zg[b],right=zg[d]-zg[c];
Qe=zP(left,middle+right)+zP(middle,right);
}
zi qi=value.qi+Qe;
if(qi>Qj)return qm;
int Qy=at(a-1),tail=at(d),x=qG[a],y=qG[b-1],u=qG[c],v=qG[d-1];
Link zy=zp[Qy][u]+zp[y][tail]-zp[Qy][x]-zp[v][tail];
if(b==c) zy=zy+zp[v][x]-zp[y][u];
else{
int f=qG[b],l=qG[c-1];
zy=zy+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qe*zq+rho*zy.zu;
if(qi>qj||value.qi>qj)
charge+=qw*zq*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int ze=Q+value.qe.qp;
double gainChange=0;
if(zy.qp){
if(ze>0&&ze+zy.qp>0){
double r=double(zy.qp)/ze;
if(r-charge<=qm)return qm;
gainChange=log1p(r);
} else gainChange=zy.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qm||(!QI&&!Q8(m)))return qm;
qX={qi,value.qe+zy};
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
if(value.beats(qa)||value.qi<z3.qi) qR(qG);
}
void zW(double qb,int sweeps){
Qj=max(qj,value.qi);
qw=value.qi>qj?1e9:0;
qE anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zs(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qb)return;
double qm=1e-13;
Sol qX;
zM qk{};
auto consider=[&](zM m){
Sol zG;
double d=test(m,qm,zG);
if(d>qm){
qm=d;
qk=m;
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
if(qk.end){
apply(qk,qX);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qu],inE[qu];
void QQ(){
int z1=0;for(int i=0;i<n;i++)z1+=Hi[i]-Lo[i];
pr=z1>=70*n&&n>50&&qx()<1.14;
if(pr&&!zn&&qj>=z3.qi&&qj-z3.qi<=qj/82)
QX=clamp(.047*qj/(qj-z3.qi+.001*qj),1.,32.);
double qn=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qn=max(qn*.8,double(Q+qa.qe.qp));
qE s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zP(zw[i],zw[j])>0;});
int loc[qu];
zC cum[qu];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qu][qu];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zu-zp[i][j].qp/qn;
if(!zn){
zC p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zP(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zi d=zP(zw[s[a]],cum[l]-cum[a+1])+zP(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zP(zw[j],zw[i]);
z+=d*zq*.95*QX;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q3[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q3[j]).any()?0.:-double(ql[i][j]);},zn?.34:.64,15,qx()+.062);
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
zM propose(const zK& qc){
int i=zs(n),j=0;
unsigned kind=zs(16);
if(kind<8){
int u=qc.qG[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z6=min(zs(wanted.size()),zs(wanted.size()));
j=qc.zL[wanted[z6]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zs(kind>=6?min(33,n):7);
if(zs(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zs(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zs(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z1=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zs(min(z1/2,8));
int right=zs(2)?left:1+zs(min(z1-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zs(min(z1-1,12));
int k=zs(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zK& r,double temp){
int i=zs(n);
int len=1;
if(zs(3)) len+=zs(min(n-i,zs(3)?4:14));
int e=i+len;
const qE& qG=r.qG;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qG[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zL[p]<i) lo=max(lo,r.zL[p]+1);
for(int s:z0[u]) if(r.zL[s]>=e) hi=min(hi,r.zL[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qG[i],y=qG[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zO=[&](int a,int b){
return zp[a][b].qp*slope-zp[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zO(a,x)+zO(y,b)-zO(a,b);
};
zC load=r.zg[e]-r.zg[i];
double zb[qu];
zi spare=r.Qj-r.value.qi;
zb[i]=insert(r.at(i-1),r.at(e));
double qk=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qG[j];
if(Hi[u]<j+len){lo=j+1;break;}
zi qr=zP(r.zg[i]-r.zg[j],load);
zb[j]=qr<=spare?insert(r.at(j-1),u)-qr*zq:-1e80;
qk=max(qk,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qG[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zi qr=zP(load,r.zg[j+len]-r.zg[e]);
zb[j]=qr<=spare?insert(u,r.at(j+len))-qr*zq:-1e80;
qk=max(qk,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qk) sum+=exp((zb[j]-qk)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z7()*sum)-zb;
if(j==i||j>hi)return;
zM m=j<i?zM{j,i,i,e}:zM{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zD(qE a,qE b,bool qh,double qb){
if(a==b||qx()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qu],ib[qu];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qu]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qb)return;
int qZ=qY.size();
qd.clear();
for(auto Q7:qS){
int x=Q7.x,y=Q7.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zL=qh?n-1-k:k;
if(zL<Lo[u]||zL>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q4=zw[u];
if(qh) swap(q4.zB,q4.zX);
if(index[i]<qZ){
index[i]=int(qY.size());
qY.push_back({qY[at].zB+q4.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zB*q4.zX,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
qY[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zh(qY,qe,qb,qh);
}
void bridge(zK& r,double temp){
int k=zs(n),u=r.qG[k];
bool qh=zs(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zs(adj.size()),zs(adj.size()))],j=r.zL[v];
if(qh) swap(k,j);
if(j==k+1)return;
zM qk{};
Sol pick;
double zH=temp*log(z7());
auto qO=[&](zM m){
Sol val;
double d=r.test(m,zH,val);
if(d>zH){zH=d;qk=m;pick=val;}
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
if(qk.end) r.apply(qk,pick);
}
void Zb(zK& qU,double qb,int qo){
double begin=qx();
if(qb<=begin)return;
bool qW=!zn&&z3.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zn&&qg) heat*=.48;
if(!zn&&qg&&!qo) heat=.094/n;
if(!qW&&!zn&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qE checkpoint=qU.qG;
qU.Qj=qW&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qx()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zn?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qg&&!qW){
qE qa=ans;
zD(qa,qU.qG,qo&1,min(qb,qx()+.006));
zD(checkpoint,qU.qG,!(qo&1),min(qb,qx()+.006));
checkpoint=qU.qG;
nextJoin+=.16;
}
qU.qw=5+200*t*t*t;
if(t>.83&&qU.value.qi>qj) qU=zK(ans);
if(t>.83) qU.Qj=qj;
if(!qW&&!zn){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qg?10:52;
for(int k=0;k<moves;++k) QV(qU,temp*.92);
}
for(int q4=0,zA=qW||zn?1024:448;q4<zA;++q4){
zM move=propose(qU);
if(!move.end)continue;
Sol qX;
double zt=temp*log(z7());
if(qU.test(move,zt,qX)>zt) qU.apply(move,qX);
}
}
}
qE Qo(qE ref,int qD,int qz,bool qN,double zX,
double bias,double qb,bool zR=false){
using zJ=uint64_t;
if(qx()>=qb||int(ref.size())!=n)return{};
if(qN) reverse(ref.begin(),ref.end());
int loc[qu],rel[qu],Qb[qu];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qN?n-1-Hi[u]:Lo[u]);
Qb[u]=min(i+qD,qN?n-1-Lo[u]:Hi[u]);
}
double qn=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qN?zp[v][u]:zp[u][v];
return n*(e.qp/qn-rho*e.zu);
};
double row[qu]={},col[qu]={};
for(int q4=0;q4<4&&bias>0;++q4){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q4&1)?b:a,v=(q4&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qb[u]<n-1)continue; }
else if(rel[u]+1>Qb[v]||Qb[u]+1<rel[v] ||
(qN?q3[v][u]:q3[u][v]))continue;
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
struct Zf{int u,zd;};
struct End{double qL;int u,zd;};
struct Group{zJ qB;End qk,qt;};
vector<Zf> history;
history.reserve(2*qz*n);
vector<Group> qA,qd;
const End empty{-1e80,n,-1};
qA.push_back({(zJ(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qD+8)) size*=2;
vector<int> Q0(size,-1),qy(size,-1);
vector<zJ> keys(size);
qd.reserve(qz*(qD+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,zc;};
vector<Proposal> list;
vector<int> zT;
int Qc=0;
if(zR){
qY.reserve(n*qz+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qD+2));
zT.resize(qz*(qD+2)+1);
}
const double Ze=(qN?-1.:1.)*n*zX*zq;
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zJ need[64]={},zm[64]={},released=0;
zJ full=(zJ(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zJ(1)<<p;
zm[max(0,Qb[u]-k)]|=zJ(1)<<p;
for(int a:(qN?z0[u]:pre[u]))
if(loc[a]>=left) need[p]|=zJ(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zm[d]|=zm[d-1];
qd.clear();
list.clear();
for(const Group& g:qA){
zJ zZ=full&~g.qB;
zJ qv=zZ&released;
if(!(g.qB&1)) qv&=1;
for(int d=0;d<qD&&qv;++d){
zJ Qk=zZ&zm[d];
if(__builtin_popcountll(Qk)>=d+1){qv&=Qk;break;}
}
if(!qv)continue;
const double* a=&q2[g.qk.u*(n+1)];
const double* b=&q2[g.qt.u*(n+1)];
zC crossed;
while (qv){
int p=__builtin_ctzll(zZ);
int u=ref[left+p];
zJ bit=zJ(1)<<p;
zZ^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qB)){
double s=g.qk.qL+a[u],t=g.qt.qL+b[u];
double value=max(s,t)-Ze*zP(crossed,zw[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zd:g.qt.zd};
zJ zc=(g.qB|bit)>>1;
int h=int((zc*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[Q0[h]].qB!=zc) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zc;
Q0[h]=int(qd.size());
qd.push_back({zc,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qL>e.qk.qL){e.qt=e.qk;e.qk=end;}
else if(end.qL>e.qt.qL) e.qt=end;
}
if(zR) list.push_back({Qc+int(&g-qA.data()),u,Q0[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.qk.qL>b.qk.qL;});
if(zR){
zJ Qd=(zJ(1)<<qD)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qB==Qd){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zR){
int qZ=qY.size();
qY.resize(qZ+qd.size(),{0,INF,0,0});
fill(zT.begin(),zT.end(),-1);
for(int i=0;i<int(qd.size());++i){
zJ key=qd[i].qB;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zT[Q0[h]]=qZ+i;
}
int it=0;
for(int j=Qc;j<qZ;++j){
Node& qC=qY[j];
qC.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zT[x.zc];
if(to<0)continue;
int u=x.u;
zC q4=zw[u];
if(qN) swap(q4.zB,q4.zX);
qY[to].zB=qC.zB+q4.zB;
qe.push_back({u,to,qC.zB*q4.zX,0});
}
qC.end=qe.size();
}
Qc=qZ;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zd});
e.zd=int(history.size())-1;
};
save(g.qk);
if(g.qt.qL>-1e75) save(g.qt);
}
qA.swap(qd);
}
qE qc;
for(int i=qA[0].qk.zd;i>=0;i=history[i].zd) qc.push_back(history[i].u);
if(!qN) reverse(qc.begin(),qc.end());
qR(qc);
if(zR&&qx()<qb) zh(qY,qe,qb,qN);
return qc;
}
void bandSearch(qE ze,int w,double qb){
if(qx()>=qb||ze.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qu],qJ[qu];
for(int k=0;k<n;++k) where[ze[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qx()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=ze[j];
int qB=0;
for(int p:pre[u]) if(where[p]>=left) qB|=1<<(where[p]-left);
qJ[j-left]=qB;
}
int nextLayer=qY.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=ze[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qB:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zi zB=qY[id].zB;
unsigned q1=(qB&1)?qv&~qB:qv&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qJ[j]&~qB)continue;
int u=ze[left+j],zc=(qB|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zc)>>w)>(w==7?2:1))continue;
if(lookup[zc]<nextLayer){
lookup[zc]=qY.size();
qY.push_back({zB+zw[u].zB,INF,0,0});
qd.push_back(zc);
}
qe.push_back({u,lookup[zc],zB*zw[u].zX,0});
}
qY[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zh(qY,qe,qb);
}
void remix(const qE& qc,double qb,int Qt){
qE zf[2];
int run=1+zs(6),QR=0;
for(int u:qc){
if(!zs(run)) QR^=1;
zf[QR].push_back(u);
}
Qp(zf[0],zf[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qx()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& qY=back?pre:z0;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zs(i+1)]);
}
qE qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qV(qc,back,0));
}
for(int it=0;qa.qi>qj&&qx()<qb;++it){
if(!q8.empty()){
zK work(q8);
work.zW(min(qb,qx()+.08),12);
if(qa.qi>qj) bandSearch(q8,4,qb);
if(qa.qi>qj&&qx()<qb)
Qo(q8,14+it%3*5,160,it%2,1e11,0.,min(qb,qx()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qx()<qb;++t) remix(q8,qb,0);
}
if(qa.qi<=qj)return;
qE qs(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?z0[u]:pre[u];
if(!q1.empty()) qs[u]=q1[zs(q1.size())];
}
qE qc=contract(qs,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qE qX=qV(qc,dir,0);
qR(qX);
if(qa.qi<=qj)return;
if(!qX.empty()&&qx()<qb){
zK repair(qX);
repair.zW(min(qb,qx()+.04),8);
}
}
}
}
qE bundles(const qE& Qd,double jitter,bool inverse){
struct Block{
qE qc;
int rel,Qb;
double center;
bitset<qu> in,qI,qd;
};
vector<Block> q9(n);
int zS[qu],Qq[qu];
for(int k=0;k<n;++k){
int u=Qd[k];
zS[u]=u;
Qq[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qb=Hi[u];
b.qI=q3[u]; b.qd=succs[u];b.in.set(u);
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
double qL=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zy=qL-.5*(row+col);
double q0=zy+.27*qL+jitter*(z7()-.5);
q0-=.12*abs(Qq[u]-Qq[v])/n;
if(q0>.034) bids.emplace_back(-q0,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zS[u],b=zS[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qI&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qI|y.qI)&~all;
auto z0=(x.qd|y.qd)&~all;
if((pre&z0).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qb,y.Qb-len,n-sz-int(z0.count())});
if(lo>hi)continue;
for(int z:y.qc) zS[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qb=hi;x.in=all;x.qI=pre;x.qd=z0;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qb+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qE hint;
for(auto [t,a]:sorted){
auto& qc=q9[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qV(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qu][qu];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qu]={},in[qu]={};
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
int z1=0; for(int i=0;i<n;i++)z1+=Hi[i]-Lo[i];
bool narrow=z1<n*100;
double qn=heat/n;
int Qh[qu]={},Zd=0;
qE qA=ans;
double qI=qa.q6();
static float qr[qu][qu];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qu][qu];
vector<pair<int,int>> touched;
auto zA=[&](const qE& a){
double p=0;for(int j=1;j<n;j++)p+=qq[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qq[u][v]=0;qr[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qA[k-1],v=qA[k];
if(!qq[u][v])touched.push_back({u,v});
qq[u][v]+=.064/n;qr[u][v]=w(u,v)-qq[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zU=0,q7=6;
zK QA(ans);
double Qz=0;
int split=0;
if(qg||zn){
int histogram[100001]={},qI=-1,QT=0,range=4900;
for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j)histogram[zp[i][j].qp]++;
for(int i=100000;i>=0;i--)if(histogram[i]){
if(QT>=n&&QT<=n*40&&qI-i>range)split=qI,range=qI-i;
qI=i;QT+=histogram[i];
}
}
static unsigned char rich[qu][qu];
if(split)for(int i=0;i<n;i++)for(int j=0;j<n;j++)rich[i][j]=zp[i][j].qp>=split;
auto coverage=[&](const qE& x){
int ans=0;
if(split)for(int i=1;i<n;i++)ans+=rich[x[i-1]][x[i]];
return ans;
};
double height[qu]={};
while(qx()<stop){
double rent=0;
if(QX>1){
qI=QA.value.q6()-Qz;
rent=(QX-1)*zq*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zK r=QA;
double zY=Qz,z9=0;
qE branch;
double z5=-1e90;
double zx=qa.q6();
++tries;++qy;
int op=0;
double ticket=z7()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int currentCover=0;
if(split){
currentCover=coverage(qA);
double f=(qx()-begin)/(stop-begin);
if(tries%167==0)for(int i=0;i<=n;i++)height[i]*=.64;
double q0=.005/n*(1-f)*(1-f);
height[currentCover]+=q0;
if(currentCover>0)height[currentCover-1]+=.31*q0;
if(currentCover+1<n)height[currentCover+1]+=.31*q0;
}
auto creditFor=[&](int count){return split?clamp(height[currentCover]-height[count],-.19/n,.19/n):0.;};
int Qv=4+zs(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zs(2);
double q5=qn*(.3+z7())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zs(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zL[list[zs(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qv);
cut=zs(n+1-l);
if(zs(2))cut+=l;
}
for(int z=op==1?2+zs(14):0;z>0;--z){
int k=1+zs(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Qj=qj+qj/800;
r.qw=3;
if(QX>1||(!narrow&&zs(8))){
struct Za{
zK r;
int Qk;
double qw;int count;
};
struct Pick{
zM m;Sol v;
int qd,who,u,vv;
double qL,tax;int count;
};
vector<Za> qS,QD;
qS.reserve(10);QD.reserve(10);
qS.push_back({QA,cut,Qz,currentCover});
double QW=.81+.14*z7();
int Qi=4+zs(4);
static int Qa[qu][qu];
for(int z=0;z<min(Qv,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qm=qI-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qC=qS[j];auto& p=qC.r;
int k=qC.Qk;
Qa[p.at(k-1)][p.at(k)]=qy;
double ze=p.value.q6()-qC.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qG[a]]||Lo[p.qG[b]]>a)return;
int l=p.at(a-1),x=p.qG[a],m=p.qG[b-1],y=p.qG[b],h=p.qG[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qa[u][v]==qy)return;
zi Qe=mode==0?0:zP(p.zg[b]-p.zg[a],p.zg[d]-p.zg[b]);
if(mode&&p.value.qi+Qe>qj)return;
double q=ze+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qe*zq;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qe-QA.value.qi);
int coverageNow=qC.count;
if(split){
if(val+.3*q5+.19/n<=qm)return;
coverageNow+=rich[l][y]+rich[m][t]+rich[h][x]-rich[l][x]-rich[m][y]-rich[h][t];
val+=creditFor(coverageNow);
}
if(val+.3*q5<=qm)return;
val+=.3*q5*z7();
if(val<=qm)return;
int zL=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zL=r;break;}
if(zL<num&&val<=top[zL].qL)return;
zM mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qi+Qe,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qC.qw+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zL==num)num=min(num+1,Qi);
while(zL&&top[zL-1].qL<val){top[zL]=top[zL-1];zL--;}
top[zL]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen,coverageNow};
if(num==Qi)qm=top[num-1].qL;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qu> F,G;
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
else if(qg)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qS[p.who].r,p.qd,p.tax,p.count});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qL=p.v.q6()-p.tax-rent*(p.v.qi-QA.value.qi)+creditFor(p.count);
if(qL>max(z5,qI-.16/n)){z5=qL;branch=row.qG;z9=p.tax;}
}
if(qa.q6()>zx+1e-12)break;
qS.swap(QD);
}
}else
for(int t=0;t<Qv&&qx()<stop;t++){
zM qk{};
Sol qX;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zd=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zM QU{};
double bias=.019/n;
auto qO=[&](zM m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qG[b]]+qr[r.qG[c-1]][x]-qr[y][r.qG[b]]-qr[r.qG[c-1]][u];
zC X=r.zg[b]-r.zg[a],Y=r.zg[c]-r.zg[b],Z=r.zg[d]-r.zg[c];
zi dc=zP(X,Y+Z)+zP(Y,Z);
zi qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qp=zy-zq*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zt)return;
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
double ql=qp+min(floorGap,weak)*credit+q5*z7();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zd){
third=qt;qt=zd;zd=ql;QU=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zs(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qh[i]==Zd)return;
Qh[i]=Zd;zd=qt=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qG[a],y=r.qG[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qG[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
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
if(zd>-1e8){
double merit=zd+min(bias,.23*(zd-qt+(close?0:zd-third)));
if(merit>high){
high=merit;qk=QU;qX=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-q5);
}
}
};
++Zd;
int rad=narrow?17:close?7:zs(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qG[cut-1]]){scan(r.zL[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qG[cut]]){scan(r.zL[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qk;
auto qw=[&](int k){return qq[r.at(k-1)][r.at(k)];};
zY-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qk,qX);
zY+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.q6()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.q6()-zY>z5&&r.value.q6()-zY>qI-.175/n){
z5=r.value.q6()-zY;z9=zY;branch=r.qG;
}
if(r.value.q6()<zx-1./n)break;
cut=qd;
}
if(!qg&&tries%87==0)zD(ans,r.qG,zs(2),stop);
bool win=qa.q6()>zx+1e-12;
if(win){zU=0;q7=max(6,q7-2);}
else if(++zU%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:z5>qI?2:.28);
if(win||zU>=340){
if(zU>=340||touched.size()>30)reset();
zU=0;qA=ans;QA=zK(ans);Qz=zA(ans);qI=qa.q6()-Qz;
}else if(z5+z9>zx-.86/n&&z5>qI+drift*log(z7())){
qA=move(branch);Qz=z9;QA=zK(qA);qI=QA.value.q6()-Qz;
}
if(zU&&zU%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zs(n-1),u=qA[j-1],v=qA[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
Qz=zA(qA);qI=QA.value.q6()-Qz;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zH-.015;
double qf=min(hard,max(qx()+.75,zH*.35));
if(!qg) QC(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qg)qf=hard-.02;
if(range>=n*95&&(qg||zn))qf=min(qf,qx()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qx()>=qf)return;
QQ();
if(qg){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zn){
for(int t=0;t<3&&!Qm&&qx()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qf*.30,qx()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qm)return;
zK Zc(ans);
Zc.zW(min(qf,qx()+.14),16);
if(zn&&qg) zI(min(qf,qx()+.65));
int z1=0;
for(int u=0;u<n;++u) z1+=Hi[u]-Lo[u];
bool z5=!qg&&z1<75*n;
qE Qg=q8;
if(!qg&&z3.qi<qj-qj/200){
for(int q4=0;q4<4&&qx()<qf*.13;++q4){
qE qc=bundles(q4<2?q8:ans,.02+q4*.019,q4%2);
if(eval(qc).qi>qj)continue;
zK zv(qc);
qR(qc);
zv.zW(min(qf,qx()+.023),5);
zD(ans,zv.qG,q4%2,min(qf,qx()+.012));
}
}
double QY=qa.q6();
int zU=0;
for(int qo=0;qx()<qf;++qo){
if(qa.q6()>QY+1e-8){QY=qa.q6();zU=0;}
else ++zU;
if(zU>=5&&qx()>.94&&(n<=68||z1<=9*n))break;
bool qW=!zn&&z3.qi>=qj-qj/200;
if(z5&&!qW&&qx()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qE zv=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qx()+.50),true);
if(eval(zv).qi<=qj){
zK tune(zv);
tune.zW(min(qf,qx()+.03),5);
}
}
if(!qg&&qx()<qf){
int w=qW?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qx()+(qW?.25:.12)));
}
if(qW&&!qg&&qx()<qf){
int qD=qo%3==0?14:qo%3==1?21:10;
int qz=min(520,106000/n);
Qo(qo%3==0?q8:ans,qD,qz,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qx()+.49),true);
}
if(qo&&!qg){
double qb=min(qf,qx()+.035);
for(int k=0;k<3&&qx()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zn&&qg&&qo) zI(min(qf,qx()+.15));
qE old=ans;
qE qc=ans;
if(qo%4==2&&(qW||qg||qo>4)){
qE qt=(!qW&&!qg)?
bundles(q8,.1,zs(2)):qV(q8,zs(2),.6+z7()*2.);
Sol v=eval(qt);
if(v.qi<=qj){
qR(qt);
qc=move(qt);
} else if(qW) qc=q8;
}
if(qo&&qg&&qo%3==1){
qE qt=matching(max(1,Q+qa.qe.qp),zn?0.:5.,.02*z7(),min(qf,qx()+.12));
if(eval(qt).qi<=qj){
qR(qt);
qc=move(qt);
}
}
zK work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zn&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qg) slice*=.45;
if(z5&&!qW) slice*=.68;
double reserve=qg?0.:.10;
Zb(work,min(qf-reserve,qx()+slice),qo);
if(!qg&&qx()<qf){
double qb=min(qf,qx()+.050);
zD(ans,work.qG,qo&1,qb);
zD(ans,Qg,!(qo&1),qb);
zD(ans,old,qo&1,qb);
Qg=work.qG;
}
if(qx()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zK polish(ans);
polish.zW(min(qf,qx()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zg(zH-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
