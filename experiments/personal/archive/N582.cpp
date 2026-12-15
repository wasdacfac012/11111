#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zh = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qy = 501;
constexpr zh INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zI = 4.30;
double qA(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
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
int qn=0,zu=0;
Link operator+(Link b) const{ return{qn+b.qn,zu+b.zu}; }
Link operator-(Link b) const{ return{qn-b.qn,zu-b.zu}; }
};
struct zC{
zh zB=0,zQ=0;
zC operator+(zC b) const{ return{zB+b.zB,zQ+b.zQ}; }
zC operator-(zC b) const{ return{zB-b.zB,zQ-b.zQ}; }
};
zh zR(zC a,zC b){ return b.zB*a.zQ-a.zB*b.zQ; }
int n,Q,Lo[qy],Hi[qy];
zh qk,zi;
double zm;
zC zw[qy];
Link zp[qy][qy];
qF pre[qy],z2[qy],topo;
bitset<qy> qZ[qy],succs[qy];
bool qh=true,zo=true;
struct Sol{
zh qi=INF;
Link qe;
double za() const{
return log(max(1e-100,double(Q+qe.qn))) - qi*zm - qe.zu*rho;
}
bool beats(const Sol& qu) const{
if(qi==INF)return false;
if(qi>qk||qu.qi>qk)return qi<qu.qi;
return za()>qu.za()+1e-13;
}
};
Sol qa,z5;
qF ans,q5;
bool readProblem(){
n=zq.qT();
if(n<1||n>=qy)return false;
zh Q5=zq.qT();
qk=zq.qT();
zm=1./qk;
for(int i=0;i<n;++i){
Q+=zq.qT(true);
zw[i]={zq.qT(),zq.qT()};
zi+=Q5*zw[i].zQ+zq.qT()*zw[i].zB;
if(zR(zw[i],zw[0])) zo=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].qn=zq.qT(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zp[i][j].zu=zq.qT(true);
int m=zq.qT();
qh=(m==0);
while (m--){
int u=zq.qT()-1,v=zq.qT()-1;
z2[u].push_back(v);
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
Lo[u]=max(Lo[u],int(qZ[u].count()));
for(int v:z2[u]){
qZ[v]|=qZ[u];
qZ[v].set(u);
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
Sol eval(const qF& qc){
if(int(qc.size())!=n)return{};
Sol value{zi,{}};
zh context=0;
bitset<qy> Qj;
int q7=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qi+=context*zw[u].zQ;
context+=zw[u].zB;
value.qe=value.qe+zp[q7][u];
q7=u;
}
return value;
}
void qR(const qF& qc){
Sol v=eval(qc);
if(v.qi<z5.qi){
z5=v;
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
vector<int> qI(n),qw(n),q4(all+1);
vector<zh> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qI[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qv=1;qv<=all;++qv)
q4[qv]=q4[qv&(qv-1)]+zw[__builtin_ctz(qv)].zB;
tail[all]=0;
for(int qv=all-1;qv>=0;--qv){
for(int s=qw[__builtin_popcount(qv)]&~qv;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qI[u]&~qv))
tail[qv]=min(tail[qv],tail[qv|(1<<u)]+q4[qv]*zw[u].zQ);
}
}
qF zz;
int qv=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qv;s;s&=s-1){
int u=__builtin_ctz(s),qd=qv|(1<<u);
if(!(qI[u]&~qv)&&tail[qv]==tail[qd]+q4[qv]*zw[u].zQ){
zz.push_back(u);
qv=qd;
break;
}
}
}
qR(zz);
if(n>11)return false;
zz.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qS)->void{
if((++calls&4095)==0&&qA()>zI*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qR(zz);
return;
}
for(int s=qw[zz.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zh qi=cur.qi+q4[z4]*zw[u].zQ;
if(qI[u]&~z4||qi+tail[qd]>qk)continue;
zz.push_back(u);
visit(visit,qd,{qi,cur.qe+zp[qS][u]},u);
zz.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zi,{}},n);
return done;
}
qF qV(const qF& hint,bool qg,double focus){
vector<int> z9(n),rel(n),QE(n),qP(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
z9[u]=qg?n-1-Lo[u]:Hi[u];
++QE[z9[u]];
qP[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zA=0;i<n;++i){
zA+=QE[i];
QE[i]=i+1-zA;
}
qF result;
int q7=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qj=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||z9[u]>bound)continue;
Link zP=qg?zp[u][q7]:zp[q7][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zP.qn/qm-rho*zP.zu)+.04*z8());
if(bid>qj){qj=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qP[v];
for(int j=i+1;j<z9[pick];++j) --QE[j];
result.push_back(pick);
q7=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qg=false){
qF qt(n,-1),Qd(n,-1);
auto augment=[&](auto&& self,int u,int qz)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qd[v]!=qz){
Qd[v]=qz;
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
qF contract(qF qt,bool qg,bool& unique){
vector<zC> size(zw,zw+n);
vector<qF> q6(n);
for(int i=0;i<n;++i) q6[i]={i};
qF qU;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q6[v].empty()){
zh zy=u<0?0:zR(size[u],size[v]);
if(u<0||(qg?zy>0:zy<0)){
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
if(qg) reverse(qU.begin(),qU.end());
return qU;
}
void Qq(const qF& a,const qF& b,double zl,int Qu){
if(a.empty()||b.empty()||qA()>=zl)return;
const qF* ze[2]={&a,&b};
int QR[qy],where[qy],qI[qy]={};
int count[2]={int(a.size()),int(b.size())};
zh zB[2][qy]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*ze[s])[j];
QR[u]=s;
where[u]=j;
zB[s][j+1]=zB[s][j]+zw[u].zB;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QR[u]!=QR[p]) qI[u]=max(qI[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zA=(count[0]+1)*stride;
struct Step{ zh qD; int u,to; };
struct Cell{
zh low=INF;
Step move[2];
int qP=0;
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
int u=(*ze[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qI[u]>zM-index||grid[to].low==INF)continue;
zh qr=zw[u].zQ*(zB[0][i]+zB[1][j])+grid[to].low;
state.low=min(state.low,qr);
state.move[state.qP++]={qr,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qD-=state.low;
}
}
if(grid[0].low==INF)return;
zh Qv=qk-zi-grid[0].low;
qF qc;
for(int at=0;at!=zA-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qD!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qv<0)return;
vector<array<double,2>> value(zA);
double zH=1,low=1,high=0;
for(int it=0;it<Qu&&qA()<zl;++it){
double qm=max(1,Q+qa.qe.qn);
auto zP=[&](int u,int v){ return zp[u][v].qn/qm-zp[u][v].zu*rho; };
for(int at=zA-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zb=grid[x.to];
double future=zb.qP ? -1e100:0.;
for(int h=0;h<zb.qP;++h)
future=max(future,zP(x.u,zb.move[h].u)+value[x.to][h]);
value[at][k]=future-zH*x.qD*zm;
}
}
int q7=n;
zh qL=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zA-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zP(q7,cell.move[1].u)>value[at][0]+zP(q7,cell.move[0].u);
if(cell.move[k].qD>qL){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qL-=x.qD;
q7=x.u;
qc.push_back(q7);
at=x.to;
}
qR(qc);
if(constrained) low=zH;
else if(zH>1) high=zH;
else if(Q+qa.qe.qn==qm)break;
else continue;
zH=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zn,const qF& qd){
int a[3][qy],l[3]={},id[qy],at[qy],need[qy][3]={};
zh sum[3][qy]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zn[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zw[u].zB;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zQ=1;
for(int pass=0;pass<9&&qA()<zI*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qA()>zI*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zh t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qj=dp[z%M][i];qj=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zp[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qn/qm-e.zu*rho;
if(d>qj){qj=d;from[z][i]=j;}
}
qj-=(t-zw[u].zB)*zw[u].zQ*zm*zQ;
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
Sol r=eval(q);qR(q);
if(r.qi>qk){zQ*=10;continue;}
if(zQ>1)return false;
if(qm==Q+r.qe.qn)return true;
qm=max(1,Q+r.qe.qn);
}
return false;
}
double qJ[2][qy],QX=1;
bool pr;
template<class F>void Qz(F c,double Qx,int Qu,double q7){
double QZ[2][qy]={};
for(int h=0;h<Qu&&qA()<q7;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qj[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-QZ[1-a][j];
if(q<=qj[9])continue;
int k=9;
while(k&&q>qj[k-1])qj[k]=qj[k-1],k--;
qj[k]=q;
}
double v=qj[9];
for(int k=8;k>=0;k--)v+=(qj[k]-v)*Qx;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qJ,QZ,sizeof QZ);
}
void braid(qF zn,const qF& qd,int qs,double zQ,double qb,bool rev,double Q3){
int m=zn.size();
if(m<2||m>96||qA()>=qb)return;
int nx[qy],id[qy],z9[qy],Qb[qy],Qt[qy]={};
qF ze[96];
zC suf[qy];
for(int i=0;i<m;i++){
auto& l=ze[i];
for(int u=zn[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int q7=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=q7;id[u]=i;
z9[u]=rev?n-1-Lo[u]:Hi[u];
Qb[u]=rev?n-1-Hi[u]:Lo[u];
zC a=zw[u];if(rev)swap(a.zQ,a.zB);
suf[u]=suf[q7]+a;Qt[u]=Qt[q7]+1;q7=u;
}
}
static zh D[qy][qy],qD[qy][qy];
static double link[qy][qy];
double qm=max(1,Q+max(qa.qe.qn,60000*(n-1)));
zh zd=zi;
for(int i=0;i<m;i++)for(int u:ze[i]){
zd+=(suf[u].zB-suf[nx[u]].zB)*suf[nx[u]].zQ;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qZ[x])[y]||Qb[x]>=z9[y])return INF;
return D[nx[x]][y]+(suf[x].zB-suf[nx[x]].zB)*suf[y].zQ;
};
zh x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qD[u][v]=x-z;qD[v][u]=y-z;
}
zd+=D[ze[i][0]][ze[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zp[v][u]:zp[u][v];
link[u][v]=e.qn/qm-e.zu*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?qZ[j][i]:qZ[i][j])||Qb[i]+1>z9[j]||Qb[j]>z9[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qJ[0][i]+qJ[1][j]);
}
static double A[qy][qy],Z[qy][qy],P[qy][qy];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qD[x][y]*zm*n*zQ;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:qZ[p])[q]||Qb[p]+1>z9[q]||Qb[q]>z9[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(ze[i].size())-1;a>=0;a--)for(int b=int(ze[j].size())-1;b>=0;b--){
int u=ze[i][a],v=ze[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
static float savings[qy][qy];
if(efit)for(int i=0;i<n;i++)for(int j=0;j<n;j++){
auto QW=[&](int u,int v){
if(id[u]==id[v]||(rev?succs[u]:qZ[u])[v]||Qb[u]+1>z9[v]||Qb[v]>z9[u]+1)return 0.;
return max(0.,n*(link[u][v]-zQ*zm*(qD[u][v]+double(qD[v][nx[u]])))-.146);
};
savings[i][j]=max(QW(i,j),QW(j,i));
}
struct End{double val;int qS,q7;zh qr;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short zT[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qS,u;};
vector<Record> hist;hist.reserve(2*qs*n);
State first{};first.alt=nil;first.top={0,-1,n,zd};
for(int i=0;i<m;i++)first.zT[i]=ze[i][0];
vector<State> qN(1,first),zS;
int size=1;while(size<2*m*qs)size*=2;
vector<int> qz(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qs);
uint64_t QN[qy],zv=67438199;
for(int i=0;i<n;i++){zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;QN[i]=zv;}
double Ze=zQ*zm;
double bias[qy];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q3/n;
for(int k=0;k<n;k++){
if(qA()>qb)return;
buf.clear();
for(int s=0;s<int(qN.size());s++){
const auto& p=qN[s];auto a=p.zT;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&z9[a[i]]<=k){
if(Qh!=-1||z9[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qb[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zh c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qD[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qr+c<=qk?p.top.val+link[p.top.q7][u]:-1e90;
double y=p.alt.qr+c<=qk?p.alt.val+link[p.alt.q7][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qS,u,q.qr+c};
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
if(efit&&int(buf.size())>qs&&k%4==1&&k+10<n){
int slots=min(int(buf.size()),qs+qs/2);
if(slots<int(buf.size())){
nth_element(buf.begin(),buf.begin()+slots,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(slots);
}
for(auto& t:buf){
int zT[25];
for(int i=0;i<m;i++)zT[i]=qN[t.src].zT[i];
zT[t.i]=nx[zT[t.i]];
struct Edge{float w;unsigned qv;};
Edge pq[10];int cnt=0;float lo=.00001;
for(int i=0;i<m;i++)if(zT[i]<n){
for(int j=0;j<i;j++){
float x=savings[zT[i]][zT[j]];
if(x<=lo)continue;
int d=cnt;while(d&&pq[d-1].w<x){if(d<10)pq[d]=pq[d-1];d--;}
pq[d]={x,(1u<<i)|(1u<<j)};
if(cnt<10)cnt++;
if(cnt==10)lo=pq[9].w;
}
}
float q9[11]={},qj=0;
for(int i=cnt-1;i>=0;i--)q9[i]=q9[i+1]+pq[i].w;
auto visit=[&](auto&& self,int i,unsigned busy,float qn)->void{
while(i<cnt&&(pq[i].qv&busy))i++;
if(i==cnt){qj=max(qj,qn);return;}
if(qn+q9[i]<=qj)return;
self(self,i+1,busy|pq[i].qv,qn+pq[i].w);
self(self,i+1,busy,qn);
};
visit(visit,0,0,0.);
t.merit+=.26*qj/n;
}
}
if(int(buf.size())>qs){
nth_element(buf.begin(),buf.begin()+qs,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qs);
}
zS.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zS[j];
t=qN[b.src];t.key=b.key;t.zT[b.i]=nx[t.zT[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qS,e->q7});e->qS=hist.size()-1;
}
}
qN.swap(zS);
}
for(auto e:{qN[0].top,qN[0].alt})if(e.val>-1e80){
qF qc;
for(int k=e.qS;k>=0;k=hist[k].qS)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QH(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qV(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qk;
if(smallProblem())return true;
qF qt=cover();
qF qd(n,-1),zn;
for(int u=0;u<n;++u){
if(qt[u]<0) zn.push_back(u);
else qd[qt[u]]=u;
}
if(zn.size()==1)return qa.qi<=qk;
if(zn.size()==3&&weave(zn,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zn.size()>=4&&int(zn.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zn.size();
int qs=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qA()<1.6;z++){
braid(zn,qd,z?qs:qs/3,z==2?1.1:1.,2.7,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zn.size()==2){
qF ze[2];
for(int s=0;s<2;++s)
for(int u=zn[s];u>=0;u=qd[u]) ze[s].push_back(u);
Qq(ze[0],ze[1],min(zI*.65,qA()+.25),22);
}
if(zo)return false;
qF z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qA()<zI*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q1=back?z2[u]:pre[u];
for(int p:q1){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qF qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qk&&unique)return true;
if(v.qi>qk){
qR(qV(qc,back,0));
qR(qV(qc,!back,0));
}
if(qa.qi<=qk&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zR(zw[x],zw[y])>0;});
qR(qV(ql,false,0));
qR(qV(ql,true,0));
return false;
}
bool Qo=false;
qF matching(double qm,double zQ,double noise,double qb,const vector<qF>& pieces={}){
const bool q2=!pieces.empty();
int m=q2?int(pieces.size()):n+1;
auto expand=[&](const qF& qd){
qF qc;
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
qr(u,v)=rho*e.zu-e.qn/qm;
continue;
}
double w=rho*zp[u][v].zu-zp[u][v].qn/qm;
if(u<n&&v<n){
if(qZ[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zQ*max(0LL,-zR(zw[u],zw[v]))*zm;
}
qr(u,v)=w+noise*z8()/n;
}
vector<int> zW(m,-1),qd(m,-1),qS(m);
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
if(v<0||qC[j]<qC[v]||(qC[j]==qC[v]&&zW[j]<0)) v=j;
}
if(v<0||qC[v]>1e60||qC[v]>zt+1e-12)return false;
QJ=qC[v];
done[v]=1;
zF=v;
u=zW[v];
}
for(int j=0;j<m;++j) if(done[j]) zj[j]+=qC[j]-QJ;
while (zF>=0){
u=qS[zF];
zW[zF]=u;
swap(qd[u],zF);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qA()>=qb)return{};
if(!augment(row))return{};
}
if(zo&&zQ==0&&noise==0&&qm==Q+qa.qe.qn){
double internal=0;
if(q2) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zp[qc[i-1]][qc[i]];
internal+=rho*e.zu-e.qn/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qw)->void{
if(qA()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qr(i,qd[i]);
double Q2=log(qm)-1.+Q/qm-sum-z5.qi*zm;
if(Q2<=qa.za()+1e-12)return;
vector<int> cycle;
bitset<qy> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qj[u];u=qd[u]){
Qj.set(u);
++size;
if(!locked[qd[u]]) Qy.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q2);
qR(expand(qd));
return;
}
if(Qy.empty())return;
if(cycle.empty()||Qy.size()<cycle.size()) cycle=move(Qy);
}
auto oldNext=qd,oldOwner=zW;
auto oldPotential=zj;
int QM=0;
for(int u:cycle){
if(qA()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zW[v]=-1;
forbidden[u*m+v]=1;
double zt=qr(u,v)-zj[v]+Q2-qa.za();
if(augment(u,zt)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zW=oldOwner;
zj=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q2&&leafBound<=qa.za()+1e-11)
Qo=true;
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
priority_queue<Join> Q4;
auto qO=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q4.push({qr(u,y)+qr(v,x)-qr(u,x)-qr(v,y),u,v,x,y});
};
if(zk>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zk>1){
if(qA()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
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
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qA()<qb;++iter){
double qm=max(1,Q+qa.qe.qn);
int size=min(n-1,25+zr(min(n,120)));
int center=zr(n),pivot=ans[center];
auto zP=[&](int u,int v){return n*(zp[u][v].qn/qm-rho*zp[u][v].zu);};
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
bitset<qy> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QO(1);
for(int i=0;i<n;++i){
if(split[i]) QO.emplace_back();
QO.back().push_back(ans[i]);
}
QO.push_back({n});
qR(matching(qm,0.,0.,min(qb,qA()+.014),QO));
}
}
struct Node{
zh zB,q9;
int begin,end;
};
struct Edge{
int u,to;
zh qD;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qk&&upperLog<=qa.za()+1e-11;
}
void zg(vector<Node>& qY,vector<Edge>& qe,double qb,bool qM=false,bool full=false){
auto QL=[&](const qF& zz,zh=INF){
if(qM) qR(qF(zz.rbegin(),zz.rend()));
else qR(zz);
};
int end=qY.size()-1;
qY[end].q9=0;
for(int i=end-1;i>=0;--i){
Node& qE=qY[i];
int qR=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(qY[x.to].q9==INF)continue;
x.qD+=qY[x.to].q9;
qE.q9=min(qE.q9,x.qD);
qe[qR++]=x;
}
qE.end=qR;
for(int j=qE.begin;j<qE.end;++j) qe[j].qD-=qE.q9;
}
if(qY[0].q9>=INF)return;
const zh Ql=qk-zi-qY[0].q9;
qF qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=qY[i].begin;
while (qe[e].qD) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qk-Ql);
if(Ql<0)return;
vector<zh> QF(qY.size(),INF);
QF[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qE=qY[i];
int begin=qE.begin;
qE.begin=z4;
if(QF[i]<=Ql) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zh qr=QF[i]+x.qD;
if(qr>Ql)continue;
QF[x.to]=min(QF[x.to],qr);
qe[z4++]=x;
}
qE.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zh lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qn);
auto zE=[&](int u,int v){
if(qM) swap(u,v);
return zp[u][v].qn/qm-rho*zp[u][v].zu;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qA()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qA()>=qb)return;
const auto& qE=qY[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=qY[x.to];
double qj=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qj=max(qj,qe[p].value+zE(x.u,qe[p].u));
x.value=qj-lambda*zm*x.qD;
}
}
lambdaUsed=lambda;
int prevJob=n;
zh zO=0;
double qn=0;
for(int i=0;i!=end;){
const Node& qE=qY[i];
int Qn=qE.begin;
double qj=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zE(prevJob,qe[p].u);
if(d>qj){qj=d;Qn=p;}
}
const auto& x=qe[Qn];
zO+=x.qD;
qn+=zE(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zh left=Ql;
qc.clear();
int q7=n;
for(int i=0;i!=end;){
const Node& qE=qY[i];
int Qn=-1;
double qj=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+zE(q7,qe[p].u);
if(d>qj&&qe[p].qD<=left){
qj=d;
Qn=p;
}
}
auto& x=qe[Qn];
qc.push_back(x.u);
left-=x.qD;
q7=x.u;
i=x.to;
}
QL(qc,qk-left);
if(full){
double bound=log(qm)-1.+Q/qm+qn
+zm*(double(Ql)-qk-lambda*zO+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zO<=Ql&&(lambda==1||zO==Ql) &&
qm!=max(1,Q+qa.qe.qn)&&pass<4){
qm=max(1,Q+qa.qe.qn);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zO>Ql){
lo=lambda; lowGain=qn; lowCost=zO;
} else{
hi=lambda; highGain=qn; highCost=zO;
if(lambda==1||zO==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qk/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qA()>=qb||Ql==0||qm<=1)return;
const double q0=log(qm)-1.+Q/qm-(qk-Ql)*zm;
double zF=qa.za()-q0;
struct Label{ double zE; zh money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qS,zh cash,double qK)->void{
if((++calls&2047)==0&&(qA()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qK>zF+1e-12){
QL(qc);
zF=qa.za()-q0;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=qY[qE].begin;p<qY[qE].end;++p){
const Edge& x=qe[p];
if(x.qD>cash)continue;
double value=zE(qS,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zm<=zF+1e-12)continue;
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
zh rest=cash-x.qD;
double zG=qK+zE(qS,x.u)-x.qD*zm;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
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
void QA(double qb){
using Set=bitset<qy>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qs=0;
for(int u=0;u<n;++u) qs+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qs);
}
if(peak>32&&n>20){
qF qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qy];
uint64_t zv=913187;
for(int u=0;u<n;++u){
zv^=zv<<13;zv^=zv>>7;zv^=zv<<17;
hashes[u]=zv;
}
vector<Prefix> qN(1),zS;
vector<Node> qY(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qz(65536,-1);
int zd=0;
for(int k=0;k<n;++k){
qF qL;
int z9=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qL.push_back(u);
if(Hi[u]==k) ++z9;
}
sort(qL.begin(),qL.end(),[](int a,int b){return Hi[a]<Hi[b];});
zS.clear();
int QS=qY.size();
for(const auto& p:qN){
if((zd&255)==0&&(qA()>qb||qe.size()>680000||qY.size()>240000))return;
qY[zd].begin=int(qe.size());
int forced=-1;
for(int j=0;j<z9;++j) if(!p.z4[qL[j]]){
if(forced>=0){ forced=-2;break; }
forced=qL[j];
}
int branches=0;
if(forced!=-2) for(int u:qL){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(qZ[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qz[h]==k&&zS[table[h]].z4!=add) h=(h+1)&65535;
if(qz[h]!=k){
if(zS.size()>=25000)return;
qz[h]=k;
table[h]=int(zS.size());
zS.push_back({add,key});
qY.push_back({qY[zd].zB+zw[u].zB,INF,0,0});
}
qe.push_back({u,QS+table[h],qY[zd].zB*zw[u].zQ,0});
}
qY[zd].end=int(qe.size());
++zd;
}
if(zS.empty())return;
qN.swap(zS);
}
if(qA()<qb&&qN.size()==1) zg(qY,qe,qb,false,true);
}
struct zN{
int Q1,Q6,QK,end;
};
struct zL{
qF qH;
int zM[qy];
zC zf[qy];
Sol value;
double qx=0;
zh Ql;
explicit zL(qF zz):qH(move(zz)),value(eval(qH)),Ql(qk){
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
bool Q8(zN m) const{
if(qh)return true;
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
double test(zN m,double qo,Sol& qX,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qo;
if(!qh&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qo;
zh Qg=0;
if(!zo){
zC left=zf[b]-zf[a],middle=zf[c]-zf[b],right=zf[d]-zf[c];
Qg=zR(left,middle+right)+zR(middle,right);
}
zh qi=value.qi+Qg;
if(qi>Ql)return qo;
int zT=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zy=zp[zT][u]+zp[y][tail]-zp[zT][x]-zp[v][tail];
if(b==c) zy=zy+zp[v][x]-zp[y][u];
else{
int f=qH[b],l=qH[c-1];
zy=zy+zp[v][f]+zp[l][x]-zp[y][f]-zp[l][u];
}
double charge=Qg*zm+rho*zy.zu;
if(qi>qk||value.qi>qk)
charge+=qx*zm*(max(0LL,qi-qk)-max(0LL,value.qi-qk));
int zd=Q+value.qe.qn;
double gainChange=0;
if(zy.qn){
if(zd>0&&zd+zy.qn>0){
double r=double(zy.qn)/zd;
if(r-charge<=qo)return qo;
gainChange=log1p(r);
} else gainChange=zy.qn>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qo||(!QI&&!Q8(m)))return qo;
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
Ql=max(qk,value.qi);
qx=value.qi>qk?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qA()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zr(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qA()>=qb)return;
double qo=1e-13;
Sol qX;
zN qj{};
auto consider=[&](zN m){
Sol zG;
double d=test(m,qo,zG);
if(d>qo){
qo=d;
qj=m;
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
if(qj.end){
apply(qj,qX);
Ql=max(qk,value.qi);
}
}
}
}
};
vector<int> outE[qy],inE[qy];
void QQ(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qA()<1.14;
if(pr&&!zo&&qk>=z5.qi&&qk-z5.qi<=qk/82)
QX=clamp(.047*qk/(qk-z5.qi+.001*qk),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qk)qm=max(qm*.8,double(Q+qa.qe.qn));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zR(zw[i],zw[j])>0;});
int loc[qy];
zC cum[qy];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zw[s[i]];}
static float ql[qy][qy];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zp[i][j].zu-zp[i][j].qn/qm;
if(!zo){
zC p=zw[i]+zw[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zR(zw[s[k]],p)>0) l=k+1;
else h=k;
}
zh d=zR(zw[s[a]],cum[l]-cum[a+1])+zR(cum[b]-cum[l],zw[s[b]]);
if(loc[i]>loc[j])d+=zR(zw[j],zw[i]);
z+=d*zm*.95*QX;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return qZ[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qZ[j]).any()?0.:-double(ql[i][j]);},zo?.34:.64,15,qA()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qJ[0][i]+qJ[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qZ[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qZ[j]).any())continue;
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
const double slope=1./max(1,Q+r.value.qe.qn);
auto zP=[&](int a,int b){
return zp[a][b].qn*slope-zp[a][b].zu*rho;
};
auto insert=[&](int a,int b){
return zP(a,x)+zP(y,b)-zP(a,b);
};
zC load=r.zf[e]-r.zf[i];
double q8[qy];
zh spare=r.Ql-r.value.qi;
q8[i]=insert(r.at(i-1),r.at(e));
double qj=q8[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zh qr=zR(r.zf[i]-r.zf[j],load);
q8[j]=qr<=spare?insert(r.at(j-1),u)-qr*zm:-1e80;
qj=max(qj,q8[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zh qr=zR(load,r.zf[j+len]-r.zf[e]);
q8[j]=qr<=spare?insert(u,r.at(j+len))-qr*zm:-1e80;
qj=max(qj,q8[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(q8[j]+9*temp>qj) sum+=exp((q8[j]-qj)/temp);
q8[j]=sum;
}
int j=lower_bound(q8+lo,q8+hi+1,z8()*sum)-q8;
if(j==i||j>hi)return;
zN m=j<i?zN{j,i,i,e}:zN{i,e,e,j+len};
Sol qX;
if(r.test(m,-1e50,qX,true)>-1e50) r.apply(m,qX);
}
void zD(qF a,qF b,bool qg,double qb){
if(a==b||qA()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qy],ib[qy];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qN(1,{0,0}),qd;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(12*n);
qe.reserve(20*n);
qY.push_back({0,INF,0,0});
int index[qy]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qA()>=qb)return;
int q0=qY.size();
qd.clear();
for(auto Q7:qN){
int x=Q7.x,y=Q7.y;
qY[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qg?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zC q3=zw[u];
if(qg) swap(q3.zB,q3.zQ);
if(index[i]<q0){
index[i]=int(qY.size());
qY.push_back({qY[at].zB+q3.zB,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],qY[at].zB*q3.zQ,0});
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
zN qj{};
Sol pick;
double zI=temp*log(z8());
auto qO=[&](zN m){
Sol val;
double d=r.test(m,zI,val);
if(d>zI){zI=d;qj=m;pick=val;}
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
if(qj.end) r.apply(qj,pick);
}
void Zb(zL& qU,double qb,int qp){
double begin=qA();
if(qb<=begin)return;
bool qW=!zo&&z5.qi>=qk-qk/200;
double heat=(qp%3==0?.15:qp%3==1?.075:.24)/n;
if(zo&&qh) heat*=.48;
if(!zo&&qh&&!qp) heat=.094/n;
if(!qW&&!zo&&qp) heat=(qp%3==1?.054:qp%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qU.qH;
qU.Ql=qW&&qp%3!=0?qk+qk/500:qk;
for(;;){
double t=(qA()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qW||zo?-4.35:qp?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qW){
qF qa=ans;
zD(qa,qU.qH,qp&1,min(qb,qA()+.006));
zD(checkpoint,qU.qH,!(qp&1),min(qb,qA()+.006));
checkpoint=qU.qH;
nextJoin+=.16;
}
qU.qx=5+200*t*t*t;
if(t>.83&&qU.value.qi>qk) qU=zL(ans);
if(t>.83) qU.Ql=qk;
if(!qW&&!zo){
for(int k=0;k<100;++k) bridge(qU,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QU(qU,temp*.92);
}
for(int q3=0,zA=qW||zo?1024:448;q3<zA;++q3){
zN move=propose(qU);
if(!move.end)continue;
Sol qX;
double zt=temp*log(z8());
if(qU.test(move,zt,qX)>zt) qU.apply(move,qX);
}
}
}
qF Qp(qF ref,int qB,int qs,bool qM,double zQ,
double bias,double qb,bool zV=false){
using zK=uint64_t;
if(qA()>=qb||int(ref.size())!=n)return{};
if(qM) reverse(ref.begin(),ref.end());
int loc[qy],rel[qy],z9[qy];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qM?n-1-Hi[u]:Lo[u]);
z9[u]=min(i+qB,qM?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qn);
auto worth=[&](int u,int v){
const Link& e=qM?zp[v][u]:zp[u][v];
return n*(e.qn/qm-rho*e.zu);
};
double row[qy]={},col[qy]={};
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
else if(v==n){ if(z9[u]<n-1)continue; }
else if(rel[u]+1>z9[v]||z9[u]+1<rel[v] ||
(qM?qZ[v][u]:qZ[u][v]))continue;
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
struct Zf{int u,zc;};
struct End{double qK;int u,zc;};
struct Group{zK qv;End qj,qu;};
vector<Zf> history;
history.reserve(2*qs*n);
vector<Group> qG,qd;
const End empty{-1e80,n,-1};
qG.push_back({(zK(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qs*(4*qB+8)) size*=2;
vector<int> Q0(size,-1),qz(size,-1);
vector<zK> keys(size);
qd.reserve(qs*(qB+2));
vector<Node> qY;
vector<Edge> qe;
struct Proposal{int from,u,zb;};
vector<Proposal> list;
vector<int> zX;
int Qe=0;
if(zV){
qY.reserve(n*qs+1);
qY.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qs*4));
list.reserve(qs*(qB+2));
zX.resize(qs*(qB+2)+1);
}
const double Ze=(qM?-1.:1.)*n*zQ*zm;
for(int k=0;k<n;++k){
if((k&3)==0&&qA()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zK need[64]={},zl[64]={},released=0;
zK full=(zK(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zK(1)<<p;
zl[max(0,z9[u]-k)]|=zK(1)<<p;
for(int a:(qM?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zK(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zl[d]|=zl[d-1];
qd.clear();
list.clear();
for(const Group& g:qG){
zK z1=full&~g.qv;
zK qw=z1&released;
if(!(g.qv&1)) qw&=1;
for(int d=0;d<qB&&qw;++d){
zK Qm=z1&zl[d];
if(__builtin_popcountll(Qm)>=d+1){qw&=Qm;break;}
}
if(!qw)continue;
const double* a=&q2[g.qj.u*(n+1)];
const double* b=&q2[g.qu.u*(n+1)];
zC crossed;
while (qw){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zK bit=zK(1)<<p;
z1^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qv)){
double s=g.qj.qK+a[u],t=g.qu.qK+b[u];
double value=max(s,t)-Ze*zR(crossed,zw[u]);
if(k==n-1) value+=q2[u*(n+1)+n];
End end{value,u,s>=t?g.qj.zc:g.qu.zc};
zK zb=(g.qv|bit)>>1;
int h=int((zb*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&qd[Q0[h]].qv!=zb) h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;
keys[h]=zb;
Q0[h]=int(qd.size());
qd.push_back({zb,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qK>e.qj.qK){e.qu=e.qj;e.qj=end;}
else if(end.qK>e.qu.qK) e.qu=end;
}
if(zV) list.push_back({Qe+int(&g-qG.data()),u,Q0[h]});
}
}
crossed=crossed+zw[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qs){
nth_element(qd.begin(),qd.begin()+qs,qd.end(),
[](const Group& a,const Group& b){return a.qj.qK>b.qj.qK;});
if(zV){
zK Qf=(zK(1)<<qB)-1;
for(int i=qs;i<int(qd.size());++i) if(qd[i].qv==Qf){
swap(qd[i],qd[qs-1]);
break;
}
}
qd.resize(qs);
}
if(zV){
int q0=qY.size();
qY.resize(q0+qd.size(),{0,INF,0,0});
fill(zX.begin(),zX.end(),-1);
for(int i=0;i<int(qd.size());++i){
zK key=qd[i].qv;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qz[h]!=k)return{};
zX[Q0[h]]=q0+i;
}
int it=0;
for(int j=Qe;j<q0;++j){
Node& qE=qY[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zX[x.zb];
if(to<0)continue;
int u=x.u;
zC q3=zw[u];
if(qM) swap(q3.zB,q3.zQ);
qY[to].zB=qE.zB+q3.zB;
qe.push_back({u,to,qE.zB*q3.zQ,0});
}
qE.end=qe.size();
}
Qe=q0;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zc});
e.zc=int(history.size())-1;
};
save(g.qj);
if(g.qu.qK>-1e75) save(g.qu);
}
qG.swap(qd);
}
qF qc;
for(int i=qG[0].qj.zc;i>=0;i=history[i].zc) qc.push_back(history[i].u);
if(!qM) reverse(qc.begin(),qc.end());
qR(qc);
if(zV&&qA()<qb) zg(qY,qe,qb,qM);
return qc;
}
void bandSearch(qF zd,int w,double qb){
if(qA()>=qb||zd.empty())return;
vector<Node> qY;
vector<Edge> qe;
qY.reserve(65536);
qe.reserve(230000);
qY.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qy],qI[qy];
for(int k=0;k<n;++k) where[zd[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qA()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zd[j];
int qv=0;
for(int p:pre[u]) if(where[p]>=left) qv|=1<<(where[p]-left);
qI[j-left]=qv;
}
int nextLayer=qY.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zd[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qv:masks){
int id=startLayer++;
qY[id].begin=qe.size();
zh zB=qY[id].zB;
unsigned q1=(qv&1)?qw&~qv:qw&1;
for(;q1;q1&=q1-1){
int j=__builtin_ctz(q1);
if(qI[j]&~qv)continue;
int u=zd[left+j],zb=(qv|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zb)>>w)>(w==7?2:1))continue;
if(lookup[zb]<nextLayer){
lookup[zb]=qY.size();
qY.push_back({zB+zw[u].zB,INF,0,0});
qd.push_back(zb);
}
qe.push_back({u,lookup[zb],zB*zw[u].zQ,0});
}
qY[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zg(qY,qe,qb);
}
void remix(const qF& qc,double qb,int Qu){
qF ze[2];
int run=1+zr(6),QR=0;
for(int u:qc){
if(!zr(run)) QR^=1;
ze[QR].push_back(u);
}
Qq(ze[0],ze[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qA()<qb&&qa.qi>qk;++k){
bool back=k%2,unique;
auto& qY=back?pre:z2;
for(int u:topo){
auto& qe=qY[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zr(i+1)]);
}
qF qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qk) qR(qV(qc,back,0));
}
for(int it=0;qa.qi>qk&&qA()<qb;++it){
if(!q5.empty()){
zL work(q5);
work.zZ(min(qb,qA()+.08),12);
if(qa.qi>qk) bandSearch(q5,4,qb);
if(qa.qi>qk&&qA()<qb)
Qp(q5,14+it%3*5,160,it%2,1e11,0.,min(qb,qA()+.25),true);
if(qa.qi<=qk)return;
for(int t=0;t<4&&qA()<qb;++t) remix(q5,qb,0);
}
if(qa.qi<=qk)return;
qF qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q1=back?z2[u]:pre[u];
if(!q1.empty()) qt[u]=q1[zr(q1.size())];
}
qF qc=contract(qt,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qF qX=qV(qc,dir,0);
qR(qX);
if(qa.qi<=qk)return;
if(!qX.empty()&&qA()<qb){
zL repair(qX);
repair.zZ(min(qb,qA()+.04),8);
}
}
}
}
qF bundles(const qF& Qf,double jitter,bool inverse){
struct Block{
qF qc;
int rel,z9;
double center;
bitset<qy> in,qS,qd;
};
vector<Block> q6(n);
int zW[qy],Qr[qy];
for(int k=0;k<n;++k){
int u=Qf[k];
zW[u]=u;
Qr[u]=k;
auto& b=q6[u];
b.qc={u};
b.rel=Lo[u];b.z9=Hi[u];
b.qS=qZ[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zp[u][v].qn/max(1.,Q+88000.*(n-1))-zp[u][v].zu*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qK=Qs(u,v);
double row=out[0]==v&&out.size()>1?Qs(u,out[1]):Qs(u,out[0]);
double col=in[0]==u&&in.size()>1?Qs(in[1],v):Qs(in[0],v);
double zy=qK-.5*(row+col);
double zH=zy+.27*qK+jitter*(z8()-.5);
zH-=.12*abs(Qr[u]-Qr[v])/n;
if(zH>.034) bids.emplace_back(-zH,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zW[u],b=zW[v];
if(a==b)continue;
auto& x=q6[a];auto& y=q6[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qS&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qS|y.qS)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.z9,y.z9-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zW[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.z9=hi;x.in=all;x.qS=pre;x.qd=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q6[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.z9+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qF hint;
for(auto [t,a]:sorted){
auto& qc=q6[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qV(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qA()>=stop)return;
double begin=qA();
int tries=0;
static int ban[qy][qy];
static int qz=0;
double denom=1./max(1,Q+qa.qe.qn);
double out[qy]={},in[qy]={};
auto w=[&](int u,int v){
Link z=zp[u][v];return z.qn*denom-z.zu*rho;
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
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qm=heat/n;
int Qj[qy]={},Zd=0;
qF qG=ans;
double qS=qa.za();
static float qr[qy][qy];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qr[i][j]=w(i,j);
static float qq[qy][qy];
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
int zY=0,q4=6;
zL QD(ans);
double QB=0;
while(qA()<stop){
double rent=0;
if(QX>1){
qS=QD.value.za()-QB;
rent=(QX-1)*zm*clamp(6.2*(stop-qA())/(stop-begin)-.54,0.,1.);
}
zL r=QD;
double z0=QB,Qc=0;
qF branch;
double zU=-1e90;
double zx=qa.za();
++tries;++qz;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zr(q4);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zr(2);
double zs=qm*(.3+z8())*(1.25-.82*(qA()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zr(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zr(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zr(n+1-l);
if(zr(2))cut+=l;
}
for(int z=op==1?2+zr(14):0;z>0;--z){
int k=1+zr(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qk+qk/800;
r.qx=3;
if(QX>1||(!narrow&&zr(8))){
struct Za{
zL r;
int Qm;
double qx;
};
struct Pick{
zN m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Za> qN,QC;
qN.reserve(10);QC.reserve(10);
qN.push_back({QD,cut,QB});
double QV=.81+.14*z8();
int Qk=4+zr(4);
static int Qd[qy][qy];
for(int z=0;z<min(Qw,17)&&qA()<stop;z++){
Pick top[10];int num=0;
double qo=qS-.24/n;
for(int j=0;j<int(qN.size());j++){
auto& qE=qN[j];auto& p=qE.r;
int k=qE.Qm;
Qd[p.at(k-1)][p.at(k)]=qz;
double zd=p.value.za()-qE.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qd[u][v]==qz)return;
zh Qg=mode==0?0:zR(p.zf[b]-p.zf[a],p.zf[d]-p.zf[b]);
if(mode&&p.value.qi+Qg>qk)return;
double q=zd+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t]-Qg*zm;
double val=q+QV*loss(u,v)-rent*(p.value.qi+Qg-QD.value.qi);
if(val+.3*zs<=qo)return;
val+=.3*zs*z8();
if(val<=qo)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qK)return;
zN mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qi+Qg,p.value.qe+zp[l][y]+zp[m][t]+zp[h][x]-zp[l][x]-zp[m][y]-zp[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qx+qq[l][y]+qq[m][t]+qq[h][x]-qq[l][x]-qq[m][y]-qq[h][t];
if(zM==num)num=min(num+1,Qk);
while(zM&&top[zM-1].qK<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qo=top[num-1].qK;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qy> F,G;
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
if(zo)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qN[p.who].r,p.qd,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qK=p.v.za()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qK>max(zU,qS-.16/n)){zU=qK;branch=row.qH;Qc=p.tax;}
}
if(qa.za()>zx+1e-12)break;
qN.swap(QC);
}
}else
for(int t=0;t<Qw&&qA()<stop;t++){
zN qj{};
Sol qX;
double high=-1e9,zt=-(t?.62:.48)/n;
int qd=-1;
double zc=-1e9,qu=-1e9,third=-1e9;
Sol ins;int send=0;zN QT{};
double bias=.019/n;
auto qO=[&](zN m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qz||ban[y][q]==qz)return;
double zy=qr[l][u]+qr[y][q]-qr[l][x]-qr[z][q];
if(b==c)zy+=qr[z][x]-qr[y][u];
else zy+=qr[z][r.qH[b]]+qr[r.qH[c-1]][x]-qr[y][r.qH[b]]-qr[r.qH[c-1]][u];
zC X=r.zf[b]-r.zf[a],Y=r.zf[c]-r.zf[b],Z=r.zf[d]-r.zf[c];
zh dc=zR(X,Y+Z)+zR(Y,Z);
zh qi=r.value.qi+dc;
if(qi>r.Ql)return;
double qn=zy-zm*(dc+3*(max(0LL,qi-qk)-max(0LL,r.value.qi-qk)));
if(qn<=zt)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qz)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qH[b]]==qz||ban[r.qH[c-1]][x]==qz)return;
check(z,r.qH[b],a+d-c);check(r.qH[c-1],x,a+d-b);
}
double ql=qn+min(floorGap,weak)*credit+zs*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zc){
third=qu;qu=zc;zc=ql;QT=m;ins=v;send=carry;
}else if(ql>qu){third=qu;qu=ql;}
else third=ql;
};
const int H=close?2:zr(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zd)return;
Qj[i]=Zd;zc=qu=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int zT=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qO({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[zT]){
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
double merit=zc+min(bias,.23*(zc-qu+(close?0:zc-third)));
if(merit>high){
high=merit;qj=QT;qX=ins;qd=send;
zt=max(zt,high-bias-floorGap*credit-zs);
}
}
};
++Zd;
int rad=narrow?17:close?7:zr(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qj.end)break;
for(int k:{qj.Q1,qj.Q6,qj.QK,qj.end})ban[r.at(k-1)][r.at(k)]=qz;
auto [a,b,c,d]=qj;
auto qx=[&](int k){return qq[r.at(k-1)][r.at(k)];};
z0-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qj,qX);
z0+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.za()>zx+1e-12){break;}
if(t>=1&&r.value.qi<=qk&&r.value.za()-z0>zU&&r.value.za()-z0>qS-.175/n){
zU=r.value.za()-z0;Qc=z0;branch=r.qH;
}
if(r.value.za()<zx-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zD(ans,r.qH,zr(2),stop);
bool win=qa.za()>zx+1e-12;
if(win){zY=0;q4=max(6,q4-2);}
else if(++zY%84==0)q4=min(19,q4+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zU>qS?2:.28);
if(win||zY>=340){
if(zY>=340||touched.size()>30)reset();
zY=0;qG=ans;QD=zL(ans);QB=zA(ans);qS=qa.za()-QB;
}else if(zU+Qc>zx-.86/n&&zU>qS+drift*log(z8())){
qG=move(branch);qS=zU;QB=Qc;QD=zL(qG);
}
if(zY&&zY%21==0){
for(int z=0;z<1+q4/7;z++){
int k=1;double qj=-1e9;
for(int x=0;x<25;x++){
int j=1+zr(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qq[u][v]);
if(s>qj){qj=s;k=j;}
}
bump(k);
}
QB=zA(qG);qS=QD.value.za()-QB;
}
}
reset();
}
void search(){
if(QH()){Qo=true;return;}
const double hard=zI-.015;
double qf=min(hard,max(qA()+.75,zI*.35));
if(!qh) QA(min(hard*.2,qA()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zo))qf=min(qf,qA()+.61);
if(qa.qi>qk) rescue(hard);
if(qa.qi>qk||qA()>=qf)return;
QQ();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zo){
for(int t=0;t<3&&!Qo&&qA()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qn);
qR(matching(denom,0.,0.,min(qf*.30,qA()+.29)));
if(Q+qa.qe.qn==denom)break;
}
}
}
if(Qo)return;
zL Zc(ans);
Zc.zZ(min(qf,qA()+.14),16);
if(zo&&qh) zJ(min(qf,qA()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool zU=!qh&&z3<75*n;
qF Qi=q5;
if(!qh&&z5.qi<qk-qk/200){
for(int q3=0;q3<4&&qA()<qf*.13;++q3){
qF qc=bundles(q3<2?q5:ans,.02+q3*.019,q3%2);
if(eval(qc).qi>qk)continue;
zL zv(qc);
qR(qc);
zv.zZ(min(qf,qA()+.023),5);
zD(ans,zv.qH,q3%2,min(qf,qA()+.012));
}
}
double QY=qa.za();
int zY=0;
for(int qp=0;qA()<qf;++qp){
if(qa.za()>QY+1e-8){QY=qa.za();zY=0;}
else ++zY;
if(zY>=5&&qA()>.94&&(n<=68||z3<=9*n))break;
bool qW=!zo&&z5.qi>=qk-qk/200;
if(zU&&!qW&&qA()<qf){
int w=qp%3==0?15:qp%3==1?10:22;
int Qk=min(qp%3==0?620:470,148000/n);
qF zv=Qp(ans,w,Qk,qp%2,qp%3==1?.72:1.,qp%3==1?.2:.78,
min(qf,qA()+.50),true);
if(eval(zv).qi<=qk){
zL tune(zv);
tune.zZ(min(qf,qA()+.03),5);
}
}
if(!qh&&qA()<qf){
int w=qW?5:(qp%3==0?4:qp%3==1?7:9);
bandSearch(ans,w,min(qf,qA()+(qW?.25:.12)));
}
if(qW&&!qh&&qA()<qf){
int qB=qp%3==0?14:qp%3==1?21:10;
int qs=min(520,106000/n);
Qp(qp%3==0?q5:ans,qB,qs,qp%2,
max(1.,marginal*(qp%2?.90:1.04)),qp%3==0?.0:.35,
min(qf,qA()+.49),true);
}
if(qp&&!qh){
double qb=min(qf,qA()+.035);
for(int k=0;k<3&&qA()<qb;++k) remix(ans,qb,qW?10:2);
}
if(zo&&qh&&qp) zJ(min(qf,qA()+.15));
qF old=ans;
qF qc=ans;
if(qp%4==2&&(qW||qh||qp>4)){
qF qu=(!qW&&!qh)?
bundles(q5,.1,zr(2)):qV(q5,zr(2),.6+z8()*2.);
Sol v=eval(qu);
if(v.qi<=qk){
qR(qu);
qc=move(qu);
} else if(qW) qc=q5;
}
if(qp&&qh&&qp%3==1){
qF qu=matching(max(1,Q+qa.qe.qn),zo?0.:5.,.02*z8(),min(qf,qA()+.12));
if(eval(qu).qi<=qk){
qR(qu);
qc=move(qu);
}
}
zL work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zo&&!qW) slice*=.62;
if(qW) slice*=.83;
if(qW&&!qh) slice*=.45;
if(zU&&!qW) slice*=.68;
double reserve=qh?0.:.10;
Zb(work,min(qf-reserve,qA()+slice),qp);
if(!qh&&qA()<qf){
double qb=min(qf,qA()+.050);
zD(ans,work.qH,qp&1,qb);
zD(ans,Qi,!(qp&1),qb);
zD(ans,old,qp&1,qb);
Qi=work.qH;
}
if(qA()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zL polish(ans);
polish.zZ(min(qf,qA()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qi<=qk)Zg(zI-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
