#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zg = long long;
using qB = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qu = 501;
constexpr zg INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q3 = Clock::now();
double zp = 4.30;
double qw(){ return chrono::duration<double>(Clock::now()-Q3).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zv(int count){ return (uint64_t(rng())*count)>>32; }
double zY(){ return (rng()+0.5)/4294967296.; }
struct Reader{
char buffer[65536];
size_t q3=0,size=0;
int qd(){
if(q3==size){
size=fread(buffer,1,sizeof buffer,stdin);
q3=0;
if(!size)return -1;
}
return buffer[q3++];
}
zg qW(bool QQ=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zg value=0;
while (c>='0'&&c<='9'){
value=10*value+c-'0';
c=qd();
}
if(!QQ)return value;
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
int qp=0,zt=0;
Link operator+(Link b) const{ return{qp+b.qp,zt+b.zt}; }
Link operator-(Link b) const{ return{qp-b.qp,zt-b.zt}; }
};
struct zx{
zg zD=0,zS=0;
zx operator+(zx b) const{ return{zD+b.zD,zS+b.zS}; }
zx operator-(zx b) const{ return{zD-b.zD,zS-b.zS}; }
};
zg zT(zx a,zx b){ return b.zD*a.zS-a.zD*b.zS; }
int n,Q,Lo[qu],Hi[qu];
zg qj,qN;
double zs;
zx zo[qu];
Link q4[qu][qu];
qB pre[qu],z5[qu],topo;
bitset<qu> q7[qu],succs[qu];
bool qf=true,zr=true;
struct Sol{
zg qi=INF;
Link qe;
double zd() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zs - qe.zt*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return zd()>qv.zd()+1e-13;
}
};
Sol qa,zB;
qB ans,qS;
bool readProblem(){
n=zu.qW();
if(n<1||n>=qu)return false;
zg Q7=zu.qW();
qj=zu.qW();
zs=1./qj;
for(int i=0;i<n;++i){
Q+=zu.qW(true);
zo[i]={zu.qW(),zu.qW()};
qN+=Q7*zo[i].zS+zu.qW()*zo[i].zD;
if(zT(zo[i],zo[0])) zr=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) q4[i][j].qp=zu.qW(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) q4[i][j].zt=zu.qW(true);
int m=zu.qW();
qf=(m==0);
while (m--){
int u=zu.qW()-1,v=zu.qW()-1;
z5[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qT(n);
for(int u=0;u<n;++u){
Lo[u]=zu.qW()-1;
Hi[u]=zu.qW()-1;
qf &= Lo[u]==0&&Hi[u]==n-1;
qT[u]=pre[u].size();
if(!qT[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q7[u].count()));
for(int v:z5[u]){
q7[v]|=q7[u];
q7[v].set(u);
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
Sol eval(const qB& qc){
if(int(qc.size())!=n)return{};
Sol value{qN,{}};
zg context=0;
bitset<qu> Qj;
int zb=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qj[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qj[v])return{};
Qj.set(u);
value.qi+=context*zo[u].zS;
context+=zo[u].zD;
value.qe=value.qe+q4[zb][u];
zb=u;
}
return value;
}
void qP(const qB& qc){
Sol v=eval(qc);
if(v.qi<zB.qi){
zB=v;
qS=qc;
}
if(v.beats(qa)){
qa=v;
ans=qc;
}
}
bool smallProblem(){
if(n>20)return false;
const int all=(1<<n)-1;
vector<int> qJ(n),qx(n),q9(all+1);
vector<zg> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qJ[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qx[i]|=1<<u;
}
for(int qC=1;qC<=all;++qC)
q9[qC]=q9[qC&(qC-1)]+zo[__builtin_ctz(qC)].zD;
tail[all]=0;
for(int qC=all-1;qC>=0;--qC){
for(int s=qx[__builtin_popcount(qC)]&~qC;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qJ[u]&~qC))
tail[qC]=min(tail[qC],tail[qC|(1<<u)]+q9[qC]*zo[u].zS);
}
}
qB qX;
int qC=0;
for(int k=0;k<n;++k){
for(int s=qx[k]&~qC;s;s&=s-1){
int u=__builtin_ctz(s),qd=qC|(1<<u);
if(!(qJ[u]&~qC)&&tail[qC]==tail[qd]+q9[qC]*zo[u].zS){
qX.push_back(u);
qC=qd;
break;
}
}
}
qP(qX);
if(n>11)return false;
qX.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z7,Sol cur,int qV)->void{
if((++calls&4095)==0&&qw()>zp*.55) done=false;
if(!done)return;
if(z7==all){
if(cur.beats(qa)) qP(qX);
return;
}
for(int s=qx[qX.size()]&~z7;s;s&=s-1){
int u=__builtin_ctz(s),qd=z7|(1<<u);
zg qi=cur.qi+q9[z7]*zo[u].zS;
if(qJ[u]&~z7||qi+tail[qd]>qj)continue;
qX.push_back(u);
visit(visit,qd,{qi,cur.qe+q4[qV][u]},u);
qX.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{qN,{}},n);
return done;
}
qB qZ(const qB& hint,bool qh,double focus){
vector<int> Qd(n),rel(n),QG(n),qT(n),z9(n);
for(int k=0;k<n;++k){
int u=hint[k];
z9[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qd[u]=qh?n-1-Lo[u]:Hi[u];
++QG[Qd[u]];
qT[u]=(qh?z5[u]:pre[u]).size();
}
for(int i=0,zE=0;i<n;++i){
zE+=QG[i];
QG[i]=i+1-zE;
}
qB result;
int zb=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QG[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qT[u]||rel[u]>i||Qd[u]>bound)continue;
Link zR=qh?q4[u][zb]:q4[zb][u];
double bid=-double(z9[u])/n;
if(focus>0)
bid+=focus*(n*(zR.qp/qm-rho*zR.zt)+.04*zY());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qT[pick]=-1;
for(int v:(qh?pre[pick]:z5[pick])) --qT[v];
for(int j=i+1;j<Qd[pick];++j) --QG[j];
result.push_back(pick);
zb=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qB cover(bool qh=false){
qB qt(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qz)->bool{
for(int v:(qh?pre[u]:z5[u])) if(Qc[v]!=qz){
Qc[v]=qz;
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
qB contract(qB qt,bool qh,bool& unique){
vector<zx> size(zo,zo+n);
vector<qB> za(n);
for(int i=0;i<n;++i) za[i]={i};
qB qY;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!za[v].empty()){
zg zC=u<0?0:zT(size[u],size[v]);
if(u<0||(qh?zC>0:zC<0)){
u=v;
tie=false;
} else if(!zC) tie=true;
}
if(tie) unique=false;
auto& dest=qt[u]<0?qY:za[qt[u]];
dest.insert(dest.end(),za[u].begin(),za[u].end());
za[u].clear();
if(qt[u]>=0) size[qt[u]]=size[qt[u]]+size[u];
for(int& p:qt) if(p==u) p=qt[u];
}
if(qh) reverse(qY.begin(),qY.end());
return qY;
}
void Qr(const qB& a,const qB& b,double zn,int Qu){
if(a.empty()||b.empty()||qw()>=zn)return;
const qB* zi[2]={&a,&b};
int QU[qu],where[qu],qJ[qu]={};
int count[2]={int(a.size()),int(b.size())};
zg zD[2][qu]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zi[s])[j];
QU[u]=s;
where[u]=j;
zD[s][j+1]=zD[s][j]+zo[u].zD;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QU[u]!=QU[p]) qJ[u]=max(qJ[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zE=(count[0]+1)*stride;
struct Step{ zg qI; int u,to; };
struct Cell{
zg low=INF;
Step move[2];
int qT=0;
};
vector<Cell> grid(zE);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zO=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zi[s])[index],to=at+(s?1:stride);
if(zO<Lo[u]||zO>Hi[u]||qJ[u]>zO-index||grid[to].low==INF)continue;
zg qs=zo[u].zS*(zD[0][i]+zD[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qT++]={qs,u,to};
}
for(int k=0;k<state.qT;++k) state.move[k].qI-=state.low;
}
}
if(grid[0].low==INF)return;
zg Qv=qj-qN-grid[0].low;
qB qc;
for(int at=0;at!=zE-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qI!=0];
qc.push_back(move.u);
at=move.to;
}
qP(qc);
if(Qv<0)return;
vector<array<double,2>> value(zE);
double zK=1,low=1,high=0;
for(int it=0;it<Qu&&qw()<zn;++it){
double qm=max(1,Q+qa.qe.qp);
auto zR=[&](int u,int v){ return q4[u][v].qp/qm-q4[u][v].zt*rho; };
for(int at=zE-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qT;++k){
const Step& x=cell.move[k];
const auto& ze=grid[x.to];
double future=ze.qT ? -1e100:0.;
for(int h=0;h<ze.qT;++h)
future=max(future,zR(x.u,ze.move[h].u)+value[x.to][h]);
value[at][k]=future-zK*x.qI*zs;
}
}
int zb=n;
zg qM=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zE-1;){
auto& cell=grid[at];
int k=0;
if(cell.qT==2){
k=value[at][1]+zR(zb,cell.move[1].u)>value[at][0]+zR(zb,cell.move[0].u);
if(cell.move[k].qI>qM){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qM-=x.qI;
zb=x.u;
qc.push_back(zb);
at=x.to;
}
qP(qc);
if(constrained) low=zK;
else if(zK>1) high=zK;
else if(Q+qa.qe.qp==qm)break;
else continue;
zK=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qB zq,const qB& qd){
int a[3][qu],l[3]={},id[qu],at[qu],need[qu][3]={};
zg sum[3][qu]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zq[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zo[u].zD;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zS=1;
for(int pass=0;pass<9&&qw()<zp*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qw()>zp*.65)return false;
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
Link e=q4[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zt*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zo[u].zD)*zo[u].zS*zs*zS;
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
Sol r=eval(q);qP(q);
if(r.qi>qj){zS*=10;continue;}
if(zS>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qq[2][qu],QM=1;
bool pr;
template<class F>void QB(F c,double Qy,int Qu,double zb){
double Q1[2][qu]={};
for(int h=0;h<Qu&&qw()<zb;h++){
int a=h&1;
for(int i=0;i<n;i++){
double qk[10]={};
for(int j=0;j<n;j++)if(i!=j){
double q=(a?c(j,i):c(i,j))-Q1[1-a][j];
if(q<=qk[9])continue;
int k=9;
while(k&&q>qk[k-1])qk[k]=qk[k-1],k--;
qk[k]=q;
}
double v=qk[9];
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qy;
Q1[a][i]+=(v-Q1[a][i])*.76;
}
}
memcpy(qq,Q1,sizeof Q1);
}
void braid(qB zq,const qB& qd,int qA,double zS,double qb,bool rev,double Q5){
int m=zq.size();
if(m<2||m>96||qw()>=qb)return;
int nx[qu],id[qu],Qd[qu],Qp[qu],Qt[qu]={};
qB zi[96];
zx suf[qu];
for(int i=0;i<m;i++){
auto& l=zi[i];
for(int u=zq[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int zb=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=zb;id[u]=i;
Qd[u]=rev?n-1-Lo[u]:Hi[u];
Qp[u]=rev?n-1-Hi[u]:Lo[u];
zx a=zo[u];if(rev)swap(a.zS,a.zD);
suf[u]=suf[zb]+a;Qt[u]=Qt[zb]+1;zb=u;
}
}
static zg D[qu][qu],qI[qu][qu];
static double link[qu][qu];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zg zh=qN;
for(int i=0;i<m;i++)for(int u:zi[i]){
zh+=(suf[u].zD-suf[nx[u]].zD)*suf[nx[u]].zS;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zi[i].size())-1;a>=0;a--)for(int b=int(zi[j].size())-1;b>=0;b--){
int u=zi[i][a],v=zi[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q7[x])[y]||Qp[x]>=Qd[y])return INF;
return D[nx[x]][y]+(suf[x].zD-suf[nx[x]].zD)*suf[y].zS;
};
zg x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qI[u][v]=x-z;qI[v][u]=y-z;
}
zh+=D[zi[i][0]][zi[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?q4[v][u]:q4[u][v];
link[u][v]=e.qp/qm-e.zt*rho;
}
if(m>=5&&m<=25){
QB([&](int i,int j){
return (rev?q7[j][i]:q7[i][j])||Qp[i]+1>Qd[j]||Qp[j]>Qd[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qq[0][i]+qq[1][j]);
}
static double A[qu][qu],Z[qu][qu],P[qu][qu];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qI[x][y]*zs*n*zS;};
auto Qy=[&](int p,int q){
if((rev?succs[p]:q7[p])[q]||Qp[p]+1>Qd[q]||Qp[q]>Qd[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zi[i].size())-1;a>=0;a--)for(int b=int(zi[j].size())-1;b>=0;b--){
int u=zi[i][a],v=zi[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qy(u,v),Qy(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qV,zb;zg qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short QA[96];uint64_t key;End top,alt;};
struct Zc{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qV,u;};
vector<Record> hist;hist.reserve(2*qA*n);
State first{};first.alt=nil;first.top={0,-1,n,zh};
for(int i=0;i<m;i++)first.QA[i]=zi[i][0];
vector<State> qU(1,first),zU;
int size=1;while(size<2*m*qA)size*=2;
vector<int> qz(size,-1),who(size);
vector<Zc> buf;buf.reserve(m*qA);
uint64_t QR[qu],zz=67438199;
for(int i=0;i<n;i++){zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;QR[i]=zz;}
double Zg=zS*zs;
double bias[qu];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q5/n;
for(int k=0;k<n;k++){
if(qw()>qb)return;
buf.clear();
for(int s=0;s<int(qU.size());s++){
const auto& p=qU[s];auto a=p.QA;
int Qh=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qd[a[i]]<=k){
if(Qh!=-1||Qd[a[i]]<k){Qh=-2;break;}
Qh=i;
}
if(Qh==-2)continue;
for(int i=Qh<0?0:Qh;i<(Qh<0?m:Qh+1);i++){
int u=a[i];if(u==n||Qp[u]>k)continue;
bool ok=true;
for(int v:(rev?z5[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zg c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qI[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qj?p.top.val+link[p.top.zb][u]:-1e90;
double y=p.alt.qs+c<=qj?p.alt.val+link[p.alt.zb][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Zg+bias[u]-hold,q.qV,u,q.qs+c};
uint64_t key=p.key^QR[u];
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
if(int(buf.size())>qA){
nth_element(buf.begin(),buf.begin()+qA,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qA);
}
zU.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zU[j];
t=qU[b.src];t.key=b.key;t.QA[b.i]=nx[t.QA[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qV,e->zb});e->qV=hist.size()-1;
}
}
qU.swap(zU);
}
for(auto e:{qU[0].top,qU[0].alt})if(e.val>-1e80){
qB qc;
for(int k=e.qV;k>=0;k=hist[k].qV)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qP(qc);
}
}
bool QJ(){
qB ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qP(qZ(ql,false,0));
qP(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qB qt=cover();
qB qd(n,-1),zq;
for(int u=0;u<n;++u){
if(qt[u]<0) zq.push_back(u);
else qd[qt[u]]=u;
}
if(zq.size()==1)return qa.qi<=qj;
if(zq.size()==3&&weave(zq,qd))return true;
int z6=0;
for(int u=0;u<n;u++)z6+=Hi[u]-Lo[u];
if(zq.size()>=4&&int(zq.size())<=min(96,max(24,n/6))&&z6>60*n){
int m=zq.size();
int qA=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qw()<1.6;z++){
braid(zq,qd,z?qA:qA/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zq.size()==2){
qB zi[2];
for(int s=0;s<2;++s)
for(int u=zq[s];u>=0;u=qd[u]) zi[s].push_back(u);
Qr(zi[0],zi[1],min(zp*.65,qw()+.25),22);
}
if(zr)return false;
qB z9(n);
for(int k=0;k<n;++k) z9[topo[k]]=k;
for(int mode=0;mode<14&&qw()<zp*.25;++mode){
bool back=mode%2;
qB forest(n,-1);
if(mode==0) forest=qt;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q5=back?z5[u]:pre[u];
for(int p:q5){
int& old=forest[u];
if(old<0||(back?z9[p]<z9[old]:z9[p]>z9[old])) old=p;
}
}
bool unique=false;
qB qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z9[qc[i]]=i;
Sol v=eval(qc);
qP(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qP(qZ(qc,back,0));
qP(qZ(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zT(zo[x],zo[y])>0;});
qP(qZ(ql,false,0));
qP(qZ(ql,true,0));
return false;
}
bool Qo=false;
qB matching(double qm,double zS,double noise,double qb,const vector<qB>& pieces={}){
const bool q6=!pieces.empty();
int m=q6?int(pieces.size()):n+1;
auto expand=[&](const qB& qd){
qB qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q6) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q6){
Link e=q4[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zt-e.qp/qm;
continue;
}
double w=rho*q4[u][v].zt-q4[u][v].qp/qm;
if(u<n&&v<n){
if(q7[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zS*max(0LL,-zT(zo[u],zo[v]))*zs;
}
qs(u,v)=w+noise*zY()/n;
}
vector<int> zX(m,-1),qd(m,-1),qV(m);
vector<double> zl(m),qE(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QI,double zy=1e70)->bool{
fill(qE.begin(),qE.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QI,zI=-1;
double QL=0;
while (u!=-1){
double zh=u==QI?0:QL-qs(u,qd[u])+zl[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zh+qs(u,j)-zl[j];
if(!forbidden[u*m+j]&&d<qE[j]){
qE[j]=d;
qV[j]=u;
}
if(v<0||qE[j]<qE[v]||(qE[j]==qE[v]&&zX[j]<0)) v=j;
}
if(v<0||qE[v]>1e60||qE[v]>zy+1e-12)return false;
QL=qE[v];
done[v]=1;
zI=v;
u=zX[v];
}
for(int j=0;j<m;++j) if(done[j]) zl[j]+=qE[j]-QL;
while (zI>=0){
u=qV[zI];
zX[zI]=u;
swap(qd[u],zI);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qw()>=qb)return{};
if(!augment(row))return{};
}
if(zr&&zS==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q6) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=q4[qc[i-1]][qc[i]];
internal+=rho*e.zt-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Zb=[&](auto&& dfs,int Qw)->void{
if(qw()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qd[i]);
double Q4=log(qm)-1.+Q/qm-sum-zB.qi*zs;
if(Q4<=qa.zd()+1e-12)return;
vector<int> cycle;
bitset<qu> Qj;
for(int i=0;i<m;++i) if(!Qj[i]){
int size=0;
vector<int> Qz;
for(int u=i;!Qj[u];u=qd[u]){
Qj.set(u);
++size;
if(!locked[qd[u]]) Qz.push_back(u);
}
if(size==m){
leafBound=max(leafBound,Q4);
qP(expand(qd));
return;
}
if(Qz.empty())return;
if(cycle.empty()||Qz.size()<cycle.size()) cycle=move(Qz);
}
auto oldNext=qd,oldOwner=zX;
auto oldPotential=zl;
int QQ=0;
for(int u:cycle){
if(qw()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zX[v]=-1;
forbidden[u*m+v]=1;
double zy=qs(u,v)-zl[v]+Q4-qa.zd();
if(augment(u,zy)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zX=oldOwner;
zl=oldPotential;
locked[v]=1;
++QQ;
}
for(int k=0;k<QQ;++k) locked[qd[cycle[k]]]=0;
};
Zb(Zb,0);
if(complete&&!q6&&leafBound<=qa.zd()+1e-11)
Qo=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z8(m,-1);
int zm=0;
for(int i=0;i<m;++i) if(z8[i]<0){
for(int j=i;z8[j]<0;j=qd[j]) z8[j]=zm;
++zm;
}
priority_queue<Join> Q6;
auto qR=[&](int u,int v){
if(z8[u]==z8[v])return;
int x=qd[u],y=qd[v];
Q6.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zm>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qR(u,v);
while (zm>1){
if(qw()>=qb||Q6.empty())return{};
auto [loss,u,v,x,y]=Q6.top();
Q6.pop();
if(z8[u]==z8[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z8[v];
for(int& id:z8) if(id==old) id=z8[u];
swap(qd[u],qd[v]);
--zm;
for(int i=0;i<m;++i){ qR(u,i);qR(v,i); }
}
return expand(qd);
}
void zL(double qb){
if(n<12)return;
vector<double> z9(n);
qB cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qw()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zv(min(n,120)));
int center=zv(n),pivot=ans[center];
auto zR=[&](int u,int v){return n*(q4[u][v].qp/qm-rho*q4[u][v].zt);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=zY();
switch (iter%4){
case 0: z+=3.*zR(u,v);break;
case 1: z-=2.*max({zR(u,pivot),zR(pivot,u),zR(v,pivot),zR(pivot,v)});break;
case 2: z+=zR(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z9[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z9[a]<z9[b];});
bitset<qu> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qB> QS(1);
for(int i=0;i<n;++i){
if(split[i]) QS.emplace_back();
QS.back().push_back(ans[i]);
}
QS.push_back({n});
qP(matching(qm,0.,0.,min(qb,qw()+.014),QS));
}
}
struct Node{
zg zD,z1;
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
return qa.qi<=qj&&upperLog<=qa.zd()+1e-11;
}
void zk(vector<Node>& q2,vector<Edge>& qe,double qb,bool qO=false,bool full=false){
auto QO=[&](const qB& qX,zg=INF){
if(qO) qP(qB(qX.rbegin(),qX.rend()));
else qP(qX);
};
int end=q2.size()-1;
q2[end].z1=0;
for(int i=end-1;i>=0;--i){
Node& qF=q2[i];
int qP=qF.begin;
for(int j=qF.begin;j<qF.end;++j){
Edge x=qe[j];
if(q2[x.to].z1==INF)continue;
x.qI+=q2[x.to].z1;
qF.z1=min(qF.z1,x.qI);
qe[qP++]=x;
}
qF.end=qP;
for(int j=qF.begin;j<qF.end;++j) qe[j].qI-=qF.z1;
}
if(q2[0].z1>=INF)return;
const zg Ql=qj-qN-q2[0].z1;
qB qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q2[i].begin;
while (qe[e].qI) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QO(qc,qj-Ql);
if(Ql<0)return;
vector<zg> QH(q2.size(),INF);
QH[0]=0;
int z7=0;
for(int i=0;i<end;++i){
auto& qF=q2[i];
int begin=qF.begin;
qF.begin=z7;
if(QH[i]<=Ql) for(int j=begin;j<qF.end;++j){
Edge x=qe[j];
zg qs=QH[i]+x.qI;
if(qs>Ql)continue;
QH[x.to]=min(QH[x.to],qs);
qe[z7++]=x;
}
qF.end=z7;
}
qe.resize(z7);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zg lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto zH=[&](int u,int v){
if(qO) swap(u,v);
return q4[u][v].qp/qm-rho*q4[u][v].zt;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qw()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qw()>=qb)return;
const auto& qF=q2[i];
for(int j=qF.begin;j<qF.end;++j){
Edge& x=qe[j];
const auto& dest=q2[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zH(x.u,qe[p].u));
x.value=qk-lambda*zs*x.qI;
}
}
lambdaUsed=lambda;
int prevJob=n;
zg zQ=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qF=q2[i];
int Qn=qF.begin;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zH(prevJob,qe[p].u);
if(d>qk){qk=d;Qn=p;}
}
const auto& x=qe[Qn];
zQ+=x.qI;
qp+=zH(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zg left=Ql;
qc.clear();
int zb=n;
for(int i=0;i!=end;){
const Node& qF=q2[i];
int Qn=-1;
double qk=-1e80;
for(int p=qF.begin;p<qF.end;++p){
double d=qe[p].value+zH(zb,qe[p].u);
if(d>qk&&qe[p].qI<=left){
qk=d;
Qn=p;
}
}
auto& x=qe[Qn];
qc.push_back(x.u);
left-=x.qI;
zb=x.u;
i=x.to;
}
QO(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zs*(double(Ql)-qj-lambda*zQ+(lambda-1)*Ql);
upperLog=min(upperLog,bound);
if(settled())return;
if(zQ<=Ql&&(lambda==1||zQ==Ql) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zQ>Ql){
lo=lambda; lowGain=qp; lowCost=zQ;
} else{
hi=lambda; highGain=qp; highCost=zQ;
if(lambda==1||zQ==Ql)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qw()>=qb||Ql==0||qm<=1)return;
const double q3=log(qm)-1.+Q/qm-(qj-Ql)*zs;
double zI=qa.zd()-q3;
struct Label{ double zH; zg money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qF,int qV,zg cash,double qK)->void{
if((++calls&2047)==0&&(qw()>=qb||calls>=350000)){
stop=true;
return;
}
if(qF==end){
if(qK>zI+1e-12){
QO(qc);
zI=qa.zd()-q3;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=q2[qF].begin;p<q2[qF].end;++p){
const Edge& x=qe[p];
if(x.qI>cash)continue;
double value=zH(qV,x.u)+x.value;
if(qK+value+(lambda-1)*cash*zs<=zI+1e-12)continue;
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
zg rest=cash-x.qI;
double zJ=qK+zH(qV,x.u)-x.qI*zs;
bool dominated=false;
int *link=&first[p],Qj=0;
while (*link>=0&&Qj++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.zH>=zJ){dominated=true;break;}
if(z.money<=rest&&z.zH<=zJ) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zJ,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zJ);
qc.pop_back();
}
};
explore(explore,0,n,Ql,0.);
}
void QC(double qb){
using Set=bitset<qu>;
if(qf&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qA=0;
for(int u=0;u<n;++u) qA+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qA);
}
if(peak>32&&n>20){
qB qt=cover();
if(count(qt.begin(),qt.end(),-1)>4)return;
}
struct Prefix{ Set z7; uint64_t key; };
uint64_t hashes[qu];
uint64_t zz=913187;
for(int u=0;u<n;++u){
zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;
hashes[u]=zz;
}
vector<Prefix> qU(1),zU;
vector<Node> q2(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qz(65536,-1);
int zh=0;
for(int k=0;k<n;++k){
qB qM;
int Qd=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qM.push_back(u);
if(Hi[u]==k) ++Qd;
}
sort(qM.begin(),qM.end(),[](int a,int b){return Hi[a]<Hi[b];});
zU.clear();
int QV=q2.size();
for(const auto& p:qU){
if((zh&255)==0&&(qw()>qb||qe.size()>680000||q2.size()>240000))return;
q2[zh].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qd;++j) if(!p.z7[qM[j]]){
if(forced>=0){ forced=-2;break; }
forced=qM[j];
}
int branches=0;
if(forced!=-2) for(int u:qM){
if(forced>=0&&Hi[u]>k)break;
if(p.z7[u]||(q7[u]&~p.z7).any())continue;
if(++branches>30)return;
Set add=p.z7;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qz[h]==k&&zU[table[h]].z7!=add) h=(h+1)&65535;
if(qz[h]!=k){
if(zU.size()>=25000)return;
qz[h]=k;
table[h]=int(zU.size());
zU.push_back({add,key});
q2.push_back({q2[zh].zD+zo[u].zD,INF,0,0});
}
qe.push_back({u,QV+table[h],q2[zh].zD*zo[u].zS,0});
}
q2[zh].end=int(qe.size());
++zh;
}
if(zU.empty())return;
qU.swap(zU);
}
if(qw()<qb&&qU.size()==1) zk(q2,qe,qb,false,true);
}
struct zP{
int Q3,Q8,QN,end;
};
struct zN{
qB qH;
int zO[qu];
zx zj[qu];
Sol value;
double qy=0;
zg Ql;
explicit zN(qB qX):qH(move(qX)),value(eval(qH)),Ql(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qH[k];
zO[u]=k;
zj[k+1]=zj[k]+zo[u];
}
}
int at(int i) const{ return i>=0&&i<n?qH[i]:n; }
bool Za(zP m) const{
if(qf)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qH[i];
if(i+d-b>Hi[u])return false;
for(int v:z5[u]) if(zO[v]>=b&&zO[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qH[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zO[v]>=b&&zO[v]<c)return false;
}
int QT=(d-c)-(b-a);
if(QT>0){
for(int k=b;k<c;++k) if(k+QT>Hi[qH[k]])return false;
} else if(QT<0){
for(int k=b;k<c;++k) if(k+QT<Lo[qH[k]])return false;
}
return true;
}
double test(zP m,double qn,Sol& qL,bool QK=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qf&&(a+d-b>Hi[qH[a]]||a<Lo[qH[c]]))return qn;
zg Qg=0;
if(!zr){
zx left=zj[b]-zj[a],middle=zj[c]-zj[b],right=zj[d]-zj[c];
Qg=zT(left,middle+right)+zT(middle,right);
}
zg qi=value.qi+Qg;
if(qi>Ql)return qn;
int QA=at(a-1),tail=at(d),x=qH[a],y=qH[b-1],u=qH[c],v=qH[d-1];
Link zC=q4[QA][u]+q4[y][tail]-q4[QA][x]-q4[v][tail];
if(b==c) zC=zC+q4[v][x]-q4[y][u];
else{
int f=qH[b],l=qH[c-1];
zC=zC+q4[v][f]+q4[l][x]-q4[y][f]-q4[l][u];
}
double charge=Qg*zs+rho*zC.zt;
if(qi>qj||value.qi>qj)
charge+=qy*zs*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zh=Q+value.qe.qp;
double gainChange=0;
if(zC.qp){
if(zh>0&&zh+zC.qp>0){
double r=double(zC.qp)/zh;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zC.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QK&&!Za(m)))return qn;
qL={qi,value.qe+zC};
return deltaScore;
}
void apply(zP m,Sol qL){
auto [a,b,c,d]=m;
auto begin=qH.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qL;
if(value.beats(qa)||value.qi<zB.qi) qP(qH);
}
void z2(double qb,int sweeps){
Ql=max(qj,value.qi);
qy=value.qi>qj?1e9:0;
qB anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qw()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zv(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qw()>=qb)return;
double qn=1e-13;
Sol qL;
zP qk{};
auto consider=[&](zP m){
Sol zJ;
double d=test(m,qn,zJ);
if(d>qn){
qn=d;
qk=m;
qL=zJ;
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
apply(qk,qL);
Ql=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qu],inE[qu];
void Qx(){
int z6=0;for(int i=0;i<n;i++)z6+=Hi[i]-Lo[i];
pr=z6>=70*n&&n>50&&qw()<1.14;
if(pr&&!zr&&qj>=zB.qi&&qj-zB.qi<=qj/82)
QM=clamp(.047*qj/(qj-zB.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qB s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zT(zo[i],zo[j])>0;});
int loc[qu];
zx cum[qu];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zo[s[i]];}
static float ql[qu][qu];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*q4[i][j].zt-q4[i][j].qp/qm;
if(!zr){
zx p=zo[i]+zo[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zT(zo[s[k]],p)>0) l=k+1;
else h=k;
}
zg d=zT(zo[s[a]],cum[l]-cum[a+1])+zT(cum[b]-cum[l],zo[s[b]]);
if(loc[i]>loc[j])d+=zT(zo[j],zo[i]);
z+=d*zs*.95*QM;
}
ql[i][j]=z;
}
if(pr){
QB([&](int i,int j){
return q7[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q7[j]).any()?0.:-double(ql[i][j]);},zr?.34:.64,15,qw()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qq[0][i]+qq[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(q7[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q7[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zP propose(const zN& qc){
int i=zv(n),j=0;
unsigned kind=zv(16);
if(kind<8){
int u=qc.qH[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z9=min(zv(wanted.size()),zv(wanted.size()));
j=qc.zO[wanted[z9]];
if(rev) swap(i,j);
if(j==i+1)return{};
int len=1;
if(kind>=2) len+=zv(kind>=6?min(33,n):7);
if(zv(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}
if(j>i)return{max(0,i+1-len),i+1,i+1,j};
int split=max(j+1,i+1-len);
return{j,split,split,i+1};
}
if(kind>=13) j=zv(n);
else{
int qD=min(n,kind<11?13:49);
j=i+zv(2*qD+1)-qD;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z6=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zv(min(z6/2,8));
int right=zv(2)?left:1+zv(min(z6-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zv(min(z6-1,12));
int k=zv(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QY(zN& r,double temp){
int i=zv(n);
int len=1;
if(zv(3)) len+=zv(min(n-i,zv(3)?4:14));
int e=i+len;
const qB& qH=r.qH;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qH[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zO[p]<i) lo=max(lo,r.zO[p]+1);
for(int s:z5[u]) if(r.zO[s]>=e) hi=min(hi,r.zO[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qH[i],y=qH[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zR=[&](int a,int b){
return q4[a][b].qp*slope-q4[a][b].zt*rho;
};
auto insert=[&](int a,int b){
return zR(a,x)+zR(y,b)-zR(a,b);
};
zx load=r.zj[e]-r.zj[i];
double zc[qu];
zg spare=r.Ql-r.value.qi;
zc[i]=insert(r.at(i-1),r.at(e));
double qk=zc[i];
for(int j=i-1;j>=lo;--j){
int u=qH[j];
if(Hi[u]<j+len){lo=j+1;break;}
zg qs=zT(r.zj[i]-r.zj[j],load);
zc[j]=qs<=spare?insert(r.at(j-1),u)-qs*zs:-1e80;
qk=max(qk,zc[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qH[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zg qs=zT(load,r.zj[j+len]-r.zj[e]);
zc[j]=qs<=spare?insert(u,r.at(j+len))-qs*zs:-1e80;
qk=max(qk,zc[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zc[j]+9*temp>qk) sum+=exp((zc[j]-qk)/temp);
zc[j]=sum;
}
int j=lower_bound(zc+lo,zc+hi+1,zY()*sum)-zc;
if(j==i||j>hi)return;
zP m=j<i?zP{j,i,i,e}:zP{i,e,e,j+len};
Sol qL;
if(r.test(m,-1e50,qL,true)>-1e50) r.apply(m,qL);
}
void zF(qB a,qB b,bool qh,double qb){
if(a==b||qw()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qu],ib[qu];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qU(1,{0,0}),qd;
vector<Node> q2;
vector<Edge> qe;
q2.reserve(12*n);
qe.reserve(20*n);
q2.push_back({0,INF,0,0});
int index[qu]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qw()>=qb)return;
int q3=q2.size();
qd.clear();
for(auto Q9:qU){
int x=Q9.x,y=Q9.y;
q2[at].begin=int(qe.size());
auto extend=[&](int u){
int zO=qh?n-1-k:k;
if(zO<Lo[u]||zO>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zx q8=zo[u];
if(qh) swap(q8.zD,q8.zS);
if(index[i]<q3){
index[i]=int(q2.size());
q2.push_back({q2[at].zD+q8.zD,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q2[at].zD*q8.zS,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q2[at++].end=int(qe.size());
}
if(qd.empty())return;
qU.swap(qd);
}
zk(q2,qe,qb,qh);
}
void bridge(zN& r,double temp){
int k=zv(n),u=r.qH[k];
bool qh=zv(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zv(adj.size()),zv(adj.size()))],j=r.zO[v];
if(qh) swap(k,j);
if(j==k+1)return;
zP qk{};
Sol pick;
double zp=temp*log(zY());
auto qR=[&](zP m){
Sol val;
double d=r.test(m,zp,val);
if(d>zp){zp=d;qk=m;pick=val;}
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
void Zd(zN& qY,double qb,int qo){
double begin=qw();
if(qb<=begin)return;
bool q1=!zr&&zB.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zr&&qf) heat*=.48;
if(!zr&&qf&&!qo) heat=.094/n;
if(!q1&&!zr&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qB checkpoint=qY.qH;
qY.Ql=q1&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qw()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((q1||zr?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qf&&!q1){
qB qa=ans;
zF(qa,qY.qH,qo&1,min(qb,qw()+.006));
zF(checkpoint,qY.qH,!(qo&1),min(qb,qw()+.006));
checkpoint=qY.qH;
nextJoin+=.16;
}
qY.qy=5+200*t*t*t;
if(t>.83&&qY.value.qi>qj) qY=zN(ans);
if(t>.83) qY.Ql=qj;
if(!q1&&!zr){
for(int k=0;k<100;++k) bridge(qY,temp*.87);
int moves=qf?10:52;
for(int k=0;k<moves;++k) QY(qY,temp*.92);
}
for(int q8=0,zE=q1||zr?1024:448;q8<zE;++q8){
zP move=propose(qY);
if(!move.end)continue;
Sol qL;
double zy=temp*log(zY());
if(qY.test(move,zy,qL)>zy) qY.apply(move,qL);
}
}
}
qB Qq(qB ref,int qD,int qA,bool qO,double zS,
double bias,double qb,bool zW=false){
using zM=uint64_t;
if(qw()>=qb||int(ref.size())!=n)return{};
if(qO) reverse(ref.begin(),ref.end());
int loc[qu],rel[qu],Qd[qu];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qD,qO?n-1-Hi[u]:Lo[u]);
Qd[u]=min(i+qD,qO?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qO?q4[v][u]:q4[u][v];
return n*(e.qp/qm-rho*e.zt);
};
double row[qu]={},col[qu]={};
for(int q8=0;q8<4&&bias>0;++q8){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qD-1);
int right=a==n?n:min(n,loc[a]+2*qD+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q8&1)?b:a,v=(q8&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qd[u]<n-1)continue; }
else if(rel[u]+1>Qd[v]||Qd[u]+1<rel[v] ||
(qO?q7[v][u]:q7[u][v]))continue;
double z=worth(u,v)-((q8&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q8&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q6((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q6[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zh{int u,zf;};
struct End{double qK;int u,zf;};
struct Group{zM qC;End qk,qv;};
vector<Zh> history;
history.reserve(2*qA*n);
vector<Group> qG,qd;
const End empty{-1e80,n,-1};
qG.push_back({(zM(1)<<qD)-1,{0,n,-1},empty});
int size=1;
while (size<qA*(4*qD+8)) size*=2;
vector<int> Q2(size,-1),qz(size,-1);
vector<zM> keys(size);
qd.reserve(qA*(qD+2));
vector<Node> q2;
vector<Edge> qe;
struct Proposal{int from,u,ze;};
vector<Proposal> list;
vector<int> zZ;
int Qe=0;
if(zW){
q2.reserve(n*qA+1);
q2.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qA*4));
list.reserve(qA*(qD+2));
zZ.resize(qA*(qD+2)+1);
}
const double Zg=(qO?-1.:1.)*n*zS*zs;
for(int k=0;k<n;++k){
if((k&3)==0&&qw()>=qb)return{};
int left=k-qD,right=min(n-1,k+qD);
zM need[64]={},zn[64]={},released=0;
zM full=(zM(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zM(1)<<p;
zn[max(0,Qd[u]-k)]|=zM(1)<<p;
for(int a:(qO?z5[u]:pre[u]))
if(loc[a]>=left) need[p]|=zM(1)<<(loc[a]-left);
}
for(int d=1;d<=qD;++d) zn[d]|=zn[d-1];
qd.clear();
list.clear();
for(const Group& g:qG){
zM z4=full&~g.qC;
zM qx=z4&released;
if(!(g.qC&1)) qx&=1;
for(int d=0;d<qD&&qx;++d){
zM Qm=z4&zn[d];
if(__builtin_popcountll(Qm)>=d+1){qx&=Qm;break;}
}
if(!qx)continue;
const double* a=&q6[g.qk.u*(n+1)];
const double* b=&q6[g.qv.u*(n+1)];
zx crossed;
while (qx){
int p=__builtin_ctzll(z4);
int u=ref[left+p];
zM bit=zM(1)<<p;
z4^=bit;
if(qx&bit){
qx^=bit;
if(!(need[p]&~g.qC)){
double s=g.qk.qK+a[u],t=g.qv.qK+b[u];
double value=max(s,t)-Zg*zT(crossed,zo[u]);
if(k==n-1) value+=q6[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zf:g.qv.zf};
zM ze=(g.qC|bit)>>1;
int h=int((ze*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&qd[Q2[h]].qC!=ze) h=(h+1)&(size-1);
if(qz[h]!=k){
qz[h]=k;
keys[h]=ze;
Q2[h]=int(qd.size());
qd.push_back({ze,end,empty});
} else{
auto& e=qd[Q2[h]];
if(end.qK>e.qk.qK){e.qv=e.qk;e.qk=end;}
else if(end.qK>e.qv.qK) e.qv=end;
}
if(zW) list.push_back({Qe+int(&g-qG.data()),u,Q2[h]});
}
}
crossed=crossed+zo[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qA){
nth_element(qd.begin(),qd.begin()+qA,qd.end(),
[](const Group& a,const Group& b){return a.qk.qK>b.qk.qK;});
if(zW){
zM Qf=(zM(1)<<qD)-1;
for(int i=qA;i<int(qd.size());++i) if(qd[i].qC==Qf){
swap(qd[i],qd[qA-1]);
break;
}
}
qd.resize(qA);
}
if(zW){
int q3=q2.size();
q2.resize(q3+qd.size(),{0,INF,0,0});
fill(zZ.begin(),zZ.end(),-1);
for(int i=0;i<int(qd.size());++i){
zM key=qd[i].qC;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qz[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qz[h]!=k)return{};
zZ[Q2[h]]=q3+i;
}
int it=0;
for(int j=Qe;j<q3;++j){
Node& qF=q2[j];
qF.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zZ[x.ze];
if(to<0)continue;
int u=x.u;
zx q8=zo[u];
if(qO) swap(q8.zD,q8.zS);
q2[to].zD=qF.zD+q8.zD;
qe.push_back({u,to,qF.zD*q8.zS,0});
}
qF.end=qe.size();
}
Qe=q3;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zf});
e.zf=int(history.size())-1;
};
save(g.qk);
if(g.qv.qK>-1e75) save(g.qv);
}
qG.swap(qd);
}
qB qc;
for(int i=qG[0].qk.zf;i>=0;i=history[i].zf) qc.push_back(history[i].u);
if(!qO) reverse(qc.begin(),qc.end());
qP(qc);
if(zW&&qw()<qb) zk(q2,qe,qb,qO);
return qc;
}
void bandSearch(qB zh,int w,double qb){
if(qw()>=qb||zh.empty())return;
vector<Node> q2;
vector<Edge> qe;
q2.reserve(65536);
qe.reserve(230000);
q2.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qu],qJ[qu];
for(int k=0;k<n;++k) where[zh[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qw()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zh[j];
int qC=0;
for(int p:pre[u]) if(where[p]>=left) qC|=1<<(where[p]-left);
qJ[j-left]=qC;
}
int nextLayer=q2.size();
qd.clear();
unsigned qx=0;
for(int i=max(0,left);i<=right;++i){
int u=zh[i];
if(Lo[u]<=k&&k<=Hi[u]) qx|=1u<<(i-left);
}
for(int qC:masks){
int id=startLayer++;
q2[id].begin=qe.size();
zg zD=q2[id].zD;
unsigned q5=(qC&1)?qx&~qC:qx&1;
for(;q5;q5&=q5-1){
int j=__builtin_ctz(q5);
if(qJ[j]&~qC)continue;
int u=zh[left+j],ze=(qC|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(ze)>>w)>(w==7?2:1))continue;
if(lookup[ze]<nextLayer){
lookup[ze]=q2.size();
q2.push_back({zD+zo[u].zD,INF,0,0});
qd.push_back(ze);
}
qe.push_back({u,lookup[ze],zD*zo[u].zS,0});
}
q2[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zk(q2,qe,qb);
}
void remix(const qB& qc,double qb,int Qu){
qB zi[2];
int run=1+zv(6),QU=0;
for(int u:qc){
if(!zv(run)) QU^=1;
zi[QU].push_back(u);
}
Qr(zi[0],zi[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qw()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q2=back?pre:z5;
for(int u:topo){
auto& qe=q2[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zv(i+1)]);
}
qB qc=contract(cover(back),back,unique);
qP(qc);
if(qa.qi>qj) qP(qZ(qc,back,0));
}
for(int it=0;qa.qi>qj&&qw()<qb;++it){
if(!qS.empty()){
zN work(qS);
work.z2(min(qb,qw()+.08),12);
if(qa.qi>qj) bandSearch(qS,4,qb);
if(qa.qi>qj&&qw()<qb)
Qq(qS,14+it%3*5,160,it%2,1e11,0.,min(qb,qw()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qw()<qb;++t) remix(qS,qb,0);
}
if(qa.qi<=qj)return;
qB qt(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q5=back?z5[u]:pre[u];
if(!q5.empty()) qt[u]=q5[zv(q5.size())];
}
qB qc=contract(qt,back,unique);
qP(qc);
for(int dir=0;dir<2;++dir){
qB qL=qZ(qc,dir,0);
qP(qL);
if(qa.qi<=qj)return;
if(!qL.empty()&&qw()<qb){
zN repair(qL);
repair.z2(min(qb,qw()+.04),8);
}
}
}
}
qB bundles(const qB& Qf,double jitter,bool inverse){
struct Block{
qB qc;
int rel,Qd;
double center;
bitset<qu> in,qV,qd;
};
vector<Block> za(n);
int zX[qu],Qs[qu];
for(int k=0;k<n;++k){
int u=Qf[k];
zX[u]=u;
Qs[u]=k;
auto& b=za[u];
b.qc={u};
b.rel=Lo[u];b.Qd=Hi[u];
b.qV=q7[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto zG=[&](int u,int v){
return n*(q4[u][v].qp/max(1.,Q+88000.*(n-1))-q4[u][v].zt*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qK=zG(u,v);
double row=out[0]==v&&out.size()>1?zG(u,out[1]):zG(u,out[0]);
double col=in[0]==u&&in.size()>1?zG(in[1],v):zG(in[0],v);
double zC=qK-.5*(row+col);
double zK=zC+.27*qK+jitter*(zY()-.5);
zK-=.12*abs(Qs[u]-Qs[v])/n;
if(zK>.034) bids.emplace_back(-zK,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zX[u],b=zX[v];
if(a==b)continue;
auto& x=za[a];auto& y=za[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qV&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qV|y.qV)&~all;
auto z5=(x.qd|y.qd)&~all;
if((pre&z5).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qd,y.Qd-len,n-sz-int(z5.count())});
if(lo>hi)continue;
for(int z:y.qc) zX[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qd=hi;x.in=all;x.qV=pre;x.qd=z5;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=za[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qd+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qB hint;
for(auto [t,a]:sorted){
auto& qc=za[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qZ(hint,inverse,0);
}
void QW(double stop,double heat){
if(n<6||qw()>=stop)return;
double begin=qw();
int tries=0;
static int ban[qu][qu];
static int qz=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qu]={},in[qu]={};
auto w=[&](int u,int v){
Link z=q4[u][v];return z.qp*denom-z.zt*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qq[0][i];
in[i]=.095*in[i]+1.81*qq[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z6=0; for(int i=0;i<n;i++)z6+=Hi[i]-Lo[i];
bool narrow=z6<n*100;
double qm=heat/n;
int Qj[qu]={},Zf=0;
qB qG=ans;
double qV=qa.zd();
static float qs[qu][qu];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qu][qu];
vector<pair<int,int>> touched;
auto zE=[&](const qB& a){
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
int z0=0,q9=6;
zN QF(ans);
double QD=0;
while(qw()<stop){
double rent=0;
if(QM>1){
qV=QF.value.zd()-QD;
rent=(QM-1)*zs*clamp(6.2*(stop-qw())/(stop-begin)-.54,0.,1.);
}
zN r=QF;
double z3=QD,Qb=0;
qB branch;
double zV=-1e90;
double zA=qa.zd();
++tries;++qz;
int op=0;
double ticket=zY()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zv(q9);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zv(2);
double zw=qm*(.3+zY())*(1.25-.82*(qw()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zv(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zO[list[zv(min(7,int(list.size())))]];
}
if(op==3){
int l=min(n-1,Qw);
cut=zv(n+1-l);
if(zv(2))cut+=l;
}
for(int z=op==1?2+zv(14):0;z>0;--z){
int k=1+zv(n-1);
if(loss(r.at(k-1),r.at(k))>loss(r.at(cut-1),r.at(cut)))cut=k;
}
r.Ql=qj+qj/800;
r.qy=3;
if(QM>1||(!narrow&&zv(8))){
struct Zc{
zN r;
int Qm;
double qy;
};
struct Pick{
zP m;Sol v;
int qd,who,u,vv;
double qK,tax;
};
vector<Zc> qU,QE;
qU.reserve(10);QE.reserve(10);
qU.push_back({QF,cut,QD});
double QZ=.81+.14*zY();
int Qk=4+zv(4);
static int Qc[qu][qu];
for(int z=0;z<min(Qw,17)&&qw()<stop;z++){
Pick top[10];int num=0;
double qn=qV-.24/n;
for(int j=0;j<int(qU.size());j++){
auto& qF=qU[j];auto& p=qF.r;
int k=qF.Qm;
Qc[p.at(k-1)][p.at(k)]=qz;
double zh=p.value.zd()-qF.qy;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qH[a]]||Lo[p.qH[b]]>a)return;
int l=p.at(a-1),x=p.qH[a],m=p.qH[b-1],y=p.qH[b],h=p.qH[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qz)return;
zg Qg=mode==0?0:zT(p.zj[b]-p.zj[a],p.zj[d]-p.zj[b]);
if(mode&&p.value.qi+Qg>qj)return;
double q=zh+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qg*zs;
double val=q+QZ*loss(u,v)-rent*(p.value.qi+Qg-QF.value.qi);
if(val+.3*zw<=qn)return;
val+=.3*zw*zY();
if(val<=qn)return;
int zO=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zO=r;break;}
if(zO<num&&val<=top[zO].qK)return;
zP mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Za(mv))return;
tsol={p.value.qi+Qg,p.value.qe+q4[l][y]+q4[m][t]+q4[h][x]-q4[l][x]-q4[m][y]-q4[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qF.qy+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zO==num)num=min(num+1,Qk);
while(zO&&top[zO-1].qK<val){top[zO]=top[zO-1];zO--;}
top[zO]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qk)qn=top[num-1].qK;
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
if(k)for(int v:outE[p.qH[k-1]]){
add(p.zO[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qH[k]]){
add(1+p.zO[v],false);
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
int i=p.zO[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qH[k]]){
int i=p.zO[u]+1;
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
else if(qf)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QE.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QE.push_back({qU[p.who].r,p.qd,p.tax});
auto& row=QE.back().r;
row.apply(p.m,p.v);
double qK=p.v.zd()-p.tax-rent*(p.v.qi-QF.value.qi);
if(qK>max(zV,qV-.16/n)){zV=qK;branch=row.qH;Qb=p.tax;}
}
if(qa.zd()>zA+1e-12)break;
qU.swap(QE);
}
}else
for(int t=0;t<Qw&&qw()<stop;t++){
zP qk{};
Sol qL;
double high=-1e9,zy=-(t?.62:.48)/n;
int qd=-1;
double zf=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zP QX{};
double bias=.019/n;
auto qR=[&](zP m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qz||ban[y][q]==qz)return;
double zC=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zC+=qs[z][x]-qs[y][u];
else zC+=qs[z][r.qH[b]]+qs[r.qH[c-1]][x]-qs[y][r.qH[b]]-qs[r.qH[c-1]][u];
zx X=r.zj[b]-r.zj[a],Y=r.zj[c]-r.zj[b],Z=r.zj[d]-r.zj[c];
zg dc=zT(X,Y+Z)+zT(Y,Z);
zg qi=r.value.qi+dc;
if(qi>r.Ql)return;
double qp=zC-zs*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zy)return;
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
double ql=qp+min(floorGap,weak)*credit+zw*zY();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zf){
third=qv;qv=zf;zf=ql;QX=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zv(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qj[i]==Zf)return;
Qj[i]=Zf;zf=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int QA=r.at(a-1),tail=r.at(b);
int x=r.qH[a],y=r.qH[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qH[b+k-1]]>a+k-1)break;
qR({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[QA]){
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
if(zf>-1e8){
double merit=zf+min(bias,.23*(zf-qv+(close?0:zf-third)));
if(merit>high){
high=merit;qk=QX;qL=ins;qd=send;
zy=max(zy,high-bias-floorGap*credit-zw);
}
}
};
++Zf;
int rad=narrow?17:close?7:zv(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qH[cut-1]]){scan(r.zO[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qH[cut]]){scan(r.zO[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q3,qk.Q8,qk.QN,qk.end})ban[r.at(k-1)][r.at(k)]=qz;
auto [a,b,c,d]=qk;
auto qy=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z3-=qy(a)+qy(b)+qy(d)+(b==c?0:qy(c));
r.apply(qk,qL);
z3+=qy(a)+qy(a+d-c)+qy(d)+(b==c?0:qy(a+d-b));
if(qa.zd()>zA+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.zd()-z3>zV&&r.value.zd()-z3>qV-.175/n){
zV=r.value.zd()-z3;Qb=z3;branch=r.qH;
}
if(r.value.zd()<zA-1./n)break;
cut=qd;
}
if(!qf&&tries%87==0)zF(ans,r.qH,zv(2),stop);
bool win=qa.zd()>zA+1e-12;
if(win){z0=0;q9=max(6,q9-2);}
else if(++z0%84==0)q9=min(19,q9+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zV>qV?2:.28);
if(win||z0>=340){
if(z0>=340||touched.size()>30)reset();
z0=0;qG=ans;QF=zN(ans);QD=zE(ans);qV=qa.zd()-QD;
}else if(zV+Qb>zA-.86/n&&zV>qV+drift*log(zY())){
qG=move(branch);qV=zV;QD=Qb;QF=zN(qG);
}
if(z0&&z0%21==0){
for(int z=0;z<1+q9/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zv(n-1),u=qG[j-1],v=qG[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QD=zE(qG);qV=QF.value.zd()-QD;
}
}
reset();
}
void coarse(double until){
if(qw()+.035>until||n<80||!qf)return;
static Link full[qu][qu];
static double reserve[2][qu];
zx jobs[qu];
qB O[qu],I[qu];
memcpy(jobs,zo,sizeof zo);
memcpy(full,q4,sizeof q4);
memcpy(reserve,qq,sizeof qq);
int count=n,q0=Q;zg b0=qN;
bool QP=pr;
double r0=QM;
for(int i=0;i<n;i++){O[i]=outE[i];I[i]=inE[i];}
for(int round=0;round<5&&qw()+.024<until;round++){
int m=clamp(int(n*(.17+.44*zY())),12,n-1);
double qm=1./max(1,Q+qa.qe.qp);
vector<pair<double,int>> qX;
for(int i=1;i<n;i++){
int u=ans[i-1],v=ans[i];
auto zG=[&](int u,int v){return qm*q4[u][v].qp-rho*q4[u][v].zt;};
double x=QP?reserve[0][u]+reserve[1][v]:0;
if(!O[u].empty()&&!I[v].empty())x=.58*x+.21*(zG(u,O[u][0])+zG(I[v][0],v));
qX.emplace_back(zG(u,v)-x+zY()*(.12+.35*(round%2))/n,i);
}
nth_element(qX.begin(),qX.begin()+m-1,qX.end());
bitset<qu> split;
for(int i=0;i<m-1;i++)split.set(qX[i].second);
vector<qB> parts(1);
for(int i=0;i<n;i++){
if(split[i])parts.push_back({});
parts.back().push_back(ans[i]);
}
qB solution=ans,oldBackup=qS;
Sol z=qa,w=zB;
n=m;
for(int i=0;i<m;i++){
zx f;
for(int j=0;j<int(parts[i].size());j++){
int u=parts[i][j];
qN+=f.zD*jobs[u].zS;
if(j)Q+=full[parts[i][j-1]][u].qp;
f=f+jobs[u];
}
zo[i]=f;
q4[i][m]=q4[m][i]={};
for(int j=0;j<m;j++)q4[i][j]=i==j?Link{}:full[parts[i].back()][parts[j].front()];
}
q4[m][m]={};
ans.resize(m);iota(ans.begin(),ans.end(),0);
qS=ans;zB=qa=eval(ans);
Qx();
QW(min(until,qw()+.126),.079*m/count);
qB qL;
for(int j:ans)qL.insert(qL.end(),parts[j].begin(),parts[j].end());
n=count;Q=q0;qN=b0;qa=z;zB=w;ans=solution;qS=oldBackup;
memcpy(zo,jobs,sizeof zo);memcpy(q4,full,sizeof q4);
qP(qL);
}
for(int i=0;i<n;i++){outE[i]=move(O[i]);inE[i]=move(I[i]);}
pr=QP;QM=r0;
memcpy(qq,reserve,sizeof qq);
}
void search(){
if(QJ()){Qo=true;return;}
const double hard=zp-.015;
double qg=min(hard,max(qw()+.75,zp*.35));
if(!qf) QC(min(hard*.2,qw()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qf)qg=hard-.02;
if(range>=n*95&&(qf||zr))qg=min(qg,qw()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qw()>=qg)return;
Qx();
if(qf){
qP(matching(max(1.,Q+91000.*(n-1)),0.,0.,qg*.28));
if(zr){
for(int t=0;t<3&&!Qo&&qw()<qg*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qP(matching(denom,0.,0.,min(qg*.30,qw()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qo)return;
zN Ze(ans);
Ze.z2(min(qg,qw()+.14),16);
if(zr&&qf) zL(min(qg,qw()+.65));
int z6=0;
for(int u=0;u<n;++u) z6+=Hi[u]-Lo[u];
bool zV=!qf&&z6<75*n;
qB Qi=qS;
if(!qf&&zB.qi<qj-qj/200){
for(int q8=0;q8<4&&qw()<qg*.13;++q8){
qB qc=bundles(q8<2?qS:ans,.02+q8*.019,q8%2);
if(eval(qc).qi>qj)continue;
zN zz(qc);
qP(qc);
zz.z2(min(qg,qw()+.023),5);
zF(ans,zz.qH,q8%2,min(qg,qw()+.012));
}
}
double Q0=qa.zd();
int z0=0;
for(int qo=0;qw()<qg;++qo){
if(qa.zd()>Q0+1e-8){Q0=qa.zd();z0=0;}
else ++z0;
if(z0>=5&&qw()>.94&&(n<=68||z6<=9*n))break;
bool q1=!zr&&zB.qi>=qj-qj/200;
if(zV&&!q1&&qw()<qg){
int w=qo%3==0?15:qo%3==1?10:22;
int Qk=min(qo%3==0?620:470,148000/n);
qB zz=Qq(ans,w,Qk,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qg,qw()+.50),true);
if(eval(zz).qi<=qj){
zN tune(zz);
tune.z2(min(qg,qw()+.03),5);
}
}
if(!qf&&qw()<qg){
int w=q1?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qg,qw()+(q1?.25:.12)));
}
if(q1&&!qf&&qw()<qg){
int qD=qo%3==0?14:qo%3==1?21:10;
int qA=min(520,106000/n);
Qq(qo%3==0?qS:ans,qD,qA,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qg,qw()+.49),true);
}
if(qo&&!qf){
double qb=min(qg,qw()+.035);
for(int k=0;k<3&&qw()<qb;++k) remix(ans,qb,q1?10:2);
}
if(zr&&qf&&qo) zL(min(qg,qw()+.15));
qB old=ans;
qB qc=ans;
if(qo%4==2&&(q1||qf||qo>4)){
qB qv=(!q1&&!qf)?
bundles(qS,.1,zv(2)):qZ(qS,zv(2),.6+zY()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qP(qv);
qc=move(qv);
} else if(q1) qc=qS;
}
if(qo&&qf&&qo%3==1){
qB qv=matching(max(1,Q+qa.qe.qp),zr?0.:5.,.02*zY(),min(qg,qw()+.12));
if(eval(qv).qi<=qj){
qP(qv);
qc=move(qv);
}
}
zN work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zr&&!q1) slice*=.62;
if(q1) slice*=.83;
if(q1&&!qf) slice*=.45;
if(zV&&!q1) slice*=.68;
double reserve=qf?0.:.10;
Zd(work,min(qg-reserve,qw()+slice),qo);
if(!qf&&qw()<qg){
double qb=min(qg,qw()+.050);
zF(ans,work.qH,qo&1,qb);
zF(ans,Qi,!(qo&1),qb);
zF(ans,old,qo&1,qb);
Qi=work.qH;
}
if(qw()>=qg-reserve-.001&&reserve>0){
bandSearch(ans,4,qg);
break;
}
zN polish(ans);
polish.z2(min(qg,qw()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qo&&!settled()&&qa.qi<=qj){
if(qf&&n>=80&&qw()<zp*.50){QW(zp*.57,.089);coarse(zp*.75);}
QW(zp-.016,.089);
}
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
