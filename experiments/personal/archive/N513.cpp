#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zk = long long;
using qF = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qz = 501;
constexpr zk INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zL = 4.30;
double qy(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zs(int count){ return (uint64_t(rng())*count)>>32; }
double z4(){ return (rng()+0.5)/4294967296.; }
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
zk qV(bool QM=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zk value=0;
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
} zv;
struct Link{
int qr=0,zy=0;
Link operator+(Link b) const{ return{qr+b.qr,zy+b.zy}; }
Link operator-(Link b) const{ return{qr-b.qr,zy-b.zy}; }
};
struct zF{
zk zE=0,z0=0;
zF operator+(zF b) const{ return{zE+b.zE,z0+b.z0}; }
zF operator-(zF b) const{ return{zE-b.zE,z0-b.z0}; }
};
zk zT(zF a,zF b){ return b.zE*a.z0-a.zE*b.z0; }
int n,Q,Lo[qz],Hi[qz];
zk qj,zm;
double zt;
zF zA[qz];
Link zu[qz][qz];
qF pre[qz],z3[qz],topo;
bitset<qz> q2[qz],succs[qz];
bool qg=true,za=true;
struct Sol{
zk qi=INF;
Link qe;
double q0() const{
return log(max(1e-100,double(Q+qe.qr))) - qi*zt - qe.zy*rho;
}
bool beats(const Sol& qv) const{
if(qi==INF)return false;
if(qi>qj||qv.qi>qj)return qi<qv.qi;
return q0()>qv.q0()+1e-13;
}
};
Sol qa,z8;
qF ans,q8;
bool readProblem(){
n=zv.qV();
if(n<1||n>=qz)return false;
zk Q5=zv.qV();
qj=zv.qV();
zt=1./qj;
for(int i=0;i<n;++i){
Q+=zv.qV(true);
zA[i]={zv.qV(),zv.qV()};
zm+=Q5*zA[i].z0+zv.qV()*zA[i].zE;
if(zT(zA[i],zA[0])) za=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zu[i][j].qr=zv.qV(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zu[i][j].zy=zv.qV(true);
int m=zv.qV();
qg=(m==0);
while (m--){
int u=zv.qV()-1,v=zv.qV()-1;
z3[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qT(n);
for(int u=0;u<n;++u){
Lo[u]=zv.qV()-1;
Hi[u]=zv.qV()-1;
qg &= Lo[u]==0&&Hi[u]==n-1;
qT[u]=pre[u].size();
if(!qT[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(q2[u].count()));
for(int v:z3[u]){
q2[v]|=q2[u];
q2[v].set(u);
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
Sol eval(const qF& qc){
if(int(qc.size())!=n)return{};
Sol value{zm,{}};
zk context=0;
bitset<qz> z5;
int zb=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||z5[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!z5[v])return{};
z5.set(u);
value.qi+=context*zA[u].z0;
context+=zA[u].zE;
value.qe=value.qe+zu[zb][u];
zb=u;
}
return value;
}
void qR(const qF& qc){
Sol v=eval(qc);
if(v.qi<z8.qi){
z8=v;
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
vector<int> qL(n),qw(n),q7(all+1);
vector<zk> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qL[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qw[i]|=1<<u;
}
for(int qD=1;qD<=all;++qD)
q7[qD]=q7[qD&(qD-1)]+zA[__builtin_ctz(qD)].zE;
tail[all]=0;
for(int qD=all-1;qD>=0;--qD){
for(int s=qw[__builtin_popcount(qD)]&~qD;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qL[u]&~qD))
tail[qD]=min(tail[qD],tail[qD|(1<<u)]+q7[qD]*zA[u].z0);
}
}
qF qC;
int qD=0;
for(int k=0;k<n;++k){
for(int s=qw[k]&~qD;s;s&=s-1){
int u=__builtin_ctz(s),qd=qD|(1<<u);
if(!(qL[u]&~qD)&&tail[qD]==tail[qd]+q7[qD]*zA[u].z0){
qC.push_back(u);
qD=qd;
break;
}
}
}
qR(qC);
if(n>11)return false;
qC.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z7,Sol cur,int qU)->void{
if((++calls&4095)==0&&qy()>zL*.55) done=false;
if(!done)return;
if(z7==all){
if(cur.beats(qa)) qR(qC);
return;
}
for(int s=qw[qC.size()]&~z7;s;s&=s-1){
int u=__builtin_ctz(s),qd=z7|(1<<u);
zk qi=cur.qi+q7[z7]*zA[u].z0;
if(qL[u]&~z7||qi+tail[qd]>qj)continue;
qC.push_back(u);
visit(visit,qd,{qi,cur.qe+zu[qU][u]},u);
qC.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zm,{}},n);
return done;
}
qF qX(const qF& hint,bool qh,double focus){
vector<int> Qc(n),rel(n),QE(n),qT(n),z9(n);
for(int k=0;k<n;++k){
int u=hint[k];
z9[u]=qh?n-1-k:k;
rel[u]=qh?n-1-Hi[u]:Lo[u];
Qc[u]=qh?n-1-Lo[u]:Hi[u];
++QE[Qc[u]];
qT[u]=(qh?z3[u]:pre[u]).size();
}
for(int i=0,zr=0;i<n;++i){
zr+=QE[i];
QE[i]=i+1-zr;
}
qF result;
int zb=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QE[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qT[u]||rel[u]>i||Qc[u]>bound)continue;
Link zS=qh?zu[u][zb]:zu[zb][u];
double bid=-double(z9[u])/n;
if(focus>0)
bid+=focus*(n*(zS.qr/qm-rho*zS.zy)+.04*z4());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qT[pick]=-1;
for(int v:(qh?pre[pick]:z3[pick])) --qT[v];
for(int j=i+1;j<Qc[pick];++j) --QE[j];
result.push_back(pick);
zb=pick;
}
if(qh) reverse(result.begin(),result.end());
return result;
}
qF cover(bool qh=false){
qF qu(n,-1),Qb(n,-1);
auto augment=[&](auto&& self,int u,int qA)->bool{
for(int v:(qh?pre[u]:z3[u])) if(Qb[v]!=qA){
Qb[v]=qA;
if(qu[v]<0||self(self,qu[v],qA)){
qu[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qu;
}
qF contract(qF qu,bool qh,bool& unique){
vector<zF> size(zA,zA+n);
vector<qF> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qF qW;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zk zB=u<0?0:zT(size[u],size[v]);
if(u<0||(qh?zB>0:zB<0)){
u=v;
tie=false;
} else if(!zB) tie=true;
}
if(tie) unique=false;
auto& dest=qu[u]<0?qW:q9[qu[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qu[u]>=0) size[qu[u]]=size[qu[u]]+size[u];
for(int& p:qu) if(p==u) p=qu[u];
}
if(qh) reverse(qW.begin(),qW.end());
return qW;
}
void Qp(const qF& a,const qF& b,double zp,int Qt){
if(a.empty()||b.empty()||qy()>=zp)return;
const qF* zh[2]={&a,&b};
int QS[qz],where[qz],qL[qz]={};
int count[2]={int(a.size()),int(b.size())};
zk zE[2][qz]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zh[s])[j];
QS[u]=s;
where[u]=j;
zE[s][j+1]=zE[s][j]+zA[u].zE;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qL[u]=max(qL[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zr=(count[0]+1)*stride;
struct Step{ zk qK; int u,to; };
struct Cell{
zk low=INF;
Step move[2];
int qT=0;
};
vector<Cell> grid(zr);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zM=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zh[s])[index],to=at+(s?1:stride);
if(zM<Lo[u]||zM>Hi[u]||qL[u]>zM-index||grid[to].low==INF)continue;
zk qp=zA[u].z0*(zE[0][i]+zE[1][j])+grid[to].low;
state.low=min(state.low,qp);
state.move[state.qT++]={qp,u,to};
}
for(int k=0;k<state.qT;++k) state.move[k].qK-=state.low;
}
}
if(grid[0].low==INF)return;
zk Qu=qj-zm-grid[0].low;
qF qc;
for(int at=0;at!=zr-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qK!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qu<0)return;
vector<array<double,2>> value(zr);
double zK=1,low=1,high=0;
for(int it=0;it<Qt&&qy()<zp;++it){
double qm=max(1,Q+qa.qe.qr);
auto zS=[&](int u,int v){ return zu[u][v].qr/qm-zu[u][v].zy*rho; };
for(int at=zr-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qT;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qT ? -1e100:0.;
for(int h=0;h<zd.qT;++h)
future=max(future,zS(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-zK*x.qK*zt;
}
}
int zb=n;
zk qO=Qu;
qc.clear();
bool constrained=false;
for(int at=0;at!=zr-1;){
auto& cell=grid[at];
int k=0;
if(cell.qT==2){
k=value[at][1]+zS(zb,cell.move[1].u)>value[at][0]+zS(zb,cell.move[0].u);
if(cell.move[k].qK>qO){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qO-=x.qK;
zb=x.u;
qc.push_back(zb);
at=x.to;
}
qR(qc);
if(constrained) low=zK;
else if(zK>1) high=zK;
else if(Q+qa.qe.qr==qm)break;
else continue;
zK=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qF zq,const qF& qd){
int a[3][qz],l[3]={},id[qz],at[qz],need[qz][3]={};
zk sum[3][qz]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zq[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zA[u].zE;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),z0=1;
for(int pass=0;pass<9&&qy()<zL*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qy()>zL*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];
int k=x[0]+x[1]+x[2]-1;
zk t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];
for(int i=0;i<3;i++){
double &qk=dp[z%M][i];qk=-1e90;
int u=a[i][x[i]];
if(u==n||k<Lo[u]||k>Hi[u])continue;
if(need[u][0]>x[0]||need[u][1]>x[1]||need[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){
Link e=zu[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qr/qm-e.zy*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zA[u].zE)*zA[u].z0*zt*z0;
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
if(r.qi>qj){z0*=10;continue;}
if(z0>1)return false;
if(qm==Q+r.qe.qr)return true;
qm=max(1,Q+r.qe.qr);
}
return false;
}
double qM[2][qz],QX=1;
bool pr;
template<class F>void Qz(F c,double Qw,int Qt,double zb){
double QZ[2][qz]={};
for(int h=0;h<Qt&&qy()<zb;h++){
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
memcpy(qM,QZ,sizeof QZ);
}
void braid(qF zq,const qF& qd,int qs,double z0,double qb,bool rev,double Q3){
int m=zq.size();
if(m<2||m>96||qy()>=qb)return;
int nx[qz],id[qz],Qc[qz],Qn[qz],Qs[qz]={};
qF zh[96];
zF suf[qz];
for(int i=0;i<m;i++){
auto& l=zh[i];
for(int u=zq[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int zb=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=zb;id[u]=i;
Qc[u]=rev?n-1-Lo[u]:Hi[u];
Qn[u]=rev?n-1-Hi[u]:Lo[u];
zF a=zA[u];if(rev)swap(a.z0,a.zE);
suf[u]=suf[zb]+a;Qs[u]=Qs[zb]+1;zb=u;
}
}
static zk D[qz][qz],qK[qz][qz];
static double link[qz][qz];
double qm=max(1,Q+max(qa.qe.qr,60000*(n-1)));
zk zg=zm;
for(int i=0;i<m;i++)for(int u:zh[i]){
zg+=(suf[u].zE-suf[nx[u]].zE)*suf[nx[u]].z0;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:q2[x])[y]||Qn[x]>=Qc[y])return INF;
return D[nx[x]][y]+(suf[x].zE-suf[nx[x]].zE)*suf[y].z0;
};
zk x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qK[u][v]=x-z;qK[v][u]=y-z;
}
zg+=D[zh[i][0]][zh[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zu[v][u]:zu[u][v];
link[u][v]=e.qr/qm-e.zy*rho;
}
if(m>=5&&m<=25){
Qz([&](int i,int j){
return (rev?q2[j][i]:q2[i][j])||Qn[i]+1>Qc[j]||Qn[j]>Qc[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qM[0][i]+qM[1][j]);
}
static double A[qz][qz],Z[qz][qz],P[qz][qz];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qK[x][y]*zt*n*z0;};
auto Qw=[&](int p,int q){
if((rev?succs[p]:q2[p])[q]||Qn[p]+1>Qc[q]||Qn[q]>Qc[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qw(u,v),Qw(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qU,zb;zk qp;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qy[96];uint64_t key;End top,alt;};
struct Za{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qU,u;};
vector<Record> hist;hist.reserve(2*qs*n);
State first{};first.alt=nil;first.top={0,-1,n,zg};
for(int i=0;i<m;i++)first.Qy[i]=zh[i][0];
vector<State> qB(1,first),qH;
int size=1;while(size<2*m*qs)size*=2;
vector<int> qA(size,-1),who(size);
vector<Za> buf;buf.reserve(m*qs);
uint64_t QN[qz],zz=67438199;
for(int i=0;i<n;i++){zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;QN[i]=zz;}
double Ze=z0*zt;
double bias[qz];
for(int u=0;u<n;u++)bias[u]=log(Qs[u])*Q3/n;
for(int k=0;k<n;k++){
if(qy()>qb)return;
buf.clear();
for(int s=0;s<int(qB.size());s++){
const auto& p=qB[s];auto a=p.Qy;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qc[a[i]]<=k){
if(Qg!=-1||Qc[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qn[u]>k)continue;
bool ok=true;
for(int v:(rev?z3[u]:pre[u]))if(Qs[a[id[v]]]>=Qs[v]){ok=false;break;}
if(!ok)continue;
zk c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qK[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qp+c<=qj?p.top.val+link[p.top.zb][u]:-1e90;
double y=p.alt.qp+c<=qj?p.alt.val+link[p.alt.zb][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Ze+bias[u]-hold,q.qU,u,q.qp+c};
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
if(int(buf.size())>qs){
nth_element(buf.begin(),buf.begin()+qs,buf.end(),[](auto&a,auto&b){return a.merit>b.merit;});
buf.resize(qs);
}
qH.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=qH[j];
t=qB[b.src];t.key=b.key;t.Qy[b.i]=nx[t.Qy[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qU,e->zb});e->qU=hist.size()-1;
}
}
qB.swap(qH);
}
for(auto e:{qB[0].top,qB[0].alt})if(e.val>-1e80){
qF qc;
for(int k=e.qU;k>=0;k=hist[k].qU)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QH(){
qF ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qX(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qF qu=cover();
qF qd(n,-1),zq;
for(int u=0;u<n;++u){
if(qu[u]<0) zq.push_back(u);
else qd[qu[u]]=u;
}
if(zq.size()==1)return qa.qi<=qj;
if(zq.size()==3&&weave(zq,qd))return true;
int z6=0;
for(int u=0;u<n;u++)z6+=Hi[u]-Lo[u];
if(zq.size()>=4&&int(zq.size())<=min(96,max(24,n/6))&&z6>60*n){
int m=zq.size();
int qs=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qy()<1.6;z++){
braid(zq,qd,z?qs:qs/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zq.size()==2){
qF zh[2];
for(int s=0;s<2;++s)
for(int u=zq[s];u>=0;u=qd[u]) zh[s].push_back(u);
Qp(zh[0],zh[1],min(zL*.65,qy()+.25),22);
}
if(za)return false;
qF z9(n);
for(int k=0;k<n;++k) z9[topo[k]]=k;
for(int mode=0;mode<14&&qy()<zL*.25;++mode){
bool back=mode%2;
qF forest(n,-1);
if(mode==0) forest=qu;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q4=back?z3[u]:pre[u];
for(int p:q4){
int& old=forest[u];
if(old<0||(back?z9[p]<z9[old]:z9[p]>z9[old])) old=p;
}
}
bool unique=false;
qF qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z9[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qX(qc,back,0));
qR(qX(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zT(zA[x],zA[y])>0;});
qR(qX(ql,false,0));
qR(qX(ql,true,0));
return false;
}
bool Qm=false;
qF matching(double qm,double z0,double noise,double qb,const vector<qF>& pieces={}){
const bool q5=!pieces.empty();
int m=q5?int(pieces.size()):n+1;
auto expand=[&](const qF& qd){
qF qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q5) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qp=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qp(u,v)=1e10;continue;}
if(q5){
Link e=zu[pieces[u].back()][pieces[v].front()];
qp(u,v)=rho*e.zy-e.qr/qm;
continue;
}
double w=rho*zu[u][v].zy-zu[u][v].qr/qm;
if(u<n&&v<n){
if(q2[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=z0*max(0LL,-zT(zA[u],zA[v]))*zt;
}
qp(u,v)=w+noise*z4()/n;
}
vector<int> zV(m,-1),qd(m,-1),qU(m);
vector<double> zn(m),qG(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QG,double zx=1e70)->bool{
fill(qG.begin(),qG.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QG,zI=-1;
double QJ=0;
while (u!=-1){
double zg=u==QG?0:QJ-qp(u,qd[u])+zn[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zg+qp(u,j)-zn[j];
if(!forbidden[u*m+j]&&d<qG[j]){
qG[j]=d;
qU[j]=u;
}
if(v<0||qG[j]<qG[v]||(qG[j]==qG[v]&&zV[j]<0)) v=j;
}
if(v<0||qG[v]>1e60||qG[v]>zx+1e-12)return false;
QJ=qG[v];
done[v]=1;
zI=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zn[j]+=qG[j]-QJ;
while (zI>=0){
u=qU[zI];
zV[zI]=u;
swap(qd[u],zI);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qy()>=qb)return{};
if(!augment(row))return{};
}
if(za&&z0==0&&noise==0&&qm==Q+qa.qe.qr){
double internal=0;
if(q5) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zu[qc[i-1]][qc[i]];
internal+=rho*e.zy-e.qr/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Q9=[&](auto&& dfs,int Qv)->void{
if(qy()>=qb||Qv>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qp(i,qd[i]);
double Q2=log(qm)-1.+Q/qm-sum-z8.qi*zt;
if(Q2<=qa.q0()+1e-12)return;
vector<int> cycle;
bitset<qz> z5;
for(int i=0;i<m;++i) if(!z5[i]){
int size=0;
vector<int> Qx;
for(int u=i;!z5[u];u=qd[u]){
z5.set(u);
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
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zn;
int QM=0;
for(int u:cycle){
if(qy()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zx=qp(u,v)-zn[v]+Q2-qa.q0();
if(augment(u,zx)) dfs(dfs,Qv+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zn=oldPotential;
locked[v]=1;
++QM;
}
for(int k=0;k<QM;++k) locked[qd[cycle[k]]]=0;
};
Q9(Q9,0);
if(complete&&!q5&&leafBound<=qa.q0()+1e-11)
Qm=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> ze(m,-1);
int zo=0;
for(int i=0;i<m;++i) if(ze[i]<0){
for(int j=i;ze[j]<0;j=qd[j]) ze[j]=zo;
++zo;
}
priority_queue<Join> Q4;
auto qS=[&](int u,int v){
if(ze[u]==ze[v])return;
int x=qd[u],y=qd[v];
Q4.push({qp(u,y)+qp(v,x)-qp(u,x)-qp(v,y),u,v,x,y});
};
if(zo>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qS(u,v);
while (zo>1){
if(qy()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(ze[u]==ze[v]||qd[u]!=x||qd[v]!=y)continue;
int old=ze[v];
for(int& id:ze) if(id==old) id=ze[u];
swap(qd[u],qd[v]);
--zo;
for(int i=0;i<m;++i){ qS(u,i);qS(v,i); }
}
return expand(qd);
}
void zN(double qb){
if(n<12)return;
vector<double> z9(n);
qF cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qy()<qb;++iter){
double qm=max(1,Q+qa.qe.qr);
int size=min(n-1,25+zs(min(n,120)));
int center=zs(n),pivot=ans[center];
auto zS=[&](int u,int v){return n*(zu[u][v].qr/qm-rho*zu[u][v].zy);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z4();
switch (iter%4){
case 0: z+=3.*zS(u,v);break;
case 1: z-=2.*max({zS(u,pivot),zS(pivot,u),zS(v,pivot),zS(pivot,v)});break;
case 2: z+=zS(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z9[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z9[a]<z9[b];});
bitset<qz> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qF> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qR(matching(qm,0.,0.,min(qb,qy()+.014),QP));
}
}
struct Node{
zk zE,zY;
int begin,end;
};
struct Edge{
int u,to;
zk qK;
double value;
};
double marginal=1;
double upperLog=numeric_limits<double>::infinity();
bool settled(){
return qa.qi<=qj&&upperLog<=qa.q0()+1e-11;
}
void zj(vector<Node>& q1,vector<Edge>& qe,double qb,bool qP=false,bool full=false){
auto QL=[&](const qF& qC,zk=INF){
if(qP) qR(qF(qC.rbegin(),qC.rend()));
else qR(qC);
};
int end=q1.size()-1;
q1[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qI=q1[i];
int qR=qI.begin;
for(int j=qI.begin;j<qI.end;++j){
Edge x=qe[j];
if(q1[x.to].zY==INF)continue;
x.qK+=q1[x.to].zY;
qI.zY=min(qI.zY,x.qK);
qe[qR++]=x;
}
qI.end=qR;
for(int j=qI.begin;j<qI.end;++j) qe[j].qK-=qI.zY;
}
if(q1[0].zY>=INF)return;
const zk Qj=qj-zm-q1[0].zY;
qF qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q1[i].begin;
while (qe[e].qK) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QL(qc,qj-Qj);
if(Qj<0)return;
vector<zk> QF(q1.size(),INF);
QF[0]=0;
int z7=0;
for(int i=0;i<end;++i){
auto& qI=q1[i];
int begin=qI.begin;
qI.begin=z7;
if(QF[i]<=Qj) for(int j=begin;j<qI.end;++j){
Edge x=qe[j];
zk qp=QF[i]+x.qK;
if(qp>Qj)continue;
QF[x.to]=min(QF[x.to],qp);
qe[z7++]=x;
}
qI.end=z7;
}
qe.resize(z7);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zk lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qr);
auto zH=[&](int u,int v){
if(qP) swap(u,v);
return zu[u][v].qr/qm-rho*zu[u][v].zy;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qy()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qy()>=qb)return;
const auto& qI=q1[i];
for(int j=qI.begin;j<qI.end;++j){
Edge& x=qe[j];
const auto& dest=q1[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+zH(x.u,qe[p].u));
x.value=qk-lambda*zt*x.qK;
}
}
lambdaUsed=lambda;
int prevJob=n;
zk zR=0;
double qr=0;
for(int i=0;i!=end;){
const Node& qI=q1[i];
int Ql=qI.begin;
double qk=-1e80;
for(int p=qI.begin;p<qI.end;++p){
double d=qe[p].value+zH(prevJob,qe[p].u);
if(d>qk){qk=d;Ql=p;}
}
const auto& x=qe[Ql];
zR+=x.qK;
qr+=zH(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zk left=Qj;
qc.clear();
int zb=n;
for(int i=0;i!=end;){
const Node& qI=q1[i];
int Ql=-1;
double qk=-1e80;
for(int p=qI.begin;p<qI.end;++p){
double d=qe[p].value+zH(zb,qe[p].u);
if(d>qk&&qe[p].qK<=left){
qk=d;
Ql=p;
}
}
auto& x=qe[Ql];
qc.push_back(x.u);
left-=x.qK;
zb=x.u;
i=x.to;
}
QL(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qr
+zt*(double(Qj)-qj-lambda*zR+(lambda-1)*Qj);
upperLog=min(upperLog,bound);
if(settled())return;
if(zR<=Qj&&(lambda==1||zR==Qj) &&
qm!=max(1,Q+qa.qe.qr)&&pass<4){
qm=max(1,Q+qa.qe.qr);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zR>Qj){
lo=lambda; lowGain=qr; lowCost=zR;
} else{
hi=lambda; highGain=qr; highCost=zR;
if(lambda==1||zR==Qj)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qy()>=qb||Qj==0||qm<=1)return;
const double q3=log(qm)-1.+Q/qm-(qj-Qj)*zt;
double zI=qa.q0()-q3;
struct Label{ double zH; zk money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qI,int qU,zk cash,double qN)->void{
if((++calls&2047)==0&&(qy()>=qb||calls>=350000)){
stop=true;
return;
}
if(qI==end){
if(qN>zI+1e-12){
QL(qc);
zI=qa.q0()-q3;
}
return;
}
pair<double,int> Qa[64];
int count=0;
for(int p=q1[qI].begin;p<q1[qI].end;++p){
const Edge& x=qe[p];
if(x.qK>cash)continue;
double value=zH(qU,x.u)+x.value;
if(qN+value+(lambda-1)*cash*zt<=zI+1e-12)continue;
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
zk rest=cash-x.qK;
double zJ=qN+zH(qU,x.u)-x.qK*zt;
bool dominated=false;
int *link=&first[p],z5=0;
while (*link>=0&&z5++<32){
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
explore(explore,0,n,Qj,0.);
}
void QA(double qb){
using Set=bitset<qz>;
if(qg&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qs=0;
for(int u=0;u<n;++u) qs+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qs);
}
if(peak>32&&n>20){
qF qu=cover();
if(count(qu.begin(),qu.end(),-1)>4)return;
}
struct Prefix{ Set z7; uint64_t key; };
uint64_t hashes[qz];
uint64_t zz=913187;
for(int u=0;u<n;++u){
zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;
hashes[u]=zz;
}
vector<Prefix> qB(1),qH;
vector<Node> q1(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qA(65536,-1);
int zg=0;
for(int k=0;k<n;++k){
qF qO;
int Qc=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qO.push_back(u);
if(Hi[u]==k) ++Qc;
}
sort(qO.begin(),qO.end(),[](int a,int b){return Hi[a]<Hi[b];});
qH.clear();
int QT=q1.size();
for(const auto& p:qB){
if((zg&255)==0&&(qy()>qb||qe.size()>680000||q1.size()>240000))return;
q1[zg].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qc;++j) if(!p.z7[qO[j]]){
if(forced>=0){ forced=-2;break; }
forced=qO[j];
}
int branches=0;
if(forced!=-2) for(int u:qO){
if(forced>=0&&Hi[u]>k)break;
if(p.z7[u]||(q2[u]&~p.z7).any())continue;
if(++branches>30)return;
Set add=p.z7;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qA[h]==k&&qH[table[h]].z7!=add) h=(h+1)&65535;
if(qA[h]!=k){
if(qH.size()>=25000)return;
qA[h]=k;
table[h]=int(qH.size());
qH.push_back({add,key});
q1.push_back({q1[zg].zE+zA[u].zE,INF,0,0});
}
qe.push_back({u,QT+table[h],q1[zg].zE*zA[u].z0,0});
}
q1[zg].end=int(qe.size());
++zg;
}
if(qH.empty())return;
qB.swap(qH);
}
if(qy()<qb&&qB.size()==1) zj(q1,qe,qb,false,true);
}
struct zQ{
int Q1,Q6,QK,end;
};
struct zP{
qF qJ;
int zM[qz];
zF zi[qz];
Sol value;
double qx=0;
zk Qj;
explicit zP(qF qC):qJ(move(qC)),value(eval(qJ)),Qj(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qJ[k];
zM[u]=k;
zi[k+1]=zi[k]+zA[u];
}
}
int at(int i) const{ return i>=0&&i<n?qJ[i]:n; }
bool Q8(zQ m) const{
if(qg)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qJ[i];
if(i+d-b>Hi[u])return false;
for(int v:z3[u]) if(zM[v]>=b&&zM[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qJ[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zM[v]>=b&&zM[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qJ[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qJ[k]])return false;
}
return true;
}
double test(zQ m,double qn,Sol& qZ,bool QI=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qg&&(a+d-b>Hi[qJ[a]]||a<Lo[qJ[c]]))return qn;
zk Qf=0;
if(!za){
zF left=zi[b]-zi[a],middle=zi[c]-zi[b],right=zi[d]-zi[c];
Qf=zT(left,middle+right)+zT(middle,right);
}
zk qi=value.qi+Qf;
if(qi>Qj)return qn;
int Qy=at(a-1),tail=at(d),x=qJ[a],y=qJ[b-1],u=qJ[c],v=qJ[d-1];
Link zB=zu[Qy][u]+zu[y][tail]-zu[Qy][x]-zu[v][tail];
if(b==c) zB=zB+zu[v][x]-zu[y][u];
else{
int f=qJ[b],l=qJ[c-1];
zB=zB+zu[v][f]+zu[l][x]-zu[y][f]-zu[l][u];
}
double charge=Qf*zt+rho*zB.zy;
if(qi>qj||value.qi>qj)
charge+=qx*zt*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zg=Q+value.qe.qr;
double gainChange=0;
if(zB.qr){
if(zg>0&&zg+zB.qr>0){
double r=double(zB.qr)/zg;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zB.qr>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QI&&!Q8(m)))return qn;
qZ={qi,value.qe+zB};
return deltaScore;
}
void apply(zQ m,Sol qZ){
auto [a,b,c,d]=m;
auto begin=qJ.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=qZ;
if(value.beats(qa)||value.qi<z8.qi) qR(qJ);
}
void zZ(double qb,int sweeps){
Qj=max(qj,value.qi);
qx=value.qi>qj?1e9:0;
qF anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qy()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zs(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qy()>=qb)return;
double qn=1e-13;
Sol qZ;
zQ qk{};
auto consider=[&](zQ m){
Sol zJ;
double d=test(m,qn,zJ);
if(d>qn){
qn=d;
qk=m;
qZ=zJ;
}
};
int lo=Lo[qJ[i]],hi=Hi[qJ[end-1]]-len+1;
for(int j=i-1;j>=lo;--j){
if(Hi[qJ[j]]<j+len)break;
consider({j,i,i,end});
}
for(int j=i+1;j<=hi;++j){
if(Lo[qJ[j+len-1]]>j-1)break;
consider({i,end,end,j+len});
}
if(len<=3){
for(int j=end+1;j<=hi;++j)
if(Lo[qJ[j]]<=i) consider({i,end,j,j+len});
}
if(qk.end){
apply(qk,qZ);
Qj=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qz],inE[qz];
void QR(){
int z6=0;for(int i=0;i<n;i++)z6+=Hi[i]-Lo[i];
pr=z6>=70*n&&n>50&&qy()<1.14;
if(pr&&!za&&qj>=z8.qi&&qj-z8.qi<=qj/82)
QX=clamp(.047*qj/(qj-z8.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qr));
qF s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zT(zA[i],zA[j])>0;});
int loc[qz];
zF cum[qz];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zA[s[i]];}
static float ql[qz][qz];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zu[i][j].zy-zu[i][j].qr/qm;
if(!za){
zF p=zA[i]+zA[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zT(zA[s[k]],p)>0) l=k+1;
else h=k;
}
zk d=zT(zA[s[a]],cum[l]-cum[a+1])+zT(cum[b]-cum[l],zA[s[b]]);
if(loc[i]>loc[j])d+=zT(zA[j],zA[i]);
z+=d*zt*.95*QX;
}
ql[i][j]=z;
}
if(pr){
Qz([&](int i,int j){
return q2[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&q2[j]).any()?0.:-double(ql[i][j]);},za?.34:.64,15,qy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qM[0][i]+qM[1][j]);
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
zQ propose(const zP& qc){
int i=zs(n),j=0;
unsigned kind=zs(16);
if(kind<8){
int u=qc.qJ[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z9=min(zs(wanted.size()),zs(wanted.size()));
j=qc.zM[wanted[z9]];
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
int qE=min(n,kind<11?13:49);
j=i+zs(2*qE+1)-qE;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z6=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zs(min(z6/2,8));
int right=zs(2)?left:1+zs(min(z6-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zs(min(z6-1,12));
int k=zs(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zP& r,double temp){
int i=zs(n);
int len=1;
if(zs(3)) len+=zs(min(n-i,zs(3)?4:14));
int e=i+len;
const qF& qJ=r.qJ;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qJ[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zM[p]<i) lo=max(lo,r.zM[p]+1);
for(int s:z3[u]) if(r.zM[s]>=e) hi=min(hi,r.zM[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qJ[i],y=qJ[e-1];
const double slope=1./max(1,Q+r.value.qe.qr);
auto zS=[&](int a,int b){
return zu[a][b].qr*slope-zu[a][b].zy*rho;
};
auto insert=[&](int a,int b){
return zS(a,x)+zS(y,b)-zS(a,b);
};
zF load=r.zi[e]-r.zi[i];
double zc[qz];
zk spare=r.Qj-r.value.qi;
zc[i]=insert(r.at(i-1),r.at(e));
double qk=zc[i];
for(int j=i-1;j>=lo;--j){
int u=qJ[j];
if(Hi[u]<j+len){lo=j+1;break;}
zk qp=zT(r.zi[i]-r.zi[j],load);
zc[j]=qp<=spare?insert(r.at(j-1),u)-qp*zt:-1e80;
qk=max(qk,zc[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qJ[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zk qp=zT(load,r.zi[j+len]-r.zi[e]);
zc[j]=qp<=spare?insert(u,r.at(j+len))-qp*zt:-1e80;
qk=max(qk,zc[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zc[j]+9*temp>qk) sum+=exp((zc[j]-qk)/temp);
zc[j]=sum;
}
int j=lower_bound(zc+lo,zc+hi+1,z4()*sum)-zc;
if(j==i||j>hi)return;
zQ m=j<i?zQ{j,i,i,e}:zQ{i,e,e,j+len};
Sol qZ;
if(r.test(m,-1e50,qZ,true)>-1e50) r.apply(m,qZ);
}
void zG(qF a,qF b,bool qh,double qb){
if(a==b||qy()>=qb)return;
if(qh){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qz],ib[qz];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qB(1,{0,0}),qd;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(12*n);
qe.reserve(20*n);
q1.push_back({0,INF,0,0});
int index[qz]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qy()>=qb)return;
int q3=q1.size();
qd.clear();
for(auto Q7:qB){
int x=Q7.x,y=Q7.y;
q1[at].begin=int(qe.size());
auto extend=[&](int u){
int zM=qh?n-1-k:k;
if(zM<Lo[u]||zM>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zF q6=zA[u];
if(qh) swap(q6.zE,q6.z0);
if(index[i]<q3){
index[i]=int(q1.size());
q1.push_back({q1[at].zE+q6.zE,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q1[at].zE*q6.z0,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q1[at++].end=int(qe.size());
}
if(qd.empty())return;
qB.swap(qd);
}
zj(q1,qe,qb,qh);
}
void bridge(zP& r,double temp){
int k=zs(n),u=r.qJ[k];
bool qh=zs(2);
const auto& adj=qh?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zs(adj.size()),zs(adj.size()))],j=r.zM[v];
if(qh) swap(k,j);
if(j==k+1)return;
zQ qk{};
Sol pick;
double zL=temp*log(z4());
auto qS=[&](zQ m){
Sol val;
double d=r.test(m,zL,val);
if(d>zL){zL=d;qk=m;pick=val;}
};
if(k<j){
int i=k+1;
int maxLeft=min(j-i,Hi[r.qJ[i]]-i);
if(Lo[r.qJ[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});
for(int s=1;s<=b;++s){
if(Lo[r.qJ[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){
if(j+s-t>Hi[r.qJ[i]])continue;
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
void Zb(zP& qW,double qb,int qo){
double begin=qy();
if(qb<=begin)return;
bool qY=!za&&z8.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(za&&qg) heat*=.48;
if(!za&&qg&&!qo) heat=.094/n;
if(!qY&&!za&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qF checkpoint=qW.qJ;
qW.Qj=qY&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qy()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qY||za?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qg&&!qY){
qF qa=ans;
zG(qa,qW.qJ,qo&1,min(qb,qy()+.006));
zG(checkpoint,qW.qJ,!(qo&1),min(qb,qy()+.006));
checkpoint=qW.qJ;
nextJoin+=.16;
}
qW.qx=5+200*t*t*t;
if(t>.83&&qW.value.qi>qj) qW=zP(ans);
if(t>.83) qW.Qj=qj;
if(!qY&&!za){
for(int k=0;k<100;++k) bridge(qW,temp*.87);
int moves=qg?10:52;
for(int k=0;k<moves;++k) QV(qW,temp*.92);
}
for(int q6=0,zr=qY||za?1024:448;q6<zr;++q6){
zQ move=propose(qW);
if(!move.end)continue;
Sol qZ;
double zx=temp*log(z4());
if(qW.test(move,zx,qZ)>zx) qW.apply(move,qZ);
}
}
}
qF Qo(qF ref,int qE,int qs,bool qP,double z0,
double bias,double qb,bool zU=false){
using zO=uint64_t;
if(qy()>=qb||int(ref.size())!=n)return{};
if(qP) reverse(ref.begin(),ref.end());
int loc[qz],rel[qz],Qc[qz];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qE,qP?n-1-Hi[u]:Lo[u]);
Qc[u]=min(i+qE,qP?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qr);
auto worth=[&](int u,int v){
const Link& e=qP?zu[v][u]:zu[u][v];
return n*(e.qr/qm-rho*e.zy);
};
double row[qz]={},col[qz]={};
for(int q6=0;q6<4&&bias>0;++q6){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qE-1);
int right=a==n?n:min(n,loc[a]+2*qE+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q6&1)?b:a,v=(q6&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qc[u]<n-1)continue; }
else if(rel[u]+1>Qc[v]||Qc[u]+1<rel[v] ||
(qP?q2[v][u]:q2[u][v]))continue;
double z=worth(u,v)-((q6&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q6&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q5((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q5[u*(n+1)+v]=worth(u,v)-bias*(row[u]+col[v]);
struct Zf{int u,zf;};
struct End{double qN;int u,zf;};
struct Group{zO qD;End qk,qv;};
vector<Zf> history;
history.reserve(2*qs*n);
vector<Group> qq,qd;
const End empty{-1e80,n,-1};
qq.push_back({(zO(1)<<qE)-1,{0,n,-1},empty});
int size=1;
while (size<qs*(4*qE+8)) size*=2;
vector<int> Q0(size,-1),qA(size,-1);
vector<zO> keys(size);
qd.reserve(qs*(qE+2));
vector<Node> q1;
vector<Edge> qe;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zW;
int Qd=0;
if(zU){
q1.reserve(n*qs+1);
q1.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qs*4));
list.reserve(qs*(qE+2));
zW.resize(qs*(qE+2)+1);
}
const double Ze=(qP?-1.:1.)*n*z0*zt;
for(int k=0;k<n;++k){
if((k&3)==0&&qy()>=qb)return{};
int left=k-qE,right=min(n-1,k+qE);
zO need[64]={},zp[64]={},released=0;
zO full=(zO(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zO(1)<<p;
zp[max(0,Qc[u]-k)]|=zO(1)<<p;
for(int a:(qP?z3[u]:pre[u]))
if(loc[a]>=left) need[p]|=zO(1)<<(loc[a]-left);
}
for(int d=1;d<=qE;++d) zp[d]|=zp[d-1];
qd.clear();
list.clear();
for(const Group& g:qq){
zO z2=full&~g.qD;
zO qw=z2&released;
if(!(g.qD&1)) qw&=1;
for(int d=0;d<qE&&qw;++d){
zO Qk=z2&zp[d];
if(__builtin_popcountll(Qk)>=d+1){qw&=Qk;break;}
}
if(!qw)continue;
const double* a=&q5[g.qk.u*(n+1)];
const double* b=&q5[g.qv.u*(n+1)];
zF crossed;
while (qw){
int p=__builtin_ctzll(z2);
int u=ref[left+p];
zO bit=zO(1)<<p;
z2^=bit;
if(qw&bit){
qw^=bit;
if(!(need[p]&~g.qD)){
double s=g.qk.qN+a[u],t=g.qv.qN+b[u];
double value=max(s,t)-Ze*zT(crossed,zA[u]);
if(k==n-1) value+=q5[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zf:g.qv.zf};
zO zd=(g.qD|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&qd[Q0[h]].qD!=zd) h=(h+1)&(size-1);
if(qA[h]!=k){
qA[h]=k;
keys[h]=zd;
Q0[h]=int(qd.size());
qd.push_back({zd,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qN>e.qk.qN){e.qv=e.qk;e.qk=end;}
else if(end.qN>e.qv.qN) e.qv=end;
}
if(zU) list.push_back({Qd+int(&g-qq.data()),u,Q0[h]});
}
}
crossed=crossed+zA[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qs){
nth_element(qd.begin(),qd.begin()+qs,qd.end(),
[](const Group& a,const Group& b){return a.qk.qN>b.qk.qN;});
if(zU){
zO Qe=(zO(1)<<qE)-1;
for(int i=qs;i<int(qd.size());++i) if(qd[i].qD==Qe){
swap(qd[i],qd[qs-1]);
break;
}
}
qd.resize(qs);
}
if(zU){
int q3=q1.size();
q1.resize(q3+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zO key=qd[i].qD;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qA[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qA[h]!=k)return{};
zW[Q0[h]]=q3+i;
}
int it=0;
for(int j=Qd;j<q3;++j){
Node& qI=q1[j];
qI.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zd];
if(to<0)continue;
int u=x.u;
zF q6=zA[u];
if(qP) swap(q6.zE,q6.z0);
q1[to].zE=qI.zE+q6.zE;
qe.push_back({u,to,qI.zE*q6.z0,0});
}
qI.end=qe.size();
}
Qd=q3;
if(qe.size()>850000)return{};
}
for(auto& g:qd){
auto save=[&](End& e){
history.push_back({e.u,e.zf});
e.zf=int(history.size())-1;
};
save(g.qk);
if(g.qv.qN>-1e75) save(g.qv);
}
qq.swap(qd);
}
qF qc;
for(int i=qq[0].qk.zf;i>=0;i=history[i].zf) qc.push_back(history[i].u);
if(!qP) reverse(qc.begin(),qc.end());
qR(qc);
if(zU&&qy()<qb) zj(q1,qe,qb,qP);
return qc;
}
void bandSearch(qF zg,int w,double qb){
if(qy()>=qb||zg.empty())return;
vector<Node> q1;
vector<Edge> qe;
q1.reserve(65536);
qe.reserve(230000);
q1.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qz],qL[qz];
for(int k=0;k<n;++k) where[zg[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qy()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zg[j];
int qD=0;
for(int p:pre[u]) if(where[p]>=left) qD|=1<<(where[p]-left);
qL[j-left]=qD;
}
int nextLayer=q1.size();
qd.clear();
unsigned qw=0;
for(int i=max(0,left);i<=right;++i){
int u=zg[i];
if(Lo[u]<=k&&k<=Hi[u]) qw|=1u<<(i-left);
}
for(int qD:masks){
int id=startLayer++;
q1[id].begin=qe.size();
zk zE=q1[id].zE;
unsigned q4=(qD&1)?qw&~qD:qw&1;
for(;q4;q4&=q4-1){
int j=__builtin_ctz(q4);
if(qL[j]&~qD)continue;
int u=zg[left+j],zd=(qD|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=q1.size();
q1.push_back({zE+zA[u].zE,INF,0,0});
qd.push_back(zd);
}
qe.push_back({u,lookup[zd],zE*zA[u].z0,0});
}
q1[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zj(q1,qe,qb);
}
void remix(const qF& qc,double qb,int Qt){
qF zh[2];
int run=1+zs(6),QS=0;
for(int u:qc){
if(!zs(run)) QS^=1;
zh[QS].push_back(u);
}
Qp(zh[0],zh[1],qb,Qt);
}
void rescue(double qb){
for(int k=0;k<90&&qy()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q1=back?pre:z3;
for(int u:topo){
auto& qe=q1[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zs(i+1)]);
}
qF qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qX(qc,back,0));
}
for(int it=0;qa.qi>qj&&qy()<qb;++it){
if(!q8.empty()){
zP work(q8);
work.zZ(min(qb,qy()+.08),12);
if(qa.qi>qj) bandSearch(q8,4,qb);
if(qa.qi>qj&&qy()<qb)
Qo(q8,14+it%3*5,160,it%2,1e11,0.,min(qb,qy()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qy()<qb;++t) remix(q8,qb,0);
}
if(qa.qi<=qj)return;
qF qu(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q4=back?z3[u]:pre[u];
if(!q4.empty()) qu[u]=q4[zs(q4.size())];
}
qF qc=contract(qu,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qF qZ=qX(qc,dir,0);
qR(qZ);
if(qa.qi<=qj)return;
if(!qZ.empty()&&qy()<qb){
zP repair(qZ);
repair.zZ(min(qb,qy()+.04),8);
}
}
}
}
qF bundles(const qF& Qe,double jitter,bool inverse){
struct Block{
qF qc;
int rel,Qc;
double center;
bitset<qz> in,qU,qd;
};
vector<Block> q9(n);
int zV[qz],Qq[qz];
for(int k=0;k<n;++k){
int u=Qe[k];
zV[u]=u;
Qq[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qc=Hi[u];
b.qU=q2[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qr=[&](int u,int v){
return n*(zu[u][v].qr/max(1.,Q+88000.*(n-1))-zu[u][v].zy*rho);
};
vector<tuple<double,int,int>> bids;
for(int u=0;u<n;++u){
const auto& out=outE[u];
for(int v:out){
const auto& in=inE[v];
if(in.empty())continue;
double qN=Qr(u,v);
double row=out[0]==v&&out.size()>1?Qr(u,out[1]):Qr(u,out[0]);
double col=in[0]==u&&in.size()>1?Qr(in[1],v):Qr(in[0],v);
double zB=qN-.5*(row+col);
double zK=zB+.27*qN+jitter*(z4()-.5);
zK-=.12*abs(Qq[u]-Qq[v])/n;
if(zK>.034) bids.emplace_back(-zK,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qU&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qU|y.qU)&~all;
auto z3=(x.qd|y.qd)&~all;
if((pre&z3).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qc,y.Qc-len,n-sz-int(z3.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qc=hi;x.in=all;x.qU=pre;x.qd=z3;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qc+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qF hint;
for(auto [t,a]:sorted){
auto& qc=q9[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qX(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qy()>=stop)return;
double begin=qy();
int tries=0;
static int ban[qz][qz];
static int qA=0;
double denom=1./max(1,Q+qa.qe.qr);
double out[qz]={},in[qz]={};
auto w=[&](int u,int v){
Link z=zu[u][v];return z.qr*denom-z.zy*rho;
};
for(int i=0;i<n;i++){
if(!outE[i].empty())out[i]=w(i,outE[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}
if(pr)for(int i=0;i<n;i++){
out[i]=.095*out[i]+1.81*qM[0][i];
in[i]=.095*in[i]+1.81*qM[1][i];
}
auto loss=[&](int u,int v){return u==n||v==n?0.:.5*(out[u]+in[v])-w(u,v);};
int z6=0; for(int i=0;i<n;i++)z6+=Hi[i]-Lo[i];
bool narrow=z6<n*100;
double qm=heat/n;
int z5[qz]={},Zd=0;
qF qq=ans;
double qU=qa.q0();
static float qp[qz][qz];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qp[i][j]=w(i,j);
static float qt[qz][qz];
vector<pair<int,int>> touched;
auto zr=[&](const qF& a){
double p=0;for(int j=1;j<n;j++)p+=qt[a[j-1]][a[j]];return p;
};
auto reset=[&](){
for(auto [u,v]:touched){qt[u][v]=0;qp[u][v]=w(u,v);}
touched.clear();
};
auto bump=[&](int k){
int u=qq[k-1],v=qq[k];
if(!qt[u][v])touched.push_back({u,v});
qt[u][v]+=.064/n;qp[u][v]=w(u,v)-qt[u][v];
};
double drift=.029/n,wgt[4]={1,1,1,1};
int zX=0,q7=6;
zP QD(ans);
double QB=0;
while(qy()<stop){
double rent=0;
if(QX>1){
qU=QD.value.q0()-QB;
rent=(QX-1)*zt*clamp(6.2*(stop-qy())/(stop-begin)-.54,0.,1.);
}
zP r=QD;
double z1=QB,zD=0;
qF branch;
double zC=-1e90;
double zl=qa.q0();
++tries;++qA;
int op=0;
double ticket=z4()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qv=4+zs(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zs(2);
double zw=qm*(.3+z4())*(1.25-.82*(qy()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zs(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zM[list[zs(min(7,int(list.size())))]];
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
r.qx=3;
if((qg||za)&&n>45&&tries%23==7&&qy()+.01<stop){
auto walk=[&](){
struct W{int cuts[18];double merit,actual;};
vector<W> qB(1),qH;
int qs=16+zs(13);
qH.reserve(qs*42);
qB[0].cuts[0]=cut;
int left=r.at(cut-1),right=r.at(cut);
qB[0].actual=-qp[left][right];
for(int d=1;d<=17&&!qB.empty()&&qy()+.002<stop;d++){
qH.clear();
for(auto& t:qB){
int* c=t.cuts;
int qC[18],succ[18],ze[18]={};
iota(qC,qC+d,0);
sort(qC,qC+d,[&](int i,int j){return c[i]<c[j];});
for(int i=0;i<d;i++)succ[qC[i]]=qC[(i+1)%d];
int count=0;
for(int i=0;i<d;i++)if(!ze[i]){
++count;
for(int j=i;!ze[j];j=(succ[j]+1)%d)ze[j]=count;
}
int h=c[d-1],u=r.at(h-1);
if(d>2&&count==1&&t.actual+qp[u][right]>(za?-.14:-.32)/n){
qF a;
a.reserve(n);
int QO=qC[d-1];
a.insert(a.end(),qq.begin(),qq.begin()+c[qC[0]]);
for(int j=(qC[0]+1)%d;j!=QO;j=(succ[j]+1)%d)
a.insert(a.end(),qq.begin()+c[j],qq.begin()+c[succ[j]]);
a.insert(a.end(),qq.begin()+c[QO],qq.end());
Sol v=eval(a);
if(v.qi<=qj&&v.q0()-zr(a)>max(zC,qU-.11/n)){
qR(a);zD=zr(a);zC=v.q0()-zD;branch=move(a);
if(qa.q0()>zl+1e-12)return;
}
}
if(d==17)continue;
bitset<qz> z5;
for(int i=0;i<d;i++)z5[c[i]]=1;
auto emit=[&](int k){
if(k<0||k>n||z5[k])return;
z5[k]=1;
int v=r.at(k),x=r.at(k-1);
if(u==v)return;
if(u<n&&v<n&&(q2[u][v]||Hi[u]+1<Lo[v]||Lo[u]+1>Hi[v]))return;
int j=d-1;
while(j&&c[qC[j]]>k)--j;
if(c[qC[j]]>k)j=d-1;
int num=count+(ze[qC[j]]==1?1:-1);
if(num>18-d)return;
double actual=t.actual+qp[u][v]-qp[x][v];
double merit=actual+.5*(out[x]+in[right])-.081/n*(num-1);
if(num==1)merit+=.42*(qp[x][right]-.5*(out[x]+in[right]));
if(!za)merit-=.00058/n*abs(k-h);
if(merit<-.35/n)return;
W w=t;w.cuts[d]=k;w.actual=actual;w.merit=merit+.064/n*z4();
qH.push_back(w);
};
if(u<n)for(int v:outE[u])emit(r.zM[v]);
if(right<n){
int take=3;
for(int v:inE[right]){emit(1+r.zM[v]);if(!--take)break;}
}
for(int i=0;i<d;i++)if(ze[i]!=1){
emit(c[i]+1);emit(c[succ[i]]-1);
}
for(int j=-3;j<=3;j++)emit(h+j);
if(u==n)for(int i=0;i<24;i++)emit(zs(n));
emit(n);emit(0);
}
if(int(qH.size())>qs){
auto cmp=[](auto& a,auto& b){return a.merit>b.merit;};
int z=min(int(qH.size()),3*qs);
partial_sort(qH.begin(),qH.begin()+z,qH.end(),cmp);
int ct[qz]={},sz=0;
for(int i=0;i<z&&sz<qs;i++){
if(++ct[qH[i].cuts[d]]>3)continue;
qH[sz++]=qH[i];
}
qH.resize(sz);
}
qH.swap(qB);
}
};
walk();
}
if(QX>1||(!narrow&&zs(8))){
struct Za{
zP r;
int Qk;
double qx;
};
struct Pick{
zQ m;Sol v;
int qd,who,u,vv;
double qN,tax;
};
vector<Za> qB,QC;
qB.reserve(10);QC.reserve(10);
qB.push_back({QD,cut,QB});
double QW=.81+.14*z4();
int Qi=4+zs(4);
static int Qb[qz][qz];
for(int z=0;z<min(Qv,17)&&qy()<stop;z++){
Pick top[10];int num=0;
double qn=qU-.24/n;
for(int j=0;j<int(qB.size());j++){
auto& qI=qB[j];auto& p=qI.r;
int k=qI.Qk;
Qb[p.at(k-1)][p.at(k)]=qA;
double zg=p.value.q0()-qI.qx;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qJ[a]]||Lo[p.qJ[b]]>a)return;
int l=p.at(a-1),x=p.qJ[a],m=p.qJ[b-1],y=p.qJ[b],h=p.qJ[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qb[u][v]==qA)return;
zk Qf=mode==0?0:zT(p.zi[b]-p.zi[a],p.zi[d]-p.zi[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=zg+qp[l][y]+qp[m][t]+qp[h][x]-qp[l][x]-qp[m][y]-qp[h][t]-Qf*zt;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qf-QD.value.qi);
if(val+.3*zw<=qn)return;
val+=.3*zw*z4();
if(val<=qn)return;
int zM=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zM=r;break;}
if(zM<num&&val<=top[zM].qN)return;
zQ mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q8(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zu[l][y]+zu[m][t]+zu[h][x]-zu[l][x]-zu[m][y]-zu[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qI.qx+qt[l][y]+qt[m][t]+qt[h][x]-qt[l][x]-qt[m][y]-qt[h][t];
if(zM==num)num=min(num+1,Qi);
while(zM&&top[zM-1].qN<val){top[zM]=top[zM-1];zM--;}
top[zM]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qi)qn=top[num-1].qN;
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
if(k)for(int v:outE[p.qJ[k-1]]){
add(p.zM[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qJ[k]]){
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
for(int u:outE[p.qJ[k-1]]){
int i=p.zM[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qJ[k]]){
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
if(za)enumerate(integral_constant<int,0>{});
else if(qg)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QC.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QC.push_back({qB[p.who].r,p.qd,p.tax});
auto& row=QC.back().r;
row.apply(p.m,p.v);
double qN=p.v.q0()-p.tax-rent*(p.v.qi-QD.value.qi);
if(qN>max(zC,qU-.16/n)){zC=qN;branch=row.qJ;zD=p.tax;}
}
if(qa.q0()>zl+1e-12)break;
qB.swap(QC);
}
}else
for(int t=0;t<Qv&&qy()<stop;t++){
zQ qk{};
Sol qZ;
double high=-1e9,zx=-(t?.62:.48)/n;
int qd=-1;
double zf=-1e9,qv=-1e9,third=-1e9;
Sol ins;int send=0;zQ QU{};
double bias=.019/n;
auto qS=[&](zQ m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qA||ban[y][q]==qA)return;
double zB=qp[l][u]+qp[y][q]-qp[l][x]-qp[z][q];
if(b==c)zB+=qp[z][x]-qp[y][u];
else zB+=qp[z][r.qJ[b]]+qp[r.qJ[c-1]][x]-qp[y][r.qJ[b]]-qp[r.qJ[c-1]][u];
zF X=r.zi[b]-r.zi[a],Y=r.zi[c]-r.zi[b],Z=r.zi[d]-r.zi[c];
zk dc=zT(X,Y+Z)+zT(Y,Z);
zk qi=r.value.qi+dc;
if(qi>r.Qj)return;
double qr=zB-zt*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qr<=zx)return;
double weak=-1e8; int carry=-1;
auto check=[&](int i,int j,int k){double val=loss(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);
if(b==c){
if(ban[z][x]==qA)return;
check(z,x,a+d-c);
}else{
if(ban[z][r.qJ[b]]==qA||ban[r.qJ[c-1]][x]==qA)return;
check(z,r.qJ[b],a+d-c);check(r.qJ[c-1],x,a+d-b);
}
double ql=qr+min(floorGap,weak)*credit+zw*z4();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zf){
third=qv;qv=zf;zf=ql;QU=m;ins=v;send=carry;
}else if(ql>qv){third=qv;qv=ql;}
else third=ql;
};
const int H=close?2:zs(3)?4:9;
auto scan=[&](int i){
if(i==cut||z5[i]==Zd)return;
z5[i]=Zd;zf=qv=third=-1e9;
int a=min(cut,i),b=max(cut,i);
const int Qy=r.at(a-1),tail=r.at(b);
int x=r.qJ[a],y=r.qJ[b-1];
if(b<n&&a>=Lo[tail]){
int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){
if(Lo[r.qJ[b+k-1]]>a+k-1)break;
qS({a,b,b,b+k});
}
}
if(a&&b-1<=Hi[Qy]){
int hi=min({a,H,a-Lo[x]});
for(int k=1;k<=hi;k++){
if(Hi[r.qJ[a-k]]<b-k)break;
qS({a-k,a,a,b});
}
}
if(b-a>1){
int hi=min(b-a-1,H);
for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.qJ[a+k]]>a)continue;
qS({a,a+k,a+k,b});
}
hi=min(hi,b-a-1-hi);
for(int k=1;k<=hi;k++){
if(a+k-1<Lo[y]||Hi[r.qJ[b-k-1]]<b-1)continue;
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
if(zf>-1e8){
double merit=zf+min(bias,.23*(zf-qv+(close?0:zf-third)));
if(merit>high){
high=merit;qk=QU;qZ=ins;qd=send;
zx=max(zx,high-bias-floorGap*credit-zw);
}
}
};
++Zd;
int rad=narrow?17:close?7:zs(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qJ[cut-1]]){scan(r.zM[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qJ[cut]]){scan(r.zM[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QK,qk.end})ban[r.at(k-1)][r.at(k)]=qA;
auto [a,b,c,d]=qk;
auto qx=[&](int k){return qt[r.at(k-1)][r.at(k)];};
z1-=qx(a)+qx(b)+qx(d)+(b==c?0:qx(c));
r.apply(qk,qZ);
z1+=qx(a)+qx(a+d-c)+qx(d)+(b==c?0:qx(a+d-b));
if(qa.q0()>zl+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.q0()-z1>zC&&r.value.q0()-z1>qU-.175/n){
zC=r.value.q0()-z1;zD=z1;branch=r.qJ;
}
if(r.value.q0()<zl-1./n)break;
cut=qd;
}
if(!qg&&tries%87==0)zG(ans,r.qJ,zs(2),stop);
bool win=qa.q0()>zl+1e-12;
if(win){zX=0;q7=max(6,q7-2);}
else if(++zX%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:zC>qU?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qq=ans;QD=zP(ans);QB=zr(ans);qU=qa.q0()-QB;
}else if(zC+zD>zl-.86/n&&zC>qU+drift*log(z4())){
qq=move(branch);qU=zC;QB=zD;QD=zP(qq);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zs(n-1),u=qq[j-1],v=qq[j];
double s=(.04/n+loss(u,v))/(1+30*n*qt[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QB=zr(qq);qU=QD.value.q0()-QB;
}
}
reset();
}
void search(){
if(QH()){Qm=true;return;}
const double hard=zL-.015;
double qf=min(hard,max(qy()+.75,zL*.35));
if(!qg) QA(min(hard*.2,qy()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qg)qf=hard-.02;
if(range>=n*95&&(qg||za))qf=min(qf,qy()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qy()>=qf)return;
QR();
if(qg){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(za){
for(int t=0;t<3&&!Qm&&qy()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qr);
qR(matching(denom,0.,0.,min(qf*.30,qy()+.29)));
if(Q+qa.qe.qr==denom)break;
}
}
}
if(Qm)return;
zP Zc(ans);
Zc.zZ(min(qf,qy()+.14),16);
if(za&&qg) zN(min(qf,qy()+.65));
int z6=0;
for(int u=0;u<n;++u) z6+=Hi[u]-Lo[u];
bool zC=!qg&&z6<75*n;
qF Qh=q8;
if(!qg&&z8.qi<qj-qj/200){
for(int q6=0;q6<4&&qy()<qf*.13;++q6){
qF qc=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qc).qi>qj)continue;
zP zz(qc);
qR(qc);
zz.zZ(min(qf,qy()+.023),5);
zG(ans,zz.qJ,q6%2,min(qf,qy()+.012));
}
}
double QY=qa.q0();
int zX=0;
for(int qo=0;qy()<qf;++qo){
if(qa.q0()>QY+1e-8){QY=qa.q0();zX=0;}
else ++zX;
if(zX>=5&&qy()>.94&&(n<=68||z6<=9*n))break;
bool qY=!za&&z8.qi>=qj-qj/200;
if(zC&&!qY&&qy()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qi=min(qo%3==0?620:470,148000/n);
qF zz=Qo(ans,w,Qi,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qy()+.50),true);
if(eval(zz).qi<=qj){
zP tune(zz);
tune.zZ(min(qf,qy()+.03),5);
}
}
if(!qg&&qy()<qf){
int w=qY?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qy()+(qY?.25:.12)));
}
if(qY&&!qg&&qy()<qf){
int qE=qo%3==0?14:qo%3==1?21:10;
int qs=min(520,106000/n);
Qo(qo%3==0?q8:ans,qE,qs,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qy()+.49),true);
}
if(qo&&!qg){
double qb=min(qf,qy()+.035);
for(int k=0;k<3&&qy()<qb;++k) remix(ans,qb,qY?10:2);
}
if(za&&qg&&qo) zN(min(qf,qy()+.15));
qF old=ans;
qF qc=ans;
if(qo%4==2&&(qY||qg||qo>4)){
qF qv=(!qY&&!qg)?
bundles(q8,.1,zs(2)):qX(q8,zs(2),.6+z4()*2.);
Sol v=eval(qv);
if(v.qi<=qj){
qR(qv);
qc=move(qv);
} else if(qY) qc=q8;
}
if(qo&&qg&&qo%3==1){
qF qv=matching(max(1,Q+qa.qe.qr),za?0.:5.,.02*z4(),min(qf,qy()+.12));
if(eval(qv).qi<=qj){
qR(qv);
qc=move(qv);
}
}
zP work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!za&&!qY) slice*=.62;
if(qY) slice*=.83;
if(qY&&!qg) slice*=.45;
if(zC&&!qY) slice*=.68;
double reserve=qg?0.:.10;
Zb(work,min(qf-reserve,qy()+slice),qo);
if(!qg&&qy()<qf){
double qb=min(qf,qy()+.050);
zG(ans,work.qJ,qo&1,qb);
zG(ans,Qh,!(qo&1),qb);
zG(ans,old,qo&1,qb);
Qh=work.qJ;
}
if(qy()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zP polish(ans);
polish.zZ(min(qf,qy()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qm&&!settled()&&qa.qi<=qj)Zg(zL-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
