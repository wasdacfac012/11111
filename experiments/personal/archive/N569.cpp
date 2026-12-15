#include <bits/stdc++.h>
using namespace std;
namespace routing{
using zk = long long;
using qC = vector<int>;
using Clock = chrono::steady_clock;
constexpr int qq = 501;
constexpr zk INF = (1LL<<61);
constexpr double rho = 2e-6;
const auto Q1 = Clock::now();
double zJ = 4.30;
double qx(){ return chrono::duration<double>(Clock::now()-Q1).count(); }
uint64_t state = 20261208;
unsigned rng(){
state ^= state >> 12;
state ^= state << 25;
state ^= state >> 27;
return (state * 2685821657736338717ULL) >> 32;
}
int zv(int count){ return (uint64_t(rng())*count)>>32; }
double z8(){ return (rng()+0.5)/4294967296.; }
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
zk qU(bool QN=false){
int c=qd();
while (c>=0&&c<=' ') c=qd();
zk value=0;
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
} zt;
struct Link{
int qp=0,zy=0;
Link operator+(Link b) const{ return{qp+b.qp,zy+b.zy}; }
Link operator-(Link b) const{ return{qp-b.qp,zy-b.zy}; }
};
struct zA{
zk zF=0,zO=0;
zA operator+(zA b) const{ return{zF+b.zF,zO+b.zO}; }
zA operator-(zA b) const{ return{zF-b.zF,zO-b.zO}; }
};
zk zN(zA a,zA b){ return b.zF*a.zO-a.zF*b.zO; }
int n,Q,Lo[qq],Hi[qq];
zk qj,zl;
double zr;
zA zu[qq];
Link zs[qq][qq];
qC pre[qq],z2[qq],topo;
bitset<qq> qV[qq],succs[qq];
bool qh=true,zq=true;
struct Sol{
zk qi=INF;
Link qe;
double zc() const{
return log(max(1e-100,double(Q+qe.qp))) - qi*zr - qe.zy*rho;
}
bool beats(const Sol& qt) const{
if(qi==INF)return false;
if(qi>qj||qt.qi>qj)return qi<qt.qi;
return zc()>qt.zc()+1e-13;
}
};
Sol qa,z5;
qC ans,q8;
bool readProblem(){
n=zt.qU();
if(n<1||n>=qq)return false;
zk Q5=zt.qU();
qj=zt.qU();
zr=1./qj;
for(int i=0;i<n;++i){
Q+=zt.qU(true);
zu[i]={zt.qU(),zt.qU()};
zl+=Q5*zu[i].zO+zt.qU()*zu[i].zF;
if(zN(zu[i],zu[0])) zq=false;
}
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zs[i][j].qp=zt.qU(true);
for(int i=0;i<n;++i) for(int j=0;j<n;++j) zs[i][j].zy=zt.qU(true);
int m=zt.qU();
qh=(m==0);
while (m--){
int u=zt.qU()-1,v=zt.qU()-1;
z2[u].push_back(v);
pre[v].push_back(u);
}
vector<int> qP(n);
for(int u=0;u<n;++u){
Lo[u]=zt.qU()-1;
Hi[u]=zt.qU()-1;
qh &= Lo[u]==0&&Hi[u]==n-1;
qP[u]=pre[u].size();
if(!qP[u]) topo.push_back(u);
}
for(int i=0;i<n;++i){
if(i>=int(topo.size()))return false;
int u=topo[i];
Lo[u]=max(Lo[u],int(qV[u].count()));
for(int v:z2[u]){
qV[v]|=qV[u];
qV[v].set(u);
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
Sol eval(const qC& qc){
if(int(qc.size())!=n)return{};
Sol value{zl,{}};
zk context=0;
bitset<qq> Qi;
int za=n;
for(int k=0;k<n;++k){
int u=qc[k];
if(u<0||u>=n||Qi[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u]) if(!Qi[v])return{};
Qi.set(u);
value.qi+=context*zu[u].zO;
context+=zu[u].zF;
value.qe=value.qe+zs[za][u];
za=u;
}
return value;
}
void qR(const qC& qc){
Sol v=eval(qc);
if(v.qi<z5.qi){
z5=v;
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
vector<int> qL(n),qv(n),q7(all+1);
vector<zk> tail(all+1,INF);
for(int u=0;u<n;++u){
for(int v:pre[u]) qL[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i) qv[i]|=1<<u;
}
for(int qA=1;qA<=all;++qA)
q7[qA]=q7[qA&(qA-1)]+zu[__builtin_ctz(qA)].zF;
tail[all]=0;
for(int qA=all-1;qA>=0;--qA){
for(int s=qv[__builtin_popcount(qA)]&~qA;s;s&=s-1){
int u=__builtin_ctz(s);
if(!(qL[u]&~qA))
tail[qA]=min(tail[qA],tail[qA|(1<<u)]+q7[qA]*zu[u].zO);
}
}
qC zD;
int qA=0;
for(int k=0;k<n;++k){
for(int s=qv[k]&~qA;s;s&=s-1){
int u=__builtin_ctz(s),qd=qA|(1<<u);
if(!(qL[u]&~qA)&&tail[qA]==tail[qd]+q7[qA]*zu[u].zO){
zD.push_back(u);
qA=qd;
break;
}
}
}
qR(zD);
if(n>11)return false;
zD.clear();
bool done=true;
int calls=0;
auto dfs=[&](auto&& visit,int z4,Sol cur,int qT)->void{
if((++calls&4095)==0&&qx()>zJ*.55) done=false;
if(!done)return;
if(z4==all){
if(cur.beats(qa)) qR(zD);
return;
}
for(int s=qv[zD.size()]&~z4;s;s&=s-1){
int u=__builtin_ctz(s),qd=z4|(1<<u);
zk qi=cur.qi+q7[z4]*zu[u].zO;
if(qL[u]&~z4||qi+tail[qd]>qj)continue;
zD.push_back(u);
visit(visit,qd,{qi,cur.qe+zs[qT][u]},u);
zD.pop_back();
if(!done)break;
}
};
dfs(dfs,0,{zl,{}},n);
return done;
}
qC qY(const qC& hint,bool qg,double focus){
vector<int> Qa(n),rel(n),QF(n),qP(n),z7(n);
for(int k=0;k<n;++k){
int u=hint[k];
z7[u]=qg?n-1-k:k;
rel[u]=qg?n-1-Hi[u]:Lo[u];
Qa[u]=qg?n-1-Lo[u]:Hi[u];
++QF[Qa[u]];
qP[u]=(qg?z2[u]:pre[u]).size();
}
for(int i=0,zE=0;i<n;++i){
zE+=QF[i];
QF[i]=i+1-zE;
}
qC result;
int za=n;
double qm=max(1.,Q+80000.*(n-1));
for(int i=0;i<n;++i){
int bound=i;
while (bound<n&&QF[bound]>0) ++bound;
int pick=-1;
double qk=-1e100;
for(int u=0;u<n;++u){
if(qP[u]||rel[u]>i||Qa[u]>bound)continue;
Link zS=qg?zs[u][za]:zs[za][u];
double bid=-double(z7[u])/n;
if(focus>0)
bid+=focus*(n*(zS.qp/qm-rho*zS.zy)+.04*z8());
if(bid>qk){qk=bid;pick=u;}
}
if(pick<0)return{};
qP[pick]=-1;
for(int v:(qg?pre[pick]:z2[pick])) --qP[v];
for(int j=i+1;j<Qa[pick];++j) --QF[j];
result.push_back(pick);
za=pick;
}
if(qg) reverse(result.begin(),result.end());
return result;
}
qC cover(bool qg=false){
qC qu(n,-1),Qc(n,-1);
auto augment=[&](auto&& self,int u,int qy)->bool{
for(int v:(qg?pre[u]:z2[u])) if(Qc[v]!=qy){
Qc[v]=qy;
if(qu[v]<0||self(self,qu[v],qy)){
qu[v]=u;
return true;
}
}
return false;
};
for(int u:topo) augment(augment,u,u);
return qu;
}
qC contract(qC qu,bool qg,bool& unique){
vector<zA> size(zu,zu+n);
vector<qC> q9(n);
for(int i=0;i<n;++i) q9[i]={i};
qC qX;
unique=true;
for(int left=n;left;--left){
int u=-1;
bool tie=false;
for(int v=0;v<n;++v) if(!q9[v].empty()){
zk zC=u<0?0:zN(size[u],size[v]);
if(u<0||(qg?zC>0:zC<0)){
u=v;
tie=false;
} else if(!zC) tie=true;
}
if(tie) unique=false;
auto& dest=qu[u]<0?qX:q9[qu[u]];
dest.insert(dest.end(),q9[u].begin(),q9[u].end());
q9[u].clear();
if(qu[u]>=0) size[qu[u]]=size[qu[u]]+size[u];
for(int& p:qu) if(p==u) p=qu[u];
}
if(qg) reverse(qX.begin(),qX.end());
return qX;
}
void Qq(const qC& a,const qC& b,double zo,int Qu){
if(a.empty()||b.empty()||qx()>=zo)return;
const qC* zh[2]={&a,&b};
int QS[qq],where[qq],qL[qq]={};
int count[2]={int(a.size()),int(b.size())};
zk zF[2][qq]={};
for(int s=0;s<2;++s) for(int j=0;j<count[s];++j){
int u=(*zh[s])[j];
QS[u]=s;
where[u]=j;
zF[s][j+1]=zF[s][j]+zu[u].zF;
}
for(int u=0;u<n;++u) for(int p:pre[u]){
if(QS[u]!=QS[p]) qL[u]=max(qL[u],where[p]+1);
else if(where[p]>=where[u])return;
}
const int stride=count[1]+1,zE=(count[0]+1)*stride;
struct Step{ zk qK; int u,to; };
struct Cell{
zk low=INF;
Step move[2];
int qP=0;
};
vector<Cell> grid(zE);
grid.back().low=0;
for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){
const int zP=i+j,at=i*stride+j;
auto& state=grid[at];
for(int s=0;s<2;++s){
int index=s?j:i;
if(index==count[s])continue;
int u=(*zh[s])[index],to=at+(s?1:stride);
if(zP<Lo[u]||zP>Hi[u]||qL[u]>zP-index||grid[to].low==INF)continue;
zk qs=zu[u].zO*(zF[0][i]+zF[1][j])+grid[to].low;
state.low=min(state.low,qs);
state.move[state.qP++]={qs,u,to};
}
for(int k=0;k<state.qP;++k) state.move[k].qK-=state.low;
}
}
if(grid[0].low==INF)return;
zk Qv=qj-zl-grid[0].low;
qC qc;
for(int at=0;at!=zE-1;){
const auto& cell=grid[at];
const Step& move=cell.move[cell.move[0].qK!=0];
qc.push_back(move.u);
at=move.to;
}
qR(qc);
if(Qv<0)return;
vector<array<double,2>> value(zE);
double q1=1,low=1,high=0;
for(int it=0;it<Qu&&qx()<zo;++it){
double qm=max(1,Q+qa.qe.qp);
auto zS=[&](int u,int v){ return zs[u][v].qp/qm-zs[u][v].zy*rho; };
for(int at=zE-2;at>=0;--at){
const auto& cell=grid[at];
for(int k=0;k<cell.qP;++k){
const Step& x=cell.move[k];
const auto& zd=grid[x.to];
double future=zd.qP ? -1e100:0.;
for(int h=0;h<zd.qP;++h)
future=max(future,zS(x.u,zd.move[h].u)+value[x.to][h]);
value[at][k]=future-q1*x.qK*zr;
}
}
int za=n;
zk qN=Qv;
qc.clear();
bool constrained=false;
for(int at=0;at!=zE-1;){
auto& cell=grid[at];
int k=0;
if(cell.qP==2){
k=value[at][1]+zS(za,cell.move[1].u)>value[at][0]+zS(za,cell.move[0].u);
if(cell.move[k].qK>qN){
constrained=true;
k^=1;
}
}
auto x=cell.move[k];
qN-=x.qK;
za=x.u;
qc.push_back(za);
at=x.to;
}
qR(qc);
if(constrained) low=q1;
else if(q1>1) high=q1;
else if(Q+qa.qe.qp==qm)break;
else continue;
q1=high?sqrt(low*high):low*6;
if(high&&high<1.00001*low)break;
}
}
bool weave(qC zp,const qC& qd){
int a[3][qq],l[3]={},id[qq],at[qq],need[qq][3]={};
zk sum[3][qq]={};
for(int j=0;j<3;j++){
a[j][0]=n;
for(int u=zp[j];u>=0;u=qd[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;
sum[j][h]=sum[j][h-1]+zu[u].zF;
}
}
for(int u=0;u<n;u++)for(int v:pre[u])
need[u][id[v]]=max(need[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>> from(N);
vector<array<double,3>> dp(M);
double qm=max(1,Q+70000*(n-1)),zO=1;
for(int pass=0;pass<9&&qx()<zJ*.55;pass++){
int x[3];
for(int z=1;z<N;z++){
if(!(z&32767)&&qx()>zJ*.65)return false;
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
Link e=zs[a[j][x[j]-(i==j)]][u];
double d=(!k?0:p[j])+e.qp/qm-e.zy*rho;
if(d>qk){qk=d;from[z][i]=j;}
}
qk-=(t-zu[u].zF)*zu[u].zO*zr*zO;
}
}
auto &v=dp[(N-1)%M];
int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
qC q(n);
for(int z=N-1,k=n;z;){
q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}
Sol r=eval(q);qR(q);
if(r.qi>qj){zO*=10;continue;}
if(zO>1)return false;
if(qm==Q+r.qe.qp)return true;
qm=max(1,Q+r.qe.qp);
}
return false;
}
double qM[2][qq],QX=1;
bool pr;
template<class F>void QA(F c,double Qx,int Qu,double za){
double QZ[2][qq]={};
for(int h=0;h<Qu&&qx()<za;h++){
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
for(int k=8;k>=0;k--)v+=(qk[k]-v)*Qx;
QZ[a][i]+=(v-QZ[a][i])*.76;
}
}
memcpy(qM,QZ,sizeof QZ);
}
void braid(qC zp,const qC& qd,int qz,double zO,double qb,bool rev,double Q3){
int m=zp.size();
if(m<2||m>96||qx()>=qb)return;
int nx[qq],id[qq],Qa[qq],Qo[qq],Qt[qq]={};
qC zh[96];
zA suf[qq];
for(int i=0;i<m;i++){
auto& l=zh[i];
for(int u=zp[i];u>=0;u=qd[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int za=n;
for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=za;id[u]=i;
Qa[u]=rev?n-1-Lo[u]:Hi[u];
Qo[u]=rev?n-1-Hi[u]:Lo[u];
zA a=zu[u];if(rev)swap(a.zO,a.zF);
suf[u]=suf[za]+a;Qt[u]=Qt[za]+1;za=u;
}
}
static zk D[qq][qq],qK[qq][qq];
static double link[qq][qq];
double qm=max(1,Q+max(qa.qe.qp,60000*(n-1)));
zk zg=zl;
for(int i=0;i<m;i++)for(int u:zh[i]){
zg+=(suf[u].zF-suf[nx[u]].zF)*suf[nx[u]].zO;
}
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b];
auto first=[&](int x,int y){
if((rev?succs[x]:qV[x])[y]||Qo[x]>=Qa[y])return INF;
return D[nx[x]][y]+(suf[x].zF-suf[nx[x]].zF)*suf[y].zO;
};
zk x=first(u,v),y=first(v,u),z=min(x,y);
D[u][v]=D[v][u]=z;
qK[u][v]=x-z;qK[v][u]=y-z;
}
zg+=D[zh[i][0]][zh[j][0]];
}
for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){
Link e=rev?zs[v][u]:zs[u][v];
link[u][v]=e.qp/qm-e.zy*rho;
}
if(m>=5&&m<=25){
QA([&](int i,int j){
return (rev?qV[j][i]:qV[i][j])||Qo[i]+1>Qa[j]||Qo[j]>Qa[i]+1?0.:link[i][j];},.175,6,qb);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=.46*(qM[0][i]+qM[1][j]);
}
static double A[qq][qq],Z[qq][qq],P[qq][qq];
bool efit=m>=5&&m<=25;
if(efit){
double T=rev?.031:.023;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return qK[x][y]*zr*n*zO;};
auto Qx=[&](int p,int q){
if((rev?succs[p]:qV[p])[q]||Qo[p]+1>Qa[q]||Qo[q]>Qa[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);
return n*link[p][q]-c-(rev?.12:.13)-.11*min(c,.25);
};
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(zh[i].size())-1;a>=0;a--)for(int b=int(zh[j].size())-1;b>=0;b--){
int u=zh[i][a],v=zh[j][b],x=nx[u],y=nx[v];
double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(Qx(u,v),Qx(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=.46*(g-f-Z[x][v]+A[x][v])/n;
P[v][u]=.46*(g-f-Z[u][y]+A[u][y])/n;
}
}
struct End{double val;int qT,za;zk qs;};
const End nil{-1e90,-1,n,0};
struct State{unsigned short Qz[96];uint64_t key;End top,alt;};
struct Zb{uint64_t key;End top,alt;int src,i;double merit;};
struct Record{int qT,u;};
vector<Record> hist;hist.reserve(2*qz*n);
State first{};first.alt=nil;first.top={0,-1,n,zg};
for(int i=0;i<m;i++)first.Qz[i]=zh[i][0];
vector<State> qS(1,first),zT;
int size=1;while(size<2*m*qz)size*=2;
vector<int> qy(size,-1),who(size);
vector<Zb> buf;buf.reserve(m*qz);
uint64_t QO[qq],zz=67438199;
for(int i=0;i<n;i++){zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;QO[i]=zz;}
double Q7=zO*zr;
double bias[qq];
for(int u=0;u<n;u++)bias[u]=log(Qt[u])*Q3/n;
for(int k=0;k<n;k++){
if(qx()>qb)return;
buf.clear();
for(int s=0;s<int(qS.size());s++){
const auto& p=qS[s];auto a=p.Qz;
int Qg=-1;
for(int i=0;i<m;i++)if(a[i]!=n&&Qa[a[i]]<=k){
if(Qg!=-1||Qa[a[i]]<k){Qg=-2;break;}
Qg=i;
}
if(Qg==-2)continue;
for(int i=Qg<0?0:Qg;i<(Qg<0?m:Qg+1);i++){
int u=a[i];if(u==n||Qo[u]>k)continue;
bool ok=true;
for(int v:(rev?z2[u]:pre[u]))if(Qt[a[id[v]]]>=Qt[v]){ok=false;break;}
if(!ok)continue;
zk c=0;
double hold=0;
for(int j=0;j<m;j++)if(j!=i){
int v=a[j];c+=qK[u][v];if(efit)hold+=P[u][v];
}
double x=p.top.qs+c<=qj?p.top.val+link[p.top.za][u]:-1e90;
double y=p.alt.qs+c<=qj?p.alt.val+link[p.alt.za][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;
End e{max(x,y)-c*Q7+bias[u]-hold,q.qT,u,q.qs+c};
uint64_t key=p.key^QO[u];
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
zT.resize(buf.size());
for(int j=0;j<int(buf.size());j++){
auto& b=buf[j];auto& t=zT[j];
t=qS[b.src];t.key=b.key;t.Qz[b.i]=nx[t.Qz[b.i]];
t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->qT,e->za});e->qT=hist.size()-1;
}
}
qS.swap(zT);
}
for(auto e:{qS[0].top,qS[0].alt})if(e.val>-1e80){
qC qc;
for(int k=e.qT;k>=0;k=hist[k].qT)qc.push_back(hist[k].u);
if(!rev)reverse(qc.begin(),qc.end());
qR(qc);
}
}
bool QI(){
qC ql=topo;
stable_sort(ql.begin(),ql.end(),[](int x,int y){return Hi[x]<Hi[y];});
qR(qY(ql,false,0));
qR(topo);
if(n==1||equal(Lo,Lo+n,Hi))return qa.qi<=qj;
if(smallProblem())return true;
qC qu=cover();
qC qd(n,-1),zp;
for(int u=0;u<n;++u){
if(qu[u]<0) zp.push_back(u);
else qd[qu[u]]=u;
}
if(zp.size()==1)return qa.qi<=qj;
if(zp.size()==3&&weave(zp,qd))return true;
int z3=0;
for(int u=0;u<n;u++)z3+=Hi[u]-Lo[u];
if(zp.size()>=4&&int(zp.size())<=min(96,max(24,n/6))&&z3>60*n){
int m=zp.size();
int qz=min({9000,41000/m,975000/(m*m)});
for(int z=0;z<3&&qx()<1.6;z++){
braid(zp,qd,z?qz:qz/3,z==2?1.1:1.,2.35,z==1,z==1?.15:z==2?.09:.045);
}
}
if(zp.size()==2){
qC zh[2];
for(int s=0;s<2;++s)
for(int u=zp[s];u>=0;u=qd[u]) zh[s].push_back(u);
Qq(zh[0],zh[1],min(zJ*.65,qx()+.25),22);
}
if(zq)return false;
qC z7(n);
for(int k=0;k<n;++k) z7[topo[k]]=k;
for(int mode=0;mode<14&&qx()<zJ*.25;++mode){
bool back=mode%2;
qC forest(n,-1);
if(mode==0) forest=qu;
else if(mode==1) forest=cover(true);
else for(int u=0;u<n;++u){
const auto& q4=back?z2[u]:pre[u];
for(int p:q4){
int& old=forest[u];
if(old<0||(back?z7[p]<z7[old]:z7[p]>z7[old])) old=p;
}
}
bool unique=false;
qC qc=contract(forest,back,unique);
for(int i=0;i<n;++i) z7[qc[i]]=i;
Sol v=eval(qc);
qR(qc);
if(v.qi==qj&&unique)return true;
if(v.qi>qj){
qR(qY(qc,back,0));
qR(qY(qc,!back,0));
}
if(qa.qi<=qj&&mode>=2)break;
}
stable_sort(ql.begin(),ql.end(),[](int x,int y){return zN(zu[x],zu[y])>0;});
qR(qY(ql,false,0));
qR(qY(ql,true,0));
return false;
}
bool Qn=false;
qC matching(double qm,double zO,double noise,double qb,const vector<qC>& pieces={}){
const bool q5=!pieces.empty();
int m=q5?int(pieces.size()):n+1;
auto expand=[&](const qC& qd){
qC qc;
qc.reserve(n);
for(int u=qd[m-1];u!=m-1;u=qd[u]){
if(!q5) qc.push_back(u);
else qc.insert(qc.end(),pieces[u].begin(),pieces[u].end());
}
return qc;
};
vector<double> costs(m*m);
auto qs=[&](int u,int v)->double&{ return costs[u*m+v]; };
for(int u=0;u<m;++u) for(int v=0;v<m;++v){
if(u==v){qs(u,v)=1e10;continue;}
if(q5){
Link e=zs[pieces[u].back()][pieces[v].front()];
qs(u,v)=rho*e.zy-e.qp/qm;
continue;
}
double w=rho*zs[u][v].zy-zs[u][v].qp/qm;
if(u<n&&v<n){
if(qV[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v]) w+=5.;
w+=zO*max(0LL,-zN(zu[u],zu[v]))*zr;
}
qs(u,v)=w+noise*z8()/n;
}
vector<int> zV(m,-1),qd(m,-1),qT(m);
vector<double> zm(m),qD(m);
vector<char> done(m);
vector<char> locked(m),forbidden(m*m);
auto augment=[&](int QH,double zx=1e70)->bool{
fill(qD.begin(),qD.end(),1e80);
fill(done.begin(),done.end(),0);
int u=QH,zH=-1;
double QK=0;
while (u!=-1){
double zg=u==QH?0:QK-qs(u,qd[u])+zm[qd[u]];
int v=-1;
for(int j=0;j<m;++j) if(!done[j]&&!locked[j]){
double d=zg+qs(u,j)-zm[j];
if(!forbidden[u*m+j]&&d<qD[j]){
qD[j]=d;
qT[j]=u;
}
if(v<0||qD[j]<qD[v]||(qD[j]==qD[v]&&zV[j]<0)) v=j;
}
if(v<0||qD[v]>1e60||qD[v]>zx+1e-12)return false;
QK=qD[v];
done[v]=1;
zH=v;
u=zV[v];
}
for(int j=0;j<m;++j) if(done[j]) zm[j]+=qD[j]-QK;
while (zH>=0){
u=qT[zH];
zV[zH]=u;
swap(qd[u],zH);
}
return true;
};
for(int row=0;row<m;++row){
if((row&15)==0&&qx()>=qb)return{};
if(!augment(row))return{};
}
if(zq&&zO==0&&noise==0&&qm==Q+qa.qe.qp){
double internal=0;
if(q5) for(auto& qc:pieces) for(int i=1;i<int(qc.size());++i){
Link e=zs[qc[i-1]][qc[i]];
internal+=rho*e.zy-e.qp/qm;
}
int explored=0;
bool complete=true;
double leafBound=-1e100;
auto Za=[&](auto&& dfs,int Qw)->void{
if(qx()>=qb||Qw>40||++explored>40000){ complete=false; return; }
double sum=internal;
for(int i=0;i<m;++i) sum+=qs(i,qd[i]);
double Q2=log(qm)-1.+Q/qm-sum-z5.qi*zr;
if(Q2<=qa.zc()+1e-12)return;
vector<int> cycle;
bitset<qq> Qi;
for(int i=0;i<m;++i) if(!Qi[i]){
int size=0;
vector<int> Qy;
for(int u=i;!Qi[u];u=qd[u]){
Qi.set(u);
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
auto oldNext=qd,oldOwner=zV;
auto oldPotential=zm;
int QN=0;
for(int u:cycle){
if(qx()>=qb||explored>40000){complete=false;break;}
int v=qd[u];
qd[u]=zV[v]=-1;
forbidden[u*m+v]=1;
double zx=qs(u,v)-zm[v]+Q2-qa.zc();
if(augment(u,zx)) dfs(dfs,Qw+1);
forbidden[u*m+v]=0;
qd=oldNext;
zV=oldOwner;
zm=oldPotential;
locked[v]=1;
++QN;
}
for(int k=0;k<QN;++k) locked[qd[cycle[k]]]=0;
};
Za(Za,0);
if(complete&&!q5&&leafBound<=qa.zc()+1e-11)
Qn=true;
}
struct Join{
double loss;
int a,b,c,d;
bool operator<(const Join& x) const{ return loss>x.loss; }
};
vector<int> z6(m,-1);
int zn=0;
for(int i=0;i<m;++i) if(z6[i]<0){
for(int j=i;z6[j]<0;j=qd[j]) z6[j]=zn;
++zn;
}
priority_queue<Join> Q4;
auto qO=[&](int u,int v){
if(z6[u]==z6[v])return;
int x=qd[u],y=qd[v];
Q4.push({qs(u,y)+qs(v,x)-qs(u,x)-qs(v,y),u,v,x,y});
};
if(zn>1)
for(int u=0;u<m;++u) for(int v=0;v<u;++v) qO(u,v);
while (zn>1){
if(qx()>=qb||Q4.empty())return{};
auto [loss,u,v,x,y]=Q4.top();
Q4.pop();
if(z6[u]==z6[v]||qd[u]!=x||qd[v]!=y)continue;
int old=z6[v];
for(int& id:z6) if(id==old) id=z6[u];
swap(qd[u],qd[v]);
--zn;
for(int i=0;i<m;++i){ qO(u,i);qO(v,i); }
}
return expand(qd);
}
void zK(double qb){
if(n<12)return;
vector<double> z7(n);
qC cuts(n-1);
iota(cuts.begin(),cuts.end(),1);
for(int iter=0;qx()<qb;++iter){
double qm=max(1,Q+qa.qe.qp);
int size=min(n-1,25+zv(min(n,120)));
int center=zv(n),pivot=ans[center];
auto zS=[&](int u,int v){return n*(zs[u][v].qp/qm-rho*zs[u][v].zy);};
for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];
double z=z8();
switch (iter%4){
case 0: z+=3.*zS(u,v);break;
case 1: z-=2.*max({zS(u,pivot),zS(pivot,u),zS(v,pivot),zS(pivot,v)});break;
case 2: z+=zS(u,v)+(abs(i-center)<=size/3?-.85:0.);break;
default: break;
}
z7[i]=z;
}
if(size<n-1)
nth_element(cuts.begin(),cuts.begin()+size,cuts.end(),[&](int a,int b){return z7[a]<z7[b];});
bitset<qq> split;
for(int i=0;i<size;++i) split.set(cuts[i]);
vector<qC> QP(1);
for(int i=0;i<n;++i){
if(split[i]) QP.emplace_back();
QP.back().push_back(ans[i]);
}
QP.push_back({n});
qR(matching(qm,0.,0.,min(qb,qx()+.014),QP));
}
}
struct Node{
zk zF,zY;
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
return qa.qi<=qj&&upperLog<=qa.zc()+1e-11;
}
void zj(vector<Node>& q2,vector<Edge>& qe,double qb,bool qG=false,bool full=false){
auto QM=[&](const qC& zD,zk=INF){
if(qG) qR(qC(zD.rbegin(),zD.rend()));
else qR(zD);
};
int end=q2.size()-1;
q2[end].zY=0;
for(int i=end-1;i>=0;--i){
Node& qE=q2[i];
int qR=qE.begin;
for(int j=qE.begin;j<qE.end;++j){
Edge x=qe[j];
if(q2[x.to].zY==INF)continue;
x.qK+=q2[x.to].zY;
qE.zY=min(qE.zY,x.qK);
qe[qR++]=x;
}
qE.end=qR;
for(int j=qE.begin;j<qE.end;++j) qe[j].qK-=qE.zY;
}
if(q2[0].zY>=INF)return;
const zk Qk=qj-zl-q2[0].zY;
qC qc;
qc.reserve(n);
for(int i=0;i!=end;){
int e=q2[i].begin;
while (qe[e].qK) ++e;
qc.push_back(qe[e].u);
i=qe[e].to;
}
QM(qc,qj-Qk);
if(Qk<0)return;
vector<zk> QG(q2.size(),INF);
QG[0]=0;
int z4=0;
for(int i=0;i<end;++i){
auto& qE=q2[i];
int begin=qE.begin;
qE.begin=z4;
if(QG[i]<=Qk) for(int j=begin;j<qE.end;++j){
Edge x=qe[j];
zk qs=QG[i]+x.qK;
if(qs>Qk)continue;
QG[x.to]=min(QG[x.to],qs);
qe[z4++]=x;
}
qE.end=z4;
}
qe.resize(z4);
double lambda=marginal,lo=1,hi=0;
double lowGain=0,highGain=0;
zk lowCost=-1,highCost=-1;
double qm=max(1,Q+qa.qe.qp);
auto qW=[&](int u,int v){
if(qG) swap(u,v);
return zs[u][v].qp/qm-rho*zs[u][v].zy;
};
double lambdaUsed=1;
for(int pass=0;pass<17&&qx()<qb;++pass){
for(int i=end-1;i>=0;--i){
if((i&4095)==0&&qx()>=qb)return;
const auto& qE=q2[i];
for(int j=qE.begin;j<qE.end;++j){
Edge& x=qe[j];
const auto& dest=q2[x.to];
double qk=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
qk=max(qk,qe[p].value+qW(x.u,qe[p].u));
x.value=qk-lambda*zr*x.qK;
}
}
lambdaUsed=lambda;
int prevJob=n;
zk zR=0;
double qp=0;
for(int i=0;i!=end;){
const Node& qE=q2[i];
int Qm=qE.begin;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+qW(prevJob,qe[p].u);
if(d>qk){qk=d;Qm=p;}
}
const auto& x=qe[Qm];
zR+=x.qK;
qp+=qW(prevJob,x.u);
prevJob=x.u;
i=x.to;
}
zk left=Qk;
qc.clear();
int za=n;
for(int i=0;i!=end;){
const Node& qE=q2[i];
int Qm=-1;
double qk=-1e80;
for(int p=qE.begin;p<qE.end;++p){
double d=qe[p].value+qW(za,qe[p].u);
if(d>qk&&qe[p].qK<=left){
qk=d;
Qm=p;
}
}
auto& x=qe[Qm];
qc.push_back(x.u);
left-=x.qK;
za=x.u;
i=x.to;
}
QM(qc,qj-left);
if(full){
double bound=log(qm)-1.+Q/qm+qp
+zr*(double(Qk)-qj-lambda*zR+(lambda-1)*Qk);
upperLog=min(upperLog,bound);
if(settled())return;
if(zR<=Qk&&(lambda==1||zR==Qk) &&
qm!=max(1,Q+qa.qe.qp)&&pass<4){
qm=max(1,Q+qa.qe.qp);
lambda=lo=1;hi=0;
lowCost=highCost=-1;
continue;
}
}
if(zR>Qk){
lo=lambda; lowGain=qp; lowCost=zR;
} else{
hi=lambda; highGain=qp; highCost=zR;
if(lambda==1||zR==Qk)break;
}
if(!hi) lambda=lo*8;
else if(lowCost<0) lambda=max(1.,hi/4);
else{
lambda=(lowGain-highGain)*qj/(lowCost-highCost);
if(hi<=lo*1.000001||lambda<=lo*(1.+1e-9)||lambda>=hi*(1.-1e-9))break;
}
}
lambda=marginal=lambdaUsed;
if(lambda<=1||qx()>=qb||Qk==0||qm<=1)return;
const double q3=log(qm)-1.+Q/qm-(qj-Qk)*zr;
double zH=qa.zc()-q3;
struct Label{ double qW; zk money; int qd; };
vector<int> first(qe.size(),-1);
vector<Label> labels;
labels.reserve(65536);
qc.clear();
int calls=0;
bool stop=false;
auto explore=[&](auto&& go,int qE,int qT,zk cash,double qH)->void{
if((++calls&2047)==0&&(qx()>=qb||calls>=350000)){
stop=true;
return;
}
if(qE==end){
if(qH>zH+1e-12){
QM(qc);
zH=qa.zc()-q3;
}
return;
}
pair<double,int> z9[64];
int count=0;
for(int p=q2[qE].begin;p<q2[qE].end;++p){
const Edge& x=qe[p];
if(x.qK>cash)continue;
double value=qW(qT,x.u)+x.value;
if(qH+value+(lambda-1)*cash*zr<=zH+1e-12)continue;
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
zk rest=cash-x.qK;
double zI=qH+qW(qT,x.u)-x.qK*zr;
bool dominated=false;
int *link=&first[p],Qi=0;
while (*link>=0&&Qi++<32){
Label& z=labels[*link];
if(z.money>=rest&&z.qW>=zI){dominated=true;break;}
if(z.money<=rest&&z.qW<=zI) *link=z.qd;
else link=&z.qd;
}
if(dominated)continue;
labels.push_back({zI,rest,first[p]});
first[p]=int(labels.size())-1;
qc.push_back(x.u);
go(go,x.to,x.u,rest,zI);
qc.pop_back();
}
};
explore(explore,0,n,Qk,0.);
}
void QB(double qb){
using Set=bitset<qq>;
if(qh&&n>16)return;
int peak=0;
for(int k=0;k<n;++k){
int qz=0;
for(int u=0;u<n;++u) qz+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,qz);
}
if(peak>32&&n>20){
qC qu=cover();
if(count(qu.begin(),qu.end(),-1)>4)return;
}
struct Prefix{ Set z4; uint64_t key; };
uint64_t hashes[qq];
uint64_t zz=913187;
for(int u=0;u<n;++u){
zz^=zz<<13;zz^=zz>>7;zz^=zz<<17;
hashes[u]=zz;
}
vector<Prefix> qS(1),zT;
vector<Node> q2(1,{0,INF,0,0});
vector<Edge> qe;
vector<int> table(65536,-1),qy(65536,-1);
int zg=0;
for(int k=0;k<n;++k){
qC qN;
int Qa=0;
for(int u=0;u<n;++u) if(Lo[u]<=k&&Hi[u]>=k){
qN.push_back(u);
if(Hi[u]==k) ++Qa;
}
sort(qN.begin(),qN.end(),[](int a,int b){return Hi[a]<Hi[b];});
zT.clear();
int QT=q2.size();
for(const auto& p:qS){
if((zg&255)==0&&(qx()>qb||qe.size()>680000||q2.size()>240000))return;
q2[zg].begin=int(qe.size());
int forced=-1;
for(int j=0;j<Qa;++j) if(!p.z4[qN[j]]){
if(forced>=0){ forced=-2;break; }
forced=qN[j];
}
int branches=0;
if(forced!=-2) for(int u:qN){
if(forced>=0&&Hi[u]>k)break;
if(p.z4[u]||(qV[u]&~p.z4).any())continue;
if(++branches>30)return;
Set add=p.z4;
add.set(u);
uint64_t key=p.key^hashes[u];
int h=key&65535;
while (qy[h]==k&&zT[table[h]].z4!=add) h=(h+1)&65535;
if(qy[h]!=k){
if(zT.size()>=25000)return;
qy[h]=k;
table[h]=int(zT.size());
zT.push_back({add,key});
q2.push_back({q2[zg].zF+zu[u].zF,INF,0,0});
}
qe.push_back({u,QT+table[h],q2[zg].zF*zu[u].zO,0});
}
q2[zg].end=int(qe.size());
++zg;
}
if(zT.empty())return;
qS.swap(zT);
}
if(qx()<qb&&qS.size()==1) zj(q2,qe,qb,false,true);
}
struct zQ{
int Q1,Q6,QL,end;
};
struct zM{
qC qI;
int zP[qq];
zA zi[qq];
Sol value;
double qw=0;
zk Qk;
explicit zM(qC zD):qI(move(zD)),value(eval(qI)),Qk(qj){
rebuild(0,n);
}
void rebuild(int l,int r){
for(int k=l;k<r;++k){
int u=qI[k];
zP[u]=k;
zi[k+1]=zi[k]+zu[u];
}
}
int at(int i) const{ return i>=0&&i<n?qI[i]:n; }
bool Q9(zQ m) const{
if(qh)return true;
auto [a,b,c,d]=m;
for(int i=a;i<b;++i){
int u=qI[i];
if(i+d-b>Hi[u])return false;
for(int v:z2[u]) if(zP[v]>=b&&zP[v]<d)return false;
}
for(int i=c;i<d;++i){
int u=qI[i];
if(i-(c-a)<Lo[u])return false;
for(int v:pre[u]) if(zP[v]>=b&&zP[v]<c)return false;
}
int QQ=(d-c)-(b-a);
if(QQ>0){
for(int k=b;k<c;++k) if(k+QQ>Hi[qI[k]])return false;
} else if(QQ<0){
for(int k=b;k<c;++k) if(k+QQ<Lo[qI[k]])return false;
}
return true;
}
double test(zQ m,double qn,Sol& q0,bool QJ=false) const{
auto [a,b,c,d]=m;
if(a<0||d>n||a>=b||b>c||c>=d)return qn;
if(!qh&&(a+d-b>Hi[qI[a]]||a<Lo[qI[c]]))return qn;
zk Qf=0;
if(!zq){
zA left=zi[b]-zi[a],middle=zi[c]-zi[b],right=zi[d]-zi[c];
Qf=zN(left,middle+right)+zN(middle,right);
}
zk qi=value.qi+Qf;
if(qi>Qk)return qn;
int Qz=at(a-1),tail=at(d),x=qI[a],y=qI[b-1],u=qI[c],v=qI[d-1];
Link zC=zs[Qz][u]+zs[y][tail]-zs[Qz][x]-zs[v][tail];
if(b==c) zC=zC+zs[v][x]-zs[y][u];
else{
int f=qI[b],l=qI[c-1];
zC=zC+zs[v][f]+zs[l][x]-zs[y][f]-zs[l][u];
}
double charge=Qf*zr+rho*zC.zy;
if(qi>qj||value.qi>qj)
charge+=qw*zr*(max(0LL,qi-qj)-max(0LL,value.qi-qj));
int zg=Q+value.qe.qp;
double gainChange=0;
if(zC.qp){
if(zg>0&&zg+zC.qp>0){
double r=double(zC.qp)/zg;
if(r-charge<=qn)return qn;
gainChange=log1p(r);
} else gainChange=zC.qp>0?250.:-250.;
}
double deltaScore=gainChange-charge;
if(deltaScore<=qn||(!QJ&&!Q9(m)))return qn;
q0={qi,value.qe+zC};
return deltaScore;
}
void apply(zQ m,Sol q0){
auto [a,b,c,d]=m;
auto begin=qI.begin();
if(b==c) rotate(begin+a,begin+b,begin+d);
else if(b-a==d-c) swap_ranges(begin+a,begin+b,begin+c);
else{
rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}
rebuild(a,d);
value=q0;
if(value.beats(qa)||value.qi<z5.qi) qR(qI);
}
void zZ(double qb,int sweeps){
Qk=max(qj,value.qi);
qw=value.qi>qj?1e9:0;
qC anchors(n);
iota(anchors.begin(),anchors.end(),0);
const int lengths[]={1,2,3,1,4,6,8,2};
for(int pass=0;pass<sweeps&&qx()<qb;++pass){
int len=lengths[pass%8];
for(int k=n-1;k>0;--k) swap(anchors[k],anchors[zv(k+1)]);
for(int i:anchors){
int end=i+len;
if(end>n)continue;
if((i&15)==0&&qx()>=qb)return;
double qn=1e-13;
Sol q0;
zQ qk{};
auto consider=[&](zQ m){
Sol zI;
double d=test(m,qn,zI);
if(d>qn){
qn=d;
qk=m;
q0=zI;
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
apply(qk,q0);
Qk=max(qj,value.qi);
}
}
}
}
};
vector<int> outE[qq],inE[qq];
void QR(){
int z3=0;for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
pr=z3>=70*n&&n>50&&qx()<1.14;
if(pr&&!zq&&qj>=z5.qi&&qj-z5.qi<=qj/82)
QX=clamp(.047*qj/(qj-z5.qi+.001*qj),1.,32.);
double qm=max(1.,Q+88000.*(n-1));
if(qa.qi<=qj)qm=max(qm*.8,double(Q+qa.qe.qp));
qC s=topo;
sort(s.begin(),s.end(),[](int i,int j){return zN(zu[i],zu[j])>0;});
int loc[qq];
zA cum[qq];
for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zu[s[i]];}
static float ql[qq][qq];
for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*zs[i][j].zy-zs[i][j].qp/qm;
if(!zq){
zA p=zu[i]+zu[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);
int l=a+1,h=b;
while(l<h){
int k=(l+h)/2;
if(zN(zu[s[k]],p)>0) l=k+1;
else h=k;
}
zk d=zN(zu[s[a]],cum[l]-cum[a+1])+zN(cum[b]-cum[l],zu[s[b]]);
if(loc[i]>loc[j])d+=zN(zu[j],zu[i]);
z+=d*zr*.95*QX;
}
ql[i][j]=z;
}
if(pr){
QA([&](int i,int j){
return qV[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qV[j]).any()?0.:-double(ql[i][j]);},zq?.34:.64,15,qx()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)ql[i][j]+=.82*(qM[0][i]+qM[1][j]);
}
for(int u=0;u<n;++u) for(bool backward:{false,true}){
vector<pair<double,int>> ranks;
for(int v=0;v<n;++v) if(u!=v){
int i=backward?v:u,j=backward?u:v;
if(qV[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(succs[i]&qV[j]).any())continue;
ranks.emplace_back(ql[i][j],v);
}
int count=min(18,int(ranks.size()));
partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
auto& list=backward?inE[u]:outE[u];
list.clear();
for(int k=0;k<count;k++)list.push_back(ranks[k].second);
}
}
zQ propose(const zM& qc){
int i=zv(n),j=0;
unsigned kind=zv(16);
if(kind<8){
int u=qc.qI[i];
bool rev=kind&1;
const auto& wanted=rev?inE[u]:outE[u];
if(wanted.empty())return{};
int z7=min(zv(wanted.size()),zv(wanted.size()));
j=qc.zP[wanted[z7]];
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
int qB=min(n,kind<11?13:49);
j=i+zv(2*qB+1)-qB;
if(j<0||j>=n)return{};
}
if(i==j)return{};
if(i>j) swap(i,j);
int z3=j+1-i;
if(kind==8||kind==11||kind==13)return{i,i+1,j,j+1};
if(kind==9||kind==12||kind==14){
int left=1+zv(min(z3/2,8));
int right=zv(2)?left:1+zv(min(z3-left,8));
return{i,i+left,j+1-right,j+1};
}
int len=1+zv(min(z3-1,12));
int k=zv(2)?i+len:j+1-len;
return{i,k,k,j+1};
}
void QV(zM& r,double temp){
int i=zv(n);
int len=1;
if(zv(3)) len+=zv(min(n-i,zv(3)?4:14));
int e=i+len;
const qC& qI=r.qI;
int lo=0,hi=n-len;
for(int j=i;j<e;++j){
int u=qI[j];
lo=max(lo,Lo[u]-(j-i));
hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u]) if(r.zP[p]<i) lo=max(lo,r.zP[p]+1);
for(int s:z2[u]) if(r.zP[s]>=e) hi=min(hi,r.zP[s]-len);
}
if(lo==i&&hi==i)return;
const int x=qI[i],y=qI[e-1];
const double slope=1./max(1,Q+r.value.qe.qp);
auto zS=[&](int a,int b){
return zs[a][b].qp*slope-zs[a][b].zy*rho;
};
auto insert=[&](int a,int b){
return zS(a,x)+zS(y,b)-zS(a,b);
};
zA load=r.zi[e]-r.zi[i];
double zb[qq];
zk spare=r.Qk-r.value.qi;
zb[i]=insert(r.at(i-1),r.at(e));
double qk=zb[i];
for(int j=i-1;j>=lo;--j){
int u=qI[j];
if(Hi[u]<j+len){lo=j+1;break;}
zk qs=zN(r.zi[i]-r.zi[j],load);
zb[j]=qs<=spare?insert(r.at(j-1),u)-qs*zr:-1e80;
qk=max(qk,zb[j]);
}
for(int j=i+1;j<=hi;++j){
int u=qI[j+len-1];
if(Lo[u]>j-1){hi=j-1;break;}
zk qs=zN(load,r.zi[j+len]-r.zi[e]);
zb[j]=qs<=spare?insert(u,r.at(j+len))-qs*zr:-1e80;
qk=max(qk,zb[j]);
}
if(lo==hi)return;
double sum=0;
for(int j=lo;j<=hi;++j){
if(zb[j]+9*temp>qk) sum+=exp((zb[j]-qk)/temp);
zb[j]=sum;
}
int j=lower_bound(zb+lo,zb+hi+1,z8()*sum)-zb;
if(j==i||j>hi)return;
zQ m=j<i?zQ{j,i,i,e}:zQ{i,e,e,j+len};
Sol q0;
if(r.test(m,-1e50,q0,true)>-1e50) r.apply(m,q0);
}
void zG(qC a,qC b,bool qg,double qb){
if(a==b||qx()>=qb)return;
if(qg){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}
int ia[qq],ib[qq];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}
struct Pair{ int x,y; };
vector<Pair> qS(1,{0,0}),qd;
vector<Node> q2;
vector<Edge> qe;
q2.reserve(12*n);
qe.reserve(20*n);
q2.push_back({0,INF,0,0});
int index[qq]={},at=0;
for(int k=0;k<n;++k){
if((k&15)==0&&qx()>=qb)return;
int q3=q2.size();
qd.clear();
for(auto Q8:qS){
int x=Q8.x,y=Q8.y;
q2[at].begin=int(qe.size());
auto extend=[&](int u){
int zP=qg?n-1-k:k;
if(zP<Lo[u]||zP>Hi[u])return;
int i=x,j=y;
while (i<n&&(a[i]==u||ib[a[i]]<y)) ++i;
while (j<n&&(b[j]==u||ia[b[j]]<x)) ++j;
zA q6=zu[u];
if(qg) swap(q6.zF,q6.zO);
if(index[i]<q3){
index[i]=int(q2.size());
q2.push_back({q2[at].zF+q6.zF,INF,0,0});
qd.push_back({i,j});
}
qe.push_back({u,index[i],q2[at].zF*q6.zO,0});
};
extend(a[x]);
if(a[x]!=b[y]) extend(b[y]);
q2[at++].end=int(qe.size());
}
if(qd.empty())return;
qS.swap(qd);
}
zj(q2,qe,qb,qg);
}
void bridge(zM& r,double temp){
int k=zv(n),u=r.qI[k];
bool qg=zv(2);
const auto& adj=qg?inE[u]:outE[u];
if(adj.empty())return;
int v=adj[min(zv(adj.size()),zv(adj.size()))],j=r.zP[v];
if(qg) swap(k,j);
if(j==k+1)return;
zQ qk{};
Sol pick;
double zJ=temp*log(z8());
auto qO=[&](zQ m){
Sol val;
double d=r.test(m,zJ,val);
if(d>zJ){zJ=d;qk=m;pick=val;}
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
void Zc(zM& qX,double qb,int qo){
double begin=qx();
if(qb<=begin)return;
bool qZ=!zq&&z5.qi>=qj-qj/200;
double heat=(qo%3==0?.15:qo%3==1?.075:.24)/n;
if(zq&&qh) heat*=.48;
if(!zq&&qh&&!qo) heat=.094/n;
if(!qZ&&!zq&&qo) heat=(qo%3==1?.054:qo%3==2?.082:.117)/n;
double nextJoin=.15;
qC checkpoint=qX.qI;
qX.Qk=qZ&&qo%3!=0?qj+qj/500:qj;
for(;;){
double t=(qx()-begin)/(qb-begin);
if(t>=1.)break;
double temp=heat*exp((qZ||zq?-4.35:qo?-1.55:-2.15)*t);
if(t>nextJoin&&!qh&&!qZ){
qC qa=ans;
zG(qa,qX.qI,qo&1,min(qb,qx()+.006));
zG(checkpoint,qX.qI,!(qo&1),min(qb,qx()+.006));
checkpoint=qX.qI;
nextJoin+=.16;
}
qX.qw=5+200*t*t*t;
if(t>.83&&qX.value.qi>qj) qX=zM(ans);
if(t>.83) qX.Qk=qj;
if(!qZ&&!zq){
for(int k=0;k<100;++k) bridge(qX,temp*.87);
int moves=qh?10:52;
for(int k=0;k<moves;++k) QV(qX,temp*.92);
}
for(int q6=0,zE=qZ||zq?1024:448;q6<zE;++q6){
zQ move=propose(qX);
if(!move.end)continue;
Sol q0;
double zx=temp*log(z8());
if(qX.test(move,zx,q0)>zx) qX.apply(move,q0);
}
}
}
qC Qp(qC ref,int qB,int qz,bool qG,double zO,
double bias,double qb,bool zU=false){
using zL=uint64_t;
if(qx()>=qb||int(ref.size())!=n)return{};
if(qG) reverse(ref.begin(),ref.end());
int loc[qq],rel[qq],Qa[qq];
for(int i=0;i<n;++i){
int u=ref[i];
loc[u]=i;
rel[u]=max(i-qB,qG?n-1-Hi[u]:Lo[u]);
Qa[u]=min(i+qB,qG?n-1-Lo[u]:Hi[u]);
}
double qm=max(1,Q+qa.qe.qp);
auto worth=[&](int u,int v){
const Link& e=qG?zs[v][u]:zs[u][v];
return n*(e.qp/qm-rho*e.zy);
};
double row[qq]={},col[qq]={};
for(int q6=0;q6<4&&bias>0;++q6){
for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;
int left=a==n?0:max(0,loc[a]-2*qB-1);
int right=a==n?n:min(n,loc[a]+2*qB+2);
for(int j=left;j<=right;++j){
int b=j==right?n:ref[j];
if(a==b)continue;
int u=(q6&1)?b:a,v=(q6&1)?a:b;
if(u==n){ if(rel[v])continue; }
else if(v==n){ if(Qa[u]<n-1)continue; }
else if(rel[u]+1>Qa[v]||Qa[u]+1<rel[v] ||
(qG?qV[v][u]:qV[u][v]))continue;
double z=worth(u,v)-((q6&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}
else if(z>second) second=z;
}
if(first>-1e9) (q6&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}
vector<double> q5((n+1)*(n+1));
for(int u=0;u<=n;++u) for(int v=0;v<=n;++v)
q5[u*(n+1)+v]=worth(u,v)-(zO<2?.55:1.)*bias*(row[u]+col[v]);
struct Zf{int u,zf;};
struct End{double qH;int u,zf;double credit;};
struct Group{zL qA;End qk,qt;};
vector<Zf> history;
history.reserve(2*qz*n);
vector<Group> qF,qd;
const End empty{-1e80,n,-1};
qF.push_back({(zL(1)<<qB)-1,{0,n,-1},empty});
int size=1;
while (size<qz*(4*qB+8)) size*=2;
vector<int> Q0(size,-1),qy(size,-1);
vector<zL> keys(size);
qd.reserve(qz*(qB+2));
vector<Node> q2;
vector<Edge> qe;
struct Proposal{int from,u,zd;};
vector<Proposal> list;
vector<int> zW;
int Qd=0;
if(zU){
q2.reserve(n*qz+1);
q2.push_back({0,INF,0,0});
qe.reserve(min(650000,n*qz*4));
list.reserve(qz*(qB+2));
zW.resize(qz*(qB+2)+1);
}
const double Q7=(qG?-1.:1.)*n*zO*zr;static int idx[qq][qq];
static double qW[qq][qq],ze[qq][qq];
qC qJ[qq];
vector<float> F[qq],G[qq];double alpha[qq]={};
bool refine=zO<2&&bias>.05&&qx()+.073<qb;
if(refine){
double T=.052;
zA cum[qq];
for(int i=0;i<n;i++)cum[i+1]=cum[i]+zu[ref[i]];
for(int j=0;j<=n;j++)fill(idx[j],idx[j]+n+1,-1);
qJ[0]={n};idx[0][n]=0;
for(int j=0;j<n;j++)for(int k=rel[j];k<=Qa[j];k++){
idx[k+1][j]=qJ[k+1].size();qJ[k+1].push_back(j);
double d=.48*Q7*zN(zu[j],cum[k]-cum[loc[j]]);
ze[k+1][j]=exp(clamp(-d/T,-15.,15.));
}
for(int i=0;i<=n;i++)for(int j=0;j<n;j++){
bool ok=i==n||(i!=j&&!(qG?qV[j][i]:qV[i][j]));
qW[i][j]=ok?exp(clamp(worth(i,j)/T,-20.,20.)):0.;
}
for(int k=1;k<=n;k++){
int z=qJ[k-1].size()*qJ[k].size();
F[k].resize(z);G[k].resize(z);
}
for(int it=0;it<6;it++){
double occ[qq]={},q1[qq];
for(int x=0;x<n;x++)q1[x]=exp(clamp(alpha[x]/T,-18.,18.));
double a[qq]={};a[n]=1;
for(int k=1;k<=n;k++){
double b[qq]={},den=0;int t=0;
for(int i:qJ[k-1])for(int j:qJ[k]){
double q=a[i];
if(k>1&&idx[k-2][j]>=0)q-=F[k-1][idx[k-2][j]*qJ[k-1].size()+idx[k-1][i]];
double z=max(0.,q)*qW[i][j]*ze[k][j]*q1[j];
b[j]+=z;den+=z;F[k][t++]=z;
}
double inv=1./max(1e-90,den);
for(int i:qJ[k])a[i]=b[i]*inv;
for(auto& v:F[k])v*=inv;
}
for(int k=n;k>=1;k--){
double b[qq]={},den=0,avg=0;int t=0;
if(k<n)for(int i:qJ[k])for(int j:qJ[k+1]){
b[i]+=G[k+1][t++]*qW[i][j]*q1[j]*ze[k+1][j];
}
t=0;
for(int i:qJ[k-1])for(int j:qJ[k]){
double q=k==n?1.:b[j];
if(k<n&&idx[k+1][i]>=0)
q-=G[k+1][idx[k][j]*qJ[k+1].size()+idx[k+1][i]]*qW[j][i]*q1[i]*ze[k+1][i];
q=max(0.,q);G[k][t]=q;den+=q;avg+=F[k][t++]*q;
}
t=0;double inv=1./max(1.e-90,den);
for(int i:qJ[k-1])for(int j:qJ[k]){
occ[j]+=F[k][t]*G[k][t]/max(1.e-90,avg);G[k][t++]*=inv;
}
if(k<n)for(auto &v:G[k+1])v=T*log(clamp(double(v)*G[k+1].size(),.001,1000.));
}
for(auto &v:G[1])v=T*log(clamp(double(v)*G[1].size(),.001,1000.));
if(it==5||qx()+.028>=qb)break;
for(int j=0;j<n;j++)alpha[j]=clamp(alpha[j]-.54*T*log(max(.00001,occ[j])),-.5,.5);
}
}
for(int k=0;k<n;++k){
if((k&3)==0&&qx()>=qb)return{};
int left=k-qB,right=min(n-1,k+qB);
zL need[64]={},zo[64]={},released=0;
zL full=(zL(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){
int u=ref[j],p=j-left;
if(rel[u]<=k) released|=zL(1)<<p;
zo[max(0,Qa[u]-k)]|=zL(1)<<p;
for(int a:(qG?z2[u]:pre[u]))
if(loc[a]>=left) need[p]|=zL(1)<<(loc[a]-left);
}
for(int d=1;d<=qB;++d) zo[d]|=zo[d-1];
qd.clear();
list.clear();
for(const Group& g:qF){
zL z1=full&~g.qA;
zL qv=z1&released;
if(!(g.qA&1)) qv&=1;
for(int d=0;d<qB&&qv;++d){
zL Ql=z1&zo[d];
if(__builtin_popcountll(Ql)>=d+1){qv&=Ql;break;}
}
if(!qv)continue;
const double* a=&q5[g.qk.u*(n+1)];
const double* b=&q5[g.qt.u*(n+1)];
zA crossed;
while (qv){
int p=__builtin_ctzll(z1);
int u=ref[left+p];
zL bit=zL(1)<<p;
z1^=bit;
if(qv&bit){
qv^=bit;
if(!(need[p]&~g.qA)){
double s=g.qk.qH+a[u],t=g.qt.qH+b[u],cs=0,ct=0;
if(refine){
auto val=[&](int i){return .48*G[k+1][idx[k][i]*qJ[k+1].size()+idx[k+1][u]];};
cs=val(g.qk.u);
s+=.48*alpha[u]+cs-g.qk.credit;
if(g.qt.qH>-1e70){
ct=val(g.qt.u);
t+=.48*alpha[u]+ct-g.qt.credit;
}
}
double value=max(s,t)-Q7*zN(crossed,zu[u]);
if(k==n-1) value+=q5[u*(n+1)+n];
End end{value,u,s>=t?g.qk.zf:g.qt.zf,s>=t?cs:ct};
zL zd=(g.qA|bit)>>1;
int h=int((zd*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&qd[Q0[h]].qA!=zd) h=(h+1)&(size-1);
if(qy[h]!=k){
qy[h]=k;
keys[h]=zd;
Q0[h]=int(qd.size());
qd.push_back({zd,end,empty});
} else{
auto& e=qd[Q0[h]];
if(end.qH>e.qk.qH){e.qt=e.qk;e.qk=end;}
else if(end.qH>e.qt.qH) e.qt=end;
}
if(zU) list.push_back({Qd+int(&g-qF.data()),u,Q0[h]});
}
}
crossed=crossed+zu[u];
}
}
if(qd.empty())return{};
if(int(qd.size())>qz){
nth_element(qd.begin(),qd.begin()+qz,qd.end(),
[](const Group& a,const Group& b){return a.qk.qH>b.qk.qH;});
if(zU){
zL Qe=(zL(1)<<qB)-1;
for(int i=qz;i<int(qd.size());++i) if(qd[i].qA==Qe){
swap(qd[i],qd[qz-1]);
break;
}
}
qd.resize(qz);
}
if(zU){
int q3=q2.size();
q2.resize(q3+qd.size(),{0,INF,0,0});
fill(zW.begin(),zW.end(),-1);
for(int i=0;i<int(qd.size());++i){
zL key=qd[i].qA;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while (qy[h]==k&&keys[h]!=key) h=(h+1)&(size-1);
if(qy[h]!=k)return{};
zW[Q0[h]]=q3+i;
}
int it=0;
for(int j=Qd;j<q3;++j){
Node& qE=q2[j];
qE.begin=qe.size();
for(;it<int(list.size())&&list[it].from==j;++it){
const auto& x=list[it];
int to=zW[x.zd];
if(to<0)continue;
int u=x.u;
zA q6=zu[u];
if(qG) swap(q6.zF,q6.zO);
q2[to].zF=qE.zF+q6.zF;
qe.push_back({u,to,qE.zF*q6.zO,0});
}
qE.end=qe.size();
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
if(g.qt.qH>-1e75) save(g.qt);
}
qF.swap(qd);
}
qC qc;
for(int i=qF[0].qk.zf;i>=0;i=history[i].zf) qc.push_back(history[i].u);
if(!qG) reverse(qc.begin(),qc.end());
qR(qc);
if(zU&&qx()<qb) zj(q2,qe,qb,qG);
return qc;
}
void bandSearch(qC zg,int w,double qb){
if(qx()>=qb||zg.empty())return;
vector<Node> q2;
vector<Edge> qe;
q2.reserve(65536);
qe.reserve(230000);
q2.push_back({0,INF,0,0});
vector<int> masks(1,(1<<w)-1),qd;
vector<int> lookup(1<<(2*w),-1);
int where[qq],qL[qq];
for(int k=0;k<n;++k) where[zg[k]]=k;
int startLayer=0;
for(int k=0;k<n;++k){
if((k&7)==0&&qx()>=qb)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){
int u=zg[j];
int qA=0;
for(int p:pre[u]) if(where[p]>=left) qA|=1<<(where[p]-left);
qL[j-left]=qA;
}
int nextLayer=q2.size();
qd.clear();
unsigned qv=0;
for(int i=max(0,left);i<=right;++i){
int u=zg[i];
if(Lo[u]<=k&&k<=Hi[u]) qv|=1u<<(i-left);
}
for(int qA:masks){
int id=startLayer++;
q2[id].begin=qe.size();
zk zF=q2[id].zF;
unsigned q4=(qA&1)?qv&~qA:qv&1;
for(;q4;q4&=q4-1){
int j=__builtin_ctz(q4);
if(qL[j]&~qA)continue;
int u=zg[left+j],zd=(qA|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(zd)>>w)>(w==7?2:1))continue;
if(lookup[zd]<nextLayer){
lookup[zd]=q2.size();
q2.push_back({zF+zu[u].zF,INF,0,0});
qd.push_back(zd);
}
qe.push_back({u,lookup[zd],zF*zu[u].zO,0});
}
q2[id].end=qe.size();
}
masks.swap(qd);
if(qe.size()>800000||masks.empty())return;
}
zj(q2,qe,qb);
}
void remix(const qC& qc,double qb,int Qu){
qC zh[2];
int run=1+zv(6),QS=0;
for(int u:qc){
if(!zv(run)) QS^=1;
zh[QS].push_back(u);
}
Qq(zh[0],zh[1],qb,Qu);
}
void rescue(double qb){
for(int k=0;k<90&&qx()<qb&&qa.qi>qj;++k){
bool back=k%2,unique;
auto& q2=back?pre:z2;
for(int u:topo){
auto& qe=q2[u];
for(int i=int(qe.size())-1;i>0;--i) swap(qe[i],qe[zv(i+1)]);
}
qC qc=contract(cover(back),back,unique);
qR(qc);
if(qa.qi>qj) qR(qY(qc,back,0));
}
for(int it=0;qa.qi>qj&&qx()<qb;++it){
if(!q8.empty()){
zM work(q8);
work.zZ(min(qb,qx()+.08),12);
if(qa.qi>qj) bandSearch(q8,4,qb);
if(qa.qi>qj&&qx()<qb)
Qp(q8,14+it%3*5,160,it%2,1e11,0.,min(qb,qx()+.25),true);
if(qa.qi<=qj)return;
for(int t=0;t<4&&qx()<qb;++t) remix(q8,qb,0);
}
if(qa.qi<=qj)return;
qC qu(n,-1);
bool back=it%2,unique;
for(int u:topo){
auto& q4=back?z2[u]:pre[u];
if(!q4.empty()) qu[u]=q4[zv(q4.size())];
}
qC qc=contract(qu,back,unique);
qR(qc);
for(int dir=0;dir<2;++dir){
qC q0=qY(qc,dir,0);
qR(q0);
if(qa.qi<=qj)return;
if(!q0.empty()&&qx()<qb){
zM repair(q0);
repair.zZ(min(qb,qx()+.04),8);
}
}
}
}
qC bundles(const qC& Qe,double jitter,bool inverse){
struct Block{
qC qc;
int rel,Qa;
double center;
bitset<qq> in,qT,qd;
};
vector<Block> q9(n);
int zV[qq],Qr[qq];
for(int k=0;k<n;++k){
int u=Qe[k];
zV[u]=u;
Qr[u]=k;
auto& b=q9[u];
b.qc={u};
b.rel=Lo[u];b.Qa=Hi[u];
b.qT=qV[u]; b.qd=succs[u];b.in.set(u);
b.center=k;
}
auto Qs=[&](int u,int v){
return n*(zs[u][v].qp/max(1.,Q+88000.*(n-1))-zs[u][v].zy*rho);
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
double zC=qH-.5*(row+col);
double q1=zC+.27*qH+jitter*(z8()-.5);
q1-=.12*abs(Qr[u]-Qr[v])/n;
if(q1>.034) bids.emplace_back(-q1,u,v);
}
}
sort(bids.begin(),bids.end());
for(auto [bid,u,v]:bids){
int a=zV[u],b=zV[v];
if(a==b)continue;
auto& x=q9[a];auto& y=q9[b];
int len=x.qc.size(),sz=len+y.qc.size();
if(sz>30||x.qc.back()!=u||y.qc.front()!=v||(x.qT&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.qT|y.qT)&~all;
auto z2=(x.qd|y.qd)&~all;
if((pre&z2).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.Qa,y.Qa-len,n-sz-int(z2.count())});
if(lo>hi)continue;
for(int z:y.qc) zV[z]=a;
x.qc.insert(x.qc.end(),y.qc.begin(),y.qc.end());
x.rel=lo;x.Qa=hi;x.in=all;x.qT=pre;x.qd=z2;
x.center+=y.center;
y.qc.clear();
}
vector<pair<double,int>> sorted;
for(int a=0;a<n;++a){
auto& b=q9[a];
if(b.qc.empty())continue;
double k=b.center/b.qc.size();
double place=.75*k+.25*(b.rel+b.Qa+b.qc.size()-1)*.5;
sorted.emplace_back(place,a);
}
sort(sorted.begin(),sorted.end());
qC hint;
for(auto [t,a]:sorted){
auto& qc=q9[a].qc;
hint.insert(hint.end(),qc.begin(),qc.end());
}
return qY(hint,inverse,0);
}
void Zg(double stop,double heat){
if(n<6||qx()>=stop)return;
double begin=qx();
int tries=0;
static int ban[qq][qq];
static int qy=0;
double denom=1./max(1,Q+qa.qe.qp);
double out[qq]={},in[qq]={};
auto w=[&](int u,int v){
Link z=zs[u][v];return z.qp*denom-z.zy*rho;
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
int z3=0; for(int i=0;i<n;i++)z3+=Hi[i]-Lo[i];
bool narrow=z3<n*100;
double qm=heat/n;
int Qi[qq]={},Ze=0;
qC qF=ans;
double qT=qa.zc();
static float qs[qq][qq];
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)qs[i][j]=w(i,j);
static float qr[qq][qq];
vector<pair<int,int>> touched;
auto zE=[&](const qC& a){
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
int zX=0,q7=6;
zM QE(ans);
double QC=0;
while(qx()<stop){
double rent=0;
if(QX>1){
qT=QE.value.zc()-QC;
rent=(QX-1)*zr*clamp(6.2*(stop-qx())/(stop-begin)-.54,0.,1.);
}
zM r=QE;
double z0=QC,Qb=0;
qC branch;
double ze=-1e90;
double zB=qa.zc();
++tries;++qy;
int op=0;
double ticket=z8()*accumulate(wgt,wgt+4,0.);
while(op<3&&(ticket-=wgt[op])>0)op++;
int Qw=4+zv(q7);
double credit=tries%5==0?.25:tries%5==1?.76:.56;
double floorGap=(tries%3==0?.28:.43)/n;
bool close=zv(2);
double zw=qm*(.3+z8())*(1.25-.82*(qx()-begin)/(stop-begin));
bool focus=tries%6==0;
int cut=zv(n+1);
if(op==0&&cut){
auto& list=outE[r.at(cut-1)];
if(!list.empty())cut=r.zP[list[zv(min(7,int(list.size())))]];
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
r.Qk=qj+qj/800;
r.qw=3;
if(QX>1||(!narrow&&zv(8))){
struct Zb{
zM r;
int Ql;
double qw;
};
struct Pick{
zQ m;Sol v;
int qd,who,u,vv;
double qH,tax;
};
vector<Zb> qS,QD;
qS.reserve(10);QD.reserve(10);
qS.push_back({QE,cut,QC});
double QW=.81+.14*z8();
int Qj=4+zv(4);
static int Qc[qq][qq];
for(int z=0;z<min(Qw,17)&&qx()<stop;z++){
Pick top[10];int num=0;
double qn=qT-.24/n;
for(int j=0;j<int(qS.size());j++){
auto& qE=qS[j];auto& p=qE.r;
int k=qE.Ql;
Qc[p.at(k-1)][p.at(k)]=qy;
double zg=p.value.zc()-qE.qw;
auto enumerate=[&](auto item){
constexpr int mode=decltype(item)::value;
auto push=[&](int a,int b,int d){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(mode!=1)if(a+d-b>Hi[p.qI[a]]||Lo[p.qI[b]]>a)return;
int l=p.at(a-1),x=p.qI[a],m=p.qI[b-1],y=p.qI[b],h=p.qI[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(Qc[u][v]==qy)return;
zk Qf=mode==0?0:zN(p.zi[b]-p.zi[a],p.zi[d]-p.zi[b]);
if(mode&&p.value.qi+Qf>qj)return;
double q=zg+qs[l][y]+qs[m][t]+qs[h][x]-qs[l][x]-qs[m][y]-qs[h][t]-Qf*zr;
double val=q+QW*loss(u,v)-rent*(p.value.qi+Qf-QE.value.qi);
if(val+.3*zw<=qn)return;
val+=.3*zw*z8();
if(val<=qn)return;
int zP=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){zP=r;break;}
if(zP<num&&val<=top[zP].qH)return;
zQ mv{a,b,b,d};Sol tsol;
if(mode!=1&&!p.Q9(mv))return;
tsol={p.value.qi+Qf,p.value.qe+zs[l][y]+zs[m][t]+zs[h][x]-zs[l][x]-zs[m][y]-zs[h][t]};
if(tsol.beats(qa))val=1e10;
double pen=qE.qw+qr[l][y]+qr[m][t]+qr[h][x]-qr[l][x]-qr[m][y]-qr[h][t];
if(zP==num)num=min(num+1,Qj);
while(zP&&top[zP-1].qH<val){top[zP]=top[zP-1];zP--;}
top[zP]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};
if(num==Qj)qn=top[num-1].qH;
};
if constexpr(mode<2){
int a[50],b[50],A=0,B=0;
bitset<qq> F,G;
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
add(p.zP[v],true);
if(A-l>=(z?10:15))break;
}
if(k<n)for(int v:inE[p.qI[k]]){
add(1+p.zP[v],false);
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
int i=p.zP[u];
if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}
if(k<n){
int cnt=z?10:14;
for(int u:inE[p.qI[k]]){
int i=p.zP[u]+1;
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
if(zq)enumerate(integral_constant<int,0>{});
else if(qh)enumerate(integral_constant<int,1>{});
else enumerate(integral_constant<int,2>{});
}
if(!num)break;
QD.clear();
for(int j=0;j<num;j++){
auto& p=top[j];
QD.push_back({qS[p.who].r,p.qd,p.tax});
auto& row=QD.back().r;
row.apply(p.m,p.v);
double qH=p.v.zc()-p.tax-rent*(p.v.qi-QE.value.qi);
if(qH>max(ze,qT-.16/n)){ze=qH;branch=row.qI;Qb=p.tax;}
}
if(qa.zc()>zB+1e-12)break;
qS.swap(QD);
}
}else
for(int t=0;t<Qw&&qx()<stop;t++){
zQ qk{};
Sol q0;
double high=-1e9,zx=-(t?.62:.48)/n;
int qd=-1;
double zf=-1e9,qt=-1e9,third=-1e9;
Sol ins;int send=0;zQ QU{};
double bias=.019/n;
auto qO=[&](zQ m){
auto [a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(ban[l][u]==qy||ban[y][q]==qy)return;
double zC=qs[l][u]+qs[y][q]-qs[l][x]-qs[z][q];
if(b==c)zC+=qs[z][x]-qs[y][u];
else zC+=qs[z][r.qI[b]]+qs[r.qI[c-1]][x]-qs[y][r.qI[b]]-qs[r.qI[c-1]][u];
zA X=r.zi[b]-r.zi[a],Y=r.zi[c]-r.zi[b],Z=r.zi[d]-r.zi[c];
zk dc=zN(X,Y+Z)+zN(Y,Z);
zk qi=r.value.qi+dc;
if(qi>r.Qk)return;
double qp=zC-zr*(dc+3*(max(0LL,qi-qj)-max(0LL,r.value.qi-qj)));
if(qp<=zx)return;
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
double ql=qp+min(floorGap,weak)*credit+zw*z8();
Sol v;
if(ql+bias<high||ql<=third||r.test(m,-1e50,v)<=-1e50)return;
if(ql>zf){
third=qt;qt=zf;zf=ql;QU=m;ins=v;send=carry;
}else if(ql>qt){third=qt;qt=ql;}
else third=ql;
};
const int H=close?2:zv(3)?4:9;
auto scan=[&](int i){
if(i==cut||Qi[i]==Ze)return;
Qi[i]=Ze;zf=qt=third=-1e9;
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
if(zf>-1e8){
double merit=zf+min(bias,.23*(zf-qt+(close?0:zf-third)));
if(merit>high){
high=merit;qk=QU;q0=ins;qd=send;
zx=max(zx,high-bias-floorGap*credit-zw);
}
}
};
++Ze;
int rad=narrow?17:close?7:zv(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=close?9:23;for(int v:outE[r.qI[cut-1]]){scan(r.zP[v]);if(!--cnt)break;}}
if(cut<n){int cnt=close?9:23;for(int v:inE[r.qI[cut]]){scan(r.zP[v]+1);if(!--cnt)break;}}
if(!qk.end)break;
for(int k:{qk.Q1,qk.Q6,qk.QL,qk.end})ban[r.at(k-1)][r.at(k)]=qy;
auto [a,b,c,d]=qk;
auto qw=[&](int k){return qr[r.at(k-1)][r.at(k)];};
z0-=qw(a)+qw(b)+qw(d)+(b==c?0:qw(c));
r.apply(qk,q0);
z0+=qw(a)+qw(a+d-c)+qw(d)+(b==c?0:qw(a+d-b));
if(qa.zc()>zB+1e-12){break;}
if(t>=1&&r.value.qi<=qj&&r.value.zc()-z0>ze&&r.value.zc()-z0>qT-.175/n){
ze=r.value.zc()-z0;Qb=z0;branch=r.qI;
}
if(r.value.zc()<zB-1./n)break;
cut=qd;
}
if(!qh&&tries%87==0)zG(ans,r.qI,zv(2),stop);
bool win=qa.zc()>zB+1e-12;
if(win){zX=0;q7=max(6,q7-2);}
else if(++zX%84==0)q7=min(19,q7+3);
wgt[op]=.98*wgt[op]+.02*(win?12:ze>qT?2:.28);
if(win||zX>=340){
if(zX>=340||touched.size()>30)reset();
zX=0;qF=ans;QE=zM(ans);QC=zE(ans);qT=qa.zc()-QC;
}else if(ze+Qb>zB-.86/n&&ze>qT+drift*log(z8())){
qF=move(branch);qT=ze;QC=Qb;QE=zM(qF);
}
if(zX&&zX%21==0){
for(int z=0;z<1+q7/7;z++){
int k=1;double qk=-1e9;
for(int x=0;x<25;x++){
int j=1+zv(n-1),u=qF[j-1],v=qF[j];
double s=(.04/n+loss(u,v))/(1+30*n*qr[u][v]);
if(s>qk){qk=s;k=j;}
}
bump(k);
}
QC=zE(qF);qT=QE.value.zc()-QC;
}
}
reset();
}
void search(){
if(QI()){Qn=true;return;}
const double hard=zJ-.015;
double qf=min(hard,max(qx()+.75,zJ*.35));
if(!qh) QB(min(hard*.2,qx()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!qh)qf=hard-.02;
if(range>=n*95&&(qh||zq))qf=min(qf,qx()+.61);
if(qa.qi>qj) rescue(hard);
if(qa.qi>qj||qx()>=qf)return;
QR();
if(qh){
qR(matching(max(1.,Q+91000.*(n-1)),0.,0.,qf*.28));
if(zq){
for(int t=0;t<3&&!Qn&&qx()<qf*.30;++t){
int denom=max(1,Q+qa.qe.qp);
qR(matching(denom,0.,0.,min(qf*.30,qx()+.29)));
if(Q+qa.qe.qp==denom)break;
}
}
}
if(Qn)return;
zM Zd(ans);
Zd.zZ(min(qf,qx()+.14),16);
if(zq&&qh) zK(min(qf,qx()+.65));
int z3=0;
for(int u=0;u<n;++u) z3+=Hi[u]-Lo[u];
bool ze=!qh&&z3<75*n;
qC Qh=q8;
if(!qh&&z5.qi<qj-qj/200){
for(int q6=0;q6<4&&qx()<qf*.13;++q6){
qC qc=bundles(q6<2?q8:ans,.02+q6*.019,q6%2);
if(eval(qc).qi>qj)continue;
zM zz(qc);
qR(qc);
zz.zZ(min(qf,qx()+.023),5);
zG(ans,zz.qI,q6%2,min(qf,qx()+.012));
}
}
double QY=qa.zc();
int zX=0;
for(int qo=0;qx()<qf;++qo){
if(qa.zc()>QY+1e-8){QY=qa.zc();zX=0;}
else ++zX;
if(zX>=5&&qx()>.94&&(n<=68||z3<=9*n))break;
bool qZ=!zq&&z5.qi>=qj-qj/200;
if(ze&&!qZ&&qx()<qf){
int w=qo%3==0?15:qo%3==1?10:22;
int Qj=min(qo%3==0?620:470,148000/n);
qC zz=Qp(ans,w,Qj,qo%2,qo%3==1?.72:1.,qo%3==1?.2:.78,
min(qf,qx()+.50),true);
if(eval(zz).qi<=qj){
zM tune(zz);
tune.zZ(min(qf,qx()+.03),5);
}
}
if(!qh&&qx()<qf){
int w=qZ?5:(qo%3==0?4:qo%3==1?7:9);
bandSearch(ans,w,min(qf,qx()+(qZ?.25:.12)));
}
if(qZ&&!qh&&qx()<qf){
int qB=qo%3==0?14:qo%3==1?21:10;
int qz=min(520,106000/n);
Qp(qo%3==0?q8:ans,qB,qz,qo%2,
max(1.,marginal*(qo%2?.90:1.04)),qo%3==0?.0:.35,
min(qf,qx()+.49),true);
}
if(qo&&!qh){
double qb=min(qf,qx()+.035);
for(int k=0;k<3&&qx()<qb;++k) remix(ans,qb,qZ?10:2);
}
if(zq&&qh&&qo) zK(min(qf,qx()+.15));
qC old=ans;
qC qc=ans;
if(qo%4==2&&(qZ||qh||qo>4)){
qC qt=(!qZ&&!qh)?
bundles(q8,.1,zv(2)):qY(q8,zv(2),.6+z8()*2.);
Sol v=eval(qt);
if(v.qi<=qj){
qR(qt);
qc=move(qt);
} else if(qZ) qc=q8;
}
if(qo&&qh&&qo%3==1){
qC qt=matching(max(1,Q+qa.qe.qp),zq?0.:5.,.02*z8(),min(qf,qx()+.12));
if(eval(qt).qi<=qj){
qR(qt);
qc=move(qt);
}
}
zM work(move(qc));
double slice=clamp(.05+n*.0018,.15,1.0);
if(!zq&&!qZ) slice*=.62;
if(qZ) slice*=.83;
if(qZ&&!qh) slice*=.45;
if(ze&&!qZ) slice*=.68;
double reserve=qh?0.:.10;
Zc(work,min(qf-reserve,qx()+slice),qo);
if(!qh&&qx()<qf){
double qb=min(qf,qx()+.050);
zG(ans,work.qI,qo&1,qb);
zG(ans,Qh,!(qo&1),qb);
zG(ans,old,qo&1,qb);
Qh=work.qI;
}
if(qx()>=qf-reserve-.001&&reserve>0){
bandSearch(ans,4,qf);
break;
}
zM polish(ans);
polish.zZ(min(qf,qx()+.06),8);
}
}
}
int main(){
using namespace routing;
if(!readProblem())return 0;
search();
if(!Qn&&!settled()&&qa.qi<=qj)Zg(zJ-.016,.089);
if(ans.empty())ans=topo;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
