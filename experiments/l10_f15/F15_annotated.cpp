#include <bits/stdc++.h>
using namespace std;
#pragma GCC optimize("O3")
namespace routing{using I64=long long;using Seq=vector<int>;
using Clock=chrono::steady_clock;constexpr int Max=501;constexpr I64 INF=(1LL<<61);
constexpr double rho=2e-6;const auto start=Clock::now();double bA=4.30;
double sec(){return chrono::duration<double>(Clock::now()-start).count();}
uint64_t cM=20261208;unsigned rng(){cM ^=cM>>12;cM ^=cM<<25;cM ^=cM>>27;
return(cM*2685821657736338717ULL)>>32;
}int rnd(int count){return(uint64_t(rng())*count)>>32;}
double cu(){return(rng()+0.5)/4294967296.;}struct Reader{char buffer[65536];
size_t bL=0,size=0;int next(){if(bL==size){size=fread(buffer,1,sizeof buffer,stdin);bL=0;
if(!size)return -1;
}return buffer[bL++];
}I64 bJ(bool fixed=false){int c=next();while(c>=0&&c<=' ')c=next();I64 value=0;
while(c>='0'&&c<='9'){value=10*value+c-'0';c=next();
}if(!fixed)return value;value*=1000;if(c=='.'){int place=100;
for(c=next();c>='0'&&c<='9';c=next(),place/=10)
value+=place*(c-'0');
}return value;
}
}bq;struct ac{int bj=0,ct=0;ac operator+(ac b)const{return{bj+b.bj,ct+b.ct};}
ac operator-(ac b)const{return{bj-b.bj,ct-b.ct};}
};struct ad{I64 tok=0,fee=0;ad operator+(ad b)const{return{tok+b.tok,fee+b.fee};}
ad operator-(ad b)const{return{tok-b.tok,fee-b.fee};}
};I64 bf(ad a,ad b){return b.tok*a.fee-a.tok*b.fee;}int n,Q,Lo[Max],Hi[Max];I64 aB,bd;
double br;ad job[Max];ac arc[Max][Max];int zV[Max][Max];Seq pre[Max],cd[Max],cY;
bitset<Max>cf[Max],cP[Max];bool bh=true,be=true;struct Sol{I64 aw=INF;ac aj;
double df()const{return log(max(1e-100,double(Q+aj.bj)))- aw*br - aj.ct*rho;
}bool beats(const Sol& bO)const{if(aw==INF)return false;if(aw>aB||bO.aw>aB)return aw<bO.aw;
return df()>bO.df()+1e-13;
}
};Sol au,aE;Seq ans,al;bool readProblem(){n=bq.bJ();if(n<1||n>=Max)return false;
I64 initial=bq.bJ();aB=bq.bJ();br=1./aB;for(int i=0;i<n;++i){Q+=bq.bJ(true);
job[i]={bq.bJ(),bq.bJ()};bd+=initial*job[i].fee+bq.bJ()*job[i].tok;
if(bf(job[i],job[0]))be=false;
}for(int i=0;i<n;++i)for(int j=0;j<n;++j)arc[i][j].bj=bq.bJ(true);
for(int i=0;i<n;++i)for(int j=0;j<n;++j){auto& e=arc[i][j];e.ct=bq.bJ(true);zV[i][j]=(e.bj<<13)+e.ct;}
int m=bq.bJ();bh=(m==0);while(m--){int u=bq.bJ()-1,v=bq.bJ()-1;cd[u].push_back(v);
pre[v].push_back(u);
}vector<int>zP(n);for(int u=0;u<n;++u){Lo[u]=bq.bJ()-1;Hi[u]=bq.bJ()-1;
bh &=Lo[u]==0&&Hi[u]==n-1;zP[u]=pre[u].size();if(!zP[u])cY.push_back(u);
}for(int i=0;i<n;++i){if(i>=int(cY.size()))return false;int u=cY[i];
Lo[u]=max(Lo[u],int(cf[u].count()));for(int v:cd[u]){cf[v]|=cf[u];cf[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);if(!--zP[v])cY.push_back(v);
}
}for(int i=n-1;i>=0;--i){int v=cY[i];Hi[v]=min(Hi[v],n-1-int(cP[v].count()));
for(int u:pre[v]){cP[u]|=cP[v];cP[u].set(v);Hi[u]=min(Hi[u],Hi[v]-1);
}if(Hi[v]<Lo[v])return false;
}return true;
}Sol aZ(const Seq& bW){if(int(bW.size())!=n)return{};Sol value{bd,{}};I64 context=0;
bitset<Max>cE;int bw=n;for(int k=0;k<n;++k){int u=bW[k];
if(u<0||u>=n||cE[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:pre[u])if(!cE[v])return{};
cE.set(u);value.aw+=context*job[u].fee;context+=job[u].tok;value.aj=value.aj+arc[bw][u];
bw=u;
}return value;
}void bs(const Seq& bW){Sol v=aZ(bW);if(v.aw<aE.aw){aE=v;al=bW;
}if(v.beats(au)){au=v;ans=bW;
}
}bool smallProblem(){if(n>20)return false;const int all=(1<<n)-1;
vector<int>zK(n),ah(n),ai(all+1);vector<I64>cS(all+1,INF);for(int u=0;u<n;++u){
for(int v:pre[u])zK[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i)ah[i]|=1<<u;
}for(int bE=1;bE<=all;++bE)
ai[bE]=ai[bE&(bE-1)]+job[__builtin_ctz(bE)].tok;
cS[all]=0;for(int bE=all-1;bE>=0;--bE){
for(int s=ah[__builtin_popcount(bE)]&~bE;s;s&=s-1){int u=__builtin_ctz(s);if(!(zK[u]&~bE))
cS[bE]=min(cS[bE],cS[bE|(1<<u)]+ai[bE]*job[u].fee);
}
}Seq bN;int bE=0;for(int k=0;k<n;++k){for(int s=ah[k]&~bE;s;s&=s-1){
int u=__builtin_ctz(s),next=bE|(1<<u);if(!(zK[u]&~bE)&&cS[bE]==cS[next]+ai[bE]*job[u].fee){
bN.push_back(u);bE=next;break;
}
}
}bs(bN);if(n>11)return false;bN.clear();bool aV=true;int calls=0;
auto dfs=[&](auto&& visit,int de,Sol cur,int prev)->void{
if((++calls&4095)==0&&sec()>bA*.55)aV=false;
if(!aV)return;
if(de==all){
if(cur.beats(au))bs(bN);
return;
}for(int s=ah[bN.size()]&~de;s;s&=s-1){int u=__builtin_ctz(s),next=de|(1<<u);
I64 aw=cur.aw+ai[de]*job[u].fee;if(zK[u]&~de||aw+cS[next]>aB)continue;bN.push_back(u);
visit(visit,next,{aw,cur.aj+arc[prev][u]},u);bN.pop_back();if(!aV)break;
}
};dfs(dfs,0,{bd,{}},n);return aV;
}Seq cz(const Seq& hint,bool am,double focus){
vector<int>due(n),rel(n),slack(n),zP(n),rank(n);for(int k=0;k<n;++k){int u=hint[k];
rank[u]=am?n-1-k:k;rel[u]=am?n-1-Hi[u]:Lo[u];due[u]=am?n-1-Lo[u]:Hi[u];++slack[due[u]];
zP[u]=(am?cd[u]:pre[u]).size();
}for(int i=0,cZ=0;i<n;++i){cZ+=slack[i];slack[i]=i+1-cZ;
}Seq cq;int bw=n;double zL=max(1.,Q+80000.*(n-1));for(int i=0;i<n;++i){int ay=i;
while(ay<n&&slack[ay]>0)++ay;
int cb=-1;double aq=-1e100;for(int u=0;u<n;++u){
if(zP[u]||rel[u]>i||due[u]>ay)continue;
ac aW=am?arc[u][bw]:arc[bw][u];
double bid=-double(rank[u])/n;if(focus>0)
bid+=focus*(n*(aW.bj/zL-rho*aW.ct)+.04*cu());
if(bid>aq){aq=bid;cb=u;}
}if(cb<0)return{};zP[cb]=-1;for(int v:(am?pre[cb]:cd[cb]))--zP[v];
for(int j=i+1;j<due[cb];++j)--slack[j];
cq.push_back(cb);bw=cb;
}if(am)reverse(cq.begin(),cq.end());return cq;
}Seq cover(bool am=false){Seq bT(n,-1),zO(n,-1);
auto augment=[&](auto&& self,int u,int cL)->bool{for(int v:(am?pre[u]:cd[u]))if(zO[v]!=cL){
zO[v]=cL;if(bT[v]<0||self(self,bT[v],cL)){bT[v]=u;return true;
}
}return false;
};for(int u:cY)augment(augment,u,u);return bT;
}Seq contract(Seq bT,bool am,bool& unique){vector<ad>size(job,job+n);vector<Seq>ax(n);
for(int i=0;i<n;++i)ax[i]={i};
Seq cx;unique=true;for(int left=n;left;--left){int u=-1;
bool tie=false;for(int v=0;v<n;++v)if(!ax[v].empty()){I64 aU=u<0?0:bf(size[u],size[v]);
if(u<0||(am?aU>0:aU<0)){u=v;tie=false;
}else if(!aU)tie=true;
}if(tie)unique=false;auto& dest=bT[u]<0?cx:ax[bT[u]];
dest.insert(dest.end(),ax[u].begin(),ax[u].end());ax[u].clear();
if(bT[u]>=0)size[bT[u]]=size[bT[u]]+size[u];
for(int& p:bT)if(p==u)p=bT[u];
}if(am)reverse(cx.begin(),cx.end());return cx;
}void interleave(const Seq& a,const Seq& b,double aO,int rounds){
if(a.empty()||b.empty()||sec()>=aO)return;
const Seq*bB[2]={&a,&b};
int cG[Max],di[Max],zK[Max]={};int count[2]={int(a.size()),int(b.size())};
I64 tok[2][Max]={};for(int s=0;s<2;++s)for(int j=0;j<count[s];++j){int u=(*bB[s])[j];
cG[u]=s;di[u]=j;tok[s][j+1]=tok[s][j]+job[u].tok;
}for(int u=0;u<n;++u)for(int p:pre[u]){if(cG[u]!=cG[p])zK[u]=max(zK[u],di[p]+1);
else if(di[p]>=di[u])return;
}const int stride=count[1]+1,cZ=(count[0]+1)*stride;struct Step{I64 ba;int u,to;};
struct Cell{I64 low=INF;Step move[2];int zP=0;
};vector<Cell>bl(cZ);bl.back().low=0;for(int i=count[0];i>=0;--i){
for(int j=count[1];j>=0;--j){const int pos=i+j,at=i*stride+j;auto& cM=bl[at];
for(int s=0;s<2;++s){int index=s?j:i;if(index==count[s])continue;
int u=(*bB[s])[index],to=at+(s?1:stride);
if(pos<Lo[u]||pos>Hi[u]||zK[u]>pos-index||bl[to].low==INF)continue;
I64 aJ=job[u].fee*(tok[0][i]+tok[1][j])+bl[to].low;cM.low=min(cM.low,aJ);
cM.move[cM.zP++]={aJ,u,to};
}for(int k=0;k<cM.zP;++k)cM.move[k].ba-=cM.low;
}
}if(bl[0].low==INF)return;I64 allowance=aB-bd-bl[0].low;Seq bW;for(int at=0;at!=cZ-1;){
const auto& aC=bl[at];const Step& move=aC.move[aC.move[0].ba!=0];bW.push_back(move.u);
at=move.to;
}bs(bW);if(allowance<0)return;vector<array<double,2>>value(cZ);double dh=1,low=1,bo=0;
for(int it=0;it<rounds&&sec()<aO;++it){double zL=max(1,Q+au.aj.bj);
auto aW=[&](int u,int v){return arc[u][v].bj/zL-arc[u][v].ct*rho;};
for(int at=cZ-2;at>=0;--at){const auto& aC=bl[at];for(int k=0;k<aC.zP;++k){
const Step& x=aC.move[k];const auto& aF=bl[x.to];double future=aF.zP ? -1e100:0.;
for(int h=0;h<aF.zP;++h)
future=max(future,aW(x.u,aF.move[h].u)+value[x.to][h]);
value[at][k]=future-dh*x.ba*br;
}
}int bw=n;I64 zT=allowance;bW.clear();bool constrained=false;for(int at=0;at!=cZ-1;){
auto& aC=bl[at];int k=0;if(aC.zP==2){
k=value[at][1]+aW(bw,aC.move[1].u)>value[at][0]+aW(bw,aC.move[0].u);if(aC.move[k].ba>zT){
constrained=true;k^=1;
}
}auto x=aC.move[k];zT-=x.ba;bw=x.u;bW.push_back(bw);at=x.to;
}bs(bW);if(constrained)low=dh;else if(dh>1)bo=dh;else if(Q+au.aj.bj==zL)break;else continue;
dh=bo?sqrt(low*bo):low*6;if(bo&&bo<1.00001*low)break;
}
}bool weave(Seq cw,const Seq& next){int a[3][Max],l[3]={},id[Max],at[Max],bH[Max][3]={};
I64 sum[3][Max]={};for(int j=0;j<3;j++){a[j][0]=n;for(int u=cw[j];u>=0;u=next[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;sum[j][h]=sum[j][h-1]+job[u].tok;
}
}for(int u=0;u<n;u++)for(int v:pre[u])
bH[u][id[v]]=max(bH[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];
vector<array<unsigned char,3>>from(N);vector<array<double,3>>dp(M);
double zL=max(1,Q+70000*(n-1)),fee=1;for(int bU=0;bU<9&&sec()<bA*.55;bU++){int x[3];
for(int z=1;z<N;z++){if(!(z&32767)&&sec()>bA*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];int k=x[0]+x[1]+x[2]-1;
I64 t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];for(int i=0;i<3;i++){
double &aq=dp[z%M][i];aq=-1e90;int u=a[i][x[i]];if(u==n||k<Lo[u]||k>Hi[u])continue;
if(bH[u][0]>x[0]||bH[u][1]>x[1]||bH[u][2]>x[2])continue;
auto &p=dp[(z-s[i])%M];
for(int j=0;j<3;j++){ac e=arc[a[j][x[j]-(i==j)]][u];double d=(!k?0:p[j])+e.bj/zL-e.ct*rho;
if(d>aq){aq=d;from[z][i]=j;}
}aq-=(t-job[u].tok)*job[u].fee*br*fee;
}
}auto &v=dp[(N-1)%M];int i=max_element(v.begin(),v.end())-v.begin();
if(v[i]<-1e80)return false;
Seq q(n);for(int z=N-1,k=n;z;){q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}Sol r=aZ(q);bs(q);if(r.aw>aB){fee*=10;continue;}if(fee>1)return false;
if(zL==Q+r.aj.bj)return true;
zL=max(1,Q+r.aj.bj);
}return false;
}double zI[2][Max],rate=1;bool pr;
template<class F>void auctions(F c,double chance,int rounds,double bw){
double rows[2][Max]={};for(int h=0;h<rounds&&sec()<bw;h++){int a=h&1;for(int i=0;i<n;i++){
double aq[10]={};for(int j=0;j<n;j++)if(i!=j){double q=(a?c(j,i):c(i,j))-rows[1-a][j];
if(q<=aq[9])continue;
int k=9;while(k&&q>aq[k-1])aq[k]=aq[k-1],k--;aq[k]=q;
}double v=aq[9];for(int k=8;k>=0;k--)v+=(aq[k]-v)*chance;rows[a][i]+=(v-rows[a][i])*.76;
}
}memcpy(zI,rows,sizeof rows);
}void braid(Seq cw,const Seq& next,int dj,double fee,double aX,bool rev,double zU){
int m=cw.size();if(m<2||m>32||sec()>=aX)return;
int nx[Max],id[Max],due[Max],zN[Max],zY[Max]={};Seq bB[96];ad suf[Max];for(int i=0;i<m;i++){
auto& l=bB[i];for(int u=cw[i];u>=0;u=next[u])l.push_back(u);
if(rev)reverse(l.begin(),l.end());
int bw=n;for(int j=int(l.size())-1;j>=0;--j){
int u=l[j];nx[u]=bw;id[u]=i;due[u]=rev?n-1-Lo[u]:Hi[u];zN[u]=rev?n-1-Hi[u]:Lo[u];
ad a=job[u];if(rev)swap(a.fee,a.tok);suf[u]=suf[bw]+a;zY[u]=zY[bw]+1;bw=u;
}
}static I64 D[Max][Max],ba[Max][Max];static double link[Max][Max];
double zL=max(1,Q+max(au.aj.bj,int(60000)*(n-1)));I64 ao=bd;for(int i=0;i<m;i++)for(int u:bB[i]){
ao+=(suf[u].tok-suf[nx[u]].tok)*suf[nx[u]].fee;
}for(int i=0;i<m;i++)for(int j=0;j<i;j++){
for(int a=int(bB[i].size())-1;a>=0;a--)for(int b=int(bB[j].size())-1;b>=0;b--){
int u=bB[i][a],v=bB[j][b];auto first=[&](int x,int y){
if((rev?cP[x]:cf[x])[y]||zN[x]>=due[y])return INF;
return D[nx[x]][y]+(suf[x].tok-suf[nx[x]].tok)*suf[y].fee;
};I64 x=first(u,v),y=first(v,u),z=min(x,y);D[u][v]=D[v][u]=z;ba[u][v]=x-z;ba[v][u]=y-z;
}ao+=D[bB[i][0]][bB[j][0]];
}for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){ac e=rev?arc[v][u]:arc[u][v];
link[u][v]=e.bj/zL-e.ct*rho;
}
// F15 对每对链计算强制两个链首相邻的最低换序费用。
// 用它调整候选相邻边的端点评价，最终评分仍按原输入精确计算。
static double extra[Max][Max],forced[Max][Max];
bool many=m>=20;double w=many?.27:.5,leak=many?.33:.15;
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
 for(int u:bB[i])for(int v:bB[j])extra[u][v]=1e50;
 extra[bB[i][0]][bB[j][0]]=0.;
 for(int u:bB[i])for(int v:bB[j]){
  int x=nx[u],y=nx[v];double p=extra[u][v];
  extra[x][v]=min(extra[x][v],p+ba[u][v]);extra[u][y]=min(extra[u][y],p+ba[v][u]);
  forced[u][v]=w*br*m*(p+ba[u][v]+ba[v][x]);
  forced[v][u]=w*br*m*(p+ba[v][u]+ba[u][y]);
 }
}
for(int i=0;i<m;i++)for(int u:bB[i])for(int v:bB[i])forced[u][v]=v==nx[u]?0:1;
if(m>=5&&m<=25){auctions([&](int i,int j){
return(rev?cf[j][i]:cf[i][j])||zN[i]+1>due[j]||zN[j]>due[i]+1?0.:link[i][j]-forced[i][j];},.175,6,aX);double decay=many?.52:.46;
for(int i=0;i<n;i++)for(int j=0;j<n;j++)link[i][j]-=decay*(zI[0][i]+zI[1][j]);
}static double A[Max][Max],Z[Max][Max],P[Max][Max];bool efit=m>=5&&m<=25;if(efit){
double T=many?.029:rev?.031:.023,shift=many?.115:rev?.12:.13,mul=many?.65:.46;
auto sum=[&](double x,double y){double g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};
auto tax=[&](int x,int y){return ba[x][y]*br*n*fee;};auto chance=[&](int p,int q){
if((rev?cP[p]:cf[p])[q]||zN[p]+1>due[q]||zN[q]>due[p]+1)return -1e7;
double c=tax(p,q)+tax(q,nx[p]);return n*(link[p][q]-leak*forced[p][q])-c-shift-.11*min(c,.25);
};for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(bB[i].size())-1;a>=0;a--)for(int b=int(bB[j].size())-1;b>=0;b--){
int u=bB[i][a],v=bB[j][b],x=nx[u],y=nx[v];double b1=tax(u,v),b2=tax(v,u);
double f=sum(A[x][v]-b1,A[u][y]-b2);
double g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(chance(u,v),chance(v,u)));
A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;P[u][v] =mul*(g-f-Z[x][v]+A[x][v])/n;
P[v][u] =mul*(g-f-Z[u][y]+A[u][y])/n;
}
}struct End{double val;int prev,bw;};const End nil{-1e90,-1,n};
struct State{unsigned short bm[32];uint64_t key;End top,alt;};
struct Item{uint64_t key;End top,alt;int src,i;double bF;};struct Record{int prev,u;};
vector<Record>hist;hist.reserve(2*dj*n);State first{};first.alt=nil;first.top={0,-1,n};
for(int i=0;i<m;i++)first.bm[i]=bB[i][0];
vector<State>bx(1,first),bi;
int size=1;while(size<max(8*dj,2*m*dj))size*=2;struct Slot{uint64_t key;int cL,index;};
vector<Slot>slots(size,{0,-1,0});vector<Item>buf;buf.reserve(m*dj);
uint64_t hashval[Max],cD=67438199;
for(int i=0;i<n;i++){cD^=cD<<13;cD^=cD>>7;cD^=cD<<17;hashval[i]=cD;}double unit=fee*br;

// F14 多链搜索。预先合并两条链之间的费用增量和保留相邻收益的估计。
// 浮点数只用于排序，完整序列交给 bs / aZ 按整数费用核验。
static float cost[Max][Max];for(int i=0;i<n;i++)for(int j=0;j<=n;j++)cost[i][j]=ba[i][j]*unit+(efit?P[i][j]:0);
double damp=.04/n;double pad=.034/n;int z=6;
double cut;

double av[Max];for(int u=0;u<n;u++)av[u]=log(zY[u])*zU/n;for(int k=0;k<n;k++){
if(sec()>aX)return;
buf.clear();cut=-1e80;for(int s=0;s<int(bx.size());s++){
const auto& p=bx[s];auto a=p.bm;

// 用首批父状态产生的子状态估计截断线。最多先处理 500 个父状态，
// 每个最多 32 个分支。若提高 dj 或链数上限，请同步扩大 vals。
if(s==dj/z&&s>32&&int(buf.size())>s*3){
 static double vals[20000];
 for(int i=0;i<int(buf.size());i++)vals[i]=buf[i].bF;
 nth_element(vals,vals+2*s,vals+buf.size(),greater<double>());cut=vals[2*s]-pad;
}
int bg=-1;for(int i=0;i<m;i++)if(a[i]!=n&&due[a[i]]<=k){
if(bg!=-1||due[a[i]]<k){bg=-2;break;}bg=i;
}if(bg==-2)continue;for(int i=bg<0?0:bg;i<(bg<0?m:bg+1);i++){
int u=a[i];if(u==n||zN[u]>k)continue;bool ok=true;
for(int v:(rev?cd[u]:pre[u]))if(zY[a[id[v]]]>=zY[v]){ok=false;break;}
if(!ok)continue;
double x=p.top.val+link[p.top.bw][u],y=p.alt.val+link[p.alt.bw][u];
double val=max(x,y)+av[u];if(val<cut-damp)continue;
float hold=0;for(int j=0;j<m;j++)hold+=cost[u][a[j]];
val-=hold;if(val<cut)continue;
const auto &q=x>=y?p.top:p.alt;End e{val,q.prev,u};
uint64_t key=p.key^hashval[u];int h=key&(size-1);
while(slots[h].cL==k&&slots[h].key!=key)h=(h+1)&(size-1);
if(slots[h].cL!=k){
slots[h]={key,k,int(buf.size())};buf.push_back({key,e,nil,s,i,e.val});
}else{auto& b=buf[slots[h].index];if(e.val>b.top.val){b.alt=b.top;b.top=e;b.bF=e.val;}
else if(e.val>b.alt.val)b.alt=e;
}
}
}if(buf.empty())return;if(int(buf.size())>dj){
nth_element(buf.begin(),buf.begin()+dj,buf.end(),[](auto&a,auto&b){return a.bF>b.bF;});
buf.resize(dj);
}bi.resize(buf.size());for(int j=0;j<int(buf.size());j++){auto& b=buf[j];auto& t=bi[j];
t=bx[b.src];t.key=b.key;t.bm[b.i]=nx[t.bm[b.i]];t.top=b.top;t.alt=b.alt;
for(auto e:{&t.top,&t.alt})if(e->val>-1e80){
hist.push_back({e->prev,e->bw});e->prev=hist.size()-1;
}
}bx.swap(bi);
}for(auto e:{bx[0].top,bx[0].alt})if(e.val>-1e80){Seq bW;
for(int k=e.prev;k>=0;k=hist[k].prev)bW.push_back(hist[k].u);
if(!rev)reverse(bW.begin(),bW.end());
bs(bW);
}
}bool zF(){Seq zQ=cY;stable_sort(zQ.begin(),zQ.end(),[](int x,int y){return Hi[x]<Hi[y];});
bs(cz(zQ,false,0));bs(cY);if(n==1||equal(Lo,Lo+n,Hi))return au.aw<=aB;
if(smallProblem())return true;
Seq bT=cover();Seq next(n,-1),cw;for(int u=0;u<n;++u){
if(bT[u]<0)cw.push_back(u);else next[bT[u]]=u;
}if(cw.size()==1)return au.aw<=aB;if(cw.size()==3&&weave(cw,next))return true;int cH=0;
for(int u=0;u<n;u++)cH+=Hi[u]-Lo[u];
if(cw.size()>=4&&int(cw.size())<=min(32,max(24,n/6))&&cH>60*n){int m=cw.size();
int dj=m>=20?1850:3000;for(int z=0;z<3&&sec()<2.85;z++){
braid(cw,next,z?dj:int(dj*.55),z==2?1.1:1.,3.15,z==1,z==1?.15:z==2?.09:.045);
}
}if(cw.size()==2){Seq bB[2];for(int s=0;s<2;++s)
for(int u=cw[s];u>=0;u=next[u])bB[s].push_back(u);
interleave(bB[0],bB[1],min(bA*.65,sec()+.25),22);
}if(be)return false;Seq rank(n);for(int k=0;k<n;++k)rank[cY[k]]=k;
for(int bG=0;bG<14&&sec()<bA*.25;++bG){bool back=bG%2;Seq forest(n,-1);if(bG==0)forest=bT;
else if(bG==1)forest=cover(true);else for(int u=0;u<n;++u){const auto& bM=back?cd[u]:pre[u];
for(int p:bM){int& old=forest[u];if(old<0||(back?rank[p]<rank[old]:rank[p]>rank[old]))old=p;
}
}bool unique=false;Seq bW=contract(forest,back,unique);for(int i=0;i<n;++i)rank[bW[i]]=i;
Sol v=aZ(bW);bs(bW);if(v.aw==aB&&unique)return true;if(v.aw>aB){bs(cz(bW,back,0));
bs(cz(bW,!back,0));
}if(au.aw<=aB&&bG>=2)break;
}stable_sort(zQ.begin(),zQ.end(),[](int x,int y){return bf(job[x],job[y])>0;});
bs(cz(zQ,false,0));bs(cz(zQ,true,0));return false;
}bool doneDP=false;
Seq matching(double zL,double fee,double noise,double aX,const vector<Seq>& cc={}){
const bool cn=!cc.empty();int m=cn?int(cc.size()):n+1;auto expand=[&](const Seq& next){
Seq bW;bW.reserve(n);for(int u=next[m-1];u!=m-1;u=next[u]){if(!cn)bW.push_back(u);
else bW.insert(bW.end(),cc[u].begin(),cc[u].end());
}return bW;
};vector<double>costs(m*m);auto aJ=[&](int u,int v)->double&{return costs[u*m+v];};
for(int u=0;u<m;++u)for(int v=0;v<m;++v){if(u==v){aJ(u,v)=1e10;continue;}if(cn){
ac e=arc[cc[u].back()][cc[v].front()];aJ(u,v)=rho*e.ct-e.bj/zL;continue;
}double w=rho*arc[u][v].ct-arc[u][v].bj/zL;if(u<n&&v<n){
if(cf[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v])w+=5.;
w+=fee*max(0LL,-bf(job[u],job[v]))*br;
}aJ(u,v)=w+noise*cu()/n;
}vector<int>bQ(m,-1),next(m,-1),prev(m);vector<double>ce(m),distance(m);vector<char>aV(m);
vector<char>locked(m),forbidden(m*m);auto augment=[&](int startRow,double aM=1e70)->bool{
fill(distance.begin(),distance.end(),1e80);fill(aV.begin(),aV.end(),0);int u=startRow,cT=-1;
double bz=0;while(u!=-1){double ao=u==startRow?0:bz-aJ(u,next[u])+ce[next[u]];int v=-1;
for(int j=0;j<m;++j)if(!aV[j]&&!locked[j]){double d=ao+aJ(u,j)-ce[j];
if(!forbidden[u*m+j]&&d<distance[j]){distance[j]=d;prev[j]=u;
}if(v<0||distance[j]<distance[v]||(distance[j]==distance[v]&&bQ[j]<0))v=j;
}if(v<0||distance[v]>1e60||distance[v]>aM+1e-12)return false;bz=distance[v];aV[v]=1;cT=v;
u=bQ[v];
}for(int j=0;j<m;++j)if(aV[j])ce[j]+=distance[j]-bz;while(cT>=0){u=prev[cT];bQ[cT]=u;
swap(next[u],cT);
}return true;
};for(int row=0;row<m;++row){if((row&15)==0&&sec()>=aX)return{};if(!augment(row))return{};
}if(be&&fee==0&&noise==0&&zL==Q+au.aj.bj){double internal=0;
if(cn)for(auto& bW:cc)for(int i=1;i<int(bW.size());++i){ac e=arc[bW[i-1]][bW[i]];
internal+=rho*e.ct-e.bj/zL;
}int explored=0;bool complete=true;double leafBound=-1e100;
auto solve=[&](auto&& dfs,int aS)->void{
if(sec()>=aX||aS>40||++explored>40000){complete=false;return;}double sum=internal;
for(int i=0;i<m;++i)sum+=aJ(i,next[i]);
double upper=log(zL)-1.+Q/zL-sum-aE.aw*br;
if(upper<=au.df()+1e-12)return;
vector<int>cycle;bitset<Max>cE;
for(int i=0;i<m;++i)if(!cE[i]){int size=0;vector<int>change;for(int u=i;!cE[u];u=next[u]){
cE.set(u);++size;if(!locked[next[u]])change.push_back(u);
}if(size==m){leafBound=max(leafBound,upper);bs(expand(next));return;
}if(change.empty())return;if(cycle.empty()||change.size()<cycle.size())cycle=move(change);
}auto oldNext=next,oldOwner=bQ;auto oldPotential=ce;int fixed=0;for(int u:cycle){
if(sec()>=aX||explored>40000){complete=false;break;}int v=next[u];next[u]=bQ[v]=-1;
forbidden[u*m+v]=1;double aM=aJ(u,v)-ce[v]+upper-au.df();if(augment(u,aM))dfs(dfs,aS+1);
forbidden[u*m+v]=0;next=oldNext;bQ=oldOwner;ce=oldPotential;locked[v]=1;++fixed;
}for(int k=0;k<fixed;++k)locked[next[cycle[k]]]=0;
};solve(solve,0);if(complete&&!cn&&leafBound<=au.df()+1e-11)
doneDP=true;
}struct Join{double bD;int a,b,c,d;bool operator<(const Join& x)const{return bD>x.bD;}
};vector<int>bu(m,-1);int components=0;for(int i=0;i<m;++i)if(bu[i]<0){
for(int j=i;bu[j]<0;j=next[j])bu[j]=components;
++components;
}priority_queue<Join>heap;auto bK=[&](int u,int v){if(bu[u]==bu[v])return;
int x=next[u],y=next[v];heap.push({aJ(u,y)+aJ(v,x)-aJ(u,x)-aJ(v,y),u,v,x,y});
};if(components>1)
for(int u=0;u<m;++u)for(int v=0;v<u;++v)bK(u,v);
while(components>1){
if(sec()>=aX||heap.empty())return{};
auto[bD,u,v,x,y]=heap.top();heap.pop();
if(bu[u]==bu[v]||next[u]!=x||next[v]!=y)continue;
int old=bu[v];
for(int& id:bu)if(id==old)id=bu[u];
swap(next[u],next[v]);--components;
for(int i=0;i<m;++i){bK(u,i);bK(v,i);}
}return expand(next);
}void repairFragments(double aX){if(n<12)return;vector<double>rank(n);Seq aN(n-1);
iota(aN.begin(),aN.end(),1);for(int iter=0;sec()<aX;++iter){double zL=max(1,Q+au.aj.bj);
int size=min(n-1,25+rnd(min(n,120)));int aD=rnd(n),pivot=ans[aD];
auto aW=[&](int u,int v){return n*(arc[u][v].bj/zL-rho*arc[u][v].ct);};for(int i=1;i<n;++i){
int u=ans[i-1],v=ans[i];double z=cu();switch(iter%4){case 0: z+=3.*aW(u,v);break;
case 1: z-=2.*max({aW(u,pivot),aW(pivot,u),aW(v,pivot),aW(pivot,v)});break;
case 2: z+=aW(u,v)+(abs(i-aD)<=size/3?-.85:0.);break;default: break;
}rank[i]=z;
}if(size<n-1)
nth_element(aN.begin(),aN.begin()+size,aN.end(),[&](int a,int b){return rank[a]<rank[b];});
bitset<Max>cI;for(int i=0;i<size;++i)cI.set(aN[i]);vector<Seq>piece(1);for(int i=0;i<n;++i){
if(cI[i])piece.emplace_back();
piece.back().push_back(ans[i]);
}piece.push_back({n});bs(matching(zL,0.,0.,min(aX,sec()+.014),piece));
}
}struct af{I64 tok,cQ;int begin,end;
};struct ab{int u,to;I64 ba;double value;
};double marginal=1;double upperLog=numeric_limits<double>::infinity();bool settled(){
return au.aw<=aB&&upperLog<=au.df()+1e-11;
}void solveNetwork(vector<af>& net,vector<ab>& aj,double aX,bool cr=false,bool full=false){
auto submit=[&](const Seq& bN,I64=INF){if(cr)bs(Seq(bN.rbegin(),bN.rend()));else bs(bN);
};int end=net.size()-1;net[end].cQ=0;for(int i=end-1;i>=0;--i){af& bI=net[i];
int bs=bI.begin;for(int j=bI.begin;j<bI.end;++j){ab x=aj[j];if(net[x.to].cQ==INF)continue;
x.ba+=net[x.to].cQ;bI.cQ=min(bI.cQ,x.ba);aj[bs++]=x;
}bI.end=bs;for(int j=bI.begin;j<bI.end;++j)aj[j].ba-=bI.cQ;
}if(net[0].cQ>=INF)return;const I64 cap=aB-bd-net[0].cQ;Seq bW;bW.reserve(n);
for(int i=0;i!=end;){int e=net[i].begin;while(aj[e].ba)++e;bW.push_back(aj[e].u);i=aj[e].to;
}submit(bW,aB-cap);if(cap<0)return;vector<I64>spent(net.size(),INF);spent[0]=0;int de=0;
for(int i=0;i<end;++i){auto& bI=net[i];int begin=bI.begin;bI.begin=de;
if(spent[i]<=cap)for(int j=begin;j<bI.end;++j){ab x=aj[j];I64 aJ=spent[i]+x.ba;
if(aJ>cap)continue;
spent[x.to]=min(spent[x.to],aJ);aj[de++]=x;
}bI.end=de;
}aj.resize(de);double bv=marginal,lo=1,hi=0;double lowGain=0,highGain=0;
I64 lowCost=-1,highCost=-1;double zL=max(1,Q+au.aj.bj);auto cs=[&](int u,int v){
if(cr)swap(u,v);
return arc[u][v].bj/zL-rho*arc[u][v].ct;
};double lambdaUsed=1;for(int bU=0;bU<17&&sec()<aX;++bU){for(int i=end-1;i>=0;--i){
if((i&4095)==0&&sec()>=aX)return;
const auto& bI=net[i];for(int j=bI.begin;j<bI.end;++j){
ab& x=aj[j];const auto& dest=net[x.to];double aq=x.to==end?0.:-1e80;
for(int p=dest.begin;p<dest.end;++p)
aq=max(aq,aj[p].value+cs(x.u,aj[p].u));
x.value=aq-bv*br*x.ba;
}
}lambdaUsed=bv;int zX=n;I64 aR=0;double bj=0;for(int i=0;i!=end;){const af& bI=net[i];
int aG=bI.begin;double aq=-1e80;for(int p=bI.begin;p<bI.end;++p){
double d=aj[p].value+cs(zX,aj[p].u);if(d>aq){aq=d;aG=p;}
}const auto& x=aj[aG];aR+=x.ba;bj+=cs(zX,x.u);zX=x.u;i=x.to;
}I64 left=cap;bW.clear();int bw=n;for(int i=0;i!=end;){const af& bI=net[i];int aG=-1;
double aq=-1e80;for(int p=bI.begin;p<bI.end;++p){double d=aj[p].value+cs(bw,aj[p].u);
if(d>aq&&aj[p].ba<=left){aq=d;aG=p;
}
}auto& x=aj[aG];bW.push_back(x.u);left-=x.ba;bw=x.u;i=x.to;
}submit(bW,aB-left);if(full){double ay=log(zL)-1.+Q/zL+bj
+br*(double(cap)-aB-bv*aR+(bv-1)*cap);upperLog=min(upperLog,ay);if(settled())return;
if(aR<=cap&&(bv==1||aR==cap)&&
zL!=max(1,Q+au.aj.bj)&&bU<4){zL=max(1,Q+au.aj.bj);bv=lo=1;hi=0;lowCost=highCost=-1;continue;
}
}if(aR>cap){lo=bv;lowGain=bj;lowCost=aR;
}else{hi=bv;highGain=bj;highCost=aR;if(bv==1||aR==cap)break;
}if(!hi)bv=lo*8;else if(lowCost<0)bv=max(1.,hi/4);else{
bv=(lowGain-highGain)*aB/(lowCost-highCost);
if(hi<=lo*1.000001||bv<=lo*(1.+1e-9)||bv>=hi*(1.-1e-9))break;
}
}bv=marginal=lambdaUsed;if(bv<=1||sec()>=aX||cap==0||zL<=1)return;
const double bL=log(zL)-1.+Q/zL-(aB-cap)*br;double cT=au.df()-bL;
struct Label{double cs;I64 money;int next;};vector<int>first(aj.size(),-1);
vector<Label>labels;labels.reserve(65536);bW.clear();int calls=0;bool cO=false;
auto explore=[&](auto&& go,int bI,int prev,I64 cash,double cA)->void{
if((++calls&2047)==0&&(sec()>=aX||calls>=350000)){cO=true;return;
}if(bI==end){if(cA>cT+1e-12){submit(bW);cT=au.df()-bL;
}return;
}pair<double,int>choices[64];int count=0;for(int p=net[bI].begin;p<net[bI].end;++p){
const ab& x=aj[p];if(x.ba>cash)continue;double value=cs(prev,x.u)+x.value;
if(cA+value+(bv-1)*cash*br<=cT+1e-12)continue;
if(count==64)break;
int j=count++;
while(j&&choices[j-1].first<value){choices[j]=choices[j-1];--j;
}choices[j]={value,p};
}for(int k=0;k<count&&!cO;++k){int p=choices[k].second;const ab& x=aj[p];I64 rest=cash-x.ba;
double dd=cA+cs(prev,x.u)-x.ba*br;bool dominated=false;int*link=&first[p],cE=0;
while(*link>=0&&cE++<32){Label& z=labels[*link];
if(z.money>=rest&&z.cs>=dd){dominated=true;break;}if(z.money<=rest&&z.cs<=dd)*link=z.next;
else link=&z.next;
}if(dominated)continue;labels.push_back({dd,rest,first[p]});first[p]=int(labels.size())-1;
bW.push_back(x.u);go(go,x.to,x.u,rest,dd);bW.pop_back();
}
};explore(explore,0,n,cap,0.);
}void exactLayers(double aX){using Set=bitset<Max>;if(bh&&n>16)return;int peak=0;
for(int k=0;k<n;++k){int dj=0;for(int u=0;u<n;++u)dj+=Lo[u]<=k&&Hi[u]>=k;peak=max(peak,dj);
}if(peak>32&&n>20){Seq bT=cover();if(count(bT.begin(),bT.end(),-1)>4)return;
}struct Prefix{Set de;uint64_t key;};uint64_t hashes[Max];uint64_t cD=913187;
for(int u=0;u<n;++u){cD^=cD<<13;cD^=cD>>7;cD^=cD<<17;hashes[u]=cD;
}vector<Prefix>bx(1),bi;vector<af>net(1,{0,INF,0,0});vector<ab>aj;
vector<int>table(65536,-1),cL(65536,-1);int ao=0;for(int k=0;k<n;++k){Seq zT;int due=0;
for(int u=0;u<n;++u)if(Lo[u]<=k&&Hi[u]>=k){zT.push_back(u);if(Hi[u]==k)++due;
}sort(zT.begin(),zT.end(),[](int a,int b){return Hi[a]<Hi[b];});bi.clear();
int startNext=net.size();for(const auto& p:bx){
if((ao&255)==0&&(sec()>aX||aj.size()>680000||net.size()>240000))return;
net[ao].begin=int(aj.size());int forced=-1;for(int j=0;j<due;++j)if(!p.de[zT[j]]){
if(forced>=0){forced=-2;break;}forced=zT[j];
}int branches=0;if(forced!=-2)for(int u:zT){if(forced>=0&&Hi[u]>k)break;
if(p.de[u]||(cf[u]&~p.de).any())continue;
if(++branches>30)return;
Set add=p.de;add.set(u);
uint64_t key=p.key^hashes[u];int h=key&65535;
while(cL[h]==k&&bi[table[h]].de!=add)h=(h+1)&65535;
if(cL[h]!=k){if(bi.size()>=25000)return;
cL[h]=k;table[h]=int(bi.size());bi.push_back({add,key});
net.push_back({net[ao].tok+job[u].tok,INF,0,0});
}aj.push_back({u,startNext+table[h],net[ao].tok*job[u].fee,0});
}net[ao].end=int(aj.size());++ao;
}if(bi.empty())return;bx.swap(bi);
}if(sec()<aX&&bx.size()==1)solveNetwork(net,aj,aX,false,true);
}struct ae{int start,leftEnd,rightStart,end;
};struct ag{Seq seq;short pos[Max]{};struct Prefix{int tok,fee;
ad operator-(Prefix b)const{return{tok-b.tok,fee-b.fee};}
}cg[Max]{};ag()=default;Sol value;double zM=0;I64 cap;
explicit ag(Seq bN):seq(move(bN)),value(aZ(seq)),cap(aB){rebuild(0,n);
}void rebuild(int l,int r){for(int k=l;k<r;++k){int u=seq[k];pos[u]=k;
cg[k+1]={cg[k].tok+int(job[u].tok),cg[k].fee+int(job[u].fee)};
}
}int at(int i)const{return i>=0&&i<n?seq[i]:n;}bool legal(ae m)const{if(bh)return true;
auto[a,b,c,d]=m;if(b==c){if(b-a<=d-b){for(int i=a;i<b;i++){int u=seq[i];
if(i+d-b>Hi[u])return false;
for(int v:cd[u])if(unsigned(pos[v]-b)<unsigned(d-b))return false;
}for(int i=b;i<d;i++)if(i-b+a<Lo[seq[i]])return false;
}else{for(int i=b;i<d;i++){int u=seq[i];if(i-b+a<Lo[u])return false;
for(int v:pre[u])if(unsigned(pos[v]-a)<unsigned(b-a))return false;
}for(int i=a;i<b;i++)if(i+d-b>Hi[seq[i]])return false;
}return true;
}for(int i=a;i<b;++i){int u=seq[i];if(i+d-b>Hi[u])return false;
for(int v:cd[u])if(pos[v]>=b&&pos[v]<d)return false;
}for(int i=c;i<d;++i){int u=seq[i];if(i-(c-a)<Lo[u])return false;
for(int v:pre[u])if(pos[v]>=b&&pos[v]<c)return false;
}int shift=(d-c)-(b-a);if(shift>0){for(int k=b;k<c;++k)if(k+shift>Hi[seq[k]])return false;
}else if(shift<0){for(int k=b;k<c;++k)if(k+shift<Lo[seq[k]])return false;
}return true;
}double test(ae m,double zS,Sol& da,bool knownLegal=false,double draw=0,double zc=0)const{
auto[a,b,c,d]=m;if(a<0||d>n||a>=b||b>c||c>=d)return zS;
if(!bh&&(a+d-b>Hi[seq[a]]||a<Lo[seq[c]]))return zS;
I64 aQ=0;if(!be){
aQ=bf(cg[b]-cg[a],cg[d]-cg[b]);if(b!=c)aQ+=bf(cg[c]-cg[b],cg[d]-cg[c]);
}I64 aw=value.aw+aQ;if(aw>cap)return zS;
int bm=at(a-1),cS=at(d),x=seq[a],y=seq[b-1],u=seq[c],v=seq[d-1];
I64 z=I64(zV[bm][u])+zV[y][cS]-zV[bm][x]-zV[v][cS];if(b==c)z+=zV[v][x]-zV[y][u];else{
int f=seq[b],l=seq[c-1];z+=I64(zV[v][f])+zV[l][x]-zV[y][f]-zV[l][u];
}ac aU{int((z+4096)>>13),int((z+4096)&8191)-4096};double charge=aQ*br+rho*aU.ct;
if(aw>aB||value.aw>aB)
charge+=zM*br*(max(0LL,aw-aB)-max(0LL,value.aw-aB));
if(draw)zS=zc*log(draw);
int ao=Q+value.aj.bj;double bk=0;if(aU.bj){if(ao>0&&ao+aU.bj>0){double r=double(aU.bj)/ao;
if(r-charge<=zS)return draw?-1e50:zS;
bk=log1p(r);
}else bk=aU.bj>0?250.:-250.;
}double deltaScore=bk-charge;
if(deltaScore<=zS||(!knownLegal&&!legal(m)))return draw?-1e50:zS;
da={aw,value.aj+aU};
return deltaScore;
}void inherit(const ag& src,ae m,Sol da){auto[a,b,c,d]=m;seq.resize(n);
const int*y=src.seq.data();int*x=seq.data();memcpy(x,y,a*sizeof(*x));
memcpy(x+a,y+c,(d-c)*sizeof(*x));if(c>b)memcpy(x+a+d-c,y+b,(c-b)*sizeof(*x));
memcpy(x+a+d-b,y+a,(b-a)*sizeof(*x));memcpy(x+d,y+d,(n-d)*sizeof(*x));
memcpy(pos,src.pos,n*sizeof(*pos));memcpy(cg,src.cg,(a+1)*sizeof(*cg));
memcpy(cg+d+1,src.cg+d+1,(n-d)*sizeof(*cg));rebuild(a,d);value=da;cap=src.cap;zM=src.zM;
if(value.beats(au)||value.aw<aE.aw)bs(seq);
}void apply(ae m,Sol da){auto[a,b,c,d]=m;auto begin=seq.begin();if(b==c){
int tmp[Max],*x=seq.data()+a;int l=b-a,h=d-b;if(l<=h){
memcpy(tmp,x,l*sizeof(int));memmove(x,x+l,h*sizeof(int));memcpy(x+h,tmp,l*sizeof(int));
}else{
memcpy(tmp,x+l,h*sizeof(int));memmove(x+h,x,l*sizeof(int));memcpy(x,tmp,h*sizeof(int));
}
}else if(b-a==d-c)swap_ranges(begin+a,begin+b,begin+c);else{rotate(begin+a,begin+c,begin+d);
rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}rebuild(a,d);value=da;if(value.beats(au)||value.aw<aE.aw)bs(seq);
}void aT(double aX,int sweeps){cap=max(aB,value.aw);zM=value.aw>aB?1e9:0;Seq anchors(n);
iota(anchors.begin(),anchors.end(),0);const int zG[]={1,2,3,1,4,6,8,2};
for(int bU=0;bU<sweeps&&sec()<aX;++bU){int len=zG[bU%8];
for(int k=n-1;k>0;--k)swap(anchors[k],anchors[rnd(k+1)]);
for(int i:anchors){int end=i+len;
if(end>n)continue;
if((i&15)==0&&sec()>=aX)return;
double zS=1e-13;Sol da;ae aq{};
auto consider=[&](ae m){Sol dd;double d=test(m,zS,dd);if(d>zS){zS=d;aq=m;da=dd;
}
};int lo=Lo[seq[i]],hi=Hi[seq[end-1]]-len+1;for(int j=i-1;j>=lo;--j){
if(Hi[seq[j]]<j+len)break;
consider({j,i,i,end});
}for(int j=i+1;j<=hi;++j){if(Lo[seq[j+len-1]]>j-1)break;consider({i,end,end,j+len});
}if(len<=3){for(int j=end+1;j<=hi;++j)
if(Lo[seq[j]]<=i)consider({i,end,j,j+len});
}if(aq.end){apply(aq,da);cap=max(aB,value.aw);
}
}
}
}
};vector<int>bP[Max],inE[Max];void rankEdges(){int cH=0;for(int i=0;i<n;i++)cH+=Hi[i]-Lo[i];
pr=cH>=70*n&&n>50&&sec()<1.14;if(pr&&!be&&aB>=aE.aw&&aB-aE.aw<=aB/82)
rate=clamp(.047*aB/(aB-aE.aw+.001*aB),1.,32.);
double zL=max(1.,Q+88000.*(n-1));
if(au.aw<=aB)zL=max(zL*.8,double(Q+au.aj.bj));
Seq s=cY;
sort(s.begin(),s.end(),[](int i,int j){return bf(job[i],job[j])>0;});int loc[Max];
ad cum[Max];for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+job[s[i]];}
static float zQ[Max][Max];for(int i=0;i<n;i++)for(int j=0;j<n;j++){
double z=rho*arc[i][j].ct-arc[i][j].bj/zL;if(!be){
ad p=job[i]+job[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);int l=a+1,h=b;while(l<h){
int k=(l+h)/2;if(bf(job[s[k]],p)>0)l=k+1;else h=k;
}I64 d=bf(job[s[a]],cum[l]-cum[a+1])+bf(cum[b]-cum[l],job[s[b]]);
if(loc[i]>loc[j])d+=bf(job[j],job[i]);
z+=d*br*.95*rate;
}zQ[i][j]=z;
}if(pr){auctions([&](int i,int j){
return cf[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(cP[i]&cf[j]).any()?0.:-double(zQ[i][j]);},be?.34:.64,15,sec()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)zQ[i][j]+=.82*(zI[0][i]+zI[1][j]);
}for(int u=0;u<n;++u)for(bool backward:{false,true}){vector<pair<double,int>>cm;
for(int v=0;v<n;++v)if(u!=v){int i=backward?v:u,j=backward?u:v;
if(cf[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(cP[i]&cf[j]).any())continue;
cm.emplace_back(zQ[i][j],v);
}int count=min(18,int(cm.size()));partial_sort(cm.begin(),cm.begin()+count,cm.end());
auto& list=backward?inE[u]:bP[u];list.clear();
for(int k=0;k<count;k++)list.push_back(cm[k].second);
}
}ae propose(const ag& bW){int i=rnd(n),j=0;unsigned bt=rnd(16);if(bt<8){int u=bW.seq[i];
bool rev=bt&1;const auto& wanted=rev?inE[u]:bP[u];if(wanted.empty())return{};
int rank=min(rnd(wanted.size()),rnd(wanted.size()));j=bW.pos[wanted[rank]];if(rev)swap(i,j);
if(j==i+1)return{};
int len=1;if(bt>=2)len+=rnd(bt>=6?min(33,n):7);if(rnd(2)){
if(j>i)return{i+1,j,j,min(n,j+len)};
return{j,min(i,j+len),min(i,j+len),i+1};
}if(j>i)return{max(0,i+1-len),i+1,i+1,j};int cI=max(j+1,i+1-len);return{j,cI,cI,i+1};
}if(bt>=13)j=rnd(n);else{int ck=min(n,bt<11?13:49);j=i+rnd(2*ck+1)-ck;if(j<0||j>=n)return{};
}if(i==j)return{};if(i>j)swap(i,j);int cH=j+1-i;
if(bt==8||bt==11||bt==13)return{i,i+1,j,j+1};
if(bt==9||bt==12||bt==14){
int left=1+rnd(min(cH/2,8));int right=rnd(2)?left:1+rnd(min(cH-left,8));
return{i,i+left,j+1-right,j+1};
}int len=1+rnd(min(cH-1,12));int k=rnd(2)?i+len:j+1-len;return{i,k,k,j+1};
}void heatMove(ag& r,double cU){int i=rnd(n);int len=1;
if(rnd(3))len+=rnd(min(n-i,rnd(3)?4:14));
int e=i+len;const Seq& seq=r.seq;int lo=0,hi=n-len;
for(int j=i;j<e;++j){int u=seq[j];lo=max(lo,Lo[u]-(j-i));hi=min(hi,Hi[u]-(j-i));
for(int p:pre[u])if(r.pos[p]<i)lo=max(lo,r.pos[p]+1);
for(int s:cd[u])if(r.pos[s]>=e)hi=min(hi,r.pos[s]-len);
}if(lo==i&&hi==i)return;const int x=seq[i],y=seq[e-1];
const double slope=1./max(1,Q+r.value.aj.bj);auto aW=[&](int a,int b){
int e=zV[a][b];return(e>>13)*slope-(e&8191)*rho;
};auto insert=[&](int a,int b){return aW(a,x)+aW(y,b)-aW(a,b);
};ad load=r.cg[e]-r.cg[i];double cC[Max];I64 zb=r.cap-r.value.aw;
cC[i]=insert(r.at(i-1),r.at(e));double aq=cC[i];for(int j=i-1;j>=lo;--j){int u=seq[j];
if(Hi[u]<j+len){lo=j+1;break;}I64 aJ=bf(r.cg[i]-r.cg[j],load);
cC[j]=aJ<=zb?insert(r.at(j-1),u)-aJ*br:-1e80;aq=max(aq,cC[j]);
}for(int j=i+1;j<=hi;++j){int u=seq[j+len-1];if(Lo[u]>j-1){hi=j-1;break;}
I64 aJ=bf(load,r.cg[j+len]-r.cg[e]);cC[j]=aJ<=zb?insert(u,r.at(j+len))-aJ*br:-1e80;
aq=max(aq,cC[j]);
}if(lo==hi)return;double sum=0;for(int j=lo;j<=hi;++j){
if(cC[j]+9*cU>aq)sum+=exp((cC[j]-aq)/cU);
cC[j]=sum;
}int j=lower_bound(cC+lo,cC+hi+1,cu()*sum)-cC;if(j==i||j>hi)return;
ae m=j<i?ae{j,i,i,e}:ae{i,e,e,j+len};Sol da;if(r.test(m,-1e50,da,true)>-1e50)r.apply(m,da);
}void aI(Seq a,Seq b,bool am,double aX){if(a==b||sec()>=aX)return;
if(am){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}int ia[Max],ib[Max];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}struct Pair{int x,y;};
vector<Pair>bx(1,{0,0}),next;vector<af>net;vector<ab>aj;net.reserve(12*n);aj.reserve(20*n);
net.push_back({0,INF,0,0});int index[Max]={},at=0;for(int k=0;k<n;++k){
if((k&15)==0&&sec()>=aX)return;
int bL=net.size();next.clear();for(auto entry:bx){
int x=entry.x,y=entry.y;net[at].begin=int(aj.size());auto extend=[&](int u){
int pos=am?n-1-k:k;if(pos<Lo[u]||pos>Hi[u])return;int i=x,j=y;
while(i<n&&(a[i]==u||ib[a[i]]<y))++i;
while(j<n&&(b[j]==u||ia[b[j]]<x))++j;
ad cN=job[u];
if(am)swap(cN.tok,cN.fee);
if(index[i]<bL){index[i]=int(net.size());
net.push_back({net[at].tok+cN.tok,INF,0,0});next.push_back({i,j});
}aj.push_back({u,index[i],net[at].tok*cN.fee,0});
};extend(a[x]);if(a[x]!=b[y])extend(b[y]);net[at++].end=int(aj.size());
}if(next.empty())return;bx.swap(next);
}solveNetwork(net,aj,aX,am);
}void bridge(ag& r,double cU){int k=rnd(n),u=r.seq[k];bool am=rnd(2);
const auto& adj=am?inE[u]:bP[u];if(adj.empty())return;
int v=adj[min(rnd(adj.size()),rnd(adj.size()))],j=r.pos[v];if(am)swap(k,j);if(j==k+1)return;
ae aq{};Sol cb;double bA=cU*log(cu());auto bK=[&](ae m){Sol val;double d=r.test(m,bA,val);
if(d>bA){bA=d;aq=m;cb=val;}
};if(k<j){int i=k+1;int maxLeft=min(j-i,Hi[r.seq[i]]-i);if(Lo[r.seq[j]]<=i&&maxLeft>=1){
int a=min(8,j-i),b=min({8,n-j,maxLeft});for(int s=1;s<=b;++s){
if(Lo[r.seq[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){if(j+s-t>Hi[r.seq[i]])continue;
bK({i,i+t,j,j+s});
}
}
}for(int h=1;h<=min(11,i);++h)bK({i-h,i,i,j});
}else{for(int h=1;h<=min(14,(k-j+2)/2);++h){bK({j,j+h,j+h,k+1});
if(k+1-j!=2*h)bK({j,k+1-h,k+1-h,k+1});
}
}if(aq.end)r.apply(aq,cb);
}void anneal(ag& cx,double aX,int ca){double begin=sec();if(aX<=begin)return;
bool cX=!be&&aE.aw>=aB-aB/200;double bn=(ca%3==0?.15:ca%3==1?.075:.24)/n;if(be&&bh)bn*=.48;
if(!be&&bh&&!ca)bn=.094/n;
if(!cX&&!be&&ca)bn=(ca%3==1?.054:ca%3==2?.082:.117)/n;
double nextJoin=.15;Seq zD=cx.seq;cx.cap=cX&&ca%3!=0?aB+aB/500:aB;for(;;){
double t=(sec()-begin)/(aX-begin);if(t>=1.)break;
double cU=bn*exp((cX||be?-4.35:ca?-1.55:-2.15)*t);if(t>nextJoin&&!bh&&!cX){Seq au=ans;
aI(au,cx.seq,ca&1,min(aX,sec()+.006));aI(zD,cx.seq,!(ca&1),min(aX,sec()+.006));zD=cx.seq;
nextJoin+=.16;
}cx.zM=5+200*t*t*t;if(t>.83&&cx.value.aw>aB)cx=ag(ans);if(t>.83)cx.cap=aB;if(!cX&&!be){
for(int k=0;k<100;++k)bridge(cx,cU*.87);
int moves=bh?10:52;
for(int k=0;k<moves;++k)heatMove(cx,cU*.92);
}for(int cN=0,cZ=cX||be?1024:448;cN<cZ;++cN){ae move=propose(cx);if(!move.end)continue;
Sol da;if(cx.test(move,-1e50,da,false,cu(),cU)>-1e50)cx.apply(move,da);
}
}
}Seq frontier(Seq ref,int ck,int dj,bool cr,double fee,
double av,double aX,bool optimize=false){using aa=uint64_t;
if(sec()>=aX||int(ref.size())!=n)return{};
if(cr)reverse(ref.begin(),ref.end());
int loc[Max],rel[Max],due[Max];for(int i=0;i<n;++i){int u=ref[i];loc[u]=i;
rel[u]=max(i-ck,cr?n-1-Hi[u]:Lo[u]);due[u]=min(i+ck,cr?n-1-Lo[u]:Hi[u]);
}double zL=max(1,Q+au.aj.bj);auto worth=[&](int u,int v){const ac& e=cr?arc[v][u]:arc[u][v];
return n*(e.bj/zL-rho*e.ct);
};double row[Max]={},col[Max]={};for(int cN=0;cN<(optimize?4:8)&&av>0;++cN){for(int a=0;a<=n;++a){
double first=-1e10,second=-1e10;int left=a==n?0:max(0,loc[a]-2*ck-1);
int right=a==n?n:min(n,loc[a]+2*ck+2);for(int j=left;j<=right;++j){int b=j==right?n:ref[j];
if(a==b)continue;
int u=(cN&1)?b:a,v=(cN&1)?a:b;if(u==n){if(rel[v])continue;}
else if(v==n){if(due[u]<n-1)continue;}else if(rel[u]+1>due[v]||due[u]+1<rel[v]||
(cr?cf[v][u]:cf[u][v]))continue;
double z=worth(u,v)-((cN&1)?row[u]:col[v]);
if(z>first){second=first;first=z;}else if(z>second)second=z;
}if(first>-1e9)(cN&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}vector<double>cn((n+1)*(n+1));for(int u=0;u<=n;++u)for(int v=0;v<=n;++v)
cn[u*(n+1)+v]=worth(u,v)-av*(row[u]+col[v]);
struct Trace{int u,ci;};
struct End{double cA;int u,ci;};struct Group{aa bE;End aq,bO;};vector<Trace>history;
history.reserve(2*dj*n);vector<Group>zR,next;const End empty{-1e80,n,-1};
zR.push_back({(aa(1)<<ck)-1,{0,n,-1},empty});int size=1;while(size<dj*(4*ck+8))size*=2;
vector<int>slot(size,-1),cL(size,-1);vector<aa>keys(size);next.reserve(dj*(ck+2));
vector<af>net;vector<ab>aj;struct Proposal{int from,u,aF;};vector<Proposal>list;
vector<int>za;int baseLayer=0;if(optimize){net.reserve(n*dj+1);net.push_back({0,INF,0,0});
aj.reserve(min(650000,n*dj*4));list.reserve(dj*(ck+2));za.resize(dj*(ck+2)+1);
}const double unit=(cr?-1.:1.)*n*fee*br;for(int k=0;k<n;++k){
if((k&3)==0&&sec()>=aX)return{};
int left=k-ck,right=min(n-1,k+ck);
aa bH[64]={},aO[64]={},released=0;aa full=(aa(1)<<(right-left+1))-1;
for(int j=max(left,0);j<=right;++j){int u=ref[j],p=j-left;if(rel[u]<=k)released|=aa(1)<<p;
aO[max(0,due[u]-k)]|=aa(1)<<p;for(int a:(cr?cd[u]:pre[u]))
if(loc[a]>=left)bH[p]|=aa(1)<<(loc[a]-left);
}int dueAt[64],events=0;for(int d=0;d<ck;d++){if(aO[d])dueAt[events++]=d;
if(d)aO[d]|=aO[d-1];
}// 用一小部分父状态估计入围分值，始终保留当前解的前缀。
double gate=-1e80;
next.clear();list.clear();for(const Group& g:zR){
if(!optimize && &g-zR.data()==dj/8 && int(next.size())>dj/3){
 static double sample[20000];
 for(int i=0;i<int(next.size());i++)sample[i]=next[i].aq.cA;
 int h=dj/5;nth_element(sample,sample+h,sample+next.size(),greater<double>());
 gate=sample[h]-.05;
}
aa remaining=full&~g.bE;
aa ah=remaining&released;if(!(g.bE&1))ah&=1;for(int ev=0;ev<events&&ah;++ev){
int d=dueAt[ev];aa zW=remaining&aO[d];if(__builtin_popcountll(zW)>=d+1){ah&=zW;break;}
}if(!ah)continue;const double*a=&cn[g.aq.u*(n+1)];const double*b=&cn[g.bO.u*(n+1)];
ad crossed;while(ah){int p=__builtin_ctzll(remaining);int u=ref[left+p];aa bit=aa(1)<<p;
remaining^=bit;if(ah&bit){ah^=bit;if(!(bH[p]&~g.bE)){double s=g.aq.cA+a[u],t=g.bO.cA+b[u];
double value=max(s,t)-unit*bf(crossed,job[u]);if(k==n-1)value+=cn[u*(n+1)+n];
if(value<gate&&((g.bE|bit)>>1)!=((aa(1)<<ck)-1)){crossed=crossed+job[u];continue;}
End end{value,u,s>=t?g.aq.ci:g.bO.ci};aa aF=(g.bE|bit)>>1;
int h=int((aF*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while(cL[h]==k&&keys[h]!=aF)h=(h+1)&(size-1);
if(cL[h]!=k){cL[h]=k;keys[h]=aF;
slot[h]=int(next.size());next.push_back({aF,end,empty});
}else{auto& e=next[slot[h]];if(end.cA>e.aq.cA){e.bO=e.aq;e.aq=end;}
else if(end.cA>e.bO.cA)e.bO=end;
}if(optimize)list.push_back({baseLayer+int(&g-zR.data()),u,slot[h]});
}
}crossed=crossed+job[u];
}
}if(next.empty())return{};int generated=next.size();if(int(next.size())>dj){
nth_element(next.begin(),next.begin()+dj,next.end(),
[](const Group& a,const Group& b){return a.aq.cA>b.aq.cA;});{
aa reference=(aa(1)<<ck)-1;
int hash=int((reference*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while(cL[hash]==k&&keys[hash]!=reference)hash=(hash+1)&(size-1);
if(cL[hash]==k)for(int i=dj;i<int(next.size());++i)if(next[i].bE==reference){
swap(next[i],next[dj-1]);break;
}
}next.resize(dj);
}if(optimize){int bL=net.size();net.resize(bL+next.size(),{0,INF,0,0});
fill_n(za.begin(),generated,-1);for(int i=0;i<int(next.size());++i){aa key=next[i].bE;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while(cL[h]==k&&keys[h]!=key)h=(h+1)&(size-1);
if(cL[h]!=k)return{};
za[slot[h]]=bL+i;
}int it=0;for(int j=baseLayer;j<bL;++j){af& bI=net[j];bI.begin=aj.size();
for(;it<int(list.size())&&list[it].from==j;++it){const auto& x=list[it];int to=za[x.aF];
if(to<0)continue;
int u=x.u;ad cN=job[u];if(cr)swap(cN.tok,cN.fee);net[to].tok=bI.tok+cN.tok;
aj.push_back({u,to,bI.tok*cN.fee,0});
}bI.end=aj.size();
}baseLayer=bL;if(aj.size()>850000)return{};
}for(auto& g:next){auto save=[&](End& e){history.push_back({e.u,e.ci});
e.ci=int(history.size())-1;
};save(g.aq);if(g.bO.cA>-1e75)save(g.bO);
}zR.swap(next);
}Seq bW;for(int i=zR[0].aq.ci;i>=0;i=history[i].ci)bW.push_back(history[i].u);
if(!cr)reverse(bW.begin(),bW.end());
bs(bW);if(optimize&&sec()<aX)solveNetwork(net,aj,aX,cr);
return bW;
}void bandSearch(Seq ao,int w,double aX){if(sec()>=aX||ao.empty())return;vector<af>net;
vector<ab>aj;net.reserve(65536);aj.reserve(230000);net.push_back({0,INF,0,0});
vector<int>masks(1,(1<<w)-1),next;vector<int>lookup(1<<(2*w),-1);int di[Max],zK[Max];
for(int k=0;k<n;++k)di[ao[k]]=k;
int startLayer=0;for(int k=0;k<n;++k){
if((k&7)==0&&sec()>=aX)return;
int left=k-w,right=min(k+w,n-1);
for(int j=max(0,left);j<=right;++j){int u=ao[j];int bE=0;
for(int p:pre[u])if(di[p]>=left)bE|=1<<(di[p]-left);
zK[j-left]=bE;
}int nextLayer=net.size();next.clear();unsigned ah=0;for(int i=max(0,left);i<=right;++i){
int u=ao[i];if(Lo[u]<=k&&k<=Hi[u])ah|=1u<<(i-left);
}for(int bE:masks){int id=startLayer++;net[id].begin=aj.size();I64 tok=net[id].tok;
unsigned bM=(bE&1)?ah&~bE:ah&1;for(;bM;bM&=bM-1){int j=__builtin_ctz(bM);
if(zK[j]&~bE)continue;
int u=ao[left+j],aF=(bE|(1<<j))>>1;
if(w>5&&__builtin_popcount(unsigned(aF)>>w)>(w==7?2:1))continue;
if(lookup[aF]<nextLayer){
lookup[aF]=net.size();net.push_back({tok+job[u].tok,INF,0,0});next.push_back(aF);
}aj.push_back({u,lookup[aF],tok*job[u].fee,0});
}net[id].end=aj.size();
}masks.swap(next);if(aj.size()>800000||masks.empty())return;
}solveNetwork(net,aj,aX);
}void remix(const Seq& bW,double aX,int rounds){Seq bB[2];int run=1+rnd(6),cG=0;
for(int u:bW){if(!rnd(run))cG^=1;bB[cG].push_back(u);
}interleave(bB[0],bB[1],aX,rounds);
}void rescue(double aX){for(int k=0;k<90&&sec()<aX&&au.aw>aB;++k){bool back=k%2,unique;
auto& net=back?pre:cd;for(int u:cY){auto& aj=net[u];
for(int i=int(aj.size())-1;i>0;--i)swap(aj[i],aj[rnd(i+1)]);
}Seq bW=contract(cover(back),back,unique);bs(bW);if(au.aw>aB)bs(cz(bW,back,0));
}for(int it=0;au.aw>aB&&sec()<aX;++it){if(!al.empty()){ag work(al);
work.aT(min(aX,sec()+.08),12);if(au.aw>aB)bandSearch(al,4,aX);if(au.aw>aB&&sec()<aX)
frontier(al,14+it%3*5,160,it%2,1e11,0.,min(aX,sec()+.25),true);
if(au.aw<=aB)return;
for(int t=0;t<4&&sec()<aX;++t)remix(al,aX,0);
}if(au.aw<=aB)return;Seq bT(n,-1);bool back=it%2,unique;for(int u:cY){
auto& bM=back?cd[u]:pre[u];if(!bM.empty())bT[u]=bM[rnd(bM.size())];
}Seq bW=contract(bT,back,unique);bs(bW);for(int dir=0;dir<2;++dir){Seq da=cz(bW,dir,0);
bs(da);if(au.aw<=aB)return;if(!da.empty()&&sec()<aX){ag repair(da);
repair.aT(min(aX,sec()+.04),8);
}
}
}
}Seq bundles(const Seq& reference,double jitter,bool inverse){struct Block{Seq bW;
int rel,due;double aD;bitset<Max>in,prev,next;
};vector<Block>ax(n);int bQ[Max],location[Max];for(int k=0;k<n;++k){int u=reference[k];
bQ[u]=u;location[u]=k;auto& b=ax[u];b.bW={u};b.rel=Lo[u];b.due=Hi[u];
b.prev=cf[u];b.next=cP[u];b.in.set(u);b.aD=k;
}auto profit=[&](int u,int v){
return n*(arc[u][v].bj/max(1.,Q+88000.*(n-1))-arc[u][v].ct*rho);
};vector<tuple<double,int,int>>bids;for(int u=0;u<n;++u){const auto& out=bP[u];
for(int v:out){const auto& in=inE[v];if(in.empty())continue;double cA=profit(u,v);
double row=out[0]==v&&out.size()>1?profit(u,out[1]):profit(u,out[0]);
double col=in[0]==u&&in.size()>1?profit(in[1],v):profit(in[0],v);double aU=cA-.5*(row+col);
double dh=aU+.27*cA+jitter*(cu()-.5);dh-=.12*abs(location[u]-location[v])/n;
if(dh>.034)bids.emplace_back(-dh,u,v);
}
}sort(bids.begin(),bids.end());for(auto[bid,u,v]:bids){int a=bQ[u],b=bQ[v];if(a==b)continue;
auto& x=ax[a];auto& y=ax[b];int len=x.bW.size(),sz=len+y.bW.size();
if(sz>30||x.bW.back()!=u||y.bW.front()!=v||(x.prev&y.in).any())continue;
auto all=x.in|y.in;
auto pre=(x.prev|y.prev)&~all;auto cd=(x.next|y.next)&~all;if((pre&cd).any())continue;
int lo=max({x.rel,y.rel-len,int(pre.count())});
int hi=min({x.due,y.due-len,n-sz-int(cd.count())});if(lo>hi)continue;for(int z:y.bW)bQ[z]=a;
x.bW.insert(x.bW.end(),y.bW.begin(),y.bW.end());
x.rel=lo;x.due=hi;x.in=all;x.prev=pre;x.next=cd;x.aD+=y.aD;y.bW.clear();
}vector<pair<double,int>>sorted;for(int a=0;a<n;++a){auto& b=ax[a];if(b.bW.empty())continue;
double k=b.aD/b.bW.size();double place=.75*k+.25*(b.rel+b.due+b.bW.size()-1)*.5;
sorted.emplace_back(place,a);
}sort(sorted.begin(),sorted.end());Seq hint;for(auto[t,a]:sorted){auto& bW=ax[a].bW;
hint.insert(hint.end(),bW.begin(),bW.end());
}return cz(hint,inverse,0);
}void chase(double cO,double bn){if(n<6||sec()>=cO)return;double begin=sec();int db=0;
struct Weight{float c;int mark;double gap;};static Weight info[Max][Max];static int cL=0;
double denom=1./max(1,Q+au.aj.bj);double out[Max]={},in[Max]={};auto w=[&](int u,int v){
ac z=arc[u][v];return z.bj*denom-z.ct*rho;
};for(int i=0;i<n;i++){if(!bP[i].empty())out[i]=w(i,bP[i][0]);
if(!inE[i].empty())in[i]=w(inE[i][0],i);
}if(pr)for(int i=0;i<n;i++){out[i]=.095*out[i]+1.81*zI[0][i];in[i]=.095*in[i]+1.81*zI[1][i];
}auto bD=[&](int u,int v){return info[u][v].gap;};
int cH=0;for(int i=0;i<n;i++)cH+=Hi[i]-Lo[i];bool narrow=cH<n*100;
int ready=0;for(int i=0;i<n;i++)ready+=pre[i].empty();bool zZ=!be&&!bh&&ready*7>=n;
double zL=bn/n;int cE[Max]={},turn=0;Seq zR=ans;double prev=au.df();
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){double t=w(i,j);
info[i][j]={float(t),0,i==n||j==n?0.:.5*(out[i]+in[j])-t};
}static float zJ[Max][Max];vector<pair<int,int>>touched;auto cZ=[&](const Seq& a){
double p=0;for(int j=1;j<n;j++)p+=zJ[a[j-1]][a[j]];return p;
};auto reset=[&](){for(auto[u,v]:touched){zJ[u][v]=0;info[u][v].c=w(u,v);}touched.clear();
};auto bump=[&](int k){int u=zR[k-1],v=zR[k];if(!zJ[u][v])touched.push_back({u,v});
zJ[u][v]+=.064/n;info[u][v].c=w(u,v)-zJ[u][v];
};double drift=.029/n,wgt[4]={1,1,1,1};int cK=0,ai=6;ag cv(ans),r;double bR=0;
while(sec()<cO){double rent=0;if(rate>1){prev=cv.value.df()-bR;
rent=(rate-1)*br*clamp(6.2*(cO-sec())/(cO-begin)-.54,0.,1.);
}double bS=bR,nextPaid=0;Seq az;double bC=-1e90;double as=au.df();++db;++cL;int op=0;
double ticket=cu()*accumulate(wgt,wgt+4,0.);while(op<3&&(ticket-=wgt[op])>0)op++;
int aS=4+rnd(ai);double credit=db%5==0?.25:db%5==1?.76:.56;
double floorGap=(db%3==0?.28:.43)/n;bool aH=rnd(2);
double zc=zL*(.3+cu())*(1.25-.82*(sec()-begin)/(cO-begin));bool focus=db%6==0;
int cut=rnd(n+1);if(op==0&&cut){auto& list=bP[cv.at(cut-1)];
if(!list.empty())cut=cv.pos[list[rnd(min(7,int(list.size())))]];
}if(op==3){int l=min(n-1,aS);cut=rnd(n+1-l);if(rnd(2))cut+=l;
}for(int z=op==1?2+rnd(14):0;z>0;--z){int k=1+rnd(n-1);
if(bD(cv.at(k-1),cv.at(k))>bD(cv.at(cut-1),cv.at(cut)))cut=k;
}bool beam=rate>1||((zZ||!narrow)&&rnd(8));if(beam){struct Item{ag r;int zW;double zM;
};struct Pick{ae m;Sol v;int next,who,u,vv;double cA,tax;
};static Item pool[2][7];Item*bx=pool[0],*queue=pool[1];int zA=1;bx[0].zW=cut;bx[0].zM=bR;
double keepOpen=.81+.14*cu();int zB=4+rnd(4);for(int z=0;z<min(aS,17)&&sec()<cO;z++){
Pick top[10];int num=0;double zS=prev-.24/n;double zC=au.df();for(int j=0;j<zA;j++){
auto& bI=bx[j];auto& p=z?bI.r:cv;int k=bI.zW;info[p.at(k-1)][p.at(k)].mark=cL;
double ao=p.value.df()-bI.zM;auto enumerate=[&](auto item){
constexpr int bG=decltype(item)::value;
auto award=[&](int a,int b,int d,int u,int v,I64 aQ,double val){if(val+.3*zc<=zS)return;
val+=.3*zc*cu();if(val<=zS)return;int pos=num;
for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){pos=r;break;}
if(pos<num&&val<=top[pos].cA)return;
int l=p.at(a-1),x=p.seq[a],m=p.seq[b-1],y=p.seq[b],h=p.seq[d-1],t=p.at(d);
ae mv{a,b,b,d};Sol tsol;if(bG!=1&&!p.legal(mv))return;
tsol={p.value.aw+aQ,p.value.aj+arc[l][y]+arc[m][t]+arc[h][x]-arc[l][x]-arc[m][y]-arc[h][t]};
if(tsol.df()>zC+1e-13)val=1e10;
double pen=bI.zM+zJ[l][y]+zJ[m][t]+zJ[h][x]-zJ[l][x]-zJ[m][y]-zJ[h][t];
if(pos==num)num=min(num+1,zB);
while(pos&&top[pos-1].cA<val){top[pos]=top[pos-1];pos--;}
top[pos]={mv,tsol,k==a?d:k==d?a:a+d-b,j,u,v,val,pen};if(num==zB)zS=top[num-1].cA;
};auto push=[&](int a,int b,int d)__attribute__((always_inline)){
if(a<0||d>n||a>=b||b>=d)return;
if constexpr(bG!=1)if(a+d-b>Hi[p.seq[a]]||Lo[p.seq[b]]>a)return;
int l=p.at(a-1),x=p.seq[a],m=p.seq[b-1],y=p.seq[b],h=p.seq[d-1],t=p.at(d);
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;if(info[u][v].mark==cL)return;
I64 aQ=bG==0?0:bf(p.cg[b]-p.cg[a],p.cg[d]-p.cg[b]);if(bG&&p.value.aw+aQ>aB)return;
double q=ao+info[l][y].c+info[m][t].c+info[h][x].c-info[l][x].c-info[m][y].c-info[h][t].c-aQ*br;
double val=q+keepOpen*bD(u,v)-rent*(p.value.aw+aQ-cv.value.aw);award(a,b,d,u,v,aQ,val);
};if constexpr(bG<2){int a[50],b[50],A=0,B=0;bitset<Max>F,G;F.set(k);G.set(k);
auto add=[&](int i,bool left){if(i<0||i>n)return;if(left&&!F[i])a[A++]=i,F.set(i);
if(!left&&!G[i])b[B++]=i,G.set(i);
};int h=z?4:7;for(int s=-h;s<=h;s++)add(k+s,true),add(k+s,false);int l=A,r=B;
if(k)for(int v:bP[p.seq[k-1]]){add(p.pos[v],true);if(A-l>=(z?10:15))break;
}if(k<n)for(int v:inE[p.seq[k]]){add(1+p.pos[v],false);if(B-r>=(z?10:15))break;
}struct Side{int i,l,r;float old,bi;ad off;
};int bw=p.at(k-1),bm=p.at(k);float old=info[bw][bm].c;auto load=[&](int i,bool left){
int l=p.at(i-1),r=p.at(i);
return Side{i,l,r,info[l][r].c,left?info[bw][r].c:info[l][bm].c,p.cg[i]-p.cg[k]};
};auto testPair=[&](const Side& L,const Side& R)__attribute__((always_inline)){
int i=L.i,jj=R.i;int a,b,d;if(k<i&&i<jj)a=k,b=i,d=jj;else if(i<jj&&jj<k)a=i,b=jj,d=k;
else if(jj<k&&k<i)a=jj,b=k,d=i;else return;
if constexpr(bG==0)if(a+d-b>Hi[p.seq[a]]||Lo[p.seq[b]]>a)return;
auto& e=info[L.l][R.r];
if(e.mark==cL)return;
I64 aQ=0;if constexpr(bG==1){aQ=bf(L.off,R.off);
if(p.value.aw+aQ>aB)return;
}double q;if(a==k)q=ao+L.bi+e.c+R.bi-old-L.old-R.old;
else if(d==k)q=ao+e.c+R.bi+L.bi-L.old-R.old-old;else q=ao+R.bi+L.bi+e.c-R.old-old-L.old;
q-=aQ*br;double val=q+keepOpen*e.gap-rent*(p.value.aw+aQ-cv.value.aw);
if(val+.3*zc>zS)award(a,b,d,L.l,R.r,aQ,val);
};Side left[50],right[50];for(int y=0;y<B;y++)right[y]=load(b[y],false);
for(int x=0;x<A;x++){left[x]=load(a[x],true);for(int y=0;y<B;y++)testPair(left[x],right[y]);
}for(int x=l;x<A;x++)for(int t=1;t<=h+1;t++){int v=a[x]+t;
if(v<=n&&!G[v])testPair(left[x],load(v,false));
}for(int y=r;y<B;y++)for(int t=1;t<=h+1;t++){int u=b[y]-t;
if(u>=0&&!F[u])testPair(load(u,true),right[y]);
}
}else{int L=z?7:10;if(k){int cnt=zZ?(z?6:10):(z?10:14);for(int u:bP[p.seq[k-1]]){
int i=p.pos[u];if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}if(k<n){int cnt=zZ?(z?6:10):(z?10:14);for(int u:inE[p.seq[k]]){int i=p.pos[u]+1;
if(i<k)for(int w=1;w<=L;w++){push(i-w,i,k);if(w<4)push(i,k,k+w);}
if(!--cnt)break;
}
}int r=zZ?(z?6:12):(z?13:23);for(int i=1;i<=r;i++)for(int w=1;w<=3;w++){
push(k,k+i,k+i+w);push(k-i-w,k-i,k);if(w<=2)push(k-i,k,k+w);
}
}
};if(zZ&&db%9){int reach=z?(z<3?5:4):8;auto zE=[&](int a,int b,int c,int d){
int l=p.at(a-1),x=p.seq[a],m=p.seq[b-1],f=p.seq[b],w=p.seq[c-1],y=p.seq[c],r=p.seq[d-1],t=p.at(d);
int sh=(d-c)-(b-a);if(sh<0&&(Lo[f]>b+sh||Lo[w]>c-1+sh))return;
if(sh>0&&(Hi[f]<b+sh||Hi[w]<c-1+sh))return;
I64 aQ=bf(p.cg[b]-p.cg[a],p.cg[d]-p.cg[b])+bf(p.cg[c]-p.cg[b],p.cg[d]-p.cg[c]);
if(p.value.aw+aQ>aB)return;
double val=ao+info[l][y].c+info[w][x].c+info[m][t].c+info[r][f].c-info[l][x].c-info[m][f].c-info[w][y].c-info[r][t].c-aQ*br-rent*(p.value.aw+aQ-cv.value.aw);
int next=a,u=l,v=y;double g=bD(l,y);auto update=[&](int i,int j,int index){
double h=bD(i,j);if(h>g)u=i,v=j,next=index,g=h;
};update(w,x,c+sh);update(m,t,d);update(r,f,b+sh);val+=keepOpen*g;
if(val+zc*.27<=zS||info[u][v].mark==cL)return;
val+=zc*.27*cu();if(val<=zS)return;
int pos=num;for(int q=0;q<num;q++)if(top[q].u==u&&top[q].vv==v){pos=q;break;}
if(pos<num&&top[pos].cA>=val)return;
ae mv{a,b,c,d};if(sh>0){
for(int i=b;i<c;i++)if(i+sh>Hi[p.seq[i]])return;
}else if(sh<0){for(int i=b;i<c;i++)if(i+sh<Lo[p.seq[i]])return;
}
Sol exact{p.value.aw+aQ,p.value.aj+arc[l][y]+arc[w][x]+arc[m][t]+arc[r][f]-arc[l][x]-arc[m][f]-arc[w][y]-arc[r][t]};
if(exact.df()>zC+1e-13)val=1e10;
double tax=bI.zM+zJ[l][y]+zJ[w][x]+zJ[m][t]+zJ[r][f]-zJ[l][x]-zJ[m][f]-zJ[w][y]-zJ[r][t];
if(pos==num)num=min(num+1,zB);
while(pos&&top[pos-1].cA<val){top[pos]=top[pos-1];pos--;}
top[pos]={mv,exact,next,j,u,v,val,tax};if(num==zB)zS=top[num-1].cA;
};bitset<Max>cE;struct CutMemo{int right[8],left[8],until[8];
};CutMemo mem[2];for(int rev=0;rev<2;rev++){auto& e=mem[rev];
int o=rev?n-k:k,H=min(reach,n-o);int bH=0,slack=n,far=n;unsigned nearMask=0;
for(int i=0;i<H;i++){int u=p.seq[rev?n-1-o-i:o+i];
int low=rev?n-1-Hi[u]:Lo[u],hi=rev?n-1-Lo[u]:Hi[u];bH=max(bH,low-i);
for(int v:rev?cd[u]:pre[u]){int h=rev?n-1-p.pos[v]:p.pos[v];if(h<o)bH=max(bH,h+1);
}e.right[i]=bH;slack=min(slack,hi-o-i);e.left[i]=i+1+slack;for(int v:rev?pre[u]:cd[u]){
int h=rev?n-1-p.pos[v]:p.pos[v];if(h<=o+i)continue;if(h<o+H)nearMask|=1u<<(h-o);
else far=min(far,h);
}nearMask&=~(1u<<i);e.until[i]=nearMask?o+countr_zero(nearMask):far;
}
}auto extend=[&](int x,int y,bool reverse){if(reverse){int tmp=x;x=n-y;y=n-tmp;}
int D=y-x,maxR=min(reach,n-y),maxL=min(reach,D-1);if(!maxR||!maxL)return;
auto at=[&](int i){return p.seq[reverse?n-1-i:i];};
auto index=[&](int u){return reverse?n-1-p.pos[u]:p.pos[u];};
auto late=[&](int u){return reverse?n-1-Lo[u]:Hi[u];};
auto early=[&](int u){return reverse?n-1-Hi[u]:Lo[u];};
if(early(at(y))>x||late(at(x))<y+1-maxL)return;
int count=0;auto& e=mem[reverse];
if(y==(reverse?n-k:k)){while(count<maxR&&x>=e.right[count])++count;
}else for(int t=y;t<y+maxR;t++){int u=at(t);if(early(u)>t-D)break;bool good=true;
for(int v:reverse?cd[u]:pre[u])if(unsigned(index(v)-x)<unsigned(D)){good=false;break;}
if(!good)break;
count++;
}if(!count)return;int must=x,slack=n;for(int len=1;len<=maxL;len++){int zH;
if(x==(reverse?n-k:k)){if(y>e.until[len-1])continue;zH=min(count,e.left[len-1]-D);
}else{int u=at(x+len-1);slack=min(slack,late(u)-(x+len-1));
for(int v:reverse?pre[u]:cd[u])if(index(v)<y)must=max(must,index(v)+1);
if(must>x+len)continue;
zH=min(count,len+slack-D);
}if(zH<1)continue;unsigned bits=(1u<<zH)-1;if(z)bits&=1u|(7u<<max(0,len-2));while(bits){
int r=1+countr_zero(bits);bits&=bits-1;if(reverse)zE(n-y-r,n-y,n-x-len,n-x);
else zE(x,x+len,y,y+r);
}
}
};auto cb=[&](int i){if(abs(i-k)<2||cE[i])return;cE[i]=true;int x=min(i,k),y=max(i,k);
extend(x,y,false);extend(x,y,true);
};if(k){int m=z?7:14;for(int v:bP[p.seq[k-1]]){cb(p.pos[v]);if(!--m)break;}}
if(k<n){int m=z?7:14;for(int v:inE[p.seq[k]]){cb(1+p.pos[v]);if(!--m)break;}}
for(int t=2;t<=(z?3:7);t++){if(k>=t)cb(k-t);if(k+t<=n)cb(k+t);
}
}if(be)enumerate(integral_constant<int,0>{});
else if(bh)enumerate(integral_constant<int,1>{});else enumerate(integral_constant<int,2>{});
}if(!num)break;zA=num;for(int j=0;j<num;j++){auto& p=top[j];
auto& item=queue[j];item.zW=p.next;item.zM=p.tax;
auto& row=item.r;row.inherit(z?bx[p.who].r:cv,p.m,p.v);
double cA=p.v.df()-p.tax-rent*(p.v.aw-cv.value.aw);
if(cA>max(bC,prev-.16/n)){bC=cA;az=row.seq;nextPaid=p.tax;}
}if(au.df()>as+1e-12)break;swap(bx,queue);
}
}else{r=cv;r.cap=aB+aB/800;r.zM=3;for(int t=0;t<aS&&sec()<cO;t++){ae aq{};Sol da;
double bo=-1e9,aM=-(t?.62:.48)/n;int next=-1;double ci=-1e9,bO=-1e9,cV=-1e9;
Sol ins;int send=0;ae chosen{};double av=.019/n;auto bK=[&](ae m){auto[a,b,c,d]=m;
int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(info[l][u].mark==cL||info[y][q].mark==cL)return;
double aU=info[l][u].c+info[y][q].c-info[l][x].c-info[z][q].c;
if(b==c)aU+=info[z][x].c-info[y][u].c;
else aU+=info[z][r.seq[b]].c+info[r.seq[c-1]][x].c-info[y][r.seq[b]].c-info[r.seq[c-1]][u].c;
ad X=r.cg[b]-r.cg[a],Y=r.cg[c]-r.cg[b],Z=r.cg[d]-r.cg[c];I64 dc=bf(X,Y+Z)+bf(Y,Z);
I64 aw=r.value.aw+dc;if(aw>r.cap)return;
double bj=aU-br*(dc+3*(max(0LL,aw-aB)-max(0LL,r.value.aw-aB)));if(bj<=aM)return;
double weak=-1e8;int carry=-1;
auto check=[&](int i,int j,int k){double val=bD(i,j);if(val>weak){weak=val;carry=k;}};
check(l,u,a);check(y,q,d);if(b==c){if(info[z][x].mark==cL)return;check(z,x,a+d-c);
}else{if(info[z][r.seq[b]].mark==cL||info[r.seq[c-1]][x].mark==cL)return;
check(z,r.seq[b],a+d-c);check(r.seq[c-1],x,a+d-b);
}double zQ=bj+min(floorGap,weak)*credit+zc*cu();Sol v;
if(zQ+av<bo||zQ<=cV||r.test(m,-1e50,v)<=-1e50)return;
if(zQ>ci){
cV=bO;bO=ci;ci=zQ;chosen=m;ins=v;send=carry;
}else if(zQ>bO){cV=bO;bO=zQ;}else cV=zQ;
};const int H=aH?2:rnd(3)?4:9;auto scan=[&](int i){if(i==cut||cE[i]==turn)return;
cE[i]=turn;ci=bO=cV=-1e9;int a=min(cut,i),b=max(cut,i);const int bm=r.at(a-1),cS=r.at(b);
int x=r.seq[a],y=r.seq[b-1];if(b<n&&a>=Lo[cS]){int hi=min({n-b,H,Hi[x]-a});
for(int k=1;k<=hi;k++){if(Lo[r.seq[b+k-1]]>a+k-1)break;bK({a,b,b,b+k});
}
}if(a&&b-1<=Hi[bm]){int hi=min({a,H,a-Lo[x]});for(int k=1;k<=hi;k++){
if(Hi[r.seq[a-k]]<b-k)break;
bK({a-k,a,a,b});
}
}if(b-a>1){int hi=min(b-a-1,H);for(int k=1;k<=hi;k++){
if(b-k>Hi[x]||Lo[r.seq[a+k]]>a)continue;
bK({a,a+k,a+k,b});
}hi=min(hi,b-a-1-hi);for(int k=1;k<=hi;k++){if(a+k-1<Lo[y]||Hi[r.seq[b-k-1]]<b-1)continue;
bK({a,b-k,b-k,b});
}
}if(b<n&&Lo[cS]<=a&&Hi[x]>=b){bK({a,a+1,b,b+1});if(b-a>2&&b+1<n){bK({a,a+2,b,b+2});
if(!aH){bK({a,a+1,b,b+2});bK({a,a+2,b,b+1});}if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){bK({a,a+1,b,b+i});bK({a,a+2,b,b+i});
if(b-a>i){bK({a,a+i,b,b+1});bK({a,a+i,b,b+i});}
}
}
}
}if(ci>-1e8){double bF=ci+min(av,.23*(ci-bO+(aH?0:ci-cV)));if(bF>bo){
bo=bF;aq=chosen;da=ins;next=send;aM=max(aM,bo-av-floorGap*credit-zc);
}
}
};++turn;int rad=narrow?17:aH?7:rnd(4)?21:65;
for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)scan(i);
if(cut){int cnt=aH?9:23;for(int v:bP[r.seq[cut-1]]){scan(r.pos[v]);if(!--cnt)break;}}
if(cut<n){int cnt=aH?9:23;for(int v:inE[r.seq[cut]]){scan(r.pos[v]+1);if(!--cnt)break;}}
if(!aq.end)break;
for(int k:{aq.start,aq.leftEnd,aq.rightStart,aq.end})info[r.at(k-1)][r.at(k)].mark=cL;
auto[a,b,c,d]=aq;auto zM=[&](int k){return zJ[r.at(k-1)][r.at(k)];};
bS-=zM(a)+zM(b)+zM(d)+(b==c?0:zM(c));r.apply(aq,da);
bS+=zM(a)+zM(a+d-c)+zM(d)+(b==c?0:zM(a+d-b));if(au.df()>as+1e-12){break;}
if(t>=1&&r.value.aw<=aB&&r.value.df()-bS>bC&&r.value.df()-bS>prev-.175/n){
bC=r.value.df()-bS;nextPaid=bS;az=r.seq;
}if(r.value.df()<as-1./n)break;cut=next;
}
}if(!bh&&db%87==0)aI(ans,beam?cv.seq:r.seq,rnd(2),cO);bool win=au.df()>as+1e-12;
if(win){cK=0;ai=max(6,ai-2);}else if(++cK%84==0)ai=min(19,ai+3);
wgt[op]=.98*wgt[op]+.02*(win?12:bC>prev?2:.28);if(win||cK>=340){
if(cK>=340||touched.size()>30)reset();
cK=0;zR=ans;cv=ag(ans);bR=cZ(ans);prev=au.df()-bR;
}else if(bC+nextPaid>as-.86/n&&bC>prev+drift*log(cu())){
zR=move(az);prev=bC;bR=nextPaid;cv=ag(zR);
}if(cK&&cK%21==0){for(int z=0;z<1+ai/7;z++){int k=1;double aq=-1e9;for(int x=0;x<25;x++){
int j=1+rnd(n-1),u=zR[j-1],v=zR[j];double s=(.04/n+bD(u,v))/(1+30*n*zJ[u][v]);
if(s>aq){aq=s;k=j;}
}bump(k);
}bR=cZ(zR);prev=cv.value.df()-bR;
}
}reset();
}
// F14 宽窗搜索。进入本阶段时已有可行解。每一轮从当前最优解重新开始。
// mat 是相邻收益的一阶近似，gap 是与两个端点估值之差，tax 是临时惩罚。
// F15 预先计算切口两边的增益和费用差，复用到不同配对。
// 若连续 4100 次没有改善，就把本轮对连接的惩罚减至7%。
void flex(double finish){
 static float mat[Max][Max],gap[Max][Max],tax[Max][Max];
 float den=float(n)/max(1,Q+au.aj.bj);
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
  mat[i][j]=arc[i][j].bj*den-arc[i][j].ct*rho*n;
  gap[i][j]=n*(zI[0][i]+zI[1][j])-mat[i][j];
 }
 double t=sec();if(t>=finish)return;
 ag p(ans);
 int k=rnd(n+1),id=0;
 float scale=n*br;
 constexpr float T=.023,D=.98,noise=.074,step=.017;
 constexpr int cycles=3,h=3,N=14;
 int last=0;
 double recent=au.df();
 static int mark[Max][Max];

 vector<pair<int,int>> mem;
 for(int it=0;sec()<finish;++it){
  float f=(sec()-t)/(finish-t);
  float temp=T*(.4+.6*(1-f*cycles+int(f*cycles)));
  float jitter=noise*temp/T;
  int pass=int(f*cycles);
  if(au.df()>recent+1e-10){last=it;recent=au.df();}
  if(pass!=id||(it-last>=4100)){
   last=it;
   if(pass==id){

    for(auto [u,v]:mem)tax[u][v]*=.07f;

   }else{

   id=pass;p=ag(ans);
   for(auto [u,v]:mem)tax[u][v]=0;
   mem.clear();}
  }

// 逐步调高当前路径中薄弱连接的惩罚，鼓励探索不同的连接。
if(it%12==0){
   for(int q=0;q<3;q++){
    int u=0,v=0;float worst=-1e20;
    for(int j=0;j<24;j++){
     int i=rnd(n+1),a=p.at(i-1),b=p.at(i);
     float s=gap[a][b]-tax[a][b]*2;
     if(s>worst)worst=s,u=a,v=b;
    }
    if(!tax[u][v])mem.emplace_back(u,v);
    tax[u][v]+=step;
   }
  }
  auto weight=[&](int a,int b){return mat[a][b]-tax[a][b];};
  auto weak=[&](int a,int b){return gap[a][b]+tax[a][b];};
  k=rnd(n+1);
  for(int j=0;j<5;j++){
   int i=rnd(n+1);
   if(weak(p.at(i-1),p.at(i))>weak(p.at(k-1),p.at(k)))k=i;
  }
  ag q=p;
  float cur=0,top=-1e20;
  int keep=-1;
  int depth=6+rnd(22);
  static ae chain[64];static Sol sols[64];
  for(int z=0;z<depth;z++){
   int a[80],b[80],A=0,B=0;
   bitset<Max> used[2];
   int l=q.at(k-1),r=q.at(k);
   mark[l][r]=it+1;
   auto left=[&](int i){
    if(i!=k&&!used[0][i]){
     if(!bh&&((i>k&&Lo[q.at(i)]>k)||(i<k&&Hi[q.at(i)]<k-1)))return;
     a[A++]=i;used[0].set(i);
    }
   };
   auto right=[&](int i){
    if(i!=k&&!used[1][i]){
     if(!bh&&((i<k&&Hi[q.at(i-1)]<k-1)||(i>k&&Lo[q.at(i-1)]>k)))return;
     b[B++]=i;used[1].set(i);
    }
   };
   for(int j=max(0,k-h);j<=min(n,k+h);j++){left(j);right(j);}
   if(k){int c=0;for(int v:bP[l]){left(q.pos[v]);if(++c>=N)break;}}
   if(k<n){int c=0;for(int u:inE[r]){right(1+q.pos[u]);if(++c>=N)break;}}
   float old=weight(l,r),mx=-1e20,delta=0;
   int next=-1;

// 把三个切口排为 x < y < d，交换 [x,y) 和 [y,d)。
// 两个新连接使用原切口 k 的端点，另一个新连接作为下一步的切口。
// q.legal 检查位移后的时间窗和依赖。每一步都累计真实费用和相邻贡献。
struct Side{int i,u,m;float f;ad d;};
   auto read=[&](int i,bool a){
    int u=q.at(i-1),m=q.at(i);
    return Side{i,u,m,(a?weight(l,m):weight(u,r))-weight(u,m),q.cg[i]-q.cg[k]};
   };
   auto test=[&](Side X,Side Y)__attribute__((always_inline)){
    int i=X.i,j=Y.i;
    int x,y,d;
    if(k<i&&i<j)x=k,y=i,d=j;else if(i<j&&j<k)x=i,y=j,d=k;
    else if(j<k&&k<i)x=j,y=k,d=i;else return;
    int u=X.u,v=Y.m,m=X.m,o=Y.u;
    if(!bh&&(x+d-y>Hi[q.seq[x]]||Lo[q.seq[y]]>x))return;
    if(mark[u][v]==it+1)return;
    I64 dc=be?0:bf(X.d,Y.d);
    if(q.value.aw+dc>aB)return;
    float gain=X.f+Y.f+weight(u,v)-old-dc*scale;
    float score=gain+D*weak(u,v);
    if(score+jitter<=mx)return;
    score+=jitter*cu();if(score<=mx)return;
    ae mv{x,y,y,d};if(!q.legal(mv))return;
    Sol s{q.value.aw+dc,q.value.aj+arc[l][m]+arc[o][r]+arc[u][v]-arc[l][r]-arc[u][m]-arc[o][v]};
    if(s.beats(au))score=1e10;
    mx=score;delta=gain;chain[z]=mv;sols[z]=s;
    next=k==x?d:k==d?x:x+d-y;
   };
   Side rightSide[64];
   for(int t=0;t<B;t++)rightSide[t]=read(b[t],false);
   for(int t=0;t<A;t++){
    int i=a[t];auto X=read(i,true);
    for(int j=0;j<B;j++)test(X,rightSide[j]);
    for(int j=i+1;j<=min(i+h,n);j++)if(!used[1][j])test(X,read(j,false));
   }
   for(int t=0;t<B;t++)for(int i=max(0,b[t]-h);i<b[t];i++)if(!used[0][i])test(read(i,true),rightSide[t]);
   if(next<0)break;
   k=next;cur+=delta;q.apply(chain[z],sols[z]);
   if(mx>1e9){keep=z;top=1e9;break;}
   if(cur>top)top=cur,keep=z;
   if(cur<-.96)break;
  }

// 一条搜索链只回放到累计近似增益最大的前缀。
// 即使临时路径变差，原评分函数选出的全局最优可行解也会保留。
if(keep>=0&&top>temp*log(cu())){
   for(int z=0;z<=keep;z++)p.apply(chain[z],sols[z]);

  }
  if(p.value.df()<au.df()-2.5/n)p=ag(ans);
 }
}
void search(){if(zF()){doneDP=true;return;}const double hard=bA-.015;
double aY=min(hard,max(sec()+.75,bA*.35));if(!bh)exactLayers(min(hard*.2,sec()+.11));
if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];
if(range<=n*75&&!bh)aY=hard-.02;
if(range>=n*95&&(bh||be))aY=min(aY,sec()+.61);
if(au.aw>aB)rescue(hard);
if(au.aw>aB||sec()>=aY)return;
rankEdges();if(bh){
bs(matching(max(1.,Q+91000.*(n-1)),0.,0.,aY*.28));if(be){
for(int t=0;t<3&&!doneDP&&sec()<aY*.30;++t){int denom=max(1,Q+au.aj.bj);
bs(matching(denom,0.,0.,min(aY*.30,sec()+.29)));if(Q+au.aj.bj==denom)break;
}
}
}if(doneDP)return;ag greedy(ans);greedy.aT(min(aY,sec()+.14),16);
if(be&&bh)repairFragments(min(aY,sec()+.65));
int cH=0;for(int u=0;u<n;++u)cH+=Hi[u]-Lo[u];
bool bC=!bh&&cH<75*n;Seq otherParent=al;if(!bh&&aE.aw<aB-aB/200){
for(int cN=0;cN<4&&sec()<aY*.13;++cN){Seq bW=bundles(cN<2?al:ans,.02+cN*.019,cN%2);
if(aZ(bW).aw>aB)continue;
ag cD(bW);bs(bW);cD.aT(min(aY,sec()+.023),5);
aI(ans,cD.seq,cN%2,min(aY,sec()+.012));
}
}double recent=au.df();int cK=0;for(int ca=0;sec()<aY&&(!(pr&&(bh||be))||!ca);++ca){
if(au.df()>recent+1e-8){recent=au.df();cK=0;}else++cK;
if(cK>=5&&sec()>.94&&(n<=68||cH<=9*n))break;
bool cX=!be&&aE.aw>=aB-aB/200;
if(bC&&!cX&&sec()<aY){
// F15 窄窗且费用宽松时，按三个半径轮换，扩大保留状态数量。
// 关闭本轮二次网络重算，在截断时尽量保留当前最优排列的前缀。
int w=13+ca%3*5;int zB=1700;
Seq cD=frontier(ans,w,zB,ca%2,1.,1.04,
min(aY,sec()+.73),false);if(aZ(cD).aw<=aB){ag tune(cD);tune.aT(min(aY,sec()+.03),5);
}
}if(!bh&&sec()<aY&&(!bC||!ca||cX)){int w=cX?5:(ca%3==0?4:ca%3==1?7:9);
bandSearch(ans,w,min(aY,sec()+(cX?.25:.12)));
}if(cX&&!bh&&sec()<aY){int ck=ca%3==0?14:ca%3==1?21:10;int dj=min(520,106000/n);
frontier(ca%3==0?al:ans,ck,dj,ca%2,
max(1.,marginal*(ca%2?.90:1.04)),ca%3==0?.0:.35,
min(aY,sec()+.49),true);
}if(ca&&!bh){double aX=min(aY,sec()+.035);
for(int k=0;k<3&&sec()<aX;++k)remix(ans,aX,cX?10:2);
}if(be&&bh&&ca)repairFragments(min(aY,sec()+.15));Seq old=ans;Seq bW=ans;
if(ca%4==2&&(cX||bh||ca>4)){Seq bO=(!cX&&!bh)?
bundles(al,.1,rnd(2)):cz(al,rnd(2),.6+cu()*2.);Sol v=aZ(bO);if(v.aw<=aB){bs(bO);bW=move(bO);
}else if(cX)bW=al;
}if(ca&&bh&&ca%3==1){Seq bO=matching(max(1,Q+au.aj.bj),be?0.:5.,.02*cu(),min(aY,sec()+.12));
if(aZ(bO).aw<=aB){bs(bO);bW=move(bO);
}
}ag work(move(bW));double slice=clamp(.05+n*.0018,.15,1.0);if(!be&&!cX)slice*=.62;
if(cX)slice*=.83;
if(cX&&!bh)slice*=.45;
if(bC&&!cX)slice*=.12;
double reserve=bh?0.:.10;
anneal(work,min(aY-reserve,sec()+slice),ca);if(!bh&&sec()<aY){double aX=min(aY,sec()+.050);
aI(ans,work.seq,ca&1,aX);aI(ans,otherParent,!(ca&1),aX);aI(ans,old,ca&1,aX);
otherParent=work.seq;
}if(sec()>=aY-reserve-.001&&reserve>0){bandSearch(ans,4,aY);break;
}ag polish(ans);polish.aT(min(aY,sec()+.06),8);
}
}
}int main(){using namespace routing;if(!readProblem())return 0;search();
if(!doneDP&&!settled()&&au.aw<=aB){if(pr&&rate<=1&&(be||bh||count_if(pre,pre+n,[](auto&v){return v.empty();})*3>=n)){chase(.92,.089);flex(4.24);chase(4.28,.089);}else chase(bA-.016,.089);}
if(ans.empty())ans=cY;
for(int i=0;i<n;i++)printf("%d%c",ans[i]+1,i+1==n?'\n':' ');
}
