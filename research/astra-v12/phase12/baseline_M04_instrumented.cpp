#include <bits/stdc++.h>
using namespace std;
#pragma GCC optimize("O3")
namespace routing{using Xq=double;using I64=long long;using Seq=vector<int>;using Clock=chrono::steady_clock;constexpr int zA=501;constexpr I64 INF=(1LL<<61);
constexpr Xq rho=2e-6;const auto start=Clock::now();Xq bA=4.30;Xq yy(){return chrono::duration<Xq>(Clock::now()-start).count();}uint64_t cM=20261208;unsigned rng(){
cM ^=cM>>12;cM ^=cM<<25;cM ^=cM>>27;return(cM*2685821657736338717ULL)>>32;
}int yu(int count){return(uint64_t(rng())*count)>>32;}Xq cu(){return(rng()+0.5)/4294967296.;}struct Reader{char zM[65536];size_t bL=0,size=0;int yL(){if(bL==size){
size=fread(zM,1,sizeof zM,stdin);bL=0;if(!size)return -1;
}return zM[bL++];
}I64 bJ(bool fixed=false){int c=yL();while(c>=0&&c<=' ')c=yL();I64 value=0;while(c>='0'&&c<='9'){value=10*value+c-'0';c=yL();
}if(!fixed)return value;value*=1000;if(c=='.'){int place=100;for(c=yL();c>='0'&&c<='9';c=yL(),place/=10)
value+=place*(c-'0');
}return value;
}
}bq;struct ac{int bj=0,ct=0;ac operator+(ac b)const{return{bj+b.bj,ct+b.ct};}ac operator-(ac b)const{return{bj-b.bj,ct-b.ct};}
};struct ad{I64 xI=0,zh=0;ad operator+(ad b)const{return{xI+b.xI,zh+b.zh};}ad operator-(ad b)const{return{xI-b.xI,zh-b.zh};}
};I64 bf(ad a,ad b){return b.xI*a.zh-a.xI*b.zh;}int n,Q,Lo[zA],Hi[zA];I64 aB,bd;Xq br;ad zu[zA];ac zF[zA][zA];int yb[zA][zA];Seq ye[zA],cd[zA],cY;
bitset<zA>cf[zA],cP[zA];bool bh=true,be=true;struct zB{I64 aw=INF;ac aj;Xq df()const{return log(max(1e-100,Xq(Q+aj.bj)))- aw*br - aj.ct*rho;
}bool beats(const zB& bO)const{if(aw==INF)return false;if(aw>aB||bO.aw>aB)return aw<bO.aw;return df()>bO.df()+1e-13;
}
};zB au,aE;Seq zE,al;bool readProblem(){n=bq.bJ();if(n<1||n>=zA)return false;I64 initial=bq.bJ();aB=bq.bJ();br=1./aB;for(int i=0;i<n;++i){Q+=bq.bJ(true);
zu[i]={bq.bJ(),bq.bJ()};bd+=initial*zu[i].zh+bq.bJ()*zu[i].xI;if(bf(zu[i],zu[0]))be=false;
}for(int i=0;i<n;++i)for(int j=0;j<n;++j)zF[i][j].bj=bq.bJ(true);for(int i=0;i<n;++i)for(int j=0;j<n;++j){auto& e=zF[i][j];e.ct=bq.bJ(true);yb[i][j]=(e.bj<<13)+e.ct;}
int m=bq.bJ();bh=(m==0);while(m--){int u=bq.bJ()-1,v=bq.bJ()-1;cd[u].push_back(v);ye[v].push_back(u);
}vector<int>yU(n);for(int u=0;u<n;++u){Lo[u]=bq.bJ()-1;Hi[u]=bq.bJ()-1;bh &=Lo[u]==0&&Hi[u]==n-1;yU[u]=ye[u].size();if(!yU[u])cY.push_back(u);
}for(int i=0;i<n;++i){if(i>=int(cY.size()))return false;int u=cY[i];Lo[u]=max(Lo[u],int(cf[u].count()));for(int v:cd[u]){cf[v]|=cf[u];cf[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);if(!--yU[v])cY.push_back(v);
}
}for(int i=n-1;i>=0;--i){int v=cY[i];Hi[v]=min(Hi[v],n-1-int(cP[v].count()));for(int u:ye[v]){cP[u]|=cP[v];cP[u].set(v);Hi[u]=min(Hi[u],Hi[v]-1);
}if(Hi[v]<Lo[v])return false;
}return true;
}zB aZ(const Seq& bW){if(int(bW.size())!=n)return{};zB value{bd,{}};I64 context=0;bitset<zA>cE;int bw=n;for(int k=0;k<n;++k){int u=bW[k];
if(u<0||u>=n||cE[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:ye[u])if(!cE[v])return{};
cE.set(u);value.aw+=context*zu[u].zh;context+=zu[u].xI;value.aj=value.aj+zF[bw][u];
bw=u;
}return value;
}void bs(const Seq& bW){zB v=aZ(bW);if(v.aw<aE.aw){aE=v;al=bW;
}if(v.beats(au)){au=v;zE=bW;
}
}bool smallProblem(){if(n>20)return false;const int all=(1<<n)-1;vector<int>yP(n),ah(n),ai(all+1);vector<I64>cS(all+1,INF);for(int u=0;u<n;++u){
for(int v:ye[u])yP[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i)ah[i]|=1<<u;
}for(int bE=1;bE<=all;++bE)
ai[bE]=ai[bE&(bE-1)]+zu[__builtin_ctz(bE)].xI;
cS[all]=0;for(int bE=all-1;bE>=0;--bE){for(int s=ah[__builtin_popcount(bE)]&~bE;s;s&=s-1){int u=__builtin_ctz(s);
if(!(yP[u]&~bE))
cS[bE]=min(cS[bE],cS[bE|(1<<u)]+ai[bE]*zu[u].zh);
}
}Seq bN;int bE=0;for(int k=0;k<n;++k){for(int s=ah[k]&~bE;s;s&=s-1){int u=__builtin_ctz(s),yL=bE|(1<<u);if(!(yP[u]&~bE)&&cS[bE]==cS[yL]+ai[bE]*zu[u].zh){
bN.push_back(u);bE=yL;break;
}
}
}bs(bN);if(n>11)return false;bN.clear();bool aV=true;int calls=0;auto dfs=[&](auto&& visit,int de,zB cur,int yf)->void{if((++calls&4095)==0&&yy()>bA*.55)aV=false;
if(!aV)return;
if(de==all){if(cur.beats(au))bs(bN);return;
}for(int s=ah[bN.size()]&~de;s;s&=s-1){int u=__builtin_ctz(s),yL=de|(1<<u);I64 aw=cur.aw+ai[de]*zu[u].zh;if(yP[u]&~de||aw+cS[yL]>aB)continue;bN.push_back(u);
visit(visit,yL,{aw,cur.aj+zF[yf][u]},u);bN.pop_back();if(!aV)break;
}
};dfs(dfs,0,{bd,{}},n);return aV;
}Seq cz(const Seq& hint,bool am,Xq focus){vector<int>zc(n),rel(n),xC(n),yU(n),rank(n);for(int k=0;k<n;++k){int u=hint[k];rank[u]=am?n-1-k:k;rel[u]=am?n-1-Hi[u]:Lo[u];
zc[u]=am?n-1-Lo[u]:Hi[u];++xC[zc[u]];yU[u]=(am?cd[u]:ye[u]).size();
}for(int i=0,cZ=0;i<n;++i){cZ+=xC[i];xC[i]=i+1-cZ;
}Seq cq;int bw=n;Xq yQ=max(1.,Q+80000.*(n-1));for(int i=0;i<n;++i){int ay=i;while(ay<n&&xC[ay]>0)++ay;int cb=-1;Xq aq=-1e100;for(int u=0;u<n;++u){
if(yU[u]||rel[u]>i||zc[u]>ay)continue;
ac aW=am?zF[u][bw]:zF[bw][u];Xq bid=-Xq(rank[u])/n;if(focus>0)
bid+=focus*(n*(aW.bj/yQ-rho*aW.ct)+.04*cu());
if(bid>aq){aq=bid;cb=u;}
}if(cb<0)return{};yU[cb]=-1;for(int v:(am?ye[cb]:cd[cb]))--yU[v];for(int j=i+1;j<zc[cb];++j)--xC[j];cq.push_back(cb);bw=cb;
}if(am)reverse(cq.begin(),cq.end());return cq;
}Seq cover(bool am=false){Seq bT(n,-1),yT(n,-1);auto zG=[&](auto&& self,int u,int cL)->bool{for(int v:(am?ye[u]:cd[u]))if(yT[v]!=cL){yT[v]=cL;
if(bT[v]<0||self(self,bT[v],cL)){bT[v]=u;return true;
}
}return false;
};for(int u:cY)zG(zG,u,u);return bT;
}Seq zY(Seq bT,bool am,bool& unique){vector<ad>size(zu,zu+n);vector<Seq>ax(n);for(int i=0;i<n;++i)ax[i]={i};Seq cx;unique=true;for(int zy=n;zy;--zy){int u=-1;
bool tie=false;for(int v=0;v<n;++v)if(!ax[v].empty()){I64 aU=u<0?0:bf(size[u],size[v]);if(u<0||(am?aU>0:aU<0)){u=v;tie=false;
}else if(!aU)tie=true;
}if(tie)unique=false;auto& dest=bT[u]<0?cx:ax[bT[u]];dest.insert(dest.end(),ax[u].begin(),ax[u].end());ax[u].clear();if(bT[u]>=0)size[bT[u]]=size[bT[u]]+size[u];
for(int& p:bT)if(p==u)p=bT[u];
}if(am)reverse(cx.begin(),cx.end());return cx;
}void zt(const Seq& a,const Seq& b,Xq aO,int yv){if(a.empty()||b.empty()||yy()>=aO)return;const Seq*bB[2]={&a,&b};int cG[zA],di[zA],yP[zA]={};
int count[2]={int(a.size()),int(b.size())};I64 xI[2][zA]={};for(int s=0;s<2;++s)for(int j=0;j<count[s];++j){int u=(*bB[s])[j];cG[u]=s;di[u]=j;
xI[s][j+1]=xI[s][j]+zu[u].xI;
}for(int u=0;u<n;++u)for(int p:ye[u]){if(cG[u]!=cG[p])yP[u]=max(yP[u],di[p]+1);else if(di[p]>=di[u])return;
}const int stride=count[1]+1,cZ=(count[0]+1)*stride;struct Step{I64 ba;int u,to;};struct Cell{I64 low=INF;Step move[2];int yU=0;
};vector<Cell>bl(cZ);bl.back().low=0;for(int i=count[0];i>=0;--i){for(int j=count[1];j>=0;--j){const int yd=i+j,at=i*stride+j;auto& cM=bl[at];for(int s=0;s<2;++s){
int zp=s?j:i;if(zp==count[s])continue;int u=(*bB[s])[zp],to=at+(s?1:stride);if(yd<Lo[u]||yd>Hi[u]||yP[u]>yd-zp||bl[to].low==INF)continue;
I64 aJ=zu[u].zh*(xI[0][i]+xI[1][j])+bl[to].low;cM.low=min(cM.low,aJ);cM.move[cM.yU++]={aJ,u,to};
}for(int k=0;k<cM.yU;++k)cM.move[k].ba-=cM.low;
}
}if(bl[0].low==INF)return;I64 allowance=aB-bd-bl[0].low;Seq bW;for(int at=0;at!=cZ-1;){const auto& aC=bl[at];const Step& move=aC.move[aC.move[0].ba!=0];
bW.push_back(move.u);at=move.to;
}bs(bW);if(allowance<0)return;vector<array<Xq,2>>value(cZ);Xq dh=1,low=1,bo=0;for(int it=0;it<yv&&yy()<aO;++it){Xq yQ=max(1,Q+au.aj.bj);
auto aW=[&](int u,int v){return zF[u][v].bj/yQ-zF[u][v].ct*rho;};for(int at=cZ-2;at>=0;--at){const auto& aC=bl[at];for(int k=0;k<aC.yU;++k){const Step& x=aC.move[k];
const auto& aF=bl[x.to];Xq future=aF.yU ? -1e100:0.;for(int h=0;h<aF.yU;++h)
future=max(future,aW(x.u,aF.move[h].u)+value[x.to][h]);
value[at][k]=future-dh*x.ba*br;
}
}int bw=n;I64 yY=allowance;bW.clear();bool zX=false;for(int at=0;at!=cZ-1;){auto& aC=bl[at];int k=0;if(aC.yU==2){
k=value[at][1]+aW(bw,aC.move[1].u)>value[at][0]+aW(bw,aC.move[0].u);if(aC.move[k].ba>yY){zX=true;k^=1;
}
}auto x=aC.move[k];yY-=x.ba;bw=x.u;bW.push_back(bw);at=x.to;
}bs(bW);if(zX)low=dh;else if(dh>1)bo=dh;else if(Q+au.aj.bj==yQ)break;else continue;dh=bo?sqrt(low*bo):low*6;if(bo&&bo<1.00001*low)break;
}
}bool weave(Seq cw,const Seq& yL){int a[3][zA],l[3]={},id[zA],at[zA],bH[zA][3]={};I64 sum[3][zA]={};for(int j=0;j<3;j++){a[j][0]=n;for(int u=cw[j];u>=0;u=yL[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;sum[j][h]=sum[j][h-1]+zu[u].xI;
}
}for(int u=0;u<n;u++)for(int v:ye[u])
bH[u][id[v]]=max(bH[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];vector<array<unsigned char,3>>from(N);vector<array<Xq,3>>dp(M);
Xq yQ=max(1,Q+70000*(n-1)),zh=1;for(int bU=0;bU<9&&yy()<bA*.55;bU++){int x[3];for(int z=1;z<N;z++){if(!(z&32767)&&yy()>bA*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];int k=x[0]+x[1]+x[2]-1;I64 t=sum[0][x[0]]+sum[1][x[1]]+sum[2][x[2]];for(int i=0;i<3;i++){Xq &aq=dp[z%M][i];aq=-1e90;
int u=a[i][x[i]];if(u==n||k<Lo[u]||k>Hi[u])continue;if(bH[u][0]>x[0]||bH[u][1]>x[1]||bH[u][2]>x[2])continue;auto &p=dp[(z-s[i])%M];for(int j=0;j<3;j++){
ac e=zF[a[j][x[j]-(i==j)]][u];Xq d=(!k?0:p[j])+e.bj/yQ-e.ct*rho;if(d>aq){aq=d;from[z][i]=j;}
}aq-=(t-zu[u].xI)*zu[u].zh*br*zh;
}
}auto &v=dp[(N-1)%M];int i=max_element(v.begin(),v.end())-v.begin();if(v[i]<-1e80)return false;Seq q(n);for(int z=N-1,k=n;z;){q[--k]=a[i][x[i]--];
int j=from[z][i];z-=s[i];i=j;
}zB r=aZ(q);bs(q);if(r.aw>aB){zh*=10;continue;}if(zh>1)return false;if(yQ==Q+r.aj.bj)return true;yQ=max(1,Q+r.aj.bj);
}return false;
}Xq yN[2][zA],rate=1;bool pr;template<class F>void auctions(F c,Xq chance,int yv,Xq bw){Xq rows[2][zA]={};for(int h=0;h<yv&&yy()<bw;h++){int a=h&1;
for(int i=0;i<n;i++){Xq aq[10]={};for(int j=0;j<n;j++)if(i!=j){Xq q=(a?c(j,i):c(i,j))-rows[1-a][j];if(q<=aq[9])continue;int k=9;while(k&&q>aq[k-1])aq[k]=aq[k-1],k--;
aq[k]=q;
}Xq v=aq[9];for(int k=8;k>=0;k--)v+=(aq[k]-v)*chance;rows[a][i]+=(v-rows[a][i])*.76;
}
}memcpy(yN,rows,sizeof rows);
}void braid(Seq cw,const Seq& yL,int dj,Xq zh,Xq aX,bool ys,Xq yZ){int m=cw.size();if(m<2||m>96||yy()>=aX)return;int nx[zA],id[zA],zc[zA],yS[zA],yp[zA]={};Seq bB[96];
ad suf[zA];for(int i=0;i<m;i++){auto& l=bB[i];for(int u=cw[i];u>=0;u=yL[u])l.push_back(u);if(ys)reverse(l.begin(),l.end());int bw=n;
for(int j=int(l.size())-1;j>=0;--j){int u=l[j];nx[u]=bw;id[u]=i;zc[u]=ys?n-1-Lo[u]:Hi[u];yS[u]=ys?n-1-Hi[u]:Lo[u];ad a=zu[u];if(ys)swap(a.zh,a.xI);
suf[u]=suf[bw]+a;yp[u]=yp[bw]+1;bw=u;
}
}static I64 D[zA][zA],ba[zA][zA];static Xq yB[zA][zA];Xq yQ=max(1,Q+max(au.aj.bj,60000*(n-1)));I64 ao=bd;for(int i=0;i<m;i++)for(int u:bB[i]){
ao+=(suf[u].xI-suf[nx[u]].xI)*suf[nx[u]].zh;
}for(int i=0;i<m;i++)for(int j=0;j<i;j++){for(int a=int(bB[i].size())-1;a>=0;a--)for(int b=int(bB[j].size())-1;b>=0;b--){int u=bB[i][a],v=bB[j][b];
auto first=[&](int x,int y){if((ys?cP[x]:cf[x])[y]||yS[x]>=zc[y])return INF;return D[nx[x]][y]+(suf[x].xI-suf[nx[x]].xI)*suf[y].zh;
};I64 x=first(u,v),y=first(v,u),z=min(x,y);D[u][v]=D[v][u]=z;ba[u][v]=x-z;ba[v][u]=y-z;
}ao+=D[bB[i][0]][bB[j][0]];
}for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){ac e=ys?zF[v][u]:zF[u][v];yB[u][v]=e.bj/yQ-e.ct*rho;
}if(m>=5&&m<=25){auctions([&](int i,int j){return(ys?cf[j][i]:cf[i][j])||yS[i]+1>zc[j]||yS[j]>zc[i]+1?0.:yB[i][j];},.175,6,aX);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)yB[i][j]-=0.46*(yN[0][i]+yN[1][j]);
}static Xq A[zA][zA],Z[zA][zA],P[zA][zA];bool efit=m>=5&&m<=25;if(efit){Xq T=ys?.031:.023;
auto sum=[&](Xq x,Xq y){Xq g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};auto tax=[&](int x,int y){return ba[x][y]*br*n*zh;};auto chance=[&](int p,int q){
if((ys?cP[p]:cf[p])[q]||yS[p]+1>zc[q]||yS[q]>zc[p]+1)return -1e7;
Xq c=tax(p,q)+tax(q,nx[p]);return n*yB[p][q]-c-(ys?0.13+.005:0.13)-.11*min(c,.25);
};for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(bB[i].size())-1;a>=0;a--)for(int b=int(bB[j].size())-1;b>=0;b--){int u=bB[i][a],v=bB[j][b],x=nx[u],y=nx[v];Xq b1=tax(u,v),b2=tax(v,u);
Xq f=sum(A[x][v]-b1,A[u][y]-b2);Xq g=sum(sum(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+sum(chance(u,v),chance(v,u)));A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=0.4600*(g-f-Z[x][v]+A[x][v])/n;P[v][u]=0.4600*(g-f-Z[u][y]+A[u][y])/n;
}
}struct End{Xq xL;int yf,bw;I64 aJ;};const End nil{-1e90,-1,n,0};struct State{unsigned short bm[96];uint64_t key;End top,alt;I64 add[25];Xq zk[25];
};auto update=[&](State& t,int zQ,int old){if(!efit)return;for(int j=0;j<m;j++){int u=t.bm[j];auto zR=[&](int v){return min(ba[u][v],aB+1);};if(zQ==-1||zQ==j){
t.add[j]=0;t.zk[j]=0;for(int r=0;r<m;r++){int v=t.bm[r];t.add[j]+=zR(v);t.zk[j]+=P[u][v];
}
}else{int v=t.bm[zQ];t.add[j]+=zR(v)-zR(old);t.zk[j]+=P[u][v]-P[u][old];
}
}
};struct Item{uint64_t key;End top,alt;int src,i;Xq bF;};struct Record{int yf,u;};vector<Record>hist;hist.reserve(2*dj*n);
State first{};first.alt=nil;first.top={0,-1,n,ao};for(int i=0;i<m;i++)first.bm[i]=bB[i][0];update(first,-1,n);vector<State>bx(1,first),bi;
int size=1;while(size<2*m*dj)size*=2;struct Slot{uint64_t key;int cL,zp;};vector<Slot>xD(size,{0,-1,0});vector<Item>buf;buf.reserve(m*dj);
uint64_t hashval[zA],cD=67438199;for(int i=0;i<n;i++){cD^=cD<<13;cD^=cD>>7;cD^=cD<<17;hashval[i]=cD;}Xq unit=zh*br;int initial=dj;Xq launch=yy(),cutoff=-1e50;Xq av[zA];
for(int u=0;u<n;u++)av[u]=log(yp[u])*yZ/n;
for(int k=0;k<n;k++){Xq now=yy();if(now>aX)return;
if(k>=24&&(k&7)==0&&now>launch){
Xq speed=(aX-now)*k/((now-launch)*(n-k));dj=min(dj,max(16,int(initial*clamp(speed*.88,.025,1.))));}
buf.clear();for(int s=0;s<int(bx.size());s++){const auto& p=bx[s];auto a=p.bm;
int bg=-1;for(int i=0;i<m;i++)if(a[i]!=n&&zc[a[i]]<=k){if(bg!=-1||zc[a[i]]<k){bg=-2;break;}bg=i;
}if(bg==-2)continue;for(int i=bg<0?0:bg;i<(bg<0?m:bg+1);i++){int u=a[i];if(u==n||yS[u]>k)continue;bool ok=true;
for(int v:(ys?cd[u]:ye[u]))if(yp[a[id[v]]]>=yp[v]){ok=false;break;}
if(!ok)continue;
I64 c=0;Xq hold=0;if(efit)c=p.add[i],hold=p.zk[i];
else for(int j=0;j<m;j++)c+=ba[u][a[j]];
Xq x=p.top.aJ+c<=aB?p.top.xL+yB[p.top.bw][u]:-1e90;Xq y=p.alt.aJ+c<=aB?p.alt.xL+yB[p.alt.bw][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.top:p.alt;End e{max(x,y)-c*unit+av[u]-hold,q.yf,u,q.aJ+c};if(k>12&&k<n-12&&e.xL<cutoff)continue;
uint64_t key=p.key^hashval[u];int h=key&(size-1);
while(xD[h].cL==k&&xD[h].key!=key)h=(h+1)&(size-1);
if(xD[h].cL!=k){xD[h]={key,k,int(buf.size())};buf.push_back({key,e,nil,s,i,e.xL});
}else{auto& b=buf[xD[h].zp];if(e.xL>b.top.xL){b.alt=b.top;b.top=e;b.bF=e.xL;}else if(e.xL>b.alt.xL)b.alt=e;
}
}
}if(buf.empty())return;if(int(buf.size())>dj){nth_element(buf.begin(),buf.begin()+dj,buf.end(),[](auto&a,auto&b){return a.bF>b.bF;});
Xq next=buf[dj].bF;
cutoff=next-0.15/n;buf.resize(dj);
}else cutoff=-1e50;
bi.resize(buf.size());for(int j=0;j<int(buf.size());j++){auto& b=buf[j];auto& t=bi[j];t=bx[b.src];t.key=b.key;int old=t.bm[b.i];t.bm[b.i]=nx[old];update(t,b.i,old);
t.top=b.top;t.alt=b.alt;for(auto e:{&t.top,&t.alt})if(e->xL>-1e80){hist.push_back({e->yf,e->bw});e->yf=hist.size()-1;
}
}bx.swap(bi);
}for(auto e:{bx[0].top,bx[0].alt})if(e.xL>-1e80){Seq bW;for(int k=e.yf;k>=0;k=hist[k].yf)bW.push_back(hist[k].u);if(!ys)reverse(bW.begin(),bW.end());bs(bW);
}
}bool zs(){Seq yV=cY;stable_sort(yV.begin(),yV.end(),[](int x,int y){return Hi[x]<Hi[y];});bs(cz(yV,false,0));bs(cY);if(n==1||equal(Lo,Lo+n,Hi))return au.aw<=aB;
if(smallProblem())return true;
Seq bT=cover();Seq yL(n,-1),cw;for(int u=0;u<n;++u){if(bT[u]<0)cw.push_back(u);else yL[bT[u]]=u;
}if(cw.size()==1)return au.aw<=aB;if(cw.size()==3&&weave(cw,yL))return true;int cH=0;for(int u=0;u<n;u++)cH+=Hi[u]-Lo[u];
if(cw.size()>=4&&int(cw.size())<=min(96,max(24,n/6))&&cH>60*n){int m=cw.size();int dj=min({14500,193000/m,3400000/(m*m)});for(int z=0;z<2&&yy()<3.84-.25;z++){
int widths[]={100,60};double pre[]={0.052,0.08},cost[]={1.0,1.04};
braid(cw,yL,dj*widths[z]/100,cost[z],3.84,z%2,pre[z]);
}
}if(cw.size()==2){Seq bB[2];for(int s=0;s<2;++s)
for(int u=cw[s];u>=0;u=yL[u])bB[s].push_back(u);
zt(bB[0],bB[1],min(bA*.65,yy()+.25),22);
}if(be)return false;Seq rank(n);for(int k=0;k<n;++k)rank[cY[k]]=k;for(int bG=0;bG<14&&yy()<bA*.25;++bG){bool back=bG%2;Seq forest(n,-1);if(bG==0)forest=bT;
else if(bG==1)forest=cover(true);else for(int u=0;u<n;++u){const auto& bM=back?cd[u]:ye[u];for(int p:bM){int& old=forest[u];
if(old<0||(back?rank[p]<rank[old]:rank[p]>rank[old]))old=p;
}
}bool unique=false;Seq bW=zY(forest,back,unique);for(int i=0;i<n;++i)rank[bW[i]]=i;zB v=aZ(bW);bs(bW);if(v.aw==aB&&unique)return true;if(v.aw>aB){bs(cz(bW,back,0));
bs(cz(bW,!back,0));
}if(au.aw<=aB&&bG>=2)break;
}stable_sort(yV.begin(),yV.end(),[](int x,int y){return bf(zu[x],zu[y])>0;});bs(cz(yV,false,0));bs(cz(yV,true,0));return false;
}bool za=false;Seq yI(Xq yQ,Xq zh,Xq noise,Xq aX,const vector<Seq>& cc={}){const bool cn=!cc.empty();int m=cn?int(cc.size()):n+1;auto expand=[&](const Seq& yL){
Seq bW;bW.reserve(n);for(int u=yL[m-1];u!=m-1;u=yL[u]){if(!cn)bW.push_back(u);else bW.insert(bW.end(),cc[u].begin(),cc[u].end());
}return bW;
};vector<Xq>costs(m*m);auto aJ=[&](int u,int v)->Xq&{return costs[u*m+v];};for(int u=0;u<m;++u)for(int v=0;v<m;++v){if(u==v){aJ(u,v)=1e10;continue;}if(cn){
ac e=zF[cc[u].back()][cc[v].front()];aJ(u,v)=rho*e.ct-e.bj/yQ;continue;
}Xq w=rho*zF[u][v].ct-zF[u][v].bj/yQ;if(u<n&&v<n){if(cf[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v])w+=5.;w+=zh*max(0LL,-bf(zu[u],zu[v]))*br;
}aJ(u,v)=w+noise*cu()/n;
}vector<int>bQ(m,-1),yL(m,-1),yf(m);vector<Xq>ce(m),distance(m);vector<char>aV(m);vector<char>locked(m),zi(m*m);auto zG=[&](int startRow,Xq aM=1e70)->bool{
fill(distance.begin(),distance.end(),1e80);fill(aV.begin(),aV.end(),0);int u=startRow,cT=-1;Xq bz=0;while(u!=-1){Xq ao=u==startRow?0:bz-aJ(u,yL[u])+ce[yL[u]];
int v=-1;for(int j=0;j<m;++j)if(!aV[j]&&!locked[j]){Xq d=ao+aJ(u,j)-ce[j];if(!zi[u*m+j]&&d<distance[j]){distance[j]=d;yf[j]=u;
}if(v<0||distance[j]<distance[v]||(distance[j]==distance[v]&&bQ[j]<0))v=j;
}if(v<0||distance[v]>1e60||distance[v]>aM+1e-12)return false;bz=distance[v];aV[v]=1;cT=v;u=bQ[v];
}for(int j=0;j<m;++j)if(aV[j])ce[j]+=distance[j]-bz;while(cT>=0){u=yf[cT];bQ[cT]=u;swap(yL[u],cT);
}return true;
};for(int row=0;row<m;++row){if((row&15)==0&&yy()>=aX)return{};if(!zG(row))return{};
}if(be&&zh==0&&noise==0&&yQ==Q+au.aj.bj){Xq internal=0;if(cn)for(auto& bW:cc)for(int i=1;i<int(bW.size());++i){ac e=zF[bW[i-1]][bW[i]];internal+=rho*e.ct-e.bj/yQ;
}int explored=0;bool zU=true;Xq zx=-1e100;auto solve=[&](auto&& dfs,int aS)->void{if(yy()>=aX||aS>40||++explored>40000){zU=false;return;}Xq sum=internal;
for(int i=0;i<m;++i)sum+=aJ(i,yL[i]);
Xq upper=log(yQ)-1.+Q/yQ-sum-aE.aw*br;if(upper<=au.df()+1e-12)return;vector<int>cycle;bitset<zA>cE;
for(int i=0;i<m;++i)if(!cE[i]){int size=0;vector<int>zP;for(int u=i;!cE[u];u=yL[u]){cE.set(u);++size;if(!locked[yL[u]])zP.push_back(u);
}if(size==m){zx=max(zx,upper);bs(expand(yL));return;
}if(zP.empty())return;if(cycle.empty()||zP.size()<cycle.size())cycle=move(zP);
}auto oldNext=yL,oldOwner=bQ;auto oldPotential=ce;int fixed=0;for(int u:cycle){if(yy()>=aX||explored>40000){zU=false;break;}int v=yL[u];yL[u]=bQ[v]=-1;zi[u*m+v]=1;
Xq aM=aJ(u,v)-ce[v]+upper-au.df();if(zG(u,aM))dfs(dfs,aS+1);zi[u*m+v]=0;yL=oldNext;bQ=oldOwner;ce=oldPotential;locked[v]=1;++fixed;
}for(int k=0;k<fixed;++k)locked[yL[cycle[k]]]=0;
};solve(solve,0);if(zU&&!cn&&zx<=au.df()+1e-11)
za=true;
}struct Join{Xq bD;int a,b,c,d;bool operator<(const Join& x)const{return bD>x.bD;}
};vector<int>bu(m,-1);int zV=0;for(int i=0;i<m;++i)if(bu[i]<0){for(int j=i;bu[j]<0;j=yL[j])bu[j]=zV;++zV;
}priority_queue<Join>heap;auto bK=[&](int u,int v){if(bu[u]==bu[v])return;int x=yL[u],y=yL[v];heap.push({aJ(u,y)+aJ(v,x)-aJ(u,x)-aJ(v,y),u,v,x,y});
};if(zV>1)
for(int u=0;u<m;++u)for(int v=0;v<u;++v)bK(u,v);
while(zV>1){if(yy()>=aX||heap.empty())return{};auto[bD,u,v,x,y]=heap.top();heap.pop();
if(bu[u]==bu[v]||yL[u]!=x||yL[v]!=y)continue;
int old=bu[v];for(int& id:bu)if(id==old)id=bu[u];swap(yL[u],yL[v]);--zV;for(int i=0;i<m;++i){bK(u,i);bK(v,i);}
}return expand(yL);
}void yr(Xq aX){if(n<12)return;vector<Xq>rank(n);Seq aN(n-1);iota(aN.begin(),aN.end(),1);for(int iter=0;yy()<aX;++iter){Xq yQ=max(1,Q+au.aj.bj);
int size=min(n-1,25+yu(min(n,120)));int aD=yu(n),pivot=zE[aD];auto aW=[&](int u,int v){return n*(zF[u][v].bj/yQ-rho*zF[u][v].ct);};for(int i=1;i<n;++i){
int u=zE[i-1],v=zE[i];Xq z=cu();switch(iter%4){case 0: z+=3.*aW(u,v);break;case 1: z-=2.*max({aW(u,pivot),aW(pivot,u),aW(v,pivot),aW(pivot,v)});break;
case 2: z+=aW(u,v)+(abs(i-aD)<=size/3?-.85:0.);break;default: break;
}rank[i]=z;
}if(size<n-1)
nth_element(aN.begin(),aN.begin()+size,aN.end(),[&](int a,int b){return rank[a]<rank[b];});
bitset<zA>cI;for(int i=0;i<size;++i)cI.set(aN[i]);vector<Seq>piece(1);
for(int i=0;i<n;++i){if(cI[i])piece.emplace_back();piece.back().push_back(zE[i]);
}piece.push_back({n});bs(yI(yQ,0.,0.,min(aX,yy()+.014),piece));
}
}struct af{I64 xI,cQ;int begin,end;
};struct ab{int u,to;I64 ba;Xq value;
};Xq yG=1;Xq xK=numeric_limits<Xq>::infinity();bool settled(){return au.aw<=aB&&xK<=au.df()+1e-11;
}void xE(vector<af>& net,vector<ab>& aj,Xq aX,bool cr=false,bool full=false){auto submit=[&](const Seq& bN,I64=INF){if(cr)bs(Seq(bN.rbegin(),bN.rend()));else bs(bN);
};int end=net.size()-1;net[end].cQ=0;for(int i=end-1;i>=0;--i){af& bI=net[i];int bs=bI.begin;for(int j=bI.begin;j<bI.end;++j){ab x=aj[j];
if(net[x.to].cQ==INF)continue;
x.ba+=net[x.to].cQ;bI.cQ=min(bI.cQ,x.ba);aj[bs++]=x;
}bI.end=bs;for(int j=bI.begin;j<bI.end;++j)aj[j].ba-=bI.cQ;
}if(net[0].cQ>=INF)return;const I64 zN=aB-bd-net[0].cQ;Seq bW;bW.reserve(n);for(int i=0;i!=end;){int e=net[i].begin;while(aj[e].ba)++e;bW.push_back(aj[e].u);
i=aj[e].to;
}submit(bW,aB-zN);if(zN<0)return;vector<I64>spent(net.size(),INF);spent[0]=0;int de=0;for(int i=0;i<end;++i){auto& bI=net[i];int begin=bI.begin;bI.begin=de;
if(spent[i]<=zN)for(int j=begin;j<bI.end;++j){ab x=aj[j];I64 aJ=spent[i]+x.ba;if(aJ>zN)continue;spent[x.to]=min(spent[x.to],aJ);aj[de++]=x;
}bI.end=de;
}aj.resize(de);Xq bv=yG,lo=1,hi=0;Xq lowGain=0,highGain=0;I64 yF=-1,zn=-1;Xq yQ=max(1,Q+au.aj.bj);auto cs=[&](int u,int v){if(cr)swap(u,v);
return zF[u][v].bj/yQ-rho*zF[u][v].ct;
};Xq zw=1;for(int bU=0;bU<17&&yy()<aX;++bU){for(int i=end-1;i>=0;--i){if((i&4095)==0&&yy()>=aX)return;const auto& bI=net[i];for(int j=bI.begin;j<bI.end;++j){
ab& x=aj[j];const auto& dest=net[x.to];Xq aq=x.to==end?0.:-1e80;for(int p=dest.begin;p<dest.end;++p)
aq=max(aq,aj[p].value+cs(x.u,aj[p].u));
x.value=aq-bv*br*x.ba;
}
}zw=bv;int yg=n;I64 aR=0;Xq bj=0;for(int i=0;i!=end;){const af& bI=net[i];int aG=bI.begin;Xq aq=-1e80;for(int p=bI.begin;p<bI.end;++p){
Xq d=aj[p].value+cs(yg,aj[p].u);if(d>aq){aq=d;aG=p;}
}const auto& x=aj[aG];aR+=x.ba;bj+=cs(yg,x.u);yg=x.u;i=x.to;
}I64 zy=zN;bW.clear();int bw=n;for(int i=0;i!=end;){const af& bI=net[i];int aG=-1;Xq aq=-1e80;for(int p=bI.begin;p<bI.end;++p){Xq d=aj[p].value+cs(bw,aj[p].u);
if(d>aq&&aj[p].ba<=zy){aq=d;aG=p;
}
}auto& x=aj[aG];bW.push_back(x.u);zy-=x.ba;bw=x.u;i=x.to;
}submit(bW,aB-zy);if(full){Xq ay=log(yQ)-1.+Q/yQ+bj
+br*(Xq(zN)-aB-bv*aR+(bv-1)*zN);xK=min(xK,ay);if(settled())return;if(aR<=zN&&(bv==1||aR==zN)&&
yQ!=max(1,Q+au.aj.bj)&&bU<4){yQ=max(1,Q+au.aj.bj);bv=lo=1;hi=0;yF=zn=-1;continue;
}
}if(aR>zN){lo=bv;lowGain=bj;yF=aR;
}else{hi=bv;highGain=bj;zn=aR;if(bv==1||aR==zN)break;
}if(!hi)bv=lo*8;else if(yF<0)bv=max(1.,hi/4);else{bv=(lowGain-highGain)*aB/(yF-zn);if(hi<=lo*1.000001||bv<=lo*(1.+1e-9)||bv>=hi*(1.-1e-9))break;
}
}bv=yG=zw;if(bv<=1||yy()>=aX||zN==0||yQ<=1)return;const Xq bL=log(yQ)-1.+Q/yQ-(aB-zN)*br;Xq cT=au.df()-bL;struct Label{Xq cs;I64 money;int yL;};
vector<int>first(aj.size(),-1);vector<Label>labels;labels.reserve(65536);bW.clear();int calls=0;bool cO=false;
auto explore=[&](auto&& go,int bI,int yf,I64 cash,Xq cA)->void{if((++calls&2047)==0&&(yy()>=aX||calls>=350000)){cO=true;return;
}if(bI==end){if(cA>cT+1e-12){submit(bW);cT=au.df()-bL;
}return;
}pair<Xq,int>zT[64];int count=0;for(int p=net[bI].begin;p<net[bI].end;++p){const ab& x=aj[p];if(x.ba>cash)continue;Xq value=cs(yf,x.u)+x.value;
if(cA+value+(bv-1)*cash*br<=cT+1e-12)continue;
if(count==64)break;
int j=count++;while(j&&zT[j-1].first<value){zT[j]=zT[j-1];--j;
}zT[j]={value,p};
}for(int k=0;k<count&&!cO;++k){int p=zT[k].second;const ab& x=aj[p];I64 rest=cash-x.ba;Xq dd=cA+cs(yf,x.u)-x.ba*br;bool dominated=false;int*yB=&first[p],cE=0;
while(*yB>=0&&cE++<32){Label& z=labels[*yB];if(z.money>=rest&&z.cs>=dd){dominated=true;break;}if(z.money<=rest&&z.cs<=dd)*yB=z.yL;else yB=&z.yL;
}if(dominated)continue;labels.push_back({dd,rest,first[p]});first[p]=int(labels.size())-1;bW.push_back(x.u);go(go,x.to,x.u,rest,dd);bW.pop_back();
}
};explore(explore,0,n,zN,0.);
}void exactLayers(Xq aX){using Set=bitset<zA>;if(bh&&n>16)return;int peak=0;for(int k=0;k<n;++k){int dj=0;for(int u=0;u<n;++u)dj+=Lo[u]<=k&&Hi[u]>=k;
peak=max(peak,dj);
}if(peak>32&&n>20){Seq bT=cover();if(count(bT.begin(),bT.end(),-1)>4)return;
}struct Prefix{Set de;uint64_t key;};uint64_t hashes[zA];uint64_t cD=913187;for(int u=0;u<n;++u){cD^=cD<<13;cD^=cD>>7;cD^=cD<<17;hashes[u]=cD;
}vector<Prefix>bx(1),bi;vector<af>net(1,{0,INF,0,0});vector<ab>aj;vector<int>table(65536,-1),cL(65536,-1);int ao=0;for(int k=0;k<n;++k){Seq yY;int zc=0;
for(int u=0;u<n;++u)if(Lo[u]<=k&&Hi[u]>=k){yY.push_back(u);if(Hi[u]==k)++zc;
}sort(yY.begin(),yY.end(),[](int a,int b){return Hi[a]<Hi[b];});bi.clear();int startNext=net.size();for(const auto& p:bx){
if((ao&255)==0&&(yy()>aX||aj.size()>680000||net.size()>240000))return;
net[ao].begin=int(aj.size());int zj=-1;for(int j=0;j<zc;++j)if(!p.de[yY[j]]){
if(zj>=0){zj=-2;break;}zj=yY[j];
}int branches=0;if(zj!=-2)for(int u:yY){if(zj>=0&&Hi[u]>k)break;if(p.de[u]||(cf[u]&~p.de).any())continue;if(++branches>30)return;Set add=p.de;add.set(u);
uint64_t key=p.key^hashes[u];int h=key&65535;while(cL[h]==k&&bi[table[h]].de!=add)h=(h+1)&65535;if(cL[h]!=k){if(bi.size()>=25000)return;cL[h]=k;
table[h]=int(bi.size());bi.push_back({add,key});net.push_back({net[ao].xI+zu[u].xI,INF,0,0});
}aj.push_back({u,startNext+table[h],net[ao].xI*zu[u].zh,0});
}net[ao].end=int(aj.size());++ao;
}if(bi.empty())return;bx.swap(bi);
}if(yy()<aX&&bx.size()==1)xE(net,aj,aX,false,true);
}struct ae{int start,leftEnd,rightStart,end;
};struct ag{Seq xA;short yd[zA]{};struct Prefix{int xI,zh;ad operator-(Prefix b)const{return{xI-b.xI,zh-b.zh};}
}cg[zA]{};ag()=default;zB value;Xq yR=0;I64 zN;explicit ag(Seq bN):xA(move(bN)),value(aZ(xA)),zN(aB){ym(0,n);
}void ym(int l,int r){for(int k=l;k<r;++k){int u=xA[k];yd[u]=k;cg[k+1]={cg[k].xI+int(zu[u].xI),cg[k].zh+int(zu[u].zh)};
}
}int at(int i)const{return i>=0&&i<n?xA[i]:n;}bool legal(ae m)const{if(bh)return true;auto[a,b,c,d]=m;if(b==c){if(b-a<=d-b){for(int i=a;i<b;i++){int u=xA[i];
if(i+d-b>Hi[u])return false;
for(int v:cd[u])if(unsigned(yd[v]-b)<unsigned(d-b))return false;
}for(int i=b;i<d;i++)if(i-b+a<Lo[xA[i]])return false;
}else{for(int i=b;i<d;i++){int u=xA[i];if(i-b+a<Lo[u])return false;for(int v:ye[u])if(unsigned(yd[v]-a)<unsigned(b-a))return false;
}for(int i=a;i<b;i++)if(i+d-b>Hi[xA[i]])return false;
}return true;
}for(int i=a;i<b;++i){int u=xA[i];if(i+d-b>Hi[u])return false;for(int v:cd[u])if(yd[v]>=b&&yd[v]<d)return false;
}for(int i=c;i<d;++i){int u=xA[i];if(i-(c-a)<Lo[u])return false;for(int v:ye[u])if(yd[v]>=b&&yd[v]<c)return false;
}int xB=(d-c)-(b-a);if(xB>0){for(int k=b;k<c;++k)if(k+xB>Hi[xA[k]])return false;
}else if(xB<0){for(int k=b;k<c;++k)if(k+xB<Lo[xA[k]])return false;
}return true;
}Xq test(ae m,Xq yX,zB& da,bool knownLegal=false,Xq zb=0,Xq xG=0)const{auto[a,b,c,d]=m;if(a<0||d>n||a>=b||b>c||c>=d)return yX;
if(!bh&&(a+d-b>Hi[xA[a]]||a<Lo[xA[c]]))return yX;
I64 aQ=0;if(!be){aQ=bf(cg[b]-cg[a],cg[d]-cg[b]);if(b!=c)aQ+=bf(cg[c]-cg[b],cg[d]-cg[c]);
}I64 aw=value.aw+aQ;if(aw>zN)return yX;int bm=at(a-1),cS=at(d),x=xA[a],y=xA[b-1],u=xA[c],v=xA[d-1];I64 z=I64(yb[bm][u])+yb[y][cS]-yb[bm][x]-yb[v][cS];
if(b==c)z+=yb[v][x]-yb[y][u];else{int f=xA[b],l=xA[c-1];z+=I64(yb[v][f])+yb[l][x]-yb[y][f]-yb[l][u];
}ac aU{int((z+4096)>>13),int((z+4096)&8191)-4096};Xq zR=aQ*br+rho*aU.ct;if(aw>aB||value.aw>aB)
zR+=yR*br*(max(0LL,aw-aB)-max(0LL,value.aw-aB));
int ao=Q+value.aj.bj;Xq bk=0;
if(aU.bj&&ao>0&&ao+aU.bj>0){Xq r=Xq(aU.bj)/ao;
if(zb){int exp=int(bit_cast<uint64_t>(zb)>>52)-1023;
if(r-zR<=xG*(.694*exp))return -1e50;
yX=xG*log(zb);}
if(r-zR<=yX)return zb?-1e50:yX;
bk=log1p(r);
}else{if(zb)yX=xG*log(zb);if(aU.bj)bk=aU.bj>0?250.:-250.;}
Xq zZ=bk-zR;if(zZ<=yX||(!knownLegal&&!legal(m)))return zb?-1e50:yX;da={aw,value.aj+aU};return zZ;
}void zr(const ag& src,ae m,zB da){auto[a,b,c,d]=m;xA.resize(n);const int*y=src.xA.data();int*x=xA.data();memcpy(x,y,a*sizeof(*x));memcpy(x+a,y+c,(d-c)*sizeof(*x));
if(c>b)memcpy(x+a+d-c,y+b,(c-b)*sizeof(*x));
memcpy(x+a+d-b,y+a,(b-a)*sizeof(*x));memcpy(x+d,y+d,(n-d)*sizeof(*x));memcpy(yd,src.yd,n*sizeof(*yd));
memcpy(cg,src.cg,(a+1)*sizeof(*cg));memcpy(cg+d+1,src.cg+d+1,(n-d)*sizeof(*cg));ym(a,d);value=da;zN=src.zN;yR=src.yR;if(value.beats(au)||value.aw<aE.aw)bs(xA);
}void apply(ae m,zB da){auto[a,b,c,d]=m;auto begin=xA.begin();if(b==c){int tmp[zA],*x=xA.data()+a;int l=b-a,h=d-b;if(l<=h){
memcpy(tmp,x,l*sizeof(int));memmove(x,x+l,h*sizeof(int));memcpy(x+h,tmp,l*sizeof(int));
}else{memcpy(tmp,x+l,h*sizeof(int));memmove(x+h,x,l*sizeof(int));memcpy(x,tmp,h*sizeof(int));
}
}else if(b-a==d-c)swap_ranges(begin+a,begin+b,begin+c);else{rotate(begin+a,begin+c,begin+d);rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}ym(a,d);value=da;if(value.beats(au)||value.aw<aE.aw)bs(xA);
}void aT(Xq aX,int sweeps){zN=max(aB,value.aw);yR=value.aw>aB?1e9:0;Seq zD(n);iota(zD.begin(),zD.end(),0);const int yA[]={1,2,3,1,4,6,8,2};
for(int bU=0;bU<sweeps&&yy()<aX;++bU){int zz=yA[bU%8];for(int k=n-1;k>0;--k)swap(zD[k],zD[yu(k+1)]);for(int i:zD){int end=i+zz;if(end>n)continue;
if((i&15)==0&&yy()>=aX)return;
Xq yX=1e-13;zB da;ae aq{};auto zW=[&](ae m){zB dd;Xq d=test(m,yX,dd);if(d>yX){yX=d;aq=m;da=dd;
}
};int lo=Lo[xA[i]],hi=Hi[xA[end-1]]-zz+1;for(int j=i-1;j>=lo;--j){if(Hi[xA[j]]<j+zz)break;zW({j,i,i,end});
}for(int j=i+1;j<=hi;++j){if(Lo[xA[j+zz-1]]>j-1)break;zW({i,end,end,j+zz});
}if(zz<=3){for(int j=end+1;j<=hi;++j)
if(Lo[xA[j]]<=i)zW({i,end,j,j+zz});
}if(aq.end){apply(aq,da);zN=max(aB,value.aw);
}
}
}
}
};vector<int>bP[zA],inE[zA];void yj(){int cH=0;for(int i=0;i<n;i++)cH+=Hi[i]-Lo[i];pr=cH>=70*n&&n>50&&yy()<1.14;if(pr&&!be&&aB>=aE.aw&&aB-aE.aw<=aB/82)
rate=clamp(.047*aB/(aB-aE.aw+.001*aB),1.,32.);
Xq yQ=max(1.,Q+88000.*(n-1));if(au.aw<=aB)yQ=max(yQ*.8,Xq(Q+au.aj.bj));Seq s=cY;
sort(s.begin(),s.end(),[](int i,int j){return bf(zu[i],zu[j])>0;});int loc[zA];ad cum[zA];for(int i=0;i<n;i++){loc[s[i]]=i;cum[i+1]=cum[i]+zu[s[i]];}
static float yV[zA][zA];for(int i=0;i<n;i++)for(int j=0;j<n;j++){Xq z=rho*zF[i][j].ct-zF[i][j].bj/yQ;if(!be){
ad p=zu[i]+zu[j];int a=min(loc[i],loc[j]),b=max(loc[i],loc[j]);int l=a+1,h=b;while(l<h){int k=(l+h)/2;if(bf(zu[s[k]],p)>0)l=k+1;else h=k;
}I64 d=bf(zu[s[a]],cum[l]-cum[a+1])+bf(cum[b]-cum[l],zu[s[b]]);if(loc[i]>loc[j])d+=bf(zu[j],zu[i]);z+=d*br*.98*rate;
}yV[i][j]=z;
}if(pr){auctions([&](int i,int j){return cf[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(cP[i]&cf[j]).any()?0.:-Xq(yV[i][j]);},be?.34:.64,15,yy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)yV[i][j]+=.82*(yN[0][i]+yN[1][j]);
}for(int u=0;u<n;++u)for(bool zI:{false,true}){vector<pair<Xq,int>>cm;for(int v=0;v<n;++v)if(u!=v){int i=zI?v:u,j=zI?u:v;
if(cf[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(cP[i]&cf[j]).any())continue;
cm.emplace_back(yV[i][j],v);
}int count=min(be?23:18,int(cm.size()));partial_sort(cm.begin(),cm.begin()+count,cm.end());auto& list=zI?inE[u]:bP[u];list.clear();
for(int k=0;k<count;k++)list.push_back(cm[k].second);
}
}ae propose(const ag& bW){int i=yu(n),j=0;unsigned bt=yu(16);if(bt<8){int u=bW.xA[i];bool ys=bt&1;const auto& wanted=ys?inE[u]:bP[u];if(wanted.empty())return{};
int rank=min(yu(wanted.size()),yu(wanted.size()));j=bW.yd[wanted[rank]];if(ys)swap(i,j);if(j==i+1)return{};int zz=1;if(bt>=2)zz+=yu(bt>=6?min(33,n):7);if(yu(2)){
if(j>i)return{i+1,j,j,min(n,j+zz)};
return{j,min(i,j+zz),min(i,j+zz),i+1};
}if(j>i)return{max(0,i+1-zz),i+1,i+1,j};int cI=max(j+1,i+1-zz);return{j,cI,cI,i+1};
}if(bt>=13)j=yu(n);else{int ck=min(n,bt<11?13:49);j=i+yu(2*ck+1)-ck;if(j<0||j>=n)return{};
}if(i==j)return{};if(i>j)swap(i,j);int cH=j+1-i;if(bt==8||bt==11||bt==13)return{i,i+1,j,j+1};if(bt==9||bt==12||bt==14){int zy=1+yu(min(cH/2,8));
int yt=yu(2)?zy:1+yu(min(cH-zy,8));return{i,i+zy,j+1-yt,j+1};
}int zz=1+yu(min(cH-1,12));int k=yu(2)?i+zz:j+1-zz;return{i,k,k,j+1};
}void heatMove(ag& r,Xq cU){int i=yu(n);int zz=1;if(yu(3))zz+=yu(min(n-i,yu(3)?4:14));int e=i+zz;const Seq& xA=r.xA;int lo=0,hi=n-zz;for(int j=i;j<e;++j){int u=xA[j];
lo=max(lo,Lo[u]-(j-i));hi=min(hi,Hi[u]-(j-i));for(int p:ye[u])if(r.yd[p]<i)lo=max(lo,r.yd[p]+1);for(int s:cd[u])if(r.yd[s]>=e)hi=min(hi,r.yd[s]-zz);
}if(lo==i&&hi==i)return;const int x=xA[i],y=xA[e-1];const Xq slope=1./max(1,Q+r.value.aj.bj);auto aW=[&](int a,int b){int e=yb[a][b];return(e>>13)*slope-(e&8191)*rho;
};auto insert=[&](int a,int b){return aW(a,x)+aW(y,b)-aW(a,b);
};ad load=r.cg[e]-r.cg[i];Xq cC[zA];I64 xF=r.zN-r.value.aw;cC[i]=insert(r.at(i-1),r.at(e));Xq aq=cC[i];for(int j=i-1;j>=lo;--j){int u=xA[j];
if(Hi[u]<j+zz){lo=j+1;break;}I64 aJ=bf(r.cg[i]-r.cg[j],load);cC[j]=aJ<=xF?insert(r.at(j-1),u)-aJ*br:-1e80;aq=max(aq,cC[j]);
}for(int j=i+1;j<=hi;++j){int u=xA[j+zz-1];if(Lo[u]>j-1){hi=j-1;break;}I64 aJ=bf(load,r.cg[j+zz]-r.cg[e]);cC[j]=aJ<=xF?insert(u,r.at(j+zz))-aJ*br:-1e80;
aq=max(aq,cC[j]);
}if(lo==hi)return;Xq sum=0;for(int j=lo;j<=hi;++j){if(cC[j]+9*cU>aq)sum+=exp((cC[j]-aq)/cU);cC[j]=sum;
}int j=lower_bound(cC+lo,cC+hi+1,cu()*sum)-cC;if(j==i||j>hi)return;ae m=j<i?ae{j,i,i,e}:ae{i,e,e,j+zz};zB da;if(r.test(m,-1e50,da,true)>-1e50)r.apply(m,da);
}void aI(Seq a,Seq b,bool am,Xq aX){if(a==b||yy()>=aX)return;if(am){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}int ia[zA],ib[zA];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}struct Pair{int x,y;};vector<Pair>bx(1,{0,0}),yL;vector<af>net;vector<ab>aj;net.reserve(12*n);aj.reserve(20*n);
net.push_back({0,INF,0,0});int zp[zA]={},at=0;for(int k=0;k<n;++k){if((k&15)==0&&yy()>=aX)return;int bL=net.size();yL.clear();for(auto entry:bx){
int x=entry.x,y=entry.y;net[at].begin=int(aj.size());auto extend=[&](int u){int yd=am?n-1-k:k;if(yd<Lo[u]||yd>Hi[u])return;int i=x,j=y;
while(i<n&&(a[i]==u||ib[a[i]]<y))++i;
while(j<n&&(b[j]==u||ia[b[j]]<x))++j;
ad cN=zu[u];if(am)swap(cN.xI,cN.zh);if(zp[i]<bL){zp[i]=int(net.size());
net.push_back({net[at].xI+cN.xI,INF,0,0});yL.push_back({i,j});
}aj.push_back({u,zp[i],net[at].xI*cN.zh,0});
};extend(a[x]);if(a[x]!=b[y])extend(b[y]);net[at++].end=int(aj.size());
}if(yL.empty())return;bx.swap(yL);
}xE(net,aj,aX,am);
}void bridge(ag& r,Xq cU){int k=yu(n),u=r.xA[k];bool am=yu(2);const auto& adj=am?inE[u]:bP[u];if(adj.empty())return;
int v=adj[min(yu(adj.size()),yu(adj.size()))],j=r.yd[v];if(am)swap(k,j);if(j==k+1)return;ae aq{};zB cb;Xq bA=cU*log(cu());auto bK=[&](ae m){zB xL;
Xq d=r.test(m,bA,xL);if(d>bA){bA=d;aq=m;cb=xL;}
};if(k<j){int i=k+1;int maxLeft=min(j-i,Hi[r.xA[i]]-i);if(Lo[r.xA[j]]<=i&&maxLeft>=1){int a=min(8,j-i),b=min({8,n-j,maxLeft});for(int s=1;s<=b;++s){
if(Lo[r.xA[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){if(j+s-t>Hi[r.xA[i]])continue;bK({i,i+t,j,j+s});
}
}
}for(int h=1;h<=min(11,i);++h)bK({i-h,i,i,j});
}else{for(int h=1;h<=min(14,(k-j+2)/2);++h){bK({j,j+h,j+h,k+1});if(k+1-j!=2*h)bK({j,k+1-h,k+1-h,k+1});
}
}if(aq.end)r.apply(aq,cb);
}void anneal(ag& cx,Xq aX,int ca){Xq begin=yy();if(aX<=begin)return;bool cX=!be&&aE.aw>=aB-aB/200;Xq bn=(ca%3==0?.15:ca%3==1?.075:.24)/n;if(be&&bh)bn*=.48;
if(!be&&bh&&!ca)bn=.094/n;
if(!cX&&!be&&ca)bn=(ca%3==1?.054:ca%3==2?.082:.117)/n;
Xq nextJoin=.15;Seq zS=cx.xA;cx.zN=cX&&ca%3!=0?aB+aB/500:aB;for(;;){
Xq t=(yy()-begin)/(aX-begin);if(t>=1.)break;Xq cU=bn*exp((cX||be?-4.35:ca?-1.55:-2.15)*t);if(t>nextJoin&&!bh&&!cX){Seq au=zE;aI(au,cx.xA,ca&1,min(aX,yy()+.006));
aI(zS,cx.xA,!(ca&1),min(aX,yy()+.006));zS=cx.xA;nextJoin+=.16;
}cx.yR=5+200*t*t*t;if(t>.83&&cx.value.aw>aB)cx=ag(zE);if(t>.83)cx.zN=aB;if(!cX&&!be){for(int k=0;k<100;++k)bridge(cx,cU*.87);int yJ=bh?10:52;
for(int k=0;k<yJ;++k)heatMove(cx,cU*.92);
}for(int cN=0,cZ=cX||be?1024:448;cN<cZ;++cN){ae move=propose(cx);if(!move.end)continue;zB da;if(cx.test(move,-1e50,da,false,cu(),cU)>-1e50)cx.apply(move,da);
}
}
}Seq zl(Seq ref,int ck,int dj,bool cr,Xq zh,
Xq av,Xq aX,bool optimize=false,Xq yE=0){using aa=uint64_t;if(yy()>=aX||int(ref.size())!=n)return{};if(cr)reverse(ref.begin(),ref.end());int loc[zA],rel[zA],zc[zA];
for(int i=0;i<n;++i){int u=ref[i];loc[u]=i;rel[u]=max(i-ck,cr?n-1-Hi[u]:Lo[u]);zc[u]=min(i+ck,cr?n-1-Lo[u]:Hi[u]);
}Xq yQ=max(1,Q+au.aj.bj);auto worth=[&](int u,int v){const ac& e=cr?zF[v][u]:zF[u][v];return n*(e.bj/yQ-rho*e.ct);
};Xq row[zA]={},col[zA]={};for(int cN=0;cN<4&&av>0;++cN){for(int a=0;a<=n;++a){Xq first=-1e10,second=-1e10;int zy=a==n?0:max(0,loc[a]-2*ck-1);
int yt=a==n?n:min(n,loc[a]+2*ck+2);for(int j=zy;j<=yt;++j){int b=j==yt?n:ref[j];if(a==b)continue;int u=(cN&1)?b:a,v=(cN&1)?a:b;if(u==n){if(rel[v])continue;}
else if(v==n){if(zc[u]<n-1)continue;}else if(rel[u]+1>zc[v]||zc[u]+1<rel[v]||
(cr?cf[v][u]:cf[u][v]))continue;
Xq z=worth(u,v)-((cN&1)?row[u]:col[v]);if(z>first){second=first;first=z;}else if(z>second)second=z;
}if(first>-1e9)(cN&1?col[a]:row[a])=second<-1e9?first:(first+second)*.5;
}
}vector<Xq>cn((n+1)*(n+1));for(int u=0;u<=n;++u)for(int v=0;v<=n;++v)
cn[u*(n+1)+v]=worth(u,v)-av*(row[u]+col[v]);
struct Trace{int u,ci;};struct End{Xq cA;int u,ci;};struct Group{aa bE;End aq,bO;Xq bF=0;};vector<Trace>zo;
zo.reserve(2*dj*n);vector<Group>yW,yL;const End empty{-1e80,n,-1};yW.push_back({(aa(1)<<ck)-1,{0,n,-1},empty});int size=1;while(size<dj*(4*ck+8))size*=2;
vector<int>slot(size,-1),cL(size,-1);vector<aa>keys(size);yL.reserve(dj*(ck+2));vector<af>net;vector<ab>aj;struct Proposal{int from,u,aF;};vector<Proposal>list;
vector<int>yz;int zK=0;if(optimize){net.reserve(n*dj+1);net.push_back({0,INF,0,0});aj.reserve(min(650000,n*dj*4));list.reserve(dj*(ck+2));yz.resize(dj*(ck+2)+1);
}const Xq unit=(cr?-1.:1.)*n*zh*br;for(int k=0;k<n;++k){if((k&3)==0&&yy()>=aX)return{};int zy=k-ck,yt=min(n-1,k+ck);aa bH[64]={},aO[64]={},released=0,nextOK=0;
aa full=(aa(1)<<(yt-zy+1))-1;for(int j=max(zy,0);j<=yt;++j){int u=ref[j],p=j-zy;if(rel[u]<=k+1)nextOK|=aa(1)<<p;if(rel[u]<=k)released|=aa(1)<<p;aO[max(0,zc[u]-k)]|=aa(1)<<p;
for(int a:(cr?cd[u]:ye[u]))
if(loc[a]>=zy)bH[p]|=aa(1)<<(loc[a]-zy);
}int dueAt[64],events=0;for(int d=0;d<ck;d++){if(aO[d])dueAt[events++]=d;if(d)aO[d]|=aO[d-1];
}yL.clear();list.clear();pair<Xq,int>alt[64][67];if(yE)for(int i=max(0,zy);i<=yt;i++){int u=ref[i],m=0;auto a=alt[i-zy];a[m++]={-.48,63};a[m++]={-.48,63};Xq far=-1.;
for(int j=max(max(0,zy),i-2*ck-1);j<=min(n,i+2*ck+1);j++){int v=j==n?n:ref[j];if(v==n?zc[u]<n-1:u==v||rel[u]+1>zc[v]||zc[u]+1<rel[v]||
(cr?cf[v][u]:cf[u][v]))continue;
Xq q=cn[u*(n+1)+v];if(j>yt)far=max(far,q);else a[m++]={q,j-zy};
}a[m++]={far,63};sort(a,a+m,greater<>());
}for(const Group& g:yW){aa yq=full&~g.bE;aa ah=yq&released;if(!(g.bE&1))ah&=1;for(int ev=0;ev<events&&ah;++ev){int d=dueAt[ev];aa yc=yq&aO[d];
if(__builtin_popcountll(yc)>=d+1){ah&=yc;break;}
}if(!ah)continue;Xq bY[64]={},future=0;if(yE){aa soon=yq&nextOK;for(aa x=yq;x;x&=x-1){int i=countr_zero(x);auto t=alt[i];while(g.bE>>t->second&1)++t;auto[value,j]=*t++;future+=value;
auto b=t-1;if(ah>>j&1){while(g.bE>>t->second&1)++t;
bY[j]+=value-t->first;}if((ah>>i&1)&&k<n-1){aa rest=yq^(aa(1)<<i);while(b->second!=63){int h=b->second;
if((soon>>h&1)&&!(bH[h]&rest))break;
++b;
}bY[i]+=.78*(value-b->first);
}
}}const Xq*a=&cn[g.aq.u*(n+1)];const Xq*b=&cn[g.bO.u*(n+1)];ad crossed;while(ah){int p=__builtin_ctzll(yq);int u=ref[zy+p];aa bit=aa(1)<<p;yq^=bit;if(ah&bit){ah^=bit;
if(!(bH[p]&~g.bE)){Xq s=g.aq.cA+a[u],t=g.bO.cA+b[u];Xq value=max(s,t)-unit*bf(crossed,zu[u]);if(k==n-1)value+=cn[u*(n+1)+n];End end{value,u,s>=t?g.aq.ci:g.bO.ci};
aa aF=(g.bE|bit)>>1;int h=int((aF*11995408973635179863ULL)>>(64-__builtin_ctz(size)));while(cL[h]==k&&keys[h]!=aF)h=(h+1)&(size-1);if(cL[h]!=k){cL[h]=k;keys[h]=aF;
slot[h]=int(yL.size());yL.push_back({aF,end,empty,value+yE*(future-bY[p])});
}else{auto& e=yL[slot[h]];e.bF=max(e.bF,value+yE*(future-bY[p]));if(end.cA>e.aq.cA){e.bO=e.aq;e.aq=end;}else if(end.cA>e.bO.cA)e.bO=end;
}if(optimize)list.push_back({zK+int(&g-yW.data()),u,slot[h]});
}
}crossed=crossed+zu[u];
}
}if(yL.empty())return{};int generated=yL.size();if(int(yL.size())>dj){nth_element(yL.begin(),yL.begin()+dj,yL.end(),
[](const Group& a,const Group& b){return a.bF>b.bF;});if(optimize){aa yo=(aa(1)<<ck)-1;int hash=int((yo*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while(cL[hash]==k&&keys[hash]!=yo)hash=(hash+1)&(size-1);
if(cL[hash]==k)for(int i=dj;i<int(yL.size());++i)if(yL[i].bE==yo){swap(yL[i],yL[dj-1]);break;
}
}yL.resize(dj);
}if(optimize){int bL=net.size();net.resize(bL+yL.size(),{0,INF,0,0});fill_n(yz.begin(),generated,-1);for(int i=0;i<int(yL.size());++i){aa key=yL[i].bE;
int h=int((key*11995408973635179863ULL)>>(64-__builtin_ctz(size)));while(cL[h]==k&&keys[h]!=key)h=(h+1)&(size-1);if(cL[h]!=k)return{};yz[slot[h]]=bL+i;
}int it=0;for(int j=zK;j<bL;++j){af& bI=net[j];bI.begin=aj.size();for(;it<int(list.size())&&list[it].from==j;++it){const auto& x=list[it];int to=yz[x.aF];
if(to<0)continue;
int u=x.u;ad cN=zu[u];if(cr)swap(cN.xI,cN.zh);net[to].xI=bI.xI+cN.xI;aj.push_back({u,to,bI.xI*cN.zh,0});
}bI.end=aj.size();
}zK=bL;if(aj.size()>850000)return{};
}for(auto& g:yL){auto save=[&](End& e){zo.push_back({e.u,e.ci});e.ci=int(zo.size())-1;
};save(g.aq);if(g.bO.cA>-1e75)save(g.bO);
}yW.swap(yL);
}Seq bW;for(int i=yW[0].aq.ci;i>=0;i=zo[i].ci)bW.push_back(zo[i].u);if(!cr)reverse(bW.begin(),bW.end());bs(bW);if(optimize&&yy()<aX)xE(net,aj,aX,cr);return bW;
}void zJ(Seq ao,int w,Xq aX){if(yy()>=aX||ao.empty())return;vector<af>net;vector<ab>aj;net.reserve(65536);aj.reserve(230000);net.push_back({0,INF,0,0});
vector<int>masks(1,(1<<w)-1),yL;vector<int>lookup(1<<(2*w),-1);int di[zA],yP[zA];for(int k=0;k<n;++k)di[ao[k]]=k;int startLayer=0;for(int k=0;k<n;++k){
if((k&7)==0&&yy()>=aX)return;
int zy=k-w,yt=min(k+w,n-1);for(int j=max(0,zy);j<=yt;++j){int u=ao[j];int bE=0;for(int p:ye[u])if(di[p]>=zy)bE|=1<<(di[p]-zy);
yP[j-zy]=bE;
}int nextLayer=net.size();yL.clear();unsigned ah=0;for(int i=max(0,zy);i<=yt;++i){int u=ao[i];if(Lo[u]<=k&&k<=Hi[u])ah|=1u<<(i-zy);
}for(int bE:masks){int id=startLayer++;net[id].begin=aj.size();I64 xI=net[id].xI;unsigned bM=(bE&1)?ah&~bE:ah&1;for(;bM;bM&=bM-1){int j=__builtin_ctz(bM);
if(yP[j]&~bE)continue;
int u=ao[zy+j],aF=(bE|(1<<j))>>1;if(w>5&&__builtin_popcount(unsigned(aF)>>w)>(w==7?2:1))continue;if(lookup[aF]<nextLayer){lookup[aF]=net.size();
net.push_back({xI+zu[u].xI,INF,0,0});yL.push_back(aF);
}aj.push_back({u,lookup[aF],xI*zu[u].zh,0});
}net[id].end=aj.size();
}masks.swap(yL);if(aj.size()>800000||masks.empty())return;
}xE(net,aj,aX);
}void remix(const Seq& bW,Xq aX,int yv){Seq bB[2];int run=1+yu(6),cG=0;for(int u:bW){if(!yu(run))cG^=1;bB[cG].push_back(u);
}zt(bB[0],bB[1],aX,yv);
}void rescue(Xq aX){for(int k=0;k<90&&yy()<aX&&au.aw>aB;++k){bool back=k%2,unique;auto& net=back?ye:cd;for(int u:cY){auto& aj=net[u];
for(int i=int(aj.size())-1;i>0;--i)swap(aj[i],aj[yu(i+1)]);
}Seq bW=zY(cover(back),back,unique);bs(bW);if(au.aw>aB)bs(cz(bW,back,0));
}for(int it=0;au.aw>aB&&yy()<aX;++it){if(!al.empty()){ag work(al);work.aT(min(aX,yy()+.08),12);if(au.aw>aB)zJ(al,4,aX);if(au.aw>aB&&yy()<aX)
zl(al,14+it%3*5,160,it%2,1e11,0.,min(aX,yy()+.25),true);
if(au.aw<=aB)return;
for(int t=0;t<4&&yy()<aX;++t)remix(al,aX,0);
}if(au.aw<=aB)return;Seq bT(n,-1);bool back=it%2,unique;for(int u:cY){auto& bM=back?cd[u]:ye[u];if(!bM.empty())bT[u]=bM[yu(bM.size())];
}Seq bW=zY(bT,back,unique);bs(bW);for(int dir=0;dir<2;++dir){Seq da=cz(bW,dir,0);bs(da);if(au.aw<=aB)return;if(!da.empty()&&yy()<aX){ag repair(da);
repair.aT(min(aX,yy()+.04),8);
}
}
}
}Seq bundles(const Seq& yo,Xq jitter,bool inverse){struct Block{Seq bW;int rel,zc;Xq aD;bitset<zA>in,yf,yL;
};vector<Block>ax(n);int bQ[zA],yC[zA];for(int k=0;k<n;++k){int u=yo[k];bQ[u]=u;yC[u]=k;auto& b=ax[u];b.bW={u};b.rel=Lo[u];b.zc=Hi[u];
b.yf=cf[u];b.yL=cP[u];b.in.set(u);b.aD=k;
}auto yh=[&](int u,int v){return n*(zF[u][v].bj/max(1.,Q+88000.*(n-1))-zF[u][v].ct*rho);
};vector<tuple<Xq,int,int>>bids;for(int u=0;u<n;++u){const auto& out=bP[u];for(int v:out){const auto& in=inE[v];if(in.empty())continue;Xq cA=yh(u,v);
Xq row=out[0]==v&&out.size()>1?yh(u,out[1]):yh(u,out[0]);Xq col=in[0]==u&&in.size()>1?yh(in[1],v):yh(in[0],v);Xq aU=cA-.5*(row+col);Xq dh=aU+.27*cA+jitter*(cu()-.5);
dh-=.12*abs(yC[u]-yC[v])/n;if(dh>.034)bids.emplace_back(-dh,u,v);
}
}sort(bids.begin(),bids.end());for(auto[bid,u,v]:bids){int a=bQ[u],b=bQ[v];if(a==b)continue;auto& x=ax[a];auto& y=ax[b];int zz=x.bW.size(),sz=zz+y.bW.size();
if(sz>30||x.bW.back()!=u||y.bW.front()!=v||(x.yf&y.in).any())continue;
auto all=x.in|y.in;auto ye=(x.yf|y.yf)&~all;auto cd=(x.yL|y.yL)&~all;if((ye&cd).any())continue;
int lo=max({x.rel,y.rel-zz,int(ye.count())});int hi=min({x.zc,y.zc-zz,n-sz-int(cd.count())});if(lo>hi)continue;for(int z:y.bW)bQ[z]=a;
x.bW.insert(x.bW.end(),y.bW.begin(),y.bW.end());x.rel=lo;x.zc=hi;x.in=all;x.yf=ye;x.yL=cd;x.aD+=y.aD;y.bW.clear();
}vector<pair<Xq,int>>sorted;for(int a=0;a<n;++a){auto& b=ax[a];if(b.bW.empty())continue;Xq k=b.aD/b.bW.size();Xq place=.75*k+.25*(b.rel+b.zc+b.bW.size()-1)*.5;
sorted.emplace_back(place,a);
}sort(sorted.begin(),sorted.end());Seq hint;for(auto[t,a]:sorted){auto& bW=ax[a].bW;hint.insert(hint.end(),bW.begin(),bW.end());
}return cz(hint,inverse,0);
}void chase(Xq cO,Xq bn){if(n<6||yy()>=cO)return;Xq begin=yy();int db=0;struct Weight{float c;int yH;Xq zm;};static Weight zq[zA][zA];static int cL=0;
Xq denom=1./max(1,Q+au.aj.bj);Xq out[zA]={},in[zA]={};auto w=[&](int u,int v){ac z=zF[u][v];return z.bj*denom-z.ct*rho;
};for(int i=0;i<n;i++){if(!bP[i].empty())out[i]=w(i,bP[i][0]);if(!inE[i].empty())in[i]=w(inE[i][0],i);
}if(pr)for(int i=0;i<n;i++){out[i]=.095*out[i]+1.81*yN[0][i];in[i]=.095*in[i]+1.81*yN[1][i];
}auto bD=[&](int u,int v){return zq[u][v].zm;};int cH=0;for(int i=0;i<n;i++)cH+=Hi[i]-Lo[i];bool narrow=cH<n*100&&(!be||cH<60*n);
int yl=0;for(int i=0;i<n;i++)yl+=ye[i].empty();bool yw=!be&&!bh&&yl*7>=n;Xq yQ=(rate>1?.093:bn)/n;int cE[zA]={},turn=0;Seq yW=zE;Xq yf=au.df();
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){Xq t=w(i,j);zq[i][j]={float(t),0,i==n||j==n?0.:.5*(out[i]+in[j])-t};
}static float yO[zA][zA];vector<pair<int,int>>xJ;auto cZ=[&](const Seq& a){Xq p=0;for(int j=1;j<n;j++)p+=yO[a[j-1]][a[j]];return p;
};auto reset=[&](){for(auto[u,v]:xJ){yO[u][v]=0;zq[u][v].c=w(u,v);}xJ.clear();
};auto bump=[&](int k){int u=yW[k-1],v=yW[k];if(!yO[u][v])xJ.push_back({u,v});yO[u][v]+=(be?.083:bh?.045:.064)/n;zq[u][v].c=w(u,v)-yO[u][v];
};Xq drift=(be?.064:bh?.023:.029)/n,wgt[4]={1,1,1,1};int cap=be?790:bh?600:340,delay=be?15:bh?8:21;int cK=0,ai=6;ag cv(zE),r;Xq bR=0;while(yy()<cO){Xq rent=0;if(rate>1){yf=cv.value.df()-bR;
rent=(rate-1)*br*clamp(6.2*(cO-yy())/(cO-begin)-0.54,0.,1.);
}Xq bS=bR,yM=0;Seq az;Xq bC=-1e90;Xq as=au.df();++db;++cL;int op=0;Xq ticket=cu()*accumulate(wgt,wgt+4,0.);while(op<3&&(ticket-=wgt[op])>0)op++;int aS=4+yu(ai);
Xq credit=db%5==0?.25:db%5==1?.76:.56;Xq floorGap=(db%3==0?.28:.43)/n;bool aH=yu(2);Xq xG=yQ*(.3+cu())*(1.25-.82*(yy()-begin)/(cO-begin));bool focus=db%6==0;
if((bh||be)&&yu(10)<(bh?4:2))op=1;
int cut=yu(n+1);if(op==0&&cut){auto& list=bP[cv.at(cut-1)];if(!list.empty())cut=cv.yd[list[yu(min(7,int(list.size())))]];
}if(op==3){int l=min(n-1,aS);cut=yu(n+1-l);if(yu(2))cut+=l;
}for(int z=op==1?(bh?4+yu(28):2+yu(14)):0;z>0;--z){int k=1+yu(n-1);if(bD(cv.at(k-1),cv.at(k))>bD(cv.at(cut-1),cv.at(cut)))cut=k;
}bool beam=rate>1||((yw||!narrow)&&yu(be?24:10));if(beam){struct Item{ag r;int yc;Xq yR;
};struct Pick{ae m;zB v;int yL,who,u,vv;Xq cA,tax;
};static Item pool[2][9];Item*bx=pool[0],*yi=pool[1];int zC=1;bx[0].yc=cut;bx[0].yR=bR;Xq zv=.82+.17*cu();int zL=bh&&!be?6+yu(4):3+yu(5);for(int z=0;z<min(aS,bh?21:17)&&yy()<cO;z++){
Pick top[10];int num=0;Xq yX=yf-(be?.37:.24)/n;Xq zO=au.df();for(int j=0;j<zC;j++){auto& bI=bx[j];auto& p=z?bI.r:cv;int k=bI.yc;zq[p.at(k-1)][p.at(k)].yH=cL;
Xq ao=p.value.df()-bI.yR;auto zf=[&](auto item){constexpr int bG=decltype(item)::value;auto zH=[&](int a,int b,int d,int u,int v,I64 aQ,Xq xL){if(xL+.3*xG<=yX)return;
xL+=.3*xG*cu();if(xL<=yX)return;int yd=num;for(int r=0;r<num;r++)if(top[r].u==u&&top[r].vv==v){yd=r;break;}if(yd<num&&xL<=top[yd].cA)return;
int l=p.at(a-1),x=p.xA[a],m=p.xA[b-1],y=p.xA[b],h=p.xA[d-1],t=p.at(d);ae mv{a,b,b,d};zB tsol;if(bG!=1&&!p.legal(mv))return;
tsol={p.value.aw+aQ,p.value.aj+zF[l][y]+zF[m][t]+zF[h][x]-zF[l][x]-zF[m][y]-zF[h][t]};if(tsol.df()>zO+1e-13)xL=1e10;
Xq pen=bI.yR+yO[l][y]+yO[m][t]+yO[h][x]-yO[l][x]-yO[m][y]-yO[h][t];if(yd==num)num=min(num+1,zL);while(yd&&top[yd-1].cA<xL){top[yd]=top[yd-1];yd--;}
top[yd]={mv,tsol,u==l?a:u==m?d:a+d-b,j,u,v,xL,pen};if(num==zL)yX=top[num-1].cA;
};auto push=[&](int a,int b,int d)__attribute__((always_inline)){if(a<0||d>n||a>=b||b>=d)return;if constexpr(bG!=1)if(a+d-b>Hi[p.xA[a]]||Lo[p.xA[b]]>a)return;
I64 aQ=bG==0?0:bf(p.cg[b]-p.cg[a],p.cg[d]-p.cg[b]);if(bG&&p.value.aw+aQ>aB)return;
int l=p.at(a-1),x=p.xA[a],m=p.xA[b-1],y=p.xA[b],h=p.xA[d-1],t=p.at(d);auto& left=zq[l][y];auto& right=zq[m][t];auto& mid=zq[h][x];
Xq g=k==a?right.zm:k==d?left.zm:mid.zm;
Xq best=db%4?max(max(left.zm,right.zm),mid.zm):g;
Xq q=ao+left.c+right.c+mid.c-zq[l][x].c-zq[m][y].c-zq[h][t].c-aQ*br;
Xq xL=q+zv*best-rent*(p.value.aw+aQ-cv.value.aw);
if(xL+.3*xG<=yX)return;
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(best>g){if(left.zm==best)u=l,v=y;else if(right.zm==best)u=m,v=t;else u=h,v=x;}
if(zq[u][v].yH!=cL)zH(a,b,d,u,v,aQ,xL);
};if constexpr(bG<2){int a[50],b[50],A=0,B=0;bitset<zA>F,G;F.set(k);G.set(k);auto add=[&](int i,bool zy){if(i<0||i>n)return;if(zy&&!F[i])a[A++]=i,F.set(i);
if(!zy&&!G[i])b[B++]=i,G.set(i);
};int h=z?4:7;for(int s=-h;s<=h;s++)add(k+s,true),add(k+s,false);int l=A,r=B;if(k)for(int v:bP[p.xA[k-1]]){add(p.yd[v],true);if(A-l>=(bG==0?(z?9:16):z?10:15))break;
}if(k<n)for(int v:inE[p.xA[k]]){add(1+p.yd[v],false);if(B-r>=(bG==0?(z?9:16):z?10:15))break;
}const bool weak=bG==0||db%4!=0;struct Side{int i,l,r;float old,bi;int mark;Xq gap;ad off;
};int bw=p.at(k-1),bm=p.at(k);float old=zq[bw][bm].c;auto load=[&](int i,bool zy){int l=p.at(i-1),r=p.at(i);
auto& edge=zy?zq[bw][r]:zq[l][bm];return Side{i,l,r,zq[l][r].c,edge.c,edge.yH,edge.zm,bG?p.cg[i]-p.cg[k]:ad{}};
};auto xH=[&]<int mode=0>(const Side& L,const Side& R)__attribute__((always_inline)){int i=L.i,jj=R.i;int a,b,d;if constexpr(mode==1){a=i;b=jj;d=k;}else if constexpr(mode==2){a=jj;b=k;d=i;}
else if constexpr(mode==3){a=k;b=i;d=jj;}else if(k<i&&i<jj)a=k,b=i,d=jj;else if(i<jj&&jj<k)a=i,b=jj,d=k;
else if(jj<k&&k<i)a=jj,b=k,d=i;else return;
if constexpr(bG==0)if(a+d-b>Hi[p.xA[a]]||Lo[p.xA[b]]>a)return;
if(weak&&(L.mark==cL||R.mark==cL))return;
auto& e=zq[L.l][R.r];if(e.yH==cL)return;I64 aQ=0;
if constexpr(bG==1){aQ=bf(L.off,R.off);if(p.value.aw+aQ>aB)return;
}Xq q;if(a==k)q=ao+L.bi+e.c+R.bi-old-L.old-R.old;else if(d==k)q=ao+e.c+R.bi+L.bi-L.old-R.old-old;else q=ao+R.bi+L.bi+e.c-R.old-old-L.old;q-=aQ*br;
Xq xL=q+zv*e.zm;if constexpr(bG)if(rent)xL-=rent*(p.value.aw+aQ-cv.value.aw);
Xq gap=weak?max(L.gap,R.gap):e.zm;
if(gap>e.zm)xL+=zv*(gap-e.zm);
if(xL+.3*xG<=yX)[[likely]]return;
int u=L.l,v=R.r;if(gap>e.zm){if(L.gap>R.gap)u=bw,v=L.r;else u=R.l,v=bm;}
zH(a,b,d,u,v,aQ,xL);
};Side zy[50],yt[50];for(int y=0;y<B;y++)yt[y]=load(b[y],false);int first=min(k,h);
for(int x=0;x<A;x++){int i=a[x];zy[x]=load(i,true);if(weak&&zy[x].mark==cL)continue;
if(i<k){for(int y=max(0,i-k+first+1);y<first;y++)xH.template operator()<1>(zy[x],yt[y]);for(int y=r;y<B;y++)xH(zy[x],yt[y]);}
else{for(int y=0;y<first;y++)xH.template operator()<2>(zy[x],yt[y]);for(int y=min(r,first+i-k);y<r;y++)xH.template operator()<3>(zy[x],yt[y]);for(int y=r;y<B;y++)xH(zy[x],yt[y]);}
}if(bG==0||db%4!=0){for(int x=0;x<(bG?A:l);x++){int w=bG?(z?5:9):(z?9:16);for(int v:bP[zy[x].l]){int i=p.yd[v];if(!G[i])xH(zy[x],load(i,false));if(!--w)break;
}
}for(int y=0;y<(bG?B:r);y++){int w=bG?(z?5:9):(z?9:16);for(int v:inE[yt[y].r]){int i=p.yd[v]+1;if(!F[i])xH(load(i,true),yt[y]);if(!--w)break;
}
}
}for(int x=l;x<A;x++)for(int t=1;t<=h+1;t++){int v=a[x]+t;if(v<=n&&!G[v])xH(zy[x],load(v,false));
}for(int y=r;y<B;y++)for(int t=1;t<=h+1;t++){int u=b[y]-t;if(u>=0&&!F[u])xH(load(u,true),yt[y]);
}
}else{int L=z?7:10;if(k){int cnt=yw?(z?6:10):(z?10:14);for(int u:bP[p.xA[k-1]]){int i=p.yd[u];if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--cnt)break;
}
}if(k<n){int cnt=yw?(z?6:10):(z?10:14);for(int u:inE[p.xA[k]]){int i=p.yd[u]+1;if(i<k)for(int w=1;w<=L;w++){push(i-w,i,k);if(w<4)push(i,k,k+w);}if(!--cnt)break;
}
}int r=yw?(z?6:12):(z?13:23);for(int i=1;i<=r;i++)for(int w=1;w<=3;w++){push(k,k+i,k+i+w);push(k-i-w,k-i,k);if(w<=2)push(k-i,k,k+w);
}
}
};if(yw&&db%9){int yk=z?(z<3?5:4):8;auto ze=[&](int a,int b,int c,int d){int l=p.at(a-1),x=p.xA[a],m=p.xA[b-1],f=p.xA[b],w=p.xA[c-1],y=p.xA[c],r=p.xA[d-1],t=p.at(d);
int sh=(d-c)-(b-a);if(sh<0&&(Lo[f]>b+sh||Lo[w]>c-1+sh))return;if(sh>0&&(Hi[f]<b+sh||Hi[w]<c-1+sh))return;
I64 aQ=bf(p.cg[b]-p.cg[a],p.cg[d]-p.cg[b])+bf(p.cg[c]-p.cg[b],p.cg[d]-p.cg[c]);if(p.value.aw+aQ>aB)return;
Xq xL=ao+zq[l][y].c+zq[w][x].c+zq[m][t].c+zq[r][f].c-zq[l][x].c-zq[m][f].c-zq[w][y].c-zq[r][t].c-aQ*br-rent*(p.value.aw+aQ-cv.value.aw);Xq g=max(max(bD(l,y),bD(w,x)),max(bD(m,t),bD(r,f)));
xL+=zv*g;if(xL+xG*.27<=yX)return;
int yL=a,u=l,v=y;if(g>bD(l,y)){if(g==bD(w,x))u=w,v=x,yL=c+sh;else if(g==bD(m,t))u=m,v=t,yL=d;else u=r,v=f,yL=b+sh;}
if(zq[u][v].yH==cL)return;
xL+=xG*.27*cu();if(xL<=yX)return;int yd=num;
for(int q=0;q<num;q++)if(top[q].u==u&&top[q].vv==v){yd=q;break;}
if(yd<num&&top[yd].cA>=xL)return;
ae mv{a,b,c,d};if(sh>0){
for(int i=b;i<c;i++)if(i+sh>Hi[p.xA[i]])return;
}else if(sh<0){for(int i=b;i<c;i++)if(i+sh<Lo[p.xA[i]])return;
}zB zg{p.value.aw+aQ,p.value.aj+zF[l][y]+zF[w][x]+zF[m][t]+zF[r][f]-zF[l][x]-zF[m][f]-zF[w][y]-zF[r][t]};if(zg.df()>zO+1e-13)xL=1e10;
Xq tax=bI.yR+yO[l][y]+yO[w][x]+yO[m][t]+yO[r][f]-yO[l][x]-yO[m][f]-yO[w][y]-yO[r][t];if(yd==num)num=min(num+1,zL);while(yd&&top[yd-1].cA<xL){top[yd]=top[yd-1];yd--;}
top[yd]={mv,zg,yL,j,u,v,xL,tax};if(num==zL)yX=top[num-1].cA;
};bitset<zA>cE;struct CutMemo{int yt[8],zy[8],until[8];};CutMemo mem[2];for(int ys=0;ys<2;ys++){auto& e=mem[ys];int o=ys?n-k:k,H=min(yk,n-o);int bH=0,xC=n,far=n;
unsigned yK=0;for(int i=0;i<H;i++){int u=p.xA[ys?n-1-o-i:o+i];int low=ys?n-1-Hi[u]:Lo[u],hi=ys?n-1-Lo[u]:Hi[u];bH=max(bH,low-i);for(int v:ys?cd[u]:ye[u]){
int h=ys?n-1-p.yd[v]:p.yd[v];if(h<o)bH=max(bH,h+1);
}e.yt[i]=bH;xC=min(xC,hi-o-i);e.zy[i]=i+1+xC;for(int v:ys?ye[u]:cd[u]){int h=ys?n-1-p.yd[v]:p.yd[v];if(h<=o+i)continue;if(h<o+H)yK|=1u<<(h-o);else far=min(far,h);
}yK&=~(1u<<i);e.until[i]=yK?o+countr_zero(yK):far;
}
}auto extend=[&](int x,int y,bool reverse){if(reverse){int tmp=x;x=n-y;y=n-tmp;}int D=y-x,maxR=min(yk,n-y),maxL=min(yk,D-1);if(!maxR||!maxL)return;
auto at=[&](int i){return p.xA[reverse?n-1-i:i];};auto zp=[&](int u){return reverse?n-1-p.yd[u]:p.yd[u];};auto late=[&](int u){return reverse?n-1-Lo[u]:Hi[u];};
auto zd=[&](int u){return reverse?n-1-Hi[u]:Lo[u];};if(zd(at(y))>x||late(at(x))<y+1-maxL)return;int count=0;auto& e=mem[reverse];if(y==(reverse?n-k:k)){
while(count<maxR&&x>=e.yt[count])++count;
}else for(int t=y;t<y+maxR;t++){int u=at(t);if(zd(u)>t-D)break;bool good=true;for(int v:reverse?cd[u]:ye[u])if(unsigned(zp(v)-x)<unsigned(D)){good=false;break;}
if(!good)break;
count++;
}if(!count)return;int must=x,xC=n;for(int zz=1;zz<=maxL;zz++){int yD;if(x==(reverse?n-k:k)){if(y>e.until[zz-1])continue;yD=min(count,e.zy[zz-1]-D);
}else{int u=at(x+zz-1);xC=min(xC,late(u)-(x+zz-1));for(int v:reverse?ye[u]:cd[u])if(zp(v)<y)must=max(must,zp(v)+1);if(must>x+zz)continue;yD=min(count,zz+xC-D);
}if(yD<1)continue;unsigned bits=(1u<<yD)-1;if(z)bits&=1u|(7u<<max(0,zz-2));while(bits){int r=1+countr_zero(bits);bits&=bits-1;if(reverse)ze(n-y-r,n-y,n-x-zz,n-x);
else ze(x,x+zz,y,y+r);
}
}
};auto cb=[&](int i){if(abs(i-k)<2||cE[i])return;cE[i]=true;int x=min(i,k),y=max(i,k);extend(x,y,false);extend(x,y,true);
};if(k){int m=z?7:14;for(int v:bP[p.xA[k-1]]){cb(p.yd[v]);if(!--m)break;}}if(k<n){int m=z?7:14;for(int v:inE[p.xA[k]]){cb(1+p.yd[v]);if(!--m)break;}}
for(int t=2;t<=(z?3:7);t++){if(k>=t)cb(k-t);if(k+t<=n)cb(k+t);
}
}if(be)zf(integral_constant<int,0>{});else if(bh)zf(integral_constant<int,1>{});else zf(integral_constant<int,2>{});
}if(!num)break;zC=num;for(int j=0;j<num;j++){auto& p=top[j];auto& item=yi[j];item.yc=p.yL;item.yR=p.tax;auto& row=item.r;row.zr(z?bx[p.who].r:cv,p.m,p.v);
Xq cA=p.v.df()-p.tax-rent*(p.v.aw-cv.value.aw);if(cA>max(bC,yf-(be?.24:.16)/n)){bC=cA;az=row.xA;yM=p.tax;}
}if(au.df()>as+1e-12)break;swap(bx,yi);
}
}else{r=cv;r.zN=aB+aB/800;r.yR=3;for(int t=0;t<aS&&yy()<cO;t++){ae aq{};zB da;Xq bo=-1e9,aM=-(t?.62:.48)/n;int yL=-1;Xq ci=-1e9,bO=-1e9,cV=-1e9;
zB ins;int send=0;ae chosen{};Xq av=.019/n;auto bK=[&](ae m){auto[a,b,c,d]=m;int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(zq[l][u].yH==cL||zq[y][q].yH==cL)return;
Xq aU=zq[l][u].c+zq[y][q].c-zq[l][x].c-zq[z][q].c;if(b==c)aU+=zq[z][x].c-zq[y][u].c;
else aU+=zq[z][r.xA[b]].c+zq[r.xA[c-1]][x].c-zq[y][r.xA[b]].c-zq[r.xA[c-1]][u].c;
ad X=r.cg[b]-r.cg[a],Y=r.cg[c]-r.cg[b],Z=r.cg[d]-r.cg[c];I64 dc=bf(X,Y+Z)+bf(Y,Z);
I64 aw=r.value.aw+dc;if(aw>r.zN)return;Xq bj=aU-br*(dc+3*(max(0LL,aw-aB)-max(0LL,r.value.aw-aB)));if(bj<=aM)return;Xq weak=-1e8;int carry=-1;
auto check=[&](int i,int j,int k){Xq xL=bD(i,j);if(xL>weak){weak=xL;carry=k;}};check(l,u,a);check(y,q,d);if(b==c){if(zq[z][x].yH==cL)return;check(z,x,a+d-c);
}else{if(zq[z][r.xA[b]].yH==cL||zq[r.xA[c-1]][x].yH==cL)return;check(z,r.xA[b],a+d-c);check(r.xA[c-1],x,a+d-b);
}Xq yV=bj+min(floorGap,weak)*credit+xG*cu();zB v;if(yV+av<bo||yV<=cV||r.test(m,-1e50,v)<=-1e50)return;if(yV>ci){cV=bO;bO=ci;ci=yV;chosen=m;ins=v;send=carry;
}else if(yV>bO){cV=bO;bO=yV;}else cV=yV;
};const int H=aH?2:yu(3)?4:9;auto yx=[&](int i){if(i==cut||cE[i]==turn)return;cE[i]=turn;ci=bO=cV=-1e9;int a=min(cut,i),b=max(cut,i);
const int bm=r.at(a-1),cS=r.at(b);int x=r.xA[a],y=r.xA[b-1];if(b<n&&a>=Lo[cS]){int hi=min({n-b,H,Hi[x]-a});for(int k=1;k<=hi;k++){if(Lo[r.xA[b+k-1]]>a+k-1)break;
bK({a,b,b,b+k});
}
}if(a&&b-1<=Hi[bm]){int hi=min({a,H,a-Lo[x]});for(int k=1;k<=hi;k++){if(Hi[r.xA[a-k]]<b-k)break;bK({a-k,a,a,b});
}
}if(b-a>1){int hi=min(b-a-1,H);for(int k=1;k<=hi;k++){if(b-k>Hi[x]||Lo[r.xA[a+k]]>a)continue;bK({a,a+k,a+k,b});
}hi=min(hi,b-a-1-hi);for(int k=1;k<=hi;k++){if(a+k-1<Lo[y]||Hi[r.xA[b-k-1]]<b-1)continue;bK({a,b-k,b-k,b});
}
}if(b<n&&Lo[cS]<=a&&Hi[x]>=b){bK({a,a+1,b,b+1});if(b-a>2&&b+1<n){bK({a,a+2,b,b+2});if(!aH){bK({a,a+1,b,b+2});bK({a,a+2,b,b+1});}if(focus&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){bK({a,a+1,b,b+i});bK({a,a+2,b,b+i});if(b-a>i){bK({a,a+i,b,b+1});bK({a,a+i,b,b+i});}
}
}
}
}if(ci>-1e8){Xq bF=ci+min(av,.23*(ci-bO+(aH?0:ci-cV)));if(bF>bo){bo=bF;aq=chosen;da=ins;yL=send;aM=max(aM,bo-av-floorGap*credit-xG);
}
}
};++turn;int rad=narrow?17:aH?7:yu(4)?21:65;for(int i=max(0,cut-rad);i<=min(n,cut+rad);i++)yx(i);
if(cut){int cnt=aH?9:23;for(int v:bP[r.xA[cut-1]]){yx(r.yd[v]);if(!--cnt)break;}}if(cut<n){int cnt=aH?9:23;for(int v:inE[r.xA[cut]]){yx(r.yd[v]+1);if(!--cnt)break;}}
if(!aq.end)break;
for(int k:{aq.start,aq.leftEnd,aq.rightStart,aq.end})zq[r.at(k-1)][r.at(k)].yH=cL;
auto[a,b,c,d]=aq;
auto yR=[&](int k){return yO[r.at(k-1)][r.at(k)];};bS-=yR(a)+yR(b)+yR(d)+(b==c?0:yR(c));r.apply(aq,da);bS+=yR(a)+yR(a+d-c)+yR(d)+(b==c?0:yR(a+d-b));
if(au.df()>as+1e-12){break;}if(t>=1&&r.value.aw<=aB&&r.value.df()-bS>bC&&r.value.df()-bS>yf-.175/n){bC=r.value.df()-bS;yM=bS;az=r.xA;
}if(r.value.df()<as-1./n)break;cut=yL;
}
}if(!bh&&db%87==0)aI(zE,beam?cv.xA:r.xA,yu(2),cO);bool win=au.df()>as+1e-12;if(win){cK=0;ai=max(6,ai-2);}else if(++cK%84==0)ai=min(19,ai+3);
wgt[op]=.98*wgt[op]+.02*(win?12:bC>yf?2:.28);if(win||cK>=cap){if(cK>=cap||xJ.size()>30)reset();cK=0;yW=zE;cv=ag(zE);bR=cZ(zE);yf=au.df()-bR;
}else if(bC+yM>as-(be?1.28:.86)/n&&bC>yf+drift*log(cu())){yW=move(az);yf=bC;bR=yM;cv=ag(yW);
}if(cK&&cK%delay==0){for(int z=0;z<1+ai/7;z++){int k=1;Xq aq=-1e9;for(int x=0;x<25;x++){int j=1+yu(n-1),u=yW[j-1],v=yW[j];Xq s=(.04/n+bD(u,v))/(1+30*n*yO[u][v]);
if(s>aq){aq=s;k=j;}
}bump(k);
}bR=cZ(yW);yf=cv.value.df()-bR;
}
}reset();
}void search(){if(zs()){za=true;return;}const Xq hard=bA-.015;Xq aY=min(hard,max(yy()+.75,bA*.35));if(!bh)exactLayers(min(hard*.2,yy()+.11));if(settled())return;
int range=0;for(int u=0;u<n;u++)range+=Hi[u]-Lo[u];if(range<=n*75&&!bh)aY=hard-.02;if((range>=n*95&&bh)||(range>=n*60&&be&&!bh))
aY=min(aY,yy()+(be?.32:.39));
if(!be&&!bh&&aE.aw>=aB-aB/200&&range>60*n)aY=hard*.28;
if(au.aw>aB)rescue(hard);
if(au.aw>aB||yy()>=aY)return;
yj();if(bh){bs(yI(max(1.,Q+91000.*(n-1)),0.,0.,aY*.28));if(be){
for(int t=0;t<3&&!za&&yy()<aY*.30;++t){int denom=max(1,Q+au.aj.bj);bs(yI(denom,0.,0.,min(aY*.30,yy()+.29)));if(Q+au.aj.bj==denom)break;
}
}
}if(za)return;ag greedy(zE);greedy.aT(min(aY,yy()+.14),16);if(be&&bh)yr(min(aY,yy()+.65));int cH=0;for(int u=0;u<n;++u)cH+=Hi[u]-Lo[u];bool bC=!bh&&cH<75*n;Seq ya=al;
if(!bh&&aE.aw<aB-aB/200){for(int cN=0;cN<4&&yy()<aY*.13;++cN){Seq bW=bundles(cN<2?al:zE,.02+cN*.019,cN%2);if(aZ(bW).aw>aB)continue;ag cD(bW);bs(bW);
cD.aT(min(aY,yy()+.023),5);aI(zE,cD.xA,cN%2,min(aY,yy()+.012));
}
}Xq recent=au.df();int cK=0;for(int ca=0;yy()<aY;++ca){if(au.df()>recent+1e-8){recent=au.df();cK=0;}else++cK;if(cK>=5&&yy()>.94&&(n<=68||cH<=9*n))break;
bool cX=!be&&aE.aw>=aB-aB/200;if(bC&&!cX&&yy()<aY){int w=ca%3==0?19:ca%3==1?24:15;int zL=min(ca%3==0?1200:850,348000/n);Seq cD=zl(zE,w,zL,ca%2,1.,.95,
min(aY,yy()+1.24),true,ca%3==1?.46:.79);if(aZ(cD).aw<=aB){ag tune(cD);tune.aT(min(aY,yy()+.03),5);
}
}if(!bh&&yy()<aY){int w=cX?5:(ca%3==0?4:ca%3==1?7:9);zJ(zE,w,min(aY,yy()+(cX?.25:.12)));
}if(cX&&!bh&&yy()<aY){int ck=ca%3==0?14:ca%3==1?21:10;int dj=min(520,106000/n);zl(ca%3==0?al:zE,ck,dj,ca%2,
max(1.,yG*(ca%2?.90:1.04)),ca%3==0?.0:.35,
min(aY,yy()+.49),true);
}if(ca&&!bh){Xq aX=min(aY,yy()+.035);for(int k=0;k<3&&yy()<aX;++k)remix(zE,aX,cX?10:2);
}if(be&&bh&&ca)yr(min(aY,yy()+.15));Seq old=zE;Seq bW=zE;if(ca%4==2&&(cX||bh||ca>4)){Seq bO=(!cX&&!bh)?
bundles(al,.1,yu(2)):cz(al,yu(2),.6+cu()*2.);zB v=aZ(bO);if(v.aw<=aB){bs(bO);bW=move(bO);
}else if(cX)bW=al;
}if(ca&&bh&&ca%3==1){Seq bO=yI(max(1,Q+au.aj.bj),be?0.:5.,.02*cu(),min(aY,yy()+.12));if(aZ(bO).aw<=aB){bs(bO);bW=move(bO);
}
}ag work(move(bW));Xq slice=clamp(.05+n*.0018,.15,1.0);if(!be&&!cX)slice*=.62;if(cX)slice*=.83;if(cX&&!bh)slice*=.45;if(bC&&!cX)slice*=.39;Xq reserve=bh?0.:.10;
anneal(work,min(aY-reserve,yy()+slice),ca);if(!bh&&yy()<aY){Xq aX=min(aY,yy()+.050);aI(zE,work.xA,ca&1,aX);aI(zE,ya,!(ca&1),aX);aI(zE,old,ca&1,aX);ya=work.xA;
}if(yy()>=aY-reserve-.001&&reserve>0){zJ(zE,4,aY);break;
}ag polish(zE);polish.aT(min(aY,yy()+.06),8);
}
}
}int main(int argc,char**argv){using namespace routing;if(argc>2)bA=std::atof(argv[2]);if(argc>3)cM=std::strtoull(argv[3],nullptr,10);if(!readProblem())return 0;search();if(!za&&!settled()&&au.aw<=aB)chase(bA-.016,be?.143:bh?.071:.089);if(zE.empty())zE=cY;
for(int i=0;i<n;i++)printf("%d%c",zE[i]+1,i+1==n?'\n':' ');
}
