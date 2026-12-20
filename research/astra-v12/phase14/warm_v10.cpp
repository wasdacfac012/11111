#include <bits/stdc++.h>
using namespace std;
namespace astra17compat {
template<class To,class From>
inline To bit_cast(const From& x) noexcept {
 static_assert(sizeof(To)==sizeof(From),"bit cast width");
 static_assert(std::is_trivially_copyable<To>::value&&std::is_trivially_copyable<From>::value,"bit cast trivial");
 To y; std::memcpy(&y,&x,sizeof(To)); return y;
}
template<class U> inline int countr_zero(U x) noexcept {
 static_assert(std::is_unsigned<U>::value,"unsigned bit count");
 static_assert(sizeof(U)<=sizeof(unsigned long long),"bit count width");
 if(!x)return std::numeric_limits<U>::digits;
 if constexpr(sizeof(U)<=sizeof(unsigned))return __builtin_ctz(static_cast<unsigned>(x));
 else return __builtin_ctzll(static_cast<unsigned long long>(x));
}
}
#pragma GCC optimize("O3")
namespace routing{using C=double;using Xb=long long;using S=vector<int>;using Zi=chrono::steady_clock;constexpr int K=501;constexpr Xb Xh=(1LL<<61);
constexpr C Xm=2e-6;const auto YL=Zi::now();C bA=4.30;C yy(){return chrono::duration<C>(Zi::now()-YL).count();}uint64_t cM=20261208;unsigned Zj(){
cM ^=cM>>12;cM ^=cM<<25;cM ^=cM>>27;return(cM*2685821657736338717ULL)>>32;
}int yu(int count){return(uint64_t(Zj())*count)>>32;}C cu(){return(Zj()+0.5)/4294967296.;}struct QS{char zM[65536];size_t bL=0,size=0;int O(){if(bL==size){
size=fread(zM,1,sizeof zM,stdin);bL=0;if(!size)return -1;
}return zM[bL++];
}Xb bJ(bool Yd=false){int c=O();while(c>=0&&c<=' ')c=O();Xb Xa=0;while(c>='0'&&c<='9'){Xa=10*Xa+c-'0';c=O();
}if(!Yd)return Xa;Xa*=1000;if(c=='.'){int Ye=100;for(c=O();c>='0'&&c<='9';c=O(),Ye/=10)
Xa+=Ye*(c-'0');
}return Xa;
}
}bq;struct ac{int bj=0,ct=0;ac operator+(ac b)const{return{bj+b.bj,ct+b.ct};}ac operator-(ac b)const{return{bj-b.bj,ct-b.ct};}
};struct ad{Xb xI=0,zh=0;ad operator+(ad b)const{return{xI+b.xI,zh+b.zh};}ad operator-(ad b)const{return{xI-b.xI,zh-b.zh};}
};Xb bf(ad a,ad b){return b.xI*a.zh-a.xI*b.zh;}int n,Q,Lo[K],Hi[K];Xb aB,bd;C br;ad zu[K];ac zF[K][K];int yb[K][K];S ye[K],cd[K],cY;
bitset<K>cf[K],cP[K];bool bh=true,be=true;struct zB{Xb aw=Xh;ac aj;C df()const{return log(max(1e-100,C(Q+aj.bj)))- aw*br - aj.ct*Xm;
}bool Yf(const zB& bO)const{if(aw==Xh)return false;if(aw>aB||bO.aw>aB)return aw<bO.aw;return df()>bO.df()+1e-13;
}
};zB au,aE;S zE,al;std::string warm_checkpoint_file;
void warm_checkpoint(){
 if(warm_checkpoint_file.empty()||au.aw>aB||zE.size()!=size_t(n))return;
 std::string tmp=warm_checkpoint_file+".tmp";
 FILE* f=fopen(tmp.c_str(),"w");if(!f)return;
 bool ok=true;
 for(int k=0;k<n;k++)if(fprintf(f,"%d%c",zE[k]+1,k+1==n?'\n':' ')<0)ok=false;
 if(fclose(f)!=0)ok=false;
 if(ok)rename(tmp.c_str(),warm_checkpoint_file.c_str());
}
bool readProblem(){n=bq.bJ();if(n<1||n>=K)return false;Xb YM=bq.bJ();aB=bq.bJ();br=1./aB;for(int i=0;i<n;++i){Q+=bq.bJ(true);
zu[i]={bq.bJ(),bq.bJ()};bd+=YM*zu[i].zh+bq.bJ()*zu[i].xI;if(bf(zu[i],zu[0]))be=false;
}for(int i=0;i<n;++i)for(int j=0;j<n;++j)zF[i][j].bj=bq.bJ(true);for(int i=0;i<n;++i)for(int j=0;j<n;++j){auto& e=zF[i][j];e.ct=bq.bJ(true);yb[i][j]=(e.bj<<13)+e.ct;}
int m=bq.bJ();bh=(m==0);while(m--){int u=bq.bJ()-1,v=bq.bJ()-1;cd[u].push_back(v);ye[v].push_back(u);
}S yU(n);for(int u=0;u<n;++u){Lo[u]=bq.bJ()-1;Hi[u]=bq.bJ()-1;bh &=Lo[u]==0&&Hi[u]==n-1;yU[u]=ye[u].size();if(!yU[u])cY.push_back(u);
}for(int i=0;i<n;++i){if(i>=int(cY.size()))return false;int u=cY[i];Lo[u]=max(Lo[u],int(cf[u].count()));for(int v:cd[u]){cf[v]|=cf[u];cf[v].set(u);
Lo[v]=max(Lo[v],Lo[u]+1);if(!--yU[v])cY.push_back(v);
}
}for(int i=n-1;i>=0;--i){int v=cY[i];Hi[v]=min(Hi[v],n-1-int(cP[v].count()));for(int u:ye[v]){cP[u]|=cP[v];cP[u].set(v);Hi[u]=min(Hi[u],Hi[v]-1);
}if(Hi[v]<Lo[v])return false;
}return true;
}zB aZ(const S& W){if(int(W.size())!=n)return{};zB Xa{bd,{}};Xb Zk=0;bitset<K>cE;int bw=n;for(int k=0;k<n;++k){int u=W[k];
if(u<0||u>=n||cE[u]||Lo[u]>k||Hi[u]<k)return{};
for(int v:ye[u])if(!cE[v])return{};
cE.set(u);Xa.aw+=Zk*zu[u].zh;Zk+=zu[u].xI;Xa.aj=Xa.aj+zF[bw][u];
bw=u;
}return Xa;
}void bs(const S& W){zB v=aZ(W);if(v.aw<aE.aw){aE=v;al=W;
}if(v.Yf(au)){au=v;zE=W;warm_checkpoint();
}
}bool smallProblem(){if(n>20)return false;const int Xv=(1<<n)-1;S yP(n),ah(n),ai(Xv+1);vector<Xb>cS(Xv+1,Xh);for(int u=0;u<n;++u){
for(int v:ye[u])yP[u]|=1<<v;
for(int i=Lo[u];i<=Hi[u];++i)ah[i]|=1<<u;
}for(int bE=1;bE<=Xv;++bE)
ai[bE]=ai[bE&(bE-1)]+zu[__builtin_ctz(bE)].xI;
cS[Xv]=0;for(int bE=Xv-1;bE>=0;--bE){for(int s=ah[__builtin_popcount(bE)]&~bE;s;s&=s-1){int u=__builtin_ctz(s);
if(!(yP[u]&~bE))
cS[bE]=min(cS[bE],cS[bE|(1<<u)]+ai[bE]*zu[u].zh);
}
}S bN;int bE=0;for(int k=0;k<n;++k){for(int s=ah[k]&~bE;s;s&=s-1){int u=__builtin_ctz(s),O=bE|(1<<u);if(!(yP[u]&~bE)&&cS[bE]==cS[O]+ai[bE]*zu[u].zh){
bN.push_back(u);bE=O;break;
}
}
}bs(bN);if(n>11)return false;bN.clear();bool aV=true;int Yg=0;auto XU=[&](auto&& Zl,int de,zB YN,int yf)->void{if((++Yg&4095)==0&&yy()>bA*.55)aV=false;
if(!aV)return;
if(de==Xv){if(YN.Yf(au))bs(bN);return;
}for(int s=ah[bN.size()]&~de;s;s&=s-1){int u=__builtin_ctz(s),O=de|(1<<u);Xb aw=YN.aw+ai[de]*zu[u].zh;if(yP[u]&~de||aw+cS[O]>aB)continue;bN.push_back(u);
Zl(Zl,O,{aw,YN.aj+zF[yf][u]},u);bN.pop_back();if(!aV)break;
}
};XU(XU,0,{bd,{}},n);return aV;
}S cz(const S& XV,bool am,C Yh){S zc(n),Xf(n),xC(n),yU(n),Xo(n);for(int k=0;k<n;++k){int u=XV[k];Xo[u]=am?n-1-k:k;Xf[u]=am?n-1-Hi[u]:Lo[u];
zc[u]=am?n-1-Lo[u]:Hi[u];++xC[zc[u]];yU[u]=(am?cd[u]:ye[u]).size();
}for(int i=0,cZ=0;i<n;++i){cZ+=xC[i];xC[i]=i+1-cZ;
}S cq;int bw=n;C yQ=max(1.,Q+80000.*(n-1));for(int i=0;i<n;++i){int ay=i;while(ay<n&&xC[ay]>0)++ay;int cb=-1;C aq=-1e100;for(int u=0;u<n;++u){
if(yU[u]||Xf[u]>i||zc[u]>ay)continue;
ac aW=am?zF[u][bw]:zF[bw][u];C Yi=-C(Xo[u])/n;if(Yh>0)
Yi+=Yh*(n*(aW.bj/yQ-Xm*aW.ct)+.04*cu());
if(Yi>aq){aq=Yi;cb=u;}
}if(cb<0)return{};yU[cb]=-1;for(int v:(am?ye[cb]:cd[cb]))--yU[v];for(int j=i+1;j<zc[cb];++j)--xC[j];cq.push_back(cb);bw=cb;
}if(am)reverse(cq.begin(),cq.end());return cq;
}S cover(bool am=false){S bT(n,-1),yT(n,-1);auto zG=[&](auto&& Zm,int u,int cL)->bool{for(int v:(am?ye[u]:cd[u]))if(yT[v]!=cL){yT[v]=cL;
if(bT[v]<0||Zm(Zm,bT[v],cL)){bT[v]=u;return true;
}
}return false;
};for(int u:cY)zG(zG,u,u);return bT;
}S zY(S bT,bool am,bool& XG){vector<ad>size(zu,zu+n);vector<S>ax(n);for(int i=0;i<n;++i)ax[i]={i};S cx;XG=true;for(int zy=n;zy;--zy){int u=-1;
bool YO=false;for(int v=0;v<n;++v)if(!ax[v].empty()){Xb aU=u<0?0:bf(size[u],size[v]);if(u<0||(am?aU>0:aU<0)){u=v;YO=false;
}else if(!aU)YO=true;
}if(YO)XG=false;auto& XW=bT[u]<0?cx:ax[bT[u]];XW.insert(XW.end(),ax[u].begin(),ax[u].end());ax[u].clear();if(bT[u]>=0)size[bT[u]]=size[bT[u]]+size[u];
for(int& p:bT)if(p==u)p=bT[u];
}if(am)reverse(cx.begin(),cx.end());return cx;
}void zt(const S& a,const S& b,C aO,int yv){if(a.empty()||b.empty()||yy()>=aO)return;const S*bB[2]={&a,&b};int cG[K],di[K],yP[K]={};
int count[2]={int(a.size()),int(b.size())};Xb xI[2][K]={};for(int s=0;s<2;++s)for(int j=0;j<count[s];++j){int u=(*bB[s])[j];cG[u]=s;di[u]=j;
xI[s][j+1]=xI[s][j]+zu[u].xI;
}for(int u=0;u<n;++u)for(int p:ye[u]){if(cG[u]!=cG[p])yP[u]=max(yP[u],di[p]+1);else if(di[p]>=di[u])return;
}const int YP=count[1]+1,cZ=(count[0]+1)*YP;struct YQ{Xb ba;int u,to;};struct Qf{Xb Xp=Xh;YQ move[2];int yU=0;
};vector<Qf>bl(cZ);bl.back().Xp=0;for(int i=count[0];i>=0;--i){for(int j=count[1];j>=0;--j){const int yd=i+j,at=i*YP+j;auto& cM=bl[at];for(int s=0;s<2;++s){
int zp=s?j:i;if(zp==count[s])continue;int u=(*bB[s])[zp],to=at+(s?1:YP);if(yd<Lo[u]||yd>Hi[u]||yP[u]>yd-zp||bl[to].Xp==Xh)continue;
Xb aJ=zu[u].zh*(xI[0][i]+xI[1][j])+bl[to].Xp;cM.Xp=min(cM.Xp,aJ);cM.move[cM.yU++]={aJ,u,to};
}for(int k=0;k<cM.yU;++k)cM.move[k].ba-=cM.Xp;
}
}if(bl[0].Xp==Xh)return;Xb Zn=aB-bd-bl[0].Xp;S W;for(int at=0;at!=cZ-1;){const auto& aC=bl[at];const YQ& move=aC.move[aC.move[0].ba!=0];
W.push_back(move.u);at=move.to;
}bs(W);if(Zn<0)return;vector<array<C,2>>Xa(cZ);C dh=1,Xp=1,bo=0;for(int it=0;it<yv&&yy()<aO;++it){C yQ=max(1,Q+au.aj.bj);
auto aW=[&](int u,int v){return zF[u][v].bj/yQ-zF[u][v].ct*Xm;};for(int at=cZ-2;at>=0;--at){const auto& aC=bl[at];for(int k=0;k<aC.yU;++k){const YQ& x=aC.move[k];
const auto& aF=bl[x.to];C XL=aF.yU ? -1e100:0.;for(int h=0;h<aF.yU;++h)
XL=max(XL,aW(x.u,aF.move[h].u)+Xa[x.to][h]);
Xa[at][k]=XL-dh*x.ba*br;
}
}int bw=n;Xb yY=Zn;W.clear();bool zX=false;for(int at=0;at!=cZ-1;){auto& aC=bl[at];int k=0;if(aC.yU==2){
k=Xa[at][1]+aW(bw,aC.move[1].u)>Xa[at][0]+aW(bw,aC.move[0].u);if(aC.move[k].ba>yY){zX=true;k^=1;
}
}auto x=aC.move[k];yY-=x.ba;bw=x.u;W.push_back(bw);at=x.to;
}bs(W);if(zX)Xp=dh;else if(dh>1)bo=dh;else if(Q+au.aj.bj==yQ)break;else continue;dh=bo?sqrt(Xp*bo):Xp*6;if(bo&&bo<1.00001*Xp)break;
}
}bool weave(S cw,const S& O){int a[3][K],l[3]={},id[K],at[K],bH[K][3]={};Xb Xg[3][K]={};for(int j=0;j<3;j++){a[j][0]=n;for(int u=cw[j];u>=0;u=O[u]){
int h=++l[j];a[j][h]=u;id[u]=j;at[u]=h;Xg[j][h]=Xg[j][h-1]+zu[u].xI;
}
}for(int u=0;u<n;u++)for(int v:ye[u])
bH[u][id[v]]=max(bH[u][id[v]],at[v]);
int s[]={1,l[0]+1,(l[0]+1)*(l[1]+1)},N=s[2]*(l[2]+1),M=2*s[2];vector<array<unsigned char,3>>Yj(N);vector<array<C,3>>dp(M);
C yQ=max(1,Q+70000*(n-1)),zh=1;for(int bU=0;bU<9&&yy()<bA*.55;bU++){int x[3];for(int z=1;z<N;z++){if(!(z&32767)&&yy()>bA*.65)return false;
x[0]=z%s[1];x[1]=z/s[1]%(l[1]+1);x[2]=z/s[2];int k=x[0]+x[1]+x[2]-1;Xb t=Xg[0][x[0]]+Xg[1][x[1]]+Xg[2][x[2]];for(int i=0;i<3;i++){C &aq=dp[z%M][i];aq=-1e90;
int u=a[i][x[i]];if(u==n||k<Lo[u]||k>Hi[u])continue;if(bH[u][0]>x[0]||bH[u][1]>x[1]||bH[u][2]>x[2])continue;auto &p=dp[(z-s[i])%M];for(int j=0;j<3;j++){
ac e=zF[a[j][x[j]-(i==j)]][u];C d=(!k?0:p[j])+e.bj/yQ-e.ct*Xm;if(d>aq){aq=d;Yj[z][i]=j;}
}aq-=(t-zu[u].xI)*zu[u].zh*br*zh;
}
}auto &v=dp[(N-1)%M];int i=max_element(v.begin(),v.end())-v.begin();if(v[i]<-1e80)return false;S q(n);for(int z=N-1,k=n;z;){q[--k]=a[i][x[i]--];
int j=Yj[z][i];z-=s[i];i=j;
}zB r=aZ(q);bs(q);if(r.aw>aB){zh*=10;continue;}if(zh>1)return false;if(yQ==Q+r.aj.bj)return true;yQ=max(1,Q+r.aj.bj);
}return false;
}C yN[2][K],Xr=1;bool pr;template<class F>void auctions(F c,C XR,int yv,C bw){C XX[2][K]={};for(int h=0;h<yv&&yy()<bw;h++){int a=h&1;
for(int i=0;i<n;i++){C aq[10]={};for(int j=0;j<n;j++)if(i!=j){C q=(a?c(j,i):c(i,j))-XX[1-a][j];if(q<=aq[9])continue;int k=9;while(k&&q>aq[k-1])aq[k]=aq[k-1],k--;
aq[k]=q;
}C v=aq[9];for(int k=8;k>=0;k--)v+=(aq[k]-v)*XR;XX[a][i]+=(v-XX[a][i])*.76;
}
}memcpy(yN,XX,sizeof XX);
}void braid(S cw,const S& O,int dj,C zh,C aX,bool ys,C yZ,int Zo){int m=cw.size();if(m<2||m>96||yy()>=aX)return;int nx[K],id[K],zc[K],yS[K],yp[K]={};S bB[96];
ad XI[K];for(int i=0;i<m;i++){auto& l=bB[i];for(int u=cw[i];u>=0;u=O[u])l.push_back(u);if(ys)reverse(l.begin(),l.end());int bw=n;
for(int j=int(l.size())-1;j>=0;--j){int u=l[j];nx[u]=bw;id[u]=i;zc[u]=ys?n-1-Lo[u]:Hi[u];yS[u]=ys?n-1-Hi[u]:Lo[u];ad a=zu[u];if(ys)swap(a.zh,a.xI);
XI[u]=XI[bw]+a;yp[u]=yp[bw]+1;bw=u;
}
}static Xb D[K][K],ba[K][K];static C yB[K][K];C yQ=max(1,Q+max(au.aj.bj,60000*(n-1)));Xb ao=bd;for(int i=0;i<m;i++)for(int u:bB[i]){
ao+=(XI[u].xI-XI[nx[u]].xI)*XI[nx[u]].zh;
}for(int i=0;i<m;i++)for(int j=0;j<i;j++){for(int a=int(bB[i].size())-1;a>=0;a--)for(int b=int(bB[j].size())-1;b>=0;b--){int u=bB[i][a],v=bB[j][b];
auto first=[&](int x,int y){if((ys?cP[x]:cf[x])[y]||yS[x]>=zc[y])return Xh;return D[nx[x]][y]+(XI[x].xI-XI[nx[x]].xI)*XI[y].zh;
};Xb x=first(u,v),y=first(v,u),z=min(x,y);D[u][v]=D[v][u]=z;ba[u][v]=x-z;ba[v][u]=y-z;
}ao+=D[bB[i][0]][bB[j][0]];
}for(int u=0;u<=n;u++)for(int v=0;v<=n;v++){ac e=ys?zF[v][u]:zF[u][v];yB[u][v]=e.bj/yQ-e.ct*Xm;
}if(m>=5&&m<=25){auctions([&](int i,int j){return(ys?cf[j][i]:cf[i][j])||yS[i]+1>zc[j]||yS[j]>zc[i]+1?0.:yB[i][j];},.175,6,aX);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)yB[i][j]-=0.46*(yN[0][i]+yN[1][j]);
}static C A[K][K],Z[K][K],P[K][K];bool Yk=m>=5&&m<=25;if(Yk){C T=ys?.031:.023;
auto Xg=[&](C x,C y){C g=abs(x-y)/T;return max(x,y)+(g>20?0:T*log1p(exp(-g)));};auto Xs=[&](int x,int y){return ba[x][y]*br*n*zh;};auto XR=[&](int p,int q){
if((ys?cP[p]:cf[p])[q]||yS[p]+1>zc[q]||yS[q]>zc[p]+1)return -1e7;
C c=Xs(p,q)+Xs(q,nx[p]);return n*yB[p][q]-c-(ys?0.13+.005:0.13)-.11*min(c,.25);
};for(int r=0;;r++){
for(int i=0;i<m;i++)for(int j=0;j<i;j++)
for(int a=int(bB[i].size())-1;a>=0;a--)for(int b=int(bB[j].size())-1;b>=0;b--){int u=bB[i][a],v=bB[j][b],x=nx[u],y=nx[v];C b1=Xs(u,v),b2=Xs(v,u);
C f=Xg(A[x][v]-b1,A[u][y]-b2);C g=Xg(Xg(Z[x][v]-b1,Z[u][y]-b2),Z[x][y]+Xg(XR(u,v),XR(v,u)));A[u][v]=A[v][u]=f;Z[u][v]=Z[v][u]=g;
P[u][v]=(.46*(g-Z[x][v])+.16*(f-A[x][v]))/n;P[v][u]=(.46*(g-Z[u][y])+.16*(f-A[u][y]))/n;
}
if(r>=(Zo?0:1))break;
static C H[K][K];memset(H,0,sizeof H);C U[K]={},V[K]={};
for(int i=0;i<m;i++)for(int j=0;j<i;j++){
H[bB[i][0]][bB[j][0]]=1;
for(int u:bB[i])for(int v:bB[j]){
int x=nx[u],y=nx[v];auto f=[&](C a){C d=(a-Z[u][v])/T;return d< -20?0.:H[u][v]*exp(d);};
H[x][v]+=f(Z[x][v]-Xs(u,v));H[u][y]+=f(Z[u][y]-Xs(v,u));
C p=f(Z[x][y]+XR(u,v)),q=f(Z[x][y]+XR(v,u));U[u]+=p;V[v]+=p;U[v]+=q;V[u]+=q;H[x][y]+=p+q;
}
}
for(int i=0;i<n;i++)if(int j=nx[i];j<n){C w=1/(1+exp((0.13-n*yB[i][j])/T));U[i]+=w;V[j]+=w;}
for(auto p:{U,V})for(int i=0;i<n;i++)p[i]=1*T*clamp(log((p[i]+.1)/2.2),-2.,2.)/n;
for(int i=0;i<n;i++)for(int j=0;j<n;j++)yB[i][j]-=U[i]+V[j];
}
}C Yl=br*zh;struct XD{C xL;int yf,bw;Xb aJ;};const XD Zp{-1e90,-1,n,0};auto runBeam=[&]<int L>(){struct Ym{uint64_t Xi;XD Xd,Xn;int minD;unsigned short bm[L];Xb Xw[L>25?1:L];C zk[L>25?1:L];
};struct Qg{Xb d,c;C v,p;};static Qg tr[K][K];
if constexpr(L==25)for(int u=0;u<n;u++)for(int v=0;v<n;v++)P[u][v]+=Yl*min(ba[u][v],aB+1);
if constexpr(L==25)for(int u=0;u<n;u++){
int x=nx[u];for(int v=0;v<n;v++)
tr[u][v]={min(ba[v][x],aB+1)-min(ba[v][u],aB+1),min(ba[x][v],aB+1),P[v][x]-P[v][u],P[x][v]};
}
auto Qh=[&](Ym&t,Ym&p,int j,int Xj){
auto Xt=tr[Xj];Xb Xg=0;C val=0;
for(int i=0;i<m;i++){int v=p.bm[i];t.bm[i]=v;
if constexpr(L==25){auto &e=Xt[v];t.Xw[i]=p.Xw[i]+e.d;t.zk[i]=p.zk[i]+e.v;Xg+=e.c;val+=e.p;}}
t.bm[j]=nx[Xj];t.minD=min(p.minD,zc[nx[Xj]]);if(p.minD==zc[Xj]){t.minD=n;for(int i=0;i<m;i++)t.minD=min(t.minD,zc[t.bm[i]]);}if constexpr(L==25)t.Xw[j]=Xg,t.zk[j]=val;
};
struct Yn{uint64_t Xi;XD Xd,Xn;int XE,i;C bF;};int YR[K]={};vector<unsigned>XY;XY.reserve(2*dj*n);
Ym first{};first.Xn=Zp;first.Xd={0,-1,n,ao};for(int i=0;i<m;i++)first.bm[i]=bB[i][0];zc[n]=n;first.minD=n;for(int i=0;i<m;i++)first.minD=min(first.minD,zc[first.bm[i]]);if constexpr(L==25)for(int j=0;j<m;j++)for(int i=0;i<m;i++){int u=first.bm[j],v=first.bm[i];first.Xw[j]+=min(ba[u][v],aB+1);first.zk[j]+=P[u][v];}vector<Ym>bx(1,first),bi;
int size=1;while(size<(m+2)*dj)size*=2;vector<unsigned>xD(size,~0u);vector<Yn>Xk;Xk.reserve(m*dj);
uint64_t Yo[K],cD=67438199;for(int i=0;i<n;i++){cD^=cD<<13;cD^=cD>>7;cD^=cD<<17;Yo[i]=cD;}int YM=dj;C Zq=yy(),YS=-1e50,cost=0;int processed=0;C av[K];
S Zr[K];for(int u=0;u<n;u++){av[u]=log(yp[u])*yZ/n;
for(int v=0;v<=n;v++)yB[v][u]+=av[u];
for(int v:(ys?cd[u]:ye[u]))if(id[u]!=id[v])Zr[u].push_back(v);}
int Xx[K]={};uint64_t YT=0;bool XM=Zo&&au.aw<=aB&&Yk;
if(XM)for(int k=0;k<n;k++)Xx[zE[ys?n-1-k:k]]=k;
C Zs=0;
for(int k=0;k<n;k++){C now=yy();if(now>aX)return;
if(k>=8&&(k&7)==0){
C dt=(now-Zq)/processed;
cost=k<=16?dt:.37*dt+.63*cost;
if(k>=40&&cost>0){
C goal=(aX-now)*0.93/(cost*(n-k));
dj=clamp(int(min(goal,1.11*dj)),16,YM);
}
Zq=now;processed=0;
}
processed+=bx.size();
if(XM)YT^=Yo[zE[ys?n-1-k:k]];
Xk.clear();for(int s=0;s<int(bx.size());s++){const auto& p=bx[s];auto a=p.bm;
int bg=-1;if(p.minD<=k)for(int i=0;i<m;i++)if(a[i]!=n&&zc[a[i]]<=k){if(bg!=-1||zc[a[i]]<k){bg=-2;break;}bg=i;
}if(bg==-2)continue;for(int i=bg<0?0:bg;i<(bg<0?m:bg+1);i++){int u=a[i];if(u==n||yS[u]>k||(XM&&abs(Xx[u]-k)>64))continue;bool ok=true;
if constexpr(L!=25)for(int v:Zr[u])if(yp[a[id[v]]]>=yp[v]){ok=false;break;}
if(!ok)continue;
Xb c=0;C YU=0;if constexpr(L==25)c=p.Xw[i],YU=p.zk[i];
else{for(int j=0;j<m;j++)c+=min(ba[u][a[j]],aB+1);YU=c*Yl;}
C x=p.Xd.aJ+c<=aB?p.Xd.xL+yB[p.Xd.bw][u]:-1e90;C y=p.Xn.aJ+c<=aB?p.Xn.xL+yB[p.Xn.bw][u]:-1e90;
if(max(x,y)<-1e80)continue;
const auto &q=x>=y?p.Xd:p.Xn;XD e{max(x,y)-YU,q.yf,u,q.aJ+c};
if(XM)e.xL-=(.016/n)*(Xx[u]-k);
if(k>12&&k<n-12&&e.xL<YS&&(!XM||(p.Xi^Yo[u])!=YT))continue;
uint64_t Xi=p.Xi^Yo[u];int h=Xi&(size-1);
while((xD[h]>>23)==unsigned(k)&&Xk[xD[h]&8388607].Xi!=Xi)h=(h+1)&(size-1);
if((xD[h]>>23)!=unsigned(k)){xD[h]=(unsigned(k)<<23)|Xk.size();Xk.push_back({Xi,e,Zp,s,i,e.xL});
}else{auto& b=Xk[xD[h]&8388607];if(e.xL>b.Xd.xL){b.Xn=b.Xd;b.Xd=e;b.XE=s;b.i=i;b.bF=e.xL;}else if(e.xL>b.Xn.xL)b.Xn=e;
}
}
}if(Xk.empty())return;if(XM)for(auto& e:Xk)if(e.Xi==YT){Zs=e.Xd.xL;e.bF+=10;break;}
if(int(Xk.size())>dj){
if(L==25&&k<n-1)for(auto& b:Xk){
auto&p=bx[b.XE];int u=b.Xd.bw;C h=-1e90,h2=-1e90;
for(int j=0;j<m;j++){int v=j==b.i?nx[u]:p.bm[j];if(v!=n){
C d=yB[u][v]-p.zk[j];h2=max(h2,min(h,d));h=max(h,d);
}}
b.bF+=.45*h+.12*max(h2,h-.24/n);}
nth_element(Xk.begin(),Xk.begin()+dj,Xk.end(),[](auto&a,auto&b){return a.bF>b.bF;});
C Zt=Xk[dj].bF;
YS=XM?min(Zt-.06/n,Zs-.75/n):Zt-(Yk?.008:.15)/n;Xk.resize(dj);
}else YS=-1e50;
YR[k+1]=XY.size();bi.resize(Xk.size());for(int j=0;j<int(Xk.size());j++){auto& b=Xk[j];auto& t=bi[j];t.Xi=b.Xi;auto &p=bx[b.XE];Qh(t,p,b.i,p.bm[b.i]);
t.Xd=b.Xd;t.Xn=b.Xn;for(auto e:{&t.Xd,&t.Xn})if(e->xL>-1e80){XY.push_back((unsigned(k?e->yf-YR[k]:0)<<9)|e->bw);e->yf=XY.size()-1;
}
}bx.swap(bi);
}for(auto e:{bx[0].Xd,bx[0].Xn})if(e.xL>-1e80){S W;for(int k=n,v=e.yf;k>0;--k){unsigned Zu=XY[v];W.push_back(Zu&511);v=YR[k-1]+int(Zu>>9);}if(!ys)reverse(W.begin(),W.end());bs(W);
}
};
if(Yk)runBeam.template operator()<25>();else runBeam.template operator()<96>();}
bool zs(){S yV=cY;stable_sort(yV.begin(),yV.end(),[](int x,int y){return Hi[x]<Hi[y];});bs(cz(yV,false,0));bs(cY);if(n==1||equal(Lo,Lo+n,Hi))return au.aw<=aB;
if(smallProblem())return true;
S bT=cover();S O(n,-1),cw;for(int u=0;u<n;++u){if(bT[u]<0)cw.push_back(u);else O[bT[u]]=u;
}if(cw.size()==1)return au.aw<=aB;if(cw.size()==3&&weave(cw,O))return true;int cH=0;for(int u=0;u<n;u++)cH+=Hi[u]-Lo[u];
if(cw.size()>=4&&int(cw.size())<=min(96,max(24,n/6))&&cH>60*n){int m=cw.size();int dj=min({11600,183000/m,3400000/(m*m)});for(int z=0;z<2&&yy()<min(4.2,bA-.02)-.09;z++){
C Yp=z?min(4.20,bA-.02):min(3.92,bA-.02);
braid(cw,O,z?min(dj,470):dj,z?1.:1.07,Yp,z,z?.04:.025,z);
}
}if(cw.size()==2){S bB[2];for(int s=0;s<2;++s)
for(int u=cw[s];u>=0;u=O[u])bB[s].push_back(u);
zt(bB[0],bB[1],min(bA*.65,yy()+.25),22);
}if(be)return false;S Xo(n);for(int k=0;k<n;++k)Xo[cY[k]]=k;for(int bG=0;bG<14&&yy()<bA*.25;++bG){bool back=bG%2;S Yq(n,-1);if(bG==0)Yq=bT;
else if(bG==1)Yq=cover(true);else for(int u=0;u<n;++u){const auto& bM=back?cd[u]:ye[u];for(int p:bM){int& Xj=Yq[u];
if(Xj<0||(back?Xo[p]<Xo[Xj]:Xo[p]>Xo[Xj]))Xj=p;
}
}bool XG=false;S W=zY(Yq,back,XG);for(int i=0;i<n;++i)Xo[W[i]]=i;zB v=aZ(W);bs(W);if(v.aw==aB&&XG)return true;if(v.aw>aB){bs(cz(W,back,0));
bs(cz(W,!back,0));
}if(au.aw<=aB&&bG>=2)break;
}stable_sort(yV.begin(),yV.end(),[](int x,int y){return bf(zu[x],zu[y])>0;});bs(cz(yV,false,0));bs(cz(yV,true,0));return false;
}bool za=false;S yI(C yQ,C zh,C Zv,C aX,const vector<S>& cc={}){const bool cn=!cc.empty();int m=cn?int(cc.size()):n+1;auto Zw=[&](const S& O){
S W;W.reserve(n);for(int u=O[m-1];u!=m-1;u=O[u]){if(!cn)W.push_back(u);else W.insert(W.end(),cc[u].begin(),cc[u].end());
}return W;
};vector<C>Qi(m*m);auto aJ=[&](int u,int v)->C&{return Qi[u*m+v];};for(int u=0;u<m;++u)for(int v=0;v<m;++v){if(u==v){aJ(u,v)=1e10;continue;}if(cn){
ac e=zF[cc[u].back()][cc[v].front()];aJ(u,v)=Xm*e.ct-e.bj/yQ;continue;
}C w=Xm*zF[u][v].ct-zF[u][v].bj/yQ;if(u<n&&v<n){if(cf[u][v]||Lo[u]+1>Hi[v]||Hi[u]+1<Lo[v])w+=5.;w+=zh*max(0LL,-bf(zu[u],zu[v]))*br;
}aJ(u,v)=w+Zv*cu()/n;
}S bQ(m,-1),O(m,-1),yf(m);vector<C>ce(m),XA(m);vector<char>aV(m);vector<char>Yr(m),zi(m*m);auto zG=[&](int Zx,C aM=1e70)->bool{
fill(XA.begin(),XA.end(),1e80);fill(aV.begin(),aV.end(),0);int u=Zx,cT=-1;C bz=0;while(u!=-1){C ao=u==Zx?0:bz-aJ(u,O[u])+ce[O[u]];
int v=-1;for(int j=0;j<m;++j)if(!aV[j]&&!Yr[j]){C d=ao+aJ(u,j)-ce[j];if(!zi[u*m+j]&&d<XA[j]){XA[j]=d;yf[j]=u;
}if(v<0||XA[j]<XA[v]||(XA[j]==XA[v]&&bQ[j]<0))v=j;
}if(v<0||XA[v]>1e60||XA[v]>aM+1e-12)return false;bz=XA[v];aV[v]=1;cT=v;u=bQ[v];
}for(int j=0;j<m;++j)if(aV[j])ce[j]+=XA[j]-bz;while(cT>=0){u=yf[cT];bQ[cT]=u;swap(O[u],cT);
}return true;
};for(int Xt=0;Xt<m;++Xt){if((Xt&15)==0&&yy()>=aX)return{};if(!zG(Xt))return{};
}if(be&&zh==0&&Zv==0&&yQ==Q+au.aj.bj){C Zy=0;if(cn)for(auto& W:cc)for(int i=1;i<int(W.size());++i){ac e=zF[W[i-1]][W[i]];Zy+=Xm*e.ct-e.bj/yQ;
}int Zz=0;bool zU=true;C zx=-1e100;auto ZA=[&](auto&& XU,int aS)->void{if(yy()>=aX||aS>40||++Zz>40000){zU=false;return;}C Xg=Zy;
for(int i=0;i<m;++i)Xg+=aJ(i,O[i]);
C YV=log(yQ)-1.+Q/yQ-Xg-aE.aw*br;if(YV<=au.df()+1e-12)return;S XZ;bitset<K>cE;
for(int i=0;i<m;++i)if(!cE[i]){int size=0;S zP;for(int u=i;!cE[u];u=O[u]){cE.set(u);++size;if(!Yr[O[u]])zP.push_back(u);
}if(size==m){zx=max(zx,YV);bs(Zw(O));return;
}if(zP.empty())return;if(XZ.empty()||zP.size()<XZ.size())XZ=move(zP);
}auto Qj=O,Qk=bQ;auto Ql=ce;int Yd=0;for(int u:XZ){if(yy()>=aX||Zz>40000){zU=false;break;}int v=O[u];O[u]=bQ[v]=-1;zi[u*m+v]=1;
C aM=aJ(u,v)-ce[v]+YV-au.df();if(zG(u,aM))XU(XU,aS+1);zi[u*m+v]=0;O=Qj;bQ=Qk;ce=Ql;Yr[v]=1;++Yd;
}for(int k=0;k<Yd;++k)Yr[O[XZ[k]]]=0;
};ZA(ZA,0);if(zU&&!cn&&zx<=au.df()+1e-11)
za=true;
}struct ZB{C bD;int a,b,c,d;bool operator<(const ZB& x)const{return bD>x.bD;}
};S bu(m,-1);int zV=0;for(int i=0;i<m;++i)if(bu[i]<0){for(int j=i;bu[j]<0;j=O[j])bu[j]=zV;++zV;
}priority_queue<ZB>Ys;auto bK=[&](int u,int v){if(bu[u]==bu[v])return;int x=O[u],y=O[v];Ys.push({aJ(u,y)+aJ(v,x)-aJ(u,x)-aJ(v,y),u,v,x,y});
};if(zV>1)
for(int u=0;u<m;++u)for(int v=0;v<u;++v)bK(u,v);
while(zV>1){if(yy()>=aX||Ys.empty())return{};auto[bD,u,v,x,y]=Ys.top();Ys.pop();
if(bu[u]==bu[v]||O[u]!=x||O[v]!=y)continue;
int Xj=bu[v];for(int& id:bu)if(id==Xj)id=bu[u];swap(O[u],O[v]);--zV;for(int i=0;i<m;++i){bK(u,i);bK(v,i);}
}return Zw(O);
}void yr(C aX){if(n<12)return;vector<C>Xo(n);S aN(n-1);iota(aN.begin(),aN.end(),1);for(int ZC=0;yy()<aX;++ZC){C yQ=max(1,Q+au.aj.bj);
int size=min(n-1,25+yu(min(n,120)));int aD=yu(n),Yt=zE[aD];auto aW=[&](int u,int v){return n*(zF[u][v].bj/yQ-Xm*zF[u][v].ct);};for(int i=1;i<n;++i){
int u=zE[i-1],v=zE[i];C z=cu();switch(ZC%4){case 0: z+=3.*aW(u,v);break;case 1: z-=2.*max({aW(u,Yt),aW(Yt,u),aW(v,Yt),aW(Yt,v)});break;
case 2: z+=aW(u,v)+(abs(i-aD)<=size/3?-.85:0.);break;default: break;
}Xo[i]=z;
}if(size<n-1)
nth_element(aN.begin(),aN.begin()+size,aN.end(),[&](int a,int b){return Xo[a]<Xo[b];});
bitset<K>cI;for(int i=0;i<size;++i)cI.set(aN[i]);vector<S>Yu(1);
for(int i=0;i<n;++i){if(cI[i])Yu.emplace_back();Yu.back().push_back(zE[i]);
}Yu.push_back({n});bs(yI(yQ,0.,0.,min(aX,yy()+.014),Yu));
}
}struct af{Xb xI,cQ;int begin,end;
};struct ab{int u,to;Xb ba;C Xa;
};C yG=1;C xK=numeric_limits<C>::infinity();bool YW(){return au.aw<=aB&&xK<=au.df()+1e-11;
}void xE(vector<af>& Xc,vector<ab>& aj,C aX,bool cr=false,bool YX=false){auto YY=[&](const S& bN,Xb=Xh){if(cr)bs(S(bN.rbegin(),bN.rend()));else bs(bN);
};int end=Xc.size()-1;Xc[end].cQ=0;for(int i=end-1;i>=0;--i){af& bI=Xc[i];int bs=bI.begin;for(int j=bI.begin;j<bI.end;++j){ab x=aj[j];
if(Xc[x.to].cQ==Xh)continue;
x.ba+=Xc[x.to].cQ;bI.cQ=min(bI.cQ,x.ba);aj[bs++]=x;
}bI.end=bs;for(int j=bI.begin;j<bI.end;++j)aj[j].ba-=bI.cQ;
}if(Xc[0].cQ>=Xh)return;const Xb zN=aB-bd-Xc[0].cQ;S W;W.reserve(n);for(int i=0;i!=end;){int e=Xc[i].begin;while(aj[e].ba)++e;W.push_back(aj[e].u);
i=aj[e].to;
}YY(W,aB-zN);if(zN<0)return;vector<Xb>X0(Xc.size(),Xh);X0[0]=0;int de=0;for(int i=0;i<end;++i){auto& bI=Xc[i];int begin=bI.begin;bI.begin=de;
if(X0[i]<=zN)for(int j=begin;j<bI.end;++j){ab x=aj[j];Xb aJ=X0[i]+x.ba;if(aJ>zN)continue;X0[x.to]=min(X0[x.to],aJ);aj[de++]=x;
}bI.end=de;
}aj.resize(de);C bv=yG,lo=1,hi=0;C ZD=0,ZE=0;Xb yF=-1,zn=-1;C yQ=max(1,Q+au.aj.bj);auto cs=[&](int u,int v){if(cr)swap(u,v);
return zF[u][v].bj/yQ-Xm*zF[u][v].ct;
};C zw=1;for(int bU=0;bU<17&&yy()<aX;++bU){for(int i=end-1;i>=0;--i){if((i&4095)==0&&yy()>=aX)return;const auto& bI=Xc[i];for(int j=bI.begin;j<bI.end;++j){
ab& x=aj[j];const auto& XW=Xc[x.to];C aq=x.to==end?0.:-1e80;for(int p=XW.begin;p<XW.end;++p)
aq=max(aq,aj[p].Xa+cs(x.u,aj[p].u));
x.Xa=aq-bv*br*x.ba;
}
}zw=bv;int yg=n;Xb aR=0;C bj=0;for(int i=0;i!=end;){const af& bI=Xc[i];int aG=bI.begin;C aq=-1e80;for(int p=bI.begin;p<bI.end;++p){
C d=aj[p].Xa+cs(yg,aj[p].u);if(d>aq){aq=d;aG=p;}
}const auto& x=aj[aG];aR+=x.ba;bj+=cs(yg,x.u);yg=x.u;i=x.to;
}Xb zy=zN;W.clear();int bw=n;for(int i=0;i!=end;){const af& bI=Xc[i];int aG=-1;C aq=-1e80;for(int p=bI.begin;p<bI.end;++p){C d=aj[p].Xa+cs(bw,aj[p].u);
if(d>aq&&aj[p].ba<=zy){aq=d;aG=p;
}
}auto& x=aj[aG];W.push_back(x.u);zy-=x.ba;bw=x.u;i=x.to;
}YY(W,aB-zy);if(YX){C ay=log(yQ)-1.+Q/yQ+bj
+br*(C(zN)-aB-bv*aR+(bv-1)*zN);xK=min(xK,ay);if(YW())return;if(aR<=zN&&(bv==1||aR==zN)&&
yQ!=max(1,Q+au.aj.bj)&&bU<4){yQ=max(1,Q+au.aj.bj);bv=lo=1;hi=0;yF=zn=-1;continue;
}
}if(aR>zN){lo=bv;ZD=bj;yF=aR;
}else{hi=bv;ZE=bj;zn=aR;if(bv==1||aR==zN)break;
}if(!hi)bv=lo*8;else if(yF<0)bv=max(1.,hi/4);else{bv=(ZD-ZE)*aB/(yF-zn);if(hi<=lo*1.000001||bv<=lo*(1.+1e-9)||bv>=hi*(1.-1e-9))break;
}
}bv=yG=zw;if(bv<=1||yy()>=aX||zN==0||yQ<=1)return;const C bL=log(yQ)-1.+Q/yQ-(aB-zN)*br;C cT=au.df()-bL;struct ZF{C cs;Xb ZG;int O;};
S first(aj.size(),-1);vector<ZF>Yv;Yv.reserve(65536);W.clear();int Yg=0;bool cO=false;
auto ZH=[&](auto&& go,int bI,int yf,Xb YZ,C cA)->void{if((++Yg&2047)==0&&(yy()>=aX||Yg>=350000)){cO=true;return;
}if(bI==end){if(cA>cT+1e-12){YY(W);cT=au.df()-bL;
}return;
}pair<C,int>zT[64];int count=0;for(int p=Xc[bI].begin;p<Xc[bI].end;++p){const ab& x=aj[p];if(x.ba>YZ)continue;C Xa=cs(yf,x.u)+x.Xa;
if(cA+Xa+(bv-1)*YZ*br<=cT+1e-12)continue;
if(count==64)break;
int j=count++;while(j&&zT[j-1].first<Xa){zT[j]=zT[j-1];--j;
}zT[j]={Xa,p};
}for(int k=0;k<count&&!cO;++k){int p=zT[k].second;const ab& x=aj[p];Xb XS=YZ-x.ba;C dd=cA+cs(yf,x.u)-x.ba*br;bool ZI=false;int*yB=&first[p],cE=0;
while(*yB>=0&&cE++<32){ZF& z=Yv[*yB];if(z.ZG>=XS&&z.cs>=dd){ZI=true;break;}if(z.ZG<=XS&&z.cs<=dd)*yB=z.O;else yB=&z.O;
}if(ZI)continue;Yv.push_back({dd,XS,first[p]});first[p]=int(Yv.size())-1;W.push_back(x.u);go(go,x.to,x.u,XS,dd);W.pop_back();
}
};ZH(ZH,0,n,zN,0.);
}void Qm(C aX){using ZJ=bitset<K>;if(bh&&n>16)return;int Y0=0;for(int k=0;k<n;++k){int dj=0;for(int u=0;u<n;++u)dj+=Lo[u]<=k&&Hi[u]>=k;
Y0=max(Y0,dj);
}if(Y0>32&&n>20){S bT=cover();if(count(bT.begin(),bT.end(),-1)>4)return;
}struct Y1{ZJ de;uint64_t Xi;};uint64_t ZK[K];uint64_t cD=913187;for(int u=0;u<n;++u){cD^=cD<<13;cD^=cD>>7;cD^=cD<<17;ZK[u]=cD;
}vector<Y1>bx(1),bi;vector<af>Xc(1,{0,Xh,0,0});vector<ab>aj;S Y2(65536,-1),cL(65536,-1);int ao=0;for(int k=0;k<n;++k){S yY;int zc=0;
for(int u=0;u<n;++u)if(Lo[u]<=k&&Hi[u]>=k){yY.push_back(u);if(Hi[u]==k)++zc;
}sort(yY.begin(),yY.end(),[](int a,int b){return Hi[a]<Hi[b];});bi.clear();int Qn=Xc.size();for(const auto& p:bx){
if((ao&255)==0&&(yy()>aX||aj.size()>680000||Xc.size()>240000))return;
Xc[ao].begin=int(aj.size());int zj=-1;for(int j=0;j<zc;++j)if(!p.de[yY[j]]){
if(zj>=0){zj=-2;break;}zj=yY[j];
}int Qo=0;if(zj!=-2)for(int u:yY){if(zj>=0&&Hi[u]>k)break;if(p.de[u]||(cf[u]&~p.de).any())continue;if(++Qo>30)return;ZJ Xw=p.de;Xw.set(u);
uint64_t Xi=p.Xi^ZK[u];int h=Xi&65535;while(cL[h]==k&&bi[Y2[h]].de!=Xw)h=(h+1)&65535;if(cL[h]!=k){if(bi.size()>=25000)return;cL[h]=k;
Y2[h]=int(bi.size());bi.push_back({Xw,Xi});Xc.push_back({Xc[ao].xI+zu[u].xI,Xh,0,0});
}aj.push_back({u,Qn+Y2[h],Xc[ao].xI*zu[u].zh,0});
}Xc[ao].end=int(aj.size());++ao;
}if(bi.empty())return;bx.swap(bi);
}if(yy()<aX&&bx.size()==1)xE(Xc,aj,aX,false,true);
}struct ae{int YL,Qp,Qq,end;
};struct ag{S J;short yd[K]{};struct Y1{int xI,zh;ad operator-(Y1 b)const{return{xI-b.xI,zh-b.zh};}
}cg[K]{};ag()=default;zB Xa;C yR=0;Xb zN;explicit ag(S bN):J(move(bN)),Xa(aZ(J)),zN(aB){ym(0,n);
}void ym(int l,int r){for(int k=l;k<r;++k){int u=J[k];yd[u]=k;cg[k+1]={cg[k].xI+int(zu[u].xI),cg[k].zh+int(zu[u].zh)};
}
}int at(int i)const{return i>=0&&i<n?J[i]:n;}bool ZL(ae m)const{if(bh)return true;auto[a,b,c,d]=m;if(b==c){if(b-a<=d-b){for(int i=a;i<b;i++){int u=J[i];
if(i+d-b>Hi[u])return false;
for(int v:cd[u])if(unsigned(yd[v]-b)<unsigned(d-b))return false;
}for(int i=b;i<d;i++)if(i-b+a<Lo[J[i]])return false;
}else{for(int i=b;i<d;i++){int u=J[i];if(i-b+a<Lo[u])return false;for(int v:ye[u])if(unsigned(yd[v]-a)<unsigned(b-a))return false;
}for(int i=a;i<b;i++)if(i+d-b>Hi[J[i]])return false;
}return true;
}for(int i=a;i<b;++i){int u=J[i];if(i+d-b>Hi[u])return false;for(int v:cd[u])if(yd[v]>=b&&yd[v]<d)return false;
}for(int i=c;i<d;++i){int u=J[i];if(i-(c-a)<Lo[u])return false;for(int v:ye[u])if(yd[v]>=b&&yd[v]<c)return false;
}int xB=(d-c)-(b-a);if(xB>0){for(int k=b;k<c;++k)if(k+xB>Hi[J[k]])return false;
}else if(xB<0){for(int k=b;k<c;++k)if(k+xB<Lo[J[k]])return false;
}return true;
}C X1(ae m,C yX,zB& da,bool Qr=false,C zb=0,C xG=0)const{auto[a,b,c,d]=m;if(a<0||d>n||a>=b||b>c||c>=d)return yX;
if(!bh&&(a+d-b>Hi[J[a]]||a<Lo[J[c]]))return yX;
Xb aQ=0;if(!be){aQ=bf(cg[b]-cg[a],cg[d]-cg[b]);if(b!=c)aQ+=bf(cg[c]-cg[b],cg[d]-cg[c]);
}Xb aw=Xa.aw+aQ;if(aw>zN)return yX;int bm=at(a-1),cS=at(d),x=J[a],y=J[b-1],u=J[c],v=J[d-1];Xb z=Xb(yb[bm][u])+yb[y][cS]-yb[bm][x]-yb[v][cS];
if(b==c)z+=yb[v][x]-yb[y][u];else{int f=J[b],l=J[c-1];z+=Xb(yb[v][f])+yb[l][x]-yb[y][f]-yb[l][u];
}ac aU{int((z+4096)>>13),int((z+4096)&8191)-4096};C zR=aQ*br+Xm*aU.ct;if(aw>aB||Xa.aw>aB)
zR+=yR*br*(max(0LL,aw-aB)-max(0LL,Xa.aw-aB));
int ao=Q+Xa.aj.bj;C bk=0;
if(aU.bj&&ao>0&&ao+aU.bj>0){C r=C(aU.bj)/ao;
if(zb){int exp=int(astra17compat::bit_cast<uint64_t>(zb)>>52)-1023;
if(r-zR<=xG*(.694*exp))return -1e50;
yX=xG*log(zb);}
if(r-zR<=yX)return zb?-1e50:yX;
bk=log1p(r);
}else{if(zb)yX=xG*log(zb);if(aU.bj)bk=aU.bj>0?250.:-250.;}
C zZ=bk-zR;if(zZ<=yX||(!Qr&&!ZL(m)))return zb?-1e50:yX;da={aw,Xa.aj+aU};return zZ;
}void zr(const ag& XE,ae m,zB da){auto[a,b,c,d]=m;J.resize(n);const int*y=XE.J.data();int*x=J.data();memcpy(x,y,a*sizeof(*x));memcpy(x+a,y+c,(d-c)*sizeof(*x));
if(c>b)memcpy(x+a+d-c,y+b,(c-b)*sizeof(*x));
memcpy(x+a+d-b,y+a,(b-a)*sizeof(*x));memcpy(x+d,y+d,(n-d)*sizeof(*x));memcpy(yd,XE.yd,n*sizeof(*yd));
if(be){for(int k=a;k<d;k++)yd[x[k]]=k;}else{memcpy(cg,XE.cg,(a+1)*sizeof(*cg));memcpy(cg+d+1,XE.cg+d+1,(n-d)*sizeof(*cg));ym(a,d);}Xa=da;zN=XE.zN;yR=XE.yR;if(Xa.Yf(au)||Xa.aw<aE.aw)bs(J);
}void X2(ae m,zB da){auto[a,b,c,d]=m;auto begin=J.begin();if(b==c){int Xy[K],*x=J.data()+a;int l=b-a,h=d-b;if(l<=h){
memcpy(Xy,x,l*sizeof(int));memmove(x,x+l,h*sizeof(int));memcpy(x+h,Xy,l*sizeof(int));
}else{memcpy(Xy,x+l,h*sizeof(int));memmove(x+h,x,l*sizeof(int));memcpy(x,Xy,h*sizeof(int));
}
}else if(b-a==d-c)swap_ranges(begin+a,begin+b,begin+c);else{rotate(begin+a,begin+c,begin+d);rotate(begin+a+(d-c),begin+b+(d-c),begin+d);
}ym(a,d);Xa=da;if(Xa.Yf(au)||Xa.aw<aE.aw)bs(J);
}void aT(C aX,int Qs){zN=max(aB,Xa.aw);yR=Xa.aw>aB?1e9:0;S zD(n);iota(zD.begin(),zD.end(),0);const int yA[]={1,2,3,1,4,6,8,2};
for(int bU=0;bU<Qs&&yy()<aX;++bU){int zz=yA[bU%8];for(int k=n-1;k>0;--k)swap(zD[k],zD[yu(k+1)]);for(int i:zD){int end=i+zz;if(end>n)continue;
if((i&15)==0&&yy()>=aX)return;
C yX=1e-13;zB da;ae aq{};auto zW=[&](ae m){zB dd;C d=X1(m,yX,dd);if(d>yX){yX=d;aq=m;da=dd;
}
};int lo=Lo[J[i]],hi=Hi[J[end-1]]-zz+1;for(int j=i-1;j>=lo;--j){if(Hi[J[j]]<j+zz)break;zW({j,i,i,end});
}for(int j=i+1;j<=hi;++j){if(Lo[J[j+zz-1]]>j-1)break;zW({i,end,end,j+zz});
}if(zz<=3){for(int j=end+1;j<=hi;++j)
if(Lo[J[j]]<=i)zW({i,end,j,j+zz});
}if(aq.end){X2(aq,da);zN=max(aB,Xa.aw);
}
}
}
}
};S bP[K],XB[K];static float XJ[K][K];ad ZM[K];void yj(){int cH=0;for(int i=0;i<n;i++)cH+=Hi[i]-Lo[i];pr=cH>=70*n&&n>50&&yy()<1.14;if(pr&&!be&&aB>=aE.aw&&aB-aE.aw<=aB/82)
Xr=clamp(.047*aB/(aB-aE.aw+.001*aB),1.,32.);
C yQ=max(1.,Q+88000.*(n-1));if(au.aw<=aB)yQ=max(yQ*.8,C(Q+au.aj.bj));S s=cY;
sort(s.begin(),s.end(),[](int i,int j){return bf(zu[i],zu[j])>0;});int Xu[K];ad XN[K];for(int i=0;i<n;i++){Xu[s[i]]=i;ZM[s[i]]=XN[i];XN[i+1]=XN[i]+zu[s[i]];}
static float yV[K][K];for(int i=0;i<n;i++)for(int j=0;j<n;j++){C z=Xm*zF[i][j].ct-zF[i][j].bj/yQ;if(!be){
ad p=zu[i]+zu[j];int a=min(Xu[i],Xu[j]),b=max(Xu[i],Xu[j]);int l=a+1,h=b;while(l<h){int k=(l+h)/2;if(bf(zu[s[k]],p)>0)l=k+1;else h=k;
}Xb d=bf(zu[s[a]],XN[l]-XN[a+1])+bf(XN[b]-XN[l],zu[s[b]]);if(Xu[i]>Xu[j])d+=bf(zu[j],zu[i]);XJ[i][j]=d*br*.98*Xr;z+=XJ[i][j];
}yV[i][j]=z;
}if(pr){auctions([&](int i,int j){return cf[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(cP[i]&cf[j]).any()?0.:-C(yV[i][j]);},be?.425:.64,15,yy()+.062);
for(int i=0;i<n;i++)for(int j=0;j<n;j++)yV[i][j]+=.82*(yN[0][i]+yN[1][j]);
}for(int u=0;u<n;++u)for(bool zI:{false,true}){vector<pair<C,int>>cm;for(int v=0;v<n;++v)if(u!=v){int i=zI?v:u,j=zI?u:v;
if(cf[i][j]||Hi[i]+1<Lo[j]||Lo[i]+1>Hi[j]||(cP[i]&cf[j]).any())continue;
cm.emplace_back(yV[i][j],v);
}int count=min(be?23:18,int(cm.size()));partial_sort(cm.begin(),cm.begin()+count,cm.end());auto& Xz=zI?XB[u]:bP[u];Xz.clear();
for(int k=0;k<count;k++)Xz.push_back(cm[k].second);
}
}ae propose(const ag& W){int i=yu(n),j=0;unsigned bt=yu(16);if(bt<8){int u=W.J[i];bool ys=bt&1;const auto& Yw=ys?XB[u]:bP[u];if(Yw.empty())return{};
int Xo=min(yu(Yw.size()),yu(Yw.size()));j=W.yd[Yw[Xo]];if(ys)swap(i,j);if(j==i+1)return{};int zz=1;if(bt>=2)zz+=yu(bt>=6?min(33,n):7);if(yu(2)){
if(j>i)return{i+1,j,j,min(n,j+zz)};
return{j,min(i,j+zz),min(i,j+zz),i+1};
}if(j>i)return{max(0,i+1-zz),i+1,i+1,j};int cI=max(j+1,i+1-zz);return{j,cI,cI,i+1};
}if(bt>=13)j=yu(n);else{int ck=min(n,bt<11?13:49);j=i+yu(2*ck+1)-ck;if(j<0||j>=n)return{};
}if(i==j)return{};if(i>j)swap(i,j);int cH=j+1-i;if(bt==8||bt==11||bt==13)return{i,i+1,j,j+1};if(bt==9||bt==12||bt==14){int zy=1+yu(min(cH/2,8));
int yt=yu(2)?zy:1+yu(min(cH-zy,8));return{i,i+zy,j+1-yt,j+1};
}int zz=1+yu(min(cH-1,12));int k=yu(2)?i+zz:j+1-zz;return{i,k,k,j+1};
}void heatMove(ag& r,C cU){int i=yu(n);int zz=1;if(yu(3))zz+=yu(min(n-i,yu(3)?4:14));int e=i+zz;const S& J=r.J;int lo=0,hi=n-zz;for(int j=i;j<e;++j){int u=J[j];
lo=max(lo,Lo[u]-(j-i));hi=min(hi,Hi[u]-(j-i));for(int p:ye[u])if(r.yd[p]<i)lo=max(lo,r.yd[p]+1);for(int s:cd[u])if(r.yd[s]>=e)hi=min(hi,r.yd[s]-zz);
}if(lo==i&&hi==i)return;const int x=J[i],y=J[e-1];const C Qt=1./max(1,Q+r.Xa.aj.bj);auto aW=[&](int a,int b){int e=yb[a][b];return(e>>13)*Qt-(e&8191)*Xm;
};auto insert=[&](int a,int b){return aW(a,x)+aW(y,b)-aW(a,b);
};ad XH=r.cg[e]-r.cg[i];C cC[K];Xb xF=r.zN-r.Xa.aw;cC[i]=insert(r.at(i-1),r.at(e));C aq=cC[i];for(int j=i-1;j>=lo;--j){int u=J[j];
if(Hi[u]<j+zz){lo=j+1;break;}Xb aJ=bf(r.cg[i]-r.cg[j],XH);cC[j]=aJ<=xF?insert(r.at(j-1),u)-aJ*br:-1e80;aq=max(aq,cC[j]);
}for(int j=i+1;j<=hi;++j){int u=J[j+zz-1];if(Lo[u]>j-1){hi=j-1;break;}Xb aJ=bf(XH,r.cg[j+zz]-r.cg[e]);cC[j]=aJ<=xF?insert(u,r.at(j+zz))-aJ*br:-1e80;
aq=max(aq,cC[j]);
}if(lo==hi)return;C Xg=0;for(int j=lo;j<=hi;++j){if(cC[j]+9*cU>aq)Xg+=exp((cC[j]-aq)/cU);cC[j]=Xg;
}int j=lower_bound(cC+lo,cC+hi+1,cu()*Xg)-cC;if(j==i||j>hi)return;ae m=j<i?ae{j,i,i,e}:ae{i,e,e,j+zz};zB da;if(r.X1(m,-1e50,da,true)>-1e50)r.X2(m,da);
}void aI(S a,S b,bool am,C aX){if(a==b||yy()>=aX)return;if(am){reverse(a.begin(),a.end());reverse(b.begin(),b.end());}int ia[K],ib[K];
for(int i=0;i<n;++i){ia[a[i]]=i;ib[b[i]]=i;}struct Qu{int x,y;};vector<Qu>bx(1,{0,0}),O;vector<af>Xc;vector<ab>aj;Xc.reserve(12*n);aj.reserve(20*n);
Xc.push_back({0,Xh,0,0});int zp[K]={},at=0;for(int k=0;k<n;++k){if((k&15)==0&&yy()>=aX)return;int bL=Xc.size();O.clear();for(auto ZN:bx){
int x=ZN.x,y=ZN.y;Xc[at].begin=int(aj.size());auto X3=[&](int u){int yd=am?n-1-k:k;if(yd<Lo[u]||yd>Hi[u])return;int i=x,j=y;
while(i<n&&(a[i]==u||ib[a[i]]<y))++i;
while(j<n&&(b[j]==u||ia[b[j]]<x))++j;
ad cN=zu[u];if(am)swap(cN.xI,cN.zh);if(zp[i]<bL){zp[i]=int(Xc.size());
Xc.push_back({Xc[at].xI+cN.xI,Xh,0,0});O.push_back({i,j});
}aj.push_back({u,zp[i],Xc[at].xI*cN.zh,0});
};X3(a[x]);if(a[x]!=b[y])X3(b[y]);Xc[at++].end=int(aj.size());
}if(O.empty())return;bx.swap(O);
}xE(Xc,aj,aX,am);
}void bridge(ag& r,C cU){int k=yu(n),u=r.J[k];bool am=yu(2);const auto& Yx=am?XB[u]:bP[u];if(Yx.empty())return;
int v=Yx[min(yu(Yx.size()),yu(Yx.size()))],j=r.yd[v];if(am)swap(k,j);if(j==k+1)return;ae aq{};zB cb;C bA=cU*log(cu());auto bK=[&](ae m){zB xL;
C d=r.X1(m,bA,xL);if(d>bA){bA=d;aq=m;cb=xL;}
};if(k<j){int i=k+1;int ZO=min(j-i,Hi[r.J[i]]-i);if(Lo[r.J[j]]<=i&&ZO>=1){int a=min(8,j-i),b=min({8,n-j,ZO});for(int s=1;s<=b;++s){
if(Lo[r.J[j+s-1]]>i+s-1)break;
for(int t=1;t<=a;++t){if(j+s-t>Hi[r.J[i]])continue;bK({i,i+t,j,j+s});
}
}
}for(int h=1;h<=min(11,i);++h)bK({i-h,i,i,j});
}else{for(int h=1;h<=min(14,(k-j+2)/2);++h){bK({j,j+h,j+h,k+1});if(k+1-j!=2*h)bK({j,k+1-h,k+1-h,k+1});
}
}if(aq.end)r.X2(aq,cb);
}void anneal(ag& cx,C aX,int ca){C begin=yy();if(aX<=begin)return;bool cX=!be&&aE.aw>=aB-aB/200;C bn=(ca%3==0?.15:ca%3==1?.075:.24)/n;if(be&&bh)bn*=.48;
if(!be&&bh&&!ca)bn=.094/n;
if(!cX&&!be&&ca)bn=(ca%3==1?.054:ca%3==2?.082:.117)/n;
C ZP=.15;S zS=cx.J;cx.zN=cX&&ca%3!=0?aB+aB/500:aB;for(;;){
C t=(yy()-begin)/(aX-begin);if(t>=1.)break;C cU=bn*exp((cX||be?-4.35:ca?-1.55:-2.15)*t);if(t>ZP&&!bh&&!cX){S au=zE;aI(au,cx.J,ca&1,min(aX,yy()+.006));
aI(zS,cx.J,!(ca&1),min(aX,yy()+.006));zS=cx.J;ZP+=.16;
}cx.yR=5+200*t*t*t;if(t>.83&&cx.Xa.aw>aB)cx=ag(zE);if(t>.83)cx.zN=aB;if(!cX&&!be){for(int k=0;k<100;++k)bridge(cx,cU*.87);int yJ=bh?10:52;
for(int k=0;k<yJ;++k)heatMove(cx,cU*.92);
}for(int cN=0,cZ=cX||be?1024:448;cN<cZ;++cN){ae move=propose(cx);if(!move.end)continue;zB da;if(cx.X1(move,-1e50,da,false,cu(),cU)>-1e50)cx.X2(move,da);
}
}
}S zl(S Xx,int ck,int dj,bool cr,C zh,
C av,C aX,bool optimize=false,C yE=0){using aa=uint64_t;if(yy()>=aX||int(Xx.size())!=n)return{};if(cr)reverse(Xx.begin(),Xx.end());int Xu[K],Xf[K],zc[K];
for(int i=0;i<n;++i){int u=Xx[i];Xu[u]=i;Xf[u]=max(i-ck,cr?n-1-Hi[u]:Lo[u]);zc[u]=min(i+ck,cr?n-1-Lo[u]:Hi[u]);
}C yQ=max(1,Q+au.aj.bj);auto ZQ=[&](int u,int v){const ac& e=cr?zF[v][u]:zF[u][v];return n*(e.bj/yQ-Xm*e.ct);
};C mp[K],sl[K];ad Xv;
if(yE){for(int i=0;i<n;++i)Xv=Xv+zu[i];
for(int i=0;i<n;++i){sl[i]=(cr?-br:br)*bf(zu[i],Xv);
mp[i]=clamp(.5*(Xf[i]+zc[i])-1350*sl[i],C(Xf[i]),C(zc[i]));
mp[i]+=0.42*(Xu[i]-mp[i]);
}}
auto Xs=[&](int u,int v){if(!yE||u==n||v==n)return 0.;
C t=clamp((mp[u]+mp[v]-1)*.5,C(max(Xf[u],Xf[v]-1)),C(min(zc[u],zc[v]-1)));
C a=t-mp[u],b=t+1-mp[v];
return 0.00052*(a*a+b*b)+0.32*(sl[u]*a+sl[v]*b);
};C Xt[K]={},X4[K]={};for(int cN=0;cN<4&&av>0;++cN){for(int a=0;a<=n;++a){C first=-1e10,second=-1e10;int zy=a==n?0:max(0,Xu[a]-2*ck-1);
int yt=a==n?n:min(n,Xu[a]+2*ck+2);for(int j=zy;j<=yt;++j){int b=j==yt?n:Xx[j];if(a==b)continue;int u=(cN&1)?b:a,v=(cN&1)?a:b;if(u==n){if(Xf[v])continue;}
else if(v==n){if(zc[u]<n-1)continue;}else if(Xf[u]+1>zc[v]||zc[u]+1<Xf[v]||
(cr?cf[v][u]:cf[u][v]))continue;
C z=ZQ(u,v)-Xs(u,v)-((cN&1)?Xt[u]:X4[v]);if(z>first){second=first;first=z;}else if(z>second)second=z;
}if(first>-1e9)(cN&1?X4[a]:Xt[a])=second<-1e9?first:(first+second)*.5;
}
}vector<C>cn((n+1)*(n+1));for(int u=0;u<=n;++u)for(int v=0;v<=n;++v)
cn[u*(n+1)+v]=ZQ(u,v)-av*(Xt[u]+X4[v]);
struct Qv{int u,ci;};struct XD{C cA;int u,ci;};struct Yy{aa bE;XD aq,bO;C bF=0;};vector<Qv>zo;
zo.reserve(2*dj*n);vector<Yy>yW,O;const XD empty{-1e80,n,-1};yW.push_back({(aa(1)<<ck)-1,{0,n,-1},empty});int size=1;while(size<dj*(4*ck+8))size*=2;
S Yz(size,-1),cL(size,-1);vector<aa>YA(size);O.reserve(dj*(ck+2));vector<af>Xc;vector<ab>aj;struct Qw{int Yj,u,aF;};vector<Qw>Xz;
S yz;int zK=0;if(optimize){Xc.reserve(n*dj+1);Xc.push_back({0,Xh,0,0});aj.reserve(min(650000,n*dj*4));Xz.reserve(dj*(ck+2));yz.resize(dj*(ck+2)+1);
}const C Yl=(cr?-1.:1.)*n*zh*br;for(int k=0;k<n;++k){if((k&3)==0&&yy()>=aX)return{};int zy=k-ck,yt=min(n-1,k+ck);aa bH[64]={},aO[64]={},ZR=0,ZS=0;
aa YX=(aa(1)<<(yt-zy+1))-1;for(int j=max(zy,0);j<=yt;++j){int u=Xx[j],p=j-zy;if(Xf[u]<=k+1)ZS|=aa(1)<<p;if(Xf[u]<=k)ZR|=aa(1)<<p;aO[max(0,zc[u]-k)]|=aa(1)<<p;
for(int a:(cr?cd[u]:ye[u]))
if(Xu[a]>=zy)bH[p]|=aa(1)<<(Xu[a]-zy);
}int ZT[64],ZU=0;for(int d=0;d<ck;d++){if(aO[d])ZT[ZU++]=d;if(d)aO[d]|=aO[d-1];
}O.clear();Xz.clear();pair<C,int>Xn[64][67];if(yE)for(int i=max(0,zy);i<=yt;i++){int u=Xx[i],m=0;auto a=Xn[i-zy];a[m++]={-.48,63};a[m++]={-.48,63};C XO=-1.;
for(int j=max(max(0,zy),i-2*ck-1);j<=min(n,i+2*ck+1);j++){int v=j==n?n:Xx[j];if(v==n?zc[u]<n-1:u==v||Xf[u]+1>zc[v]||zc[u]+1<Xf[v]||
(cr?cf[v][u]:cf[u][v]))continue;
C q=cn[u*(n+1)+v]-Xs(u,v);if(j>yt)XO=max(XO,q);else a[m++]={q,j-zy};
}a[m++]={XO,63};sort(a,a+m,greater<>());
}for(const Yy& g:yW){aa yq=YX&~g.bE;C local=-1e60;aa ah=yq&ZR;if(!(g.bE&1))ah&=1;for(int ev=0;ev<ZU&&ah;++ev){int d=ZT[ev];aa yc=yq&aO[d];
if(__builtin_popcountll(yc)>=d+1){ah&=yc;break;}
}if(!ah)continue;C bY[64]={},XL=0;if(yE){aa Qx=yq&ZS;C Y3[64]={};for(aa x=yq;x;x&=x-1){int i=astra17compat::countr_zero(x);auto t=Xn[i];while(g.bE>>t->second&1)++t;auto[Xa,j]=*t++;XL+=Xa;
auto b=t-1;if(j!=63){while(g.bE>>t->second&1)++t;
C XK=Xa-t->first;C ZV=0.49*min(XK,Y3[j]);XL-=ZV;
bY[j]+=XK-ZV;Y3[j]=max(Y3[j],XK);}if((ah>>i&1)&&k<n-1){aa XS=yq^(aa(1)<<i);while(b->second!=63){int h=b->second;
if((Qx>>h&1)&&!(bH[h]&XS))break;
++b;
}bY[i]+=0.57*(Xa-b->first);
}
}}const C*a=&cn[g.aq.u*(n+1)];const C*b=&cn[g.bO.u*(n+1)];ad X5;while(ah){int p=__builtin_ctzll(yq);int u=Xx[zy+p];aa YB=aa(1)<<p;yq^=YB;if(ah&YB){ah^=YB;
if(!(bH[p]&~g.bE)){C s=g.aq.cA+a[u],t=g.bO.cA+b[u];C Xa=max(s,t)-Yl*bf(X5,zu[u])-(yE?0.004*(Xu[u]-k):0.);if(k==n-1)Xa+=cn[u*(n+1)+n];XD end{Xa,u,s>=t?g.aq.ci:g.bO.ci};
aa aF=(g.bE|YB)>>1;C merit=Xa+yE*(XL-bY[p]);
if(yE&&aF!=(aa(1)<<ck)-1){if(merit<local-0.14){X5=X5+zu[u];continue;}local=max(local,merit);}
int h=int((aF*11995408973635179863ULL)>>(64-__builtin_ctz(size)));while(cL[h]==k&&YA[h]!=aF)h=(h+1)&(size-1);if(cL[h]!=k){cL[h]=k;YA[h]=aF;
Yz[h]=int(O.size());O.push_back({aF,end,empty,merit});
}else{auto& e=O[Yz[h]];e.bF=max(e.bF,merit);if(end.cA>e.aq.cA)swap(end,e.aq);
if(yE&&k+1<n&&aF==(aa(1)<<ck)-1){
int r=Xx[k+1];
auto join=[&](XD t){return t.cA+cn[t.u*(n+1)+r];};
if(join(end)>join(e.bO))e.bO=end;
}else if(end.cA>e.bO.cA)e.bO=end;
}if(optimize)Xz.push_back({zK+int(&g-yW.data()),u,Yz[h]});
}
}X5=X5+zu[u];
}
}if(O.empty())return{};int Qy=O.size();if(int(O.size())>dj){nth_element(O.begin(),O.begin()+dj,O.end(),
[](const Yy& a,const Yy& b){return a.bF>b.bF;});if(optimize||yE){aa yo=(aa(1)<<ck)-1;int X6=int((yo*11995408973635179863ULL)>>(64-__builtin_ctz(size)));
while(cL[X6]==k&&YA[X6]!=yo)X6=(X6+1)&(size-1);
if(cL[X6]==k)for(int i=dj;i<int(O.size());++i)if(O[i].bE==yo){swap(O[i],O[dj-1]);break;
}
}O.resize(dj);
}if(optimize){int bL=Xc.size();Xc.resize(bL+O.size(),{0,Xh,0,0});fill_n(yz.begin(),Qy,-1);for(int i=0;i<int(O.size());++i){aa Xi=O[i].bE;
int h=int((Xi*11995408973635179863ULL)>>(64-__builtin_ctz(size)));while(cL[h]==k&&YA[h]!=Xi)h=(h+1)&(size-1);if(cL[h]!=k)return{};yz[Yz[h]]=bL+i;
}int it=0;for(int j=zK;j<bL;++j){af& bI=Xc[j];bI.begin=aj.size();for(;it<int(Xz.size())&&Xz[it].Yj==j;++it){const auto& x=Xz[it];int to=yz[x.aF];
if(to<0)continue;
int u=x.u;ad cN=zu[u];if(cr)swap(cN.xI,cN.zh);Xc[to].xI=bI.xI+cN.xI;aj.push_back({u,to,bI.xI*cN.zh,0});
}bI.end=aj.size();
}zK=bL;if(aj.size()>850000)return{};
}for(auto& g:O){auto ZW=[&](XD& e){zo.push_back({e.u,e.ci});e.ci=int(zo.size())-1;
};ZW(g.aq);if(g.bO.cA>-1e75)ZW(g.bO);
}yW.swap(O);
}S W;for(int i=yW[0].aq.ci;i>=0;i=zo[i].ci)W.push_back(zo[i].u);if(!cr)reverse(W.begin(),W.end());bs(W);if(optimize&&yy()<aX)xE(Xc,aj,aX,cr);return W;
}void zJ(S ao,int w,C aX){if(yy()>=aX||ao.empty())return;vector<af>Xc;vector<ab>aj;Xc.reserve(65536);aj.reserve(230000);Xc.push_back({0,Xh,0,0});
S Y4(1,(1<<w)-1),O;S Y5(1<<(2*w),-1);int di[K],yP[K];for(int k=0;k<n;++k)di[ao[k]]=k;int Qz=0;for(int k=0;k<n;++k){
if((k&7)==0&&yy()>=aX)return;
int zy=k-w,yt=min(k+w,n-1);for(int j=max(0,zy);j<=yt;++j){int u=ao[j];int bE=0;for(int p:ye[u])if(di[p]>=zy)bE|=1<<(di[p]-zy);
yP[j-zy]=bE;
}int QA=Xc.size();O.clear();unsigned ah=0;for(int i=max(0,zy);i<=yt;++i){int u=ao[i];if(Lo[u]<=k&&k<=Hi[u])ah|=1u<<(i-zy);
}for(int bE:Y4){int id=Qz++;Xc[id].begin=aj.size();Xb xI=Xc[id].xI;unsigned bM=(bE&1)?ah&~bE:ah&1;for(;bM;bM&=bM-1){int j=__builtin_ctz(bM);
if(yP[j]&~bE)continue;
int u=ao[zy+j],aF=(bE|(1<<j))>>1;if(w>5&&__builtin_popcount(unsigned(aF)>>w)>(w==7?2:1))continue;if(Y5[aF]<QA){Y5[aF]=Xc.size();
Xc.push_back({xI+zu[u].xI,Xh,0,0});O.push_back(aF);
}aj.push_back({u,Y5[aF],xI*zu[u].zh,0});
}Xc[id].end=aj.size();
}Y4.swap(O);if(aj.size()>800000||Y4.empty())return;
}xE(Xc,aj,aX);
}void remix(const S& W,C aX,int yv){S bB[2];int QB=1+yu(6),cG=0;for(int u:W){if(!yu(QB))cG^=1;bB[cG].push_back(u);
}zt(bB[0],bB[1],aX,yv);
}void rescue(C aX){for(int k=0;k<90&&yy()<aX&&au.aw>aB;++k){bool back=k%2,XG;auto& Xc=back?ye:cd;for(int u:cY){auto& aj=Xc[u];
for(int i=int(aj.size())-1;i>0;--i)swap(aj[i],aj[yu(i+1)]);
}S W=zY(cover(back),back,XG);bs(W);if(au.aw>aB)bs(cz(W,back,0));
}for(int it=0;au.aw>aB&&yy()<aX;++it){if(!al.empty()){ag X7(al);X7.aT(min(aX,yy()+.08),12);if(au.aw>aB)zJ(al,4,aX);if(au.aw>aB&&yy()<aX)
zl(al,14+it%3*5,160,it%2,1e11,0.,min(aX,yy()+.25),true);
if(au.aw<=aB)return;
for(int t=0;t<4&&yy()<aX;++t)remix(al,aX,0);
}if(au.aw<=aB)return;S bT(n,-1);bool back=it%2,XG;for(int u:cY){auto& bM=back?cd[u]:ye[u];if(!bM.empty())bT[u]=bM[yu(bM.size())];
}S W=zY(bT,back,XG);bs(W);for(int Y6=0;Y6<2;++Y6){S da=cz(W,Y6,0);bs(da);if(au.aw<=aB)return;if(!da.empty()&&yy()<aX){ag QC(da);
QC.aT(min(aX,yy()+.04),8);
}
}
}
}S bundles(const S& yo,C QD,bool QE){struct QF{S W;int Xf,zc;C aD;bitset<K>in,yf,O;
};vector<QF>ax(n);int bQ[K],yC[K];for(int k=0;k<n;++k){int u=yo[k];bQ[u]=u;yC[u]=k;auto& b=ax[u];b.W={u};b.Xf=Lo[u];b.zc=Hi[u];
b.yf=cf[u];b.O=cP[u];b.in.set(u);b.aD=k;
}auto yh=[&](int u,int v){return n*(zF[u][v].bj/max(1.,Q+88000.*(n-1))-zF[u][v].ct*Xm);
};vector<tuple<C,int,int>>YC;for(int u=0;u<n;++u){const auto& XC=bP[u];for(int v:XC){const auto& in=XB[v];if(in.empty())continue;C cA=yh(u,v);
C Xt=XC[0]==v&&XC.size()>1?yh(u,XC[1]):yh(u,XC[0]);C X4=in[0]==u&&in.size()>1?yh(in[1],v):yh(in[0],v);C aU=cA-.5*(Xt+X4);C dh=aU+.27*cA+QD*(cu()-.5);
dh-=.12*abs(yC[u]-yC[v])/n;if(dh>.034)YC.emplace_back(-dh,u,v);
}
}sort(YC.begin(),YC.end());for(auto[Yi,u,v]:YC){int a=bQ[u],b=bQ[v];if(a==b)continue;auto& x=ax[a];auto& y=ax[b];int zz=x.W.size(),sz=zz+y.W.size();
if(sz>30||x.W.back()!=u||y.W.front()!=v||(x.yf&y.in).any())continue;
auto Xv=x.in|y.in;auto ye=(x.yf|y.yf)&~Xv;auto cd=(x.O|y.O)&~Xv;if((ye&cd).any())continue;
int lo=max({x.Xf,y.Xf-zz,int(ye.count())});int hi=min({x.zc,y.zc-zz,n-sz-int(cd.count())});if(lo>hi)continue;for(int z:y.W)bQ[z]=a;
x.W.insert(x.W.end(),y.W.begin(),y.W.end());x.Xf=lo;x.zc=hi;x.in=Xv;x.yf=ye;x.O=cd;x.aD+=y.aD;y.W.clear();
}vector<pair<C,int>>YD;for(int a=0;a<n;++a){auto& b=ax[a];if(b.W.empty())continue;C k=b.aD/b.W.size();C Ye=.75*k+.25*(b.Xf+b.zc+b.W.size()-1)*.5;
YD.emplace_back(Ye,a);
}sort(YD.begin(),YD.end());S XV;for(auto[t,a]:YD){auto& W=ax[a].W;XV.insert(XV.end(),W.begin(),W.end());
}return cz(XV,QE,0);
}void chase(C cO,C bn){if(n<6||yy()>=cO)return;C begin=yy();int db=0;struct QG{float c;int yH;float zm;};static QG zq[K][K];static int cL=0;
const C tx[]={(be?500.0:380.0),0.8,(be?0.4:0.42),(be?0.16:0.8),(be?0.026:0.16),(be?0.08:0.012),(be?0.06:0.03),(be?0.0:0.01),(be?0.52:0.52),0.64,-0.03,0.68};C YE=1./max(1,Q+au.aj.bj);C XC[K]={},in[K]={};auto w=[&](int u,int v){ac z=zF[u][v];return z.bj*YE-z.ct*Xm;
};for(int i=0;i<n;i++){if(!bP[i].empty())XC[i]=w(i,bP[i][0]);if(!XB[i].empty())in[i]=w(XB[i][0],i);
}if(pr)for(int i=0;i<n;i++){XC[i]=.095*XC[i]+1.81*yN[0][i];in[i]=.095*in[i]+1.81*yN[1][i];
}auto bD=[&](int u,int v){return C(zq[u][v].zm);};int cH=0;for(int i=0;i<n;i++)cH+=Hi[i]-Lo[i];bool ZX=cH<n*100&&(!be||cH<60*n);
int yl=0;for(int i=0;i<n;i++)yl+=ye[i].empty();bool yw=!be&&!bh&&yl*7>=n;C yQ=(Xr>1?0.126:bn)/n;int cE[K]={},Y7=0;S yW=zE;C yf=au.df();
for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){C t=w(i,j);zq[i][j]={float(t),0,float(i==n||j==n?0.:.5*(XC[i]+in[j])-t+(bh?0.6*XJ[i][j]:Xr>1?0.47*min(.6/n,double(XJ[i][j])):0.))};
}static float yO[K][K];vector<pair<int,int>>xJ;auto cZ=[&](const S& a){C p=0;for(int j=1;j<n;j++)p+=yO[a[j-1]][a[j]];return p;
};auto ZY=[&](){for(auto[u,v]:xJ){yO[u][v]=0;zq[u][v].c=w(u,v);}xJ.clear();
};auto QH=[&](int k){int u=yW[k-1],v=yW[k];if(!yO[u][v])xJ.push_back({u,v});yO[u][v]+=(be?.068:bh?.045:.064)/n;zq[u][v].c=w(u,v)-yO[u][v];
};C QI=(be?.044:bh?.027:.039)/n,X8[4]={1,1,1,1};int ZZ=be?1140:bh?525:340,QJ=be?11:bh?8:21;int cK=0,ai=6;ag cv(zE),r;C bR=0;while(yy()<cO){C XT=0;Xb Y8=aB;if(Xr>1){yf=cv.Xa.df()-bR;
C t=(yy()-begin)/(cO-begin);
XT=(Xr-1)*br*clamp(6.2*(1-t)-.54,0.,1.)*clamp(.65-1500*(aB-cv.Xa.aw)*br,.28,.65);
}if((be||bh)&&db%int(tx[0])==int(tx[0])-1){
C f[2][K]={};int l[K],h[K];for(int i=0;i<n;i++){
l[i]=Lo[i];h[i]=Hi[i];
for(int j:ye[i])l[i]=max(l[i],cv.yd[j]+1);
for(int j:cd[i])h[i]=min(h[i],cv.yd[j]-1);
}
for(int i=0;i<n;i++)for(int rev=0;rev<2;rev++){
auto& v=rev?XB[i]:bP[i];pair<C,int> Xy[K];int Xe=0;
for(int j:v){int x=rev?j:i,y=rev?i:j,a=cv.yd[x]+1,b=cv.yd[y];
C val=tx[1]*(rev?yN[0][j]:yN[1][j])-zq[x][y].c;
val-=tx[2]*bD(rev?x:cv.at(b-1),rev?cv.at(a):y);
if(be){
int XF=max({0,l[x]+1-b,b-h[x]-1}),g2=max({0,l[y]-a,a-h[y]});
val+=(tx[3]*(XF&&g2)+tx[4]*(XF>0||g2>0)+tx[5]*abs(a-b)/n)/n;
}else{
ad t=cv.cg[b]-cv.cg[a];
val+=tx[3]*XJ[x][y]+br*(tx[4]*min(bf(t,zu[y]),bf(zu[x],t))+tx[5]*max(bf(t,zu[y]),bf(zu[x],t)));
}
val+=(tx[6]*(cu()-.5)+tx[7]*(a==b))/n;
Xy[Xe++]={val,j};
}sort(Xy,Xy+Xe);for(int k=0;k<Xe;k++)v[k]=Xy[k].second;
if(Xe>=3){
f[rev][i]=min(.17/n,max(-.17/n,
-((1-tx[9])*Xy[0].first+tx[9]*.5*(Xy[1].first+Xy[2].first))-(rev?yN[1][i]:yN[0][i])-tx[10]/n));
}
}
for(int i=0;i<n;i++)for(int j=0;j<n;j++)
zq[i][j].zm=.5*(XC[i]+in[j])-w(i,j)+(bh?tx[11]*XJ[i][j]:0.)+tx[8]*(f[0][i]+f[1][j]);
}
C bS=bR,yM=0;S az;C bC=-1e90;C as=au.df();++db;++cL;int op=0;C QK=cu()*accumulate(X8,X8+4,0.);while(op<3&&(QK-=X8[op])>0)op++;int aS=4+yu(ai);
C Z0=db%5==0?.25:db%5==1?.76:.56;C Z1=(db%3==0?.28:.43)/n;bool aH=yu(2);C xG=yQ*(.3+cu())*(1.25-.82*(yy()-begin)/(cO-begin));bool Yh=db%6==0;
auto XK=[&](int k){if(k<0||k>=n)return 0.;int u=cv.J[k];return br*bf(ZM[u]-ad{cv.cg[k].xI,cv.cg[k].zh},zu[u]);};
auto Y9=[&](int k){int u=cv.at(k-1),v=cv.at(k);return bD(u,v)+(bh?0.27*(XK(k-1)+XK(k))-0.35*XJ[u][v]:Xr>1?0.19*Xr*(XK(k-1)+XK(k))-0.27*XJ[u][v]:0.);};
if(Xr>1?cu()<0.66:(bh||be)&&yu(10)<(bh?6:2))op=1;
int Xl=yu(n+1);if(op==0&&Xl){auto& Xz=bP[cv.at(Xl-1)];if(!Xz.empty())Xl=cv.yd[Xz[yu(min(7,int(Xz.size())))]];
}if(op==3){int l=min(n-1,aS);Xl=yu(n+1-l);if(yu(2))Xl+=l;
}for(int z=op==1?(bh?4+yu(28):2+yu((Xr>1?26:14))):0;z>0;--z){int k=1+yu(n-1);if(Y9(k)>Y9(Xl))Xl=k;
}bool Z2=Xr>1||((yw||!ZX)&&yu(be?24:10));if(Z2){struct Yn{ag r;int yc;C yR;
};struct QL{ae m;zB v;int O,QM,u,vv;C cA,Xs;
};static Yn Z3[2][9];Yn*bx=Z3[0],*yi=Z3[1];int zC=1;bx[0].yc=Xl;bx[0].yR=bR;C zv=(bh?0.89:be?.88:.82)+.17*cu();int zL=bh&&!be?5+yu(5):be?2+yu(3):3+yu(5);for(int z=0;z<min(aS,bh||be?21:17)&&yy()<cO;z++){
QL Xd[10];int Xe=0;C yX=yf-(be?.30:.24)/n;C zO=au.df();for(int j=0;j<zC;j++){auto& bI=bx[j];auto& p=z?bI.r:cv;int k=bI.yc;zq[p.at(k-1)][p.at(k)].yH=cL;
C ao=p.Xa.df()-bI.yR;auto zf=[&](auto X9){constexpr int bG=decltype(X9)::value;auto zH=[&](int a,int b,int d,int u,int v,Xb aQ,C xL){if(xL+.3*xG<=yX)return;
xL+=.3*xG*cu();if(xL<=yX)return;int yd=Xe;for(int r=0;r<Xe;r++)if(Xd[r].u==u&&Xd[r].vv==v){yd=r;break;}if(yd<Xe&&xL<=Xd[yd].cA)return;
int l=p.at(a-1),x=p.J[a],m=p.J[b-1],y=p.J[b],h=p.J[d-1],t=p.at(d);ae mv{a,b,b,d};zB YF;if(!bh&&!p.ZL(mv))return;
YF={p.Xa.aw+aQ,p.Xa.aj+zF[l][y]+zF[m][t]+zF[h][x]-zF[l][x]-zF[m][y]-zF[h][t]};if(YF.aw<=aB&&YF.df()>zO+1e-13)xL=1e10;
C QN=bI.yR+yO[l][y]+yO[m][t]+yO[h][x]-yO[l][x]-yO[m][y]-yO[h][t];if(yd==Xe)Xe=min(Xe+1,zL);while(yd&&Xd[yd-1].cA<xL){Xd[yd]=Xd[yd-1];yd--;}
Xd[yd]={mv,YF,u==l?a:u==m?d:a+d-b,j,u,v,xL,QN};if(Xe==zL)yX=Xd[Xe-1].cA;
};auto push=[&](int a,int b,int d)__attribute__((always_inline)){if(a<0||d>n||a>=b||b>=d)return;if constexpr(bG!=1)if(a+d-b>Hi[p.J[a]]||Lo[p.J[b]]>a)return;
Xb aQ=bG==0?0:bf(p.cg[b]-p.cg[a],p.cg[d]-p.cg[b]);if(bG&&p.Xa.aw+aQ>Y8)return;
int l=p.at(a-1),x=p.J[a],m=p.J[b-1],y=p.J[b],h=p.J[d-1],t=p.at(d);auto& YG=zq[l][y];auto& YH=zq[m][t];auto& Za=zq[h][x];
C g=k==a?YH.zm:k==d?YG.zm:Za.zm;
C YI=db%4?max(max(YG.zm,YH.zm),Za.zm):g;
C q=ao+YG.c+YH.c+Za.c-zq[l][x].c-zq[m][y].c-zq[h][t].c-aQ*br;
C xL=q+zv*YI-XT*(p.Xa.aw+aQ-cv.Xa.aw);
if(xL+.3*xG<=yX)return;
int u=k==a?m:k==d?l:h,v=k==a?t:k==d?y:x;
if(YI>g){if(YG.zm==YI)u=l,v=y;else if(YH.zm==YI)u=m,v=t;else u=h,v=x;}
if(zq[u][v].yH!=cL)zH(a,b,d,u,v,aQ,xL);
};if constexpr(bG<2){int a[50],b[50],A=0,B=0;bitset<K>F,G;F.set(k);G.set(k);auto Xw=[&](int i,bool zy){if(i<0||i>n)return;if(zy&&!F[i])a[A++]=i,F.set(i);
if(!zy&&!G[i])b[B++]=i,G.set(i);
};int h=bh?(z?2:5):be?(z?3:6):Xr>1?(z?2:5):(z?4:7);for(int s=-h;s<=h;s++)Xw(k+s,true),Xw(k+s,false);int l=A,r=B;if(k)for(int v:bP[p.J[k-1]]){Xw(p.yd[v],true);if(A-l>=(bG==0?(z?9:16):z?6:12))break;
}if(k<n)for(int v:XB[p.J[k]]){Xw(1+p.yd[v],false);if(B-r>=(bG==0?(z?9:16):z?6:12))break;
}const bool XP=bG==0||db%4!=0;struct YJ{int i,l,r;float Xj,bi;int Zb;C XF;ad Z4;
};int bw=p.at(k-1),bm=p.at(k);float Xj=zq[bw][bm].c;auto XH=[&](int i,bool zy){int l=p.at(i-1),r=p.at(i);
auto& Zc=zy?zq[bw][r]:zq[l][bm];return YJ{i,l,r,zq[l][r].c,Zc.c,Zc.yH,Zc.zm,bG?p.cg[i]-p.cg[k]:ad{}};
};auto xH=[&]<int Zd=0>(const YJ& L,const YJ& R)__attribute__((always_inline)){int i=L.i,jj=R.i;int a,b,d;if constexpr(Zd==1){a=i;b=jj;d=k;}else if constexpr(Zd==2){a=jj;b=k;d=i;}
else if constexpr(Zd==3){a=k;b=i;d=jj;}else if(k<i&&i<jj)a=k,b=i,d=jj;else if(i<jj&&jj<k)a=i,b=jj,d=k;
else if(jj<k&&k<i)a=jj,b=k,d=i;else return;
if constexpr(bG==0)if(a+d-b>Hi[p.J[a]]||Lo[p.J[b]]>a)return;
if(XP&&(L.Zb==cL||R.Zb==cL))return;
auto& e=zq[L.l][R.r];if(e.yH==cL)return;Xb aQ=0;
if constexpr(bG==1){aQ=bf(L.Z4,R.Z4);if(p.Xa.aw+aQ>Y8)return;
}C q=ao+L.bi+e.c+R.bi-Xj-L.Xj-R.Xj-aQ*br;
C XF=XP?max(L.XF,R.XF):e.zm;
C xL=q+zv*max(C(e.zm),XF);if constexpr(bG)if(XT)xL-=XT*(p.Xa.aw+aQ-cv.Xa.aw);
if(xL+.3*xG<=yX)[[likely]]return;
int u=L.l,v=R.r;if(XF>e.zm){if(L.XF>R.XF)u=bw,v=L.r;else u=R.l,v=bm;}
zH(a,b,d,u,v,aQ,xL);
};YJ zy[50],yt[50];for(int y=0;y<B;y++)yt[y]=XH(b[y],false);int first=min(k,h);
for(int x=0;x<A;x++){int i=a[x];zy[x]=XH(i,true);if(XP&&zy[x].Zb==cL)continue;
if(i<k){for(int y=max(0,i-k+first+1);y<first;y++)xH.template operator()<1>(zy[x],yt[y]);for(int y=r;y<B;y++)xH(zy[x],yt[y]);}
else{for(int y=0;y<first;y++)xH.template operator()<2>(zy[x],yt[y]);for(int y=min(r,first+i-k);y<r;y++)xH.template operator()<3>(zy[x],yt[y]);for(int y=r;y<B;y++)xH(zy[x],yt[y]);}
}if((bG==0&&(!z||db%2==0))||db%3==0){for(int x=0;x<(bG?A:l);x++){int w=bG?(z?5:9):(z?9:16);for(int v:bP[zy[x].l]){int i=p.yd[v];if(!G[i])xH(zy[x],XH(i,false));if(!--w)break;
}
}for(int y=0;y<(bG?B:r);y++){int w=bG?(z?5:9):(z?9:16);for(int v:XB[yt[y].r]){int i=p.yd[v]+1;if(!F[i])xH(XH(i,true),yt[y]);if(!--w)break;
}
}
}for(int x=l;x<A;x++)for(int t=1;t<=h+1;t++){int v=a[x]+t;if(v<=n&&!G[v])xH(zy[x],XH(v,false));
}for(int y=r;y<B;y++)for(int t=1;t<=h+1;t++){int u=b[y]-t;if(u>=0&&!F[u])xH(XH(u,true),yt[y]);
}
}else{int L=z?7:10;if(k){int XQ=yw?(z?6:10):(z?10:14);for(int u:bP[p.J[k-1]]){int i=p.yd[u];if(i>k)for(int w=1;w<=L;w++){push(k,i,i+w);if(w<4)push(k-w,k,i);}
if(!--XQ)break;
}
}if(k<n){int XQ=yw?(z?6:10):(z?10:14);for(int u:XB[p.J[k]]){int i=p.yd[u]+1;if(i<k)for(int w=1;w<=L;w++){push(i-w,i,k);if(w<4)push(i,k,k+w);}if(!--XQ)break;
}
}int r=yw?(z?6:12):(z?13:23);for(int i=1;i<=r;i++)for(int w=1;w<=3;w++){push(k,k+i,k+i+w);push(k-i-w,k-i,k);if(w<=2)push(k-i,k,k+w);
}
}
};if((yw&&db%(Xr>1?81:13)==0)||(be&&!bh&&!(db%5))){int yk=be?(z?3:5):z?(z<3?5:4):8;auto ze=[&](int a,int b,int c,int d){int l=p.at(a-1),x=p.J[a],m=p.J[b-1],f=p.J[b],w=p.J[c-1],y=p.J[c],r=p.J[d-1],t=p.at(d);
int sh=(d-c)-(b-a);if(sh<0&&(Lo[f]>b+sh||Lo[w]>c-1+sh))return;if(sh>0&&(Hi[f]<b+sh||Hi[w]<c-1+sh))return;
Xb aQ=be?0:bf(p.cg[b]-p.cg[a],p.cg[d]-p.cg[b])+bf(p.cg[c]-p.cg[b],p.cg[d]-p.cg[c]);if(p.Xa.aw+aQ>Y8)return;
C xL=ao+zq[l][y].c+zq[w][x].c+zq[m][t].c+zq[r][f].c-zq[l][x].c-zq[m][f].c-zq[w][y].c-zq[r][t].c-aQ*br-XT*(p.Xa.aw+aQ-cv.Xa.aw);C g=max(max(bD(l,y),bD(w,x)),max(bD(m,t),bD(r,f)));
xL+=zv*g;if(xL+xG*.27<=yX)return;
int O=a,u=l,v=y;if(g>bD(l,y)){if(g==bD(w,x))u=w,v=x,O=c+sh;else if(g==bD(m,t))u=m,v=t,O=d;else u=r,v=f,O=b+sh;}
if(zq[u][v].yH==cL)return;
xL+=xG*.27*cu();if(xL<=yX)return;int yd=Xe;
for(int q=0;q<Xe;q++)if(Xd[q].u==u&&Xd[q].vv==v){yd=q;break;}
if(yd<Xe&&Xd[yd].cA>=xL)return;
ae mv{a,b,c,d};if(sh>0){
for(int i=b;i<c;i++)if(i+sh>Hi[p.J[i]])return;
}else if(sh<0){for(int i=b;i<c;i++)if(i+sh<Lo[p.J[i]])return;
}zB zg{p.Xa.aw+aQ,p.Xa.aj+zF[l][y]+zF[w][x]+zF[m][t]+zF[r][f]-zF[l][x]-zF[m][f]-zF[w][y]-zF[r][t]};if(zg.aw<=aB&&zg.df()>zO+1e-13)xL=1e10;
C Xs=bI.yR+yO[l][y]+yO[w][x]+yO[m][t]+yO[r][f]-yO[l][x]-yO[m][f]-yO[w][y]-yO[r][t];if(yd==Xe)Xe=min(Xe+1,zL);while(yd&&Xd[yd-1].cA<xL){Xd[yd]=Xd[yd-1];yd--;}
Xd[yd]={mv,zg,O,j,u,v,xL,Xs};if(Xe==zL)yX=Xd[Xe-1].cA;
};bitset<K>cE;struct QO{int yt[8],zy[8],Yp[8];};QO Z5[2];for(int ys=0;ys<2;ys++){auto& e=Z5[ys];int o=ys?n-k:k,H=min(yk,n-o);int bH=0,xC=n,XO=n;
unsigned yK=0;for(int i=0;i<H;i++){int u=p.J[ys?n-1-o-i:o+i];int Xp=ys?n-1-Hi[u]:Lo[u],hi=ys?n-1-Lo[u]:Hi[u];bH=max(bH,Xp-i);for(int v:ys?cd[u]:ye[u]){
int h=ys?n-1-p.yd[v]:p.yd[v];if(h<o)bH=max(bH,h+1);
}e.yt[i]=bH;xC=min(xC,hi-o-i);e.zy[i]=i+1+xC;for(int v:ys?ye[u]:cd[u]){int h=ys?n-1-p.yd[v]:p.yd[v];if(h<=o+i)continue;if(h<o+H)yK|=1u<<(h-o);else XO=min(XO,h);
}yK&=~(1u<<i);e.Yp[i]=yK?o+astra17compat::countr_zero(yK):XO;
}
}auto X3=[&](int x,int y,bool reverse){if(reverse){int Xy=x;x=n-y;y=n-Xy;}int D=y-x,Ze=min(yk,n-y),Zf=min(yk,D-1);if(!Ze||!Zf)return;
auto at=[&](int i){return p.J[reverse?n-1-i:i];};auto zp=[&](int u){return reverse?n-1-p.yd[u]:p.yd[u];};auto Z6=[&](int u){return reverse?n-1-Lo[u]:Hi[u];};
auto zd=[&](int u){return reverse?n-1-Hi[u]:Lo[u];};if(zd(at(y))>x||Z6(at(x))<y+1-Zf)return;int count=0;auto& e=Z5[reverse];if(y==(reverse?n-k:k)){
while(count<Ze&&x>=e.yt[count])++count;
}else for(int t=y;t<y+Ze;t++){int u=at(t);if(zd(u)>t-D)break;bool Z7=true;for(int v:reverse?cd[u]:ye[u])if(unsigned(zp(v)-x)<unsigned(D)){Z7=false;break;}
if(!Z7)break;
count++;
}if(!count)return;int Zg=x,xC=n;for(int zz=1;zz<=Zf;zz++){int yD;if(x==(reverse?n-k:k)){if(y>e.Yp[zz-1])continue;yD=min(count,e.zy[zz-1]-D);
}else{int u=at(x+zz-1);xC=min(xC,Z6(u)-(x+zz-1));for(int v:reverse?ye[u]:cd[u])if(zp(v)<y)Zg=max(Zg,zp(v)+1);if(Zg>x+zz)continue;yD=min(count,zz+xC-D);
}if(yD<1)continue;unsigned bits=(1u<<yD)-1;if(z)bits&=1u|(7u<<max(0,zz-2));while(bits){int r=1+astra17compat::countr_zero(bits);bits&=bits-1;if(reverse)ze(n-y-r,n-y,n-x-zz,n-x);
else ze(x,x+zz,y,y+r);
}
}
};auto cb=[&](int i){if(abs(i-k)<2||cE[i])return;cE[i]=true;int x=min(i,k),y=max(i,k);X3(x,y,false);X3(x,y,true);
};if(k){int m=z?7:14;for(int v:bP[p.J[k-1]]){cb(p.yd[v]);if(!--m)break;}}if(k<n){int m=z?7:14;for(int v:XB[p.J[k]]){cb(1+p.yd[v]);if(!--m)break;}}
for(int t=2;t<=(z?3:7);t++){if(k>=t)cb(k-t);if(k+t<=n)cb(k+t);
}
}if(be)zf(integral_constant<int,0>{});else if(bh||(yw&&db%(Xr>1?57:10)))zf(integral_constant<int,1>{});else zf(integral_constant<int,2>{});
}if(!Xe)break;zC=Xe;for(int j=0;j<Xe;j++){auto& p=Xd[j];auto& X9=yi[j];X9.yc=p.O;X9.yR=p.Xs;auto& Xt=X9.r;Xt.zr(z?bx[p.QM].r:cv,p.m,p.v);
C cA=p.v.df()-p.Xs-XT*(p.v.aw-cv.Xa.aw);if(cA>max(bC,yf-(be?.22:.16)/n)){bC=cA;az=Xt.J;yM=p.Xs;}
}if(au.df()>as+1e-12)break;swap(bx,yi);
}
}else{r=cv;r.zN=aB;r.yR=3;for(int t=0;t<aS&&yy()<cO;t++){ae aq{};zB da;C bo=-1e9,aM=-(t?.62:.48)/n;int O=-1;C ci=-1e9,bO=-1e9,cV=-1e9;
zB Z8;int Z9=0;ae Qa{};C av=.019/n;auto bK=[&](ae m){auto[a,b,c,d]=m;int l=r.at(a-1),x=r.at(a),y=r.at(b-1),u=r.at(c),z=r.at(d-1),q=r.at(d);
if(zq[l][u].yH==cL||zq[y][q].yH==cL)return;
C aU=zq[l][u].c+zq[y][q].c-zq[l][x].c-zq[z][q].c;if(b==c)aU+=zq[z][x].c-zq[y][u].c;
else aU+=zq[z][r.J[b]].c+zq[r.J[c-1]][x].c-zq[y][r.J[b]].c-zq[r.J[c-1]][u].c;
ad X=r.cg[b]-r.cg[a],Y=r.cg[c]-r.cg[b],Z=r.cg[d]-r.cg[c];Xb dc=bf(X,Y+Z)+bf(Y,Z);
Xb aw=r.Xa.aw+dc;if(aw>r.zN)return;C bj=aU-br*(dc+3*(max(0LL,aw-aB)-max(0LL,r.Xa.aw-aB)));if(bj<=aM)return;C XP=-1e8;int Qb=-1;
auto Ya=[&](int i,int j,int k){C xL=bD(i,j);if(xL>XP){XP=xL;Qb=k;}};Ya(l,u,a);Ya(y,q,d);if(b==c){if(zq[z][x].yH==cL)return;Ya(z,x,a+d-c);
}else{if(zq[z][r.J[b]].yH==cL||zq[r.J[c-1]][x].yH==cL)return;Ya(z,r.J[b],a+d-c);Ya(r.J[c-1],x,a+d-b);
}C yV=bj+min(Z1,XP)*Z0+xG*cu();zB v;if(yV+av<bo||yV<=cV||r.X1(m,-1e50,v)<=-1e50)return;if(yV>ci){cV=bO;bO=ci;ci=yV;Qa=m;Z8=v;Z9=Qb;
}else if(yV>bO){cV=bO;bO=yV;}else cV=yV;
};const int H=aH?2:yu(3)?4:9;auto yx=[&](int i){if(i==Xl||cE[i]==Y7)return;cE[i]=Y7;ci=bO=cV=-1e9;int a=min(Xl,i),b=max(Xl,i);
const int bm=r.at(a-1),cS=r.at(b);int x=r.J[a],y=r.J[b-1];if(b<n&&a>=Lo[cS]){int hi=min({n-b,H,Hi[x]-a});for(int k=1;k<=hi;k++){if(Lo[r.J[b+k-1]]>a+k-1)break;
bK({a,b,b,b+k});
}
}if(a&&b-1<=Hi[bm]){int hi=min({a,H,a-Lo[x]});for(int k=1;k<=hi;k++){if(Hi[r.J[a-k]]<b-k)break;bK({a-k,a,a,b});
}
}if(b-a>1){int hi=min(b-a-1,H);for(int k=1;k<=hi;k++){if(b-k>Hi[x]||Lo[r.J[a+k]]>a)continue;bK({a,a+k,a+k,b});
}hi=min(hi,b-a-1-hi);for(int k=1;k<=hi;k++){if(a+k-1<Lo[y]||Hi[r.J[b-k-1]]<b-1)continue;bK({a,b-k,b-k,b});
}
}if(b<n&&Lo[cS]<=a&&Hi[x]>=b){bK({a,a+1,b,b+1});if(b-a>2&&b+1<n){bK({a,a+2,b,b+2});if(!aH){bK({a,a+1,b,b+2});bK({a,a+2,b,b+1});}if(Yh&&b+3<=n&&b-a>3){
for(int i=3;i<=min(5,n-b);i++){bK({a,a+1,b,b+i});bK({a,a+2,b,b+i});if(b-a>i){bK({a,a+i,b,b+1});bK({a,a+i,b,b+i});}
}
}
}
}if(ci>-1e8){C bF=ci+min(av,.23*(ci-bO+(aH?0:ci-cV)));if(bF>bo){bo=bF;aq=Qa;da=Z8;O=Z9;aM=max(aM,bo-av-Z1*Z0-xG);
}
}
};++Y7;int Qc=ZX?17:aH?7:yu(4)?21:65;for(int i=max(0,Xl-Qc);i<=min(n,Xl+Qc);i++)yx(i);
if(Xl){int XQ=aH?9:23;for(int v:bP[r.J[Xl-1]]){yx(r.yd[v]);if(!--XQ)break;}}if(Xl<n){int XQ=aH?9:23;for(int v:XB[r.J[Xl]]){yx(r.yd[v]+1);if(!--XQ)break;}}
if(!aq.end)break;
for(int k:{aq.YL,aq.Qp,aq.Qq,aq.end})zq[r.at(k-1)][r.at(k)].yH=cL;
auto[a,b,c,d]=aq;
auto yR=[&](int k){return yO[r.at(k-1)][r.at(k)];};bS-=yR(a)+yR(b)+yR(d)+(b==c?0:yR(c));r.X2(aq,da);bS+=yR(a)+yR(a+d-c)+yR(d)+(b==c?0:yR(a+d-b));
if(au.df()>as+1e-12){break;}if(t>=1&&r.Xa.aw<=aB&&r.Xa.df()-bS>bC&&r.Xa.df()-bS>yf-.175/n){bC=r.Xa.df()-bS;yM=bS;az=r.J;
}if(r.Xa.df()<as-1./n)break;Xl=O;
}
}if(!bh&&db%(Xr>1?53:87)==0)aI(zE,Z2?cv.J:r.J,yu(2),cO);bool Zh=au.df()>as+1e-12;if(Zh){cK=0;ai=max(6,ai-2);}else if(++cK%84==0)ai=min(19,ai+3);
X8[op]=.98*X8[op]+.02*(Zh?12:bC>yf?2:.28);if(Zh||cK>=ZZ){if(cK>=ZZ||xJ.size()>30)ZY();cK=0;yW=zE;cv=ag(zE);bR=cZ(zE);yf=au.df()-bR;
}else if(bC+yM>as-(be?1.28:.86)/n&&bC>yf+QI*log(cu())){yW=move(az);yf=bC;bR=yM;cv=ag(yW);
}if(cK&&cK%QJ==0){for(int z=0;z<1+ai/7;z++){int k=1;C aq=-1e9;for(int x=0;x<25;x++){int j=1+yu(n-1),u=yW[j-1],v=yW[j];C s=(.04/n+Y9(j))/(1+30*n*yO[u][v]);
if(s>aq){aq=s;k=j;}
}QH(k);
}bR=cZ(yW);yf=cv.Xa.df()-bR;
}
}ZY();
}void search(){if(zs()){za=true;return;}const C YK=bA-.015;C aY=min(YK,max(yy()+.75,bA*.35));if(!bh)Qm(min(YK*.2,yy()+.11));if(YW())return;
int Yb=0;for(int u=0;u<n;u++)Yb+=Hi[u]-Lo[u];if(Yb<=n*75&&!bh)aY=YK-.24;if((Yb>=n*95&&bh)||(Yb>=n*60&&be&&!bh))
aY=min(aY,yy()+(be?.14:.39));
if(!be&&!bh&&aE.aw>=aB-aB/200&&Yb>60*n)aY=0.42;
if(au.aw>aB)rescue(YK);
if(au.aw>aB||yy()>=aY)return;
yj();if(bh){bs(yI(max(1.,Q+91000.*(n-1)),0.,0.,aY*.28));if(be){
for(int t=0;t<3&&!za&&yy()<aY*.30;++t){int YE=max(1,Q+au.aj.bj);bs(yI(YE,0.,0.,min(aY*.30,yy()+.29)));if(Q+au.aj.bj==YE)break;
}
}
}if(za)return;ag QP(zE);QP.aT(min(aY,yy()+.14),16);if(be&&bh)yr(min(aY,yy()+.65));int cH=0;for(int u=0;u<n;++u)cH+=Hi[u]-Lo[u];bool bC=!bh&&cH<75*n;S ya=al;
if(!bh&&aE.aw<aB-aB/200){for(int cN=0;cN<4&&yy()<aY*.13;++cN){S W=bundles(cN<2?al:zE,.02+cN*.019,cN%2);if(aZ(W).aw>aB)continue;ag cD(W);bs(W);
cD.aT(min(aY,yy()+.023),5);aI(zE,cD.J,cN%2,min(aY,yy()+.012));
}
}C Qd=au.df();int cK=0;for(int ca=0;yy()<aY;++ca){if(au.df()>Qd+1e-8){Qd=au.df();cK=0;}else++cK;if(cK>=5&&yy()>.94&&(n<=68||cH<=9*n))break;
bool cX=!be&&aE.aw>=aB-aB/200;if(bC&&!cX&&yy()<aY){int w=ca%3==0?18:ca%3==1?24:13;int zL=min(ca%3==0?1420:950,408000/n);S QQ=zE;S cD=zl(zE,w,zL,ca%2,1.,.92,
min(aY,yy()+1.12),false,ca%3==1?.50:.75);if(aZ(cD).aw<=aB){ag Qe(cD);Qe.aT(min(aY,yy()+.03),5);aI(QQ,Qe.J,ca%2,min(aY,yy()+.012));
}
}if(!bh&&yy()<aY){int w=cX?5:(ca%3==0?4:ca%3==1?7:9);zJ(zE,w,min(aY,yy()+(cX?.25:.12)));
}if(cX&&!bh&&yy()<aY){int ck=ca%3==0?14:ca%3==1?21:10;int dj=min(520,106000/n);zl(ca%3==0?al:zE,ck,dj,ca%2,
max(1.,yG*(ca%2?.90:1.04)),ca%3==0?.0:.35,
min(aY,yy()+.49),true);
}if(ca&&!bh){C aX=min(aY,yy()+.035);for(int k=0;k<3&&yy()<aX;++k)remix(zE,aX,cX?10:2);
}if(be&&bh&&ca)yr(min(aY,yy()+.15));S Xj=zE;S W=zE;if(ca%4==2&&(cX||bh||ca>4)){S bO=(!cX&&!bh)?
bundles(al,.1,yu(2)):cz(al,yu(2),.6+cu()*2.);zB v=aZ(bO);if(v.aw<=aB){bs(bO);W=move(bO);
}else if(cX)W=al;
}if(ca&&bh&&ca%3==1){S bO=yI(max(1,Q+au.aj.bj),be?0.:5.,.02*cu(),min(aY,yy()+.12));if(aZ(bO).aw<=aB){bs(bO);W=move(bO);
}
}ag X7(move(W));C Yc=clamp(.05+n*.0018,.15,1.0);if(!be&&!cX)Yc*=.62;if(cX)Yc*=.83;if(cX&&!bh)Yc*=.45;if(bC&&!cX)Yc*=.18;C reserve=bh?0.:.10;
anneal(X7,min(aY-reserve,yy()+Yc),ca);if(!bh&&yy()<aY){C aX=min(aY,yy()+.050);aI(zE,X7.J,ca&1,aX);aI(zE,ya,!(ca&1),aX);aI(zE,Xj,ca&1,aX);ya=X7.J;
}if(yy()>=aY-reserve-.001&&reserve>0){zJ(zE,4,aY);break;
}ag QR(zE);QR.aT(min(aY,yy()+.06),8);
}
}
}int main(int argc,char**argv){using namespace routing;if(argc>2)bA=std::atof(argv[2]);if(argc>3)cM=std::strtoull(argv[3],nullptr,10);if(!readProblem())return 0;
if(argc>4)warm_checkpoint_file=argv[4];
if(argc>5&&std::string(argv[5])!="-"){
 std::ifstream f(argv[5]);S w(n);bool ok=true;
 for(int&u:w){if(!(f>>u)||u<1||u>n){ok=false;break;}--u;}
 std::string extra;if(ok&&!(f>>extra)&&aZ(w).aw<=aB)bs(w);
}
search();if(!za&&!YW()&&au.aw<=aB)chase(bA-.016,be?.188:bh?.081:.089);if(zE.empty())zE=cY;
for(int i=0;i<n;i++)printf("%d%c",zE[i]+1,i+1==n?'\n':' ');
}
