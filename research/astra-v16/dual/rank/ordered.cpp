#include <bits/stdc++.h>
#if defined(__x86_64__)
#include <immintrin.h>
#endif

// Standalone multi-chain experimental solver. Reads one original instance from stdin.
// Build with g++ -O3 -std=c++17 AstraLattice.cpp -o lattice
// Command: ./lattice auto 4.03 5723951 2.35 < original.in
#ifndef FINAL_BUILD
#define FINAL_BUILD 1
#endif
// Section solver.cpp
// Section input.hpp
// Shared parser, original score and output validator from our V7 framework.
using namespace std;
namespace routing {
using I64 = long long;
using Seq = vector<int>;
constexpr int Max=501;
constexpr double rho=2.e-6;
constexpr I64 INF=1LL<<61;
using Clock=chrono::steady_clock;
inline auto start=Clock::now();
inline double sec(){return chrono::duration<double>(Clock::now()-start).count();}
inline double limit=4.12;
struct Link {
 int gain=0,risk=0;
 Link operator+(Link b)const{return {gain+b.gain,risk+b.risk};}
 Link operator-(Link b)const{return {gain-b.gain,risk-b.risk};}
};
struct Load {
 I64 tok=0,fee=0;
 Load operator+(Load b)const{return {tok+b.tok,fee+b.fee};}
 Load operator-(Load b)const{return {tok-b.tok,fee-b.fee};}
};
inline I64 flip(Load a,Load b){return b.tok*a.fee-a.tok*b.fee;}
inline int n,Q,Lo[Max],Hi[Max],edges;
inline I64 capB,fixedBill;
inline double invB;
inline Link arc[Max][Max];
inline Load job[Max];
inline Seq pre[Max],post[Max],topo;
inline bitset<Max> preds[Max],succs[Max];
inline bool flat=true,freeRun=true;

struct Sol {
 I64 bill=INF;
 Link arcs;
 double util()const{
    int x=Q+arcs.gain;
    if(bill==INF || (x==0 && n>1))return -1e100;
    return log(double(max(1,x)))-bill*invB-rho*arcs.risk;
 }
 bool beats(const Sol&b)const{
    if(bill>capB || b.bill>capB)return bill<b.bill;
    return util()>b.util()+1.e-13;
 }
};
inline Sol bestSol,cheap;
inline Seq ans,backup;
inline Sol eval(const Seq&p) {
 if(int(p.size())!=n)return {};
 bitset<Max> seen;
 Sol a{fixedBill,{}};
 I64 tokens=0;
 int prior=n;
 for(int i=0;i<n;i++) {
    int u=p[i];
    if(u<0||u>=n||seen.test(u)||i<Lo[u]||i>Hi[u]||(preds[u]&~seen).any())return {};
    a.bill+=tokens*job[u].fee;tokens+=job[u].tok;
    a.arcs=a.arcs+arc[prior][u];prior=u;seen.set(u);
 }
 return a;
}
inline void keep(const Seq&p){
 Sol a=eval(p);
 if(a.bill<cheap.bill){cheap=a;backup=p;}
 if(a.beats(bestSol)){bestSol=a;ans=p;}
}
inline bool valid(){return bestSol.bill<=capB && int(ans.size())==n;}
inline bool writeBest(){
 if(!valid())return false;
 auto check=eval(ans);
 if(check.bill!=bestSol.bill||check.arcs.gain!=bestSol.arcs.gain||check.arcs.risk!=bestSol.arcs.risk)return false;

 return true;
}
// Task data have nonnegative fixed point fields with at most 3 decimal places.
struct AstraTextReader {
 unsigned char buf[65536];
 size_t cursor=0,available=0;
 int get(){
    if(cursor==available){
        available=fread(buf,1,sizeof(buf),stdin);cursor=0;
        if(!available)return EOF;
    }
    return buf[cursor++];
 }
 static bool space(int c){return c==' ' || (c>=9&&c<=13);}
 static bool digit(int c){return c>='0'&&c<='9';}
 int first(){
    int c=get();while(space(c))c=get();
    return c;
 }
 // Require the original problem and EOF.
 bool finish(){return first()==EOF && !ferror(stdin);}
 // Parse a complete whitespace-delimited field. Check the bound BEFORE each
 // multiply, and narrow only after validating the exact (scaled) value.
 template<class T>
 bool number(T& out,I64 lo,I64 hi,bool scaled=false,bool orderId=false){
    int c=first();
    const I64 cap=scaled?hi/1000:hi;
    I64 value=0;
    int remaining=10;
    bool seen=false;
    while(digit(c)){
        if(orderId&&remaining--==0)return false;
        int d=c-'0';
        if(value>cap/10||(value==cap/10&&d>cap%10))return false;
        value=value*10+d;seen=true;c=get();
    }
    if(scaled){
        value*=1000;
        if(c=='.'){
            int factor=100;
            for(c=get();digit(c);c=get()){
                if(!factor)return false;
                value+=factor*(c-'0');factor/=10;seen=true;
            }
        }
    }
    if(!seen||(!space(c)&&c!=EOF)||value<lo||value>hi)return false;
    out=static_cast<T>(value);
    return true;
 }
 bool load(){
    I64 initial;
    if(!number(n,1,Max-1)||!number(initial,1,200000)||
       !number(capB,1,1000000000000000LL))return false;
    invB=1./capB;
    for(int u=0;u<n;u++){
        int quality;
        I64 outputPrice;
        if(!number(quality,0,100000,true)||!number(job[u].tok,0,50000)||
           !number(job[u].fee,1,10000)||!number(outputPrice,1,10000))return false;
        Q+=quality;
        fixedBill+=job[u].fee*initial+job[u].tok*outputPrice;
        flat&=flip(job[u],job[0])==0;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(!number(arc[i][j].gain,0,100000,true))return false;
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(!number(arc[i][j].risk,0,1000,true))return false;
    }
    if(!number(edges,0,5000))return false;
    freeRun=edges==0;
    for(int i=0;i<edges;++i){
       int x,y;
       if(!number(x,1,n)||!number(y,1,n)||x==y)return false;
       --x;--y;
       if(preds[y].test(x))return false;
       preds[y].set(x);
       pre[y].push_back(x);post[x].push_back(y);
    }
    int deg[Max];
    for(int u=0;u<n;u++){
       if(!number(Lo[u],1,n)||!number(Hi[u],Lo[u],n))return false;
       --Lo[u];--Hi[u];
       freeRun&=Lo[u]==0&&Hi[u]==n-1;
       deg[u]=pre[u].size();if(!deg[u])topo.push_back(u);
    }
    for(int i=0;i<n;i++){
       if(i>=int(topo.size()))return false;
       int u=topo[i];
       Lo[u]=max(Lo[u],int(preds[u].count()));
       for(int v:post[u]){
         preds[v]|=preds[u];preds[v].set(u);Lo[v]=max(Lo[v],Lo[u]+1);
         if(!--deg[v])topo.push_back(v);
       }
    }
    for(auto it=topo.rbegin();it!=topo.rend();++it){
       int u=*it;Hi[u]=min(Hi[u],n-1-int(succs[u].count()));
       if(Lo[u]>Hi[u])return false;
       for(int v:pre[u]){succs[v]|=succs[u];succs[v].set(u);Hi[v]=min(Hi[v],Hi[u]-1);}
    }
    return true;
 }
};
}

#if defined(__x86_64__) && defined(__GNUC__)
#endif
namespace routing {
namespace transport {
// Section domain.hpp
// All indices are zero-based.  The final task number n denotes a dummy.
constexpr int K=16, R=122, N=Max, D=N+K, CAP=22400;
constexpr float Bad=-1.e12f, Forbidden=1.e6f;
struct Options{
   int passes=5, iters=4, reverse=0, width=0, trace=0, rounds=5, lag=9, sample=26;
   float price=.73f, thermal=.48f, edgeT=.58f, proj=.50f, ent=.15f, fit=.54f;
   float alpha=.51f, beta=.22f, pair=.25f, gamma=.70f, center=.48f;
   float look=.56f, open=.16f, gate=1.f, first=.012f, delay=.013f;
   float contact=.13f,tether=.08f, chronology=.25f, protect=.075f;
   float floorT=.64f, weight=.0f, hist=.06f, ridge=.11f, curvature=.03f;
   float freeEnd=.26f, meet=.0f, expected=65000.f;
   float transport=.28f,range=.13f;
   int clusters=0;
   int tangent=5;float adapt=.5f,trigger=.05f;float torque=.042f;int sticky=52;float surge=5000.f;
   int refresh=2;float force=.046f,fall=.48f,capgap=3.2f;
   int retain=60,keep=0,spread=6,squares=1,diag=0,dual=1;
   float aperture=18.f, firstTime=.44f;
   float metric=.065f,amplitude=.20f,persistence=.945f;
   float assignment=0,symmetric=.50f,sink=.55f;
   int balance=6;
   int useArc=1, strength=0, vectorized=1;
};
struct Cut{
   uint8_t p[K]{};
   bool operator==(const Cut& r)const{return memcmp(p,r.p,K)==0;}
   unsigned hash()const{
      uint64_t a,b;memcpy(&a,p,8);memcpy(&b,p+8,8);
      uint64_t h=(a*0x9403bbedce74d479ULL)^(b*0x8ebc6af09c88c6e3ULL);
      return unsigned(((h^(h>>33))*0x9e3779b97f4a7c15ULL)>>32);
   }
};
struct Cover{
   int m=0,l[K]{},axis[N]{},at[K][R]{},idx[N]{};
   bool build(){
      int prev[N],next[N],mark[N]{};
      fill_n(prev,n,-1);fill_n(next,n,-1);
      auto augment=[&](auto&& self,int x,int t)->bool{
         if(mark[x]==t)return false;
         mark[x]=t;
         for(int y:post[x])if(prev[y]==-1){prev[y]=x;return true;}
         for(int y:post[x])if(self(self,prev[y],t)){prev[y]=x;return true;}
         return false;
      };
      for(int k=0;k<n;k++)augment(augment,topo[k],k+1);
      for(int x=0;x<n;x++)if(prev[x]>=0)next[prev[x]]=x;
      for(int h:topo)if(prev[h]<0){
         if(m==K)return false;
         for(int x=h;x>=0;x=next[x]){
            if(l[m]>=R-1)return false;
            axis[x]=m;idx[x]=l[m];at[m][l[m]++]=x;
         }
         at[m][l[m]]=n;++m;
      }
      return m>=2;
   }
   Cut flip(Cut q)const{
      for(int j=0;j<m;j++)q.p[j]=l[j]-q.p[j];
      return q;
   }
};
struct Oriented{
   const Cover *cover;
   int m,l[K]{},at[K][R]{},rank[N]{},axis[N]{},after[N]{},low[N]{},high[N]{};
   vector<int> need[N];
   bool reverse;
   I64 out[N]{},in[N]{},pending[N]{};
   void setup(const Cover &c,bool r){
      cover=&c;m=c.m;reverse=r;
      for(int x=0;x<n;x++){
         axis[x]=c.axis[x];
         low[x]=r?n-1-Hi[x]:Lo[x];
         high[x]=r?n-1-Lo[x]:Hi[x];
         out[x]=r?job[x].fee:job[x].tok;
         in[x]=r?job[x].tok:job[x].fee;
         for(int u:r?post[x]:pre[x])if(c.axis[u]!=c.axis[x])need[x].push_back(u);
      }
      for(int a=0;a<m;a++){
         l[a]=c.l[a];at[a][l[a]]=n;
         for(int j=l[a]-1;j>=0;j--){
            int x=at[a][j]=c.at[a][r?l[a]-1-j:j];
            rank[x]=j;after[x]=at[a][j+1];pending[x]=in[x]+pending[after[x]];
         }
      }
   }
   bool prior(int x,int y)const{return low[x]<high[y]&&!(reverse?succs[x]:preds[x])[y];}
   bool contact(int x,int y)const{return x!=y&&prior(x,y)&&low[y]<=high[x]+1
      &&(axis[x]!=axis[y]||after[x]==y);}
   bool allowed(const Cut& q,int x,int k)const{
      if(low[x]>k||high[x]<k)return false;
      for(int y:need[x])if(q.p[axis[y]]<=rank[y])return false;
      return true;
   }
   int id(int a,int i)const{return i<l[a]?at[a][i]:n+a;}
};
struct Schedule {
   float debit[N][N]{},base[N]{},gain[N][N]{},linear=0;
   struct Shift{float delta,add;};
   Shift step[N][N]{};
   float next[N][N]{};
   void compile(const Oriented& g){
      for(int x=0;x<n;x++){
         int z=g.after[x];
         for(int y=0;y<=n;y++){
            float d=debit[y][z]-debit[y][x];
            step[x][y]={d,debit[z][y]};
            next[x][y]=y==n||!g.contact(x,y)?Bad:gain[x][y]-d;
         }
      }
   }
   float charge(const Oriented& g,const Cut& q,int x)const{
      float z=base[x];
      for(int j=0;j<g.m;j++)z+=debit[x][g.at[j][q.p[j]]];
      return z;
   }
};
double points(const Sol& value){
   return value.bill>capB?0:100.*(Q+value.arcs.gain)/max(1,Q+100000*(n-1))
      *exp(-value.bill*invB-rho*value.arcs.risk);
}

// Section potential.hpp
// A projection maximizes the value of all future internal contacts only.
// No arc credit is granted for a contact from an old projected endpoint.
struct Potential:Oriented {
   struct Cell{float a,b,bare,val,ra,rb,pa,pb;};
   Cell grid[R][R];
   float raw[N][N]{},tau[N][N]{},bonus[N][N]{},taken[N][N]{},penalty[N][N]{};
   float left[N]{},right[N]{},supply[N]{},demand[N]{},mean[N][K]{},s2[N][K]{};
   float expectedRank[N]{};
   unsigned char physical[N][N]{};
   double d0=0,mu=0,strictRoot=0,fixed=0;
   Schedule cold;
   Options opt;
// Section transport.hpp
// Fractional transport prices for the counted third chains.  For arc x->y
// both tasks see the same count on every chain outside their own.  The
// indicator of the count bucket belongs simultaneously to two path factors
// and to the physical assignment.  Price disagreements are learned online.
static constexpr int G=8;
struct Bucket{
   float phi[G]{},mass[G]{},rhs[G]{};
   int small=0,large=0;
};
Bucket vertex[N][K];
float projected[N][N]{};
int group[K][R]{};
void domains(){
   for(int j=0;j<m;j++)for(int k=0;k<=l[j];k++)group[j][k]=min(G-1,G*k/(l[j]+1));
   for(int x=0;x<n;x++)for(int j=0;j<m;j++){
      int a=0,b=l[j];
      if(j!=axis[x])for(int k=0;k<l[j];k++){
         int y=at[j][k];
         if(!prior(x,y))a=max(a,k+1);
         if(!prior(y,x))b=min(b,k);
      }
      vertex[x][j].small=group[j][a];vertex[x][j].large=group[j][b];
   }
}
float half(int x,const Cut& q)const{
   float v=0;
   for(int j=0;j<m;j++)if(axis[x]!=j)v+=vertex[x][j].phi[group[j][q.p[j]]];
   return .5f*v;
}
template<bool Learn>
float transfer(int x,int y,float amount){
   int a=axis[x],b=axis[y];float total=0;
   for(int j=0;j<m;j++){
      if(j==a&&j==b)continue;
      auto& u=vertex[x][j];auto& v=vertex[y][j];
      int g=-1;
      if(j==a)g=group[j][rank[x]+1];
      else if(j==b)g=group[j][rank[y]];
      else{
         int lo=max(u.small,v.small),hi=min(u.large,v.large);
         if(lo>hi)return Forbidden;
         float best=Forbidden;
         for(int h=lo;h<=hi;h++){
            float z=u.phi[h]+v.phi[h];
            // Any minimizing group gives a legal subgradient.  Only ties
            // use the most likely count according to the preceding grids.
            if(z<best||(z==best&&(u.mass[h]+v.mass[h]>u.mass[g]+v.mass[g]))){
               best=z;g=h;
            }
         }
      }
      total+=u.phi[g]+v.phi[g];
      if constexpr(Learn){
         if(j!=a)u.rhs[g]+=.5f*amount;
         if(j!=b)v.rhs[g]+=.5f*amount;
      }
   }
   return .5f*total;
}
void clearMoments(){
   memset(projected,0,sizeof(projected));
   for(int x=0;x<n;x++)for(int j=0;j<m;j++){
      auto& u=vertex[x][j];fill_n(u.mass,G,0.f);fill_n(u.rhs,G,0.f);
   }
}
void adjust(int epoch){
   for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(projected[x][y]>.00002f)
      transfer<true>(x,y,projected[x][y]);
   float rate=opt.transport/sqrtf(1+.45f*epoch);
   for(int x=0;x<n;x++)for(int j=0;j<m;j++)if(j!=axis[x]){
      auto& u=vertex[x][j];
      float z[G],avg=0;
      float scale=1.f/max(.25f,.5f*(supply[x]+demand[x]));
      for(int h=0;h<G;h++){
         z[h]=scale*u.rhs[h]-u.mass[h];
         avg+=z[h]*u.mass[h];
      }
      for(int h=0;h<G;h++){
         float mid=.76f*z[h]+.12f*(z[max(0,h-1)]+z[min(G-1,h+1)]);
         float q=.82f*u.phi[h]+rate*(mid-avg);
         u.phi[h]=clamp(q,-opt.range,opt.range);
      }
   }
}

   void cost(int a,int b){
      I64 h[R]{};
      for(int i=l[a]-1;i>=0;i--){
         int x=at[a][i];
         for(int j=l[b]-1;j>=0;j--){
            int y=at[b][j];
            I64 u=prior(x,y)?h[j]+out[x]*pending[y]:INF;
            I64 v=prior(y,x)?h[j+1]+out[y]*pending[x]:INF;
            I64 z=h[j]=min(u,v);
            tau[x][y]=u>=INF?Forbidden:float((u-z)*mu);
            tau[y][x]=v>=INF?Forbidden:float((v-z)*mu);
         }
      }
      fixed+=mu*h[0];
   }
   void init(const Cover& c,bool r,Options settings){
      opt=settings;setup(c,r);
      d0=max(1.,Q+double(opt.expected)*(n-1));mu=1.e4*invB;
      fixed=mu*fixedBill;
      for(int x=0;x<n;x++){
         fixed+=mu*out[x]*pending[after[x]];
         for(int y=0;y<n;y++){
            Link e=reverse?arc[y][x]:arc[x][y];
            raw[x][y]=float(1.e4*e.gain/d0-.02*e.risk);
            physical[x][y]=contact(x,y)&&
              (reverse?(succs[y]&preds[x]):(succs[x]&preds[y])).none();
         }
      }
      for(int x=0;x<n;x++){
         float a[N],b[N];int t=clamp(int(.028*n),0,n-1);
         for(int y=0;y<n;y++)a[y]=raw[x][y],b[y]=raw[y][x];
         nth_element(a,a+t,a+n,greater<float>());nth_element(b,b+t,b+n,greater<float>());
         left[x]=.5f*a[t];right[x]=.5f*b[t];
      }
      for(int a=0;a<m;a++)for(int b=0;b<a;b++)cost(a,b);
      domains();
   }
   static float soft(float x,float y,float temp){
      if(temp<=0)return max(x,y);
      float gap=fabsf(x-y);
      return max(x,y)+(gap>12*temp?0:temp*log1pf(expf(-gap/temp)));
   }
   float inconsistency(int x,int y){
      int a=axis[x],b=axis[y];
      if(a==b||m<=2)return 0;
      float d=0;
      for(int c=0;c<m;c++)if(c!=a&&c!=b){
         float step=mean[x][c]-mean[y][c];
         d+=min(8.f,step*step/(1.f+s2[x][c]+s2[y][c]));
      }
      return d/(m-2);
   }
   void prepare(bool hard,bool match){
      if(match&&opt.chronology!=0)for(int x=0;x<n;x++)for(int y=0;y<n;y++){
         if(!physical[x][y]||raw[x][y]<left[x]+right[y]-4.f)continue;
         float d=inconsistency(x,y);
         penalty[x][y]=opt.chronology*min(5.f,d);
      }
      memset(mean,0,sizeof(mean));memset(s2,0,sizeof(s2));
      if(!hard)clearMoments();
      fill_n(supply,n,0.f);fill_n(demand,n,0.f);
      for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(physical[x][y]){
         float w=raw[x][y]-left[x]-right[y]-(hard?0:penalty[x][y]);
         // The correction cannot exceed m times the absolute price cap.
         // Outside that guard the exact positive part is zero.
         if(opt.transport!=0&&w>=-m*opt.range-(hard?0:3.5f))
            w-=transfer<false>(x,y,0);
         float s=axis[x]==axis[y]?1.f/(m-1):1.f;
         bonus[x][y]=s*soft(0,w,hard?0:opt.edgeT);
         if(!hard)taken[x][y]=s*(w<-12*opt.edgeT?0:w>12*opt.edgeT?1:1.f/(1+expf(-w/opt.edgeT)));
      }
   }
   template<bool Hard,bool Store>
   double project(int a,int b,Schedule* field){
      int na=l[a],nb=l[b];float temp=Hard?0:opt.thermal;
      auto relax=[&](const Cell& c,int x,int u,int v,float& p){
         if(u==n&&v==n){p=0;return 0.f;}
         float leftValue=c.a+bonus[x][u],rightValue=c.b+bonus[x][v];
         float value=soft(leftValue,rightValue,temp);
         if constexpr(!Hard)p=leftValue-value<-12*temp?0:expf((leftValue-value)/temp);
         return value;
      };
      for(int i=na;i>=0;i--)for(int j=nb;j>=0;j--){
         auto& h=grid[i][j];h={Bad,Bad,0,0,0,0,0,0};
         if(i==na&&j==nb)continue;
         int x=at[a][i],y=at[b][j];
         float px=Bad,py=Bad;
         if(i<na&&tau[x][y]<Forbidden*.5f){
            Cell& c=grid[i+1][j];
            h.a=relax(c,x,after[x],y,h.ra)-tau[x][y]+vertex[x][b].phi[group[b][j]]+(Hard?0:mail[x][id(b,j)]);px=c.bare-tau[x][y];
         }
         if(j<nb&&tau[y][x]<Forbidden*.5f){
            Cell& c=grid[i][j+1];
            h.b=relax(c,y,x,after[y],h.rb)-tau[y][x]+vertex[y][a].phi[group[a][i]]+(Hard?0:mail[y][id(a,i)]);py=c.bare-tau[y][x];
         }
         h.val=soft(h.a,h.b,temp);
         if constexpr(Store){
            if constexpr(!Hard){
               h.bare=soft(px,py,temp);
               h.val=opt.proj*(h.val-h.bare)+opt.ent*h.bare;
            }
         }
      }
      if constexpr(Store){
         auto record=[&](int x,int y,int i,int j,int ni,int nj,int ei,int ej,int fi,int fj){
             if(x==n)return;
             float bound=grid[ei][ej].val-grid[fi][fj].val;
             if(y==n){field->base[x]+=bound;return;}
             if(tau[x][y]>=Forbidden*.5f)return;
             field->debit[x][y]=tau[x][y]+grid[i][j].val-grid[ni][nj].val-bound;
         };
         for(int i=0;i<=na;i++)for(int j=0;j<=nb;j++){
            int x=at[a][i],y=at[b][j];
            record(x,y,i,j,i+1,j,i,nb,i+1,nb);
            record(y,x,i,j,i,j+1,na,j,na,j+1);
         }
      }
      if constexpr(!Hard){
         Cell& root=grid[0][0];
         float best=soft(root.a,root.b,temp);
         root.pa=expf((root.a-best)/temp);root.pb=max(0.f,1-root.pa);
         auto flux=[&](Cell& c,float p,float z,int x,int y,int w,int axisB,int j){
            countLaw[x][id(axisB,j)]=z;
            if(z<1.e-9f)return;
            mean[x][axisB]+=j*z;s2[x][axisB]+=j*j*z;
            float m1=p*z,m2=z-m1;c.pa+=m1;c.pb+=m2;
            float u=m1*taken[x][y],v=m2*taken[x][w];
            if(opt.transport!=0){
               projected[x][y]+=u;projected[x][w]+=v;
               vertex[x][axisB].mass[group[axisB][j]]+=z;
            }
            supply[x]+=u+v;demand[y]+=u;demand[w]+=v;
         };
         for(int i=0;i<=na;i++)for(int j=0;j<=nb;j++){
            auto& h=grid[i][j];int x=at[a][i],y=at[b][j];
            if(i<na)flux(grid[i+1][j],h.ra,h.pa,x,after[x],y,b,j);
            if(j<nb)flux(grid[i][j+1],h.rb,h.pb,y,x,after[y],a,i);
         }
      }
      return grid[0][0].val;
   }
   // Exact polynomial convolution of count laws and its reverse derivative.
   // Coordinates y=id(b,j) enumerate all real and exhausted chain heads.
   float countLaw[N][D]{},mail[N][D]{};
   struct Rank{
      alignas(64) double prefix[K+1][N],slot[N][N],gate[N][N],tmp[N],adj[N],scale[N];
      int len[K+1],chain[K],k;
      int version=2;
      double comb[N][N]{},p0[N][D]{},law[N][D]{};
      Rank(){
         comb[0][0]=1;
         for(int i=1;i<=n;++i){
            comb[i][0]=1;
            for(int j=1;j<=i;++j)comb[i][j]=comb[i-1][j-1]+comb[i-1][j];
         }
      }
      double neutral(const Potential& d,int x,int t)const{
         int m=d.l[d.axis[x]],r=d.rank[x];
         if(t<r||n-1-t<m-1-r)return 0;
         return comb[t][r]*comb[n-1-t][m-1-r]/comb[n][m];
      }
      double factor(const Potential& d,int x,int b,int j)const{
         return comb[d.l[d.axis[x]]+d.l[b]-1][d.rank[x]+j];
      }
      void source(const Potential& d,int x){
         k=0;len[0]=1;prefix[0][0]=1;
         for(int a=0;a<d.m;++a)if(a!=d.axis[x]){
            chain[k]=a;
            int r=d.l[a],w=len[k],width=w+r;
            auto out=prefix[k+1],prev=prefix[k];fill_n(out,width,0);
            for(int j=0;j<=r;++j){
               double u=law[x][d.id(a,j)];
               if(!u)continue;
               for(int h=0;h<w;++h)out[h+j]+=u*prev[h];
            }
            len[++k]=width;
         }
      }
      void send(Potential& d,int x,bool fix){
         auto cc=law[x];
         for(int h=0;h<len[k];++h)adj[h]=gate[x][h+d.rank[x]]/comb[n-1][h+d.rank[x]]/neutral(d,x,h+d.rank[x]);
         for(int r=k-1;r>=0;--r){
             const int b=chain[r],w=len[r];
             double *f=prefix[r];
             fill_n(tmp,w,0);
             double sum=0,val[R];
             for(int j=0;j<=d.l[b];++j){
                int id=d.id(b,j);double p=cc[id],z=0;
                {
                   #pragma GCC ivdep
                   for(int h=0;h<w;++h){
                      z+=f[h]*adj[h+j];
                      tmp[h]+=p*adj[h+j];
                   }
                }
                val[j]=z*factor(d,x,b,j);sum+=p0[x][id]*val[j];
             }
             copy_n(tmp,w,adj);
             if(!fix||sum<1.e-290)continue;
             for(int j=0;j<=d.l[b];++j){
                int id=d.id(b,j);
                double logmsg=log(clamp(val[j]/sum,.02,15.));
                d.mail[x][id]=.5f*(d.mail[x][id]+d.opt.thermal*logmsg);
             }
         }
      }
      void solve(Potential& d,int epoch){
         if(epoch==0)fill_n(scale,n,1.);
         for(int x=0;x<n;++x){
            for(int b=0;b<d.m;++b)if(b!=d.axis[x]){
               double z=0;
               for(int j=0;j<=d.l[b];++j){
                  int id=d.id(b,j);
                  double &p=p0[x][id];p=d.countLaw[x][id];
                  p*=exp(-d.mail[x][id]/d.opt.thermal);z+=p;
               }
               for(int j=0;j<=d.l[b];++j){
                  auto&p=p0[x][d.id(b,j)];
                  p=z>0?p/z:1./(d.l[b]+1);
                  law[x][d.id(b,j)]=p*factor(d,x,b,j);
               }
               double norm=0;
               for(int j=0;j<=d.l[b];++j)norm+=law[x][d.id(b,j)];
               for(int j=0;j<=d.l[b];++j)law[x][d.id(b,j)]/=norm;
            }
            source(d,x);
            fill_n(slot[x],n,0);
            double norm=0;
            for(int t=0;t<len[k];++t){
               double q=prefix[k][t]/comb[n-1][t+d.rank[x]];
               slot[x][t+d.rank[x]]=q;norm+=q;
            }
            double zmax=0;
            for(int t=0;t<n;++t){
                double z=neutral(d,x,t);
                if(z>0)slot[x][t]/=norm*z;
                else slot[x][t]=0;
                zmax=max(zmax,slot[x][t]);
            }
            if(zmax>0)for(int t=0;t<n;++t)slot[x][t]/=zmax;
            for(int t=d.low[x];t<=d.high[x];++t)slot[x][t]=max(slot[x][t],1.e-40);
         }
         double col[N];
         for(int sweep=0;sweep<5;++sweep){
            fill_n(col,n,0);
            if(version==2){
               // Condition each ordered chain jointly on strictly increasing
               // positions. Prefix and suffix contexts both omit task x itself.
               for(int b=0;b<d.m;++b){
                  fill_n(adj,n,1);
                  for(int j=0;j<d.l[b];++j){
                     int x=d.at[b][j];double z=0;
                     for(int t=0;t<n;++t){
                        double g=t>=d.low[x]&&t<=d.high[x]?adj[t]*scale[t]:0;
                        gate[x][t]=g;tmp[t]=z;z+=g*slot[x][t];
                     }
                     for(int t=0;t<n;++t)adj[t]=tmp[t]/max(z,1.e-60);
                  }
                  fill_n(adj,n,1);
                  for(int j=d.l[b]-1;j>=0;--j){
                     int x=d.at[b][j];double z=0;
                     for(int t=n-1;t>=0;--t){
                        gate[x][t]*=adj[t];
                        double g=t>=d.low[x]&&t<=d.high[x]?adj[t]*scale[t]:0;
                        tmp[t]=z;z+=g*slot[x][t];
                     }
                     for(int t=0;t<n;++t)adj[t]=tmp[t]/max(z,1.e-60);
                  }
               }
            }
            for(int x=0;x<n;++x){
               double row=0;
               if(version!=2){
                  fill_n(gate[x],n,0);
                  for(int t=d.low[x];t<=d.high[x];++t)gate[x][t]=scale[t];
               }
               for(int t=d.low[x];t<=d.high[x];++t)row+=gate[x][t]*slot[x][t];
               double w=1/max(row,1.e-60);
               for(int t=d.low[x];t<=d.high[x];++t)col[t]+=w*gate[x][t]*slot[x][t];
            }
            if(sweep<4)for(int t=0;t<n;++t){
               double z=version==2?.22f:.75f;
               scale[t]=clamp(scale[t]*exp(-z*log(clamp(col[t],.1,10.))),1.e-4,1.e4);
            }
         }
         for(int x=0;x<n;++x){source(d,x);send(d,x,true);}
#ifdef LIMITWORK
         double dev=0;for(int j=0;j<n;++j)dev+=abs(col[j]-1);
         cerr<<"epoch="<<epoch<<" defect="<<dev/n<<"\n";
#endif
      }
   };
   void finishStats(){
      for(int x=0;x<n;x++){
         expectedRank[x]=rank[x];
         for(int c=0;c<m;c++)if(c!=axis[x]){
            s2[x][c]=max(0.f,s2[x][c]-mean[x][c]*mean[x][c]);
            expectedRank[x]+=mean[x][c];
         }
      }
   }
   void endpoint(Schedule& f,float fraction){
      for(int x=0;x<=n;x++)for(int y=0;y<=n;y++)
         f.gain[x][y]=raw[x][y]-fraction*(left[x]+right[y]);
   }
   // Future pair grids value only internal contacts.  The physical arc
   // leaving the current cut must be charged separately, even when the
   // previous move was already conditioned on.
   double bridge(const Cut& q,int t,int k,float terminal)const{
      if(k==n)return -left[t];
      double best=Bad;
      for(int a=0;a<m;a++){
         int y=at[a][q.p[a]];
         if(y<n&&allowed(q,y,k))
            best=max(best,double(raw[t][y])-left[t]-right[y]-half(y,q));
      }
      return best+terminal;
   }
   double exact(Schedule* f){
      prepare(true,false);
      double u=-fixed;
      for(int a=0;a<m;a++)for(int b=0;b<a;b++)
         u+=f?project<true,true>(a,b,f):project<true,false>(a,b,nullptr);
      for(int x=0;x<n;x++)u+=left[x]+right[x];
      if(f)endpoint(*f,1);
      return strictRoot=u;
   }
   bool build(double until){
      auto kernel=make_unique<Rank>();
#ifdef DEVELOPMENT
      if(getenv("RANKMODEL"))kernel->version=atoi(getenv("RANKMODEL"));
#endif
      for(int t=0;t<=opt.iters;t++){
         if(sec()>=until-.024)return false;
         prepare(false,t>=1);
         for(int a=0;a<m;a++)for(int b=0;b<a;b++){
            if(t==opt.iters)project<false,true>(a,b,&cold);
            else project<false,false>(a,b,nullptr);
         }
         finishStats();
         if(t!=opt.iters)kernel->solve(*this,t);
         if(t!=opt.iters&&opt.transport!=0)adjust(t);
         if(t!=opt.iters)for(int x=0;x<n;x++){
            left[x]+=opt.fit*logf(max(.04f,supply[x]));
            right[x]+=opt.fit*logf(max(.04f,demand[x]));
         }
      }
      endpoint(cold,opt.price);
      if(opt.weight!=0||opt.trace){
         auto f=make_unique<Schedule>();
         double u=exact(f.get());
         for(int x=0;x<n;x++){
            cold.base[x]+=opt.weight*(f->base[x]-cold.base[x]);
            for(int y=0;y<n;y++)cold.debit[x][y]+=opt.weight*(f->debit[x][y]-cold.debit[x][y]);
         }
         if(opt.trace){
            float start=Bad,last=Bad;Cut empty;
            for(int x=0;x<n;x++){
               if(rank[x]==0&&allowed(empty,x,0))start=max(start,f->gain[n][x]-half(x,empty));
               if(after[x]==n&&high[x]==n-1)last=max(last,f->gain[x][n]-half(x,cover->flip(empty)));
            }
            float force=Bad;
            for(int a=0;a<m;a++){
               int x=at[a][0];if(!allowed(empty,x,0))continue;
               Cut q=empty;++q.p[a];
               force=max(force,float(f->gain[n][x]-f->charge(*this,empty,x)+bridge(q,x,1,last)));
            }
            double ub=100*d0/(Q+100000.*(n-1))*exp(Q/d0-1+(u+min(start+last,force))*1.e-4);
            fprintf(stderr,"hard_diagnostic reverse=%d ub=%.9f charge=%.3f\n",int(reverse),ub,u);
         }
      }
      for(int x=0;x<n;x++)cold.base[x]+=opt.open*logf(float(l[axis[x]]-rank[x]));
      return true;
   }
};

// Section account.hpp
// Diagnostic for a completed schedule. This code is not consulted during
// construction and does not supply a permutation to any search routine.
struct Statement{
   double root=0,truth=0,gridLoss=0,ghost=0,degree=0,transport=0,ends=0,nonlinear=0;
   double excess()const{return gridLoss+ghost+degree+transport+ends;}
   double error()const{return root-truth-excess();}
   void inspect(Potential& p,const Seq& order){
      auto s=eval(order);if(s.bill>capB)return;
      double start=Bad,finish=Bad,credit=0,expected=0;
      Cut q,full=p.cover->flip(q);
      double core=p.exact(nullptr),projected=core+p.fixed;
      for(int x=0;x<n;x++){
         projected-=p.left[x]+p.right[x];
         if(!p.rank[x]&&p.allowed(q,x,0))start=max(start,-double(p.right[x])-p.half(x,q));
         if(p.after[x]==n&&p.high[x]==n-1)finish=max(finish,-double(p.left[x])-p.half(x,full));
      }
      root=core+start+finish;
      truth=1.e4*s.arcs.gain/p.d0-.02*s.arcs.risk-s.bill*p.mu;
      double ratio=(Q+s.arcs.gain)/p.d0;
      nonlinear=ratio>0?1.e4*(ratio-1-log(ratio)):INFINITY;
      int prior=n,recent[K][K];
      for(auto& row:recent)fill_n(row,K,n);
      for(int k=0;k<n;k++){
         int x=order[p.reverse?n-1-k:k],a=p.axis[x];
         if(prior<n){
            double market=p.transfer<false>(prior,x,0);
            double actual=p.half(prior,q)+p.half(x,q);
            double w=p.raw[prior][x]-p.left[prior]-p.right[x]-market;
            degree+=max(0.,-w);
            transport+=actual-market;
            ghost-=max(0.,w);
         }else ends+=start+p.right[x]+p.half(x,q);
         for(int b=0;b<p.m;b++)if(b!=a){
            int y=p.at[b][q.p[b]],last=recent[a][b];
            double z=p.bonus[last][x];
            credit+=z;
            expected+=z+p.vertex[x][b].phi[p.group[b][q.p[b]]]-p.tau[x][y];
            recent[a][b]=recent[b][a]=x;
         }
         ++q.p[a];prior=x;
      }
      ends+=finish+p.left[prior]+p.half(prior,q);
      ghost+=credit;gridLoss=projected-expected;
   }
   void show(const Potential& p)const{
      double value=100*p.d0/(Q+100000.*(n-1))*exp(Q/p.d0-1+root*1.e-4);
      fprintf(stderr,"audit bound=%.10f grid=%.5f phantom=%.5f degree=%.5f third=%.5f ends=%.5f tangent=%.5f error=%.7g\n",
         value,gridLoss,ghost,degree,transport,ends,nonlinear,error());
   }
};

// Section assignment.hpp
// A second bound in the same gauge. Transfer half of a symmetric
// nonnegative grid regret to each incident physical arc.  The two ends of
// an arc must agree on the progress of every third chain.
struct Assignment {
   float regret[N][D]{},market[N][N]{},u[N]{},v[N]{};
   struct Allowed{int lo,hi;};
   Allowed interval[N][K];
   double bound=0;
   void energy(const Potential& d,int a,int b,float share){
      float cost[R][R];
      int la=d.l[a],lb=d.l[b];
      for(int i=0;i<=la;i++)for(int j=0;j<=lb;j++){
         float z=!i&&!j?0:Forbidden;
         if(i)z=min(z,cost[i-1][j]+d.tau[d.at[a][i-1]][d.at[b][j]]);
         if(j)z=min(z,cost[i][j-1]+d.tau[d.at[b][j-1]][d.at[a][i]]);
         cost[i][j]=z;
      }
      for(int i=0;i<=la;i++)for(int j=0;j<=lb;j++){
         int x=d.at[a][i],y=d.at[b][j];
         if(cost[i][j]>=Forbidden*.5f)continue;
         if(i<la)regret[x][d.id(b,j)]=max(0.f,d.tau[x][y]+share*(cost[i][j]-cost[i+1][j]));
         if(j<lb)regret[y][d.id(a,i)]=max(0.f,d.tau[y][x]+share*(cost[i][j]-cost[i][j+1]));
      }
   }
   float bridge(const Potential& d,int x,int y)const{
      float cost=0;
      for(int j=0;j<d.m;j++){
         int a=d.axis[x],b=d.axis[y];
         if(j==a)cost+=regret[y][d.id(a,d.rank[x]+1)];
         else if(j==b)cost+=regret[x][d.id(b,d.rank[y])];
         else{
            int lower=max(interval[x][j].lo,interval[y][j].lo);
            int upper=min(interval[x][j].hi,interval[y][j].hi);
            float best=Forbidden;
            for(int t=lower;t<=upper;t++){
               int z=d.id(j,t);
               best=min(best,regret[x][z]+regret[y][z]);
            }
            cost+=best;
         }
      }
      return .5f*cost;
   }
   void prices(const Potential& d,const Options& o){
      for(int a=0;a<d.m;a++)for(int b=0;b<a;b++)energy(d,a,b,o.symmetric);
      for(int x=0;x<n;x++)for(int b=0;b<d.m;b++){
         auto& p=interval[x][b];p={0,d.l[b]};
         if(b==d.axis[x])continue;
         for(int j=0;j<d.l[b];j++){
            int z=d.at[b][j];
            if(!d.prior(x,z))p.lo=max(p.lo,j+1);
            if(!d.prior(z,x))p.hi=min(p.hi,j);
         }
      }
      for(int x=0;x<=n;x++)fill_n(market[x],n+1,Bad);
      for(int x=0;x<n;x++){
         for(int y=0;y<n;y++)if(d.physical[x][y]){
            float raw=d.raw[x][y];
            float tax=raw>d.left[x]+d.right[y]-5.f?bridge(d,x,y):0;
            market[x][y]=raw-tax;
         }
         if(!d.rank[x]&&d.low[x]==0){
            float tax=0;for(int j=0;j<d.m;j++)tax+=regret[x][d.id(j,0)];
            market[n][x]=-.5f*tax;
         }
         if(d.after[x]==n&&d.high[x]==n-1){
            float tax=0;for(int j=0;j<d.m;j++)tax+=regret[x][d.id(j,d.l[j])];
            market[x][n]=-.5f*tax;
         }
         v[x]=d.right[x];
      }
      for(int t=0;t<o.balance;t++){
         float temp=max(.10f,o.sink*(1.f-.55f*t/max(1,o.balance)));
         for(int i=0;i<=n;i++){
            float best=Bad,z=0;
            for(int j=0;j<=n;j++)best=max(best,market[i][j]-v[j]);
            for(int j=0;j<=n;j++){
               float h=market[i][j]-v[j]-best;
               if(h>-12*temp)z+=expf(h/temp);
            }
            u[i]=best+temp*logf(max(1.f,z));
         }
         float best[N],z[N]{};
         fill_n(best,n+1,Bad);
         for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)best[j]=max(best[j],market[i][j]-u[i]);
         for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
            float h=market[i][j]-u[i]-best[j];
            if(h>-12*temp)z[j]+=expf(h/temp);
         }
         for(int j=0;j<=n;j++)v[j]=best[j]+temp*logf(max(1.f,z[j]));
      }
      bound=-d.fixed;
      for(int i=0;i<=n;i++){
         u[i]=Bad;
         for(int j=0;j<=n;j++)u[i]=max(u[i],market[i][j]-v[j]);
         bound+=u[i]+v[i];
      }
      if(o.trace){
         double ub=100*d.d0/(Q+100000.*(n-1))*exp(Q/d.d0-1+bound*1.e-4);
         fprintf(stderr,"assignment reverse=%d ub=%.9f\n",int(d.reverse),ub);
      }
   }
   void install(Potential& d,const Options& o){
      prices(d,o);
      auto& f=d.cold;
      for(int x=0;x<n;x++){
         float boundary=0;
         for(int b=0;b<d.m;b++)if(b!=d.axis[x]){
            float h=regret[x][d.id(b,d.l[b])];boundary+=h;
            for(int j=0;j<d.l[b];j++){
               int y=d.at[b][j];
               if(d.tau[x][y]>=Forbidden*.5f)continue;
               f.debit[x][y]+=o.assignment*(regret[x][y]-h-f.debit[x][y]);
            }
         }
         f.base[x]+=o.assignment*(boundary+o.open*logf(float(d.l[d.axis[x]]-d.rank[x]))-f.base[x]);
      }
      for(int x=0;x<=n;x++)for(int y=0;y<=n;y++){
         float z=d.raw[x][y]-o.price*(u[x]+v[y]);
         f.gain[x][y]+=o.assignment*(z-f.gain[x][y]);
      }
   }
};

// Section memory.hpp
struct Sample{Cut q;int id;float mass;};
struct Forest {
   struct Node{Cut q;int id,task,parent;float mass;};
   vector<Sample> seed[N];
   vector<Node> node;
   int start[N+1]{},stop[N+1]{},direction=0;
   void harvest(const Potential& d,const vector<unsigned>& trace,const int offset[N],int depth){
      direction=d.reverse;
      int stamp[2*CAP]{},index[2*CAP];
      constexpr int cap=336;
      node.reserve(min(cap*depth,38000));
      for(int k=min(depth,n-1);k>0;--k){
         start[k]=int(node.size());
         auto collect=[&](Cut q,int id,float mass)->int{
            if(stamp[id]==k){
               auto& p=node[index[id]];
               p.mass=min(80.f,p.mass+mass);
               return index[id];
            }
            if(int(node.size())>=start[k]+cap)return -1;
            stamp[id]=k;index[id]=int(node.size());
            int x=trace[offset[k]+id]&511;
            node.push_back({q,id,x,-1,mass});
            return index[id];
         };
         for(auto& p:seed[k])collect(p.q,p.id,p.mass);
         for(int h=start[k+1];h<stop[k+1];h++){
            int id=trace[offset[k+1]+node[h].id]>>9;
            Cut z=node[h].q;--z.p[d.axis[node[h].task]];
            int parent=collect(z,id,.98f*node[h].mass);
            node[h].parent=parent;
         }
         stop[k]=int(node.size());
      }
   }
};
// A fitted history value function on single tasks and two-chain cuts.
// Reversed partial trajectory samples provide the targets.  No terminal
// permutation and no coordinates from an outside algorithm are used.
struct Calibration{
   struct Row{
      Cut q;
      int t,x;
      float reward,wt,err,gradient;
   };
   struct Unit{
      float value=0,grad=0,count=0;
      void update(float rate,float shrink){
         if(count>.0001f)value=(1-shrink)*value+rate*grad/(count+.08f);
         grad=0;
      }
   };
   vector<Row> samples;
   Unit item[N],last[N],surface[D][D];
   float reliability[N]{},visit[N]{},edge[N][N]{},activity[N]{};
   float empiricalRank[N]{},rankSq[N]{};
   float incoming[N]{},outgoing[N]{};
   void fit(Potential& d,Schedule& f,const Forest& h,const Options& opt){
      int count=int(h.node.size());
      samples.resize(count);
      for(int k=1;k<n;k++)for(int i=h.start[k];i<h.stop[k];i++){
         const auto& p=h.node[i];
         float w=sqrtf(p.mass);
         int t=p.task;
         empiricalRank[t]+=w*(n-k);rankSq[t]+=w*(n-k)*(n-k);visit[t]+=w;
         if(p.parent<0)continue;
         const auto& parent=h.node[p.parent];
         int x=parent.task,a=d.axis[x];
         Cut q=d.cover->flip(parent.q);
         float r=f.gain[t][x]-f.charge(d,q,x);
         samples[i]={q,t,x,r,w,0,0};
         edge[t][x]+=w;incoming[x]+=w;outgoing[t]+=w;
         item[x].count+=w;item[x].value+=w*r;
         last[x].count+=w;last[t].count+=w;
         for(int b=0;b<d.m;b++)if(b!=a){
            int y=d.id(b,q.p[b]),z=d.id(a,q.p[a]+1);
            surface[min(x,y)][max(x,y)].count+=w;
            surface[min(z,y)][max(z,y)].count+=w;
         }
      }
      for(int x=0;x<n;x++){
         item[x].value=opt.center*item[x].value/(item[x].count+1.f);
         if(visit[x]>0){
            empiricalRank[x]/=visit[x];rankSq[x]=max(0.f,rankSq[x]/visit[x]-empiricalRank[x]*empiricalRank[x]);
         }else empiricalRank[x]=d.expectedRank[x];
      }
      // Eligibility traces on a branching forest. The reverse pass returns
      // derivatives of the squared multi-step residual to every shared edge.
      auto cell=[&](int x,int y)->Unit&{return surface[min(x,y)][max(x,y)];};
      vector<float> norm(count),desc(count);
      float gamma=opt.gamma;
      for(int i=count-1;i>=0;i--)if(samples[i].wt){
         int p=h.node[i].parent;
         norm[i]=1+gamma*norm[p];
         desc[i]=samples[i].wt;
      }
      for(int i=0;i<count;i++)if(samples[i].wt)desc[h.node[i].parent]+=gamma*desc[i];
      for(int iter=0;iter<opt.rounds;iter++){
         for(int i=count-1;i>=0;i--){
            auto& r=samples[i];if(!r.wt)continue;
            int x=r.x,a=d.axis[x],z=d.id(a,r.q.p[a]+1);
            float value=item[x].value+last[r.t].value-last[x].value;
            for(int b=0;b<d.m;b++)if(b!=a){
               int y=d.id(b,r.q.p[b]);
               value+=cell(x,y).value-cell(z,y).value;
            }
            int p=h.node[i].parent;
            r.err=r.reward-value+gamma*samples[p].err;
            r.gradient=r.wt*r.err/norm[i];
         }
         for(int i=0;i<count;i++){
            auto& r=samples[i];if(!r.wt)continue;
            int x=r.x,a=d.axis[x],z=d.id(a,r.q.p[a]+1);
            samples[h.node[i].parent].gradient+=gamma*r.gradient;
            float g=r.wt*r.gradient/max(.01f,desc[i]);
            item[x].grad+=g;last[r.t].grad+=g;last[x].grad-=g;
            for(int b=0;b<d.m;b++)if(b!=a){
               int y=d.id(b,r.q.p[b]);
               cell(x,y).grad+=g;cell(z,y).grad-=g;
            }
         }
         for(int x=0;x<n;x++){
            item[x].update(opt.alpha,opt.ridge);last[x].update(opt.beta,opt.ridge);
         }
         for(int u=0;u<n+d.m;u++)for(int v=u+1;v<n+d.m;v++)
            surface[u][v].update(opt.pair/max(2,d.m-1),opt.ridge);
      }
      for(int x=0;x<n;x++){
         int a=d.axis[x],z=d.id(a,d.rank[x]+1);
         f.base[x]+=item[x].value+opt.delay*empiricalRank[x];
         for(int b=0;b<d.m;b++)if(b!=a){
            int v=d.id(b,d.l[b]);
            float boundary=cell(x,v).value-cell(z,v).value;
            f.base[x]+=boundary;
            for(int k=0;k<d.l[b];k++){
               int y=d.at[b][k];
               f.debit[x][y]+=cell(x,y).value-cell(z,y).value-boundary;
            }
         }
      }
      f.linear=opt.delay;
      for(int x=0;x<=n;x++)for(int y=0;y<=n;y++)f.gain[x][y]+=last[y].value-last[x].value;
      // A physical contact is split by the cut iff exactly one endpoint
      // has been visited.  Its first difference is again a two-axis term.
      for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(edge[x][y]){
         float w=opt.contact*edge[x][y]/(1.f+sqrtf(outgoing[x]*incoming[y]));
         float z=clamp(1.f+d.raw[x][y]-d.left[x]-d.right[y],.10f,3.f);
         edge[x][y]=w*z;
      }
      for(int x=0;x<n;x++){
         for(int b=0;b<d.m;b++){
            float total=0;
            for(int j=d.l[b]-1;j>=0;j--){
               int y=d.at[b][j];float w=edge[x][y]+edge[y][x];
               if(b==d.axis[x])f.base[x]+=d.rank[x]<j?w:-w;
               else{total+=w;f.debit[x][y]+=2*total;}
            }
            f.base[x]-=total;
         }
      }
   }
};

// Section scan.hpp
// A factorized empirical feasibility field over depth and progress.
// It changes admission priority only, never the global objective.
struct Support {
// Section replies.hpp
// Reverse partial paths give discounted continuation residuals.  A small
// collection of separated supports supplies a max-of-cones interpolation.
static int distance(const Cut& a,const Cut& b){
#if defined(__x86_64__)
   __m128i p=_mm_loadu_si128((const __m128i*)a.p),q=_mm_loadu_si128((const __m128i*)b.p);
   auto d=_mm_sad_epu8(p,q);
   return _mm_cvtsi128_si32(d)+_mm_cvtsi128_si32(_mm_srli_si128(d,8));
#else
   int z=0;for(int i=0;i<K;i++)z+=abs(int(a.p[i])-int(b.p[i]));return z;
#endif
}
struct Match {
   const Cut *best=nullptr,*other=nullptr;
   float value=Bad,next=Bad;
   float move(const Cut& q,int a,float k)const{
      float result=value+(q.p[a]<best->p[a]?k:-k);
      if(other&&next+k>result)result=max(result,next+(q.p[a]<other->p[a]?k:-k));
      return result;
   }
};
struct Set {
   Cut point[24];
   float utility[24];
   int count=0;
   Match find(const Cut& q,float rate)const{
      Match m;
      for(int i=0;i<count;i++){
         float z=utility[i]-rate*distance(q,point[i]);
         if(z>m.value)m.next=m.value,m.other=m.best,m.value=z,m.best=point+i;
         else if(z>m.next)m.next=z,m.other=point+i;
      }
      return m;
   }
};
Set cluster[N];
void learn(const Potential& d,const Schedule& f,const Forest& h,const Options& opt){
   vector<float> score(h.node.size());
   int m=clamp(opt.clusters,0,24);
   for(int u=1;u<n;u++){
      int k=n-u,beg=h.start[u],end=h.stop[u];
      if(beg==end)continue;
      struct Point{Cut q;float value;int closest;};
      vector<Point> candidates;
      float mean=0,square=0;
      for(int i=beg;i<end;i++){
         const auto& p=h.node[i];
         if(p.parent<0&&u!=1)continue;
         int x=p.task;
         if(p.parent<0)score[i]=f.gain[x][n];
         else{
            const auto& back=h.node[p.parent];
            Cut q=d.cover->flip(back.q);
            float w=f.gain[x][back.task]-f.charge(d,q,back.task)+f.linear*(k+1);
            score[i]=w+opt.persistence*score[p.parent];
         }
         float v=score[i];mean+=v;square+=v*v;
         candidates.push_back({d.cover->flip(p.q),v,0});
      }
      if(candidates.empty())continue;
      mean/=candidates.size();
      float sigma=sqrtf(.5f+max(0.f,square/candidates.size()-mean*mean));
      for(auto& p:candidates)p.value=opt.amplitude*clamp((p.value-mean)/sigma,-2.5f,2.5f);
      auto& receiver=cluster[k];
      for(int j=0;j<m;j++){
         int y=-1;float hi=Bad;
         for(int i=0;i<int(candidates.size());i++){
            auto& p=candidates[i];if(j&&p.closest==0)continue;
            float key=p.value+.65f*opt.metric*min(24,p.closest);
            if(key>hi)y=i,hi=key;
         }
         if(y<0)break;
         auto& best=candidates[y];
         receiver.point[j]=best.q;
         receiver.utility[j]=best.value;
         ++receiver.count;
         for(auto& p:candidates){
            int r=distance(p.q,best.q);
            p.closest=j?min(r,p.closest):r;
         }
      }
   }
}

   struct Slice{float value[N]{},move[N]{},offset=0;};
   Slice layer[N];
   struct Sticky {
      struct Slot{Cut q;uint16_t next;};
      vector<Slot> items;
      int t[512]{};
      void put(Cut q){
         int i=q.hash()&511;
         while(t[i])i=(i+1)&511;
         items.push_back({q,0});
         t[i]=int(items.size());
      }
      int locate(const Cut&q)const{
         int i=q.hash()&511;
         while(t[i]){
            if(items[t[i]-1].q==q)return t[i]-1;
            i=(i+1)&511;
         }return -1;
      }
   };
   Sticky network[N];
   void interlock(const Potential&d){
      network[0].put({});network[n].put(d.cover->flip({}));
      for(int k=0;k<n;k++)for(auto& token:network[k].items){
         auto q=token.q;
         for(int a=0;a<d.m;a++)if(q.p[a]<d.l[a]){
            ++q.p[a];if(network[k+1].locate(q)>=0)token.next|=uint16_t(1<<a);
            --q.p[a];
         }
      }
   }
   void fill(const Potential& d,const Forest& h,const Options& opt){
      for(int k=1;k<n;k++){
         int u=n-k;auto& s=layer[k];
         if(h.stop[u]==h.start[u])continue;
         for(int a=0;a<d.m;a++){
            float mass[R]{},mean=0,total=0;int len=d.l[a];
            for(int i=h.start[u];i<h.stop[u];i++){
               const auto& v=h.node[i];
               int j=len-v.q.p[a];float w=sqrtf(v.mass);
               mass[j]+=w;total+=w;mean+=j*w;
            }
            mean/=total;
            float var=0,rank[R],left=0;
            for(int i=0;i<=len;i++){
               var+=mass[i]*(i-mean)*(i-mean);
               left=.68f*left+mass[i];rank[i]=left;
            }
            float right=0,high=0;
            for(int i=len;i>=0;i--){
               rank[i]+=.68f*right;right=.68f*right+mass[i];high=max(high,rank[i]);
            }
            float sigma=sqrtf(.75f+var/total);
            for(int i=0;i<=len;i++){
               float z=fabsf(i-mean)/sigma;
               rank[i]=opt.hist*logf((rank[i]+.018f*high)/(1.018f*high))-opt.curvature*min(3.f,z)*z;
            }
            s.offset+=rank[len];
            for(int i=0;i<len;i++){
               int x=d.at[a][i];s.value[x]=rank[i]-rank[len];s.move[x]=rank[i+1]-rank[i];
            }
         }
      }
   }
};
struct Explore{
   struct State{
      Cut q;uint16_t heads[K],tail[2],due,group,old,carry;
      float toll[K],value[2];
   };
   struct Choice{float key,score;unsigned path;};
   struct Slot{Cut q;Choice pick[2];uint16_t carry=0;};
   vector<State> rows,tmp;
   vector<Slot> pool;
   vector<unsigned> links,trace;
   int offset[N]{},depth=0,clan[CAP+1]{};
   float discount[CAP+1]{};
   int bestIds[CAP];
   long work=0,attempt=0,admit=0;
   double amount=0;int samples=0;
   template<bool Second>
   static inline float forecast(const Potential& d,const Schedule& f,const State& s,int x,float blend){
      auto a=f.next[x];int y=d.after[x];
      float top[4]={Bad,Bad,Bad,Bad};
      if constexpr(!Second){
          #pragma GCC unroll 16
          for(int j=0;j<K;j++)top[j&3]=max(top[j&3],a[s.heads[j]]-s.toll[j]);
          float r=max(max(top[0],top[1]),max(top[2],top[3]));
          if(y!=n&&f.gain[x][y]-f.base[y]>r-1.3f){
             float w[4]={f.base[y],0,0,0};auto row=f.debit[y];
             #pragma GCC unroll 16
             for(int j=0;j<K;j++)w[j&3]+=row[s.heads[j]];
             r=max(r,f.gain[x][y]-((w[0]+w[1])+(w[2]+w[3])));
          }
          return r;
      }else{
          float r=Bad,runner=Bad;
          for(int j=0;j<d.m;j++){
             float z=a[s.heads[j]]-s.toll[j];
             if(z>r)runner=r,r=z;else runner=max(runner,z);
          }
          if(y!=n&&f.gain[x][y]-f.base[y]>runner-1.f){
             float z=f.gain[x][y]-f.base[y];
             for(int j=0;j<d.m;j++)z-=f.debit[y][s.heads[j]];
             if(z>r)runner=r,r=z;else runner=max(runner,z);
          }
          return r+blend*max(0.f,1.f+runner-r);
      }
   }
   static float two(const Potential& d,const Schedule& f,const State& s,int x,int k,const Options& o){
      if(k+2>=n)return forecast<false>(d,f,s,x,0);
      State tmp;
      int a=d.axis[x],z=d.after[x];tmp.q=s.q;++tmp.q.p[a];
      float reset=f.base[z];
      auto shift=f.step[x];
      for(int b=0;b<K;b++){
         int y=tmp.heads[b]=s.heads[b];
         tmp.toll[b]=s.toll[b]+shift[y].delta;
         reset+=shift[y].add;
      }
      tmp.heads[a]=z;tmp.toll[a]=reset;
      float best=Bad,runner=Bad;int y=n,r=n;
      for(int j=0;j<d.m;j++){
         int w=tmp.heads[j];
         if(w==n||!d.allowed(tmp.q,w,k+1))continue;
         float value=f.gain[x][w]-tmp.toll[j];
         if(value>best)runner=best,r=y,best=value,y=w;
         else if(value>runner)runner=value,r=w;
      }
      if(y==n)return Bad;
      float scale=o.tether;
      float a1=max(-12.f,forecast<false>(d,f,tmp,y,0));
      float score=best+scale*a1;
      if(r!=n&&runner+4*scale>score)
         score=max(score,runner+scale*max(-12.f,forecast<false>(d,f,tmp,r,0)));
      return score+scale*f.linear*(k+2);
   }
   void sample(const Potential& d,const Options& o,Forest& h,int k,int size){
      if(k>=n||!size)return;
      int take=min(size,o.sample);
      for(int i=0;i<take;i++){
         int p=int(1LL*size*i/take);
         h.seed[k].push_back({rows[p].q,p*2,1.f});
      }
      if(k%7&&k!=n-1)return;
      int top=min(size,o.sample*2);
      iota(bestIds,bestIds+size,0);
      if(top<size)nth_element(bestIds,bestIds+top,bestIds+size,[&](int u,int v){
         return pool[u].pick[0].key>pool[v].pick[0].key;
      });
      for(int i=0;i<top;i++){
         int p=bestIds[i];
         h.seed[k].push_back({rows[p].q,p*2,2.f});
      }
   }
   void finish(const Potential& d,int size){
      for(int i=0;i<size;i++)for(int h=0;h<2;h++){
         if(rows[i].tail[h]==n)continue;
         Seq z(n);int id=i*2+h;
         for(int k=n;k>0;k--){
            unsigned via=trace[offset[k]+id];
            z[d.reverse?n-k:k-1]=via&511;
            id=via>>9;
         }
         Sol s=eval(z);keep(z);
         if(s.bill!=INF&&n>1){amount+=double(s.arcs.gain)/(n-1);++samples;}
      }
   }
   struct Batch{
      alignas(64) float score[K],key[K];
      unsigned alt=0;
   };
#if defined(__x86_64__) && defined(__GNUC__)
   template<bool Guided> __attribute__((target("avx512f,avx512bw,avx2")))
   static unsigned vectors(const State& r,const Schedule& f,const Support::Slice* s,float threshold,
                       float linear,Batch& batch){
      auto h=_mm512_cvtepu16_epi32(_mm256_loadu_si256((const __m256i*)r.heads));
      auto a=_mm512_add_ps(_mm512_i32gather_ps(h,f.gain[r.tail[0]],4),_mm512_set1_ps(r.value[0]));
      auto b=_mm512_add_ps(_mm512_i32gather_ps(h,f.gain[r.tail[1]],4),_mm512_set1_ps(r.value[1]));
      auto score=_mm512_add_ps(_mm512_sub_ps(_mm512_max_ps(a,b),_mm512_loadu_ps(r.toll)),_mm512_set1_ps(linear));
      auto key=score;
      if constexpr(Guided){
         float z=s->offset+_mm512_reduce_add_ps(_mm512_i32gather_ps(h,s->value,4));
         key=_mm512_add_ps(_mm512_add_ps(key,_mm512_set1_ps(z)),_mm512_i32gather_ps(h,s->move,4));
      }
      _mm512_store_ps(batch.score,score);_mm512_store_ps(batch.key,key);
      batch.alt=_mm512_cmp_ps_mask(a,b,_CMP_LT_OQ);
      return _mm512_cmp_ps_mask(key,_mm512_set1_ps(threshold),_CMP_GE_OQ)&
             _mm512_cmp_epi32_mask(h,_mm512_set1_epi32(n),_MM_CMPINT_LT);
   }
#endif
   template<bool Guided>
   static unsigned basic(const State& r,const Schedule& f,const Support::Slice* s,float threshold,
                       float linear,Batch& batch){
      float score=0;unsigned candidates=0;
      if constexpr(Guided){
         score=s->offset;for(int i=0;i<K;i++)score+=s->value[r.heads[i]];
      }
      for(int i=0;i<K;i++){
         int x=r.heads[i];if(x==n)continue;
         float a=r.value[0]+f.gain[r.tail[0]][x],b=r.value[1]+f.gain[r.tail[1]][x];
         batch.alt|=unsigned(a<b)<<i;
         batch.score[i]=max(a,b)-r.toll[i]+linear;
         batch.key[i]=batch.score[i]+score;
         if constexpr(Guided)batch.key[i]+=s->move[x];
         candidates|=unsigned(batch.key[i]>=threshold)<<i;
      }
      return candidates;
   }
   template<bool Guided>
   void run(const Potential& d,const Schedule& f,const Options& o,Forest& h,const Support* b,double until){
      int cap=o.width?clamp(o.width,24,CAP):CAP;
      int H=1;while(H<cap*d.m*1.30)H*=2;
      links.assign(H,0);rows.resize(cap);tmp.resize(cap);pool.reserve(cap*d.m);
      trace.reserve(size_t(n)*2*cap);
      for(int j=1;j<=cap;j++)discount[j]=o.protect*logf(float(j));
      auto& root=rows[0];root.q={};root.tail[0]=root.tail[1]=n;
      root.value[0]=0;root.value[1]=Bad;root.due=n;root.old=root.group=0;
      root.carry=0;
      if constexpr(Guided)if(!b->network[0].items.empty())root.carry=b->network[0].items[0].next;
      for(int a=0;a<K;a++){
         int x=root.heads[a]=a<d.m?d.at[a][0]:n;
         root.toll[a]=f.charge(d,root.q,x);
         if(x<n)root.due=min<int>(root.due,d.high[x]);
      }
      double check=sec();if(check>until-.014)return;
      int width=o.width?cap:clamp(int(2.26e6*(until-check)/n),120,cap);
      int count=1,spent=0;float prior=Bad,trend=0,future=0,guard=o.gate;
      unsigned period=0;
      for(int k=0;k<n;k++){
         double now=sec();
         if(now>=until-.003)return;
         if(k%7==0&&k>0&&!o.width){
            double speed=spent/max(.000001,now-check);
            int newWidth=int(clamp(.952*(until-now-.016)*speed/(n-k),24.,double(cap)));
            width=clamp(newWidth,max(24,width/2),min(cap,width*3/2+48));
            spent=0;check=now;
         }
         if(until-now<.044&&!o.width)
            width=min(width,clamp(int((until-now-.003)*490000/(n-k)),10,cap));
         work+=count;spent+=count;
         int B=1;while(B<count*d.m*1.30)B*=2;
         unsigned stamp=++period<<20;
         constexpr unsigned mask=(1u<<20)-1;
         const Support::Slice* assist=Guided?&b->layer[k+1]:nullptr;
         const float cutoff=k>=n-12?Bad:prior+trend-guard;
         const float threshold=cutoff-future-.64f;
         pool.clear();
         for(int i=0;i<count;i++){
            auto& parent=rows[i];
            if(parent.due<k)continue;
            Support::Match match;
            if constexpr(Guided){
               if(o.clusters&&k+1<n)match=b->cluster[k+1].find(parent.q,o.metric);
            }
            float gate=threshold;
            if constexpr(Guided)if(match.best)gate-=match.value+o.metric;
            Batch batch;unsigned active;
#if defined(__x86_64__) && defined(__GNUC__)
            if(o.vectorized&&__builtin_cpu_supports("avx512bw")&&__builtin_cpu_supports("avx2"))
                active=vectors<Guided>(parent,f,assist,gate,k*f.linear,batch);
            else
#endif
                active=basic<Guided>(parent,f,assist,gate,k*f.linear,batch);
            if constexpr(Guided)active|=parent.carry;
            if(parent.due==k){
               unsigned urgent=0;
               for(int j=0;j<d.m;j++)if(parent.heads[j]!=n&&d.high[parent.heads[j]]==k)urgent|=1u<<j;
               if(urgent&(urgent-1))continue;
               active&=urgent;
            }
            for(;active;active&=active-1){
               int a=__builtin_ctz(active),x=parent.heads[a];
               if(!d.allowed(parent.q,x,k))continue;
               ++attempt;
               float value=batch.score[a],key=batch.key[a];
               if constexpr(Guided)if(match.best)key+=match.move(parent.q,a,o.metric);
               if(k+1==n)key+=f.gain[x][n];
               else{
                  float v=o.strength==2?two(d,f,parent,x,k,o):
                          o.strength?forecast<true>(d,f,parent,x,o.tether):forecast<false>(d,f,parent,x,0);
                  if(v<=Bad*.5f)v=-12.f;
                  key+=o.look*(v+(k+1)*f.linear);
               }
               if(key<cutoff&&!(Guided&&(parent.carry>>a&1)))continue;
               ++admit;
               Cut q=parent.q;++q.p[a];
               unsigned path=unsigned(i<<5)|unsigned(a<<1)|((batch.alt>>a)&1u);
               Choice c{key,value,path};
               unsigned p=q.hash()&(B-1);
               while((links[p]&~mask)==stamp&&!(pool[links[p]&mask].q==q))p=(p+1)&(B-1);
               if((links[p]&~mask)!=stamp){
                  links[p]=stamp|unsigned(pool.size());
                  pool.push_back({q,{c,{Bad,Bad,0}}});
               }else{
                  auto& best=pool[links[p]&mask].pick;
                  if(c.key>best[0].key)best[1]=best[0],best[0]=c;
                  else if(c.key>best[1].key)best[1]=c;
               }
            }
         }
         if(pool.empty()){
            if(prior>Bad/2){prior=Bad;--k;continue;}
            return;
         }
         if(prior>Bad/2){
            float ratio=float(pool.size())/width;
            guard=clamp(guard*clamp(1.43f-.235f*ratio,.7f,1.42f),.42f*o.gate,2.2f*o.gate);
         }
         if(o.protect>0&&k>=2*o.lag){
            fill_n(clan,cap+1,0);
            for(auto& q:pool)++clan[rows[q.pick[0].path>>5].old];
            for(auto& q:pool)q.pick[0].key-=discount[min(cap,clan[rows[q.pick[0].path>>5].old])];
         }
         if constexpr(Guided)if(o.sticky&&k+1<n){
            for(auto& item:b->network[k+1].items){
               unsigned p=item.q.hash()&(B-1);
               while((links[p]&~mask)==stamp&&!(pool[links[p]&mask].q==item.q))p=(p+1)&(B-1);
               if((links[p]&~mask)==stamp){
                  auto& slot=pool[links[p]&mask];
                  slot.carry=item.next;
                  slot.pick[0].key+=o.surge;
               }
            }
         }
         if(int(pool.size())>width){
            nth_element(pool.begin(),pool.begin()+width,pool.end(),[](const Slot& u,const Slot& v){
               return u.pick[0].key>v.pick[0].key;
            });
            float mark=pool[width].pick[0].key;
            if(prior>Bad/2)trend=.78f*trend+.22f*clamp(mark-prior,-7.f,7.f);
            prior=mark;pool.resize(width);
         }else prior=Bad;
         count=int(pool.size());offset[k+1]=int(trace.size());
         float estimate=0;
         for(int i=0;i<count;i++){
            auto& state=tmp[i];const Slot& entry=pool[i];
            unsigned via=entry.pick[0].path;
            const State& parent=rows[via>>5];
            int a=(via>>1)&15,x=parent.heads[a],z=d.after[x];
            state.q=entry.q;state.carry=entry.carry;
            for(int e=0;e<2;e++){
               unsigned path=entry.pick[e].path;
               state.value[e]=entry.pick[e].score;
               int y=state.tail[e]=state.value[e]<=Bad/2?n:rows[path>>5].heads[(path>>1)&15];
               trace.push_back((((path>>5)*2+(path&1))<<9)|unsigned(y));
            }
            bool split=k%o.lag==0;
            state.group=split?i:parent.group;state.old=split?parent.group:parent.old;
            memcpy(state.heads,parent.heads,sizeof(state.heads));state.heads[a]=z;
            state.due=parent.due;
            if(parent.due==d.high[x]){
               int due=n;
               for(int j=0;j<d.m;j++)if(state.heads[j]!=n)due=min(due,d.high[state.heads[j]]);
               state.due=due;
            }
            auto move=f.step[x];
            float price[4]={f.base[z],0,0,0};
            #pragma GCC unroll 16
            for(int j=0;j<K;j++){
               auto b=move[parent.heads[j]];
               state.toll[j]=parent.toll[j]+b.delta;
               price[j&3]+=b.add;
            }
            state.toll[a]=(price[0]+price[1])+(price[2]+price[3]);
            if(!(i&31)&&k+1<n){
               float v=o.strength==2?two(d,f,parent,x,k,o):forecast<false>(d,f,parent,x,0);
               estimate+=o.look*(max(-10.f,v)+(k+1)*f.linear);
            }
         }
         future=.72f*future+.28f*estimate/max(1,(count+31)/32);
         rows.swap(tmp);depth=k+1;sample(d,o,h,k+1,count);
      }
      finish(d,count);
   }
};

// Section join.hpp
// All support points are incomplete ideals except the two deterministic
// boundary points.  Intersections and unions of ideals are ideals as well.
// Time windows are still checked on every actual transition.
struct Ledger {
   static constexpr int MaxWidth=1520;
   struct Point{Cut cut;};
   struct Level {
      vector<Cut> cut;
      unsigned short table[4096]{};
      int find(const Cut& q)const{
         unsigned h=q.hash()&4095;
         while(table[h]){
            int j=table[h]-1;
            if(cut[j]==q)return j;
            h=(h+1)&4095;
         }
         return -1;
      }
      bool add(const Cut& q){
         if(int(cut.size())>=MaxWidth)return false;
         unsigned h=q.hash()&4095;
         while(table[h]){
            if(cut[table[h]-1]==q)return false;
            h=(h+1)&4095;
         }
         cut.push_back(q);table[h]=cut.size();return true;
      }
   };
   Level row[N];
   struct Ray{int lo,hi;vector<Cut> path;};
   vector<Ray> paths[2];
   int total=0,extra=0,states=0;
// Section expand.hpp
// Progress states recovered by global consensus across unfinished forests.
// Keys are at most sixteen independent chain counts, hence copied atomically.
struct Anchor { Cut cut; float weight; };
vector<Anchor> core[N];
int layerRows[N]{};
void sampleCloud(const Potential& d,const Forest& forest) {
   const Options& u=d.opt;
   for(int k=1;k<n;k++) {
      int layer=d.reverse?n-k:k;
      int lo=forest.start[k],hi=forest.stop[k];
      int all=hi-lo;
      if(all<=0)continue;
      auto& list=core[layer];
      size_t first=list.size();
      for(int i=lo;i<hi;i++){
         auto& v=forest.node[i];
         Cut q=d.reverse?d.cover->flip(v.q):v.q;
         list.push_back({q,v.mass});
      }
      int stop=min(all,u.keep);
      auto cmp=[](const Anchor&a,const Anchor&b){return a.weight>b.weight;};
      if(all>stop) {
         nth_element(list.begin()+first,list.begin()+first+stop,list.end(),cmp);
         list.resize(first+stop);
      }
   }
}
static bool suitable(const Cover& c,const Cut&q,int a,int i) {
   if(i>c.l[a]||i<0)return false;
   if(!i)return true;
   int t=c.at[a][i-1];
   for(int x:pre[t])if(c.axis[x]!=a && q.p[c.axis[x]]<=c.idx[x])return false;
   return true;
}
bool insert(const Cover& c,Cut q,int a,int k,int dir) {
   int i=q.p[a]+dir,h=k+dir;
   if(h<1||h>=n||i>c.l[a]||i<0)return false;
   if(dir>0) {
      int x=c.at[a][i-1];
      if(Lo[x]>=h)return false;
      for(int y:pre[x])if(c.axis[y]!=a && q.p[c.axis[y]]<=c.idx[y])return false;
   }else{
      int x=c.at[a][i];
      if(Hi[x]<h)return false;
      for(int y:post[x])if(c.axis[y]!=a && q.p[c.axis[y]]>c.idx[y])return false;
   }
   q.p[a]=i;
   return row[h].add(q);
}
// Section dual.hpp
// Inside/outside pricing over all factor states. The inside label of a
// directed edge (q -> q+e_a) ends in a, and its continuation excludes it.
// No complete path is decoded. The posterior used for further expansion
// collects *all* cuts admitting a path of a given price, in either order.
struct Dual {
   static constexpr int Z=1780000;
   struct Edge{ float prefix,cost,external; int begin,link; uint16_t task,dest; };
   int head[MaxWidth],next[MaxWidth],offset[N+1]{};
   vector<Edge> edges;
   bool compute(Ledger& graph,const Options&o,const Cover&c,float expected,double end,bool close=false){
      graph.row[0].add({});graph.row[n].add(c.flip({}));head[0]=-1;
      auto score=make_unique<float[][N]>(N);
      float norm=1.e4/max(1.,Q+double(expected)*(n-1));
      double mu=1.e4*invB;
      for(int x=0;x<n;x++)for(int y=0;y<n;y++)
         score[x][y]=norm*arc[x][y].gain-.02f*arc[x][y].risk;
      vector<int> winner;
      if(close)winner.reserve(Z);
      edges.reserve(Z);
      for(int k=1;k<=n;k++){
         if(sec()>end-.004)return false;
         offset[k]=edges.size();
         auto& live=graph.row[k];
         for(int i=0;i<int(live.cut.size());i++){
            Cut z=live.cut[i];
            I64 tokens=0;
            for(int a=0;a<c.m;a++)if(z.p[a])tokens+=graph.prefix[c.at[a][z.p[a]-1]];
            next[i]=-1;
            for(int a=0;a<c.m;a++)if(z.p[a]){
               int x=c.at[a][--z.p[a]];
               if(Lo[x]>=k||Hi[x]<k-1){++z.p[a];continue;}
               int p=graph.row[k-1].find(z);
               if(p>=0)for(int y:pre[x])if(z.p[c.axis[y]]<=c.idx[y]){p=-1;break;}
               ++z.p[a];
               if(p<0||(k>1&&head[p]<0))continue;
               if(edges.size()>=Z)return false;
               float best=k>1?Bad:0;int via=-1;
               for(int t=head[p];t>=0;t=edges[t].link){
                  Edge& h=edges[t];float z=h.prefix+score[h.task][x];
                  if(z>best)best=z,via=t;
               }
               if(close)winner.push_back(via);
               float cost=float(mu*(tokens-job[x].tok)*job[x].fee);
               edges.push_back({best-cost,cost,k==n?0.f:Bad,head[p],next[i],(uint16_t)x,(uint16_t)i});
               next[i]=int(edges.size())-1;
            }
         }
         copy_n(next,live.cut.size(),head);
      }
      if(head[0]==-1)return false;
      offset[n+1]=int(edges.size());
      if(close){
         graph.states=edges.size();
         float lo=0,hi=100000;
         for(int round=0;round<o.tangent;round++){
            int choose=-1;float top=Bad;
            for(int e=head[0];e>=0;e=edges[e].link){
               if(edges[e].prefix>top)choose=e,top=edges[e].prefix;
               Seq p(n);int t=e;
               for(int i=n-1;i>=0;i--){if(t<0){p.clear();break;}p[i]=edges[t].task;t=winner[t];}
               if(!p.empty())keep(p);
            }
            if(choose<0||n<2)return false;
            int sum=0;
            for(int e=choose;winner[e]>=0;e=winner[e])sum+=arc[edges[winner[e]].task][edges[e].task].gain;
            float actual=float(sum)/(n-1);
            if(o.diag)fprintf(stderr,"tangent t=%.4f z=%.2f x=%.2f value=%.9f\n",sec(),expected,actual,points(bestSol));
            if(sec()>=end-.013||round+1>=o.tangent||fabsf(actual-expected)<50)break;
            if(actual<expected)hi=expected,lo=max(lo,actual);
            else lo=expected,hi=min(hi,actual);
            expected=.5f*(lo+hi);
            norm=1.e4/max(1.,Q+double(expected)*(n-1));
            for(int x=0;x<n;x++)for(int y=0;y<n;y++)
               score[x][y]=norm*arc[x][y].gain-.02f*arc[x][y].risk;
            for(int k=2;k<=n;k++){
               if(sec()>end-.004)return true;
               for(int i=offset[k];i<offset[k+1];i++){
                  Edge& e=edges[i];float top=Bad;
                  for(int t=e.begin;t>=0;t=edges[t].link){
                     Edge& b=edges[t];float w=b.prefix+score[b.task][e.task];
                     if(w>top)top=w,winner[i]=t;
                  }
                  e.prefix=top-e.cost;
               }
            }
         }
         return true;
      }
      long mass=0,safe=0;
      for(int k=n;k>0;k--){
         if(sec()>end)return false;
         float slice[MaxWidth];fill_n(slice,graph.row[k].cut.size(),Bad);
         float sum=Bad;
         for(int i=offset[k];i<offset[k+1];i++){
            Edge& e=edges[i];
            if(e.external<Bad*.5f)continue;
            float val=e.prefix+e.external;
            slice[e.dest]=max(slice[e.dest],val);sum=max(sum,val);++safe;
            if(k==1)continue;
            float w=e.external-e.cost;
            for(int t=e.begin;t>=0;t=edges[t].link){
               Edge& h=edges[t];h.external=max(h.external,w+score[h.task][e.task]);
            }
         }
         if(k==n)continue;
         auto& layer=graph.core[k];layer.clear();
         for(int i=0;i<int(graph.row[k].cut.size());i++)if(slice[i]>sum-o.aperture){
            layer.push_back({graph.row[k].cut[i],slice[i]});
         }
         if(int(layer.size())>max(o.spread,o.retain)){
            nth_element(layer.begin(),layer.begin()+max(o.spread,o.retain),layer.end(),[](const Anchor&x,const Anchor&y){return x.weight>y.weight;});
            layer.resize(max(o.spread,o.retain));
         }
         sort(layer.begin(),layer.end(),[](const Anchor&x,const Anchor&y){return x.weight>y.weight;});
         mass+=layer.size();
      }
      if(o.diag)fprintf(stderr,"dual t=%.5f edges=%zu safe=%ld mass=%ld\n",sec(),edges.size(),safe,mass);
      return true;
   }
};

void expand(const Cover& c,const Options&o,float expected,double end) {
   if(o.keep>0)for(int k=1;k<n;k++){
      auto& layer=core[k];
      vector<Anchor> tmp;tmp.reserve(layer.size());
      for(auto &v:layer){
         if(row[k].add(v.cut))tmp.push_back(v);
         else{
            int p=row[k].find(v.cut);
            if(p>=0)tmp[p].weight+=v.weight;
         }
      }
      total+=tmp.size();
      if(int(tmp.size())>o.spread){
         nth_element(tmp.begin(),tmp.begin()+o.spread,tmp.end(),[](const Anchor&a,const Anchor&b){return a.weight>b.weight;});
         tmp.resize(o.spread);
      }
      sort(tmp.begin(),tmp.end(),[](const Anchor&a,const Anchor&b){return a.weight>b.weight;});
      layer.swap(tmp);
   }
   if(o.dual){
      auto p=make_unique<Dual>();bool ok=p->compute(*this,o,c,expected,end);
      if(ok&&o.retain>0)for(int k=1;k<n;k++){
         auto& level=row[k];auto& layer=core[k];
         level.cut.clear();memset(level.table,0,sizeof(level.table));
         for(int j=0;j<min(o.retain,int(layer.size()));j++)level.add(layer[j].cut);
      }
      if(o.diag&&!ok)fprintf(stderr,"incomplete dual t=%.6f\n",sec());
   }
   for(int i=0;i<o.spread;i++){
      if(sec()>end)break;
      for(int k=1;k<n;k++)if(i<int(core[k].size())){
         auto q=core[k][i].cut;
         for(int a=0;a<c.m;a++)for(int dx:{-1,1}){
            extra+=insert(c,q,a,k,dx);
            if(i>=o.squares)continue;
            int s=q.p[a]+dx;
            if(s<0||s>c.l[a])continue;
            q.p[a]=s;
            for(int b=a+1;b<c.m;b++)for(int dy:{-1,1}) {
               int t=q.p[b]+dy;
               if(t<0||t>c.l[b])continue;
               q.p[b]=t;
               int level=k+dx+dy;
               if(level>=1&&level<n)extra+=row[level].add(q);
               q.p[b]-=dy;
            }
            q.p[a]-=dx;
         }
      }
   }
}
void project(const Potential&d,routing::transport::Support& b,Schedule& f,const Options&o,float expected,double end) {
   if(sec()>end-.03)return;
   auto dual=make_unique<Dual>();bool ok=dual->compute(*this,o,*d.cover,expected,end);
   if(!ok){if(o.diag)fprintf(stderr,"no projection t=%.5f\n",sec());return;}
   if(o.torque!=0)twist(d,f,o);
   total=0;
   for(int k=1;k<n;k++){
      auto& layer=core[k];auto& list=row[k];if(layer.empty())continue;
      if(o.retain>0){
         list.cut.clear();memset(list.table,0,sizeof(list.table));
         for(int i=0;i<min(int(layer.size()),o.retain);i++)list.add(layer[i].cut);
         total+=list.cut.size();
      }
      auto& net=b.network[d.reverse?n-k:k];
      if(o.sticky)for(int i=0;i<min({int(layer.size()),o.sticky,180});i++){
         auto q=layer[i].cut;net.put(d.reverse?d.cover->flip(q):q);
      }
      auto& s=b.layer[d.reverse?n-k:k];float base=layer[0].weight;
      for(int a=0;a<d.m;a++){
         float odds[R];int len=d.l[a];fill_n(odds,len+1,-o.capgap);
         for(auto& p:layer){
            int j=d.reverse?len-p.cut.p[a]:p.cut.p[a];
            odds[j]=max(odds[j],p.weight-base);
         }
         for(int i=1;i<=len;i++)odds[i]=max(odds[i],odds[i-1]-o.fall);
         for(int i=len-1;i>=0;i--)odds[i]=max(odds[i],odds[i+1]-o.fall);
         s.offset+=o.force*odds[len];
         for(int i=0;i<len;i++){
            int x=d.at[a][i];s.value[x]+=o.force*(odds[i]-odds[len]);s.move[x]+=o.force*(odds[i+1]-odds[i]);
         }
      }
   }
   if(o.sticky)b.interlock(d);
}
void twist(const Potential&d,Schedule&f,const Options&o) {
   auto surface=make_unique<float[][D]>(D);
   for(int k=1;k<n;k++){
      auto& layer=core[k];if(layer.empty())continue;
      float top=layer[0].weight;
      for(auto& point:layer){
         if(point.weight<top-o.capgap)break;
         int id[K];auto q=d.reverse?d.cover->flip(point.cut):point.cut;
         for(int a=0;a<d.m;a++)id[a]=d.id(a,q.p[a]);
         for(int a=0;a<d.m;a++){
            auto cell=surface[id[a]];
            float w=point.weight-top+o.capgap;
            for(int b=0;b<a;b++)cell[id[b]]=max(cell[id[b]],w);
         }
      }
   }
   for(int a=0;a<d.m;a++)for(int b=0;b<a;b++){
      int u[R],v[R];int la=d.l[a],lb=d.l[b];
      for(int i=0;i<=la;i++)u[i]=d.id(a,i);
      for(int j=0;j<=lb;j++)v[j]=d.id(b,j);
      for(int i=0;i<=la;i++)for(int j=0;j<=lb;j++){
         auto& x=surface[u[i]][v[j]];
         if(i)x=max(x,surface[u[i-1]][v[j]]-o.fall);
         if(j)x=max(x,surface[u[i]][v[j-1]]-o.fall);
      }
      for(int i=la;i>=0;i--)for(int j=lb;j>=0;j--){
         auto& x=surface[u[i]][v[j]];
         if(i<la)x=max(x,surface[u[i+1]][v[j]]-o.fall);
         if(j<lb)x=max(x,surface[u[i]][v[j+1]]-o.fall);
         surface[v[j]][u[i]]=x;
      }
   }
   for(int x=0;x<n;x++){
      int a=d.axis[x],nx=d.id(a,d.rank[x]+1);
      for(int b=0;b<d.m;b++)if(b!=a){
         int last=d.id(b,d.l[b]);
         float z=o.torque*(surface[x][last]-surface[nx][last]);
         f.base[x]+=z;
         for(int j=0;j<d.l[b];j++){
            int y=d.at[b][j];
            f.debit[x][y]+=o.torque*(surface[x][y]-surface[nx][y])-z;
         }
      }
   }
}

   void take(const Potential& d,const Forest& forest){
      if(d.opt.keep){sampleCloud(d,forest);return;}
      for(int k=1;k<n;k++){
         int u=d.reverse?n-k:k;
         for(int t=forest.start[k];t<forest.stop[k];t++){
            Cut q=forest.node[t].q;
            total+=row[u].add(d.reverse?d.cover->flip(q):q);
         }
      }
      if(d.opt.meet<=0)return;
      for(int k=n-2;k>n/2;k-=max(4,n/9)){
         int size=forest.stop[k]-forest.start[k];
         for(int j=0;j<min(size,7);j++){
            int z=forest.start[k]+j*size/min(size,7);
            Ray r;
            r.lo=d.reverse?n-k:k;r.hi=r.lo;
            while(z>=0){
               const auto& p=forest.node[z];
               r.path.push_back(d.reverse?d.cover->flip(p.q):p.q);
               z=p.parent;
            }
            if(r.path.size()<6)continue;
            if(d.reverse)r.hi+=int(r.path.size())-1;
            else{r.lo-=int(r.path.size())-1;reverse(r.path.begin(),r.path.end());}
            paths[d.reverse].push_back(move(r));
         }
      }
   }
   void close(const Cover& c,int quota,double end){
      if(paths[0].empty()||paths[1].empty())return;
      for(int t=0;t<quota;t++){
         if(sec()>=end)return;
         int a=t%4==2,b=t%4!=3;
         const auto& x=paths[a][(uint32_t(t)*0x904683f1u)%paths[a].size()];
         const auto& y=paths[b][(uint32_t(t+31)*0x923ab0c5u)%paths[b].size()];
         int width=7;
         for(int i=x.lo;i<=x.hi;i++){
            auto& p=x.path[i-x.lo];
            for(int j=max(y.lo,i-width);j<=min(y.hi,i+width);j++){
               auto& r=y.path[j-y.lo];Cut lo=p,hi=r;int k=0;
               for(int h=0;h<c.m;h++){
                  if(lo.p[h]>hi.p[h])swap(lo.p[h],hi.p[h]);
                  k+=lo.p[h];
               }
               if(k==min(i,j)||k<=0||i+j-k>=n)continue;
               extra+=row[k].add(lo);extra+=row[i+j-k].add(hi);
            }
         }
      }
   }
   struct Energy{float value[K];};
   void solve(const Cover& c,float expected,double end){
      if(sec()>=end-.012)return;
      row[0].add({});row[n].add(c.flip({}));
      int offset[N]{};
      for(int k=1;k<=n;k++)offset[k]=offset[k-1]+int(row[k-1].cut.size());
      vector<uint8_t> prev(size_t(offset[n]+1)*K,255);
      vector<Energy> old(MaxWidth),now(MaxWidth);
      auto val=make_unique<float[][N]>(N);
      double d0=max(1.,Q+double(expected)*(n-1));
      for(int x=0;x<n;x++)for(int y=0;y<n;y++)val[x][y]=float(1.e4*arc[x][y].gain/d0-.02*arc[x][y].risk);
      double mu=1.e4*invB;
      for(int k=1;k<=n;k++){
         if(sec()>=end-.003)return;
         for(int i=0;i<int(row[k].cut.size());i++){
            Cut q=row[k].cut[i];int tail[K];I64 tok=0;
            for(int j=0;j<c.m;j++){
               tail[j]=q.p[j]?c.at[j][q.p[j]-1]:n;
               if(tail[j]!=n)tok+=prefix[tail[j]];
            }
            for(int a=0;a<c.m;a++){
               int x=tail[a];now[i].value[a]=Bad;
               if(x==n||Lo[x]>=k||Hi[x]<k-1)continue;
               --q.p[a];
               int u=row[k-1].find(q);
               if(u>=0)for(int y:pre[x])if(q.p[c.axis[y]]<=c.idx[y]){u=-1;break;}
               if(u>=0){
                  int from=K;float best=Bad;
                  if(k==1)best=0;
                  else for(int b=0;b<c.m;b++){
                     if(old[u].value[b]<Bad/2)continue;
                     int y=b==a?c.at[a][q.p[a]-1]:tail[b];
                     float score=old[u].value[b]+val[y][x];
                     if(score>best)best=score,from=b;
                  }
                  if(best>Bad/2){
                     now[i].value[a]=best-float(mu*(tok-job[x].tok)*job[x].fee);
                     prev[(offset[k]+i)*K+a]=from;
                     states++;
                  }
               }
               ++q.p[a];
            }
         }
         old.swap(now);
      }
      for(int j=0;j<c.m;j++)if(old[0].value[j]>Bad/2){
         Cut q=row[n].cut[0];int a=j;Seq p(n);
         for(int k=n;k>0;k--){
            int i=row[k].find(q);
            if(i<0||a>=c.m||!q.p[a]){p.clear();break;}
            p[k-1]=c.at[a][--q.p[a]];
            a=prev[(offset[k]+i)*K+a];
         }
         if(!p.empty())keep(p);
      }
   }
   I64 prefix[N]{};
   void initialize(const Cover& c){
      for(int a=0;a<c.m;a++){
         I64 sum=0;for(int j=0;j<c.l[a];j++){int x=c.at[a][j];prefix[x]=sum+=job[x].tok;}
      }
   }
};


static void rescue(){
   int count[N],done[N]{};
   for(int i=0;i<n;i++)count[i]=int(pre[i].size());
   Seq order;
   for(int k=0;k<n;k++){
      int best=-1;
      for(int x=0;x<n;x++)if(!done[x]&&!count[x]&&Lo[x]<=k){
         if(best<0||Hi[x]<Hi[best]||(Hi[x]==Hi[best]&&flip(job[x],job[best])>0))best=x;
      }
      if(best<0||Hi[best]<k)return;
      done[best]=1;order.push_back(best);
      for(int y:post[best])--count[y];
   }
   keep(order);
}
static void search(const Options& o,double end){
   Cover c;
   if(!c.build())return;
   auto graph=make_unique<Ledger>();graph->initialize(c);
   unique_ptr<Potential> model[2];
   unique_ptr<Forest> previous;
   int rounds=clamp(o.passes,1,9),count=0;
   double sum=0;
   double startD=o.expected;
   auto estimate=[&](){return startD!=o.expected?startD:(count?sum/count:o.expected);};
   double stop=end-min(.16*(end-sec()),double(o.freeEnd));
   for(int phase=0;phase<rounds;phase++){
      double t=sec();if(t>stop-.064)break;
      double until=t+(stop-t)/(rounds-phase);
      int reverse=(phase+o.reverse)&1;
      if(!model[reverse]){
         model[reverse]=make_unique<Potential>();
         model[reverse]->init(c,reverse,o);
         // A slow machine may consume the phase's entire allocation while
         // pricing.  Initialization observes the global search reserve.
         if(!model[reverse]->build(stop-.120))break;
         double ready=sec();
         if(ready>until-.095)until=min(stop,ready+(stop-ready)/(rounds-phase));
         if(o.assignment!=0){
            auto market=make_unique<Assignment>();
            market->install(*model[reverse],o);
         }
      }
      auto& d=*model[reverse];
      auto f=make_unique<Schedule>(d.cold);
      if(o.adapt>0&&startD!=o.expected){
         double derivative=1.e4/(Q+startD*(n-1))-1.e4/d.d0;
         for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            auto e=reverse?arc[j][i]:arc[i][j];
            f->gain[i][j]+=float(derivative*(e.gain-startD));
         }
      }
      auto support=make_unique<Support>();
      if(previous&&!previous->node.empty()){
         auto calibration=make_unique<Calibration>();
         calibration->fit(d,*f,*previous,o);
         support->fill(d,*previous,o);
         if(o.refresh>0&&phase>=o.refresh&&!o.keep)graph->project(d,*support,*f,o,estimate(),until-.180);
         if(o.clusters)support->learn(d,*f,*previous,o);
      }else{
         f->linear=o.first;
         for(int i=0;i<n;i++)f->base[i]+=o.first*d.expectedRank[i];
      }
      f->compile(d);
      auto samples=make_unique<Forest>();
      auto stage=make_unique<Explore>();
      double now=sec();
      if(!previous||(o.curvature==0&&o.hist==0&&!o.clusters))stage->run<false>(d,*f,o,*samples,nullptr,until);
      else stage->run<true>(d,*f,o,*samples,support.get(),until);
      sum+=stage->amount;count+=stage->samples;
      if(o.adapt>0&&stage->samples>0){
         double actual=stage->amount/stage->samples;
         double diam=fabs(actual-startD)*(n-1)/(Q+startD*(n-1));
         if(diam>=o.trigger||startD!=o.expected)startD=clamp((1-o.adapt)*startD+o.adapt*actual,1000.,100000.);
         else if(phase+1==rounds)startD=sum/count;
         if(o.diag)fprintf(stderr,"slope x=%.2f d=%.2f\n",actual,startD);
      }
      previous.reset();
      if(sec()<end-.026){
         samples->harvest(d,stage->trace,stage->offset,stage->depth);
         graph->take(d,*samples);previous=move(samples);
      }
      if(o.trace||o.diag)fprintf(stderr,"phase %d end=%.5f setup=%.5f depth=%d work=%ld attempt=%ld admit=%ld cuts=%d nodes=%zu points=%.10f\n",
         phase,sec(),now-t,stage->depth,stage->work,stage->attempt,stage->admit,graph->total,
         previous?previous->node.size():0,points(bestSol));
   }
   if(!o.trace)model[0].reset();
   model[1].reset();previous.reset();
   if(o.freeEnd>0&&sec()<end-.02){
      if(o.keep>0||o.dual)graph->expand(c,o,estimate(),sec()+o.firstTime*(end-sec()));
      if(o.diag)fprintf(stderr,"layers t=%.6f total=%d extra=%d\n",sec(),graph->total,graph->extra);
      if(o.meet>0)graph->close(c,int(o.meet),sec()+.17*(end-sec()));
      if(o.tangent){
          auto finish=make_unique<Ledger::Dual>();
          bool got=finish->compute(*graph,o,c,estimate(),end,true);
          finish.reset();
          if(!got&&sec()<end-.024)graph->solve(c,estimate(),end);
      }else graph->solve(c,estimate(),end);
      if(o.trace||o.diag)fprintf(stderr,"ledger states=%d extra=%d end=%.5f points=%.10f\n",graph->states,graph->extra,sec(),points(bestSol));
   }
   if(o.trace&&model[0]&&valid()){
      Statement stats;stats.inspect(*model[0],ans);stats.show(*model[0]);
   }
}
static void configure(Options& o,int argc,char** argv){
#ifndef FINAL_BUILD
   for(int i=5;i<argc;i++){
      string s=argv[i];auto pos=s.find('=');if(pos==string::npos)continue;
      float v=atof(s.c_str()+pos+1);s.resize(pos);
#define OP(X) if(s==#X){o.X=v;continue;}
      OP(adapt) OP(trigger) OP(tangent) OP(torque) OP(sticky) OP(surge) OP(refresh) OP(force) OP(fall) OP(capgap) OP(retain) OP(dual) OP(firstTime) OP(aperture) OP(keep) OP(spread) OP(squares) OP(diag) OP(passes) OP(iters) OP(reverse) OP(width) OP(trace) OP(rounds) OP(lag) OP(sample)
      OP(price) OP(thermal) OP(edgeT) OP(proj) OP(ent) OP(fit)
      OP(alpha) OP(beta) OP(pair) OP(gamma) OP(center)
      OP(look) OP(open) OP(gate) OP(first) OP(delay)
      OP(contact) OP(tether) OP(chronology) OP(protect)
      OP(floorT) OP(weight) OP(hist) OP(ridge) OP(curvature)
      OP(freeEnd) OP(meet) OP(expected) OP(useArc) OP(strength) OP(vectorized)
      OP(transport) OP(range)
      OP(clusters) OP(metric) OP(amplitude) OP(persistence)
      OP(assignment) OP(symmetric) OP(sink) OP(balance)
#undef OP
   }
#endif
}
}
}
#ifndef CHECK_BUILD
int entry(int argc,char**argv){
   using namespace routing;using namespace routing::transport;
   double end=argc>2?atof(argv[2]):4.12;
   if(!(end>0&&end<=4.12))end=4.12;
   
   Options o;
   configure(o,argc,argv);
#ifdef LIMITWORK
   o.width=LIMITWORK;o.passes=1;o.freeEnd=0;o.diag=1;end=240;
#endif
   try{search(o,end);}catch(const bad_alloc&){}
   if(!valid())rescue();
   if(o.trace)fprintf(stderr,"record %.7f %.10f\n",sec(),points(bestSol));
   return writeBest()?0:1;
}
#endif



int main(int argc,char**argv){
 using namespace routing;
 AstraTextReader input;
 if(!input.load()||!input.finish())return 2;
 char label[]="auto", time[]="4.03",seed[]="15076213";
 char* v[]={argv[0],label,argc>1?argv[1]:time,argc>2?argv[2]:seed};
 int code=entry(4,v);
 if(!code)for(int j:ans)cout<<j+1<<' ';
 cout<<'\n';
 cerr<<setprecision(13)<<transport::points(bestSol)<<' '<<sec()<<'\n';
 return code;
}
