// C++17. Input and scoring from the user AstraJoint.cpp. No external dependencies.
#include <bits/stdc++.h>
using namespace std;
namespace routing {
using I64 = long long;
using Seq = vector<int>;
constexpr int Max=501;
constexpr I64 INF=1LL<<61;
using Clock=chrono::steady_clock;
inline const auto start=Clock::now();
inline double sec(){return chrono::duration<double>(Clock::now()-start).count();}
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
};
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
 // Call only after the last expected token.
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
namespace blockwalk {
using namespace routing;
constexpr int M=65,MaxT=540;
using D=double; constexpr D neg=-1e40;
#include "global.inc"
struct Window{
 struct Pair{D a=neg,b=neg;int j=-1,k=-1;};
 struct Block{int begin,end,head,tail,d;D mass,fee;};
 Block h[M];
 int m,T,left,right;bool reverse;
 D wall,H,scale;bool centered=false;
 Pair dp[MaxT+1][M];D penalty[MaxT+1][M]{},edge[M][M],price[M],bestprice[M];
 D start[M],stop[M],ap[M][M];
 long long opened=0,closed=0,leaves=0,improved=0,roots=0,rounds=0,degenerate=0;
 int walk[M],bestpath[M],iterations,work,owner[M];
 D trueScore(Sol v)const{
   if(v.bill>capB)return -1;
   if(!Q&&n==1)return 100.*exp(-v.bill*invB);
   return 100.*(Q+v.arcs.gain)/(Q+100000.*(n-1))*exp(-v.bill*invB-v.arcs.risk/500000.);
 }
 D arcscore(int a,int b)const{
    Link g=reverse?arc[b][a]:arc[a][b];
    return (g.gain/H-g.risk/500000.)*1000.;
 }
 void setup(const Seq&p,Sol v,Seq cuts,bool rev){
    reverse=rev;H=max(1,Q+v.arcs.gain);
    left=cuts.front();right=cuts.back();m=(int)cuts.size()-1;
    int head=left?p[left-1]:n,tail=right<n?p[right]:n;
    if(rev)swap(head,tail);
    D tot=0;
    for(int a=0;a<m;++a){
       int b=rev?m-1-a:a;
       int l=cuts[b],r=cuts[b+1];
       Load u{};
       for(int i=l;i<r;++i)u=u+job[p[i]];
       h[a]={l,r,p[rev?r-1:l],p[rev?l:r-1],0,D(u.tok+4*u.fee),rev?-D(u.fee):D(u.fee)};
       tot+=h[a].mass;
    }
    // Original fee times raw clock is exact up to an order-independent
    // constant. Reverse direction uses minus the fee in the variable term.
    scale=tot/(7*m);
    T=0;
    for(int i=0;i<m;++i)T+=h[i].d=max(1,int(h[i].mass/scale+.5));
    if(centered) {
       D num=0,den=0;
       for(int i=0;i<m;++i)num+=h[i].mass*h[i].fee,den+=h[i].mass*h[i].mass;
       D beta=num/den;
       for(int i=0;i<m;++i)h[i].fee-=beta*(h[i].mass-h[i].d*scale);
    }
    if(T>MaxT)throw logic_error("clock");
    Seq seq(m);iota(seq.begin(),seq.end(),0);
    sort(seq.begin(),seq.end(),[&](int i,int j){return h[i].fee*h[j].d>h[j].fee*h[i].d;});
    // A separate Smith profile in the current section. The ceil/floor
    // approximation is used to propose routes, never to issue bounds.
    D F[MaxT+1]={};int anchor[M];
    D y=0;int now=0;
    for(int i:seq){
       anchor[i]=now;
       D rate=h[i].fee/h[i].d;
       for(int j=0;j<h[i].d;++j){F[now+1]=F[now]+y+rate*.5;y+=rate;++now;}
    }
    for(int i=0;i<m;++i){
       int x=anchor[i],d=h[i].d;
       for(int s=0;s+d<=T;++s)penalty[s][i]=(F[x+d]-F[x]+h[i].fee*(s-x)+F[s]-F[s+d])*scale*invB*1000.;
       start[i]=arcscore(head,h[i].head); stop[i]=arcscore(h[i].tail,tail);
       for(int j=0;j<m;++j)edge[i][j]=arcscore(h[i].tail,h[j].head);
    }
    // Pair lower penalty from a convex scan. Endpoint costs use fixed times.
    for(int i=0;i<m;++i){
       ap[m][i]=penalty[0][i]*.5-start[i];ap[i][m]=penalty[T-h[i].d][i]*.5-stop[i];
       for(int j=0;j<m;++j)if(i!=j){
          int u=0,v=T-h[i].d-h[j].d;
          auto f=[&](int x){return (penalty[x][i]+penalty[x+h[i].d][j])*.5;};
          while(u<v){int a=(u+v)/2;if(f(a)<f(a+1))v=a;else u=a+1;}
          ap[i][j]=f(u)-edge[i][j];
       }
    }
    for(int i=0;i<=m;++i)ap[i][i]=1e12;
 }
 void assignment(){
   D u[M]{},v[M+1]{},d[M+1];int prev[M+1],match[M+1];bool seen[M+1];
   int N=m+1;
   fill_n(match,N+1,-1);
   for(int i=0;i<N;++i){
      fill_n(d,N,1e30);fill_n(seen,N+1,false);
      int q=N;match[q]=i;
      do{
         int a=match[q],pick=-1;seen[q]=true;D b=1e30;
         for(int j=0;j<N;++j)if(!seen[j]){
            D r=ap[a][j]-u[a]-v[j];
            if(r<d[j])d[j]=r,prev[j]=q;
            if(d[j]<b)b=d[j],pick=j;
         }
         for(int j=0;j<=N;++j)if(seen[j])u[match[j]]+=b,v[j]-=b;else d[j]-=b;
         q=pick;
      }while(match[q]>=0);
      while(q!=N){match[q]=match[prev[q]];q=prev[q];}
   }
   for(int i=0;i<m;++i)price[i]=-u[i]-v[i];
 }
 void select(Pair&v,D b,int j){
    if(b>v.a)v.b=v.a,v.k=v.j,v.a=b,v.j=j;
    else if(b>v.b)v.b=b,v.k=j;
 }
 D solve(int *count){
    ++rounds;
    for(int t=T-1;t>=0;--t){
      Pair *curr=dp[t];
      for(int i=0;i<m;++i){
         Pair v;int y=t+h[i].d;
         if(y==T){v.a=stop[i];v.j=m;}
         else if(y<T){
            Pair*to=dp[y];
            for(int j=0;j<m;++j)if(j!=i){
               D b=to[j].j==i?to[j].b:to[j].a;
               if(b>neg*.5)select(v,b+edge[i][j],j);
            }
         }
         if(y<=T){v.a-=penalty[t][i]+price[i];v.b-=penalty[t][i]+price[i];}
         curr[i]=v;
      }
    }
    Pair a;D add=0;for(int i=0;i<m;++i)add+=price[i],select(a,start[i]+dp[0][i].a,i);
    if(a.a<=neg*.5)throw logic_error("unreachable");
    if(count){
      fill_n(count,m,0);
      int p=-1,j=a.j,t=0;
      while(j!=m){
         ++count[j];auto&v=dp[t][j];int nxt=v.j==p?v.k:v.j;
         t+=h[j].d;p=j;j=nxt;
         if(j<0||j>m||t>T)throw logic_error("trace");
      }
      if(t!=T)throw logic_error("length");
    }
    return add+a.a;
 }
 D floorScore;
 D val(const int* path)const{
    int t=0,p=-1;D y=0;
    for(int a=0;a<m;++a){
       int i=path[a];y+=(a?edge[p][i]:start[i])-penalty[t][i];t+=h[i].d;p=i;
    }
    return y+stop[p];
 }
 int rem;
 bool expired=false;
 void search(int k,int t,int p,uint64_t avail,D val){
    if(--rem<0)return;
    ++opened;
    if((opened&2047)==0&&sec()>wall){rem=-1;expired=true;return;}
    struct Item{int i;D score,key;};Item cand[M];int z=0;
    for(auto set=avail;set;set&=set-1){
       int i=__builtin_ctzll(set);auto&a=dp[t][i];
       D s=val+(p<0?start[i]:edge[p][i]);
       D key=s+(a.j==p?a.b:a.a);
       if(key<=floorScore+1e-10)continue;
       D use=s-penalty[t][i]-price[i];
       if(k+1==m){
          ++leaves;
          if(use+stop[i]>floorScore){floorScore=use+stop[i];walk[k]=i;copy_n(walk,m,bestpath);}
       }else cand[z++]={i,use,key};
    }
    if(k+1==m)return;
    sort(cand,cand+z,[](auto&a,auto&b){return a.key>b.key;});
    for(int a=0;a<z&&rem>0&&cand[a].key>floorScore+1e-10;++a){
       int i=cand[a].i;walk[k]=i;search(k+1,t+h[i].d,i,avail^(1ULL<<i),cand[a].score);
    }
 }
 bool improve(Seq&p,Sol&v,const Seq&cuts,bool rev){
    ++roots;
    setup(p,v,cuts,rev);assignment();
    iota(bestpath,bestpath+m,0);floorScore=val(bestpath);
    D best=1e40,eta=1.2;
    int stale=0;
    for(int a=0;a<iterations;++a){
       int count[M];
       D top=solve(count);
       if(top<best){best=top;copy_n(price,m,bestprice);stale=0;}
       else if(++stale>=4)eta*=.62,stale=0;
       D norm=0;for(int i=0;i<m;++i)norm+=(count[i]-1)*(count[i]-1);
       if(norm==0||top<=floorScore+1e-9)break;
       D step=eta*(top-floorScore)/norm;
       for(int i=0;i<m;++i)price[i]+=step*(count[i]-1);
       if((a&3)==0&&sec()>wall){expired=true;return false;}
    }
    copy_n(bestprice,m,price);solve(nullptr);
    if(best<=floorScore+1e-9){++degenerate;return false;}
    rem=work;expired=false;
    search(0,0,-1,m==64?~0ULL:(1ULL<<m)-1,accumulate(price,price+m,0.));
    closed+=rem>0;
    Seq q=p;int j=left;
    for(int b=0;b<m;++b){
       auto&x=h[bestpath[rev?m-1-b:b]];
       for(int i=x.begin;i<x.end;++i)q[j++]=p[i];
    }
    if(q==p)return false;
    Sol z=eval(q);
    if(z.bill<=capB&&trueScore(z)>trueScore(v)+1.e-12){p=move(q);v=z;++improved;return true;}
    return false;
 }
 void run(Seq&p,double end,uint64_t seed,int mode,int trials){
    if(!freeRun||n<3)return;
    mt19937_64 rng(seed);
    Sol v=eval(p);auto base=trueScore(v);wall=end;
    centered=mode>=3;
    unique_ptr<Global> ap;
    if(mode>=3){ap=make_unique<Global>();ap->build(p,v);}
    for(int phase=0;phase<trials&&sec()<end;++phase){
       int m=min(n,18+int(rng()%36));
       if(mode>=3){
          auto cuts=ap->choose(m,rng,mode);
          if(improve(p,v,cuts,phase&1)&&sec()<wall-.18)ap->build(p,v);
          continue;
       }
       int length=mode==1?n:mode==2?m:min(n,m+int(rng()%(3*m)));
       int l=rng()%(n-length+1),r=l+length;
       vector<pair<double,int>>a;
       for(int i=l+1;i<r;++i){
          auto w=arc[p[i-1]][p[i]];
          D gain=w.gain/max(1.,Q+double(v.arcs.gain))-.000002*w.risk;
          a.emplace_back(gain*1000.+double(rng()%600)*.001,i);
       }
       sort(a.begin(),a.end());Seq cuts{l,r};
       for(int i=0;i<m-1;++i)cuts.push_back(a[i].second);
       sort(cuts.begin(),cuts.end());
       improve(p,v,cuts,phase&1);
    }
    cerr<<setprecision(13)<<n<<","<<base<<","<<trueScore(v)<<","<<trueScore(v)-base<<","<<roots<<","<<closed<<","<<opened<<","<<leaves<<","<<improved<<","<<rounds<<","<<degenerate<<","<<sec()<<"\n";
 }
};
}
#ifndef ROUTE_LIB
int main(int argc,char**argv){
 using namespace routing;
 AstraTextReader rd;if(!rd.load()||!rd.finish()||!freeRun)return 2;
 Seq p(n);iota(p.begin(),p.end(),0);
 if(argc>1&&string(argv[1])!="-"){ifstream f(argv[1]);for(int&i:p){if(!(f>>i))return 3;--i;}}
 else stable_sort(p.begin(),p.end(),[](int i,int j){return job[i].tok*job[j].fee<job[j].tok*job[i].fee;});
 if(eval(p).bill>capB)return 4;
 auto obj=make_unique<blockwalk::Window>();
 obj->iterations=argc>4?stoi(argv[4]):14;obj->work=argc>5?stoi(argv[5]):18000;
 if(obj->iterations<=0||obj->work<=0)return 5;
 obj->run(p,argc>2?stod(argv[2]):3.95,741221,argc>3?stoi(argv[3]):0,argc>6?stoi(argv[6]):10000000);
 for(int i=0;i<n;++i)cout<<p[i]+1<<(i+1==n?'\n':' ');
}
#endif
