// Strict tangent search by positive directed cut cycles on flat-bill tasks.
// Interior states may consist of arbitrarily many disconnected subtours.
#include "eject_base.hpp"
namespace rot{
using namespace eject;
constexpr I64 minusInf=-(1LL<<54);
constexpr int L=12;
constexpr int NN=504;
alignas(64) I64 a[NN][NN],z[L+1][NN][NN],pot[NN];
int success[N][N],num[N],vis[N],rr[L],mapped[L];
bool testonly=false,active=false;
int endpoint,depth,targetLen;
long long work=0,tot=0,posit=0,verified=0,relax=0;
I64 floorQ;
double temp[N][N];
struct Cyc{int l;int idx[9];I64 val;bool operator<(const Cyc&y)const{return val>y.val;}};
vector<Cyc> bin[9];
bool record=false;

// A cut i sends its incoming original segment to j. Unless the old segment
// ends nearby, the two shifted rank windows cannot agree.
short ll[N][N],hh[N][N];
int rcut[N],lcut[N],out[N],inc[N],prevs[N],nexts[N];
long long rej=0;
bool trivial=false;
void demand(){
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
      int l=i,r=j;
      int y=v[j],x=u[i];
      int minleft=j==n?n:Lo[y],maxleft=j==n?n:Hi[y];
      int minright=i==0?0:Lo[x]+1,maxright=i==0?0:Hi[x]+1;
      if(i){
        while(l>0&&l-1!=j&&minleft<=hi[l-1][i]+i&&maxleft>=lo[l-1][i]+i){
           if(j<n&&edges&&relation(j,j+1,l-1,l))break;
           l--;
        }
        if(l==0&&minleft<=i&&i<=maxleft)l=-1;
      }else l=-1;
      if(j<n){
        while(r<n&&r!=i-1&&minright<=hi[j][r+1]+j&&maxright>=lo[j][r+1]+j){
           if(i&&edges&&relation(r,r+1,i-1,i))break;
           r++;
        }
        if(r==n&&minright<=j&&j<=maxright)r=n+1;
      }else r=n+1;
      ll[i][j]=l;hh[i][j]=r;
   }
}
inline int gap(int x,int y){
 int a=y<=n?lcut[y]:-1,b=x>=0?rcut[x]:n+1;
 if(a>x||b<y)return 1+(a>x&&b<y&&a>b);
 if(y>n||x<0||inc[x]<0||out[y]<0)return 0;
 int u0=inc[x],v0=out[y];
 // Actual shift of the entire [x,y) must also allow the two exterior adjacent tasks.
 int rr=max(lo[x][y],max(u0?Lo[u[u0]]+1-x:-x,v0<n?Lo[v[v0]]-y:n-y));
 int ss=min(hi[x][y],min(u0?Hi[u[u0]]+1-x:-x,v0<n?Hi[v[v0]]-y:n-y));
 return rr>ss;
}
int needed=0;
int lefts[L],rights[L];
inline bool update(int t,int x,int y){
 int p=prevs[x],q=nexts[x],l,r;
 if(x<y){l=x;r=q;while(r<y){l=r;r=nexts[r];}}
 else{r=x;l=p;while(l>y){r=l;l=prevs[l];}}
 bool same=r==x;
 int d=needed-gap(p,x)-(same?0:gap(l,r));
 out[x]=y;lcut[x]=ll[x][y];
 inc[y]=x;rcut[y]=hh[x][y];lcut[y]=-1;out[y]=-1;
 prevs[y]=l;nexts[y]=r;
 if(l>=0)nexts[l]=y;
 if(r<=n)prevs[r]=y;
 d+=gap(l,y)+gap(y,r)+(same?0:gap(p,x));
 lefts[t]=needed;needed=d;return d<=targetLen-t-1;
}
inline void rollback(int t,int x,int y){
 int l=prevs[y],r=nexts[y];
 if(l>=0)nexts[l]=r;
 if(r<=n)prevs[r]=l;
 out[x]=-1;lcut[x]=-1;needed=lefts[t];
}
void initialize(){
 prep();demand();
 double mx=0;
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
   Link f=arc[u[i]][v[j]]-arc[u[i]][v[i]];
   dl[i][j]=f;I64 w=500000LL*f.gain-I64(H)*f.risk;
   if(i==j||!testonly&&!allowed(u[i],v[j]))w=minusInf;
   a[i][j]=w;
   temp[i][j]=w==minusInf?0.:exp(clamp(w/3.6e9,-80.,80.));
 }
 // Coordinate balancing provides integer vertex potentials only.
 // Independent of their values, all directed cycle scores are invariant.
 for(int step=0;step<9;step++)for(int i=0;i<=n;i++){
    double r=0,s=0;
    for(int j=0;j<=n;j++){r+=temp[i][j];s+=temp[j][i];}
    if(min(r,s)<1.e-30)continue;
    double k=sqrt(s/r);k=clamp(k,.04,25.);
    pot[i]+=llround(3.6e9*log(k));
    for(int j=0;j<=n;j++){temp[i][j]*=k;temp[j][i]/=k;}
 }
 for(int i=0;i<=n;i++){
   num[i]=0;
   for(int j=0;j<=n;j++){
     if(a[i][j]!=minusInf){
       a[i][j]+=pot[i]-pot[j];success[i][num[i]++]=j;
     }
     z[1][i][j]=a[i][j];
   }
   sort(success[i],success[i]+num[i],[&](int x,int y){return a[i][x]>a[i][y];});
 }
}
void suffix(int h){
 for(int i=0;i<=n;i++){
    if(!testonly&&sec()>deadline){stop=true;return;}
    I64*__restrict cur=z[h][i];fill(cur,cur+n+1,minusInf);
    for(int t=0;t<num[i];t++){
       int j=success[i][t];I64 w=a[i][j];const I64*__restrict p=z[h-1][j];
       for(int k=0;k<=n;k++)cur[k]=max(cur[k],w+p[k]);
       ++relax;
    }
 }
}
void evaluate(const int*path,int l){
 int m=0;Link d;
 for(int i=0;i<l;i++){mapped[i]=path[(i+1)%l];d=d+dl[path[i]][mapped[i]];}
 #ifdef CERTIFY_K
 if(check(path,mapped,l,d,true))++tot;
#else
 if(check(path,mapped,l,d,testonly))++tot;
#endif
}
void emit(int l,I64 value){
 // Exactly one rotation: the least first marker among strictly admissible ones.
 for(int i=1;i<l;i++)if(rr[i]<rr[0]){
   I64 q=0;bool ok=true;
   for(int j=0;j<l-1;j++){
     q+=a[rr[(i+j)%l]][rr[(i+j+1)%l]];
     if(l*q<=(j+1)*floorQ){ok=false;break;}
   }
   if(ok)return;
 }
 ++posit;
 if(record){
   if(bin[l].size()>=1600000){stop=true;return;}
   Cyc c{};c.l=l;c.val=value;copy_n(rr,l,c.idx);bin[l].push_back(c);
 }else evaluate(rr,l);
}
void recur(int t,I64 value){
 if(!testonly&&timeout())return;
 ++work;int x=rr[t-1],left=targetLen-t;
 if(!left){
   I64 f=value+a[x][endpoint];
   if(f>floorQ){
     if(!record){
       if(prevs[x]<ll[x][endpoint]||nexts[endpoint]>hh[x][endpoint])return;
     }
     emit(t,f);
   }
   return;
 }
 for(int k=0;k<num[x];k++){
   int y=success[x][k];I64 w=value+a[x][y];
   if(targetLen*w<=t*floorQ)break;
   if(vis[y]||w+z[left][y][endpoint]<=floorQ)continue;
   
   if(!record&&!update(t,x,y)){rollback(t,x,y);++rej;continue;}
   rr[t]=y;vis[y]=1;recur(t+1,w);vis[y]=0;
   if(!record)rollback(t,x,y);if(stop)return;
 }
}
void search(int l,I64 f,bool save){
 floorQ=f;targetLen=l;record=save;
 if(save)bin[l].clear();
 long long old=posit,o=work;
 for(int i=0;i<=n;i++){
    endpoint=rr[0]=i;vis[i]=1;
    inc[i]=out[i]=-1;prevs[i]=-1;nexts[i]=n+1;lcut[i]=-1;rcut[i]=n+1;needed=0;recur(1,0);vis[i]=0;if(stop)break;
 }
 if(!testonly)cerr<<" len"<<l<<"="<<(posit-old)<<"/"<<(work-o)<<"/"<<(stop?"partial":"done")<<"@"<<sec();
 verified+=posit-old;
}
I64 top(int l){
 I64 x=0;
 for(int i=0;i<=n;i++)x=max(x,z[l][i][i]);
 return x;
}
void combine(int k,int l){
 sort(bin[k].begin(),bin[k].end());if(k!=l)sort(bin[l].begin(),bin[l].end());
 long long attempts=0;
 int h[K];
 for(size_t i=0;i<bin[k].size();i++){
   Cyc&x=bin[k][i];
   for(size_t j=k==l?i+1:0;j<bin[l].size();j++){
     Cyc&y=bin[l][j];if(y.val+x.val<=0)break;
     if(timeout())return;
     Link d;for(int r=0;r<k;r++){h[r]=x.idx[r];mapped[r]=x.idx[(r+1)%k];d=d+dl[h[r]][mapped[r]];}
     for(int r=0;r<l;r++){h[k+r]=y.idx[r];mapped[k+r]=y.idx[(r+1)%l];d=d+dl[h[k+r]][mapped[k+r]];}
     ++attempts;if(check(h,mapped,k+l,d))++tot;
   }
 }
 cerr<<" pair"<<k<<l<<"="<<attempts<<"@"<<sec();
}
void initself(){
 for(int l=2;l<=min(8,n+1);l++){
   suffix(l);I64 th=l%2?0:-top(l);long long prior=posit;
   bool tst=l%2==0;search(l,th,tst);
   Seq y(n+1);iota(y.begin(),y.end(),0);long long count=0;
   do{
     if(y[0]==*min_element(y.begin(),y.begin()+l)&&is_sorted(y.begin()+l,y.end())){
       I64 t=0;
       for(int i=0;i<l;i++)t+=a[y[i]][y[(i+1)%l]];
       if(t>th){
         if(tst)++count;
         else{
           Seq b;int map[N];iota(map,map+n+1,0);
           for(int i=0;i<l;i++)map[y[i]]=y[(i+1)%l];
           int k=0;
           while(k<=n&&map[k]<n&&int(b.size())<n){b.push_back(order[map[k]]);k=map[k]+1;}
           if(map[k]==n&&eval(b).bill<=capB)++count;
         }
       }
     }
   }while(next_permutation(y.begin(),y.end()));
   if(tst?posit-prior!=count:tot!=count){cerr<<" k="<<l<<" count="<<count<<" actual="<<tot;abort();}tot=0;
 }
}
void run(){
 initialize();best=order;win=base;gain=0;
 if(testonly){initself();cerr<<" verified="<<verified<<" positive="<<posit;return;}
 if(!flat){cerr<<" nonflat";return;}
 for(int l=2;l<=11;l++){
   suffix(l);if(stop)break;
   if(l==2){
     search(l,-top(2),true);if(!stop)combine(2,2);
   }else if(l%2)search(l,0,false);
   if(l==5&&!stop){
     search(3,-top(3),true);if(!stop)combine(3,3);
     if(!stop)search(2,-top(4),true);
     if(!stop)search(4,-top(2),true);
     if(!stop)combine(2,4);
   }
   if(stop)break;
 }
 if(gain>0){base=win;order=best;}
 cerr<<" runtime_limit="<<stop<<" feasible="<<tot<<" checked="<<checked<<" geo="<<good<<" work="<<work<<" positive="<<posit<<" rejects="<<rej<<" moved="<<moved;
}
}
#ifndef CERTIFY_K
int main(int argc,char**argv){
 using namespace eject;
 AstraTextReader in;if(argc!=3||!in.load()||!in.finish())return 2;
 order.resize(n);ifstream source(argv[1]);for(int&i:order){source>>i;--i;}
 base=eval(order);if(base.bill>capB)return 3;
 long double orig=utility(base);
 deadline=atof(argv[2]);rot::testonly=string(argv[2])=="test";rot::run();
 for(int i:order)cout<<i+1<<" ";cout<<"\n";
 cerr<<fixed<<setprecision(12)<<" initial="<<orig<<" final="<<utility(base)<<" change="<<(utility(base)-orig)<<" t="<<sec()<<"\n";
}

#endif
