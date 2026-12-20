// Simultaneously choose disjoint directed cuts and an arbitrary fragment permutation.
// Integer supporting-score screen. No whole-instance optimality claim.
#include "eject_base.hpp"
namespace flex {
using namespace eject;
using Wide=__int128_t;
constexpr int J=12;
constexpr Wide omitted=-(Wide(1)<<120);
struct Shape{
 uint8_t s[J],ordered[J],nf[J],first[J],route[J];
 int8_t T[J][J];
};
vector<Shape> pats[J+1];
long long shapes=0,allShapes=0,skips=0,upper=0,tested=0,positives=0,validpos=0,verification=0,domains=0;
int m,low[J],high[J],center[J],cur[J],h[J],rootcol[J];
Load ref[J],dev[N];
I64 mag[N][J],minrow[J][J];
Wide delta[N][N],adj[J][J],bound[N],opt[N],screen[N],rest[J+1],tail[J+1];
Wide HB,VH;
bool verify=false,every=false;
mt19937 gen(1223885);
void patterns(int k){
 if(!pats[k].empty())return;
 Seq p(k-1);iota(p.begin(),p.end(),0);
 do {
  Shape a{};int l=0,i=0;bool der=true;
  int pre[J][J]{},postfix[J][J]{},prefix[J]{};
  prefix[0]=1;postfix[0][0]=1;
  for(int j:p){
    a.route[l++]=j;
    a.s[i]=j;if(i==j)der=false;
    copy_n(prefix,k,pre[j]);
    prefix[j]--;prefix[j+1]++;i=j+1;
    copy_n(prefix,k,postfix[i]);
  }
  copy_n(prefix,k,pre[k-1]);
  a.s[i]=k-1;
  if(!der||i==k-1)continue;
  for(int x=0;x<k;x++)for(int y=0;y<k;y++)a.T[x][y]=pre[x][y]-postfix[x][y];
  for(int x=0;x<k;x++)for(int y=0;y<k;y++)
      if(a.T[x][y]!=-a.T[y][x]||abs(a.T[x][y])>1)abort();
  int seen=0,t=0;
  for(int u=0;u<k;u++)if(!(seen>>u&1)){
     int y=u;do{
        seen|=1<<y;a.ordered[t]=y;
        a.first[t]=u;a.nf[t]=a.s[y]==u;y=a.s[y];t++;
     }while(y!=u);
  }
  pats[k].push_back(a);
 }while(next_permutation(p.begin(),p.end()));
}
void setup(){
 prep();VH=I64(H)*500000;
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
   Link q=arc[u[i]][v[j]]-arc[u[i]][v[i]];dl[i][j]=q;
   delta[i][j]=allowed(u[i],v[j])||verify?Wide(500000LL*q.gain-I64(H)*q.risk)*capB:omitted;
 }
}
void prepare(){
 ++domains;
 for(int i=0;i<m;i++){
  center[i]=(low[i]+high[i])/2;ref[i]=sw[center[i]];
  for(int x=low[i];x<=high[i];x++)dev[x]=sw[x]-ref[i];
 }
 for(int i=0;i<m;i++)for(int j=0;j<m;j++)if(i!=j){
    Wide mx=omitted;
    for(int x=low[i];x<=high[i];x++){
       I64 magmax=0;
       for(int y=low[j];y<=high[j];y++){
          mx=max(mx,delta[x][y]);magmax=max(magmax,abs(flip(dev[y],dev[x])));
       }
       mag[x][j]=magmax;
    }
    adj[i][j]=mx;
 }
}
void accept(Shape&a,Wide Q){
 ++tested;I64 bill=0;Link d;
 Wide trueq=0;
 for(int i=0;i<m;i++){
    int x=cur[i],y=cur[a.s[i]];h[i]=y;
    d=d+dl[x][y];trueq+=delta[x][y];
    if(!flat)for(int j=i+1;j<m;j++)bill+=a.T[i][j]*flip(sw[cur[j]],sw[x]);
 }
 trueq-=VH*bill;
 if(Q<trueq*2)abort();
 if(verify){
   Seq z(order.begin(),order.begin()+cur[0]);
   for(int j=0;j<m-1;j++){
     int i=a.route[j];
     z.insert(z.end(),order.begin()+cur[i],order.begin()+cur[i+1]);
   }
   z.insert(z.end(),order.begin()+cur[m-1],order.end());
   I64 b=fixedBill,o=0;int last=n;Link w;
   for(int i:z){b+=o*job[i].fee;o+=job[i].tok;w=w+arc[last][i];last=i;}
   if(b!=base.bill+bill||w.gain!=base.arcs.gain+d.gain||w.risk!=base.arcs.risk+d.risk)abort();
   ++verification;
 }
 if(trueq<=0)return;
 ++positives;
 if(check(cur,h,m,d))++validpos;
}
void enumerate(Shape&a,int t,Wide q){
 if(!verify&&timeout())return;
 if(t==m){accept(a,q);return;}
 int i=a.ordered[t],j=a.s[i],r=a.first[t];
 for(int x=low[i];x<=high[i];x++){
   Wide z=q+(i==r?0:2*delta[cur[a.ordered[t-1]]][x]);
   if(!every&&z+opt[x]<=0)continue;
   cur[i]=x;z+=bound[x];
   if(a.nf[t]){
     z+=2*delta[x][cur[j]];
     if(!every&&z+rest[t+1]<=0)continue;
   }
   enumerate(a,t+1,z);
   if(stop)return;
 }
}
void solve(Shape&a){
 ++shapes;
 I64 cost=0;int minp=low[0],maxp=high[0];
 Wide fast=0;
 for(int i=0;i<m;i++){
   fast+=adj[i][a.s[i]];
   if(!verify&&adj[i][a.s[i]]==omitted)return;
   if(!flat)for(int j=i+1;j<m;j++)cost+=a.T[i][j]*flip(ref[j],ref[i]);
 }
 if(!every&&flat&&fast<=0)return;
 if(!verify&&!freeRun){
   // The core [high[q],low[q+1]) always moves with fragment q.
   for(int i=0;i<m-1;i++){
     int q=a.route[i],u=high[q],v=low[q+1];
     if(u<v){
       if(minp-high[q]>hi[u][v]||maxp-low[q]<lo[u][v]){++skips;return;}
       if(edges)for(int z=0;z<i;z++){int p=a.route[z];
         if(p>q&&high[p]<low[p+1]&&relation(u,v,high[p],low[p+1])){++skips;return;}
       }
     }
     minp+=low[q+1]-high[q];maxp+=high[q+1]-low[q];
   }
 }
 Wide estimate=2*(fast-VH*cost);
 for(int i=0;i<m;i++){
    Load D;
    if(!flat)for(int j=0;j<m;j++)if(a.T[i][j])D=a.T[i][j]==1?D+ref[j]:D-ref[j];
    I64 mx=LLONG_MIN;
    for(int x=low[i];x<=high[i];x++){
       I64 s=-2*flip(D,dev[x]);
       if(!flat)for(int j=0;j<m;j++)if(a.T[i][j])s+=mag[x][j];
       bound[x]=VH*s;mx=max(mx,s);
    }
    estimate+=VH*mx;
 }
 if(!every&&estimate<=0)return;
 ++upper;rest[m]=0;
 for(int t=m-1;t>=0;t--){
   int i=a.ordered[t],j=a.s[i];Wide tv=omitted;
   for(int x=low[i];x<=high[i];x++){
     Wide mv=omitted;
     for(int y=low[j];y<=high[j];y++)if(delta[x][y]!=omitted){
       mv=max(mv,2*delta[x][y]+(a.nf[t]?rest[t+1]:opt[y]));
     }
     opt[x]=bound[x]+mv;tv=max(tv,opt[x]);
   }
   rest[t]=tv;
 }
 if(!every&&rest[0]-2*VH*cost<=0)return;
 enumerate(a,0,-2*VH*cost);
}
void domain(){
 patterns(m);prepare();allShapes+=pats[m].size();
 for(Shape&a:pats[m]){
   solve(a);if((shapes&127)==0&&!verify&&sec()>deadline)stop=true;
   if(stop)return;
 }
}
void run(){
 setup();win=base;best=order;gain=0;
 if(verify){
    for(m=3;m<=min(8,n+1);m++){
       for(int i=0;i<m;i++){low[i]=(n+1)*i/m;high[i]=(n+1)*(i+1)/m-1;}
       every=true;long long prior=positives;domain();long long count=positives-prior;prior=positives;
       every=false;domain();if(positives-prior!=count)abort();
    }
 }else{
   int run=0;
   while(!stop&&sec()<deadline){
     m=min(n+1,5+int(gen()%5));
     int d=max(1,min((n+1)/m,int(4+gen()%29)));
     int len=m*d;
     if(gen()%3==0)len=n+1;
     int first=gen()%(n-len+2);
     for(int i=0;i<m;i++){low[i]=first+len*i/m;high[i]=min(first+len*(i+1)/m-1,low[i]+d-1);}
     domain();
     if(gain>0){
       ++found;order=best;base=win;
       cerr<<" change_k="<<m<<"/"<<gain;gain=0;setup();
     }
     ++run;
   }
 }
 cerr<<" domains="<<domains<<" patterns="<<shapes<<" skipped="<<skips<<" screened="<<upper<<" tested="<<tested<<" positive="<<positives<<" feasible_pos="<<validpos<<" verified="<<verification;
}
}
int main(int argc,char**argv){
 using namespace eject;
 AstraTextReader in;if(argc!=3||!in.load()||!in.finish())return 2;
 order.resize(n);ifstream source(argv[1]);for(int&i:order){source>>i;--i;}
 base=eval(order);if(base.bill>capB)return 3;
 long double orig=utility(base);
 deadline=atof(argv[2]);flex::verify=string(argv[2])=="test";if(n>=2)flex::run();
 for(int i:order)cout<<i+1<<" ";cout<<"\n";
 cerr<<fixed<<setprecision(12)<<" initial="<<orig<<" final="<<utility(base)<<" change="<<(utility(base)-orig)<<" t="<<sec()<<"\n";
}
