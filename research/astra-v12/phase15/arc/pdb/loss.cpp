// Cross-chain pattern databases for the nonnegative residual of the
// commodity AP + pair-path dual. No omissions in the real arc alphabet.
#define FLOW_LIB
#include "../flow.cpp"
#undef main
namespace loss3 {
using namespace arcflow;
constexpr L Huge=1LL<<50;
int d=0;L reduced[Max][Max];
int low[Max][Max][15];
vector<VL> residual[Max];
vector<int> outs[Max],ins[Max];
long long vol=0,probes=0,nsets=0,skipped=0;
void prepare(Match&ap){
 for(int i=0;i<n;i++)residual[i].resize(K);
 for(int a=0;a<K;a++)for(int b=0;b<K;b++)if(a!=b){
    Path z(a,b);z.prepare();
    for(int r=0;r<z.m;r++){
       int i=C.chains[a][r];auto&v=residual[i][b];v.resize(z.s,Huge);
       for(int x=0;x<z.s;x++){
         L c=score(i,b,x),p=z.suffix[r*z.s+x],q=z.suffix[(r+1)*z.s+x];
         if(p<=-inf||q<=-inf||c<=-inf)continue;
         v[x]=p-q-c;assert(v[x]>=0);
       }
    }
 }
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
   L &r=reduced[i][j];r=Huge;
   if(ap.w[i][j]==-inf)continue;
   r=-ap.w[i][j]-ap.u[i]-ap.v[j];assert(r>=0);
   outs[i].push_back(j);ins[j].push_back(i);
   for(int b=0;b<K;b++){
     L t=minsum(outP[i][b],inP[j][b]);assert(abs(t)<=2*Limit);
     low[i][j][b]=t;
   }
 }
 for(int i=0;i<=n;i++){
   sort(outs[i].begin(),outs[i].end(),[&](int a,int b){return reduced[i][a]<reduced[i][b];});
   sort(ins[i].begin(),ins[i].end(),[&](int a,int b){return reduced[a][i]<reduced[b][i];});
 }
}
struct Triple{
 int b[3],l[3],str[3],count,mask=0;int prog[3]{};
 inline bool inside(int i)const{return i<n&&(mask>>C.lane[i]&1);}
 inline L loss(int i,int j,L best)const{
   L f=reduced[i][j];if(f>=best)return best;
   for(int h=0;h<count;h++){
     int a=b[h],t=prog[h];if((i<n&&C.lane[i]==a)||(j<n&&C.lane[j]==a))continue;
     L z=outP[i][a][t]+inP[j][a][t];
     if(z>=inf/2)return best;
     f+=d*(z-low[i][j][a]);if(f>=best)return best;
   }
   // If a is an endpoint's own lane and the endpoint is inside this
   // projection, prog[a] is fixed by the transition and costs exactly zero.
   return f;
 }
 inline L out(int i)const{
   L x=Huge;
   for(int j:outs[i]){
     if(reduced[i][j]>=x)break;
     if(!inside(j)){probes++;x=loss(i,j,x);}
   }
   return x;
 }
 inline L in(int j)const{
   L x=Huge;
   for(int i:ins[j]){
     if(reduced[i][j]>=x)break;
     if(!inside(i)){probes++;x=loss(i,j,x);}
   }
   return x;
 }
 L solve(int a,int c,int e){
    int size=1;count=0;int rem=n;
    for(int j:{a,c,e})if(j<K){
      mask|=1<<j;b[count]=j;l[count]=C.chains[j].size();rem-=l[count];
      str[count]=size;size*=l[count]+1;count++;
    }
    if(!count)return 0;
    if(size>3000000){skipped++;return 0;}
    nsets++;vol+=size;
    vector<array<L,3>> dp(size,array<L,3>{Huge,Huge,Huge});
    for(int idx=0;idx<size;idx++){
      int last[3]{},rank=0;L ext=idx?Huge:0;
      for(int h=0;h<count;h++){
        rank+=prog[h]=idx/str[h]%(l[h]+1);
      }
      for(int h=0;h<count;h++)if(dp[idx][h]<Huge){
         last[h]=C.chains[b[h]][prog[h]-1];
         ext=min(ext,dp[idx][h]+out(last[h]));
      }
      if(idx+1==size){
         if(ext>=Huge)throw logic_error("no terminal");
         return ext;
      }
      for(int r=0;r<count;r++)if(prog[r]<l[r]){
        int j=C.chains[b[r]][prog[r]];
        if(rank>Hi[j]||rank+rem<Lo[j])continue;
        L z=0;
        for(int s=0;s<count;s++)if(s!=r)z+=residual[j][b[s]][prog[s]];
        if(z>=Huge)continue;
        L best=ext>=Huge?Huge:ext+in(j);
        for(int h=0;h<count;h++)if(dp[idx][h]<best&&dp[idx][h]<Huge){
           best=min(best,dp[idx][h]+2*loss(last[h],j,Huge));
        }
        if(best<Huge)dp[idx+str[r]][r]=min(Huge,best+2*d*z);
      }
    }
    throw logic_error("size");
 }
};
int run(int argc,char**argv){
 AstraTextReader rd;if(!rd.load()||!rd.finish())return 2;
 int passes=argc>1?stoi(argv[1]):2;
 H=Q+65000*(n-1);
 Seq ref;Sol refsol{};
 if(argc>2&&string(argv[2])!="-"){
   ifstream f(argv[2]);ref.resize(n);for(int&i:ref){f>>i;--i;}
   refsol=eval(ref);if(refsol.bill>capB)return 2;H=Q+refsol.arcs.gain;
 }
 if(H<10000)return 3;Match ap(n+1);build(ap);
 if(K>15)return 3;
 if(argc>3){
   ifstream in(argv[3]);int m,k,h,mu;L fb,aa,ff;
   if(!(in>>m>>k>>h>>mu>>fb>>aa>>ff)||m!=n||k!=K||mu!=mult||fb!=base)throw logic_error("wrong price dump");
   H=h;
   for(auto&lane:C.chains){int l;in>>l;if(l!=int(lane.size()))throw logic_error("chain size");for(int x:lane){int q;in>>q;if(x!=q)throw logic_error("chain");}}
   for(int i=0;i<=n;i++){
     int lo,hi;in>>lo>>hi;if(lo!=Lo[i]||hi!=Hi[i])throw logic_error("window");
     for(int b=0;b<K;b++){for(L &x:outP[i][b])in>>x;for(L &x:inP[i][b])in>>x;}
   }
   if(!in||flowBound()!=ff)throw logic_error("flow");
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(raw[i][j]!=-inf){
     raw[i][j]=ap.w[i][j]=i==n||j==n?0:upward(Z(T)*arc[i][j].gain,H)-(T/500000)*arc[i][j].risk;
     for(int b=0;b<K;b++)ap.w[i][j]-=minsum(outP[i][b],inP[j][b]);
   }
   ap.solve();if(ap.score!=aa)throw logic_error("assignment");
 }else for(int t=0;t<passes;t++)sweep(ap,t%2,t/2);
 ap.solve();check(ap);L before=ap.score+flowBound();
 prepare(ap);double prep=sec();
 int m=3;while(m<K)m=2*m+1;d=(m-1)/2;
 L red=0;
 for(int a=1;a<=m;a++)for(int b=a+1;b<=m;b++){
   int c=a^b;if(c>b)red+=Triple{}.solve(a-1,b-1,c-1);
 }
 L after=before-(red+2*d-1)/(2*d);
 if(!ref.empty()){
   auto x=refsol;L truth=downward(Z(T)*x.arcs.gain,H)-T/500000*x.arcs.risk-upward(Z(T)*x.bill,capB);
   if(truth>after)throw logic_error("real path");
 }
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cout<<setprecision(12)<<"{\"n\":"<<n<<",\"k\":"<<K<<",\"h\":"<<H<<",\"before\":"<<before<<",\"after\":"<<after<<",\"red\":"<<red<<",\"divisor\":"<<2*d<<",\"old\":"<<exact::show(exact::ub(H,before))<<",\"new\":"<<exact::show(exact::ub(H,after))<<",\"vol\":"<<vol<<",\"probes\":"<<probes<<",\"groups\":"<<nsets<<",\"skipped\":"<<skipped<<",\"prep\":"<<prep<<",\"sec\":"<<sec()<<",\"rss\":"<<ru.ru_maxrss<<"}\n";
 return 0;
}
}
int main(int ac,char**av){return loss3::run(ac,av);}
