// V15: AP with projected same- and cross-chain consistency, integer price sweeps.
// Build from project root: g++ -O3 -std=c++17 phase15/arc/arc.cpp -o /tmp/p15arc
#define main historical_entrypoint
#include "../../old/AstraJoint.cpp"
#undef main
#include "../../phase12/chain_pair_budget.hpp"
#include <sys/resource.h>
namespace v15arc{
using namespace routing;
chainpair::Model chains;
int k,H,mult=1024;
constexpr int Cells=64000;
L w[Max][Max],price[Max][Max],cx[Cells],cy[Cells],sx[Cells],sy[Cells],x[Cells],y[Cells];
L charge(L b){return downward(Z(T)*mult*min(b,capB),1024*capB);}
L payBase,sumFactor;
struct Factor{
 int a,b;
 VL samea,sameb;
 L mx=-inf;
 Factor(int l,int h):a(l),b(h),samea(chains.chains[l].size()),sameb(chains.chains[h].size()){}
};
vector<Factor> factors;
// Orient a factor so its first chain is swept forward, transposing A and B as needed.
// One backward table including the old bonus on the departure vertex. The new
// prefix is constructed on demand while updating ALL outgoing prices for A.
L sweep(Factor &f,bool swapAB,bool update){
 const Seq &A=chains.chains[swapAB?f.b:f.a],&B=chains.chains[swapAB?f.a:f.b];
 VL &sa=swapAB?f.sameb:f.samea, &sb=swapAB?f.samea:f.sameb;
 int m=A.size(),l=B.size(),stride=l+1,last=(m+1)*stride-1;
 assert(last<Cells);
 L ta[Max],tb[Max];int na[Max],nb[Max];
 ta[0]=tb[0]=0;
 for(int i=0;i<m;i++)ta[i+1]=ta[i]+job[A[i]].tok,na[i]=0;
 for(int j=0;j<l;j++)tb[j+1]=tb[j]+job[B[j]].tok,nb[j]=0;
 for(int i=0;i<m;i++)for(int j=0;j<l;j++){
  if(chains.hardBefore(B[j],A[i]))na[i]=j+1;
  if(chains.hardBefore(A[i],B[j]))nb[j]=i+1;
 }
 for(int i=0;i<=m;i++)for(int j=0;j<=l;j++){
  int t=i+j-1,h=i*stride+j,u=t+n-m-l;
  cx[h]=(i&&na[i-1]<=j&&Lo[A[i-1]]<=u&&Hi[A[i-1]]>=t)?charge(tb[j]*job[A[i-1]].fee):inf;
  cy[h]=(j&&nb[j-1]<=i&&Lo[B[j-1]]<=u&&Hi[B[j-1]]>=t)?charge(ta[i]*job[B[j-1]].fee):inf;
 }
 sx[last]=sy[last]=0;
 auto add=[](L a,L b){return a<=-inf||b<=-inf?-inf:a+b;};
 for(int i=m;i>=0;i--)for(int j=l;j>=0;j--){
  int h=i*stride+j;if(h==last)continue;
  L u=i<m?add(sx[h+stride],-cx[h+stride]):-inf,v=j<l?add(sy[h+1],-cy[h+1]):-inf;
  sx[h]=max(add(u,i?sa[i-1]:0),add(v,i&&j<l?price[A[i-1]][B[j]]:0));
  sy[h]=max(add(v,j?sb[j-1]:0),add(u,j&&i<m?price[B[j-1]][A[i]]:0));
 }
 if(f.mx!=-inf&&f.mx!=sx[0])throw logic_error("stale projection");
 if(sx[0]<=-inf)throw logic_error("unreachable pair");
 f.mx=sx[0];
 if(!update)return f.mx;
 x[0]=y[0]=0;
 for(int i=0;i<=m;i++){
  if(i){
    int p=A[i-1];L base=-inf,same=-inf,cross[Max];
    for(int j=0;j<=l;j++){
      int h=i*stride+j;
      x[h]=add(-cx[h],max(add(x[h-stride],i>1?sa[i-2]:0),add(y[h-stride],j?price[B[j-1]][p]:0)));
      if(h==last)base=max(base,x[h]);
      if(j<l)cross[j]=add(x[h],add(sy[h+1],-cy[h+1])),base=max(base,cross[j]);
      if(i<m)same=max(same,add(x[h],add(sx[h+stride],-cx[h+stride])));
    }
     base=max(base,same);if(base<=-inf)throw logic_error("empty conditional");
    L check=base;
    if(i<m)check=max(check,add(same,sa[i-1]));
    for(int j=0;j<l;j++)check=max(check,add(cross[j],price[p][B[j]]));
    if(check!=f.mx)throw logic_error("row partition");
    auto setPrice=[&](int q,L z,L&lambda){
       if(w[p][q]<=-inf||z<=-inf){lambda=0;return;}
       if(base<z){cerr<<p<<" "<<q<<" "<<i<<" "<<m<<" "<<base<<" "<<z<<" "<<same<<"\n";throw logic_error("bad projection");}
       // Lower clipping is unnecessary. Ceiling preserves safety (possibly a weaker block step).
       lambda=min<L>(base-z,T*(mult/1024+1));
    };
    if(i<m)setPrice(A[i],same,sa[i-1]);
    for(int j=0;j<l;j++)setPrice(B[j],cross[j],price[p][B[j]]);
    f.mx=base;
  }
  if(i)y[i*stride]=-inf;
  for(int j=1;j<=l;j++){
    int h=i*stride+j;
    if(!i)x[h]=-inf;
    y[h]=add(-cy[h],max(add(y[h-1],j>1?sb[j-2]:0),add(x[h-1],i?price[A[i-1]][B[j-1]]:0)));
  }
 }
 if(f.mx!=max(x[last],y[last]))throw logic_error("row verification");
 return f.mx;
}
void initialize(){
 chains.build();k=chains.chains.size();
 L inside=fixedBill;
 for(int a=0;a<k;a++){
   inside+=chains.within[a][0];
   for(int b=a+1;b<k;b++)factors.emplace_back(a,b);
 }
 payBase=charge(inside)-(L(T)*(mult-1024))/1024;
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)w[i][j]=-inf;
 for(int i=0;i<n;i++){
   if(!Lo[i])w[n][i]=0;
   if(Hi[i]==n-1)w[i][n]=0;
   for(int j=0;j<n;j++){
      if(i==j||preds[i][j]||(succs[i]&preds[j]).any()||max(Lo[i]+1,Lo[j])>min(Hi[i]+1,Hi[j]))continue;
      if(chains.lane[i]==chains.lane[j]&&chains.offset[i]+1!=chains.offset[j])continue;
      w[i][j]=upward(Z(T)*arc[i][j].gain,H)-(T/500000)*arc[i][j].risk;
   }
 }
}
L calculate(Match&ap,bool improve,int pass=0){
 sumFactor=0;
 for(auto &f:factors){
   sweep(f,pass%2,improve);
   if(improve)sweep(f,1-pass%2,true);
   sumFactor+=f.mx;
 }
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)ap.w[i][j]=w[i][j]==-inf?-inf:w[i][j]-price[i][j];
 for(auto &f:factors){
   auto sub=[&](int a,VL&lam){auto&C=chains.chains[a];for(size_t i=1;i<C.size();i++) if(w[C[i-1]][C[i]]!=-inf)ap.w[C[i-1]][C[i]]-=lam[i-1];};
   sub(f.a,f.samea);sub(f.b,f.sameb);
 }
 ap.solve();
 return ap.score+sumFactor-payBase;
}
void writeData(string prefix, Match&ap,int top){
 ap.apsp();ofstream out(prefix+".csv");out<<"from,to,loss,raw,lambda,matched\n";
 for(int i=0;i<=n;i++){
   vector<pair<L,int>> rank;
   for(int j=0;j<=n;j++)if(ap.w[i][j]!=-inf&&ap.penalty(i,j)<inf)rank.emplace_back(ap.penalty(i,j),j);
   sort(rank.begin(),rank.end());if(top>0&&int(rank.size())>top)rank.resize(top);
   for(auto [loss,j]:rank)out<<i+1<<','<<j+1<<','<<loss<<','<<w[i][j]<<','<<w[i][j]-ap.w[i][j]<<','<<(ap.mate[i]==j)<<'\n';
 }
 ofstream fac(prefix+".fac");
 fac<<n<<" "<<k<<" "<<H<<" "<<mult<<" "<<payBase<<" "<<sumFactor<<" "<<ap.score<<"\n";
 for(auto &s:chains.chains){fac<<s.size();for(auto i:s)fac<<" "<<i;fac<<"\n";}
 for(int i=0;i<n;i++)fac<<Lo[i]<<" "<<Hi[i]<<"\n";
 for(auto&f:factors){
    fac<<f.a<<" "<<f.b<<" "<<f.mx;
    for(int a:{f.a,f.b}){
       auto &s=chains.chains[a];auto &same=a==f.a?f.samea:f.sameb;
       for(int i=0;i+1<(int)s.size();i++)fac<<" "<<same[i];
       for(int i:s)for(int j:chains.chains[a==f.a?f.b:f.a])fac<<" "<<price[i][j];
    }
    fac<<"\n";
 }
}
int run(int argc,char**argv){
 AstraTextReader input;if(!input.load()||!input.finish()||argc<2)return 2;
 H=Q+65000*(n-1);Sol e;bool anchored=string(argv[1])!="-";
 if(anchored){
   ifstream in(argv[1]);Seq path(n);for(auto&i:path){if(!(in>>i)||i<1||i>n)return 2;--i;}
   e=eval(path);if(e.bill>capB)return 2;
   H=Q+e.arcs.gain;
 }
 if(H<10000)return 3;
 if(argc>2)mult=stoi(argv[2]);
 if(mult<1024||mult>4096)return 3;
 initialize();Match ap(n+1);
 L old=calculate(ap,false),result=calculate(ap,true);
 if(result>old)throw logic_error("nonmonotone");
 if(anchored&&result<downward(Z(T)*e.arcs.gain,H)-T/500000*e.arcs.risk-upward(Z(T)*e.bill,capB))throw logic_error("violated dual");
 if(argc>3&&string(argv[3])!="-")writeData(argv[3],ap,argc>4?stoi(argv[4]):24);
 rusage ru{};getrusage(RUSAGE_SELF,&ru);
 cout<<"{\"n\":"<<n<<",\"width\":"<<k<<",\"H\":"<<H<<",\"mu\":"<<mult<<",\"base\":"<<old<<",\"dual\":"<<result<<",\"base_ub\":"<<exact::show(exact::ub(H,old))<<",\"ub\":"<<exact::show(exact::ub(H,result))<<",\"sec\":"<<sec()<<",\"rss\":"<<ru.ru_maxrss<<"}\n";
 return 0;
}
}
int main(int argc,char**argv){return v15arc::run(argc,argv);}
