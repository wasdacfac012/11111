// Prefix sets with at most two floating intervals in the incumbent block order.
// 64-bit mask is a representation, not the size of the state array.
#include "eject_base.hpp"
namespace islands {
using namespace eject;
using Word=unsigned long long;
using Val=__int128_t;
constexpr Val Low=-(Val(1)<<110);
constexpr int F=42;  // C(43,5) < 1e6
constexpr int Zmax=5*962598+(12341+43)*F+2;
alignas(64) Val value[Zmax];
unsigned char back[Zmax];
int mark[980000],gen=0; 
int nc[F+2][7],m,shift0,shift1,Beg,End,Left,Right,source,sink;
int b[F+1],dur[F+1],lower[F],upper[F],ndur[3][65536],phase;
long long tok[F+1],fee[F+1],ntok[3][65536],baseO,Hh;
Val pay[F+1][F+1],factor;
Word pred[F],succ[F];
long long states=0,updates=0,terms=0,runs=0,passes=0;
Val rootval;bool interrupted=false;
double limit;
inline int lsb(Word v){return __builtin_ctzll(v);}
inline Word bit(int i){return 1ULL<<i;}
struct Loc{int id,off; Word tails;};
inline Loc locate(Word mask) {
  Word edge=(mask^(mask<<1)^1ULL);
  int i=lsb(edge);edge&=edge-1;
  if(!edge)return {i,i*m,mask};
  int j=lsb(edge);edge&=edge-1;
  int k=lsb(edge);edge&=edge-1;
  int id=i+nc[j][2]+nc[k][3]+shift0;
  if(!edge)return {id,id*m,mask};
  int l=lsb(edge);edge&=edge-1;
  int h=lsb(edge);
  int r=id-shift0+nc[l][4]+nc[h][5];
  Word tails=(i?bit(i-1):0)|bit(j)|bit(k-1)|bit(l)|bit(h-1);
  return {shift1+r,shift1*m+5*r,tails};
}
inline int length(Word u){ return ndur[0][u&65535]+ndur[1][(u>>16)&65535]+ndur[2][u>>32];}
inline long long mass(Word u){return ntok[0][u&65535]+ntok[1][(u>>16)&65535]+ntok[2][u>>32];}
inline int nth(Word mask,int index){return __builtin_popcountll(mask&(bit(index)-1));}
inline Val best(Word mask,Loc current,int last,int& arg){
  Val result=Low; int p=current.off;
  for(Word active=current.tails;active;active&=active-1,p++){
    int prev=lsb(active);
    Val w=value[p];
    if(w==Low)continue;
    ++updates;
    w+=pay[prev][last];
    if(w>result)result=w,arg=prev;
  }
  return result;
}
void solve(Word mask,Loc z){
  if(mark[z.id]==gen||interrupted)return;
  if(((++states)&4095)==0&&sec()>limit){interrupted=true;return;}
  mark[z.id]=gen;
  int l=length(mask);long long o=mass(mask);
  int p=z.off;
  for(Word x=z.tails;x;x&=x-1,p++){
    int v=lsb(x);
    Word rest=mask^bit(v);
    int start=Beg+l-dur[v];
    value[p]=Low;
    if(start<lower[v]||start>upper[v]||succ[v]&rest||(pred[v]&rest)!=pred[v])continue;
    int arg=m;Val s;
    if(rest){
      Loc k=locate(rest);solve(rest,k);if(interrupted)return;
      s=best(rest,k,v,arg);if(s==Low)continue;
    }else s=pay[m][v];
    ++terms;
    s-=factor*(o-tok[v])*fee[v];
    value[p]=s;back[p]=arg;
  }
}
Val solveGraph(int count,const int*pts,int multiplier=1){
  m=count;Beg=pts[0];End=pts[m];++runs;++gen;
  for(int i=0;i<=m+1;i++){nc[i][0]=1;for(int j=1;j<=5;j++)nc[i][j]=i>=j?nc[i-1][j-1]+nc[i-1][j]:0;}
  shift0=m+1;shift1=shift0+nc[m+1][3];
  if(m>F||shift1+nc[m+1][5]>980000||shift1*m+5*nc[m+1][5]>Zmax)abort();
  for(int i=0;i<=m;i++)b[i]=pts[i];
  for(int i=0;i<m;i++){
    int l=b[i],r=b[i+1];dur[i]=r-l;tok[i]=sw[r].tok-sw[l].tok;fee[i]=sw[r].fee-sw[l].fee;
    lower[i]=lo[l][r]+l;upper[i]=hi[l][r]+l;
    pred[i]=succ[i]=0;
  }
  for(int i=0;i<m;i++)for(int j=i+1;j<m;j++)if(relation(b[i],b[i+1],b[j],b[j+1])){pred[j]|=bit(i);succ[i]|=bit(j);}
  for(int c=0;c<3;c++){
    int maskEnd=1<<clamp(m-16*c,0,16);
    for(int s=1;s<maskEnd;s++){int id=c*16+lsb(s);ndur[c][s]=ndur[c][s&(s-1)]+dur[id];ntok[c][s]=ntok[c][s&(s-1)]+tok[id];}
  }
  Hh=max(1,Q+base.arcs.gain);
  factor=Val(500000)*Hh*multiplier;
  for(int i=0;i<=m;i++)for(int j=0;j<=m;j++){
    int prev=u[(i==m)?Beg:b[i+1]],next=v[(j==m)?End:b[j]];
    Link arc0=arc[prev][next];
    pay[i][j]=(Val(500000)*arc0.gain-Val(Hh)*arc0.risk)*capB;
  }
  Word mask=bit(m)-1;Loc z=locate(mask);
  solve(mask,z);if(interrupted)return Low;
  int last=-1;
  auto mx=best(mask,z,m,last);if(last<0)abort();
  Seq backorder;
  while(mask){
    auto state=locate(mask);int i=state.off+nth(state.tails,last);
    backorder.push_back(last);mask^=bit(last);last=back[i];
  }
  reverse(backorder.begin(),backorder.end());
  Seq p=order;
  int at=Beg;Val verify=0;long long sum=0;
  for(int i:backorder){
    verify+=pay[last][i]-factor*sum*fee[i];sum+=tok[i];last=i;
    for(int j=b[i];j<b[i+1];++j)p[at++]=order[j];
  }
  verify+=pay[last][m]; if(verify!=mx||at!=End)abort();
  Sol v0=eval(p);if(v0.bill==INF)abort();
  if(v0.bill<=capB&&utility(v0)>utility(base)+1.e-13L){order=p;base=v0;++passes;prep();}
  return mx;
}
void run(double time){
  prep();limit=time;
  const int radii[]={32,42,64,92,140,210,360,500};int p[F+1];
  for(int rad:radii){
    int width=min(n,rad),k=min(width,F);
    for(int start=0;start+width<=n;start+=max(1,width/2)){
      if(sec()>=time)return;
      p[0]=start;p[k]=start+width;
      vector<pair<double,int>> cuts;
      for(int j=1;j<width;j++){
        auto a=arc[u[start+j]][v[start+j]];
        double key=a.gain-H*a.risk/500000.;
        cuts.emplace_back(key,start+j);
      }
      if(width>k){nth_element(cuts.begin(),cuts.begin()+k-1,cuts.end());cuts.resize(k-1);}
      for(int j=1;j<k;j++)p[j]=cuts[j-1].second;
      sort(p+1,p+k);
      solveGraph(k,p);
      if(interrupted)return;
    }
    if(width==n)return;
  }
}
void show(Val v){if(v<0){cerr<<"-";v=-v;}string s;do{s+=char('0'+v%10);v/=10;}while(v);reverse(s.begin(),s.end());cerr<<s;}
}
int main(int argc,char**argv){
  using namespace eject;
  if(argc!=3)return 2;
  AstraTextReader in;if(!in.load()||!in.finish())return 2;
  order.resize(n);ifstream source(argv[1]);for(int&i:order){source>>i;--i;}
  base=eval(order);if(base.bill>capB)return 3;
  long double orig=utility(base);
  if(string(argv[2])=="test"){
    if(n>9)return 3;prep();islands::limit=5;
    int a[12];iota(a,a+n+1,0);int k=0;
    for(int i=0;i<=n;i++)if(i%3!=1||i==n)a[k++]=i;
    auto z=islands::solveGraph(k-1,a);cerr<<" best=";islands::show(z);
  }else if(n>=3&&Q+base.arcs.gain>0)islands::run(atof(argv[2]));
  for(int i:order)cout<<i+1<<" ";cout<<"\n";
  cerr<<fixed<<setprecision(12)<<" runs="<<islands::runs<<" states="<<islands::states<<" terms="<<islands::terms<<" updates="<<islands::updates<<" wins="<<islands::passes<<" initial="<<orig<<" final="<<utility(base)<<" change="<<(utility(base)-orig)<<" t="<<sec()<<"\n";
}
