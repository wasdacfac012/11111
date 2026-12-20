// All-prefix crossing-width DP with chain-difference transducer. C++17.
// Relative inclusion for cold construction. Cross_WARM_ONLY enables isolated research.
#ifdef CROSS_WARM_ONLY
#include "reader.hpp"
#else
#define main unused_fused_program
#include "../../phase14/fused.cpp"
#undef main
#endif
namespace crossing {
using namespace routing;
using W=__int128_t;using U=uint64_t;
using Mask=bitset<Max>;
constexpr int K=16;
constexpr U signs=0x8888888888888888ULL,origin=0x3333333333333333ULL;
constexpr W neg=-(W(1)<<122);
int k=0,chain[Max],order[Max],C[K][Max],length[K];
Mask reach[Max];int owner[Max];bool done[Max];
bool aug(int i){
 if(done[i])return false;done[i]=true;
 for(int j=0;j<n;j++)if(reach[i][j]&&(owner[j]<0||aug(owner[j]))){owner[j]=i;return true;}
 return false;
}
void makecover(){
 for(int i=0;i<n;i++){
   owner[i]=-1;reach[i]=succs[i];
   for(int j=0;j<n;j++)if(i!=j&&Hi[i]<=Lo[j])reach[i].set(j);
 }
 for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(reach[i][j])reach[i]|=reach[j];
 k=n;
 for(int i=0;i<n;i++){fill(done,done+n,false);if(aug(i))--k;}
 if(k>K)return;
 int nxt[Max];fill(nxt,nxt+n,-1);
 for(int i=0;i<n;i++)if(owner[i]>=0)nxt[owner[i]]=i;
 int a=0;
 for(int i=0;i<n;i++)if(owner[i]<0){
   length[a]=0;
   for(int j=i;j>=0;j=nxt[j]){
      chain[j]=a;order[j]=length[a];C[a][length[a]++]=j;
   }
   ++a;
 }
}
struct Shift{
 U word;
 uint32_t negbits,posbits;
 int8_t d[K];
 bool full;
};
struct Cell{
 W v[K];int last[K];unsigned mask;I64 tokens;
};
struct Map{
 vector<Shift>A;vector<int>tab; vector<int>to;
 int bits=0;int Wd=0;int radius;
 int hash(U w)const{return int((w*0x9e3779b97f4a7c15ULL)>>(64-bits));}
 int lookup(U w)const{int pos=hash(w);while(tab[pos]>=0&&A[tab[pos]].word!=w)pos=(pos+1)&((1<<bits)-1);return tab[pos];}
 void enumerate(int j,int remainPos,int remainNeg,Shift s){
   if(j==k){
    if(remainPos==remainNeg){s.full=remainPos==0; A.push_back(s);}
    return;
   }
   for(int d=-remainNeg;d<=remainPos;d++){
     Shift x=s;x.word+=U(d)<<(4*j);x.d[j]=d;
     if(d<0)x.negbits|=1U<<j;
     if(d>0)x.posbits|=1U<<j;
     enumerate(j+1,remainPos-max(0,d),remainNeg+min(0,d),x);
   }
 }
 bool build(int d){
   radius=d;if(k>K||d<1||d>3)return false;
   if(d==3&&k>10)return false;
   Shift root{};root.word=origin;enumerate(0,d,d,root);
   Wd=A.size();size_t bytes=size_t(Wd)*(n*k+sizeof(Cell)*2+k*k*4+128);
   if(bytes>141UL*1024*1024)return false;
   while((1<<bits)<Wd*4)++bits;
   tab.assign(1<<bits,-1);
   for(int i=0;i<Wd;i++){
    int pos=hash(A[i].word);while(tab[pos]>=0)pos=(pos+1)&((1<<bits)-1);tab[pos]=i;
   }
   to.assign(size_t(Wd)*k*k,-1);
   for(int i=0;i<Wd;i++)for(int c=0;c<k;c++){
     unsigned M=possible(i,c);while(M){
        int a=__builtin_ctz(M);M&=M-1;
        U word=A[i].word+(U(1)<<(4*a))-(U(1)<<(4*c));
        int j=lookup(word);if(j<0)throw logic_error("incorrect offset");
        to[(i*k+c)*k+a]=j;
     }
   }
   return true;
 }
 unsigned possible(int s,int c)const{
    auto&x=A[s];return !x.full||((x.posbits>>c)&1)?(1U<<k)-1:x.negbits|(1U<<c);
 }
};
string asstr(W w){bool sign=w<0;if(sign)w=-w;string s;do{s+=char('0'+w%10);w/=10;}while(w);if(sign)s+='-';reverse(s.begin(),s.end());return s;}
double raw(Sol v){
 if(v.bill>capB)return -1;
 if(n==1&&Q==0)return 100*exp(-double(v.bill)/capB);
 return 100.*(Q+v.arcs.gain)/(Q+100000LL*(n-1))*exp(-double(v.bill)/capB-v.arcs.risk/500000.);
}
W scalar(Sol v,int h,int mu){
 return (W(500000)*v.arcs.gain-W(h)*v.arcs.risk)*capB-W(h)*500000*mu*(v.bill-fixedBill);
}
I64 W0[Max][Max];
int pred[Max][K];
Seq p;Sol val;int wins=0,span=0,moved=0;
long long cells=0,states=0,arcs=0,passes=0;
W firstGain=neg,lastGain=neg;int completed=0;
bool solve(const Map& map,double deadline,int mu){
 int h=max(1,Q+val.arcs.gain),d=map.radius;
 if(sec()>deadline)return false;
 int u[K]={};
 for(int j=0;j<n;j++){
   for(int i=0;i<=n;i++)W0[j][i]=500000LL*arc[i][j].gain-I64(h)*arc[i][j].risk;
   for(int v:pre[j])pred[j][chain[v]]=max(pred[j][chain[v]],1+order[v]);
 }
 int D=map.Wd;unsigned root=map.lookup(origin);
 unique_ptr<unsigned char[]> trace(new unsigned char[size_t(n)*k*D]);
 vector<Cell> F(D),G(D);
 vector<int> active{int(root)},fresh;active.reserve(D);fresh.reserve(D);
 F[root].mask=1;F[root].last[0]=n;F[root].v[0]=0;F[root].tokens=0;
 struct Option{U need;int x;};
 for(int t=0;t<n;t++){
   if(sec()>deadline)return false;
   int c=chain[p[t]];
   Option choices[K][7];unsigned validChains=0;
   for(int a=0;a<k;a++)for(int r=-d;r<=d;r++){
      Option&z=choices[a][r+3];z.x=-1;int ix=u[a]+r;
      if(ix<0||ix>=length[a])continue;
      int x=C[a][ix]; if(Lo[x]>t||Hi[x]<t)continue;
      z.x=x;validChains|=1U<<a;
      U need=0;
      for(int j=0;j<k;j++){
        int v=pred[x][j]-u[j]+3;
        if(v>0)need|=U(min(7,v))<<(4*j);
      }
      z.need=need;
   }
   fresh.clear();cells+=active.size();
   for(int id:active){
      Cell &src=F[id];auto&s=map.A[id];
      unsigned possible=map.possible(id,c)&validChains;
      while(possible){
        int a=__builtin_ctz(possible);possible&=possible-1;
        Option z=choices[a][3+s.d[a]];if(z.x<0||(((s.word|signs)-z.need)&signs)!=signs)continue;
        int x=z.x;auto w=W0[x];W largest=neg;int winner=-1;
        unsigned old=src.mask;arcs+=__builtin_popcount(old);
        while(old){
          int i=__builtin_ctz(old);old&=old-1;
          W candidate=src.v[i]+W(w[src.last[i]])*capB;
          if(candidate>largest){largest=candidate;winner=i;}
        }
        int g=map.to[(id*k+c)*k+a];
        Cell& dst=G[g];if(!dst.mask){fresh.push_back(g);dst.tokens=src.tokens+job[x].tok;}
        dst.mask|=1U<<a;dst.last[a]=x;
        dst.v[a]=largest-W(h)*500000*mu*(src.tokens*job[x].fee);
        trace[(t*D+g)*k+a]=winner;states++;
      }
      src.mask=0;
   }
   active.swap(fresh);F.swap(G);u[c]++;
 }
 if(active.size()!=1||active[0]!=int(root))throw logic_error("no complete center");
 double best=raw(val); Seq bestp;W top=neg;
 unsigned M=F[root].mask;
 while(M){
   int a=__builtin_ctz(M);M&=M-1;
   W target=F[root].v[a];top=max(top,target);
   int cur[K];copy(u,u+k,cur);Seq q(n);int g=root;
   for(int t=n-1;t>=0;t--){
     q[t]=C[a][--cur[a]];
     int b=trace[(t*D+g)*k+a];int c=chain[p[t]];
     g=map.to[(g*k+a)*k+c];a=b;
   }
   auto v=eval(q);
   if(v.bill==INF||target!=scalar(v,h,mu))throw logic_error("score or legality");
   double score=raw(v);
   if(score>best+1e-12){best=score;bestp=move(q);}
 }
 lastGain=top-scalar(val,h,mu);if(!passes)firstGain=lastGain;passes++;
 if(lastGain<0)throw logic_error("identity not covered");
 if(bestp.empty())return false;
 int pos[Max];for(int i=0;i<n;i++)pos[p[i]]=i;
 for(int i=0;i<n;i++){span=max(span,abs(i-pos[bestp[i]]));moved+=p[i]!=bestp[i];}
 wins++;val=eval(bestp);p=move(bestp);return true;
}
int run(int argc,char**argv){
 double limit=argc>1?atof(argv[1]):4.04;unsigned long long seed=argc>2?strtoull(argv[2],nullptr,10):15076213;
 AstraTextReader in;if(!in.load()||!in.finish())return 2;if(n==1&&Q==0)Q=1;
 makecover();
 if(argc>3){ifstream w(argv[3]);int x;while(w>>x)p.push_back(x-1);}
 else{
 #ifndef CROSS_WARM_ONLY
   fused_dispatch::selected=fused_dispatch::classify();
   warm_single::mature(max(.06,limit-sec()-(k<=16&&k>=4?.75:.035)),seed);
   p=warm_single::champion.p;
 #endif
 }
 val=eval(p);if(val.bill>capB)return 3;
 double before=raw(val),initial=sec();int d=argc>4?atoi(argv[4]):2;
 Map map;
 if(map.build(d)){
   while(sec()<limit-.02){
    int save=passes;bool ok=solve(map,limit-.012,1);
    if(!ok||argc>5||save==passes)break;
   }
 }
 cerr<<setprecision(14)<<"{\"before\":"<<before<<",\"after\":"<<raw(val)<<",\"t0\":"<<initial<<",\"wall\":"<<sec()<<",\"wins\":"<<wins<<",\"calls\":"<<passes<<",\"k\":"<<k<<",\"d\":"<<d<<",\"transducer\":"<<map.Wd<<",\"cells\":"<<cells<<",\"states\":"<<states<<",\"arcs\":"<<arcs<<",\"changed\":"<<moved<<",\"span\":"<<span<<",\"first_gain\":\""<<asstr(firstGain)<<"\",\"last_gain\":\""<<asstr(lastGain)<<"\"}\n";
 for(int i=0;i<n;i++)cout<<p[i]+1<<(i+1==n?'\n':' ');
 return 0;
}
}
int main(int argc,char**argv){return crossing::run(argc,argv);}
