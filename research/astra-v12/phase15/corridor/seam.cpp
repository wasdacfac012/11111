// V15 source-order two-path DP. Source items are scanned in incumbent order.
// The restricted set may contain assignments of arbitrarily many remote blocks.
// Standalone research stage; parser and eval from project V14 (reader.hpp).
#include "reader.hpp"
namespace seam {
using namespace routing;using W=__int128_t;
constexpr W neg=-(W(1)<<120);
constexpr int N=501,N2=N*N;
using Mask=bitset<Max>;
struct Label{
 W v;
 I64 ob,pb;
 int size,lo,hi;
 Mask in;
};
struct End{W v;int prev;};
int history[N][3][2][N],closehist[N][N];
End F[N],NF[N];
Seq p;Sol base;int id[N];W M[N][N];
W top=neg,initial=neg;
long long transitions,branches,correct,closures,activePeak;
int changes=0,switched=0,span=0,peakGap=0;
inline int key(int o,int a,int b){return (o*N+a)*N+b;}
inline void decode(int index,int t,int&o,int&u,int&v,int&a,int&h,int&z){
   o=index/N2;u=index%N2/N;v=index%N;
   if(o==0){a=t;h=u;z=v;}
   else if(o==1){a=u;h=t;z=v;}
   else{a=u;h=v?v:t;z=t;}
}
string asstr(W w){bool sign=w<0;if(sign)w=-w;string s;do{s+=char('0'+w%10);w/=10;}while(w);if(sign)s+='-';reverse(s.begin(),s.end());return s;}
double raw(Sol v){
 if(v.bill>capB)return -1;
 return 100.*(Q+v.arcs.gain)/(Q+100000LL*(n-1))*exp(-double(v.bill)/capB-v.arcs.risk/500000.);
}
W scalar(Sol v,int h){return (W(500000)*v.arcs.gain-W(h)*v.arcs.risk)*capB-W(h)*500000*(v.bill-base.bill);}
Seq trace(int tail){
 vector<int>ops(n);
 int attached=tail,open=-1;
 for(int t=n;t>0;--t){
   if(open<0){
     int par=closehist[t][attached];
     if(par<0){ops[t-1]=0;attached=-par-1;}
     else{ops[t-1]=5;open=par;}
   }else{
    int o,u,v,a,h,z;decode(open,t,o,u,v,a,h,z);
    if(o==2&&!v){ops[t-1]=4;attached=a;open=-1;continue;}
    ops[t-1]=o+1;
    if(max(u,v)==t-1){
      int side=u==t-1?0:1,r=side?u:v;
      open=history[t][o][side][r];
    }
   }
 }
 Seq A;deque<int> D;
 for(int i=0;i<n;i++){
    int x=p[i];
    switch(ops[i]){
     case 0:case 1: A.push_back(x);break;
     case 2:D.push_front(x);break;
     case 3:case 4:D.push_back(x);break;
     case 5:A.push_back(x);A.insert(A.end(),D.begin(),D.end());D.clear();break;
    }
 }
 return A;
}
bool execute(double deadline){
 int H=max(1,Q+base.arcs.gain);
 id[0]=n;for(int i=1;i<=n;i++)id[i]=p[i-1];
 for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
  auto e=arc[id[i]][id[j]];M[i][j]=(W(e.gain)*500000-W(H)*e.risk)*capB;
 }
 initial=scalar(base,H);
 unique_ptr<Label[]> vals(new Label[3*N2]);
 for(int i=0;i<3*N2;i++)vals[i].v=neg;
 vector<int> active,fresh;active.reserve(3*N2);fresh.reserve(3*N2);
 F[0].v=0;
 for(int t=1;t<=n;t++){
  if(sec()>deadline)return false;
  int x=id[t];auto X=job[x];int ll=Lo[x]+1,hh=Hi[x]+1;
  for(int i=0;i<=t;i++)NF[i]={neg,-1};
  fresh.clear();activePeak=max(activePeak,(long long)active.size());
  auto attach=[&](int tail,W value,int code){
   if(value>NF[tail].v){NF[tail]={value,code};}
  };
  for(int code:active){
    int o,u,v,a,h,z;decode(code,t-1,o,u,v,a,h,z);
    Label &old=vals[code];
    Label s=old;old.v=neg;
    transitions++;
    auto extend=[&](int next,int nu,int nv,W value,int lo,int hi){
      if(hi<lo||hi<1||max(1,lo)>n-t)return;
      ++branches;
      int j=key(next,nu,nv);auto &target=vals[j];
      if(target.v>=value)return;
      if(target.v==neg)fresh.push_back(j);
      if(j!=code){
        if(max(nu,nv)!=t-1)throw logic_error("invalid switch");
        int side=(nu==t-1)?0:1,r=side?nu:nv;
        history[t][next][side][r]=code;
      }
      target.v=value;target.lo=lo;target.hi=hi;
      target.ob=s.ob;target.pb=s.pb;target.size=s.size;target.in=s.in;
      if(next){target.ob+=X.tok;target.pb+=X.fee;target.size++;target.in.set(x);}
      ++correct;
    };
    // Append to the delayed path at its rear. The displacement of this vertex
    // is exactly the same as that of every previously delayed vertex.
    if(hh>t)extend(2,a,h,s.v+M[z][t],max(s.lo,ll-t),min(s.hi,hh-t));
    if((preds[x]&s.in).any())continue;
    int r=t-s.size; // one-based rank of the current x before B
    W charge=W(H)*500000*(X.tok*s.pb-s.ob*X.fee);
    W q=s.v-charge;
    // x is the unique connector that now makes A x B a finished prefix.
    if(r>=ll&&r<=hh&&s.lo<=1&&s.hi>=1){
       attach(z,q+M[a][t]+M[t][h],code);++closures;
    }
    if(s.hi<=1)continue;
    if(r>=ll&&r<=hh)extend(0,h,z,q+M[a][t],s.lo-1,s.hi-1);
    extend(1,a,z,q+M[t][h],max(s.lo-1,ll-r),min(s.hi-1,hh-r));
  }
  for(int a=0;a<t;a++)if(F[a].v!=neg){
     attach(t,F[a].v+M[a][t],-a-1);
     if(hh>t&&t<n){
        int j=key(2,a,0);auto&newD=vals[j];
        if(newD.v!=neg)throw logic_error("stale singleton");
        newD.v=F[a].v;newD.ob=X.tok;newD.pb=X.fee;newD.size=1;newD.lo=ll-t;newD.hi=hh-t;newD.in.reset();newD.in.set(x);
        fresh.push_back(j);
     }
  }
  active.swap(fresh);
  for(int z=0;z<=t;z++){F[z]=NF[z];closehist[t][z]=NF[z].prev;}
 }
 double best=raw(base);Seq bestq;
 for(int z=1;z<=n;z++)if(F[z].v!=neg){
    top=max(top,F[z].v);
    auto q=trace(z);auto w=eval(q);
    if(w.bill==INF||scalar(w,H)!=F[z].v)throw logic_error("seam backtrace mismatch");
    if(raw(w)>best+1e-12){best=raw(w);bestq=move(q);}
 }
 if(!bestq.empty()){
   int rev[N];for(int j=0;j<n;j++)rev[p[j]]=j;
   Mask A,B;
   for(int j=0;j<n;j++){
     A.set(p[j]);B.set(bestq[j]);peakGap=max(peakGap,int((A&~B).count()));
     changes+=p[j]!=bestq[j];span=max(span,abs(j-rev[bestq[j]]));
     if(j)switched+=rev[bestq[j]]!=1+rev[bestq[j-1]];
   }
   p=move(bestq);
 }
 return true;
}
int run(int argc,char**argv){
 if(argc<4)return 2;
 AstraTextReader in;if(!in.load()||!in.finish())return 2;if(n==1&&Q==0)Q=1;
 ifstream w(argv[3]);int x;while(w>>x)p.push_back(x-1);base=eval(p);if(base.bill>capB)return 3;
 bool ok=execute(atof(argv[1]));Sol best=eval(p);if(best.bill>capB)return 4;
 cerr<<setprecision(14)<<"{\"before\":"<<raw(base)<<",\"after\":"<<raw(best)<<",\"complete\":"<<int(ok)<<",\"wall\":"<<sec()<<",\"wins\":"<<int(changes>0)<<",\"calls\":"<<int(ok)<<",\"peak\":"<<activePeak<<",\"cells\":"<<transitions<<",\"states\":"<<correct<<",\"arcs\":"<<branches<<",\"closures\":"<<closures<<",\"changed\":"<<changes<<",\"novel_arcs\":"<<switched<<",\"cross1\":"<<peakGap<<",\"span\":"<<span<<",\"first_gain\":\""<<asstr(top-initial)<<"\"}\n";
 for(int i=0;i<n;i++)cout<<p[i]+1<<(i+1==n?'\n':' ');return 0;
}
}
int main(int argc,char**argv){return seam::run(argc,argv);}
