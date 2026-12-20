// V15. Two-lane redistribution by synchronised fronts. Single thread.
// Dev mode args: seconds seed path [startA startB length] (all zero-based).
// Ordinary solver args: seconds seed. Rebuild against phase14/fused.cpp.
#ifdef ZIPPER_WARM_ONLY
#include "reader.hpp"
#else
#define main unused_fused_main
#include "../../phase14/fused.cpp"
#undef main
#endif
namespace ziproute {
using namespace routing;
using Mask=bitset<Max>;using W=__int128_t;
constexpr int K=251;
constexpr W neg=-(W(1)<<122);
constexpr int di[]={2,2,1,1,0,0};
struct State{
 W score;
 int x,y;
 Link gain;
 I64 cost;
 Load a,b;
 Mask onA,usedB;
};
State dp[2][K][6];
int8_t trace[K][K][6];
Seq p;
Sol val; int wins=0,maxMove=0;
long long states=0,extensions=0,transfers=0,calls=0,changed=0;
double raw(Sol v){
 if(v.bill>capB)return -1;
 if(n==1&&Q==0)return 100*exp(-double(v.bill)/capB);
 return 100.*(Q+v.arcs.gain)/(Q+100000LL*(n-1))*exp(-double(v.bill)/capB-v.arcs.risk/500000.);
}
W scalar(Link a,I64 c,int h,int mu){
 return (W(500000)*a.gain-W(h)*a.risk)*capB-W(h)*500000*mu*c;
}
W recorded;
bool eligible(int u,int t){return Lo[u]<=t&&t<=Hi[u];}
bool zipper(int a,int b,int m,int mu){
 if(a<0||m<1||m>=K||b<a+m+1||b+m>n)return false;
 calls++;int h=max(1,Q+val.arcs.gain);
 Load src[2][K];src[0][0]=src[1][0]={};
 for(int i=0;i<m;i++){
   src[0][i+1]=src[0][i]+job[p[a+i]];
   src[1][i+1]=src[1][i]+job[p[b+i]];
 }
 Load mid{};Mask fixedB;
 for(int i=a+m;i<b;i++){mid=mid+job[p[i]];fixedB.set(p[i]);}
 State &s0=dp[0][0][0];s0={};s0.x=a?p[a-1]:n;s0.y=p[b-1];s0.usedB=fixedB;
 for(int i=0;i<a;i++)s0.onA.set(p[i]);
 for(int z=1;z<6;z++)dp[0][0][z].score=neg;
 // At layer t, i and j=2t-i are the two source counters.
 for(int t=1;t<=m;t++){
   int lo=max(0,2*t-m),hi=min(m,2*t);
   for(int i=lo;i<=hi;i++){
     int j=2*t-i;
     int left=i?p[a+i-1]:n,right=j?p[b+j-1]:n;
     // A neutral completion assigns the first m-t available jobs to A.
     // Its joins may be invalid. Only the cross bill is used for ordering.
     int end=min(m,i+m-t);
     Load remA=(src[0][end]-src[0][i])+(src[1][j+(m-t)-(end-i)]-src[1][j]);
     Load remB=(src[0][m]-src[0][i])+(src[1][m]-src[1][j])-remA;
     for(int o=0;o<6;o++){
       int ip=i-di[o], jp=j-(2-di[o]);
       auto&best=dp[t&1][i][o];best.score=neg;
       if(ip<0||jp<0)continue;
       int x=di[o]==2?p[a+i-2]:di[o]==1?left:p[b+j-2];
       int y=di[o]==2?left:right;
       if(o&1)swap(x,y);
       if(!eligible(x,a+t-1)||!eligible(y,b+t-1)||preds[x].test(y))continue;
       if(succs[y].test(x))continue;
       auto X=job[x],Y=job[y];
       int winner=-1;states++;
       for(int k=0;k<6;k++){
         auto &prev=dp[(t-1)&1][ip][k];
         if(prev.score==neg)continue;
         if(edges&&((preds[x]&~prev.onA).any()||(succs[y]&prev.usedB).any()))continue;
         extensions++;
         auto cc=prev.cost+prev.a.tok*X.fee+X.tok*(mid.fee+prev.b.fee)
             +(prev.a.tok+X.tok+mid.tok+prev.b.tok)*Y.fee;
         auto gg=prev.gain+arc[prev.x][x]+arc[prev.y][y];
         auto A=prev.a+X,B=prev.b+Y;
         I64 align=A.tok*(remA.fee+remB.fee)+B.tok*remB.fee+remA.tok*B.fee;
         W sc=scalar(gg,cc+align,h,mu);
         if(sc>best.score){
           winner=k;best.score=sc;best.gain=gg;best.cost=cc;
           best.x=x;best.y=y;best.a=A;best.b=B;
         }
       }
       if(winner>=0){
         trace[t][i][o]=winner;
         if(edges){
           auto&prev=dp[(t-1)&1][ip][winner];
           best.onA=prev.onA;best.onA.set(x);
           best.usedB=prev.usedB;best.usedB.set(y);
         }
       }
     }
   }
 }
 int outA=p[a+m],outB=b+m==n?n:p[b+m];
 double score=raw(val),newScore=score; Seq newp;
 W bestT=neg;
 for(int z=0;z<6;z++){
   auto& st=dp[m&1][m][z];if(st.score==neg)continue;
   Seq q=p;int t=m,i=m,k=z;
   while(t){
     int j=2*t-i,o=k; k=trace[t][i][o];
     int x=di[o]==2?p[a+i-2]:di[o]==1?p[a+i-1]:p[b+j-2];
     int y=di[o]==2?p[a+i-1]:p[b+j-1];
     if(o&1)swap(x,y);
     q[a+t-1]=x;q[b+t-1]=y;
     i-=di[o];--t;
   }
   Sol w=eval(q);
   if(w.bill==INF)throw logic_error("backtrace legality");
   bestT=max(bestT,scalar(w.arcs,w.bill,h,mu));
   if(raw(w)>newScore+1e-12){newScore=raw(w);newp=q;}
   Link expected=st.gain+arc[st.x][outA]+arc[st.y][outB];
   #ifdef ZIPPER_AUDIT
   Load summA{},summB{};I64 cost=0;Link gain{};
   for(int y=0;y<m;y++){
      int x=q[a+y],z=q[b+y];
      cost+=summA.tok*job[x].fee+job[x].tok*(mid.fee+summB.fee)
          +(summA.tok+job[x].tok+mid.tok+summB.tok)*job[z].fee;
      gain=gain+arc[a+y?q[a+y-1]:n][x]+arc[q[b+y-1]][z];
      summA=summA+job[x];summB=summB+job[z];
   }
   if(cost!=st.cost||gain.gain!=st.gain.gain||gain.risk!=st.gain.risk)throw logic_error("state audit");
   #endif
 }
 recorded=bestT;
 if(newp.empty())return false;
 Mask wasA;for(int t=0;t<m;t++)wasA.set(p[a+t]);
 int mov=0;for(int t=0;t<m;t++)mov+=!wasA.test(newp[a+t]);
 maxMove=max(maxMove,mov);transfers+=mov;
 for(int t=0;t<n;t++)changed+=p[t]!=newp[t];
 val=eval(newp);p=move(newp);wins++;return true;
}
string asstr(W w){bool sign=w<0;if(sign)w=-w;string s;do{s+=char('0'+w%10);w/=10;}while(w);if(sign)s+='-';reverse(s.begin(),s.end());return s;}
int run(int argc,char**argv){
 double limit=argc>1?atof(argv[1]):4.0;unsigned long long seed=argc>2?strtoull(argv[2],nullptr,10):15076213;
 AstraTextReader input;if(!input.load()||!input.finish())return 2;
 if(n==1&&Q==0)Q=1;
 if(argc>3){
    ifstream in(argv[3]);int q;while(in>>q)p.push_back(q-1);
 }else{
  #ifndef ZIPPER_WARM_ONLY
    fused_dispatch::selected=fused_dispatch::classify();
    warm_single::mature(max(.05,limit-sec()-.35),seed);
    p=warm_single::champion.p;
  #endif
 }
 val=eval(p);if(val.bill>capB)return 3;
 double before=raw(val),initial=sec();
 mt19937_64 rng(seed);
 if(argc>6)zipper(atoi(argv[4]),atoi(argv[5]),atoi(argv[6]),1);
 else if(n>=5){
   bool tight=val.bill>capB*.998;
   while(sec()<limit-.004){
      int mMin=min(10,(n-1)/2),mMax=min(145,(n-1)/2);
      int m=mMin+rng()%(mMax-mMin+1);
      int a=rng()%(n-2*m);
      int b=a+m+1+rng()%(n-a-2*m);
      if(rng()%2)b=min(b,a+m+1+int(rng()%8));
      int mu=tight&&rng()%2?1<<(1+rng()%9):1;
      zipper(a,b,m,mu);
   }
 }
 cerr<<setprecision(14)<<"{\"before\":"<<before<<",\"after\":"<<raw(val)<<",\"t0\":"<<initial<<",\"wall\":"<<sec()<<",\"wins\":"<<wins<<",\"calls\":"<<calls<<",\"states\":"<<states<<",\"arcs\":"<<extensions<<",\"moved_between_lanes\":"<<transfers<<",\"max_move\":"<<maxMove<<",\"changed\":"<<changed<<",\"last_scalar\":\""<<asstr(recorded)<<"\"}\n";
 for(int i=0;i<n;i++)cout<<p[i]+1<<(i+1==n?'\n':' ');
 return 0;
}
}
int main(int argc,char**argv){return ziproute::run(argc,argv);}
