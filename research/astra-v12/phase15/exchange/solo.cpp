// One contiguous island plus a prefix. All n tasks retained. Strict integer scalar DP.
#include "eject_base.hpp"
namespace solo {
using namespace eject;
using V=__int128_t;
constexpr V neg=-(V(1)<<105);
struct Triple{V x[3];};
struct Hist{unsigned char h[3];};
Triple dp[2][N][N];
Hist trace[20833250]; // C(501,3)
int prev0[N][N],startPrev[N][N],addr[N];
V prefix[2][N],links[N][N],K0,MF;
long long amount[N],fees[N];
int low[N],high[N],runs=0;
long long states=0,updates=0;
V get3(Triple&z,int a,int b,int c,int j,int&arg){
  int u=a?a-1:n;
  V p=z.x[0]+links[u][j],q=z.x[1]+links[b][j],r=z.x[2]+links[c-1][j];
  V v=p; arg=0;
  if(q>v)v=q,arg=1;
  if(r>v)v=r,arg=2;
  return v;
}
V getplain(int t,int j,int&arg){
  if(!t){arg=-1;return 0;}
  V v=neg;for(int i=0;i<t;i++){
    V w=prefix[t&1][i]+links[i][j];
    if(w>v)v=w,arg=i;
  }
  return v;
}
bool solve1(int eta,double limit,V &out){
  ++runs;prep();
  K0=max(1,Q+base.arcs.gain);MF=K0*500000*eta;
  for(int i=0;i<n;i++){
    int z=order[i];fees[i]=job[z].fee;low[i]=Lo[z];high[i]=Hi[z];amount[i]=sw[i].tok;
    for(int j=0;j<n;j++){
      Link a=arc[z][order[j]];
      links[i][j]=(V(500000)*a.gain-K0*a.risk)*capB;
    }
  }
  amount[n]=sw[n].tok;
  int off=0;
  for(int t=1;t<=n;t++){
    if(sec()>limit)return false;
    int l=t-1;addr[t]=off;off+=t*(n-t);
    for(int a=0;a<t;a++){
      V&dst=prefix[t&1][a];dst=neg;
      if(l<low[a]||l>high[a])continue;
      int id=-1;
      V w=a==l?getplain(l,a,id):get3(dp[l&1][1][a],a,a+1,t,a,id);
      if(w<neg/2)continue;
      dst=w-MF*(amount[t]-(amount[a+1]-amount[a]))*fees[a];
      prev0[t][a]=id;
    }
    for(int gap=1;gap<=n-t;gap++){
      int c=t+gap;
      Triple *dest=dp[t&1][gap],*z=dp[l&1][gap+1],*y=dp[l&1][gap];
      Hist* pointer=trace+addr[t]+(gap-1)*t;
      for(int a=0;a<t;a++){
        int b=a+gap;Hist&h=pointer[a];V*cell=dest[a].x;cell[0]=cell[1]=cell[2]=neg;
        if(edges&&relation(a,b,b,c))continue;
        ++states;int id=0;
        long long common=amount[a]-amount[b]+amount[c];
        if(a&&low[a-1]<=l&&high[a-1]>=l){
          V x=get3(z[a-1],a-1,b,c,a-1,id);
          if(x>neg/2){cell[0]=x-MF*(common-(amount[a]-amount[a-1]))*fees[a-1];h.h[0]=id;++updates;}
        }
        if(low[b]<=l&&high[b]>=l){
          V x=b+1==c?getplain(l,b,id):get3(z[a],a,b+1,c,b,id);
          if(x>neg/2){cell[1]=x-MF*(common-(amount[b+1]-amount[b]))*fees[b];if(b+1==c)startPrev[t][b]=id;else h.h[1]=id;++updates;}
        }
        if(b+1<c&&low[c-1]<=l&&high[c-1]>=l){
          V x=get3(y[a],a,b,c-1,c-1,id);
          if(x>neg/2){cell[2]=x-MF*(common-(amount[c]-amount[c-1]))*fees[c-1];h.h[2]=id;++updates;}
        }
      }
    }
  }
  int last=max_element(prefix[n&1],prefix[n&1]+n)-prefix[n&1];out=prefix[n&1][last];
  if(out<neg/2)abort();
  Seq z(n);int gap=0,a=0;
  for(int t=n;t>=1;t--){
    if(!gap){
      z[t-1]=order[last];int p=prev0[t][last];
      if(last<t-1){a=last;gap=1;}
      last=p;
    }else{
      int b=a+gap,c=t+gap;Hist&h=trace[addr[t]+(gap-1)*t+a];
      if(last==0){z[t-1]=order[a-1];last=h.h[0];--a;++gap;}
      else if(last==1){z[t-1]=order[b];if(b+1==c){last=startPrev[t][b];gap=0;}else{last=h.h[1];++gap;}}
      else{z[t-1]=order[c-1];last=h.h[2];}
    }
  }
  auto w=eval(z);
  if(w.bill==INF||out!=((V(500000)*w.arcs.gain-K0*w.arcs.risk)*capB-MF*(w.bill-fixedBill)))abort();
  if(w.bill<=capB&&utility(w)>utility(base)+1.e-13L){order=z;base=w;}
  return true;
}
void show(V v){if(v<0){cerr<<'-';v=-v;}string s;do{s+=char('0'+v%10);v/=10;}while(v);reverse(s.begin(),s.end());cerr<<s;}
}
int main(int argc,char**argv){
  using namespace eject;
  if(argc!=3)return 2;
  AstraTextReader in;if(!in.load()||!in.finish())return 2;
  order.resize(n);ifstream source(argv[1]);for(int&i:order){source>>i;--i;}
  base=eval(order);if(base.bill>capB)return 3;
  long double orig=utility(base);
  solo::V mx;bool complete=solo::solve1(1,string(argv[2])=="test"?5:atof(argv[2]),mx);
  if(complete){cerr<<" best=";solo::show(mx);}
  for(int i:order)cout<<i+1<<" ";cout<<"\n";
  cerr<<fixed<<setprecision(12)<<" complete="<<complete<<" states="<<solo::states<<" updates="<<solo::updates<<" initial="<<orig<<" final="<<utility(base)<<" change="<<(utility(base)-orig)<<" t="<<sec()<<"\n";
}
