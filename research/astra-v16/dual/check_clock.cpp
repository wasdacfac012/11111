// Independent exact integer Held-Karp recurrence in original units.
// All generated instances are unconstrained except a finite nonbinding budget.
#define main bound_entry
#include "cert.cpp"
#undef main
namespace test {
using namespace routing;
Z objective(Sol s,int H){
  return Z(500000)*capB*s.arcs.gain-Z(H)*(Z(500000)*s.bill+Z(capB)*s.arcs.risk);
}
pair<Z,Seq> max_tangent(int H){
  int N=1<<n;
  vector<L> length(N);
  vector<Z> dp(n*N,-(Z(1)<<116));
  vector<int> last(n*N,-1);
  for(int mask=1;mask<N;++mask){
    int b=__builtin_ctz(mask);
    length[mask]=length[mask^(1<<b)]+job[b].tok;
    for(int bits=mask;bits;bits&=bits-1){
      int j=__builtin_ctz(bits),old=mask^(1<<j),r=mask*n+j;
      if(!old){dp[r]=-Z(500000)*H*fixedBill;continue;}
      for(int v=old;v;v&=v-1){
         int i=__builtin_ctz(v);
         Z y=dp[n*old+i]+objective({job[j].fee*length[old],arc[i][j]},H);
         if(y>dp[r])dp[r]=y,last[r]=i;
      }
    }
  }
  int mask=N-1,k=max_element(dp.end()-n,dp.end())-(dp.end()-n);
  Z best=dp[mask*n+k];
  Seq order;
  while(mask){
    order.push_back(k);int i=last[mask*n+k];mask^=1<<k;k=i;
  }
  reverse(order.begin(),order.end());
  assert(objective(eval(order),H)==best);
  return {best,order};
}
long long perm=0,closed=0,queries=0,nodes=0,over=0;
int main_test(){
  mt19937 rng(526911);
  for(int trial=0;trial<164;++trial){
    n=trial<140?2+trial%7:11+trial%4;
    Q=n*50000;fixedBill=123456789;capB=500000000000LL;
    for(int i=0;i<=n;++i){
      preds[i].reset();Lo[i]=0;Hi[i]=n-1;
      for(int j=0;j<=n;++j){
         arc[i][j]=(i==n||j==n||i==j)?Link{}:Link{int(rng()%100001),int(rng()%1001)};
      }
      if(i==n){job[i]={};continue;}
      job[i].fee=100+rng()%9000;
      job[i].tok=trial%3?int(rng()%50001):4*job[i].fee;
      if(trial%5==0&&i==0)job[i].tok=0;
    }
    Seq p(n);iota(p.begin(),p.end(),0);shuffle(p.begin(),p.end(),rng);
    if(n>8||trial%2){
      for(int r=0;r<2;++r)p=max_tangent(Q+eval(p).arcs.gain).second;
    }
    auto v=eval(p);int H=Q+v.arcs.gain;
    auto exact=max_tangent(H).first;
    if(n<=8){
      Seq a(n);iota(a.begin(),a.end(),0);Z mx=-(Z(1)<<115);
      do{
         Sol f{fixedBill,{}};
         for(int i=0;i<n;++i){
           if(i)f.arcs=f.arcs+arc[a[i-1]][a[i]];
           for(int j=0;j<i;++j)f.bill+=job[a[j]].tok*job[a[i]].fee;
         }
         ++perm;mx=max(mx,objective(f,H));
      }while(next_permutation(a.begin(),a.end()));
      assert(mx==exact);
    }
    L corr=0,prior=0;
    for(int i=0;i<n;++i){job[i].tok+=4*job[i].fee;corr+=4*prior*job[i].fee;prior+=job[i].fee;}
    c=Cost{};c.build(0,0,M,H,1);c.C-=corr;
    for(int i=0;i<n;++i)job[i].tok-=4*job[i].fee;
    int unit=*min_element(c.O,c.O+n);
    int step=max(1,int(unit/(1+trial%4)));
    VL price(n);for(auto &l:price)l=L(rng()%50000001)-25000000;
    // Longer cases use row/column maxima to prevent profitable short
    // cycles in the walk relaxation. The bound is valid for any prices.
    if(n>=11)for(int i=0;i<n;++i){
       L from=0,to=0;
       for(int j=0;j<n;++j){from=max(from,c.arcBenefit(i,j));to=max(to,c.arcBenefit(j,i));}
       price[i]+=(from+to)/2;
    }
    Z den=Z(500000)*H*capB;
    for(int r=0;r<2;++r){
       auto w=make_unique<Walk>();w->rev=r;w->init(step,n-1,H);
       w->prices=price; w->path.resize(n);w->sparse.resize(n*(w->K+1));
       L root=w->verify(price);
       assert(exact*T<=den*root);
       w->ref=v;w->proof=true;
       w->goal=downward(Z(T)*v.arcs.gain,H)-20000LL*v.arcs.risk-upward(Z(T)*v.bill,capB);
       if(n>=11&&exact>objective(v,H))w->goal=L(exact*T/den)-1;
       w->limit=5000000;
       L top=w->branch(n,n,0,0,accumulate(price.begin(),price.end(),0LL)-downward(Z(T)*c.C,capB),{});
       if(!w->done||top*den<exact*T){ cerr<<"failed trial "<<trial<<" n "<<n<<" ready "<<w->done<<" nodes "<<w->nodes<<" rev "<<r<<" exact "<<(long double)exact*T/den<<" top "<<top<<endl;return 1;}
       assert(bool(w->exceeded)==(exact>objective(v,H)));
       ++queries;nodes+=w->nodes;
       if(w->exceeded)++over;else ++closed;
    }
  }
  cout<<"PASS cases 164 exact_DP 164 full_permutations "<<perm<<" orientation_checks "<<queries<<" nodes "<<nodes<<" closed "<<closed<<" positive_tangent "<<over<<"\n";
  return 0;
}
}
int main(){return test::main_test();}
