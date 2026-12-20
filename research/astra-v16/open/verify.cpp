#include "io.hpp"
#include "gap.hpp"
using namespace routing;
using gap16::Gap;
int main(){
  mt19937 gen(872413);
  long long perms=0,moves=0,feasible=0,cases=0,exact=0;
  for(int k=0;k<128;k++){
    ++cases;n=4+k%5;fixedBill=1+gen()%100000;Q=5000+gen()%450000;
    for(int i=0;i<n;i++){
      Lo[i]=0;Hi[i]=n-1;job[i]={int(k%6?gen()%50001:0),int(1+gen()%10000)};
      for(int j=0;j<n;j++)arc[i][j]={int(gen()%100001),int(gen()%1001)};
      arc[i][n]={};arc[n][i]={};
    }
    Seq s(n);iota(s.begin(),s.end(),0);
    Seq anchor=s;shuffle(anchor.begin(),anchor.end(),gen);
    capB=eval(anchor).bill+gen()%1001;invB=1./capB;
    auto G=make_unique<Gap>();
    double opt=-1e300;
    do{
      ++perms;auto z=eval(s);
      if(z.bill<=capB){++feasible;opt=max(opt,G->val(z));}
      if(n>6&&s[0]>0)continue;
      Gap::Route x={};x.p[0]=n;copy(s.begin(),s.end(),x.p+1);
      Load S[10]={};for(int i=1;i<=n;i++)S[i]=S[i-1]+job[x.p[i]];
      for(int e=0;e<=n;e++){
        x.e=e;int a=x.p[e],b=x.next(e);
        x.val={z.bill,z.arcs-arc[a][b]};
        for(int l=0;l<=n;l++)for(int r=l+1;r<=n;r++)if(e<l||r<e){
          ++moves;
          int h=x.p[l],j=x.next(l),t=x.p[r],q=x.next(r);
          auto block=S[r]-S[l];I64 diff=l<e?flip(block,S[e]-S[r]):flip(S[l]-S[e],block);
          Sol y{x.val.bill+diff,x.val.arcs+arc[a][j]+arc[t][b]-arc[h][j]-arc[t][q]};
          Gap::Route w;G->apply(x,{0,l,r,y,0,h,q},w);
          assert(w.p[w.e]==h&&w.next(w.e)==q);
          Seq u(w.p+1,w.p+1+n);auto ck=eval(u);auto cl=w.val.arcs+arc[h][q];
          assert(ck.bill==w.val.bill&&cl.gain==ck.arcs.gain&&cl.risk==ck.arcs.risk);
        }
      }
    }while(next_permutation(s.begin(),s.end()));
    auto p=G->improve(anchor,sec()+.5,42);auto a=eval(p);assert(a.bill<=capB&&G->val(a)<=opt+1e-12&&G->val(a)+1e-12>=G->val(eval(anchor)));exact+=fabs(G->val(a)-opt)<1e-12;
  }
  cout<<"cases="<<cases<<" permutations="<<perms<<" feasible="<<feasible<<" checked_moves="<<moves<<" opt_hits="<<exact<<" errors=0\n";
}
