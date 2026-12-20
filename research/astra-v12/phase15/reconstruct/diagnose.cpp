#define main astrajoint_main
#include "../../old/AstraJoint.cpp"
#undef main
#include "../../phase12/chain_pair_budget.hpp"
using namespace routing;
int main(int argc,char**argv){
  AstraTextReader r;if(!r.load()||!r.finish()||argc<2)return 1;
  ifstream f(argv[1]);Seq path(n);for(int& i:path){f>>i;--i;}auto warm=eval(path);assert(warm.bill<=capB);
  int H=Q+warm.arcs.gain;
  chainpair::Model m;m.build();
  int max_active=0,max_overlap=0;L summed=0;
  for(int t=0;t<n;t++){
    int active=0,overlap=0;
    for(int i=0;i<n;i++){if(Lo[i]<=t&&t<Hi[i])active++;if(Lo[i]<=t&&t<=Hi[i])overlap++;}
    summed+=overlap;max_active=max(max_active,active);max_overlap=max(max_overlap,overlap);
  }
  int chainmax=0,dead=0,single=0;long double log10states=0;
  for(auto&s:m.chains){chainmax=max(chainmax,(int)s.size());log10states+=log10l(s.size()+1);single+=s.size()==1;}
  Match A(n+1);int nalive=0,npre=0,nforced=0,nfull=0;
  L lb0=fixedBill,lb1=fixedBill;
  for(int i=0;i<n;i++){
    npre+=preds[i].count();
    for(int j=0;j<n;j++)if(i!=j&&m.hardBefore(i,j))nforced++;
    nfull+=(Lo[i]==0&&Hi[i]==n-1);
    if(Lo[i]==0)A.w[n][i]=0;
    if(Hi[i]==n-1)A.w[i][n]=0;
    for(int j=0;j<i;j++){
      L a=job[i].tok*job[j].fee,b=job[j].tok*job[i].fee;
      lb0+=min(a,b);lb1+=m.hardBefore(i,j)?a:m.hardBefore(j,i)?b:min(a,b);
    }
    for(int j=0;j<n;j++){
      if(i==j||preds[i][j]||(succs[i]&preds[j]).any()||max(Lo[i]+1,Lo[j])>min(Hi[i]+1,Hi[j]))continue;
      ++nalive;
      A.w[i][j]=upward(Z(T)*arc[i][j].gain,H)-(T/500000)*arc[i][j].risk;
    }
  }
  L lb2=m.initialRemaining+fixedBill;assert(lb2<=warm.bill&&lb0<=lb1&&lb1<=lb2);
  A.solve();
  int cycles=0,maxcycle=0,cycle2=0;vector<int> seen(n+1);
  for(int i=0;i<=n;i++)if(!seen[i]){
    int x=i,len=0;
    do{seen[x]=1;len++;x=A.mate[x];}while(x!=i);
    ++cycles;maxcycle=max(maxcycle,len);cycle2+=len==2;
  }
  int overlap=0,freeout=0;L warmarc=0; int last=n;
  for(int i:path){warmarc+=A.w[last][i];overlap+=A.mate[last]==i;last=i;}
  overlap+=A.mate[last]==n;
  double score=100.*H/(Q+100000.*(n-1))*exp(-(double)warm.arcs.risk/500000-(double)warm.bill/capB);
  double gapArc=1.*(A.score-warmarc)/T,gapCharge=1.*(warm.bill-lb2)/capB;
  L U=A.score-downward(Z(T)*lb2,capB);
  cout<<setprecision(14)<<"{\"n\":"<<n<<",\"edges\":"<<edges<<",\"transitive\":"<<npre<<",\"forced\":"<<nforced
   <<",\"width\":"<<m.chains.size()<<",\"singletons\":"<<single<<",\"max_chain\":"<<chainmax<<",\"log10_grid\":"<<log10states
   <<",\"max_active\":"<<max_active<<",\"max_overlap\":"<<max_overlap<<",\"avg_overlap\":"<<1.*summed/n
   <<",\"arcs\":"<<nalive<<",\"arc_density\":"<<1.*nalive/n/(n-1)<<",\"flat\":"<<int(flat)<<",\"free\":"<<int(freeRun)
   <<",\"ap_cycles\":"<<cycles<<",\"ap_max_cycle\":"<<maxcycle<<",\"ap_2cycles\":"<<cycle2<<",\"ap_common\":"<<overlap
   <<",\"bill_smith\":"<<lb0<<",\"bill_forced\":"<<lb1<<",\"bill_pair\":"<<lb2<<",\"bill\":"<<warm.bill<<",\"cap\":"<<capB
   <<",\"log_arc\":"<<gapArc<<",\"log_bill\":"<<gapCharge<<",\"log_budget_slack\":"<<1.*(capB-warm.bill)/capB
   <<",\"witness\":"<<score<<",\"ap_upper\":"<<exact::show(exact::ub(H,U))<<"}\n";
}
