// Independent differential test of entire singleton/fragment rethreading state DP.
// Compile alongside astra_primal.cpp: g++ -O2 -std=c++17 primal_rethread_verify.cpp -o verify_rethread.
#define main astra_primal_hidden_main
#include "astra_primal.cpp"
#undef main
#include <cassert>
int main(){
 using namespace routing;
 using primal::Result; using primal::Neighborhood;
 mt19937 gen(251722);
 long long assignments=0, feasible=0, constraints=0, ledges=0;
 primal::cfg.deadline=300.;
 for(int c=0;c<480;c++){
   const int len=1+c%3;
   n=2+(c*17)%20;
   n=max(n,2*len);
   Q=0;fixedBill=0;
   Seq a(n); iota(a.begin(),a.end(),0);shuffle(a.begin(),a.end(),gen);
   for(int t=0;t<n;t++){
      int u=a[t];job[u]={long(gen()%191),long(gen()%67)+1};
      fixedBill+=job[u].tok+job[u].fee;
      Q+=gen()%100001;
      Lo[u]=c%5==0?0:int(gen()%(t+1));
      Hi[u]=c%5==0?n-1:t+gen()%(n-t);
      preds[u].reset();succs[u].reset();pre[u].clear();post[u].clear();
      arc[u][n]=arc[n][u]={0,0};
      for(int v=0;v<n;v++)arc[u][v]=u==v?Link{}:Link{int(gen()%100001),int(gen()%1001)};
   }
   for(int t=0;t<n;t++)for(int q=t+1;q<n;q++)if(gen()%17<unsigned(c%7)){
       int u=a[t],v=a[q];preds[v].set(u);pre[v].push_back(u);post[u].push_back(v);
   }
   for(int j:a)for(int i:pre[j])preds[j]|=preds[i];
   for(int j:a)for(int i:a)if(preds[j][i])succs[i].set(j);
   auto original=eval(a);
   capB=original.bill+(c%3?0:c%41==0?10000000:100); invB=1./capB;
   Result base{a,original,primal::fit(original)};
   vector<int> ranks, idx(n-len+1);
   iota(idx.begin(),idx.end(),0);
   shuffle(idx.begin(),idx.end(),gen);
   for(int r:idx){
      bool overlap=false;for(int p:ranks)overlap|=abs(r-p)<len;
      if(!overlap) ranks.push_back(r);
      if(ranks.size()==7)break;
   }
   if(ranks.size()<2) continue;
   sort(ranks.begin(),ranks.end());
   int k=ranks.size();
   Seq perm(k);iota(perm.begin(),perm.end(),0);
   vector<double> best(k,-1e100); vector<I64> costs(k,INF);
   I64 minimum=base.sol.bill;
   const double H=max(1,Q+base.sol.arcs.gain),power=(c%15)/5.0;
   do{
      ++assignments;
      Seq b=a;
      for(int j=0;j<k;j++)copy_n(a.begin()+ranks[perm[j]],len,b.begin()+ranks[j]);
      const Sol x=eval(b);
      if(x.bill<=base.sol.bill)minimum=min(minimum,x.bill);
      if(x.bill>capB){constraints++;continue;}
      feasible++;
      const double v=x.arcs.gain/H-x.arcs.risk/500000.0-power*x.bill*invB;
      int last=perm.back();
      if(v>best[last]||(v==best[last]&&x.bill<costs[last])){best[last]=v;costs[last]=x.bill;}
   }while(next_permutation(perm.begin(),perm.end()));
   Neighborhood nb;assert(nb.set(base,ranks,len));Result repaired=base;nb.run(repaired,base,0.,0.,true);
   assert(repaired.sol.bill==minimum);
   // The default DP collapses multiple resource labels by scalarization. An
   // exact comparison against full brute force is valid when no budgets cut.
   if(c%41==0&&c%3==0){
      Neighborhood nb2;assert(nb2.set(base,ranks,len));Result dst=base;nb2.run(dst,base,power);
      for(int j=0;j<k;j++){
        auto state=nb2.dp[nb2.all*k+j];
        if(best[j]==-1e100)assert(state.value==-1e100);
        else {
           assert(abs(state.value-best[j])<1e-12);
           ++ledges;
        }
      }
   }
 }
 cout<<"PASS seeded_cases=480 assignments="<<assignments<<" feasible_in_budget="<<feasible
     <<" constraint_or_budget_rejects="<<constraints<<" scalar_states_unconstrained="<<ledges<<"\n";
}
