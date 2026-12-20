#ifndef ASTRA_PARETO_STAR_BUDGET_HPP
#define ASTRA_PARETO_STAR_BUDGET_HPP
#include "pareto_dynamic_bill.hpp"

// Independent diagnostic implementation of conditional star regret bound.
// O(m^2 log m) per node (not production speed); see proof for incremental
// Fenwick implementation path. Optional row/column price tightening.
namespace astra_pareto {
struct StarBudgetResult { bool feasible=true; L row=0, row_column=0; };
inline StarBudgetResult star_budget(const DynamicPrefixBill& d){
   StarBudgetResult r;
   if(!d.valid){r.feasible=false;return r;}
   const int n=d.n,m=n-d.depth;
   const L inf=1LL<<60;
   if(!m){r.row=r.row_column=d.lower;return r;}
   std::vector<L> column(m,inf),w(m),dif;
   L total=0;
   for(int j=0;j<n;++j)if(d.live[j]){
      int forced=0;L min_diff=0;
      dif.clear();
      for(int i=0;i<n;++i)if(i!=j&&d.live[i]){
         if(d.orient[i][j]==1){++forced;continue;}
         if(d.orient[i][j]==-1)continue;
         L z=d.out[i]*d.price[j]-d.out[j]*d.price[i];
         dif.push_back(z);min_diff+=std::min<L>(0,z);
      }
      std::sort(dif.begin(),dif.end());
      std::vector<L> pre(dif.size()+1,0);
      for(int i=0;i<(int)dif.size();++i)pre[i+1]=pre[i]+dif[i];
      std::fill(w.begin(),w.end(),inf);L rm=inf;
      int l=std::max({0,forced,d.cond[j]-d.depth});
      int h=std::min({m-1,forced+(int)dif.size(),d.hi[j]-d.depth});
      for(int t=l;t<=h;++t){
         w[t]=pre[t-forced]-min_diff;
         rm=std::min(rm,w[t]);
      }
      if(rm==inf){r.feasible=false;return r;}
      total+=rm;
      for(int t=l;t<=h;++t)column[t]=std::min(column[t],w[t]-rm);
   }
   r.row=d.lower+(total+1)/2;
   for(L z:column){if(z==inf){r.feasible=false;return r;}total+=z;}
   r.row_column=d.lower+(total+1)/2;
   return r;
}
}
#endif
