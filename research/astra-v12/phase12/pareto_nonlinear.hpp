#ifndef ASTRA_PARETO_NONLINEAR_HPP
#define ASTRA_PARETO_NONLINEAR_HPP
#include <vector>
#include <cstdint>
#include <algorithm>
#include <stdexcept>
#include <limits>
namespace astra_nonlinear {
using I=__int128_t;
using L=std::int64_t;
struct Cut { L H, val; };
// Each val/scale is an independently certified upper bound for
// (X-Q)/H - R/500000 - C/B over the same node's feasible completions.
// H>0, X is integer in [lo,hi], den is the score denominator.
template<class Eval>
L one(const Cut& c,L Q,L den,L scale,L lo,L hi,Eval eval){
   if(c.H<=0||den<=0||scale<=0||lo>hi||lo<0||hi>den)throw std::invalid_argument("bound domain");
   if(hi==0)return 0;
   L x=std::clamp(c.H,lo,hi);
   // c.H>0 hence x>0 unless hi==0 already handled.
   return eval(x,den,I(scale)*(Q-x)+I(c.H)*c.val,I(scale)*c.H);
}
inline I floor_signed(I n,I d){
  if(d<0)n=-n,d=-d;
  return n/d-(n%d<0);
}
// Exact integer candidate set; no floating point breakpoints. Eval must
// return a directed upper endpoint for 100*x/den*exp(num/divisor).
// Assumes original task bounds H<=1e8, |val|<=~1e16, scale<=1e10,
// sufficient to avoid signed 128-bit multiplication overflow here.
template<class Eval>
L envelope(const std::vector<Cut>& cuts,L Q,L den,L scale,L lo,L hi,Eval eval){
   if(cuts.empty()||lo>hi||lo<0||hi>den)throw std::invalid_argument("bounds");
   if(hi==0)return 0;
   std::vector<L> x{lo,hi};
   L independent=std::numeric_limits<L>::max();
   for(auto c:cuts){
      if(c.H<=0||c.H>100000000||I(c.val)<-I(10000000000000000LL)||I(c.val)>I(10000000000000000LL))
         throw std::invalid_argument("cut coefficient range");
      x.push_back(std::clamp(c.H,lo,hi));
      independent=std::min(independent,one(c,Q,den,scale,lo,hi,eval));
   }
   for(int i=0;i<(int)cuts.size();++i)for(int j=0;j<i;++j){
      auto a=cuts[i],b=cuts[j];
      if(a.H==b.H)continue;
      // Intersection X = Q + (val_a-val_b)*Ha*Hb/[scale*(Hb-Ha)].
      I v=I(Q)+floor_signed((I(a.val)-b.val)*a.H*b.H,I(scale)*(b.H-a.H));
      if(v>=lo&&v<=hi)x.push_back(L(v));
      if(v+1>=lo&&v+1<=hi)x.push_back(L(v+1));
   }
   std::sort(x.begin(),x.end());x.erase(std::unique(x.begin(),x.end()),x.end());
   L top=0;
   for(L g:x)if(g>0){
      L u=std::numeric_limits<L>::max();
      for(auto c:cuts)u=std::min(u,eval(g,den,I(scale)*(Q-g)+I(c.H)*c.val,I(scale)*c.H));
      top=std::max(top,u);
   }
   return std::min(top,independent);
}
}
#endif
