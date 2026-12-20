#pragma once
// Exact rank-one unordered-prefix bill extrema, conditioned on known endpoint.
// All task ids in w are zero-based. Cmin/Cmax ignore geometric constraints;
// therefore they are rigorous lower/upper bounds for constrained paths as well.
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <vector>
#include <limits>
namespace group_budget {
using L=long long;using Z=__int128_t;
struct Range{L lo=0,hi=0;};
struct PrefixExtrema{
 int n=0;std::vector<Range> v;
 Range at(int t,int task)const{if(t<1||t>n||task<0||task>=n)throw std::out_of_range("prefix range");return v[t*n+task];}
};
inline L narrow(Z x){if(x<0||x>std::numeric_limits<L>::max())throw std::overflow_error("bill extrema");return L(x);}
// Entire table O(n²) time/output; O(n) scratch. For each prefix t and end i∈S_t:
// fixed + exact cross/suffix interaction + pair min/max among S_t\i + forced i last fee.
inline PrefixExtrema build(const std::vector<int>&w,const std::vector<L>&o,const std::vector<L>&p,L fixed){
 int n=w.size();if(n<1||n>500||(int)o.size()!=n||(int)p.size()!=n||fixed<0)throw std::invalid_argument("bill extrema data");
 std::vector<int>seen(n);for(int i:w)if(i<0||i>=n||seen[i]++)throw std::invalid_argument("bad prefix order");
 for(int i=0;i<n;i++)if(o[i]<0||o[i]>50000||p[i]<1||p[i]>10000)throw std::invalid_argument("task range");
 PrefixExtrema ans;ans.n=n;ans.v.resize((n+1)*n);std::vector<L>sufFee(n+1),sufBill(n+1),incLo(n),incHi(n);
 for(int t=n-1;t>=0;t--){int i=w[t];sufBill[t]=sufBill[t+1]+o[i]*sufFee[t+1];sufFee[t]=sufFee[t+1]+p[i];}
 L prefO=0,mn=0,mx=0;
 for(int t=1;t<=n;t++){int i=w[t-1];prefO+=o[i];for(int s=0;s<t-1;s++){int j=w[s];L a=o[i]*p[j],b=o[j]*p[i];L lo=std::min(a,b),hi=std::max(a,b);mn+=lo;mx+=hi;incLo[i]+=lo;incLo[j]+=lo;incHi[i]+=hi;incHi[j]+=hi;}
  Z constant=Z(fixed)+Z(prefO)*sufFee[t]+sufBill[t];
  for(int s=0;s<t;s++){int j=w[s];Z endpoint=Z(prefO-o[j])*p[j];L lo=narrow(constant+mn-incLo[j]+endpoint),hi=narrow(constant+mx-incHi[j]+endpoint);if(lo>hi)throw std::logic_error("invalid bill extrema");ans.v[t*n+j]={lo,hi};}
 }
 return ans;
}
// For original model budget constant k=T/M*(mu-M), use floor(k*(B-Cmax)/B)
// as safe extra *loss* when Cmax<B. If Cmin>B, class impossible.
// Use signed/unsigned-free int128 exact arithmetic; no upward rounding.
struct Credit{bool infeasible;L extra;};
inline Credit cut(Range c,L B,L mu,L T=10000000000LL,L M=1000000){
 if(c.lo<0||c.lo>c.hi||B<=0||B>1000000000000000LL||M<=0||T<=0||T>10000000000LL||T%M||mu<M||mu>1000000000LL)throw std::invalid_argument("credit input");
 if(c.lo>B)return {true,0};
 if(c.hi>=B||mu==M)return{false,0};
 L extra=narrow(Z(T/M)*(mu-M)*(B-c.hi)/B);return{false,extra};
}
}
