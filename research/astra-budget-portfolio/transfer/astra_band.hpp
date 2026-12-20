// Exact contiguous-band enumeration for the Astra routing research prototype.
// C++17; no dependence on parser, scoring parameters, or original solver.
#ifndef ASTRA_BAND_HPP
#define ASTRA_BAND_HPP
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace astra_band {
using I64 = std::int64_t;
constexpr int max_band = 8;
struct Option {
    std::array<int,max_band> order{};
    int dg=0, dr=0;
    I64 dc=0;
};
struct Result {
    std::vector<Option> options;
    std::size_t visited=0, feasible=0;
    bool complete=true;
};
struct NeverStop { bool operator()()const{return false;} };

// After sorting by gain, every earlier option has enough gain to dominate
// the current option. A Fenwick prefix minimum supplies the best cost among
// earlier options of no greater loss key. Equal triples retain one witness.
template<class KeyFn>
void pareto_impl(std::vector<Option>& options,KeyFn key) {
    if(options.size()<2)return;
    std::sort(options.begin(),options.end(),[&](const Option& a,const Option& b){
        if(a.dg!=b.dg)return a.dg>b.dg;
        const auto x=key(a),y=key(b);
        if(x!=y)return x<y;
        if(a.dc!=b.dc)return a.dc<b.dc;
        return a.order<b.order;
    });
    std::vector<decltype(key(options.front()))> keys;
    keys.reserve(options.size());
    for(const auto& a:options)keys.push_back(key(a));
    std::sort(keys.begin(),keys.end());
    keys.erase(std::unique(keys.begin(),keys.end()),keys.end());
    std::vector<I64> bit(keys.size()+1,std::numeric_limits<I64>::max());
    std::size_t out=0;
    for(const auto& a:options){
        std::size_t x=1+(std::lower_bound(keys.begin(),keys.end(),key(a))-keys.begin());
        I64 v=std::numeric_limits<I64>::max();
        for(auto p=x;p>0;p-=p&-p)v=std::min(v,bit[p]);
        if(v<=a.dc)continue;
        options[out++]=a;
        for(auto p=x;p<bit.size();p+=p&-p)bit[p]=std::min(bit[p],a.dc);
    }
    options.resize(out);
}
inline void pareto(std::vector<Option>& options) {
    pareto_impl(options,[](const Option& a){return a.dr;});
}

// Optional exact stronger reduction: maximize gain, minimize physical cost
// and J=500000*dc+B*dr. J can overflow 64-bit, so rank it with exact base-500000
// quotient/remainder in two signed 64-bit fields (contest 1<=B<=10^15).
inline void pareto_joint(std::vector<Option>& options,I64 budget) {
    if(budget<=0||budget>1000000000000000LL)throw std::invalid_argument("budget outside official range");
    constexpr I64 scale=500000;
    const I64 bq=budget/scale,br=budget%scale;
    pareto_impl(options,[=](const Option& a){
        I64 z=br*a.dr, q=a.dc+bq*a.dr+z/scale, r=z%scale;
        if(r<0){--q;r+=scale;}
        return std::pair<I64,I64>{q,r};
    });
}

// Incumbent Path is a whole precedence/window-feasible task ordering.
// begin/end are zero-based half-open ranks. Only the same tasks are permuted.
// Window(u) -> pair<integer lo,integer hi> (inclusive and zero-based).
// Before(u,v) -> true if the order must place u before v (direct or closure).
// Load(u) -> pair<output amount,input price>; Arc(u,v) -> pair<gain,risk>.
// Dummy ID is not passed to Arc, Load, Window, or Before.
// Stop is optional cooperative cancellation polled on DFS entry and every
// 128 nodes; a clipped result includes the incumbent and visited feasible
// points before Pareto reduction, but may omit valid better outcomes.
// Budget is intentionally not an argument: dc can have either sign, and the
// global combiner decides whether several individually costly band moves fit.
template<class Path,class Window,class Before,class Load,class Arc,class Stop=NeverStop>
Result enumerate(const Path& path,int begin,int end,int dummy,Window window,Before before,Load load,Arc edge,
                 Stop stop=Stop{},bool trust_original=true) {
    const int n=static_cast<int>(path.size()), m=end-begin;
    if(begin<0||end>n||m<2||m>max_band)throw std::invalid_argument("band must be within path with length 2..8");
    constexpr int B=max_band+1;
    std::array<int,max_band> id{};
    std::array<unsigned,max_band> must{},allowed{};
    std::array<I64,max_band> o{},p{};
    std::array<I64,1<<max_band> token{};
    std::array<int,B*B> gain{},risk{};
    const int left=begin?path[begin-1]:dummy,right=end<n?path[end]:dummy;
    for(int i=0;i<m;i++){
        id[i]=path[begin+i];
        const auto w=window(id[i]);
        for(int t=0;t<m;t++)if(w.first<=begin+t&&begin+t<=w.second)allowed[t]|=1U<<i;
        const auto a=load(id[i]);o[i]=a.first;p[i]=a.second;
    }
    for(int i=0;i<m;i++)for(int j=0;j<m;j++)if(i!=j&&before(id[j],id[i]))must[i]|=1U<<j;
    // Row m is the fixed left anchor; column m is the fixed right anchor.
    for(int i=0;i<=m;i++)for(int j=0;j<=m;j++){
        if(i==j)continue;
        const auto u=i==m?left:id[i],v=j==m?right:id[j];
        if(u==dummy||v==dummy)continue;
        const auto a=edge(u,v);gain[B*i+j]=a.first;risk[B*i+j]=a.second;
    }
    int g0=0,r0=0,last=m;
    I64 c0=0,tot=0;
    for(int i=0;i<m;i++){
        c0+=tot*p[i];tot+=o[i];g0+=gain[B*last+i];r0+=risk[B*last+i];last=i;
    }
    g0+=gain[B*last+m];r0+=risk[B*last+m];
    const unsigned all=(1U<<m)-1;
    for(unsigned mask=1;mask<=all;mask++){
        // Removing the low bit means the remainder has already been filled.
        const unsigned rest=mask&(mask-1);
        unsigned bit=mask^rest;int j=0;while(bit>1){++j;bit>>=1;}
        token[mask]=token[rest]+o[j];
    }

    Result result;
    Option original;original.order.fill(-1);
    for(int t=0;t<m;t++)original.order[t]=id[t];
    if(trust_original)result.options.push_back(original);

    std::array<int,max_band> order{};order.fill(-1);
    auto search=[&](auto&& self,unsigned mask,int rank,int prev,int g,int r,I64 c)->void{
        if(((result.visited++)&127U)==0 && stop()){result.complete=false;return;}
        if(rank==m){
            ++result.feasible;
            g+=gain[B*prev+m];r+=risk[B*prev+m];
            result.options.push_back({order,g-g0,r-r0,c-c0});return;
        }
        const unsigned can=allowed[rank]&~mask;
        for(int i=0;i<m&&result.complete;i++){
            const unsigned b=1U<<i;
            if(!(can&b)||(must[i]&~mask))continue;
            order[rank]=id[i];
            self(self,mask|b,rank+1,i,g+gain[B*prev+i],r+risk[B*prev+i],c+token[mask]*p[i]);
        }
    };
    search(search,0,0,m,0,0,0);
    pareto(result.options);
    return result;
}
} // namespace astra_band
#endif
