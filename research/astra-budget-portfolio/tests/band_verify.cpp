// Independently recompute full-route features for each permutation; compare
// local delta fronts and check separated-band additivity against exact scores.
#include "../src/astra_band.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <random>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace {
using L=std::int64_t;
using Wide=__int128_t; // independent oracle only, never in production header
using Trip=std::tuple<int,int,L>;
constexpr L BMAX=1000000000000000LL;
struct Fixture {
    int n;
    std::vector<int> original;
    std::vector<std::pair<int,int>> win, load, arcs;
    std::vector<bool> pre;
    Fixture(int n,std::mt19937_64& rng):n(n),original(n),win(n),load(n),arcs(n*n),pre(n*n){
        std::iota(original.begin(),original.end(),0);
        std::shuffle(original.begin(),original.end(),rng);
        for(int t=0;t<n;t++){
            int u=original[t];
            win[u]={int(rng()%(t+1)),t+int(rng()%(n-t))};
            load[u]={int(rng()%50001),1+int(rng()%10000)};
            for(int j=t+1;j<n;j++)pre[u*n+original[j]]=rng()%13==0;
        }
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j)arcs[i*n+j]={int(rng()%100001),int(rng()%1001)};
    }
    bool valid(const std::vector<int>& path) const {
        std::vector<int> pos(n,-1);
        for(int t=0;t<n;t++){
           int u=path[t];if(u<0||u>=n||pos[u]!=-1||t<win[u].first||t>win[u].second)return false;
           pos[u]=t;
        }
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(pre[i*n+j]&&pos[i]>=pos[j])return false;
        return true;
    }
    Trip full(const std::vector<int>& path) const {
        L bill=0,tok=0;int g=0,r=0;
        for(int t=0;t<n;t++){
           int u=path[t];
           if(t){auto e=arcs[path[t-1]*n+u];g+=e.first;r+=e.second;}
           bill+=tok*load[u].second;tok+=load[u].first;
        }
        return {g,r,bill};
    }
    template<class Stop=astra_band::NeverStop>
    astra_band::Result band(int b,int e,Stop stop=Stop{})const{
        return astra_band::enumerate(original,b,e,n,
            [&](int u){return win[u];},[&](int u,int v){return pre[u*n+v];},
            [&](int u){return load[u];},[&](int u,int v){return arcs[u*n+v];},stop);
    }
};
Trip delta(Trip b,Trip a){
   return {std::get<0>(b)-std::get<0>(a),std::get<1>(b)-std::get<1>(a),std::get<2>(b)-std::get<2>(a)};
}
Trip trip(astra_band::Option a){return {a.dg,a.dr,a.dc};}
bool dominates(Trip a,Trip b,L budget){
    const auto [g,r,c]=a;const auto [h,s,d]=b;
    if(g<h||c>d)return false;
    if(!budget)return r<=s;
    return Wide(500000)*c+Wide(budget)*r<=Wide(500000)*d+Wide(budget)*s;
}
std::set<Trip> oracle(const std::set<Trip>& all,L budget){
    std::set<Trip> answer;
    for(auto a:all){
        bool ok=true;
        for(auto b=all.lower_bound(Trip{std::get<0>(a),-1000000000,std::numeric_limits<L>::min()}); b!=all.end();++b)
            if(a!=*b&&dominates(*b,a,budget)){ok=false;break;}
        if(ok)answer.insert(a);
    }
    return answer;
}
}
int main(){
    std::mt19937_64 rng(9124086415ULL);
    std::size_t tested=0, feasible=0, combined=0,savings=0;
    for(int trial=0;trial<240;trial++){
        Fixture f(4+int(rng()%12),rng);
        int k=4+int(rng()%(std::min(8,f.n)-3)),b=rng()%(f.n-k+1),e=b+k;
        std::vector<int> a=f.original,p(a.begin()+b,a.begin()+e);
        std::sort(p.begin(),p.end());
        const auto base=f.full(a);
        std::set<Trip> all;std::size_t good=0;
        do {
            ++tested;std::copy(p.begin(),p.end(),a.begin()+b);
            if(f.valid(a)){++good;all.insert(delta(f.full(a),base));}
        }while(std::next_permutation(p.begin(),p.end()));
        feasible+=good;
        auto res=f.band(b,e);
        assert(res.complete&&res.feasible==good);
        std::set<Trip> actual;
        for(auto x:res.options){
            a=f.original;std::copy_n(x.order.begin(),k,a.begin()+b);
            assert(f.valid(a)&&delta(f.full(a),base)==trip(x));
            assert(actual.insert(trip(x)).second);
        }
        assert(actual==oracle(all,0));
        L B=trial%3==0?BMAX:trial%3==1?1+L(rng()%BMAX):1+L(rng()%200000000);
        const auto size=res.options.size();
        astra_band::pareto_joint(res.options,B);
        savings+=size-res.options.size();
        actual.clear();for(auto x:res.options)actual.insert(trip(x));
        assert(actual==oracle(all,B));
        const auto partial=f.band(b,e,[]{return true;});
        assert(!partial.complete&&partial.options.size()==1&&trip(partial.options[0])==Trip(0,0,0));
    }

    for(int i=0;i<50;i++){
        Fixture f(12,rng);
        auto left=f.band(0,5),right=f.band(6,12);
        auto base=f.full(f.original);
        for(auto a:left.options)for(auto b:right.options){
            auto route=f.original;
            std::copy_n(a.order.begin(),5,route.begin());std::copy_n(b.order.begin(),6,route.begin()+6);
            assert(f.valid(route));
            assert(delta(f.full(route),base)==Trip(a.dg+b.dg,a.dr+b.dr,a.dc+b.dc));
            ++combined;
        }
    }

    // Exercise a fully unrestricted 8-band: test exact number of reached
    // complete permutations, but skip the quadratic oracle for these.
    Fixture f(8,rng);
    for(auto& win:f.win)win={0,7};
    std::fill(f.pre.begin(),f.pre.end(),false);
    for(int b=0;b+2<=8;b++){
        const auto tiny=f.band(b,b+2);
        assert(tiny.complete&&tiny.feasible==2);
    }
    const auto full=f.band(0,8);
    assert(full.complete&&full.feasible==40320);
    std::cout<<"PASS 240 differential bands, "<<tested<<" permutations, "<<feasible
             <<" legal, "<<savings<<" extra joint reductions; "<<combined
             <<" separated-band combinations; full width-8: "<<full.feasible
             <<" feasible, "<<full.options.size()<<" nondominated.\n";
}
