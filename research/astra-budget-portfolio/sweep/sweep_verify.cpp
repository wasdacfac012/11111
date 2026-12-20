#include "spatial_sweep.hpp"
#include <cassert>
#include <iostream>
#include <random>
#include <numeric>
#include <vector>

using namespace astra_spatial;
auto never=[](){return false;};
int score(LL X,LL B,const Result& a,const Result& b){
    Z j1=Z(500000)*a.dc+Z(B)*a.dr,j2=Z(500000)*b.dc+Z(B)*b.dr;
    return astra_exact_compare::compare(X+a.dg,j1,X+b.dg,j2,Z(B)*500000,never);
}
Result brute(const std::vector<BandOpt>& a,LL X,LL B,LL slack){
    Result ans;
    for(int i=0;i<int(a.size());i++)for(int j=0;j<int(a.size());j++){
        if(a[i].r>=a[j].l||a[i].dc+a[j].dc>slack)continue;
        Result m;
        m.left=i;m.right=j;m.dc=a[i].dc+a[j].dc;m.dg=a[i].dg+a[j].dg;m.dr=a[i].dr+a[j].dr;
        assert(X+m.dg>=0);
        if(ans.left<0||score(X,B,m,ans)>0)ans=m;
    }
    return ans;
}
void check(const std::vector<BandOpt>& a,LL B,LL slack,LL X,
           std::uint64_t &cmp,std::uint64_t &cnt){
    auto fast=best_two(a,X,slack,B,never);
    auto slow=brute(a,X,B,slack);
    assert(fast.complete);
    assert((fast.left<0)==(slow.left<0));
    if(fast.left>=0){
      assert(a[fast.left].r<a[fast.right].l);
      assert(fast.dc<=slack && score(X,B,fast,slow)==0);
    }
    std::size_t levels=0;
    for(std::size_t k=a.size();k;k>>=1)++levels;
    assert(fast.nodes<=levels*a.size());
    cmp+=fast.comparisons;
    cnt+=fast.nodes;
}
int main(int argc,char**argv){
    const int count=argc>1?std::stoi(argv[1]):2200;
    std::mt19937_64 r(2468014642);
    std::uint64_t cmp=0,nodes=0,negative_x=0;
    // Two changed bands may have one exchange that is unaffordable alone.
    check({{0,2,-20,-30000,0},{3,5,20,60000,0}},125,0,130000,cmp,nodes);
    // Consecutive mutable blocks have an interaction edge. The third block
    // starts after a separator and is the only permitted join with block 0.
    check({{0,2,0,5,0},{2,4,0,100,0},{3,5,0,2,0}},40,0,120,cmp,nodes);
    // Some tree x grid points permit negative raw values for overlapping
    // states. All actually queried combinations are nonnegative.
    check({{0,2,0,-40,0},{0,3,0,-60,-1},{2,4,0,-80,0},{5,6,0,10,0},{7,8,0,10,1}},500,3,100,cmp,nodes);
    for(int t=0;t<count;t++){
        int N=7+r()%30;
        std::vector<LL> anchor(N);
        // Each option can remove no more than the anchor gain inside
        // its mutable positions. Hence separated pairs are nonnegative,
        // but fictitious x grid evaluations involving overlaps need not be.
        for(auto& x:anchor)x=r()%1000;
        LL X=(t%4==0?0:r()%12000)+std::accumulate(anchor.begin(),anchor.end(),0LL);
        if(t%19==0){X=0;std::fill(anchor.begin(),anchor.end(),0);}
        int sz=1+r()%75;
        std::vector<BandOpt> a;
        for(int i=0;i<sz;i++){
            int l=r()%N,h=l+1+r()%(N-l);
            if(t%3==0)h=std::min(h,l+4);
            LL d=-std::accumulate(anchor.begin()+l,anchor.begin()+h,0LL);
            LL g=(t%11==0?0:r()%15000);
            a.push_back({l,h,LL(r()%2001)-1000,LL(g+d),LL(r()%5001)-2500});
        }
        LL md=0;
        for(auto& x:a)md=std::min(md,x.dg);
        negative_x+=int(X+2*md<0);
        check(a,50000+r()%100000,LL(r()%12001)-4000,X,cmp,nodes);
    }
    auto h=best_two(std::vector<BandOpt>{{0,2,0,1,0},{3,5,0,1,0}},100,0,300,never,0);
    assert(!h.complete);
    auto s=best_two(std::vector<BandOpt>{{0,2,0,1,0},{3,5,0,1,0}},100,0,300,[](){return true;});
    assert(!s.complete);
    std::cout<<"checked="<<count+3<<" seed=2468014642 virtual_nonpositive="<<negative_x
             <<" comparisons="<<cmp<<" nodes="<<nodes<<" stop_checks=2\n";
}
