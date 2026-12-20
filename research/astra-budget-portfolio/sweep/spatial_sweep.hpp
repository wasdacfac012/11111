#pragma once
#include "exact_score_compare.hpp"   // supplied by the frozen portfolio source
#include <algorithm>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

namespace astra_spatial {
using LL=long long;
using Z=__int128_t;

struct BandOpt {
    int l,r;                           // Mutable positions [l,r) only.
    LL dc,dg,dr;                       // Whole-route isolated deltas vs. same anchor.
};

struct Result {
    int left=-1,right=-1;
    LL dc=0,dg=0,dr=0;
    bool complete=true;
    std::size_t comparisons=0,nodes=0;
};

template<class Stop>
Result best_two(const std::vector<BandOpt>& a,LL X,LL slack,LL B,Stop expire,
                std::size_t node_limit=(1u<<21)) {
    Result out;
    if(B<1||X<0||a.size()>std::size_t(std::numeric_limits<int>::max()/4)
        ||node_limit>=std::size_t(std::numeric_limits<int>::max()-1)){
        out.complete=false;return out;
    }
    if(a.size()<2)return out;
    struct Node{int id;int child[2];};   // one creation maximum per Li Chao insert
    struct Entry{LL x,c;int at,cr;Z j;};
    const int n=int(a.size());
    std::vector<int> start(n),ended(n);
    std::iota(start.begin(),start.end(),0);
    ended=start;
    std::vector<Entry> e(n);
    std::vector<LL> xs,cs;
    xs.reserve(n);cs.reserve(n);
    for(int i=0;i<n;i++){
        if(a[i].l>=a[i].r || X+a[i].dg<0){out.complete=false;return out;}
        e[i].x=X+a[i].dg;e[i].c=a[i].dc;e[i].j=Z(500000)*a[i].dc+Z(B)*a[i].dr;
        xs.push_back(e[i].x);cs.push_back(e[i].c);
    }
    auto uniq=[](std::vector<LL>& v){std::sort(v.begin(),v.end());v.erase(std::unique(v.begin(),v.end()),v.end());};
    uniq(xs);uniq(cs);
    for(auto& x:e){
        x.at=int(std::lower_bound(xs.begin(),xs.end(),x.x)-xs.begin());
        x.cr=int(std::lower_bound(cs.begin(),cs.end(),x.c)-cs.begin())+1;
    }
    std::sort(start.begin(),start.end(),[&](int i,int j){return a[i].l!=a[j].l?a[i].l<a[j].l:i<j;});
    std::sort(ended.begin(),ended.end(),[&](int i,int j){return a[i].r!=a[j].r?a[i].r<a[j].r:i<j;});
    std::vector<int> roots(cs.size()+1);
    std::vector<Node> pool;
    pool.reserve(std::min(node_limit,std::max<std::size_t>(1,std::size_t(n)+8)));
    pool.push_back({-1,{0,0}});          // sentinel is not a live node
    const Z K=Z(B)*500000;
    const int m=int(xs.size()),csize=int(cs.size());
    auto better=[&](int i,int j,int x)->bool{
        if(i<0)return false;
        if(j<0)return true;
        LL A=xs[x]+a[i].dg,D=xs[x]+a[j].dg;
        // Use the signed affine extension (x + dg) * exp(-j/K).
        // Incompatible coordinate evaluations may have nonpositive X;
        // sign, then absolute exact log comparison with reversed sign,
        // keep a single crossing across the entire shared coordinate grid.
        if(A==0||D==0||(A<0)!=(D<0)){
            if(A!=D)return A>D;
            return i<j;
        }
        const bool negative=A<0;
        ++out.comparisons;
        int q=astra_exact_compare::compare(negative?-A:A,e[i].j,negative?-D:D,e[j].j,K,expire);
        if(q==2){out.complete=false;return false;}
        if(negative)q=-q;
        return q>0||(q==0&&i<j);
    };
    auto insert=[&](int root,int p){
        int lo=0,hi=m-1;
        int k=root,parent=0,which=0;
        while(k){
            int md=lo+(hi-lo)/2;
            bool l=better(p,pool[k].id,lo),q=better(p,pool[k].id,md);
            if(!out.complete)return root;
            if(q)std::swap(pool[k].id,p);
            if(lo==hi)return root;
            parent=k;
            if(l!=q)hi=md,which=0;
            else lo=md+1,which=1;
            k=pool[k].child[which];
        }
        if(pool.size()-1>=node_limit){out.complete=false;return root;}
        int id=int(pool.size());
        pool.push_back({p,{0,0}});
        if(parent)pool[parent].child[which]=id;
        return parent?root:id;
    };
    auto lookup=[&](int root,int at){
        int lo=0,hi=m-1,res=-1;
        for(int u=root;u;){
            if(better(pool[u].id,res,at))res=pool[u].id;
            if(lo==hi||!out.complete)break;
            int md=lo+(hi-lo)/2;
            if(at<=md)u=pool[u].child[0],hi=md;
            else u=pool[u].child[1],lo=md+1;
        }
        return res;
    };
    int p=0;
    for(int b:start){
        if(expire()){out.complete=false;break;}
        // [left.l,left.r) has fringe (left.r-1,left.r). left.r equals
        // right.l means adjacency, and independence would be false.
        while(p<n&&a[ended[p]].r<a[b].l){
            int i=ended[p++];
            if(expire()){out.complete=false;break;}
            for(int k=e[i].cr;k<=csize;k+=k&-k){
                roots[k]=insert(roots[k],i);
                if(!out.complete)break;
            }
            if(!out.complete)break;
        }
        if(!out.complete)break;
        const Z cap=Z(slack)-a[b].dc;
        int k=static_cast<int>(std::upper_bound(cs.begin(),cs.end(),cap,
            [](Z x,LL y){return x<Z(y);})-cs.begin());
        int i=-1;
        while(k){
            int q=lookup(roots[k],e[b].at);
            if(better(q,i,e[b].at))i=q;
            if(!out.complete)break;
            k-=k&-k;
        }
        if(!out.complete)break;
        if(i<0)continue;
        LL c=a[i].dc+a[b].dc,g=a[i].dg+a[b].dg,r=a[i].dr+a[b].dr;
        if(c>slack||!(a[i].r<a[b].l)||X+g<0){out.complete=false;break;}
        if(out.left>=0){
            ++out.comparisons;
            int gt=astra_exact_compare::compare(X+g,e[i].j+e[b].j,
                X+out.dg,e[out.left].j+e[out.right].j,K,expire);
            if(gt==2){out.complete=false;break;}
            if(gt<=0)continue;
        }
        out.left=i;out.right=b;out.dc=c;out.dg=g;out.dr=r;
    }
    out.nodes=pool.size()-1;
    return out;
}
}
