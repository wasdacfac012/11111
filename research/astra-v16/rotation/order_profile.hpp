#pragma once
#include "profile.hpp"
// Generalize the ordered-pair theorem to all disjoint chains. No adjacency
// requirement on the pair. Traversing all insertion gaps takes O(n^3).
namespace profile {
struct Order:Engine{
    I64 minBill=INF;
    // cost[u][v] is now the cheapest chain-respecting order with u before v.
    void compute(){
        vector<pair<Block,int>> global;
        for(int i=0;i<int(chain.size());++i)for(auto x:full[i])global.push_back({x,i});
        sort(global.begin(),global.end(),[](const auto& a,const auto& b){return earlier(a.first,b.first);});
        Row rest,tmp,tail;
        rest.reserve(n);tmp.reserve(n);tail.reserve(n);
        for(auto& q:global)rest.push_back(q.first);
        minBill=sumMerged(rest,{});
        for(int i=0;i<n;++i){
            fill_n(cost[i],n,INF);
            for(int j:chain[owner[i]])if(rank[j]>rank[i])cost[i][j]=minBill;
        }
        for(int a=0;a<int(chain.size());a++)for(int b=a+1;b<int(chain.size());b++){
            rest.clear();
            for(auto& q:global)if(q.second!=a&&q.second!=b)rest.push_back(q.first);
            const auto& B=chain[b];
            int k=B.size();
            for(int u:chain[a]){
                I64 gap[Max+1];
                for(int j=0;j<=k;++j){
                    const Row& l=j<k?before[B[j]]:full[b];
                    const Row& r=j>0?after[B[j-1]]:full[b];
                    tmp.clear();tail.clear();
                    merge(before[u].begin(),before[u].end(),l.begin(),l.end(),back_inserter(tmp),earlier);
                    merge(after[u].begin(),after[u].end(),r.begin(),r.end(),back_inserter(tail),earlier);
                    append(tmp,atom(u));
                    for(auto x:tail)append(tmp,x);
                    gap[j]=sumMerged(rest,tmp);
                }
                I64 z=INF;
                for(int j=0;j<k;j++)cost[u][B[j]]=z=min(z,gap[j]);
                z=INF;
                for(int j=k-1;j>=0;--j)cost[B[j]][u]=z=min(z,gap[j+1]);
            }
        }
    }
};
}
