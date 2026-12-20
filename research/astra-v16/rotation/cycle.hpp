#pragma once
// For any Hamiltonian cycle on N nodes, cost of each selected edge is c.
// Include a price p(head) on the edge. If total c < N*rate - sum p, then
// one rotation has cost+price strictly less than length*rate on every prefix.
// Last maximal partial sum of c+p-rate over cuts 0..N-1 gives that rotation.
// Equality therefore permits pruning when searching for strict improvement.
// Proof requires all start vertices, exact integer arithmetic and no truncation.
namespace cycle {
struct Threshold {
    long long rate;
    bool keep(int length,long long lower_with_prices) const {
        return (__int128)lower_with_prices < (__int128)length*rate;
    }
    long long bound(int N,long long all_prices) const {
        return N*rate-all_prices; // caller must ensure input magnitudes fit
    }
};
template<class Vec> int lastMaxPrefix(const Vec& cost) {
    // cost = c+p-rate, caller verifies sum(cost)<0.
    __int128 prefix=0,largest=0;
    int cut=0;
    for(int i=1;i<int(cost.size());++i) {
        prefix+=cost[i-1];
        if(prefix>=largest)largest=prefix,cut=i;
    }
    return cut;
}
}
