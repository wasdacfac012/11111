#pragma once
#include "chain_regret_arc.hpp"
// Symmetric regret = suffix Bellman slack + forward Bellman slack.
// Units are twice the original pair-excess per task: along each real
// permutation sum actualTask = 2(C-LB), and sum dummy-tour edge cost
// <= 4(C-LB). Therefore multiply the edge costs by 1/(4B), not 1/(2B).
// The inherited interface can be used by RegretRankModel unchanged.
namespace chainpair {
struct SymmetricRegretArcModel : RegretArcModel {
    explicit SymmetricRegretArcModel(const Model& model):RegretArcModel(model){symmetrize();}
    explicit SymmetricRegretArcModel(const RegretArcModel& prior):RegretArcModel(prior){symmetrize();}
    void symmetrize(){
        // Every true projection consists of edges with finite suffix
        // regret. Limiting forward DP to those co-reachable edges also
        // preserves every path to a state that admits a completion.
        for(auto& p:m->pairs) {
            int a=p.a,b=p.b,na=p.na,nb=p.nb;
            auto& A=m->chains[a];auto& B=m->chains[b];
            vector<I64> F((na+1)*(nb+1),routing::INF);
            auto at=[&](int u,int v)->I64&{return F[u*(nb+1)+v];};
            at(0,0)=0;
            for(int u=0;u<=na;u++)for(int v=0;v<=nb;v++){
                I64 z=at(u,v);if(z>=routing::INF)continue;
                if(u<na&&regret[A[u]][b][v]<routing::INF)
                    at(u+1,v)=min(at(u+1,v),z+job[A[u]].tok*m->prices[b][v]);
                if(v<nb&&regret[B[v]][a][u]<routing::INF)
                    at(u,v+1)=min(at(u,v+1),z+job[B[v]].tok*m->prices[a][u]);
            }
            if(at(na,nb)!=p.at(0,0))throw logic_error("forward/suffix pair optimum mismatch");
            auto extend=[&](int i,int other,int q,I64 before,I64 after,I64 cost){
                I64& r=regret[i][other][q];
                if(r>=routing::INF||before>=routing::INF||after>=routing::INF){r=routing::INF;return;}
                I64 delta=before+cost-after;
                if(delta<0)throw logic_error("negative forward regret");
                r+=delta;
            };
            for(int u=0;u<=na;u++)for(int v=0;v<=nb;v++){
                if(u<na)extend(A[u],b,v,at(u,v),at(u+1,v),job[A[u]].tok*m->prices[b][v]);
                if(v<nb)extend(B[v],a,u,at(u,v),at(u,v+1),job[B[v]].tok*m->prices[a][u]);
            }
        }
        rebuild();
    }
    // Same adjacency envelope, now over doubled symmetric task costs.
    // The original hard filters can be reused because both DP directions
    // contain every real transition. A previously feasible edge may become
    // impossible in this stronger local test due to prefix unreachability.
    void rebuild(){
        const int K=m->chains.size();
        for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
            I64& w=edge[i*(n+1)+j];
            if(w>=routing::INF)continue;
            if(i==n||j==n){
                int x=i==n?j:i;
                I64 total=0;
                for(int b=0;b<K;b++)if(b!=m->lane[x]){
                    auto& v=regret[x][b];
                    I64 z=i==n?v.front():v.back();
                    if(z>=routing::INF){total=routing::INF;break;}
                    total+=z;
                }
                w=total;continue;
            }
            int a=m->lane[i],c=m->lane[j];
            I64 total=0;
            if(a!=c){
                I64 x=regret[i][c][m->offset[j]],
                    y=regret[j][a][m->offset[i]+1];
                if(x>=routing::INF||y>=routing::INF){w=routing::INF;continue;}
                total=x+y;
            }
            for(int b=0;b<K;b++)if(b!=a&&b!=c){
                I64 best=routing::INF;
                auto& x=regret[i][b];auto& y=regret[j][b];
                for(int v=0;v<int(x.size());v++)
                    if(x[v]<routing::INF&&y[v]<routing::INF)best=min(best,x[v]+y[v]);
                if(best>=routing::INF){total=routing::INF;break;}
                total+=best;
            }
            w=total;
        }
    }
};
}
