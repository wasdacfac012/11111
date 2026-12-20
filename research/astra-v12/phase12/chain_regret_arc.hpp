#pragma once
#include "chain_pair_budget.hpp"
// Requires routing declarations. All integer quantities are actual bill units.
namespace chainpair {
struct RegretArcModel {
 const Model *m;
 vector<vector<vector<I64>>> regret; // task -> other chain -> count before
 vector<I64> edge; // dummy n included
 explicit RegretArcModel(const Model &model):m(&model){
    int K=m->chains.size();
    regret.resize(n);
    for(int i=0;i<n;i++){
        int a=m->lane[i],u=m->offset[i];
        regret[i].resize(K);
        for(int b=0;b<K;b++)if(a!=b){
            const auto &B=m->chains[b];int z=B.size(),need=0;
            int outsider=n-m->chains[a].size()-B.size();
            auto &row=regret[i][b];row.assign(z+1,routing::INF);
            for(int q=0;q<z;q++)if(m->hardBefore(B[q],i))need=q+1;
            for(int v=need;v<=z;v++){
                int t=u+v;
                if(Lo[i]>t+outsider||Hi[i]<t)continue;
                I64 before=m->cell(a,b,u,v),after=m->cell(a,b,u+1,v);
                if(before>=routing::INF||after>=routing::INF)continue;
                I64 d=job[i].tok*m->prices[b][v]+after-before;
                if(d<0)throw runtime_error("negative pair transition regret");
                row[v]=d;
            }
        }
    }
    edge.assign((n+1)*(n+1),routing::INF);
    for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j){
        if(i==n){
            if(Lo[j]>0||preds[j].any()||m->offset[j]!=0)continue;
            I64 v=0;for(int b=0;b<K;b++)if(b!=m->lane[j]){
                auto z=regret[j][b][0];if(z>=routing::INF){v=routing::INF;break;}v+=z;
            }edge[i*(n+1)+j]=v;continue;
        }
        if(j==n){
            if(Hi[i]!=n-1||succs[i].any()||m->offset[i]+1!=(int)m->chains[m->lane[i]].size())continue;
            I64 v=0;for(int b=0;b<K;b++)if(b!=m->lane[i]){
                auto z=regret[i][b].back();if(z>=routing::INF){v=routing::INF;break;}v+=z;
            }edge[i*(n+1)+j]=v;continue;
        }
        if(preds[i][j]||(succs[i]&preds[j]).any()||max(Lo[i],Lo[j]-1)>min(Hi[i],Hi[j]-1))continue;
        int a=m->lane[i],c=m->lane[j];
        if(a==c&&m->offset[j]!=m->offset[i]+1)continue;
        I64 v=0;
        if(a!=c){
            I64 x=regret[i][c][m->offset[j]],y=regret[j][a][m->offset[i]+1];
            if(x>=routing::INF||y>=routing::INF)continue;
            v=x+y;
        }
        for(int b=0;b<K;b++)if(b!=a&&b!=c){
            const auto &x=regret[i][b],&y=regret[j][b];
            I64 best=routing::INF;
            for(int t=0;t<(int)x.size();t++)
                if(x[t]<routing::INF&&y[t]<routing::INF)best=min(best,x[t]+y[t]);
            if(best>=routing::INF){v=routing::INF;break;}v+=best;
        }
        edge[i*(n+1)+j]=v;
    }
 }
 I64 cost(int i,int j)const{return edge[i*(n+1)+j];}
 I64 actualTask(int i,const vector<int> &q)const {
    if(q[m->lane[i]]!=m->offset[i])return routing::INF;
    I64 v=0;for(int b=0;b<(int)q.size();b++)if(b!=m->lane[i]){
        I64 z=regret[i][b][q[b]];if(z>=routing::INF)return routing::INF;v+=z;
    }return v;
 }
};
}
