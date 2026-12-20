#pragma once
#include "chain_pair_budget.hpp"
namespace chainpair {
struct TripleProjection{
    int a,b,c,na,nb,nc;
    vector<I64> d;
    I64 at(int u,int v,int w)const{return d[(u*(nb+1)+v)*(nc+1)+w];}
};
struct TripleModel{
 const Model *m;
 vector<TripleProjection> chosen;
 int considered=0,positive=0;
 I64 initialCorrection=0;
 TripleProjection make(int a,int b,int c)const {
    int aa[3]={a,b,c};int L[3]={(int)m->chains[a].size(),(int)m->chains[b].size(),(int)m->chains[c].size()};
    int outside=n-L[0]-L[1]-L[2];
    TripleProjection p{a,b,c,L[0],L[1],L[2],vector<I64>((size_t)(L[0]+1)*(L[1]+1)*(L[2]+1),routing::INF)};
    vector<array<int,3>> need[3];
    for(int x=0;x<3;x++){
        need[x].resize(L[x]);
        for(int q=0;q<L[x];q++)for(int y=0;y<3;y++)if(y!=x)
            for(int z=0;z<L[y];z++)if(m->hardBefore(m->chains[aa[y]][z],m->chains[aa[x]][q]))need[x][q][y]=z+1;
    }
    p.d.back()=0;
    for(int u=L[0];u>=0;u--)for(int v=L[1];v>=0;v--)for(int w=L[2];w>=0;w--){
        if(u==L[0]&&v==L[1]&&w==L[2])continue;
        int q[3]={u,v,w},t=u+v+w;I64 best=routing::INF;
        for(int x=0;x<3;x++)if(q[x]<L[x]){
            int i=m->chains[aa[x]][q[x]];
            if(Lo[i]>t+outside||Hi[i]<t)continue;
            bool ok=true;I64 fee=0;
            for(int y=0;y<3;y++)if(y!=x){
                if(q[y]<need[x][q[x]][y])ok=false;
                fee+=job[i].tok*m->prices[aa[y]][q[y]];
            }
            if(!ok)continue;
            ++q[x];I64 next=p.at(q[0],q[1],q[2]);--q[x];
            if(next<routing::INF)best=min(best,fee+next);
        }
        p.d[(u*(L[1]+1)+v)*(L[2]+1)+w]=best;
    }
    return p;
 }
 explicit TripleModel(const Model&model):m(&model){
    int k=m->chains.size();
    if(k<3||k>32)return;
    struct Candidate{I64 delta;int a,b,c;};
    vector<Candidate> q;
    for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)for(int c=b+1;c<k;c++){
        auto p=make(a,b,c);++considered;
        I64 v=p.at(0,0,0),pair=m->cell(a,b,0,0)+m->cell(a,c,0,0)+m->cell(b,c,0,0);
        if(v>=routing::INF||v<pair)throw runtime_error("invalid triple projection");
        if(v>pair){q.push_back({v-pair,a,b,c});++positive;}
    }
    sort(q.begin(),q.end(),[](auto x,auto y){return x.delta>y.delta;});
    vector<vector<bool>> used(k,vector<bool>(k));
    for(auto x:q){
        if(used[x.a][x.b]||used[x.a][x.c]||used[x.b][x.c])continue;
        used[x.a][x.b]=used[x.a][x.c]=used[x.b][x.c]=true;
        chosen.push_back(make(x.a,x.b,x.c));initialCorrection+=x.delta;
    }
 }
 I64 correction(const vector<int>&q)const{
    I64 sum=0;
    for(auto &p:chosen){
        int a=p.a,b=p.b,c=p.c,u=q[a],v=q[b],w=q[c];
        I64 z=p.at(u,v,w);
        if(z>=routing::INF)return routing::INF;
        I64 pair=m->cell(a,b,u,v)+m->cell(a,c,u,w)+m->cell(b,c,v,w);
        if(z<pair)throw runtime_error("triple smaller than pair sum");
        sum+=z-pair;
    }
    return sum;
 }
};
} // chainpair
