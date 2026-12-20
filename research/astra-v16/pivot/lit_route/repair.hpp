#pragma once
#include <bits/stdc++.h>
// Independent repair of a possibly repeated walk. Input vertices are 0-based.
// pred must be the transitive closure of an acyclic order. Windows are 0-based.
namespace repair {
using namespace std;
using I=long long;
using V=vector<int>;
constexpr I inf=1LL<<61;
struct Flow{
    struct Edge{int v,back;I cap;};
    vector<vector<Edge>> g;
    V level,it;
    explicit Flow(int n):g(n),level(n),it(n){}
    void arc(int a,int b,I c){
        Edge x{b,int(g[b].size()),c},y{a,int(g[a].size()),0};
        g[a].push_back(x);g[b].push_back(y);
    }
    bool layer(int s,int t){
        fill(level.begin(),level.end(),-1);fill(it.begin(),it.end(),0);
        queue<int> q;q.push(s);level[s]=0;
        while(!q.empty()){
            int u=q.front();q.pop();
            for(auto e:g[u])if(e.cap&&level[e.v]<0){
                level[e.v]=level[u]+1;q.push(e.v);
            }
        }
        return level[t]>=0;
    }
    I send(int u,int t,I a){
        if(u==t)return a;
        for(int& j=it[u];j<int(g[u].size());++j){
            auto& e=g[u][j];
            if(!e.cap||level[e.v]!=level[u]+1)continue;
            I b=send(e.v,t,min(a,e.cap));
            if(b){e.cap-=b;g[e.v][e.back].cap+=b;return b;}
        }
        return 0;
    }
};
// Return occurrence indices, preserving their order. Nonpositive weights omitted.
template<class Pred>
V select(const V& walk,const vector<I>& weight,Pred pred){
    int L=walk.size(),s=2*L,t=s+1;
    if(weight.size()!=walk.size())throw invalid_argument("size");
    Flow f(t+1);I goal=0;
    for(int i=0;i<L;i++)if(weight[i]>0){
        if(weight[i]>=inf-goal)throw overflow_error("weight sum");
        goal+=weight[i];f.arc(s,i,weight[i]);f.arc(L+i,t,weight[i]);
        for(int j=0;j<i;j++)if(weight[j]>0&&(walk[i]==walk[j]||pred(walk[i],walk[j])))
            f.arc(j,L+i,inf);
    }
    while(f.layer(s,t))while(I a=f.send(s,t,inf))goal-=a;
    V keep;
    for(int i=0;i<L;i++)if(weight[i]>0&&f.level[i]>=0&&f.level[L+i]<0){
        keep.push_back(i);goal-=weight[i];
    }
    if(goal!=0)throw logic_error("transitivity required");
    return keep;
}
struct Result{
    bool complete;
    I cost;
    V path;
};
// Exact minimum bill over all permutations containing 'chain' as a subsequence.
// The cost includes fixed, and has no hard-budget filter. Compare it to B.
// If the state allowance would be exceeded, return unknown (complete=false).
template<class Pred>
Result insert(int n,const V& chain,const V& lo,const V& hi,const V& out,
              const V& fee,I fixed,Pred pred,size_t allowance=4000000){
    int m=chain.size(),q=n-m;
    if(q<0)throw invalid_argument("oversize chain");
    allowance=min(allowance,size_t(INT_MAX));
    if(q>=30||size_t(m+1)>allowance/(1u<<q))return {false,inf,{}};
    V in(n,-1),miss;
    for(int i=0;i<m;i++){
        if(in.at(chain[i])!=-1)throw invalid_argument("duplicate");
        in[chain[i]]=i;
    }
    for(int x=0;x<n;x++)if(in[x]<0)miss.push_back(x);
    int N=1<<q;
    V length(n),need(n);
    for(int x=0;x<n;x++){
        for(int j=0;j<m;j++)if(pred(chain[j],x))length[x]=j+1;
        for(int j=0;j<q;j++)if(pred(miss[j],x))need[x]|=1<<j;
    }
    vector<I> gen(N),pref(m+1),cost((m+1)*N,inf);
    for(int i=0;i<m;i++)pref[i+1]=pref[i]+out[chain[i]];
    for(int k=1;k<N;k++)gen[k]=gen[k&(k-1)]+out[miss[__builtin_ctz(k)]];
    V choice(cost.size(),-1);
    cost.back()=fixed;
    for(int a=m;a>=0;a--)for(int k=N-1;k>=0;k--){
        int state=a*N+k,pos=a+__builtin_popcount(k);
        auto add=[&](int x,int nxt){
            if(lo[x]>pos||pos>hi[x]||length[x]>a||(need[x]&~k))return;
            I v=cost[nxt]+(pref[a]+gen[k])*fee[x];
            if(v<cost[state])cost[state]=v,choice[state]=nxt;
        };
        if(a<m)add(chain[a],state+N);
        for(int r=(N-1)^k;r;r&=r-1){
            int j=__builtin_ctz(r);add(miss[j],state+(1<<j));
        }
    }
    V path;
    for(int i=0;choice[i]>=0;i=choice[i]){
        int diff=choice[i]-i;
        path.push_back(diff==N?chain[i/N]:miss[__builtin_ctz(diff)]);
    }
    return {true,cost[0],move(path)};
}
}
