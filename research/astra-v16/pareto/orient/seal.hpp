#pragma once
#define CLOSURE_COMPRESS
#define STORE_TRIPLES
#include "proof.hpp"
namespace orientation {
struct Seal:Proof{
 L extra=0,lifts=0;
 int passes=0;
 // The conditioned instance contains every strict improvement to best.
 bool reduce(){
    for(int x=0;x<n;x++)need[x]=q.past[x];
    while(true){
       ++passes;L gap=2*best-q.base;
       if(gap<=0)return false;
       bool change=false;
       for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(q.D[i][j]>=gap&&!need[i][j]){
          need[i].set(j);change=true;++extra;
       }
       if(!change)return true;
       for(int k=0;k<n;k++)for(int i=0;i<n;i++)if(need[i][k])need[i]|=need[k];
       for(int i=0;i<n;i++)if(need[i][i]||int(need[i].count())>Hi[i])return false;
       int keep=0;
       for(auto [u,k,v,w]:q.terms){
          if(need[u][k]||need[k][v])continue;
          if(need[k][u]&&need[v][k]){q.base+=w;continue;}
          if(need[k][u]){q.D[k][v]+=w;++lifts;continue;}
          if(need[v][k]){q.D[u][k]+=w;++lifts;continue;}
          q.terms[keep++]={u,k,v,w};
       }
       q.terms.resize(keep);
       for(int i=0;i<n;i++)for(int j=0;j<i;j++){
          auto &a=q.D[i][j],&b=q.D[j][i];
          if(need[j][i]){q.base+=a;a=b=0;continue;}
          if(need[i][j]){q.base+=b;a=b=0;continue;}
          L least=min(a,b);q.base+=least;a-=least;b-=least;
       }
    }
 }
 void execute(){
    q.setup(true);
    for(int i=0;i<3;i++)update(q.construct(i));
    if(best==INF)return;
    cerr<<"smith="<<q.smith/2<<" lb2="<<q.base<<" gain2="<<q.gain<<" links="<<q.links<<" active="<<q.active<<" construct="<<best<<" cut_sec="<<sec()<<" ";
    if(!reduce()){complete=true;return;}
    if(sec()>end)return;
    for(int j=0;j<n;j++)fill_n(q.add[j],n,0);
    for(auto [u,k,v,w]:q.terms)q.add[k][u]+=w,q.add[k][v]-=w;
    mt19937_64 rng(142323019);for(int i=0;i<n;i++)key[i]=rng();
    memo.resize(1<<18);Seq p;Quote::State first;first.start(q);
    try{visit(first,p,0);complete=true;}catch(const runtime_error&){}
 }
};
}
