// Exact budget conflict under forced contiguous blocks, independent of
// arc-score approximations. The partition may include singleton blocks.
// All bills use integer arithmetic. No precedence/window relaxation is
// required in the proof (ignores those additional constraints safely).
#ifndef ASTRA_BUDGET_CONFLICT_HPP
#define ASTRA_BUDGET_CONFLICT_HPP
#include <algorithm>
#include <cstdint>
#include <vector>
#include <stdexcept>
#include <numeric>
namespace budget_conflict {
using L=long long;
using Seq=std::vector<int>;
struct Job{L o,p;};
struct Evidence{
 L lowerBound=0;
 std::vector<int> forcedBlocks;
 bool originalInfeasible=false;
 bool proved=false;
};
struct Model{
 struct B{L o=0,p=0,bill=0;};
 std::vector<Seq> parts;
 std::vector<Job> j;
 std::vector<B> blocks;
 L fixed=0,base=0;
 std::vector<L> u;
 std::vector<std::vector<L>> k;
 static L pair(L a,L b,L c,L d){return std::min(a*d,c*b);}
 Model(const std::vector<Job>&jobs,const std::vector<Seq>&partition,L F):parts(partition),j(jobs),fixed(F){
    int n=j.size(),m=parts.size();
    blocks.resize(m);u.resize(m);k.assign(m,std::vector<L>(m));
    std::vector<char>seen(n);base=fixed;
    for(int a=0;a<m;a++){
       L b0=0;
       for(int i=0;i<int(parts[a].size());i++){
          int x=parts[a][i];if(x<0||x>=n||seen[x])throw std::logic_error("partition");seen[x]=1;
          auto&z=blocks[a];z.bill+=z.o*j[x].p;z.o+=j[x].o;z.p+=j[x].p;
          for(int v=0;v<i;v++){int y=parts[a][v];b0+=pair(j[x].o,j[x].p,j[y].o,j[y].p);}
       }
       base+=b0;u[a]=blocks[a].bill-b0;
    }
    for(char x:seen)if(!x)throw std::logic_error("missing task");
    for(int a=0;a<m;a++)for(int b=a+1;b<m;b++){
       const auto&A=blocks[a];const auto&B=blocks[b];
       L crossBase=0,sA=0,sB=0;
       for(int x:parts[a]){
         sB+=pair(j[x].o,j[x].p,B.o,B.p);
         for(int y:parts[b])crossBase+=pair(j[x].o,j[x].p,j[y].o,j[y].p);
       }
       for(int y:parts[b])sA+=pair(A.o,A.p,j[y].o,j[y].p);
       const L ab=pair(A.o,A.p,B.o,B.p);
       u[a]+=sA-crossBase;u[b]+=sB-crossBase;
       k[a][b]=k[b][a]=ab-sA-sB+crossBase;base+=crossBase;
    }
 }
 L lower(const std::vector<char>&selected)const{
    L v=base;
    for(int a=0;a<int(parts.size());a++)if(selected[a]){
       v+=u[a];for(int b=0;b<a;b++)if(selected[b])v+=k[a][b];
    }
    return v;
 }
 Evidence extract(L cap)const{
    Evidence proof;
    if(base>cap){proof.lowerBound=base;proof.proved=true;proof.originalInfeasible=true;return proof;}
    int m=parts.size();std::vector<char>on(m,1);for(int i=0;i<m;i++)if(parts[i].size()<2)on[i]=0;
    L v=lower(on);proof.lowerBound=v;
    if(v<=cap)return proof;
    std::vector<L>margin=u;
    for(int a=0;a<m;a++)if(on[a])for(int b=0;b<m;b++)if(on[b])margin[a]+=k[a][b];
    // Any removed group must leave the lower bound strictly above cap.
    // Repeated removal leads to an inclusion-minimal valid support in
    // block space, not necessarily a minimum-cardinality edge support.
    for(;;){
       int a=-1;
       for(int i=0;i<m;i++)if(on[i]){
          if(margin[i]<0)throw std::logic_error("nonmonotone budget model");
          if(v-margin[i]>cap && (a<0||
            __int128(margin[i])*(parts[a].size()-1)<__int128(margin[a])*(parts[i].size()-1)))a=i;
       }
       if(a<0)break;
       on[a]=0;v-=margin[a];
       for(int b=0;b<m;b++)if(on[b])margin[b]-=k[a][b];
    }
    if(v!=lower(on)||v<=cap)throw std::logic_error("budget extraction inconsistency");
    proof.lowerBound=v;proof.proved=true;
    for(int i=0;i<m;i++)if(on[i])proof.forcedBlocks.push_back(i);
    return proof;
 }
};
}
#endif
