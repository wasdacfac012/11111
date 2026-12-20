#pragma once
#include "interlock.hpp"
namespace jumps {
using namespace routing;
using namespace interlock;
struct Chart:Graph{
 bool build_jumps(const vector<vector<Bits>>&bands,int jump){
   layer.clear();cells.clear();blocks.clear();overflow=false;chosen.clear();
   fill_n(axis,n,-1);k=0;end=1;freeLen[0]=0;freeTok[0]=0;
   vector<int> head(n+2);
   head[0]=create({});layer.front().add(n);
   for(int t=1;t<=n;t++){
      head[t]=layer.size();
      for(const auto&s:bands[t])create(s);
      if(layer.size()>15000)return false;
   }
   head[n+1]=layer.size();
   assert(head[n]+1==head[n+1]);
   for(int t=1;t<=n;t++){
      if(sec()>=until)return false;
      for(int v=head[t];v<head[t+1];v++){
         auto &b=layer[v];
         for(int u=head[max(0,t-jump)];u<head[t];u++){
            auto&a=layer[u];
            if((a.set&~b.set).none())connect(u,v,b.set&~a.set);
            if(cells.size()>38000)return false;
         }
      }
   }
   int work=0;
   for(auto&v:layer){v.offset=work;work+=v.tail.size();if(work>3000000)return false;}
   records.assign(work,{});return work>0;
 }
};
}
