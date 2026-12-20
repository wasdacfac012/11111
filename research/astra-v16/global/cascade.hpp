#pragma once
#include "jumps.hpp"
namespace cascade {
using namespace routing;
using namespace interlock;
struct Chart:jumps::Chart{
   Seq fold(){
      int root=start(0,0);records[root].score=0;
      int first[Max],id[Max],origin[portable::B];double init[portable::B];
      I64 amount[portable::N];amount[0]=0;
      double value[portable::N][portable::B];unsigned word[portable::N][portable::B];
      for(int v=0;v<int(layer.size());v++){
         if(sec()>until)return {};
         auto &src=layer[v];int head=src.offset,count=0;
         for(int i=0;i<int(src.tail.size());i++)if(records[head+i].score>Bad/2)id[count++]=i;
         if(!count)continue;
         labels++;
         for(auto e:src.exits){
            auto &out=layer[e.to];auto&b=cells[e.id];int h=b.n,full=(1<<h)-1;
            auto*row=records.data()+head;
            int allowed[portable::B]{};
            for(int i=0;i<h;i++){
               int x=b.id[i],lo=max(0,Lo[x]-src.pos),hi=min(h-1,Hi[x]-src.pos);
               if(lo>hi)break;
               for(int t=lo;t<=hi;t++)allowed[t]|=1<<i;
            }
            if(!allowed[0])continue;
            ++mats;
            for(int i=0;i<h;i++){
               init[i]=Bad;origin[i]=-1;
               if((allowed[0]>>i&1)&&!b.constraint[i])for(int l=0;l<count;l++){
                  int r=id[l];double cand=row[r].score+w[src.tail[r]][b.id[i]];
                  if(cand>init[i])init[i]=cand,origin[i]=head+r;
               }
            }
            for(int s=1;s<=full;s++){
               int low=__builtin_ctz(s);amount[s]=amount[s&(s-1)]+job[b.id[low]].tok;
               int mask=allowed[__builtin_popcount(s)-1];
               for(int z=s;z;z&=z-1){
                  int j=__builtin_ctz(z),prev=s^(1<<j);
                  double &dst=value[s][j];dst=Bad;
                  if(!(mask>>j&1)||(b.constraint[j]&prev)!=b.constraint[j])continue;
                  if(!prev){dst=init[j];word[s][j]=j;continue;}
                  int arg=-1;
                  for(int r=prev;r;r&=r-1){
                     int k=__builtin_ctz(r);double val=value[prev][k]+w[b.id[k]][b.id[j]];
                     if(val>dst)dst=val,arg=k;
                  }
                  if(arg>=0){
                     dst-=rate*(amount[prev]*job[b.id[j]].fee);
                     word[s][j]=(word[prev][arg]<<3)|j;
                  }
               }
            }
            double bill=rate*(b.p*src.tok);
            for(int j=0;j<h;j++)if(value[full][j]>Bad/2){
               auto &dst=records[out.offset+out.code[b.id[j]]-1];
               double z=value[full][j]-bill;unsigned t=word[full][j];
               if(z>dst.score)dst={z,origin[t>>(3*(h-1))],e.id,t};
            }
         }
      }
      int goal=-1;
      for(int i=layer.back().offset;i<int(records.size());i++)if(records[i].score>Bad/2&&(goal<0||records[i].score>records[goal].score))goal=i;
      if(goal<0)return {};
      Seq q;
      while(goal!=root){
         auto&d=records[goal];auto&b=cells[d.id];unsigned text=d.path;
         for(int j=0;j<b.n;j++){q.push_back(b.id[text&7]);text>>=3;}
         goal=d.parent;
      }
      reverse(q.begin(),q.end());assert(eval(q).bill!=INF);return q;
   }
};
}
