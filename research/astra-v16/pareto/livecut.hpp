#pragma once
#include "certcut.hpp"
namespace certmatch{
struct Reprice {
 int rounds=0,updated=0;
 long long touched=0;
 L collected=0;
 // The union of all current live states contains every descendant.
 void apply(Table &t,vector<Table::State*> states){
   if(states.empty())return;
   ++rounds;
   int n=t.n;vector<int> live(t.parts);
   vector<vector<int>> member(t.parts);
   vector<int> row,col;
   for(auto p:states)for(int a=0;a<t.parts;a++)live[a]|=p->live[a];
   for(int x=0;x<2*n;x++)if(live[t.group[x]]&t.bit[x]){
      member[t.group[x]].push_back(x);(x<n?row:col).push_back(x);
   }
   vector<L> extra(t.exitCost,t.exitCost+2*n);
   for(auto &v:extra)v=cap-v;
   auto slack=[&](int i,int j){return 2*t.gap[i][j-n]-t.exitCost[i]-t.exitCost[j];};
   for(int i:row)for(int j:col)if(t.group[i]!=t.group[j]){
       L gap=slack(i,j);assert(gap>=0);
       extra[i]=min(extra[i],gap);extra[j]=min(extra[j],gap);
   }
   vector<L> tax(2*n);
   // Maximum weight independent set of mutually incompatible full raises.
   // Weights are the marginal table increments of the representative prefix.
   vector<int> active[2],id(2*n);
   auto &p=*states.front();
   int count=2;
   for(int x=0;x<2*n;x++){
       int g=t.group[x],m=p.live[g];if(!(m&t.bit[x])||!extra[x])continue;
       L value=extra[x];int off=t.offset[g];
       for(int y:member[g])if((m&t.bit[y])&&((x<n)!=(y<n))){
          L w=x<n?t.gap[x][y-n]:t.gap[y][x-n];if(w>=inf)continue;
          value=min(value,2*w+t.db[off+(m^t.bit[x]^t.bit[y])]-t.db[off+m]);
       }
       if(value>0)tax[x]=value,active[x>=n].push_back(x),id[x]=count++;
   }
   Network G(count);
   for(int i:active[0])G.link(0,id[i],tax[i]);
   for(int j:active[1])G.link(id[j],1,tax[j]);
   // Same-group conflicts prevent double-counting the guaranteed improvement.
   for(int i:active[0])for(int j:active[1])if(t.group[i]==t.group[j]||tax[i]+tax[j]>slack(i,j))G.link(id[i],id[j],inf);
   L value=accumulate(tax.begin(),tax.end(),0LL)-G.cut();collected+=value;
   vector<int> changed(t.parts);
   auto lift=[&](int x,L dx){if(dx)++updated,changed[t.group[x]]=1,t.exitCost[x]+=dx;};
   for(int x:active[0])if(G.level[id[x]]>=0)lift(x,tax[x]);
   for(int y:active[1])if(G.level[id[y]]<0)lift(y,tax[y]);
   // Saturate all remaining slack, preserving every external inequality.
   for(int x:row)if(extra[x]){
       L gain=cap-t.exitCost[x];
       for(int y:col)if(t.group[x]!=t.group[y])gain=min(gain,slack(x,y));
       assert(gain>=0);lift(x,gain);
   }
   for(int y:col)if(extra[y]){
       L gain=cap-t.exitCost[y];
       for(int x:row)if(t.group[x]!=t.group[y])gain=min(gain,slack(x,y));
       assert(gain>=0);lift(y,gain);
   }
   L initial=p.extra;
   for(int g=0;g<t.parts;g++)if(changed[g]){
       L *z=t.db.data()+t.offset[g];
       for(auto q:states)q->extra-=z[q->live[g]];
       int u=live[g];int index[lim]={};
       for(int v:member[g])index[__builtin_ctz(t.bit[v])]=v;
       for(int mask=(-u)&u;mask;mask=(mask-u)&u){
          ++touched;
          int x=index[__builtin_ctz(mask)],left=mask&(mask-1);
          L best=z[left]+t.exitCost[x];
          for(int m=left;m;m&=m-1){
             int y=index[__builtin_ctz(m)];if((x<n)==(y<n))continue;
             L w=x<n?t.gap[x][y-n]:t.gap[y][x-n];
             if(w<inf)best=min(best,2*w+z[left^t.bit[y]]);
          }
          assert(best>=z[mask]);z[mask]=best;
       }
       for(auto q:states)q->extra+=z[q->live[g]];
   }
   assert(p.extra>=initial+value);
 }
};
}
