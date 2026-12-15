#include "shared.h"
using Mask=uint64_t;

int solve(){
 struct Prefix{Mask used;I64 tok;int head;};
 struct Label{I64 val;int u,prev;};
 vector<Prefix> old={{0,0,0}},rows;
 vector<Label> prev={{0,n,-1}},next;
 const int size=1<<21;
 static int slot[size],stamp[size];
 Mask bit[Max]={},active=0;
 for(int k=0;k<n;k++){
  int list[Max],count=0;
  Mask need[Max]={},due=0;
  for(int v=0;v<n;v++){
   if(Lo[v]==k){
    if(active==~Mask(0))return 2;
    bit[v]=~active&(active+1);
    active|=bit[v];
   }
   if(Lo[v]<=k&&Hi[v]>=k){
    list[count++]=v;
    if(Hi[v]==k)due|=bit[v];
   }
  }
  for(int j=0;j<count;j++){
   int u=list[j];for(int v:pre[u])if(Hi[v]>=k)need[u]|=bit[v];
  }
  rows.clear();next.clear();
  for(auto& p:old){
   Mask missing=due&~p.used;
   if(missing&(missing-1))continue;
   for(int z=0;z<count;z++){
    int u=list[z];
    if((p.used&bit[u])||(need[u]&~p.used)||(missing&&bit[u]!=missing))continue;
    Mask q=(p.used|bit[u])&~due;
    unsigned id=(q*0x9e3779b97f4a7c15ULL)>>(64-21);
    while(stamp[id]==k+1&&rows[slot[id]].used!=q)id=(id+1)&(size-1);
    if(stamp[id]!=k+1){
     stamp[id]=k+1;slot[id]=rows.size();rows.push_back({q,p.tok+job[u].tok,-1});
     if(rows.size()>size*.65)return 3;
    }
    auto& r=rows[slot[id]];
    I64 opt=-Infinity;
    for(int i=p.head;i>=0;i=prev[i].prev)opt=max(opt,prev[i].val+edge[prev[i].u][u]);
    next.push_back({opt-down(Wide(p.tok)*job[u].fee*Scale,capB),u,r.head});r.head=next.size()-1;
   }
  }
  active&=~due;

  prev.swap(next);old.swap(rows);
 }
 I64 best=-Infinity;
 for(auto& v:prev)best=max(best,v.val);
 assert(best>-Infinity);
 report(best-down(Wide(fixedBill)*Scale,capB));
 return 0;
}
int main(int argc,char**argv){
 assert(argc==2);
 parse(stoll(argv[1]));
 return solve();
}
