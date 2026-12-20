// Same-side assignment exit corrections. Intended for small exact search.
#pragma once
#include "certmatch.hpp"
namespace certmatch {
struct Tax {
 const Table *base=nullptr;
 int side=0;
 vector<vector<pair<L,int>>> order;
 // Given a live group mask, list only vertices that have to exit in every minimizer.
 struct Term {int endpoint;L sensitivity;};
 vector<int> offsets;
 vector<Term> terms;
 void build(const Table&a,int columns){
    base=&a;side=columns;order.assign(a.n,{});offsets.assign(a.db.size()+1,0);terms.clear();
    vector<vector<int>> members(a.parts);
    for(int x=0;x<2*a.n;x++)members[a.group[x]].push_back(x);
    for(int i=0;i<a.n;i++)for(int j=0;j<a.n;j++){
       int y=a.n+j;
       if(a.group[i]!=a.group[y]&&a.gap[i][j]<inf){
          L slack=2*a.gap[i][j]-a.exitCost[i]-a.exitCost[y];
          assert(slack>=0);
          if(columns)order[j].push_back({slack,i});
          else order[i].push_back({slack,y});
       }
    }
    for(auto &row:order)sort(row.begin(),row.end());
    for(int g=0;g<a.parts;g++){
       int off=a.offset[g];
       for(int mask=0;mask<=a.root.live[g];mask++){
          offsets[off+mask]=terms.size();
          for(int x:members[g])if((x>=a.n)==columns&&(mask&a.bit[x])){
             L best=inf;
             for(int y:members[g])if((y>=a.n)!=columns&&(mask&a.bit[y])){
                L gap=columns?a.gap[y][x-a.n]:a.gap[x][y-a.n];
                if(gap<inf)best=min(best,2*gap+a.db[off+(mask^a.bit[x]^a.bit[y])]);
             }
             if(best>a.db[off+mask])terms.push_back({x%a.n,best-a.db[off+mask]});
          }
       }
    }
    offsets.back()=terms.size();
 }
 L query(const Table::State&s,int deletingRow=-1,int deletingCol=-1)const {
    auto &a=*base; L total=0;int x=deletingRow,y=a.n+deletingCol;
    for(int g=0;g<a.parts;g++){
       int mask=s.live[g];
       if(deletingRow>=0){
          if(g==a.group[x])mask^=a.bit[x];
          if(g==a.group[y])mask^=a.bit[y];
       }
       int off=a.offset[g]+mask;
       for(int q=offsets[off];q<offsets[off+1];q++){
          auto t=terms[q];L add=min(t.sensitivity,cap);
          for(auto [w,ext]:order[t.endpoint]){
             if(w>=add)break;
             if((deletingRow<0||(ext!=x&&ext!=y))&&(s.live[a.group[ext]]&a.bit[ext])){add=w;break;}
          }
          total+=add;
       }
    }
    return total;
 }
};
struct Both {
 Tax t[2];
 void build(const Table&a){ t[0].build(a,0);t[1].build(a,1); }
 L query(const Table::State &s,int x=-1,int y=-1)const{return max(t[0].query(s,x,y),t[1].query(s,x,y));}
};
}
