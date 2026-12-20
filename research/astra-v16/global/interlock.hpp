#pragma once
#include "portable.hpp"
namespace interlock {
using namespace routing;
using namespace portable;
using Bits=bitset<Max>;
struct Graph:Solver {
 struct Jump{int to,id,need,action;};
 struct Node{
    Bits set;int pos=0;I64 tok=0;int offset;
    vector<Jump> exits;
    Seq tail;short code[Max]{};
    void add(int x){if(!code[x]){tail.push_back(x);code[x]=tail.size();}}
 };
 struct Choice{double score=Bad;int parent=-1,id;unsigned path;};
 vector<Node> layer;vector<Choice> records;
 vector<Bits> chosen;int axis[Max];
 int count=0;
 int create(Bits set){
    int id=layer.size();layer.emplace_back();auto&v=layer.back();v.set=set;v.pos=set.count();
    for(int x=set._Find_first();x<n;x=set._Find_next(x))v.tok+=job[x].tok;
    return id;
 }
 int atom(Bits set){
    Group q;
    for(int x=set._Find_first();x<n;x=set._Find_next(x))q.id[q.n++]=x,q.o+=job[x].tok,q.p+=job[x].fee;
    assert(q.n>=1&&q.n<=B);
    for(int j=0;j<q.n;j++)for(int i=0;i<q.n;i++)if(preds[q.id[j]][q.id[i]])q.constraint[j]|=1<<i;
    int a=cells.size();cells.push_back(move(q));return a;
 }
 bool connect(int u,int v,const Bits&set,int act=-1){
    Bits need;
    for(int x=set._Find_first();x<n;x=set._Find_next(x))need|=preds[x];
    need&=~set;need&=~layer[u].set;
    int r=0;
    for(int x=need._Find_first();x<n;x=need._Find_next(x)){
       if(axis[x]<0)return false;r|=1<<axis[x];
    }
    int a=act<0?atom(set):act;
    layer[u].exits.push_back({v,a,r,act});
    for(int j=0;j<cells[a].n;j++)layer[v].add(cells[a].id[j]);
    return true;
 }
 bool build(const vector<vector<Bits>>&bands,const vector<Bits>&move){
    layer.clear();cells.clear();blocks.clear();overflow=false;chosen=move;
    fill_n(axis,n,-1);k=chosen.size();assert(k<=K);end=1<<k;
    for(int i=0;i<k;i++){
       int a=atom(chosen[i]);assert(a==i);
       for(int j=0;j<cells[a].n;j++)axis[cells[a].id[j]]=i;
    }
    freeLen[0]=0;freeTok[0]=0;
    for(int s=1;s<end;s++){
       int a=__builtin_ctz(s),t=s&(s-1);freeLen[s]=freeLen[t]+cells[a].n;freeTok[s]=freeTok[t]+cells[a].o;
    }
    Seq prev{create({})};layer.front().add(n);
    for(const auto&z:bands){
       Seq next;
       for(auto&set:z){
          auto v=create(set);
          for(int u:prev)if((layer[u].set&~set).none())connect(u,v,set&~layer[u].set);
          next.push_back(v);
       }
       prev.swap(next);
    }
    assert(prev.size()==1);
    int work=0;
    for(int i=0;i<int(layer.size());i++){
       for(int j=0;j<k;j++)connect(i,i,chosen[j],j);
       auto&v=layer[i];v.offset=work;work+=v.tail.size()*end;
       if(work>3500000)return false;
    }
    records.assign(work,{});return work>0;
 }
 int start(int j,int mask)const{return layer[j].offset+mask*layer[j].tail.size();}
 Seq optimize(){
    int root=start(0,0);records[root].score=0;
    for(int v=0;v<int(layer.size());v++){
       if(sec()>until)return {};
       auto&src=layer[v];
       for(int s=0;s<end;s++){
          int begin=start(v,s),length=src.tail.size(),pos=src.pos+freeLen[s],valid=0;
          int id[Max];I64 tok=src.tok+freeTok[s];
          for(int i=0;i<length;i++)if(records[begin+i].score>Bad/2)id[valid++]=i;
          if(!valid)continue;
          ++labels;
          for(auto edge:src.exits){
             if(edge.need&~s)continue;
             int next=s;
             if(edge.action>=0){
                int bit=1<<edge.action;if(s&bit)continue;next|=bit;
             }
             int a=edge.id;auto&b=cells[a];
             auto*P=get(a,pos);if(overflow)return {};if(!P)continue;
             int to=start(edge.to,next);auto&out=layer[edge.to];
             double bill=rate*(b.p*tok);
             for(int f=0;f<b.n;f++){
                double best=Bad;int source=-1;
                for(int j=0;j<valid;j++){
                   int z=id[j];double val=records[begin+z].score+w[src.tail[z]][b.id[f]];
                   if(val>best)best=val,source=begin+z;
                }
                for(int j=0;j<b.n;j++)if(P->val[f][j]>Bad/2){
                   auto&d=records[to+out.code[b.id[j]]-1];
                   double val=best+P->val[f][j]-bill;
                   if(val>d.score)d={val,source,a,P->text[f][j]};
                }
                joins+=b.n+valid;
             }
          }
       }
    }
    int last=start(layer.size()-1,end-1),goal=-1;
    for(int i=last;i<int(records.size());i++)if(records[i].score>Bad/2&&(goal<0||records[i].score>records[goal].score))goal=i;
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
