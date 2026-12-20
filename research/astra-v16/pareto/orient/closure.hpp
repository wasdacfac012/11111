#pragma once
#include "../../src/io.hpp"
namespace orientation {
using namespace routing;
using Mask=bitset<Max>;
using L=I64;
struct Flow{
 struct Cell{L left;int dest,next;};
 vector<Cell> g;vector<int> head,cur,layer,queue;
 Flow(int size):head(size,-1),cur(size),layer(size),queue(size){}
 int link(int a,int b,L cap){
    int id=g.size();g.push_back({cap,b,head[a]});head[a]=id;
    g.push_back({0,a,head[b]});head[b]=id+1;return id;
 }
 bool bfs(){
    fill(layer.begin(),layer.end(),-1);queue[0]=0;layer[0]=0;
    int t=1;
    for(int p=0;p<t;p++){
       int u=queue[p];if(layer[1]>=0&&layer[u]>=layer[1])break;
       for(int j=head[u];j>=0;j=g[j].next){
          auto &a=g[j];
          if(a.left&&layer[a.dest]<0)queue[t++]=a.dest,layer[a.dest]=layer[u]+1;
       }
    }
    cur=head;return layer[1]>=0;
 }
 L dfs(int u,L take){
    if(u==1)return take;
    for(int &j=cur[u];j>=0;j=g[j].next){
       Cell &a=g[j];
       if(a.left&&layer[a.dest]==layer[u]+1){
          L b=dfs(a.dest,min(take,a.left));
          if(b){a.left-=b;g[j^1].left+=b;return b;}
       }
    }
    return 0;
 }
 L run(){L value=0;while(bfs())while(L d=dfs(0,INF))value+=d;return value;}
};
struct Quote{
#ifdef STORE_TRIPLES
 struct Span{int u,k,v;L w;};
 vector<Span> terms;
#endif
 Mask past[Max],future[Max];
 L base=0,smith=0,gain=0;
 L D[Max][Max]{},add[Max][Max]{},forced[Max][Max]{};
 L X[Max][Max]{},Y[Max][Max]{};
 int id[Max][Max]{},edge[Max][Max]{},votes[Max]{},nodes=2,links=0,active=0;
 int before[Max],after[Max];
 void setup(bool useFlow=true,bool allWindows=true){
    for(int i=0;i<n;i++){
       past[i]=preds[i];future[i]=succs[i];
       for(int j=0;j<n;j++)if(i!=j&&Hi[j]<=Lo[i])past[i][j]=1,future[j][i]=1;
    }
    for(int k=0;k<n;k++)for(int i=0;i<n;i++)if(past[i][k])past[i]|=past[k];
    for(int k=0;k<n;k++)for(int i=0;i<n;i++)if(future[i][k])future[i]|=future[k];
    base=smith=2*fixedBill;
#ifdef CLOSURE_COMPRESS
    Seq order=topo;
    if(order.empty()){order.resize(n);iota(order.begin(),order.end(),0);}
    stable_sort(order.begin(),order.end(),[](int i,int j){return flip(job[i],job[j])>0;});
    int index[Max];for(int i=0;i<n;i++)index[order[i]]=i;
    for(int i=0;i<n;i++){
       before[i]=after[i]=index[i];
       for(int j=0;j<n;j++){
          if(past[i][j])after[i]=max(after[i],index[j]);
          if(future[i][j])before[i]=min(before[i],index[j]);
       }
    }
#endif
    vector<pair<int,int>> pair={{-1,-1},{-1,-1}};
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
       L c=job[i].tok*job[j].fee,p=job[j].tok*job[i].fee;
       if(i<j)smith+=2*min(c,p);
       if(past[j][i])base+=2*c;
       else if(!past[i][j]){
          base+=min(c,p);
#ifdef CLOSURE_COMPRESS
          if(before[i]>=after[j]||before[j]>=after[i]){
             D[i][j]=2*max(0LL,c-p);
             votes[i]+=2*(index[j]<index[i]);
             continue;
          }
#endif
          id[i][j]=nodes++;pair.emplace_back(i,j);
       }
    }
    Flow f(nodes);
    vector<std::pair<int,int>> relations;
    if(useFlow)for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(future[i][j]&&(future[i]&past[j]).none())
        if(preds[j][i]||allWindows)relations.emplace_back(i,j);
    constexpr int maxClauses=2600000;
    if(2LL*n*relations.size()>maxClauses)stable_sort(relations.begin(),relations.end(),[](auto a,auto b){
        return flip(job[a.first],job[a.second])<flip(job[b.first],job[b.second]);
    });
    f.g.reserve(2LL*(nodes+min<long long>(maxClauses,2LL*n*relations.size())));
    for(int h=2;h<nodes;h++){
       auto [i,j]=pair[h];L val=flip(job[i],job[j]);
       edge[i][j]=val>=0?f.link(0,h,val):f.link(h,1,-val);
    }
    for(auto [i,j]:relations){
       if(links+2*n>maxClauses)break;
       for(int k=0;k<n;k++){
          if(!id[i][k]||!id[j][k])continue;
          f.link(id[j][k],id[i][k],INF);f.link(id[k][i],id[k][j],INF);links+=2;
       }
    }
    gain=f.run();base+=gain;
    for(int h=2;h<nodes;h++){
       auto [i,j]=pair[h];int e=edge[i][j];
       if(flip(job[i],job[j])>=0)D[j][i]+=f.g[e].left;
       else D[i][j]+=f.g[e].left;
       votes[i]+=int(f.layer[h]<0)+int(f.layer[id[j][i]]>=0);
       for(int a=f.head[h];a!=-1;a=f.g[a].next){
          auto &b=f.g[a];if((a&1)||b.dest==1)continue;
          L paid=f.g[a^1].left;if(!paid)continue;
          auto [x,y]=pair[b.dest];++active;
#ifdef STORE_TRIPLES
          if(i==x)terms.push_back({j,i,y,paid});else terms.push_back({x,j,i,paid});
#endif
#ifdef PRINT_RIBBONS
          if(i==x)cout<<j<<" "<<i<<" "<<y<<" "<<paid<<"\n";
          else cout<<x<<" "<<j<<" "<<i<<" "<<paid<<"\n";
#endif
          if(i==x)add[i][j]+=paid,add[i][y]-=paid;
          else add[j][x]+=paid,add[j][i]-=paid;
       }
    }
    for(int i=0;i<n;i++)votes[i]+=2*int(past[i].count());
 }
 void directions(){
    for(int i=0;i<n;i++)for(int a=0;a<n;a++){
       if(i==a||past[i][a])for(int k=0;k<n;k++)X[i][k]+=D[a][k];
       if(i==a||future[i][a])for(int k=0;k<n;k++)Y[i][k]+=D[k][a];
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
       if(past[i][j]){forced[i][j]=INF;continue;}
       L loss=0;
       for(int k=0;k<n;k++){
          if(k==j||future[j][k])loss+=X[i][k];
          else if(k!=i&&!past[i][k])loss+=min(X[i][k],Y[j][k]);
       }
       forced[i][j]=loss;
    }
 }
 struct State{
    Mask seen;L inc[Max]{},value=0;
    void start(const Quote&q){
       value=q.base;
       for(int i=0;i<n;i++)inc[i]=accumulate(q.D[i],q.D[i]+n,0LL);
    }
    void take(const Quote&q,int i){
       assert(inc[i]>=0&&!seen[i]);value+=inc[i];seen.set(i);
       for(int j=0;j<n;j++)if(!seen[j])inc[j]+=q.add[j][i]-q.D[j][i];
    }
 };
 Seq construct(int mode)const{
    State s;s.start(*this);Seq p;
    for(int t=0;t<n;t++){
       int count[Max]{},last=n-1,x=-1;
       for(int j=0;j<n;j++)if(!s.seen[j])++count[Hi[j]];
       for(int i=t,k=t;i<n;i++)if((k+=count[i])>i){last=i;break;}
       for(int j=0;j<n;j++)if(!s.seen[j]&&Lo[j]<=t&&Hi[j]<=last&&(past[j]&~s.seen).none()){
          if(x<0){x=j;continue;}
          L test=mode==0?flip(job[j],job[x]):mode==1?votes[x]-votes[j]:s.inc[x]-s.inc[j];
          if(test>0||(!test&&flip(job[j],job[x])>0))x=j;
       }
       if(x<0||Hi[x]<t)return {};
       s.take(*this,x);p.push_back(x);
    }
    assert(s.value==2*eval(p).bill);return p;
 }
};
}
