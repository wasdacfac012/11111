// Bipartite conflict accounting for simultaneously selecting row and column taxes.
#pragma once
#include "certtax.hpp"
namespace certmatch {
struct Network {
 struct Arc {int j,index;L left;};
 vector<vector<Arc>> adj;
 vector<int> level,cursor,queue;
 explicit Network(int n):adj(n),level(n),cursor(n),queue(n){}
 void link(int i,int j,L cap){
    int a=adj[i].size(),b=adj[j].size();
    adj[i].push_back({j,b,cap});adj[j].push_back({i,a,0});
 }
 bool layers(){
    fill(level.begin(),level.end(),-1);level[0]=0;queue[0]=0;
    int end=1;
    for(int q=0;q<end;++q){
       int u=queue[q];
       for(auto &a:adj[u])if(a.left>0&&level[a.j]<0)level[a.j]=level[u]+1,queue[end++]=a.j;
    }
    fill(cursor.begin(),cursor.end(),0);
    return level[1]>=0;
 }
 L send(int u,L flow){
    if(u==1)return flow;
    for(int &k=cursor[u];k<int(adj[u].size());++k){
       auto &a=adj[u][k];if(!a.left||level[a.j]!=level[u]+1)continue;
       L b=send(a.j,min(flow,a.left));
       if(b){a.left-=b;adj[a.j][a.index].left+=b;return b;}
    }
    return 0;
 }
 L cut(){L value=0;while(layers())while(L a=send(0,inf))value+=a;return value;}
};
struct Coupling:Both {
 L combine(const Table::State&s,int x=-1,int j=-1)const{
    auto &a=*t[0].base;int y=j+a.n;
    vector<pair<int,L>> v[2];L total=0;
    for(int g=0;g<a.parts;g++){
       int mask=s.live[g];
       if(x>=0){
          if(g==a.group[x])mask^=a.bit[x];
          if(g==a.group[y])mask^=a.bit[y];
       }
       int off=a.offset[g]+mask;
       for(int k=0;k<2;k++)for(int q=t[k].offsets[off];q<t[k].offsets[off+1];q++){
          auto z=t[k].terms[q];L add=min(z.sensitivity,cap);
          for(auto [w,ext]:t[k].order[z.endpoint]){
             if(w>=add)break;
             if((x<0||(ext!=x&&ext!=y))&&(s.live[a.group[ext]]&a.bit[ext])){add=w;break;}
          }
          if(add>0)v[k].push_back({z.endpoint+k*a.n,add}),total+=add;
       }
    }
    if(v[0].empty()||v[1].empty())return total;
    int l=v[0].size(),r=v[1].size();
    Network G(l+r+2);
    for(int i=0;i<l;i++)G.link(0,2+i,v[0][i].second);
    for(int j=0;j<r;j++)G.link(2+l+j,1,v[1][j].second);
    for(int i=0;i<l;i++)for(int j=0;j<r;j++){
       auto [x,dx]=v[0][i];auto [y,dy]=v[1][j];
       L penalty=a.group[x]==a.group[y]?min(dx,dy):dx+dy-2*a.gap[x][y-a.n]+a.exitCost[x]+a.exitCost[y];
       if(penalty>0)G.link(2+i,2+l+j,penalty);
    }
    return total-G.cut();
 }
};
}
