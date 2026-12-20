// Lower bounds for a minimum-cost assignment after arbitrary row/column deletions.
// Input costs in [-1e11,1e11], up to 501 rows. A missing edge has cost inf.
// Integer dual; all returned bounds scaled by 2 for half-price sharing.
#pragma once
#include <bits/stdc++.h>
namespace certmatch{
using namespace std;
using L=long long;
static constexpr L inf=1LL<<58,cap=100000000000000LL;
static constexpr int N=501,lim=14;
struct Table{
 int n=0,parts=0;
 int row[N]{},col[N]{},group[2*N]{},bit[2*N]{},offset[N]{};
 L u[N]{},v[N]{},cost[N][N]{},gap[N][N]{},exitCost[2*N]{};
 vector<L> db;
 struct State{uint16_t live[N]{};L price=0,extra=0;L bound()const{return price+extra;}} root;
 bool solve(){
   // Hungarian shortest augmenting path, 1-based auxiliary columns.
   int mate[N+1]{},before[N+1]{};L U[N+1]{},V[N+1]{};
   for(int first=1;first<=n;first++){
      bool closed[N+1]{};L dist[N+1];fill_n(dist,n+1,inf);
      mate[0]=first;int y=0;
      while(mate[y]){
         closed[y]=true;L best=inf;int next=-1;
         int x=mate[y];
         for(int j=1;j<=n;j++)if(!closed[j]){
            L a=cost[x-1][j-1];
            if(a<inf&&a-U[x]-V[j]<dist[j])dist[j]=a-U[x]-V[j],before[j]=y;
            if(dist[j]<best||(dist[j]==best&&next>0&&!mate[j]&&mate[next]))best=dist[j],next=j;
         }
         if(next<0||best>=inf)return false;
         for(int j=0;j<=n;j++){
            if(closed[j])U[mate[j]]+=best,V[j]-=best;
            else if(dist[j]<inf)dist[j]-=best;
         }
         y=next;
      }
      for(;y;){int p=before[y];mate[y]=mate[p];y=p;}
   }
   for(int j=0;j<n;j++)row[mate[j+1]-1]=j,col[j]=mate[j+1]-1;
   for(int i=0;i<n;i++)u[i]=U[i+1],v[i]=V[i+1];
   return true;
 }
 bool build(int dim,int limit=lim,bool balanced=true){
   n=dim;assert(1<=n&&n<=N&&2<=limit&&limit<=lim);
   parts=0;db.clear();root={};
   if(!solve())return false;
   // Shift a matched pair until its cheapest incoming and outgoing alternatives meet.
   // This preserves every matched equality and never makes a reduced cost negative.
   if(balanced)for(int pass=0;pass<2;pass++)for(int i=0;i<n;i++){
      const int j=row[i];L a=inf,b=inf;
      for(int k=0;k<n;k++){
         if(k!=j&&cost[i][k]<inf)a=min(a,cost[i][k]-u[i]-v[k]);
         if(k!=i&&cost[k][j]<inf)b=min(b,cost[k][j]-u[k]-v[j]);
      }
      if(max(a,b)<inf){
         L shift=(a-b)/2;
         u[i]+=shift;v[j]-=shift;
      }
   }
   struct Item{L w;int x,y;};
   vector<Item> list;vector<vector<int>> members(n);
   for(int i=0;i<n;i++){
      members[i]={i,n+row[i]};group[i]=group[n+row[i]]=i;
      root.price+=2*(u[i]+v[i]);
      for(int j=0;j<n;j++){
         gap[i][j]=cost[i][j]>=inf?inf:cost[i][j]-u[i]-v[j];
         assert(gap[i][j]>=0&&(row[i]!=j||gap[i][j]==0));
         if(j!=row[i]&&gap[i][j]<inf)list.push_back({gap[i][j],i,n+j});
      }
   }
   sort(list.begin(),list.end(),[](const Item&a,const Item&b){return tie(a.w,a.x,a.y)<tie(b.w,b.x,b.y);});
   for(auto e:list){
      int a=group[e.x],b=group[e.y];if(a==b)continue;
      if(members[a].size()+members[b].size()>size_t(limit))continue;
      if(members[a].size()<members[b].size())swap(a,b);
      for(int q:members[b])members[a].push_back(q),group[q]=a;
      members[b].clear();
   }
   // In doubled units the minimum outgoing slack is a feasible half-price.
   fill_n(exitCost,2*n,cap);
   for(auto e:list)if(group[e.x]!=group[e.y]){
      exitCost[e.x]=min(exitCost[e.x],e.w);
      exitCost[e.y]=min(exitCost[e.y],e.w);
   }
   // Increase each nonnegative price as much as all external inequalities permit.
   // Record the original and then the updated prices for independent checks.
   if(balanced){
      vector<L> m(2*n,cap);
      for(auto e:list)if(group[e.x]!=group[e.y])m[e.x]=min(m[e.x],2*e.w-exitCost[e.y]);
      for(auto e:list)if(group[e.x]!=group[e.y])m[e.y]=min(m[e.y],2*e.w-m[e.x]);
      copy(m.begin(),m.end(),exitCost);
   }
   for(auto e:list)if(group[e.x]!=group[e.y])assert(exitCost[e.x]+exitCost[e.y]<=2*e.w);
   for(auto &vs:members)if(!vs.empty()){
      int c=parts++,size=vs.size(),full=(1<<size)-1;
      for(int k=0;k<size;k++)group[vs[k]]=c,bit[vs[k]]=1<<k;
      offset[c]=db.size();db.resize(db.size()+full+1);
      L *z=db.data()+offset[c];
      for(int mask=1;mask<=full;mask++){
         int x=vs[__builtin_ctz(mask)],left=mask&(mask-1);
         L best=z[left]+exitCost[x];
         for(int m=left;m;m&=m-1){
            int y=vs[__builtin_ctz(m)];
            if((x<n)==(y<n))continue;
            L w=x<n?gap[x][y-n]:gap[y][x-n];
            if(w<inf)best=min(best,2*w+z[left^bit[y]]);
         }
         z[mask]=best;
      }
      assert(z[full]==0);
      root.live[c]=full;
   }
   return true;
 }
 inline L adjustment(const State&s,int x,int j)const{
    int y=n+j,a=group[x],b=group[y],h=s.live[a],k=s.live[b];
    assert((h&bit[x])&&(k&bit[y]));
    const L *f=db.data()+offset[a],*g=db.data()+offset[b];
    if(a==b)return f[h^bit[x]^bit[y]]-f[h];
    return f[h^bit[x]]-f[h]+g[k^bit[y]]-g[k];
 }
 inline L query(const State&s,int x,int j)const{
    return s.bound()-2*(u[x]+v[j])+adjustment(s,x,j);
 }
 inline void erase(State&s,int x,int j)const{
    s.extra+=adjustment(s,x,j);
    s.price-=2*(u[x]+v[j]);
    s.live[group[x]]^=bit[x];
    s.live[group[n+j]]^=bit[n+j];
 }
};
}
