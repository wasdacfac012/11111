#include "../../standard/proof/shared.h"
Seq cover(){
 Seq parent(n,-1),visited(n,-1);
 auto augment=[&](auto&& self,int u,int stamp)->bool{
  for(int v:post[u]) if(visited[v]!=stamp){
   visited[v]=stamp;
   if(parent[v]<0||self(self,parent[v],stamp)){
    parent[v]=u;return true;
   }
  }
  return false;
 };
 for(int u:topo)augment(augment,u,u);
 return parent;
}
I64 adj[Max][Max],V[Max][Max],R[Max],C[Max],F[Max],P[Max][Max];
int nx[Max];
vector<Seq> lines;
I64 bound(){
 I64 value=-down(Wide(fixedBill)*Scale,capB);
 for(int u=0;u<n;u++){
  V[u][n]=0;V[n][u]=-Infinity;
  value+=R[u]+C[u]-P[u][nx[u]];

  if(nx[u]!=n){
    value+=max(0LL,adj[u][nx[u]]-R[u]-C[nx[u]]);
  }
 }
 for(int i=1;i<(int)lines.size();i++)for(int j=0;j<i;j++){
  for(int a=int(lines[i].size())-1;a>=0;a--)for(int b=int(lines[j].size())-1;b>=0;b--){
   int u=lines[i][a],v=lines[j][b];
   auto go=[&](int p,int q){
    if(preds[p][q]||Lo[p]>=Hi[q])return -Infinity;
    I64 l=V[nx[p]][q],r=V[q][nx[p]]+max(0LL,adj[p][q]-R[p]-C[q]);
    return max(l,r)-P[p][q];
   };
   V[u][v]=go(u,v);V[v][u]=go(v,u);
  }
  int u=lines[i][0],v=lines[j][0];
  if(V[u][v]<V[v][u])swap(u,v);
  value+=V[u][v];
 }
 return value;
}
int main(int argc,char**argv){
 assert(argc==3);
 I64 tangent=stoll(argv[1]);
 parse(tangent);
 Seq parent=cover();
 fill(nx,nx+n,n);
 for(int i=0;i<n;i++)if(parent[i]!=-1)nx[parent[i]]=i;
 for(int i=0;i<n;i++)if(parent[i]<0){
  Seq line;
  for(int u=i;u!=n;u=nx[u])line.push_back(u);
  for(int j=line.size()-1;j>=0;--j)F[line[j]]=F[nx[line[j]]]+job[line[j]].fee;
  lines.push_back(line);
 }
 for(int i=0;i<n;i++)for(int j=0;j<=n;j++)P[i][j]=down(Wide(job[i].tok)*F[j]*Scale,capB);
 for(int u=0;u<n;u++)for(int v=0;v<n;v++)adj[u][v]=(Lo[u]+1>Hi[v]||Lo[v]>Hi[u]+1||preds[u][v]||(succs[u]&preds[v]).any())?0:edge[u][v];
 ifstream in(argv[2]);
 for(int i=0;i<n;i++){
  in>>R[i]>>C[i];
  assert(in&&R[i]>=0&&C[i]>=0&&R[i]<=Scale&&C[i]<=Scale);
 }
 report(bound());
}
