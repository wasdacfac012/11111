#include <bits/stdc++.h>
using namespace std;
const int N=10,K=10;
int n;
bitset<N> preds[N],succs[N];
#include "clash.inc"
struct Data{
 int m=0,l[K]{},at[K][N]{},axis[N]{},rank[N]{};
 bool reverse=false;
 float projected[N][N]{},supply[N]{},demand[N]{};
};
int main(){
 mt19937 rng(361325);
 long long loops=0,top=0,adj=0,disjoint=0,clashes=0;
 double err=0;
 for(int rep=0;rep<360;rep++){
    n=4+rng()%5;Data d;
    d.m=2+rng()%(n-1);
    for(int x=0;x<n;x++){
       preds[x].reset();succs[x].reset();int a=d.axis[x]=x<d.m?x:rng()%d.m;
       d.rank[x]=d.l[a];d.at[a][d.l[a]++]=x;
       for(int y=0;y<x;y++)if(d.axis[y]==a||rng()%4==0){
          preds[x][y]=true;preds[x]|=preds[y];
       }
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(preds[i][j])succs[j][i]=1;
    for(int rev=0;rev<2;rev++){
       d.reverse=rev;
       if(rev)for(int c=0;c<d.m;c++){
          reverse(d.at[c],d.at[c]+d.l[c]);
          for(int i=0;i<d.l[c];i++)d.rank[d.at[c][i]]=i;
       }
       vector<int> p(n);iota(p.begin(),p.end(),0);
       bool witness[N][N]{},joint[N][N][N][N]{};
       do{
          loops++;
          bitset<N> seen;bool legal=true;
          for(int x:p){
             if(((rev?succs[x]:preds[x])&~seen).any()){legal=false;break;}
             seen[x]=true;
          }
          if(!legal)continue;top++;
          for(int i=1;i<n;i++){
             witness[p[i-1]][p[i]]=true;
             for(int j=1;j<n;j++)joint[p[i-1]][p[i]][p[j-1]][p[j]]=true;
          }
       }while(next_permutation(p.begin(),p.end()));
       fill_n(d.supply,n,0.f);fill_n(d.demand,n,0.f);
       for(int x=0;x<n;x++)for(int y=0;y<n;y++){
          float w=d.projected[x][y]=witness[x][y]?float(rng()%1000)/1000:0;
          d.supply[x]+=w;d.demand[y]+=w;
       }
       clash.init(d);clash.rebuild(d);
       for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(witness[x][y]){
          adj++;
          double expected=0;
          auto before=preds[x]|preds[y],after=succs[x]|succs[y];
          for(int u=0;u<n;u++)for(int v=0;v<n;v++)if(witness[u][v]&&u!=x&&u!=y&&v!=x&&v!=y){
             bool bad=(before[u]&&after[v])||(before[v]&&after[u]);
             disjoint++;
             assert(joint[x][y][u][v]==!bad);
             if(bad){clashes++;expected+=Coexistence::weight(d,u,v);}
          }
          double got=clash.loss(d,x,y);err=max(err,abs(got-expected));assert(abs(got-expected)<2.e-5);
       }
       clash=Coexistence{};
    }
 }
 cout<<"cases 360 directions 2 permutations "<<loops<<" legal "<<top<<" contacts "<<adj<<" disjoint "<<disjoint<<" incompatible "<<clashes<<" maxerr "<<err<<"\n";
}
