#pragma once
#include "rent.hpp"
namespace routing::recover {
// Cost matrix transposed for column scan. All potentials maximize a lower bound.
constexpr double Big=1e30;
struct Charges{double cost[Max][Max];};
struct Matching {
 const Charges *matrix;
 int n0,live,A[Max],B[Max],row[Max],col[Max];
 double a[Max]{},b[Max]{},value=0;
 int next[Max]; double dist[Max];
 bool init(const Charges&matrix_,int len){
    matrix=&matrix_;live=n0=len;
    iota(A,A+len,0);iota(B,B+len,0);fill_n(col,len,-1);fill_n(row,len,-1);
    for(int j=0;j<len;j++)b[j]=*min_element(matrix->cost[j],matrix->cost[j]+len);
    // Augment from an unmatched column.
    for(int j=0;j<len;j++){
       double d[Max];bool closed[Max]{};int via[Max],y=j;
       fill_n(d,len,Big);double h=0;
       for(;;){
          int x=-1;double best=Big;
          for(int i=0;i<len;i++)if(!closed[i]){
             double t=h+matrix->cost[y][i]-a[i]-b[y];
             if(t<d[i]){via[i]=y;d[i]=t;}
             if(d[i]<best){best=d[i];x=i;}
          }
          if(x<0||best>Big/2)return false;
          h=best;
          if(row[x]<0){
             for(int i=0;i<len;i++)if(closed[i])a[i]+=d[i]-h,b[row[i]]+=h-d[i];
             b[j]+=h;
             for(;;){y=via[x];int u=col[y];row[x]=y;col[y]=x;if(u<0)break;x=u;}
             break;
          }
          closed[x]=true;y=row[x];
       }
    }
    for(int i=0;i<len;i++)value+=matrix->cost[row[i]][i];
    return value<Big/2;
 }
 double slack(int i,int j)const{return max(0.,matrix->cost[j][i]-a[i]-b[j]);}
 void all(int x){
    // All alternating paths ending at row x.
    bool used[Max]{};
    for(int k=0;k<live;k++){int i=A[k];dist[i]=Big;next[i]=-1;}
    dist[x]=0;int z=x;
    while(z>=0){
       int t=row[z];used[z]=true;
       double h=dist[z],best=Big;int pick=-1;auto cost=matrix->cost[t];
       for(int k=0;k<live;k++){
          int i=A[k];if(used[i])continue;
          double v=h+max(0.,cost[i]-a[i]-b[t]);
          if(v<dist[i]){next[i]=z;dist[i]=v;}
          if(dist[i]<best)best=dist[i],pick=i;
       }
       z=pick;
    }
 }
 double loss(int x,int j)const{return slack(x,j)+dist[col[j]];}
 void erase(int x,int j){
    int r=col[j];double h=dist[r];assert(loss(x,j)<Big/2);
    value+=loss(x,j)-matrix->cost[j][x];
    // Truncated distances ensure feasibility on unreachable rows, too.
    for(int k=0;k<live;k++){
       int i=A[k];double u=min(h,dist[i]);a[i]+=u;b[row[i]]-=u;
    }
    while(r!=x){
       int z=next[r];assert(z>=0);
       row[r]=row[z];col[row[r]]=r;r=z;
    }
    col[j]=-1;row[x]=-1;
    *find(A,A+live,x)=A[live-1];*find(B,B+live,j)=B[live-1];--live;
 }
};
}
