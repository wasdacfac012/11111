#include<bits/stdc++.h>
using namespace std;using L=long long;
int main(){mt19937 rng(302);int o[100],p[100];double top=0;for(int t=0;t<2000000;t++){int n=3+rng()%14;for(int i=0;i<n;i++)o[i]=1+rng()%200,p[i]=1+rng()%200;L d[100][100],cost=0,total=0;for(int i=0;i<n;i++)for(int j=0;j<n;j++){d[i][j]=max(0,o[i]*p[j]-p[i]*o[j]);if(i<j)cost+=d[i][j];}for(int i=0;i<n-1;i++){L x=d[i][i+1];for(int j=0;j<n;j++)if(j!=i&&j!=i+1)x+=min(d[i][j]+d[i+1][j],d[j][i]+d[j][i+1]);total+=x;}
if(cost&&total>top*cost){top=double(total)/cost;cout<<top<<" ";for(int i=0;i<n;i++)cout<<o[i]<<"/"<<p[i]<<" ";cout<<"\n";}
}}
