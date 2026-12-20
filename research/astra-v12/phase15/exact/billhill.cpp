#include<bits/stdc++.h>
using namespace std;using L=long long;
int o[100],p[100];int n;
double value(){
 L d[100][100],cost=0,total=0;for(int i=0;i<n;i++)for(int j=0;j<n;j++){d[i][j]=max<L>(0,1LL*o[i]*p[j]-1LL*p[i]*o[j]);if(i<j)cost+=d[i][j];}
 for(int i=0;i<n-1;i++){L x=d[i][i+1];for(int j=0;j<n;j++)if(j!=i&&j!=i+1)x+=min(d[i][j]+d[i+1][j],d[j][i]+d[j][i+1]);total+=x;}
 return cost?double(total)/cost:0.;
}
int main(){mt19937 rng(302);double top=2.999999999;for(int z=0;z<800;z++){
 n=4+rng()%11;for(int i=0;i<n;i++)o[i]=1+rng()%200,p[i]=1+rng()%200;
 double v=value();
 for(int t=0;t<15000;t++){
    int i=rng()%n,j=rng()%n;
    int a=o[i],b=p[i];
    if(t%6==0)swap(o[i],o[j]),swap(p[i],p[j]);
    else if(t%6==1)o[i]=1+rng()%1000,p[i]=1+rng()%1000;
    else if(t%6==2)o[i]=min<int>(50000,(o[i]+1)*1.5),p[i]=min<int>(10000,(p[i]+1)*1.5);
    else if(t%6==3)o[i]=o[i]/2+1,p[i]=p[i]/2+1;
    else if(t%6==4)o[i]=min<int>(50000,max(1,int(o[i]*exp((int(rng()%201)-100)*.002))));
    else p[i]=min<int>(10000,max(1,int(p[i]*exp((int(rng()%201)-100)*.002))));
    double x=value();
    if(x>top){top=x;cout<<setprecision(12)<<top<<" ";for(int i=0;i<n;i++)cout<<o[i]<<"/"<<p[i]<<" ";cout<<endl;}
    if(x>=v-0.01*exp(-t/2500.)*double(rng())/UINT_MAX)v=x;
    else if(t%6==0)swap(o[i],o[j]),swap(p[i],p[j]);else o[i]=a,p[i]=b;
 }
}}
