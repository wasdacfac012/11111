#include <bits/stdc++.h>
using namespace std;
constexpr int N=12,D=24;
int n;
struct Core{
   struct {float thermal=.48f;} opt;
   int m,l[N]{},axis[N]{},at[N][N]{};
   float projected[N][N]{};
   bool physical[N][N]{};
   int id(int a,int i)const{return i<l[a]?at[a][i]:n+a;}
#include "coincide.inc"
};
int main(){
 mt19937 rnd(759326);int rows=0,subsets=0;long long paths=0;
 double worst=0,err=0;
 for(int z=0;z<550;z++){
    Core d;n=4+rnd()%5;d.m=3+rnd()%(min(6,n)-2);
    for(int x=0;x<n;x++){
       int a=d.axis[x]=x<d.m?x:rnd()%d.m;
       d.at[a][d.l[a]++]=x;
    }
    for(int x=0;x<n;x++)for(int a=0;a<d.m;a++)if(d.axis[x]!=a){
       double s=0;
       for(int i=0;i<=d.l[a];i++)s+=d.countMass[x][d.id(a,i)]=rnd()%8+1;
       for(int i=0;i<=d.l[a];i++)d.countMass[x][d.id(a,i)]/=s;
    }
    double oracle[N][N]{};
    for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(x!=y){
       d.physical[x][y]=true;
       d.projected[x][y]=float(10+rnd()%990)*.001f;
       for(int a=0;a<d.m;a++)if(a!=d.axis[x]&&a!=d.axis[y]){
          for(int mask=0;mask<(1<<(d.l[a]+1));mask++){
             double cap=0;
             for(int i=0;i<=d.l[a];i++)cap+=d.countMass[(mask>>i&1)?x:y][d.id(a,i)];
             oracle[x][y]=max(oracle[x][y],d.opt.thermal*(d.projected[x][y]-cap));
             subsets++;
          }
       }
    }
    d.separate();rows+=d.added;
    for(int x=0;x<n;x++)for(int y=0;y<n;y++){
       err=max(err,abs(d.discount[x][y]-oracle[x][y]));
       assert(err<1.e-6);
    }
    vector<int> order(d.axis,d.axis+n);sort(order.begin(),order.end());
    do{
       int pos[N]{},last=-1;double delta=0;
       for(int a:order){
          int x=d.at[a][pos[a]++];
          if(last>=0)delta-=d.discount[last][x];
          for(int b=0;b<d.m;b++)if(b!=a)delta+=d.claim[x][d.id(b,pos[b])];
          last=x;
       }
       worst=max(worst,-delta);paths++;assert(worst<2.e-6);
    }while(next_permutation(order.begin(),order.end()));
 }
 cout<<setprecision(12)<<"models 550 subsets "<<subsets<<" rows "<<rows<<" paths "<<paths<<" discrepancy "<<err<<" max_violation "<<worst<<"\n";
}
