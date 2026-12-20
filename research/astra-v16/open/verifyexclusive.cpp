#include "cutrank.hpp"
using namespace std;
constexpr int N=12,D=24;
int n;
double sec(){return 0;}
struct Core{
   struct {float thermal=.48f;} opt;
   int m,l[N]{},axis[N]{},at[N][N]{};
   float projected[N][N]{},supply[N]{},demand[N]{};
   int id(int a,int i)const{return i<l[a]?at[a][i]:n+a;}
#include "exclusive.inc"
};
int main(){
 mt19937 rnd(1476358);int rows=0,terms=0;long long paths=0,subsets=0,flows=0;
 double worst=0;
 for(int z=0;z<220;z++){
    Core d;n=4+rnd()%5;d.m=3+rnd()%(min(6,n)-2);
    for(int x=0;x<n;x++){
       int a=d.axis[x]=x<d.m?x:rnd()%d.m;
       d.at[a][d.l[a]++]=x;
    }
    for(int x=0;x<n;x++)for(int a=0;a<d.m;a++)if(d.axis[x]!=a){
       double s=0;
       for(int i=0;i<=d.l[a];i++)s+=d.countMass[x][d.id(a,i)]=rnd()%17;
       if(s==0)d.countMass[x][d.id(a,0)]=s=1;
       for(int i=0;i<=d.l[a];i++)d.countMass[x][d.id(a,i)]/=s;
    }
    for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(x!=y&&rnd()%100<50){
       d.projected[x][y]=float(1+rnd()%1000)*.001f;
       d.supply[x]+=d.projected[x][y];d.demand[y]+=d.projected[x][y];
    }
    for(int x=0;x<n;x++)for(int a=0;a<d.m;a++)if(d.axis[x]!=a)for(bool rev:{false,true}){
       vector<int> v;
       for(int y=0;y<n;y++)if(y!=x&&d.axis[y]!=a&&d.fraction(x,y,rev)>.01f)v.push_back(y);
       auto answer=d.split(x,a,rev,v);flows++;
       long long best=0;
       auto integer=[](float p){return llround(p*Core::scalar);};
       for(int u=0;u<(1<<v.size());u++)for(int s=0;s<(1<<(1+d.l[a]));s++){
          long long gap=0;
          for(int i=0;i<int(v.size());i++)if(u>>i&1){
             int y=v[i];gap+=integer(d.fraction(x,y,rev));
             for(int j=0;j<=d.l[a];j++)if(!(s>>j&1))gap-=integer(d.countMass[y][d.id(a,j)]);
          }
          for(int j=0;j<=d.l[a];j++)if(s>>j&1)gap-=integer(d.countMass[x][d.id(a,j)]);
          best=max(best,gap);subsets++;
       }
       assert(best==answer.gap);
    }
    d.separate(1.);rows+=d.added;terms+=d.terms;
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
 cout<<setprecision(12)<<"models 220 networks "<<flows<<" subsets "<<subsets<<" rows "<<rows<<" terms "<<terms<<" paths "<<paths<<" max_violation "<<worst<<"\n";
}
