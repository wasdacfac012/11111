// Exhaustive independent checks for the state potential and cycle pricing.
#include <bits/stdc++.h>
using namespace std;
constexpr int N=18,K=9,R=10;
int n;
struct Schedule {float base[N]{},debit[N][N]{};};
struct Potential {
  struct Opt{float edgeT=.58,thermal=.48;}opt;
  int at[K][R]{},axis[N]{},l[K]{},rank[N]{},m;
  float projected[N][N]{};
  #include "triangle.inc"
};
#include "depletion.inc"
struct Grid{
 vector<pair<vector<int>,double>> paths;
 double z=0;
};
int main(){
 mt19937 rng(614913);
 long long states=0,checked=0,selected=0,orders=0,priced=0;
 double maxErr=0,maxTax=0;
 for(int rep=0;rep<300;rep++){
   Potential d;n=0;int m=d.m=3+rng()%3;
   for(int a=0;a<m;a++){
       d.l[a]=1+(rng()%2);
       for(int i=0;i<d.l[a];i++){
           d.at[a][i]=n;d.axis[n]=a;d.rank[n]=i;++n;
       }
   }
   for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(x!=y)d.projected[x][y]=(rng()%1000)*.001;
   Depletion z;Schedule f;z.compile(d,f);
   auto phi=[&](int mask){
     double v=0;
     for(int x=0;x<n;x++)if(!(mask>>x&1)){
       double rr=.01,cc=.01;
       for(int y=0;y<n;y++){rr+=d.projected[x][y];cc+=d.projected[y][x];}
       for(int b=0;b<m;b++){
          double r=rr,c=cc;
          for(int j=0;j<d.l[b];j++){
             int y=d.at[b][j];if(mask>>y&1)r-=d.projected[x][y],c-=d.projected[y][x];
          }
          v+=.5*d.opt.edgeT*log(r*c/(rr*cc));
       }
     }
     return v;
   };
   for(int mask=0;mask<1<<n;mask++){
      int heads[K];bool ok=true;
      for(int b=0;b<m;b++){
          heads[b]=n;
          for(int j=0;j<d.l[b];j++){
             int y=d.at[b][j];
             if(mask>>y&1){if(heads[b]!=n)ok=false;}
             else if(heads[b]==n)heads[b]=y;
          }
      }
      if(!ok)continue;
      ++states;
      double cur=phi(mask);
      for(int a=0;a<m;a++){
         int x=heads[a];if(x==n)continue;
         ++checked;double p=f.base[x];
         for(int b=0;b<m;b++)p+=f.debit[x][heads[b]];
         maxErr=max(maxErr,fabs(p+phi(mask|(1<<x))-cur));assert(maxErr<1.e-4);
      }
   }
   vector<Grid> g;
   for(int a=0;a<m;a++)for(int b=a+1;b<m;b++){
      g.emplace_back();Grid &grid=g.back();
      vector<int> seq(d.l[a],a);
      seq.insert(seq.end(),d.l[b],b);
      do{
         vector<int> tasks;
         int pos[K]{};
         for(int c:seq)tasks.push_back(d.at[c][pos[c]++]);
         double w=exp(.01*(int(rng()%1400)-700));
         grid.z+=w;grid.paths.push_back({tasks,w});
      }while(next_permutation(seq.begin(),seq.end()));
      for(auto&entry:grid.paths){
         int pos[K]{};
         for(int x:entry.first){
             int c=d.axis[x],e=a+b-c;
             if(pos[e]<d.l[e])d.before[x][d.at[e][pos[e]]]+=entry.second/grid.z;
             ++pos[c];
         }
      }
   }
   d.strengthen();selected+=d.cycleSelected;priced+=d.cycleSelected>0;
   double T=d.opt.thermal;
   double sum=0;for(int x=0;x<n;x++)for(int y=0;y<n;y++)sum+=d.lambda[x][y];
   double change=2.*sum/3.;
   for(auto&grid:g){
      double z2=0;
      for(auto&entry:grid.paths){
         double price=0,test=0;
         auto&v=entry.first;
         int pos[K]{};
         for(int i=0;i<int(v.size());i++){
             int x=v[i];
             for(int j=i+1;j<int(v.size());j++)price+=d.lambda[x][v[j]];
             for(int j=i+1;j<int(v.size());j++)if(d.axis[v[j]]!=d.axis[x]){
                test+=d.pendingTax[x][v[j]];break;
             }
         }
         assert(abs(price-test)<1.e-5);
         z2+=entry.second*exp(-price/T);
      }
      change+=T*log(z2/grid.z);
   }
   maxTax=max(maxTax,fabs(change+d.eliminated));assert(maxTax<.001&&change<.001);
   vector<int> seq;for(int a=0;a<m;a++)seq.insert(seq.end(),d.l[a],a);
   do{
      ++orders;
      int pos[K]{};double cost=0;
      for(int c:seq){
        int x=d.at[c][pos[c]++];
        for(int b=0;b<m;b++)if(c!=b&&pos[b]<d.l[b])cost+=d.pendingTax[x][d.at[b][pos[b]]];
      }
      assert(cost<=2.*sum/3.+.00001);
   }while(next_permutation(seq.begin(),seq.end()));
 }
 cout<<"cases=300 states="<<states<<" actions="<<checked<<" max_depletion_error="<<maxErr<<" packed_cycles="<<selected<<" priced_cases="<<priced<<" max_descent_error="<<maxTax<<" orders="<<orders<<'\n';
}
