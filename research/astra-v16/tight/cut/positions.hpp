#include "transport.hpp"
// Slot prices from fixed-rank relaxations of the exact cut toll.
struct Position {
 double entering[Max][Max],leaving[Max][Max],coarse[Max][Max];
 double ell[Max][Max],phi[Max],clock[Max+1],lag[Max][Max];
 vector<pair<int,double>> delta[Max];
 static constexpr double bad=1e25;
 int lifted=0;
 double a[Max],b[Max],contact[Max][Max]; 
 struct Data{int i,j,t;double val;};
 vector<Data> liftedCosts;
 
 void init(Model&m,int k){liftedCosts.clear();
   for(int i=0;i<n;i++)fill_n(entering[i],n,bad),fill_n(leaving[i],n,bad);
   vector<pair<double,int>> row;
   int selected[Max];fill_n(selected,n+1,-1);
   for(int i=0;i<=n;i++){
      elapsed();row.clear();
      for(int j=0;j<=n;++j)if(m.floorQ[i][j]!=INF)
         row.emplace_back(max(0.,m.cost[i][j]-m.u[i]-m.v[j]),j);
      int size=min(k,int(row.size()));
      partial_sort(row.begin(),row.begin()+size,row.end());
      for(int a=0;a<size;a++)selected[row[a].second]=i;
      for(auto [r,j]:row){
         if(i==n){entering[j][0]=min(entering[j][0],r);continue;}
         if(j==n){leaving[i][n-1]=min(leaving[i][n-1],r);continue;}
         int lo=max(Lo[i]+1,Lo[j]),hi=min(Hi[i]+1,Hi[j]);
         if(selected[j]!=i||flat){
           for(int t=lo;t<=hi;t++){
              entering[j][t]=min(entering[j][t],r);
              leaving[i][t-1]=min(leaving[i][t-1],r);
           }continue;
         }
         Bits a,b;bool ok=m.sides(i,j,a,b);assert(ok);
         ++lifted;
         L d=m.D[i]+m.D[j],y=m.Y[i]+m.Y[j],z[Max],sorter[Max];L base=0;
         for(int h=0;h<n;++h)z[h]=m.D[h]*y-d*m.Y[h];
         for(auto [x,v,p]:m.prices){
            L add=2*d*p;
            if(a[x])base+=add,z[v]-=add;
            else if(b[v])z[x]+=add;
         }
         int l=0,count=0;
         for(int h=0;h<n;++h)if(a[h])base+=z[h],l++;
            else if(!b[h])sorter[count++]=z[h];
         sort(sorter,sorter+count);
         for(int t=l;t<=min(l+count,hi);t++){
            if(t>=lo){
               double x=r+m.alpha*max(0LL,base-m.floorQ[i][j]);
               liftedCosts.push_back({i,j,t,x});
               entering[j][t]=min(entering[j][t],x);
               leaving[i][t-1]=min(leaving[i][t-1],x);
            }
            if(t<l+count)base+=sorter[t-l];
         }
      }
   }
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
      if(!j)elapsed();contact[i][j]=bad;
      if(m.floorQ[i][j]==INF)continue;
      double r=max(0.,m.cost[i][j]-m.u[i]-m.v[j]);
      if(i==n)contact[i][j]=r-.5*entering[j][0];
      else if(j==n)contact[i][j]=r-.5*leaving[i][n-1];
      else{
        int lo=max(Lo[i]+1,Lo[j]),hi=min(Hi[i]+1,Hi[j]);
        double mx=0;
        for(int t=lo;t<=hi;t++)mx=max(mx,entering[j][t]+leaving[i][t-1]);
        contact[i][j]=max(0.,r-.5*mx);
      }
   }
   for(auto &e:liftedCosts)contact[e.i][e.j]=bad;
   for(auto [i,j,t,x]:liftedCosts)contact[i][j]=min(contact[i][j],max(0.,x-.5*(entering[j][t]+leaving[i][t-1])));
   int oldM[Max];copy_n(m.matched,n+1,oldM);
   double oldU[Max+2],oldV[Max+2];
   copy_n(m.u,n+2,oldU);copy_n(m.v,n+2,oldV);
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
       coarse[i][j]=m.cost[i][j];
       m.cost[i][j]=(i==n||j==n)?(i==j?0.:bad):.5*(entering[i][j]+leaving[i][j]);
   }
   m.assign();timetable.load(m);timetable.flip();
   for(int i=0;i<n;i++){
      phi[i]=m.u[i];clock[i]=m.v[i];
      for(int j=0;j<n;j++)
        ell[i][j]=m.cost[i][j]>=bad*.49?bad:max(0.,m.cost[i][j]-m.u[i]-m.v[j]);
   }
   for(int i=0;i<=n;i++)copy_n(contact[i],n+1,m.cost[i]);
   m.assign();road.load(m);copy_n(m.u,n+1,a);copy_n(m.v,n+1,b);
   copy_n(oldM,n+1,m.matched);
   for(int i=0;i<=n;i++)copy_n(coarse[i],n+1,m.cost[i]);
   copy_n(oldU,n+2,m.u);copy_n(oldV,n+2,m.v);
 }
 void orient(bool rev){
   for(int t=0;t<n;++t)delta[t].clear();
   for(int i=0;i<n;i++){
      double x=bad;
      for(int t=n-1;t>=0;t--){
          double y=ell[i][rev?n-1-t:t];
          lag[t][i]=x=min(x,y);
          // Last feasible slot is handled by forced membership.
          if(t<n-1&&lag[t+1][i]>x&&lag[t+1][i]<bad*.49)
             delta[t].emplace_back(i,lag[t+1][i]-x);
      }
   }
 }
} slots;
