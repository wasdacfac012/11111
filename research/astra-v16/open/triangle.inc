   // Each pair grid is represented by both directional order marginals.
   // Record the cumulative probability of placing x while y is still pending.
   float before[N][N]{},lambda[N][N]{},pendingTax[N][N]{};
   long cycleCount=0,cycleSelected=0;
   double eliminated=0;
   void strengthen(){
       const double T=opt.thermal;if(!(T>0))return;
       for(int x=0;x<n;x++)for(int b=0;b<m;b++)if(b!=axis[x]){
          float cum=0;
          for(int k=0;k<l[b];k++){
             int y=at[b][k];
             cum+=before[x][y];before[x][y]=min(1.f,cum);
          }
       }
       struct Cut3{
          float v=0;
          int x,y,z;
       };
       vector<Cut3> candidates;
       // Candidate separation is cubic in task count, one per chain triple.
       // Skip same-chain triples since their order is certified by a single grid.
       for(int a=0;a<m;a++)for(int b=a+1;b<m;b++)for(int c=b+1;c<m;c++){
          Cut3 best;
          for(int i=0;i<l[a];i++)for(int j=0;j<l[b];j++){
             int x=at[a][i],y=at[b][j];float d=before[x][y];
             if(d<=best.v&&1.f-d<=best.v)continue;
             for(int k=0;k<l[c];k++){
                int z=at[c][k];
                float gap=d+before[y][z]-before[x][z];
                if(gap>1.f+best.v)best={gap-1.f,x,y,z};
                if(-gap>best.v)best={-gap,y,x,z};
             }
          }
          if(best.v>.0001f)candidates.push_back(best);
       }
       cycleCount+=candidates.size();
       sort(candidates.begin(),candidates.end(),[](Cut3 a,Cut3 b){return a.v>b.v;});
       bool used[K][K]{};
       for(auto q:candidates){
          int x=q.x,y=q.y,z=q.z,a=axis[x],b=axis[y],c=axis[z];
          if(used[a][b]||used[b][c]||used[c][a])continue;
          used[a][b]=used[b][a]=used[b][c]=used[c][b]=used[a][c]=used[c][a]=true;
          double p[3]={before[x][y],before[y][z],before[z][x]};
          if(p[0]+p[1]+p[2]<=2.)continue;
          // Thermal partition of each grid is affine in exp(-delta/T).
          double lo=0,hi=4;
          for(int it=0;it<16;it++){
             double mid=.5*(lo+hi),u=exp(-mid),sum=0;
             for(double r:p)sum+=r*u/(1-r+r*u);
             if(sum>2)lo=mid;else hi=mid;
          }
          if(lo<=0)continue;
          double delta=T*lo,change=2*delta;
          for(double r:p)change+=T*log(1-r+r*exp(-lo));
          if(change>=0)continue;
          eliminated-=change;++cycleSelected;
          lambda[x][y]+=delta;lambda[y][z]+=delta;lambda[z][x]+=delta;
       }
       for(int x=0;x<n;x++)for(int b=0;b<m;b++)if(b!=axis[x]){
          float cum=0;
          for(int k=l[b]-1;k>=0;k--){
             int y=at[b][k];cum+=lambda[x][y];pendingTax[x][y]=cum;
          }
       }
       memset(before,0,sizeof(before));
   }
