// Matching exact count marginals for one physical contact.
   float countMass[N][D]{},claim[N][D]{},discount[N][N]{};
   int added=0;
   double priceTotal=0;
   void separate(){
      for(int x=0;x<n;x++)for(int y=0;y<n;y++){
          float arcFlow=projected[x][y];
          if(x==y||!physical[x][y]||arcFlow<.002f)continue;
          int pivot=-1;
          float cap=arcFlow;
          for(int a=0;a<m;a++)if(a!=axis[x]&&a!=axis[y]){
             float common=0;
             for(int i=0;i<=l[a];i++){
                int z=id(a,i);
                common+=min(countMass[x][z],countMass[y][z]);
             }
             if(common<cap)cap=common,pivot=a;
          }
          if(pivot<0)continue;
          float step=opt.thermal*(arcFlow-cap);
          discount[x][y]+=step;
          ++added;priceTotal+=step;
          for(int i=0;i<=l[pivot];i++){
             int z=id(pivot,i);
             int v=countMass[x][z]<=countMass[y][z]?x:y;
             claim[v][z]+=step;
          }
      }
      memset(countMass,0,sizeof(countMass));
   }
