   // Pair mass for x followed by y and probability the local y gap
   // extends one step, conditional on having placed y.
   float local[N][N]{},extendGap[N][N]{},star[N][N]{},bias[N][N]{};
   float noGap[N][K]{};
   void saveStar(int a,int b){
      int la=l[a],lb=l[b];
      for(int i=0;i<la;++i){
         int x=at[a][i];double z=0,s=0;
         for(int j=0;j<=lb;++j){
            auto& t=grid[i][j];z+=t.pa;
            if(j<lb){
               int y=at[b][j];
               local[x][y]=t.pa*(1-t.ra);
               extendGap[x][y]=j+1<lb?1-grid[i+1][j].rb:0;
               s+=local[x][y];
            }
         }
         noGap[x][b]=max(0.,1-s/max(z,1.e-16));
         for(int j=0;j<lb;++j)local[x][at[b][j]]/=max(z,1.e-16);
      }
      for(int j=0;j<lb;++j){
         int y=at[b][j];double z=0,s=0;
         for(int i=0;i<=la;++i){
            auto& t=grid[i][j];z+=t.pb;
            if(i<la){
               int x=at[a][i];
               local[y][x]=t.pb*t.rb;
               extendGap[y][x]=i+1<la?grid[i][j+1].ra:0;
               s+=local[y][x];
            }
         }
         noGap[y][a]=max(0.,1-s/max(z,1.e-16));
         for(int i=0;i<la;++i)local[y][at[a][i]]/=max(z,1.e-16);
      }
   }
   // Exact formula is integral from zero to one. The executable uses
   // Gauss-Legendre quadrature, then renormalizes each completed row.
   double starError=0;
   void combineStar(){
      constexpr double point[]={.0198550717512319,.1016667612931866,.2372337950418355,.4082826787521751,.5917173212478249,.7627662049581645,.8983332387068134,.9801449282487681};
      constexpr double weight[]={.0506142681451881,.1111905172266872,.1568533229389436,.181341891689181,.181341891689181,.1568533229389436,.1111905172266872,.0506142681451881};
      for(int x=0;x<n;++x){
         int a=axis[x];
         double zero=1;
         for(int b=0;b<m;++b)if(b!=a)zero*=noGap[x][b];
         fill_n(star[x],n+1,0.f);
         for(int k=0;k<8;++k){
            double derivative[N],pg[K],all=weight[k],t=point[k];
            for(int b=0;b<m;++b)if(b!=a){
                double f=noGap[x][b],next=1,der=0;
                for(int j=l[b]-1;j>=0;--j){
                    int y=at[b][j];
                    double cont=extendGap[x][y],p=local[x][y];
                    double z=1+cont*(next-1);
                    der=z+cont*t*der;
                    next=t*z;
                    f+=p*next;derivative[y]=p*der;
                }
                pg[b]=f;all*=f;
            }
            for(int b=0;b<m;++b)if(b!=a&&pg[b]>0){
               double u=all/pg[b];
               for(int j=0;j<l[b];++j){int y=at[b][j];star[x][y]+=derivative[y]*u;}
            }
         }
         double s=accumulate(star[x],star[x]+n,0.);
         starError=max(starError,abs(1-s-zero));
         if(s>0)for(int y=0;y<n;++y)star[x][y]*=max(0.,1-zero)/s;
         star[x][after[x]]=zero;
         double active=0,total=0;
         for(int y=0;y<n;++y)if(axis[y]!=a&&physical[x][y]){
            active+=local[x][y];total+=star[x][y];
         }
         for(int y=0;y<n;++y)if(axis[y]!=a&&physical[x][y]){
            double p=local[x][y];
            double prior=total/max(1.e-9,active);
            if(p<1.e-8||prior<1.e-8){bias[x][y]=0;continue;}
            double z=star[x][y]/(prior*p);
            bias[x][y]=opt.thermal*log(clamp(z,.05,20.));
         }
      }
   }
