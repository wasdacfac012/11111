// Complete assignment sensitivity to estimate the opportunity lost when
// a future endpoint's scarce counterpart is already in another chain's past.
struct Scarcity {
   float distance[N][N],kernel[N][N],inMass[N]{},outMass[N]{};
   float drift[N][N]{},fixed[N]{};
   bool valid=false;
   bool solve(Potential &d,double end){
      auto a=make_unique<Assignment>();
      a->prices(d,d.opt);
      double u[N+1]{},v[N+1]{},z[N];
      int belong[N+1],via[N],dummy=n+1;
      fill_n(belong,n+2,-1);
      for(int x=0;x<=n;x++){
         if((x&31)==0&&sec()>=end)return false;
         bitset<N> seen;
         fill_n(z,n+1,1e50);
         int c=dummy;belong[c]=x;
         do{
            if(c<dummy)seen[c]=1;
            double best=1.e51;int next=-1;
            for(int j=0;j<=n;j++)if(!seen[j]){
               double h=-a->market[belong[c]][j]-u[belong[c]]-v[j];
               if(h<z[j]){z[j]=h;via[j]=c;}
               if(z[j]<best){best=z[j];next=j;}
            }
            u[x]+=best;
            for(int j=0;j<=n;j++)if(seen[j])u[belong[j]]+=best,v[j]-=best;else z[j]-=best;
            c=next;
         }while(belong[c]>=0);
         while(c!=dummy){belong[c]=belong[via[c]];c=via[c];}
      }
      for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
         float r=max(0.,-a->market[i][j]-u[i]-v[j]);
         distance[i][belong[j]]=r;kernel[i][j]=r;
      }
      const float temp=d.opt.edgeT;
      for(int k=0;k<=n;k++){
         if((k&31)==0&&sec()>=end)return false;
         for(int i=0;i<=n;i++)if(distance[i][k]<9*temp){
            float h=distance[i][k];
            for(int j=0;j<=n;j++)distance[i][j]=min(distance[i][j],h+distance[k][j]);
         }
      }
      for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
         float all=kernel[i][j]+distance[belong[j]][i];
         float s=all<9*temp?expf(-all/temp):0;
         kernel[i][j]=s;outMass[i]+=s;inMass[j]+=s;
      }
      // Prefix loss on foreign chain b for still-active task x.
      for(int p=0;p<d.m;p++)for(int b=0;b<d.m;b++)if(p!=b){
         int l=d.l[p],m=d.l[b];
         float acc[R]{};
         for(int i=l-1;i>=0;i--){
            int x=d.at[p][i];float out=0,in=0;
            for(int j=0;j<=m;j++){
               float loss=-.5f*temp*(logf(max(.02f,1.f-out/outMass[x]))+logf(max(.02f,1.f-in/inMass[x])));
               if(j<m){
                  int y=d.at[b][j];out+=kernel[x][y];in+=kernel[y][x];
                  drift[x][y]-=loss;

               }else {
                   fixed[x]-=loss;
                   for(int k=0;k<m;k++)drift[x][d.at[b][k]]+=loss;
               }
               acc[j]+=loss;
            }
            for(int j=0;j<m;j++)drift[d.at[b][j]][x]+=acc[j+1]-acc[j];
         }
      }
      valid=true;return true;
   }
   void apply(Schedule&f,const Potential&d)const{
      for(int i=0;i<n;i++){
         f.base[i]+=fixed[i];
         for(int j=0;j<n;j++)f.debit[i][j]+=drift[i][j];
      }
   }
};
