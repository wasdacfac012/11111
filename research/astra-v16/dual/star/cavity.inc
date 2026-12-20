   // For a projected pair factor, a row/column can be claimed with total
   // probability p. To ask a different factor for the sole claim, all but
   // one of the other groups must decline. Such odds add exactly.
   struct Claims{
      float sum[N][K]{},message[N][K]{};
      void collect(const Potential& d){
         for(int x=0;x<n;++x){
            int a=d.axis[x];
            float q[K]{},total=0;
            for(int b=0;b<d.m;++b)if(b!=a){
                float p=clamp(sum[x][b],0.f,.999f);
                q[b]=p/(1-p);
                total+=q[b];
                sum[x][b]=0;
            }
            float base=.04f+total*(d.m-2)/max(1,d.m-1);
            for(int b=0;b<d.m;++b)if(b!=a){
                float raw=logf((.04f+total-q[b])/base);
                message[x][b]=.5f*(message[x][b]+raw);
            }
         }
      }
   } claimOut,claimIn;
   void chargeClaims(int x,int y,int b,float amount){
      if(x==n||y==n||!amount)return;
      claimOut.sum[x][b]+=amount;
      claimIn.sum[y][axis[y]==axis[x]?b:axis[x]]+=amount;
   }
   float correction(int x,int y)const{
      int a=axis[x],b=axis[y];
      if(a==b)return 0;
      return opt.edgeT*(claimOut.message[x][b]+claimIn.message[y][a]);
   }
