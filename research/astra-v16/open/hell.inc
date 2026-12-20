// Minimum joint KL correction enforcing agreement of two count marginals.
   alignas(64) float squareRoot[N][K][128]{};
   float inconsistency(int x,int y){
      int a=axis[x],b=axis[y];
      if(a==b||m<=2)return 0;
      double product=1;
      for(int c=0;c<m;c++)if(c!=a&&c!=b){
         const float* p=squareRoot[x][c];
         const float* q=squareRoot[y][c];
         float overlap=0;
         for(int i=0;i<=l[c];i++)overlap+=p[i]*q[i];
         product*=clamp(overlap,1.e-6f,1.f);
      }
      return float(-2.*log(product)/(m-2));
   }
