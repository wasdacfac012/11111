// Probability that the independent projected orientations admit an immediate source.
struct ConditionalSource{
   double p[N][N]{};
   double out[N][N]{},in[N][N]{};
   void record(int x,int y,double u,double v,bool canLeft,bool canRight,double soft){
      double a=!canLeft?0:!canRight?1:(u+soft*1.e-7)/(u+v+1.e-7);
      a=clamp(a,0.,1.);
      p[x][y]=a;p[y][x]=1-a;
   }
   template<class Dst>void prepare(const Dst&d){
      for(int x=0;x<n;x++)p[x][n]=1.;
      for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(d.axis[x]!=d.axis[y]){
         int z=d.after[x];
         in[x][y]=p[z][y];
         out[x][y]=p[y][z]/max(1.e-12,p[y][x]);
      }
   }
   template<class Row>void base(const Row& heads,int m,double* q)const{
      for(int i=0;i<m;i++){
          int x=heads[i];double product=x==n?0:1;
          for(int j=0;j<m;j++)if(i!=j)product*=max(1.e-12,p[x][heads[j]]);
          q[i]=product;
      }
   }
   template<class Row>double advance(const Row&heads,int m,const double* q,int a,int z)const{
      int x=heads[a];double r=z<n?1:0,b=0;
      for(int j=0;j<m;j++)if(j!=a){
          int y=heads[j];
          if(y<n)r*=in[x][y];
          b+=q[j]*out[x][y];
      }
      return b+r;
   }
} source;
