    // Chernoff probability estimates for availability of distinct suffix positions.
    struct Tails {
        float d[8]={};
        Tails operator+(const Tails& y)const{Tails z;for(int i=0;i<8;i++)z.d[i]=d[i]+y.d[i];return z;}
    };
    Tails task[M],bins[64][256],bias;
    void reservations(int t){
      const int remaining=n-t-1;
      const double beta=.65*tau;
      bias={};
      for(int j=0;j<n;j++)task[j]={};
      for(int k=0;k<4;k++){
        int a=(remaining+(1<<k))>>(1+k);
        if(!a||a>=remaining)continue;
        bias.d[2*k]=-a*log(2.);
        bias.d[2*k+1]=a*log(2.);
        for(int j=0;j<n;j++){
          double p=clamp(1-exp((late[t+1+a][j]-late[t+1][j])/beta),0.,1.);
          task[j].d[2*k]=log1p(p);
          task[j].d[2*k+1]=log1p(-.5*p);
        }
      }
      for(int x=0;x<(n+7)/8;x++){
        bins[x][0]={};
        for(int j=1;j<256;j++){
           int k=x*8+__builtin_ctz(j);
           bins[x][j]=bins[x][j&(j-1)];
           if(k<n)bins[x][j]=bins[x][j]+task[bydue[k]];
        }
      }
    }
    inline Tails booking(const Mask&m)const{
        auto p=(const unsigned char*)m.x;
        Tails z=bias;
        for(int x=0;x<(n+7)/8;x++)z=z+bins[x][p[x]];
        return z;
    }
    inline float extra(const Tails& v,int j)const{
        float penalty=0;
        for(int i=0;i<8;i++)penalty=min(penalty,v.d[i]-task[j].d[i]);
        return float(tau)*penalty;
    }
