    // Conditional job distributions on a partition of the remaining slots.
    // At each layer, take one simultaneous scaling step from neutral prices.
    static constexpr int BINS=8;
    struct alignas(32) Calendar {
       float x[BINS];
       void add(const Calendar &p){
          for(int b=0;b<BINS;b++)x[b]+=p.x[b];
       }
    };
    Calendar profile[M],table[64][256],cap;
    alignas(64) double after[M][M];
    int horizon=0;
    void initCalendar(){
       fill_n(after[n],n,0.);
       for(int t=n-1;t>=0;t--)for(int i=0;i<n;i++)
          after[t][i]=after[t+1][i]+(lo[i]<=t&&t<=hi[i]?pnode[t][i]:0);
    }
    void layerCalendar(int t){
       horizon=n-t-1;if(horizon<=1)return;
       cap={};
       for(int i=0;i<n;i++)profile[i]={};
       for(int b=0;b<BINS;b++){
          int l=t+1+horizon*b/BINS,r=t+1+horizon*(b+1)/BINS;
          cap.x[b]=r-l;
          if(l==r)continue;
          for(int i=0;i<n;i++){
             double total=after[t+1][i];
             // If all available Gibbs mass underflows use uniform rank mass.
             profile[i].x[b]=total>1.e-30?(after[l][i]-after[r][i])/total:double(r-l)/horizon;
          }
       }
       for(int x=0;x<(n+7)/8;x++){
          auto f=table[x];f[0]={};
          for(int j=1;j<256;j++){
             int i=8*x+__builtin_ctz(j);
             f[j]=f[j&(j-1)];
             if(i<n)f[j].add(profile[bydue[i]]);
          }
       }
    }
    Calendar parentCalendar(const Mask &m)const{
       Calendar a{};if(horizon<=1)return a;
       auto p=(const unsigned char*)m.x;
       for(int x=0;x<(n+7)/8;x++)a.add(table[x][p[x]]);
       return a;
    }
    inline float conditionalCalendar(const Calendar& v,int j)const{
       if(horizon<=1)return 0;
       float val=0;
       for(int b=0;b<BINS;b++){
          float m=cap.x[b];if(m==0)continue;
          float total=max(0.f,v.x[b]-profile[j].x[b]);
          // Smooth with one pseudo-observation shared across bins.
          float mass=(horizon*total+m)/(horizon+1);
          val+=m*logf(mass/m);
       }
       return float(tau)*slope*min(0.f,val);
    }
