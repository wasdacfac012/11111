   struct Horizon {
      // Independent lower bounds on possible translated tolls for all
      // later heads. Admissible for the current schedule in exact arithmetic.
      float cheapest[N],all[N];
      void init(const Potential& d,const Schedule& f){
         for(int y=0;y<n;++y){
            float sum=f.base[y];
            for(int b=0;b<d.m;++b)if(b!=d.axis[y]){
               float low=0;for(int r=0;r<d.l[b];++r)low=min(low,f.debit[y][d.at[b][r]]);
               sum+=low;
            }
            cheapest[y]=sum;
            all[y]=*max_element(f.next[y],f.next[y]+n);
         }
         cheapest[n]=0;all[n]=Bad;
      }
      static float charge(const Schedule& f,const uint16_t* h,int v){
         float sum[4]={f.base[v],0,0,0};
         auto row=f.debit[v];
         #pragma GCC unroll 16
         for(int a=0;a<K;++a)sum[a&3]+=row[h[a]];
         return (sum[0]+sum[1])+(sum[2]+sum[3]);
      }
      float value(const Potential& d,const Schedule& f,const State& parent,int x,int k,const Options& o) const {
         // Consume x, then maximize over every locally feasible ordered pair y,z.
         Cut q=parent.q;
         int a=d.axis[x];++q.p[a];
         uint16_t h[K];float toll[K];float floor=1.e20f;
         memcpy(h,parent.heads,sizeof h);h[a]=d.after[x];
         int due=n,ties=0;
         for(int b=0;b<d.m;++b){
            int u=h[b];if(u==n)continue;
            toll[b]=b==a?charge(f,h,u):parent.toll[b]+f.step[x][u].delta;
            floor=min(floor,toll[b]);
            if(d.high[u]<due){due=d.high[u];ties=1;}else if(d.high[u]==due)++ties;
         }
         if(due<k+1||(due==k+1&&ties>1))return Bad;
         int anchor=-1;float one=Bad;
         unsigned active=0;
         float w[K];
         for(int b=0;b<d.m;++b){
            int y=h[b];if(y==n||!d.allowed(q,y,k+1))continue;
            if(due==k+1&&d.high[y]!=due)continue;
            w[b]=f.gain[x][y]-toll[b];
            if(w[b]>one)one=w[b],anchor=b;
            active|=1u<<b;
         }
         if(anchor<0||k+2>=n)return one;
         float best=Bad,rate=o.look;
         while(active){
            int b=active>>anchor&1?anchor:__builtin_ctz(active);
            active^=1u<<b;
            int y=h[b],succ=d.after[y];
            float ahead=succ==n?Bad:f.gain[y][succ]-cheapest[succ];
            if(w[b]+rate*max(all[y]-floor,ahead)<best-.0001f)continue;
            ++q.p[b];h[b]=succ;
            float value=Bad;
            for(int z=0;z<d.m;++z)if(z!=b){
               int t=h[z];if(t==n)continue;
               float gain=f.next[y][t]-toll[z];
               if(gain>value&&d.allowed(q,t,k+2))value=gain;
            }
            if(ahead>=value-.0001f&&succ<n&&d.allowed(q,succ,k+2))
               value=max(value,f.gain[y][succ]-charge(f,h,succ));
            if(value>Bad/2)best=max(best,w[b]+rate*value);
            h[b]=y;--q.p[b];
         }
         return best>Bad/2?best+rate*(k+2)*f.linear:Bad;
      }
   } horizon;
