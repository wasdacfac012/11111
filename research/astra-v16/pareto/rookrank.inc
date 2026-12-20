    struct TimedEdge{int x,y;double p,activity;vector<float> future;};
    vector<TimedEdge> timed;
    vector<int> ordered[2*M],adjacent[2*M];
    vector<pair<int,int>> refresh[M];
    double layerNorm[M],futureProb[2*M][M],voidProb[2*M];
    int special[M][M];
    void prepareDates(){
        timed.clear();
        for(int i=0;i<2*(n+1);i++){
           ordered[i].clear();adjacent[i].clear();voidProb[i]=1;
        }
        for(int i=0;i<=n;i++){
           fill_n(special[i],n+1,-1);
           refresh[i].clear();
           double mass=0;
           for(int t=n;t>=0;t--){
              if(i<n&&t>=lo[i]&&t<=hi[i])mass+=pnode[t][i];
              futureProb[n+1+i][t]=i==n?1.:clamp(mass/max(1.e-20,occ[i]),0.,1.);
           }
           for(int t=0;t<=n;t++)futureProb[i][t]=i==n?double(t==0):futureProb[n+1+i][max(0,t-1)];
        }
        for(int id=0;id<(int)hop.size();id++)special[hop[id].i][hop[id].j]=id;
        for(int i=0;i<=n;i++)for(auto e:outflow[i]){
           int j=e.x,x=i,y=n+1+j;
           if(T.component[x]!=T.component[y])continue;
           int number=int(timed.size());
           adjacent[x].push_back(number);adjacent[y].push_back(number);
           timed.push_back({x,y,double(e.w/max({1.f,startFlow.out[i],startFlow.in[j]})),0,{}});
           auto &a=timed.back();
           voidProb[x]-=a.p;voidProb[y]-=a.p;
           a.future.resize(n+1);
           if(i==n||j==n)for(int t=0;t<=n;t++)a.future[t]=i==n?float(t==0):1.f;
           else{
             double total=0;
             for(int s=n-1;s>=0;s--){
                if(s<n-1&&s>=lo[i]&&s<=hi[i]&&s+1>=lo[j]&&s+1<=hi[j]&&layerNorm[s]>1.e-150&&fo[s][i]>=1.e-16){
                   double v=fo[s][i]*arcK[i][j]*ba[s+1][j]*expt[s+1][j]*zPrice[j];
                   if(special[i][j]>=0)v-=subtract(s,special[i][j]);
                   total+=max(0.,v/layerNorm[s]);
                }
                a.future[s+1]=float(total);
             }
             a.future[0]=1;
             for(int t=1;t<=n;t++)a.future[t]=min(1.,a.future[t]/max(1.e-20,total));
           }
        }
        for(auto&e:timed)e.activity=e.p*(1-e.p)/(voidProb[e.x]*voidProb[e.y]);
        for(int v=0;v<2*(n+1);v++)ordered[T.component[v]].push_back(v);
        for(int c=0;c<T.nc;c++){
            auto &vertices=ordered[c];
            if(vertices.size()<2)continue;
            sort(vertices.begin(),vertices.end(),[&](int i,int j){return T.id[i]<T.id[j];});
            // Divide the active range at quantiles of expected component progress.
            int latest=-1;
            constexpr int slices=5;
            for(int t=1;t<=n;t++){
               double future=0;for(int v:vertices)future+=futureProb[v][t];
               int z=min(slices-1,int(slices*(1-future/vertices.size())));
               if(z==latest)continue;
               int s=t;
               for(;s<n;s++){
                  double q=0;for(int v:vertices)q+=futureProb[v][s];
                  if(1-q/vertices.size()>=(z+.5)/slices)break;
               }
               refresh[t].emplace_back(c,s);latest=z;
            }
        }
    }
    void dateAdvance(int t){
       static double left[1<<14],right[1<<14];
       double future[2*M],past[2*M],mon[2*M],anti[2*M];
       vector<double> at(timed.size()),back(timed.size());
       for(auto [c,s]:refresh[t]){
          auto&g=ordered[c];int all=(1<<g.size())-1;
          for(int v:g){
             double q=futureProb[v][s],mass=q;
             for(int e:adjacent[v])mass-=timed[e].p*timed[e].future[s];
             double cond=clamp(mass/voidProb[v],0.,1.);
             future[v]=q+eps;past[v]=1-q+eps;
             mon[v]=(cond+eps)/future[v];anti[v]=(1-cond+eps)/past[v];
          }
          for(int v:g)if(v<=n)for(int k:adjacent[v]){
             auto &e=timed[k];
             at[k]=e.activity*(e.future[s]+eps)*(1+2*eps)/(future[e.x]*future[e.y]);
             back[k]=e.activity*(1-e.future[s]+eps)*(1+2*eps)/(past[e.x]*past[e.y]);
          }
          left[0]=right[0]=1;
          for(int mask=1;mask<=all;mask++){
             int v=g[__builtin_ctz(mask)],m=mask&(mask-1);
             double a=mon[v]*left[m],b=anti[v]*right[m];
             for(int k:adjacent[v]){
                auto &e=timed[k];
                int u=v==e.x?e.y:e.x;
                if(!(m&T.id[u]))continue;
                a+=at[k]*left[m^T.id[u]];b+=back[k]*right[m^T.id[u]];
             }
             left[mask]=a;right[mask]=b;
          }
          int offset=T.offset[c];
          for(auto &r:r0)r.value-=T.diff[offset+r.bits[c]];
          for(int m=0;m<=all;m++)T.diff[offset+m]=float(log(left[m]*right[all^m]/right[all]));
          for(auto &r:r0)r.value+=T.diff[offset+r.bits[c]];
       }
    }
