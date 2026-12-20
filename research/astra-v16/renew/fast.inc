    void rebuild(double q){
       using Pair=Renewal::Pair;
       vector<Pair> avg(n),ref(n),a(n*n,Pair{-1,0}),b=a;
       vector<vector<int>> loc(n),adj(n);
       struct Path{int y,lo,hi;};
       vector<vector<Path>> items(n);
       vector<double> p(n),rho(n),norm(n),tail(n);
       vector<int>via;
       for(int i=0;i<n;i++){
           loc[i].push_back(i);
           for(auto e:outflow[i])if(e.x<n)adj[i].push_back(e.x);
           sort(adj[i].begin(),adj[i].end(),[&](int j,int k){return pairmass[i][j]>pairmass[i][k];});
           if(adj[i].size()>8)adj[i].resize(8);
           for(int j:adj[i])if(i!=j)loc[j].push_back(i);
       }
       for(int i=0;i<n;i++){
          for(int y:loc[i])a[i*n+y]=Pair{};
          for(int j=0;j<n;j++)norm[i]+=fo[i][j]*ba[i][j];
       }
       for(int i=0;i<n;i++)for(int y:loc[i]){
          int l=via.size();
          for(int j:adj[i])if(j!=y&&a[j*n+y].zero>=0)via.push_back(j);
          items[i].push_back({y,l,(int)via.size()});
       }
       int clips=0;
       for(int t=n-1;t>=0;t--){
          for(int i=0;i<n;i++)rho[i]=fo[t][i]*ba[t][i]/max(1.e-250,norm[t]);
          if(t+1<n){
             for(int j=0;j<n;j++)tail[j]=ba[t+1][j]*expt[t+1][j]*zPrice[j];
             double u0=norm[t]/max(1.e-260,factor[t+1]*norm[t+1]);
             for(int i=0;i<n;i++){
                double v=u0/max(1.e-120,ba[t][i]);
                for(int j:adj[i])p[j]=min(1.,arcK[i][j]*tail[j]*v);
                for(auto it:items[i]){
                   int y=it.y;
                   double w=min(1.,arcK[i][y]*tail[y]*v);
                   auto m=ref[y],r=a[y*n+y];
                   double z=m.zero*(1-w),o=m.one+w*(r.zero-m.one);
                   for(int h=it.lo;h<it.hi;h++){
                       int j=via[h];auto f=a[j*n+y];
                       z+=p[j]*(f.zero-m.zero);o+=p[j]*(f.one-m.one);
                   }
                   b[i*n+y]={clamp(z,0.,1.),clamp(o,0.,1.)};
                }
             }
             a.swap(b);
          }
          ref=avg;
          for(int j=0;j<n;j++){
            auto&m=avg[j];auto r=a[j*n+j];
            m.zero-=rho[j]*r.zero;m.one+=rho[j]*(r.zero-r.one);
            if(min(m.one,m.zero)<-1e-8||m.zero+m.one>1+1e-8)++clips;
            m.zero=clamp(m.zero,0.,1.);m.one=clamp(m.one,0.,1.-m.zero);
            u[t][j]+=q*tau*(log(max(r.zero,1.e-7))-log(max(ref[j].zero,1.e-7)));
            late[t][j]=q*tau*(log(max(m.one,1.e-7))-log(max(m.zero,1.e-7)));
          }
       }
       for(int j=0;j<n;j++)for(int t=n-1;t>=0;t--)late[t][j]-=late[0][j];
       cerr<<"probability clips "<<clips<<" pairs "<<via.size()<<'\n';
    }
