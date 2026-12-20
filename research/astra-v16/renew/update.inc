    void renewal(double q){
       Renewal r(n);
       vector<double> p(n),rho(n);vector<int>ids(n);
       iota(ids.begin(),ids.end(),0);
       for(int j=0;j<n;j++){
          const int L=min(12,n);
          auto key=[&](int x){return max(arcK[j][x]*zPrice[x],arcK[x][j]*zPrice[j]);};
          partial_sort(ids.begin(),ids.begin()+L,ids.end(),[&](int a,int b){return key(a)>key(b);});
          r.tab[j].push_back(j);
          for(int i=0;i<L;i++)if(ids[i]!=j)r.tab[j].push_back(ids[i]);
       }
       for(int t=n-1;t>=0;t--){
         double z=0;
         for(int j=0;j<n;j++){
            z+=rho[j]=fo[t][j]*ba[t][j];
            if(t+1<n)p[j]=ba[t+1][j]*expt[t+1][j]*zPrice[j];
         }
         for(double&v:rho)v/=max(z,1.e-250);
         r.step(t==n-1,rho,[&](int i,int j){return arcK[i][j]*p[j];},8);
         for(int j=0;j<n;j++){
            auto m=r.mean[j];auto a=r.prev[j*n+j];
            double logzero=log(max(r.reference[j].zero,1.e-7));
            double logone=log(max(m.one,1.e-7));
            u[t][j]+=q*tau*(log(max(a.zero,1.e-7))-logzero);
            late[t][j]=q*tau*(logone-log(max(m.zero,1.e-7)));
         }
       }
       for(int j=0;j<n;j++)for(int t=n-1;t>=0;t--)late[t][j]-=late[0][j];
       cerr<<"rounding excursions "<<r.saturated<<'\n';
    }
