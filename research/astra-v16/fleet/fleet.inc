    bool fleet(int R,double stop){
       beam=R;stage=0;
       for(int i=0;i<n;i++)due[bydue[i]]=i;
       prepareFlow();
       for(int i=0;i<=n;i++){
          maxrow[i]=eps;
          for(auto z:inflow[i])maxrow[i]=max(maxrow[i],startFlow.out[z.x]);
          rounding[i]=.002f+.00006f*inflow[i].size();
       }
       Route origin{};origin.trace=-1;origin.last=n;
       for(int j=0;j<n;j++)origin.rem.set(j);
       a0.assign(R,origin);r0.assign(R,startFlow);
       vector<Seq> paths(R);vector<int>used(n,0),at;
       vector<double> target_count(n,0.),marg(n),z(R);
       vector<vector<double>> cost(R,vector<double>(n));
       for(int t=0;t<n;t++){
          if(sec()>stop)return false;
          makeLayer(t);if(t+1<n)nextFields(t);
          double q=0.;
          for(int j=0;j<n;j++)q+=fo[t][j]*ba[t][j];
          for(int j=0;j<n;j++){
            target_count[j]+=R*fo[t][j]*ba[t][j]/max(1.e-250,q)/max(1.e-4,occ[j]);
            marg[j]=used[j]-target_count[j];
          }
          for(int r=0;r<R;r++){
             auto& x=a0[r];z[r]=rowCondition(r,x.last,x.rem);
             for(int j=0;j<n;j++){
                if(!x.rem.has(due[j])){cost[r][j]=1.e60;continue;}
                double w=arcWeight(x.last,j)+target[j]+eta*(pen[t][j]-charge(j,x.s));
                if(t+1<n)w+=continuation(x.rem,j);
                w+=tau*influence*reduced(r,j,x.rem);
                cost[r][j]=-w;
             }
          }
          double total=allocate_rows(cost,[&](int j,int t0){
             return tau*(asinh(marg[j]+t0+.5)+log(1.+t0));
          },at);
          if(!(total<1.e50))return false;
          r1.clear();
          for(int r=0;r<R;r++){
             int j=at[r];auto& x=a0[r];
             if(!x.rem.has(due[j]))abort();
             copyFlow(r,x.last,j,z[r]+reduced(r,j,x.rem));
             x.rem.reset(due[j]);x.last=j;x.s+=mass[j];
             paths[r].push_back(j);used[j]++;
          }
          r0.swap(r1);stage++;
       }
       for(int j=0;j<n;j++)assert(used[j]==R);
       for(auto&v:paths)offer(v);
       return true;
    }
