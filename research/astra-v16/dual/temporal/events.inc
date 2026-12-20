    struct Change {int row;vector<float> value;};
    vector<Change> calendar[M];
    double normTime[M];
    int location[M][M],hopId[M][M];
    long long changedRows=0,changedCells=0;
    void makeEvents(){
       for(int t=0;t<n;++t)calendar[t].clear();
       for(int j=0;j<=n;++j){
          fill_n(hopId[j],n,-1);
          for(int p=0;p<(int)inflow[j].size();++p)location[inflow[j][p].x][j]=p;
       }
#ifdef TEMPORAL_FLAT
       for(int e=0;e<(int)hop.size();++e)hopId[hop[e].i][hop[e].j]=e;
#endif
       // Rebuild the slot contribution of each retained arc. Recalibrate its
       // suffix mass by the ratio between the reweighted and raw root masses.
       vector<float> tail;
       for(int i=0;i<n;++i){
          auto&row=outflow[i];int d=int(row.size());if(d<2)continue;
          tail.assign(n*d,0);
          for(int a=0;a<d;++a){
             int j=row[a].x;
             if(j==n){for(int t=0;t<n;++t)tail[t*d+a]=row[a].w;continue;}
             double tot=0;
             for(int t=max(lo[i],lo[j]-1);t<=min(hi[i],hi[j]-1);++t){
                if(normTime[t]==0)continue;
                double q=fo[t][i]*arcK[i][j]*ba[t+1][j]*expt[t+1][j]*zPrice[j];
#ifdef TEMPORAL_FLAT
                int id=hopId[i][j];
                if(id>=0)q-=subtract(t,id);
#endif
                double z=max(0.,q/normTime[t]);
                tail[t*d+a]=float(z);tot+=z;
             }
             double ratio=tot>1.e-80?row[a].w/tot:0;
             for(int t=n-1;t>=0;--t)tail[t*d+a]=float(tail[t*d+a]*ratio)+(t+1==n?0.f:tail[(t+1)*d+a]);
          }
          double base=0;
          for(int a=0;a<d;++a)base+=row[a].w;
          double threshold=base*.5;
          for(int t=max(1,lo[i]+1);t<=hi[i]&&threshold>base*.002;t++){
             float*q=tail.data()+t*d;
             double sum=accumulate(q,q+d,0.);
             if(sum<base*.001)break;
             if(sum>threshold)continue;
             vector<float> values(d);
             for(int a=0;a<d;++a)values[a]=float(q[a]*base/sum);
             calendar[t].push_back({i,move(values)});
             threshold=.5*sum;
          }
       }
    }
    void applyEvents(int t){
       for(auto&e:calendar[t]){
          int i=e.row;
          auto& row=outflow[i];
          for(int a=0;a<int(row.size());++a){
              int j=row[a].x;
              row[a].w=pairT[j][i]=pairmass[i][j]=inflow[j][location[i][j]].w=e.value[a];
          }
          ++changedRows;
          for(int p=0;p<(int)a0.size();++p){
              auto&m=a0[p].rem;
              if(!m.has(due[i]))continue;
              auto&v=r0[p];float old=v.out[i],z=eps;
              for(auto r:row)if(r.x==n||m.has(due[r.x]))z+=r.w*v.in[r.x];
              v.value+=logf(z/old);v.out[i]=z;
              ++changedCells;
          }
       }
    }
