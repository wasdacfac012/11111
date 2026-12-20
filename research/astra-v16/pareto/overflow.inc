    // Endpoint mass that pointed to an outside partner now absent in every label.
    vector<float> original;
    double loose[2*M];
    vector<pair<int,double>> external[2*M];
    int indexInGroup[2*M][vcLimit];
    void refreshRook(){
       int live[2*M]={};
       for(auto &r:r0)for(int c=0;c<T.nc;c++)live[c]|=r.bits[c];
       double mu[2*M];
       vector<double> old(1<<vcLimit),now(1<<vcLimit);
       for(int c=0;c<T.nc;c++)if(live[c]){
          int u=live[c];bool changed=false;
          for(int mask=u;mask;mask&=mask-1){
             int v=indexInGroup[c][__builtin_ctz(mask)];
             double missing=0;
             for(auto [x,p]:external[v])if(!(live[T.component[x]]&T.id[x]))missing+=p;
             mu[v]=max(1.e-9,1.-missing/loose[v]);if(missing>0)changed=true;
          }
          if(!changed)continue;
          old[0]=now[0]=1;
          int off=T.offset[c];
          for(int mask=(-u)&u;mask;mask=(mask-u)&u){
             int first=indexInGroup[c][__builtin_ctz(mask)],left=mask&(mask-1);
             double a=old[left],b=now[left]*mu[first];
             for(auto [v,w]:T.incident[first])if(left&T.id[v]){
                a+=w*old[left^T.id[v]];b+=w*now[left^T.id[v]];
             }
             old[mask]=a;now[mask]=b;
             T.diff[off+mask]=original[off+mask]+float(log(b/a));
          }
       }
       for(auto &r:r0){
          double value=0;
          for(int c=0;c<T.nc;c++)value+=at(c,r.bits[c]);
          r.value=float(value);
       }
    }
