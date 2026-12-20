    // Conditional tail-event inference, wide graphs. For each t and last j
    // retain the strongest deviations in the first-hit probability of i.
    static constexpr int MKeep=18;
    struct Hint{short slot; float amount;};
    struct Probe{
      Hint a[MKeep];int size;float intercept;
      float correction(const Mask&m) const {
        float x=intercept;
        for(int h=0;h<size;h++)if(m.has(a[h].slot))x+=a[h].amount;
        return x;
      }
    };
    vector<Probe> hint;
    void hazards(){
      hint.clear();hint.resize(n*n);
      vector<float> F(size_t(2)*M*M);
      float q[M],total[M]{},value[M],wt[M];
      double mass[M];
      for(int t=n-2;t>=0;t--){
        auto P=F.data()+size_t(t&1)*M*M,A=F.data()+size_t(1-(t&1))*M*M;
        int len=length[t],l=length[t+1];
        for(int b=0;b<l;b++){
           int x=active[t+1][b];mass[x]=ba[t+1][x]*expt[t+1][x]*zPrice[x];
           total[x]+=pnode[t+1][x];
        }
        for(int b=0;b<len;b++){
          int j=active[t][b];auto r=P+j*M;
          fill_n(r,n,0.f);double mx=0;
          for(int h=0;h<l;h++){int x=active[t+1][h];mx=max(mx,mass[x]*arcK[j][x]);}
          double f=0;
          if(mx<1e-190)continue;
          for(int h=0;h<l;h++){
            int x=active[t+1][h];double u=mass[x]*arcK[j][x];
            if(u<mx*1.e-3)continue;
            float a=u/mx;auto s=A+x*M;
            for(int k=0;k<n;k++)r[k]+=a*s[k];
            r[x]+=a*(1-s[x]);f+=a;
          }
          float scale=1./max(f,1.e-20);
          for(int k=0;k<n;k++)r[k]=min(1.f,r[k]*scale);
        }
        // Average over the ending vertex in this layer. Subtract the
        // unconditional occupancy correction already represented by late.
        fill_n(q,n,0.f);
        for(int b=0;b<len;b++){
          int j=active[t][b];auto p=P+j*M;
          if(pnode[t][j]<1.e-9)continue;
          for(int i=0;i<n;i++)q[i]+=pnode[t][j]*p[i];
        }
        for(int b=0;b<len;b++){
          int j=active[t][b];auto p=P+j*M;
          auto &z=hint[t*n+j];float mx=0;
          int keep[M],count=0;
          // For a previously taken task use avoiding the task. For an
          // unvisited task use visiting it. Compare to the layer average.
          for(int h=0;h<len;h++){
            int i=active[t][h];
            if(hi[i]<=t||q[i]<.00002f)continue;
            float u=clamp(q[i],0.f,1.f);
            float a=logf((.06f+1-p[i])/(1.06f-u));
            float c=logf((.025f+p[i])/(.025f+u));
            if(i==j){z.intercept+=a;continue;}
            if(fabs(c-a)<.045f)continue;
            keep[count++]=i;wt[i]=a;value[i]=c-a;
          }
          if(count>MKeep)nth_element(keep,keep+MKeep,keep+count,[&](int i,int j){return abs(value[i])>abs(value[j]);});
          z.size=min(count,MKeep);
          for(int a=0;a<z.size;a++){
            int k=keep[a];z.a[a]={(short)due[k],value[k]};z.intercept+=wt[k];
          }
        }
      }
    }
