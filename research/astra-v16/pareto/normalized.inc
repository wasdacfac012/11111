    // Column scaling followed by the exact minimum over row prices.
    // Each parent is expanded only once, so all children share its row deletion.
    alignas(64) float deltaU[M]{}; int touched[M];
    float rowCondition(int pos,int tail,const Mask &m){
       Remain &f=r0[pos];
       float ans=f.value-logf(f.u[tail]/startFlow.u[tail]);
       int count=0;
       for(Arc e:outflow[tail])if(e.x==n||m.has(due[e.x])){
          int z=e.x;
          float old=f.in[z],now=old-e.w;
          f.in[z]=now;
          float delta=e.w/(old*now);
          ans+=logf(now/old)+eps*delta;
          for(Arc p:inflow[z])if(p.x!=n&&m.has(due[p.x])){
             if(deltaU[p.x]==0)touched[count++]=p.x;
             deltaU[p.x]+=p.w*delta;
          }
       }
       for(int h=0;h<count;h++){
          int z=touched[h];float old=f.u[z];
          f.u[z]+=deltaU[z];deltaU[z]=0;
          ans+=logf(f.u[z]/old);
       }
       return ans;
    }
    float colCondition(int pos,int tail,int j,const Mask &m)const{
       const Remain &v=r0[pos];
       float ic=1/v.in[j];
       float ans=logf(startFlow.in[j]*ic)-eps*ic;
       for(Arc e:inflow[j])if(e.x!=n&&m.has(due[e.x])){
          ans+=logf(1-e.w*ic/v.u[e.x]);
       }
       return ans;
    }
    void copyFlow(int pos,int tail,int j,float value,const Mask &m){
       const Remain&v=r0[pos];r1.emplace_back(v);
       Remain&u=r1.back();u.value=value;
       float ic=1/u.in[j];
       for(Arc e:inflow[j])if(e.x!=n&&m.has(due[e.x]))u.u[e.x]-=e.w*ic;
#ifdef CHECK_COUPLED
       Mask keep=m;keep.reset(due[j]);
       double test=0;
       for(int a=0;a<=n;a++){
          if(a!=n&&m.has(due[a])){
             double q=eps;
             for(Arc e:outflow[a])if(e.x==n||keep.has(due[e.x]))q+=e.w/u.in[e.x];
             if(fabs(q-u.u[a])>1.e-4)abort();
             test+=log(q/startFlow.u[a]);
          }
          if(a==n||keep.has(due[a])){
             double b=eps;
             for(Arc e:inflow[a])if(e.x!=n&&m.has(due[e.x]))b+=e.w;
             if(fabs(b-u.in[a])>1.e-4)abort();
             test+=log(b/startFlow.in[a])+eps/b;
          }
          test-=eps/startFlow.in[a];
       }
       if(fabs(value-test)>0.0001*n){cerr<<value<<" vs "<<test<<"\n";abort();}
#endif
    }
