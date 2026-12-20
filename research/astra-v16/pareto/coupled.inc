    // Evaluate the regularized entropy dual with a shared row-column scaling.
    // Modify the parent here: all its proposals delete precisely this row.
    float rowCondition(int pos,int tail,const Mask &m){
       Remain &v=r0[pos];
       float ir=1/v.out[tail];
       float ans=v.value-remaining(1-v.out[tail]/startFlow.out[tail])+1-v.u[tail]*ir;
       for(Arc e:outflow[tail])if(e.x==n||m.has(due[e.x])){
          int z=e.x;
          float old=v.in[z],now=old-e.w;
          v.in[z]=now; v.v[z]-=e.w*ir;
          float delta=e.w/(old*now);
          ans+=remaining(e.w/old)+v.v[z]*delta;
          for(Arc p:inflow[z])v.u[p.x]+=p.w*delta;
       }
       return ans;
    }
    float colCondition(int pos,int tail,int j,const Mask &m)const{
       const Remain &v=r0[pos];
       float ic=1/v.in[j];
       float ans=-remaining(1-v.in[j]/startFlow.in[j])-v.v[j]*ic;
       for(Arc e:inflow[j])if(e.x!=n&&m.has(due[e.x])){
          float old=v.out[e.x];
          ans+=remaining(e.w/old)+(v.u[e.x]-e.w*ic)*(e.w/(old*(old-e.w)));
       }
       return ans;
    }
    void copyFlow(int pos,int tail,int j,float value,const Mask &m){
       const Remain&v=r0[pos];r1.emplace_back(v);
       Remain&u=r1.back();u.value=value;
       float ic=1/u.in[j];
       for(Arc e:inflow[j])if(e.x!=n&&m.has(due[e.x])){
          int z=e.x;float old=u.out[z],now=old-e.w;
          u.out[z]=now;u.u[z]-=e.w*ic;
          float delta=e.w/(old*now);
          for(Arc p:outflow[z])u.v[p.x]+=p.w*delta;
       }
#ifdef CHECK_COUPLED
       Mask keep=m;keep.reset(due[j]);
       double test=0;
       for(int a=0;a<=n;a++){
          if(a!=n&&m.has(due[a])){
             double b=eps,q=eps;
             for(Arc e:outflow[a])if(e.x==n||keep.has(due[e.x]))b+=e.w,q+=e.w/u.in[e.x];
             if(fabs(b-u.out[a])>1.e-4||fabs(q-u.u[a])>1.e-4)abort();
             test+=log(b/startFlow.out[a])+q/b-1;
          }
          if(a==n||keep.has(due[a])){
             double b=eps,q=eps;
             for(Arc e:inflow[a])if(e.x!=n&&m.has(due[e.x]))b+=e.w,q+=e.w/u.out[e.x];
             if(fabs(b-u.in[a])>1.e-4||fabs(q-u.v[a])>1.e-4)abort();
             test+=log(b/startFlow.in[a])+eps/b;
          }
          test-=startFlow.u[a]/startFlow.out[a]+eps/startFlow.in[a]-1;
       }
       if(fabs(value-test)>0.003*n){cerr<<value<<" vs "<<test<<"\n";abort();}
#endif
    }
