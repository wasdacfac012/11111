    // Column prices c and actual row denominators r on the residual assignment.
    inline float rowCondition(int pos,int tail,const Mask&){
       auto&v=r0[pos];
       float ans=v.value-logf(v.out[tail]/startFlow.out[tail]);
       // This parent is expanded exactly once. Inactivate its tail row so
       // every subsequent gather contributes a neutral factor.
       v.out[tail]=1.e30f;
       return ans;
    }
    inline float reduced(int pos,int j,const Mask &m)const{
       auto&v=r0[pos];
       float c=v.in[j],ans=logf(c)-eps*(c-1.f);
       for(auto&e:inflow[j])
          ans+=logf(max(1.e-7f,1.f-e.w*c/v.out[e.x]));
       return ans;
    }
    int updates=0;
    float drift=0;
    void copyFlow(int pos,int tail,int j,float value){
       auto&v=r0[pos];r1.emplace_back();
       auto&u=r1.back();u.value=value;
       const auto&m=a0[pos].rem;
       float c=v.in[j];
       copy_n(v.out,n+1,u.out);copy_n(v.in,n+1,u.in);
       for(auto e:inflow[j])u.out[e.x]-=e.w*c;
       // Refit only columns exposed by loss of the tail, propagating their
       // revised prices into all affected row denominators.
       for(auto e:outflow[tail]){
           int h=e.x;if(h==j||(h!=n&&!m.has(due[h])))continue;
           float grad=eps;
           for(auto y:inflow[h])grad+=y.w/u.out[y.x];
           float old=u.in[h],nw=1.f/grad;
           float dc=nw-old;
           if(abs(dc)<.04f*old)continue;
           #ifdef TRACE
           ++updates;
#endif
           float delta=-logf(nw/old)+eps*dc;
           for(auto y:inflow[h]){
              float den=u.out[y.x];u.out[y.x]+=dc*y.w;
              delta+=logf(u.out[y.x]/den);
           }
           u.in[h]=nw;u.value+=delta;
#ifdef AUDIT
           assert(delta<1.e-4f);
#endif
       }
#ifdef AUDIT
       double actual=0;
       for(int i=0;i<=n;i++){
         if(i<n&&m.has(due[i])){
            double s=eps;
            for(auto a:outflow[i])if(a.x!=j&&(a.x==n||m.has(due[a.x])))s+=a.w*u.in[a.x];
            assert(fabs(s-u.out[i])<3.e-5);
            actual+=log(s/startFlow.out[i]);
         }
         if(i!=j&&(i==n||m.has(due[i])))actual+=eps*(u.in[i]-1)-log(u.in[i]);
       }
       drift=max(drift,float(fabs(u.value-actual)));assert(drift<.01);
#endif
    }
