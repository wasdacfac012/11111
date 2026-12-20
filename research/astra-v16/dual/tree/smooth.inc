    // Row-pair collision control. U_i^2=(R_i^2+Z_i)/2 is homogeneous,
    // R_i sums the adjusted weights and Z_i sums their squares.
    static constexpr float A=.5f;
    static inline float denom(float r,float z){
       return A*r*r+(1-A)*z;
    }
    void beginNorm(){
       for(int i=0;i<=n;++i){
          float z=eps*eps;for(auto e:outflow[i])z+=e.w*e.w;
          startFlow.square[i]=z;
       }
    }
    inline float rowCondition(int pos,int tail,const Mask&){
       auto&v=r0[pos];
       float ans=v.value-.5f*logf(denom(v.out[tail],v.square[tail])/denom(startFlow.out[tail],startFlow.square[tail]));
       v.out[tail]=1.e13f;return ans;
    }
    inline float reduced(int pos,int j,const Mask &m)const{
       auto&v=r0[pos];float c=v.in[j],ans=logf(c)-eps*(c-1.f);
       float sum=0;
       for(auto&e:inflow[j]){
           float r=v.out[e.x],z=v.square[e.x],w=e.w*c;
           sum+=logf(max(.0000001f,denom(r-w,z-w*w)/denom(r,z)));
       }
       return ans+.5f*sum;
    }
    int updates=0;float drift=0;
    void copyFlow(int pos,int tail,int j,float value){
       auto&v=r0[pos];r1.emplace_back();
       auto&u=r1.back();u.value=value;
       const auto&m=a0[pos].rem;
       float c=v.in[j];
       copy_n(v.out,n+1,u.out);copy_n(v.in,n+1,u.in);copy_n(v.square,n+1,u.square);
       for(auto e:inflow[j]){
          float x=e.w*c;u.out[e.x]-=x;u.square[e.x]-=x*x;
       }
       for(auto e:outflow[tail]){
           int h=e.x;if(h==j||(h!=n&&!m.has(due[h])))continue;
           float old=u.in[h],grad=eps,curv=0;
           for(auto y:inflow[h]){
              float r=u.out[y.x],z=u.square[y.x];
              float a=y.w/denom(r,z);
              grad+=(A*r+(1-A)*y.w*old)*a;
              curv+=y.w*a;
           }
           float b=grad-curv*old;
           float nw=2.f/(b+sqrtf(b*b+4.f*curv));
           float dc=nw-old;
           if(abs(dc)<.04f*old)continue;
           #ifdef TRACE
           ++updates;
           #endif
           float delta=-logf(nw/old)+eps*dc,loss=0,ds=(nw+old)*dc;
           for(auto y:inflow[h]){
              float& r=u.out[y.x];float& z=u.square[y.x];
              float oldden=denom(r,z);
              r+=dc*y.w;z+=ds*y.w*y.w;
              loss+=logf(denom(r,z)/oldden);
           }
           delta+=.5f*loss;
           u.in[h]=nw;u.value+=delta;
#ifdef AUDIT
           assert(delta<1.e-4f);
#endif
       }
#ifdef AUDIT
       double actual=0;
       for(int i=0;i<=n;i++){
         if(i<n&&m.has(due[i])){
            double s=eps,z=eps*eps;
            for(auto a:outflow[i])if(a.x!=j&&(a.x==n||m.has(due[a.x]))){
                double y=a.w*double(u.in[a.x]);s+=y;z+=y*y;
            }
            assert(fabs(s-u.out[i])<3.e-5);
            actual+=.5*log(denom(s,z)/denom(startFlow.out[i],startFlow.square[i]));
         }
         if(i!=j&&(i==n||m.has(due[i])))actual+=eps*(u.in[i]-1)-log(u.in[i]);
       }
       drift=max(drift,float(fabs(u.value-actual)));
       assert(drift<.1);
#endif
    }
