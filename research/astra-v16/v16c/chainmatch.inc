struct ChainMatch{
   static constexpr int M=512;
   struct Arc{int x;float w;};
   vector<Arc> outflow[M];
   struct{float in[M],out[M];uint16_t bits[2*M];} startFlow;
   /* table-code */
   struct alignas(16) Picker{
      unsigned char index[16]{},threshold[16];
      Picker(){memset(threshold,127,sizeof(threshold));}
      inline int read(const Cut& q)const{
#if defined(__SSSE3__)
         auto cut=_mm_loadu_si128(reinterpret_cast<const __m128i*>(&q));
         auto test=_mm_shuffle_epi8(cut,_mm_load_si128(reinterpret_cast<const __m128i*>(index)));
         return _mm_movemask_epi8(_mm_cmpgt_epi8(test,_mm_load_si128(reinterpret_cast<const __m128i*>(threshold))));
#else
         int m=0;for(int t=0;t<16;t++)if(q.p[index[t]]>threshold[t])m|=1<<t;
         return m;
#endif
      }
   } pick[2*M];
   void build(const Potential& d){
      for(int i=0;i<=n;i++)startFlow.out[i]=startFlow.in[i]=.01f;
      for(int i=0;i<n;i++)for(int j=0;j<n;j++){
         float p=d.projected[i][j];
         if(p<.003f)continue;
         outflow[i].push_back({j,p});startFlow.out[i]+=p;startFlow.in[j]+=p;
      }
      prepareRook();
      for(int i=0;i<2*n+2;i++)if(i%(n+1)!=n){
         int c=T.component[i],j=__builtin_ctz(T.id[i]),x=i%(n+1);
         pick[c].index[j]=d.axis[x];pick[c].threshold[j]=d.rank[x];
      }
      for(float &x:T.diff)x*=.5f*d.opt.edgeT;
   }
   inline float change(const Cut& q,int x)const{
      int y=x+n+1,a=T.component[x],b=T.component[y];
      int m=pick[a].read(q),p=m|T.id[x];
      if(a==b)return at(a,p|T.id[y])-at(a,m);
      int k=pick[b].read(q);
      return at(a,p)-at(a,m)+at(b,k|T.id[y])-at(b,k);
   }
   void project(const Potential& d, Schedule& f)const{
      float coeff[1<<vcLimit];
      for(int h=0;h<=2*n+1;h++){
         auto &g=T.groups[h];if(g.size()<2)continue;
         int k=g.size(),lim=1<<k,c=T.component[h];
         copy_n(&T.diff[T.offset[c]],lim,coeff);
         for(int a=1;a<lim;a*=2)for(int b=0;b<lim;b+=2*a)
            for(int j=b;j<b+a;j++){
               float u=coeff[j],v=coeff[j+a];coeff[j]=u+v;coeff[j+a]=u-v;
            }
         for(int i:g)for(int j:g)if(i!=j){
            int x=i%(n+1),y=j%(n+1);
            if(x==y)continue;
            float w=coeff[T.id[i]|T.id[j]]*2.f/lim;
            if(d.axis[x]==d.axis[y])f.base[x]+=d.rank[x]<d.rank[y]?w:-w;
            else{
               f.base[x]-=w;
               for(int s=0;s<=d.rank[y];s++)f.debit[x][d.at[d.axis[y]][s]]+=2*w;
            }
         }
      }
   }
};
