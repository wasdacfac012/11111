// Fit a signed quadratic conditional continuation on a forest of reversed prefixes.
// State value is a signed sum of squared additive features, evaluated after
// moving a chain head. Train only on this instance, no external data.
struct Quadratic {
   static constexpr int C=8;
   struct Vec{float w[C]{};};
   Vec embed[D];
   struct Row{uint16_t x[K];float y;};

   float scale=0;
   static inline float activation(float v){return v*v;}
   static inline float value(const Vec&z){
      float s=0;for(int i=0;i<C;i++)s+=(i&1?1.f:-1.f)*activation(z.w[i]);
      return s*.25f;
   }
   static inline Vec sum(const Vec&l,const Vec&r){
      Vec z;for(int i=0;i<C;i++)z.w[i]=l.w[i]+r.w[i];return z;
   }

   void fit(const Potential&d,Schedule&f,const Forest&h){
      mt19937 rng(531828);
      float init=.6f/sqrtf(float(d.m));
      for(int x=0;x<n+d.m;x++)for(float&v:embed[x].w)v=rng()&1?init:-init;
      int count=h.node.size();
      vector<float> ret(count);
      vector<Row> samples;

      for(int u=1;u<n;u++){
         int k=n-u;double mean=0,square=0;int from=samples.size();
         for(int i=h.start[u];i<h.stop[u];i++){
            auto&p=h.node[i];int x=p.task;
            if(p.parent<0&&u!=1)continue;
            if(p.parent<0)ret[i]=f.gain[x][n];
            else{
               auto&next=h.node[p.parent];
               auto q=d.cover->flip(next.q);
               float g=f.gain[x][next.task]-f.charge(d,q,next.task)+f.linear*(k+1);
               ret[i]=g+.9f*ret[p.parent];
            }
            Row e{};auto q=d.cover->flip(p.q);e.y=ret[i];
            for(int a=0;a<d.m;a++)e.x[a]=d.id(a,q.p[a]);
            samples.push_back(e);mean+=ret[i];square+=double(ret[i])*ret[i];
         }
         int sz=int(samples.size())-from;if(!sz)continue;
         mean/=sz;float inv=1./sqrt(.5+max(0.,square/sz-mean*mean));
         for(int i=from;i<int(samples.size());i++)
            samples[i].y=clamp(float((samples[i].y-mean)*inv),-2.f,2.f);
      }
      if(samples.empty())return;
      auto encode=[&](const Row&r){
         Vec z;
         for(int a=0;a<d.m;a++)z=sum(z,embed[r.x[a]]);
         return z;
      };
      // Online normalized gradient on per-depth standardized returns.
      int amount=min(50000,int(samples.size())*2);
      for(int step=0;step<amount;step++){
         const Row&r=samples[(uint64_t(rng())*samples.size())>>32];
         Vec z=encode(r),grad;
         float norm=.1f;for(float w:z.w)norm+=.25f*w*w;
         float delta=(r.y-value(z))*(.2f-.16f*step/amount)*.5f/(norm*d.m);
         for(int j=0;j<C;j++)grad.w[j]=(j&1?delta:-delta)*z.w[j];
         for(int a=0;a<d.m;a++){
            auto&v=embed[r.x[a]];v=sum(v,grad);
         }
      }
      scale=.5f*d.opt.thermal;
      install(d,f);
   }
   static float dot(const Vec&a,const Vec&b){
      float s=0;for(int j=0;j<C;j++)s+=(j&1?1.f:-1.f)*a.w[j]*b.w[j];
      return .25f*s;
   }
   void install(const Potential&d,Schedule&f){
      for(int a=0;a<d.m;a++)for(int j=0;j<d.l[a];j++){
         int x=d.at[a][j],next=d.id(a,j+1);
         Vec delta;
         for(int h=0;h<C;h++)delta.w[h]=embed[next].w[h]-embed[x].w[h];
         float own=value(embed[x])-value(embed[next]);
         f.base[x]+=scale*own;
         for(int b=0;b<d.m;b++)if(b!=a){
            float ref=-2*scale*dot(embed[d.id(b,d.l[b])],delta);
            f.base[x]+=ref;
            for(int t=0;t<d.l[b];t++){
               int y=d.at[b][t];
               f.debit[x][y]+=-2*scale*dot(embed[y],delta)-ref;
            }
         }
      }
   }
};
