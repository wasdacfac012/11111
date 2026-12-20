// Model the return after taking x at frontier q, without constraining
// it to be a difference of two state potentials. It is used ONLY in forecast.
struct Reply {
   struct Bin {float w=0,y=0;};
   Bin bias[N],residual[N][D];
   void fit(const Potential&d,Schedule&sur,const Forest&h){
      vector<float> future(h.node.size()),target(h.node.size());
      for(int u=1;u<n;u++){
         int k=n-u;double mean=0,square=0;int count=0;
         for(int i=h.start[u];i<h.stop[u];i++){
            auto&p=h.node[i];int x=p.task;
            if(p.parent<0&&u!=1)continue;
            if(p.parent<0)future[i]=sur.gain[x][n];
            else{
               auto&next=h.node[p.parent];
               auto q=d.cover->flip(next.q);
               float g=sur.gain[x][next.task]-sur.charge(d,q,next.task)+sur.linear*(k+1);
               future[i]=g+.9f*future[p.parent];
            }
            ++count;mean+=future[i];square+=double(future[i])*future[i];
         }
         if(!count)continue;
         mean/=count;float inv=1./sqrt(.5+max(0.,square/count-mean*mean));
         for(int i=h.start[u];i<h.stop[u];i++){
            auto&p=h.node[i];if(p.parent<0&&u!=1)continue;
            float z=target[i]=clamp(float((future[i]-mean)*inv),-2.f,2.f);
            float w=sqrtf(p.mass);auto&b=bias[p.task];b.w+=w;b.y+=w*z;
         }
      }
      for(int x=0;x<n;x++)bias[x].y/=bias[x].w+8;
      for(int u=1;u<n;u++)for(int i=h.start[u];i<h.stop[u];i++){
          auto&p=h.node[i];if(p.parent<0&&u!=1)continue;
          int x=p.task;float w=sqrtf(p.mass),y=target[i]-bias[x].y;
          auto q=d.cover->flip(p.q);
          for(int a=0;a<d.m;a++)if(a!=d.axis[x]){
             auto&v=residual[x][d.id(a,q.p[a])];v.w+=w;v.y+=w*y;
          }
      }
      const float scale=d.opt.thermal;
      auto cell=[&](int x,int y){
         auto&v=residual[x][y];return scale*v.y/((8+v.w)*max(1,d.m-1));
      };
      for(int x=0;x<n;x++){
         sur.base[x]-=scale*bias[x].y;
         for(int a=0;a<d.m;a++)if(a!=d.axis[x]){
            float tail=cell(x,d.id(a,d.l[a]));
            sur.base[x]-=tail;
            for(int j=0;j<d.l[a];j++){
               int y=d.at[a][j];
               sur.debit[x][y]-=cell(x,y)-tail;
            }
         }
      }
      sur.compile(d);
   }
};
