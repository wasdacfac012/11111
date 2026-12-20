// Joint rank regularization with directed consecutive-contact penalties.
struct RankFit {
   struct Edge{int x,y;double lo,hi,z=0;};
   vector<Edge> link;
   double f[N],price[N]{};
   int rounds=0;
   void fit(Potential&d){
      for(int x=0;x<n;x++)f[x]=d.expectedRank[x];
      for(int x=0;x<n;x++){
         double var=1;
         for(int a=0;a<d.m;a++)if(a!=d.axis[x])var+=d.s2[x][a];
         double gain=sqrt(var);
         for(int y=0;y<n;y++){
            double p=d.projected[x][y];if(p<.01)continue;
            double w=gain*p/max({1.f,d.supply[x],d.demand[y]});
            link.push_back({x,y,-w,w});
         }
      }
      for(int x=0;x<n;x++)for(int y:d.reverse?pre[x]:post[x])
         link.push_back({x,y,-1.e30,0});
      for(int it=0;it<100;it++){
         ++rounds;double lim=0;
         for(auto&e:link){
            double z=clamp(e.z+.5*(f[e.y]-f[e.x]-1),e.lo,e.hi);
            double delta=z-e.z;
            f[e.x]+=delta;f[e.y]-=delta;e.z=z;
            lim=max(lim,abs(delta));
         }
         for(int x=0;x<n;x++){
            double u=f[x]+price[x],v=clamp(u,double(d.low[x]),double(d.high[x]));
            lim=max(lim,abs(f[x]-v));price[x]=u-v;f[x]=v;
         }
         if(lim<1.e-5)break;
      }
      double moved=0,maxbad=0;
      for(int x=0;x<n;x++){
          moved+=abs(f[x]-d.expectedRank[x]);
          d.expectedRank[x]=f[x];
          for(int y:d.reverse?pre[x]:post[x])maxbad=max(maxbad,f[x]+1-f[y]);
      }
#ifdef LIMITWORK
      cerr<<"coherence rows="<<link.size()<<" sweeps="<<rounds<<" shift="<<moved/n<<" worst_gap="<<maxbad<<"\n";
#endif
   }
};
