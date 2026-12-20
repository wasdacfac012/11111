// Rejoin two partial gap automata by a pair of long crossing packets.
namespace carry{
struct Join{
   Model F,B;
   struct Row{int x,t,a,r,m,v;double y;};
   vector<Row> L[Max],R[Max];
   double g[Max][Max],best,coeff,H;
   int bestf,bestb;
   Seq anchor,out;
   long long count=0,ok=0;
   double bestval;
   bool build(const Seq&p,int w,int d,double mu,double stop){
      anchor=out=p;Sol s=eval(p);bestval=val(s);H=max(1,Q+s.arcs.gain);coeff=H*mu*invB;
      best=0;bestf=bestb=-1;
      for(bool rev:{false,true}){
         auto& u=rev?B:F;u.prepare(p,rev,w,mu);auto v=u.solve(d,stop);
         if(v.empty())return false;
         auto q=eval(v);if(val(q)>bestval)bestval=val(q),out=v;
         for(int i=0;i<=n;i++)(rev?R[i]:L[i]).clear();
         for(int x=0;x<int(u.tab.size());x++){
            if(u.tab[x].score < -1e90)continue;
            auto [t,a,r,m,z]=u.read(x);
            // Both sides must carry a positive account.
            if(!m)continue;
            if(rev)R[n-t].push_back({x,n-t,n-r,n-a,m,n-1-z,u.tab[x].score});
            else L[t].push_back({x,t,a,r,m,z,u.tab[x].score});
         }
      }
      for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
         auto e=arc[i==0?n:F.p[i-1]][j==n?n:F.p[j]];
         g[i][j]=e.gain-H*e.risk*2.e-6;
      }
      return true;
   }
   bool run(int mid,double stop){
      for(int width=0;width<=mid;width++){
         for(int t=1;t+width<n;t++){
            int u=t+width;
            if(sec()>stop)return false;
            for(auto A:L[t]){
               if(F.front[A.a][A.r]<u-A.r+1)continue;
               double base=A.y-g[A.a][A.a]-g[t][t];
               if(width)base+=g[u][A.a]-g[u][u];
               Load left=F.load(A.a,A.r),middle=F.load(t,u);
               for(auto D:R[u]){
                   ++count;
                   if(t-D.a-A.m<F.back[D.a][D.r]||u-A.r+D.m>F.front[A.a][A.r])continue;
                   if(width&&(D.m-A.m<F.back[t][u]||D.m-A.m>F.front[t][u]))continue;
                   double z=base+D.y-g[D.r][D.r]+g[A.v+1][D.a]+g[D.r][width?t:A.a]+g[A.r][D.v];
                   Load right=F.load(D.a,D.r);
                   I delta=flip(left,middle+right)+flip(middle,right);
                   z-=coeff*delta;
                   if(z<best+1e-8)continue;
                   if(edges&&(!F.clear(A.a,A.r,D.a,D.r)||(width&&(!F.clear(A.a,A.r,t,u)||!F.clear(t,u,D.a,D.r)))))continue;
                   ++ok;best=z;bestf=A.x;bestb=D.x;
               }
            }
         }
      }
      return true;
   }
   void finish(){
      if(bestf<0)return;
      auto A=F.read(bestf),D=B.read(bestb);
      auto v=F.trace(bestf),w=B.trace(bestb);
      v.insert(v.end(),F.p+n-D.last,F.p+n-D.first);
      v.insert(v.end(),F.p+A.scan,F.p+n-D.scan);
      v.insert(v.end(),F.p+A.first,F.p+A.last);
      v.insert(v.end(),w.begin(),w.end());
      auto s=eval(v),q=eval(anchor);
      assert(s.bill<INF);
      double z=(s.arcs.gain-q.arcs.gain)-H*2e-6*(s.arcs.risk-q.arcs.risk)-coeff*(s.bill-q.bill);
      assert(fabs(z-best)<1.e-4);
      if(val(s)>bestval)bestval=val(s),out=v;
   }
};
}
