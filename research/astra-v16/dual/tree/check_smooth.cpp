// All residual states, independent reconstruction and exact normalized permanent.
#define main inherited_driver
#define AUDIT
#define TRACE
#include "smooth.cpp"
#undef main
int main(){
 mt19937 rng(214342);long long orders=0,states=0,nonzeros=0;int cases=0;
 auto wg=make_unique<Wave>();auto&w=*wg;
 w.r0.reserve(1);w.r1.reserve(1);
 double err=0,area=0;
 for(n=3;n<=7;n++)for(int test=0;test<16;test++){
   ++cases;
   w.eps=test%2?.01f:.012f;
   for(int i=0;i<=n;i++){
     w.due[i]=i;w.startFlow.out[i]=w.eps;w.startFlow.in[i]=1.f;
     w.outflow[i].clear();w.inflow[i].clear();
   }
   shuffle(w.due,w.due+n,rng);w.startFlow.value=0;
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++){
      w.pairT[j][i]=0.f;
      if(i==j||rng()%3==0)continue;
      float q=.02f+float(rng()%1000)/1000.f;
      w.pairT[j][i]=q;w.startFlow.out[i]+=q;
      w.outflow[i].push_back({j,q});w.inflow[j].push_back({i,q});
   }
   w.beginNorm();
   vector<int> p(n);iota(p.begin(),p.end(),0);
   vector<double> memo((n+1)<<n,-1);
   auto perm=[&](auto&&perm,int x,int mask)->double{
      double&s=memo[(x<<n)|mask];if(s>=0)return s;
      vector<int> r{x},c{n};for(int i=0;i<n;i++)if((mask>>i)&1){r.push_back(i);c.push_back(i);}
      vector<double> d(1u<<r.size(),0);d[0]=1;
      for(int h=1;h<int(d.size());h++){
         int y=r[__builtin_popcount(h)-1];
         for(int z=h;z;z&=z-1){
           int j=c[__builtin_ctz(z)];
           d[h]+=d[h^(z&-z)]*double(w.pairT[j][y])/sqrt(w.denom(w.startFlow.out[y],w.startFlow.square[y]));
         }
      }
      return s=d.back();
   };
   do{
      ++orders;
      int x=n,mask=(1<<n)-1;
      w.a0.assign(1,{});auto&m=w.a0[0].rem;
      for(int i=0;i<n;i++)m.set(i);
      w.r0.assign(1,w.startFlow);
      for(int j:p){
         ++states;
         float z=w.rowCondition(0,x,m)+w.reduced(0,j,m);
         auto&v=w.r0[0];double exact=0;
         for(int i=0;i<n;i++)if(m.has(w.due[i])){
            double y=w.eps,sq=y*y;
            for(int a=0;a<=n;a++)if(a!=j&&(a==n||m.has(w.due[a]))){double x=w.pairT[a][i]*double(v.in[a]);y+=x;sq+=x*x;}
            exact+=.5*log(w.denom(y,sq)/w.denom(w.startFlow.out[i],w.startFlow.square[i]));
         }
         for(int h=0;h<=n;h++)if(h!=j&&(h==n||m.has(w.due[h])))exact+=w.eps*(v.in[h]-1.)-log(double(v.in[h]));
         err=max(err,abs(exact-z));
         assert(abs(exact-z)<.03);
         w.r1.clear();w.copyFlow(0,x,j,z);
         m.reset(w.due[j]);mask^=1<<j;x=j;w.r0.swap(w.r1);
         const double q=perm(perm,x,mask);
         if(q>0){++nonzeros;area=max(area,log(q)-w.r0[0].value-w.eps*(n+1));assert(area<.001);}
      }
   }while(next_permutation(p.begin(),p.end()));
 }
 cout<<setprecision(12)<<"instances "<<cases<<" orders "<<orders<<" transitions "<<states<<" updates "<<w.updates<<" nonzero_permanents "<<nonzeros<<" max_pre_error "<<err<<" max_post_error "<<w.drift<<" max_positive_violation "<<area<<"\n";
}
