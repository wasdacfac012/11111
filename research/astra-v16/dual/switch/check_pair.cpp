#define SELFTEST
#include "pair.cpp"
int main(){
 using namespace orbit;
 mt19937_64 rng(218523);
 int cases=0,subsets=0,legal=0,children=0,rankchecks=0;double worstP=0,worstB=0,worstE=0,worstR=0,worstQ=0;
 auto mem=make_unique<PairDP>();auto&v=*mem;
 for(n=2;n<=10;++n)for(int rep=0;rep<100;rep++){
   ++cases;
   Q=rng()%1000;capB=1000000000000LL;fixedBill=1+rng()%2000000;
   Seq p(n),q(n);
   iota(p.begin(),p.end(),0);shuffle(p.begin(),p.end(),rng);q=p;shuffle(q.begin(),q.end(),rng);
   for(int i=0;i<n;i++){
       preds[i].reset();Lo[i]=0;Hi[i]=n-1;
       job[i]={I64(rng()%50001),I64(1+rng()%10000)};
       arc[i][n]=arc[n][i]={};
       for(int j=0;j<n;j++)arc[i][j]={int(rng()%100001),int(rng()%1001)};
   }
   v.build(p,q,rng);v.prepare(1+rng()%900000,1);
   int k=v.k;
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)v.R[i][j]=double(int(rng()%20001)-10000);
   v.setupPair();
   double z0=1;
   for(int i=0;i<k;++i){
      v.lam[i]=rep%2?1:ldexp(1.,int(rng()%5)-2);z0*=v.lam[i];
   }
   double Z=v.inverse()/z0;
   vector<double> weights(1<<k),edges(1<<k),bills(1<<k),pairs(1<<k);
   vector<Seq> ranks(1<<k);
   for(int m=0;m<(1<<k);m++){
       ++subsets;int f[N];double w=1;
       for(int i=0;i<k;i++)if((f[i]=(m>>i)&1))w/=v.lam[i];
       Seq s=v.realize(f);
       if(m==0)assert(s==p);
       if(m==(1<<k)-1)assert(s==q);
       int M[16][16]={};
       for(int i=0;i<k;i++)for(int j=0;j<k;j++)M[i][j]=f[i]&&f[j]?v.chord(i,j):int(i==j);
       int det=1;
       for(int t=0;t<k;t++){
          int y=t;while(y<k&&!M[y][t])++y;
          if(y==k){det=0;break;}
          if(t!=y){swap(M[y],M[t]);det=-det;}
          int pivot=M[t][t];
          assert(abs(pivot)==1);det*=pivot;
          for(int i=t+1;i<k;i++){
             int r=M[i][t]*pivot;
             for(int j=t;j<k;j++)M[i][j]-=r*M[t][j];
          }
       }
       assert(det==int(!s.empty()));
       if(s.empty())continue;
       ++legal;
       auto x=read_cost(s);
       weights[m]=w;edges[m]=x.gain-v.H*x.risk/500000.;bills[m]=x.bill;
       ranks[m].resize(n);
       for(int i=0;i<n;i++)ranks[m][s[i]]=i;
       for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(ranks[m][p[i]]<ranks[m][p[j]])pairs[m]+=v.R[i][j];
   }
   Seq order(k);iota(order.begin(),order.end(),0);shuffle(order.begin(),order.end(),rng);
   for(int depth=0;depth<=k;++depth){
      double e0=0,b0=0,tot=0,q0=0;
      vector<double> frac(k),av(n);
      for(int m=0;m<(1<<k);m++)if(weights[m]){
         double w=weights[m];tot+=w;e0+=w*edges[m];b0+=w*bills[m];q0+=w*pairs[m];
         for(int j=0;j<k;j++)if(m>>j&1)frac[j]+=w;
         for(int i=0;i<n;i++)av[i]+=w*ranks[m][p[i]];
      }
      assert(abs(tot-Z)<1.e-7);
      worstQ=max(worstQ,abs(q0/tot-v.expectedPair()));
      worstB=max(worstB,abs(b0/tot-v.expectedCost()));
      worstE=max(worstE,abs(e0/tot-v.expectedEdges()));
      for(int j=0;j<k;j++)worstP=max(worstP,abs(v.prob(j)-frac[j]/tot));
      for(int i=0;i<n;i++){
         ++rankchecks;
         double pred=i;
         for(int j=0;j<k;j++)if(v.l[j]/2<=i&&i<v.r[j]/2){
            for(int t=0;t<k;t++)pred+=.5*(v.G[t][j]-v.G[j][t])*v.len[t];
         }
         worstR=max(worstR,abs(av[i]/tot-pred));
      }
      if(depth==k)break;
      int t=order[depth];double pp=v.prob(t);
      for(int x=0;x<2;x++){
         double s=x?pp:1-pp;
         if(s<1.e-10)continue;
         double ee=0,bb=0,qq=0;
         for(int m=0;m<(1<<k);m++)if(((m>>t)&1)==x){ee+=weights[m]*edges[m];bb+=weights[m]*bills[m];qq+=weights[m]*pairs[m];}
         double h=v.stepFactor(t,x);
         worstQ=max(worstQ,abs(qq/(tot*s)-v.expectedPair()-h*v.pairCoef(t)));
         worstB=max(worstB,abs(bb/(tot*s)-v.expectedCost()-h*v.costCoef(t)));
         worstE=max(worstE,abs(ee/(tot*s)-v.expectedEdges(t,h,x)));
         ++children;
      }
      int sel=pp<1.e-10?0:pp>1-1.e-10?1:int(rng()%2);
      double h=v.stepFactor(t,sel);v.commit(t,sel,h);
      for(int m=0;m<(1<<k);m++)if(((m>>t)&1)!=sel)weights[m]=0;
      Z*=sel?pp:1-pp;
   }
   assert(worstQ<1.e-5&&worstB<.1&&worstE<.0001&&worstP<1.e-7&&worstR<1.e-7);
 }
 cout<<setprecision(12)<<"PASS cases "<<cases<<" n=2..10 subsets "<<subsets<<" single_cycles "<<legal<<" children "<<children<<" conditional_rank_checks "<<rankchecks<<" max_delta_P "<<worstP<<" max_delta_bill "<<worstB<<" max_delta_edge "<<worstE<<" max_delta_rank "<<worstR<<" max_delta_pair "<<worstQ<<"\n";
}
