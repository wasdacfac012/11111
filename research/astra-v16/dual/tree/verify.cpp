#define main tree_entry
#define AUDIT
#define TRACE
#include "tree.cpp"
#undef main
int main(){
 using Real=long double;
 mt19937 g(437317);
 auto worker=make_unique<Wave>();auto&w=*worker;
 long long checks=0,perm=0,positive=0;
 Real worst=0,worstLoss=0,proofErr=0;
 for(int test=0;test<60;++test){
   n=3+test%5;
   w.eps=.01f;
   for(int i=0;i<=n;++i){
      w.due[i]=i;w.startFlow.out[i]=w.eps;w.startFlow.in[i]=1;
      w.outflow[i].clear();w.inflow[i].clear();
   }
   shuffle(w.due,w.due+n,g);w.startFlow.value=0;
   for(int i=0;i<n;++i)w.bydue[w.due[i]]=i;
   for(int i=0;i<=n;++i)for(int j=0;j<=n;++j){
      w.pairmass[i][j]=0;
      if(i==j||g()%7==0)continue;
      float p=.005f+float(g()%999)/1000.f;
      w.pairmass[i][j]=p;w.startFlow.out[i]+=p;
      w.outflow[i].push_back({j,p});w.inflow[j].push_back({i,p});
   }
   w.buildMinor();
   Real correction=0;
   for(int i=0;i<n;++i)for(auto&t:w.cycles[i])if(t.node[0]==w.due[i])correction+=t.gap;
   vector<Real> memo((n+1)<<n,-1);
   auto optimum=[&](auto&&self,int i,int mask)->Real{
      Real&v=memo[(i<<n)|mask];if(v>=0)return v;
      if(!mask)return v=Real(w.pairmass[i][n])/w.startFlow.out[i];
      v=0;
      for(int z=mask;z;z&=z-1){
         int j=__builtin_ctz(z);
         v+=w.pairmass[i][j]*self(self,j,mask^(1<<j));
      }
      return v/=w.startFlow.out[i];
   };
   Seq seq(n);iota(seq.begin(),seq.end(),0);
   do{
      ++perm;
      int x=n,mask=(1<<n)-1;
      w.a0.assign(1,{});auto&m=w.a0.front().rem;
      for(int i=0;i<n;++i)m.set(i);
      w.r0.assign(1,w.startFlow);
      for(int j:seq){
         ++checks;float est=w.rowCondition(0,x,m)+w.reduced(0,j,m);
         w.r1.clear();w.copyFlow(0,x,j,est);
         m.reset(w.due[j]);mask^=1<<j;x=j;w.r0.swap(w.r1);
         auto&v=w.r0[0];int k=__builtin_popcount(mask);
         Real mat[8][8]{},reg=0,term=0,actual=0,ln[8]{},den[8]{};
         int id[8];
         for(int z=0,i=0;i<n;++i)if(mask>>i&1)id[z++]=i;
         id[k]=j;
         for(int b=0;b<=k;++b){
            int col=b==k?n:id[b];reg-=log(Real(v.in[col]));term+=w.eps*(v.in[col]-1.);
            int i=id[b];Real u=w.eps+w.pairmass[i][n]*Real(v.in[n]);
            for(int a=0;a<k;++a)u+=w.pairmass[i][id[a]]*Real(v.in[id[a]]);
            reg+=log(u/w.startFlow.out[i]);den[i]=u;
            ln[i]=log(v.in[i]*Real(w.reference[i])/u);
         }
         for(int b=0;b<k;++b)for(int a=0;a<k;++a)
            mat[b][a]=(b==a)-w.pairmass[id[b]][id[a]]*Real(v.in[id[a]])/den[id[b]];
         Real logdet=0;
         for(int b=0;b<k;++b){
            assert(mat[b][b]>0);logdet+=log(mat[b][b]);
            for(int a=b+1;a<k;++a){
               Real ratio=mat[a][b]/mat[b][b];
               for(int t=b;t<k;++t)mat[a][t]-=ratio*mat[b][t];
            }
         }
         for(int a=0;a<k;++a){
            int i=id[a];Real eta=1;
            for(auto&t:w.cycles[i])if(t.alive(m)){
               eta+=t.coef;
               if(t.node[0]==w.due[i]){
                  actual-=t.gap;
                  for(int k=0;k<t.l;++k)actual-=t.coef*ln[w.bydue[t.node[k]]];
               }
            }
            assert(abs(eta-v.eta[i])<1.e-4);
         }
         worst=max(worst,abs(v.value-correction-reg-term-actual));
         assert(worst<.002L);
         worstLoss=max(worstLoss,logdet-actual);
         assert(worstLoss<1.e-6L);
         auto z=optimum(optimum,x,mask);
         if(z>0){++positive;proofErr=max(proofErr,log(z)-reg-logdet);assert(proofErr<1.e-9L);}
      }
   }while(next_permutation(seq.begin(),seq.end()));
 }
 cout<<setprecision(11)<<"PASS cases 60 n=3..7 permutations "<<perm<<" checks "<<checks<<" positive Hamilton sums "<<positive<<" max recurrence gap "<<worst<<" upper violation(loop) "<<worstLoss<<" upper violation(det) "<<proofErr<<"\n";
}
