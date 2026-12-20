// Exhaustive verification of structural cuts and incremental matching repair.
#define ASTRA_CUTS_NO_MAIN
#include "AstraCuts.cpp"
#undef ASTRA_CUTS_NO_MAIN
using namespace cuts;
using namespace routing;
long long objective(const Match&M,const Seq&path){
 int prev=n;L x=0;
 for(int j:path){x+=M.w[prev][j];prev=j;}
 return x+M.w[prev][n];
}
int countUsed(const Cut&x,const Seq&path){
 vector<int>mate(n+1);int prev=n;for(int j:path){mate[prev]=j;prev=j;}mate[prev]=n;
 int t=0;
 if(x.type==Cut::CYCLE){
   BS S;for(int i:x.rows)S[i]=1;
   for(int i:x.rows)t+=S[mate[i]];
 }else for(int k=0;k<(int)x.rows.size();k++)t+=mate[x.rows[k]]==x.targets[k];
 return t;
}
int main(int argc,char**argv){
 int N=argc>1?atoi(argv[1]):160;
 mt19937 gen(56192261);
 long long np=0,nfeas=0,cycleCuts=0,pathCuts=0,checks=0,nrepair=0;
 for(int e=0;e<N;e++){
   n=2+gen()%7;Q=n*10000;capB=1000000000000000LL;fixedBill=10;
   Seq w(n);iota(w.begin(),w.end(),0);shuffle(w.begin(),w.end(),gen);
   for(int i=0;i<n;i++){preds[i].reset();succs[i].reset();job[i]={L(gen()%20),L(1+gen()%20)};for(int j=0;j<n;j++)arc[i][j]={int(gen()%100001),int(gen()%1001)};}
   for(int t=0;t<n;t++){int i=w[t];Lo[i]=max(0,t-int(gen()%n));Hi[i]=min(n-1,t+int(gen()%n));for(int u=0;u<t;u++)if(gen()%4==0)preds[i].set(w[u]);}
   for(int t=0;t<n;t++){int i=w[t];for(int u=0;u<t;u++)if(preds[i][w[u]])preds[i]|=preds[w[u]];}
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(preds[j][i])succs[i][j]=1;
   for(int i=0;i<n;i++){graph.prec[i]=preds[i];graph.succ[i]=succs[i];}
   Seq p(n);iota(p.begin(),p.end(),0);vector<Seq> feas;
   do{np++;if(eval(p).bill<INF){feas.push_back(p);nfeas++;}}while(next_permutation(p.begin(),p.end()));
   Match A(n+1);
   for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(i!=j)A.w[i][j]=gen()%10000000;
   A.solve();Match orig=A;L co=0;
   for(int t=0;t<24;t++){
      auto z=inspect(A);auto vv=paths(z,n);auto nc=makeCuts(A,z,vv,true);
      if(nc.empty())break;
      for(auto&x:nc){
        cycleCuts+=x.type==Cut::CYCLE;pathCuts+=x.type==Cut::PATH;
        for(const auto&s:feas){checks++;if(countUsed(x,s)>x.rhs)throw runtime_error("invalid structural inequality");}
        apply(A,x,co);
      }
      repair(A);nrepair++;
      auto B=A;B.solve();
      if(A.score!=B.score)throw runtime_error("incremental repair differs");
      for(int i=0;i<=n;i++)for(int j=0;j<=n;j++)if(A.w[i][j]!=-inf&&-A.w[i][j]<A.u[i]+A.v[j])throw runtime_error("repair dual infeasible");
      for(const auto&s:feas){
         L origVal=objective(orig,s),val=objective(A,s);
         if(val+co<origVal||A.score+co<origVal)throw runtime_error("invalid Lagrangian relaxation");
      }
   }
 }
 cout<<"cases="<<N<<" original_permutations="<<np<<" legal="<<nfeas<<" cycle_cuts="<<cycleCuts<<" path_cuts="<<pathCuts<<" inequality_checks="<<checks<<" repairs_vs_fresh="<<nrepair<<" errors=0\n";
}
