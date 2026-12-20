#define ASTRA_CONFLICT_NO_MAIN
#include "AstraConflict.cpp"
using namespace conflict;
using namespace routing;
bool containsAll(const Seq&x,const vector<Lock>&v,const Seq&s){
 vector<int> next(n,-1);for(int i=0;i+1<n;i++)next[s[i]]=s[i+1];
 for(int k:x)if(next[v[k].i]!=v[k].j)return false;
 return true;
}
int main(int argc,char**argv){
 int N=argc>1?atoi(argv[1]):240;
 mt19937 gen(56062671);
 long long np=0,nf=0,pc=0,path=0,dag=0,hall=0,proofChecks=0;
 for(int e=0;e<N;e++){
   n=3+gen()%6;Q=n*10000;capB=1000000000000000LL;fixedBill=10;
   Seq w(n);iota(w.begin(),w.end(),0);shuffle(w.begin(),w.end(),gen);
   for(int i=0;i<n;i++){preds[i].reset();succs[i].reset();job[i]={L(gen()%20),L(1+gen()%20)};for(int j=0;j<n;j++)arc[i][j]={int(gen()%100001),int(gen()%1001)};}
   for(int t=0;t<n;t++){int i=w[t];Lo[i]=max(0,t-int(gen()%n));Hi[i]=min(n-1,t+int(gen()%n));for(int u=0;u<t;u++)if(gen()%5==0)preds[i].set(w[u]);}
   for(int t=0;t<n;t++){int i=w[t];for(int u=0;u<t;u++)if(preds[i][w[u]])preds[i]|=preds[w[u]];}
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(preds[j][i])succs[i][j]=1;
   for(int i=0;i<n;i++){graph.prec[i]=preds[i];graph.succ[i]=succs[i];}
   Seq p(n);iota(p.begin(),p.end(),0);vector<Seq> feas;
   do{np++;if(eval(p).bill<INF){feas.push_back(p);nf++;}}while(next_permutation(p.begin(),p.end()));
   for(int t=0;t<25;t++){
      shuffle(p.begin(),p.end(),gen);
      vector<Lock>v;for(int i=1;i<n;i++)if(gen()%4) v.push_back({p[i-1],p[i],double(gen()%100+1)});
      auto bad=pairCuts(v);
      for(auto&b:bad){pc++;for(auto&s:feas){proofChecks++;if(containsAll({b.a,b.b},v,s))throw runtime_error("invalid pair cut");}}
      vector<char>on(v.size(),1);
      for(int step=0;step<int(v.size());step++){
          Partition a(v,on);auto b=a.badPath();
          if(!b.empty())path++;
          else {b=a.badDag();if(!b.empty())dag++;else {b=a.badHall();if(!b.empty())hall++;}}
          if(b.empty())break;
          for(auto&s:feas){proofChecks++;if(containsAll(b,v,s))throw runtime_error("invalid extracted proof");}
          on[b[gen()%b.size()]]=0;
      }
   }
 }
 cout<<"cases="<<N<<" original_permutations="<<np<<" legal="<<nf<<" pair_cuts="<<pc<<" path_proofs="<<path<<" dag_proofs="<<dag<<" hall_proofs="<<hall<<" proof_checks="<<proofChecks<<" errors=0\n";
}
