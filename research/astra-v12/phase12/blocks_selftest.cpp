// Exhaustive independent validation of the block closure/aggregation and bounds.
#define ASTRA_BLOCKS_NO_MAIN
#include "AstraBlocks.cpp"
using namespace blocks;
using namespace routing;
bool contains(const Seq& p,int i,int j){
 for(int t=1;t<n;t++)if(p[t-1]==i&&p[t]==j)return true;
 return false;
}
int main(int argc,char**argv){
 int N=argc>1?atoi(argv[1]):160;
 mt19937 gen(160741395);
 long long nroutes=0,merges=0,refusals=0,check=0,verified=0;
 for(int e=0;e<N;e++){
  n=2+gen()%7;Q=n*10000;capB=1000000000000000LL;fixedBill=100;Seq w(n);iota(w.begin(),w.end(),0);shuffle(w.begin(),w.end(),gen);
  for(int i=0;i<n;i++){preds[i].reset();succs[i].reset();job[i]={L(gen()%20),L(1+gen()%20)};for(int j=0;j<n;j++)arc[i][j]={int(gen()%100001),int(gen()%1001)};}
  for(int t=0;t<n;t++){int i=w[t];Lo[i]=max(0,t-int(gen()%n));Hi[i]=min(n-1,t+int(gen()%n));for(int u=0;u<t;u++)if(gen()%4==0)preds[i].set(w[u]);}
  for(int t=0;t<n;t++){int i=w[t];for(int u=0;u<t;u++)if(preds[i][w[u]])preds[i]|=preds[w[u]];}
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(preds[j][i])succs[i][j]=1;
  Seq p(n);iota(p.begin(),p.end(),0);vector<Seq> feasible;
  do{if(eval(p).bill<INF)feasible.push_back(p);nroutes++;}while(next_permutation(p.begin(),p.end()));
  Pack P(false);
  for(int t=0;t<25;t++){
   int i=gen()%n,j=gen()%n;
   if(t%3==0){int k=gen()%(n-1);i=w[k];j=w[k+1];}
   int a=P.belong[i],b=P.belong[j];
   if(a==b||P.b[a].p.back()!=i||P.b[b].p.front()!=j)continue;
   bool can=false;for(auto &s:feasible)if(contains(s,i,j)){can=true;break;}
   bool ok=P.mergeArc(i,j,n);
   if(!ok){refusals++;if(can)throw runtime_error("rejected a feasible contiguous merge");continue;}
   merges++;feasible.erase(remove_if(feasible.begin(),feasible.end(),[&](const Seq&s){return !contains(s,i,j);}),feasible.end());
   Pack T=P;if(!T.propagate()){if(!feasible.empty())throw runtime_error("invalid propagation contradiction");break;}
   Compact C(T);Seq ord(C.m);iota(ord.begin(),ord.end(),0);long long blockLegal=0;
   do{
     int tm=0,prior=n;BS visited;L bill=fixedBill,tokens=0;Link val;Seq s;bool legal=true;
     for(int k:ord){const auto&A=C.a[k];if(tm<A.l||tm>A.h||(A.pre&~visited).any()){legal=false;break;}
      visited[C.orig[k]]=1;bill+=A.bill+tokens*A.price;tokens+=A.o;val=val+Link{A.g,A.r}+arc[prior][A.p.front()];
      prior=A.p.back();s.insert(s.end(),A.p.begin(),A.p.end());tm+=A.len();
     }
     ++check;
     if(legal){++blockLegal;auto x=eval(s);if(x.bill!=bill||x.arcs.gain!=val.gain||x.arcs.risk!=val.risk||C.base>bill)throw runtime_error("bad contracted value or bound");verified++;}
   }while(next_permutation(ord.begin(),ord.end()));
   if(blockLegal!=(long long)feasible.size())throw runtime_error("block domain changed");
  }
 }
 cout<<"cases="<<N<<" original_permutations="<<nroutes<<" accepted_merges="<<merges<<" safe_refusals="<<refusals<<" block_permutations="<<check<<" verified_legal="<<verified<<" errors=0\n";
}
