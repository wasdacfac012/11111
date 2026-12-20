#include "budget_conflict.hpp"
#include <bits/stdc++.h>
using namespace std;
using namespace budget_conflict;
long long bill(const vector<Job>&j,const Seq&s,L f){
 L v=f,o=0;for(int i:s){v+=o*j[i].p;o+=j[i].o;}return v;
}
int main(int argc,char**argv){
 int N=argc>1?atoi(argv[1]):450;mt19937 gen(94822131);
 long long masks=0,perms=0,proofs=0,checks=0,edgesProof=0,direct=0;
 for(int id=0;id<N;id++){
   int n=2+gen()%7;vector<Job>j(n);
   for(auto&x:j)x={L(gen()%40),L(1+gen()%40)};
   L fixed=gen()%100+1;
   Seq w(n);iota(w.begin(),w.end(),0);
   // Physically construct a feasible witness and choose tight slack.
   auto smith=w;
   sort(smith.begin(),smith.end(),[&](int a,int b){return j[a].o*j[b].p<j[b].o*j[a].p;});
   L base=bill(j,smith,fixed),cap=base+gen()%max<L>(1,base/7);
   shuffle(w.begin(),w.end(),gen);
   vector<Seq>parts;for(int i:w){if(parts.empty()||gen()%3==0)parts.push_back({i});else parts.back().push_back(i);}
   Model M(j,parts,fixed);int m=parts.size();
   if(M.base!=base)throw runtime_error("bad pure Smith");
   for(int mask=0;mask<(1<<m);mask++){
      vector<char>on(m);vector<Seq>co;vector<pair<L,L>>agg;L z=fixed;
      for(int a=0;a<m;a++){
         on[a]=mask>>a&1;if(on[a])co.push_back(parts[a]);else for(int i:parts[a])co.push_back({i});
      }
      for(auto&s:co){L o=0,p=0;z+=bill(j,s,0);for(int i:s)o+=j[i].o,p+=j[i].p;agg.push_back({o,p});}
      for(int a=0;a<int(agg.size());a++)for(int b=0;b<a;b++)z+=min(agg[a].first*agg[b].second,agg[b].first*agg[a].second);
      masks++;
      if(M.lower(on)!=z)throw runtime_error("marginal expression mismatch");
      for(int a=0;a<m;a++)if(on[a]){on[a]=0;if(M.lower(on)>z)throw runtime_error("bad monotonicity");on[a]=1;}
   }
   auto proof=M.extract(cap);
   if(!proof.proved)continue;proofs++;
   if(proof.originalInfeasible)throw runtime_error("base feasible by design");
   vector<int>next(n,-1);int e=0;
   for(int a:proof.forcedBlocks)for(int t=1;t<int(parts[a].size());t++){next[parts[a][t-1]]=parts[a][t];e++;}
   edgesProof+=e;direct+=e==1;
   Seq p(n);iota(p.begin(),p.end(),0);
   do{
      perms++;if(bill(j,p,fixed)>cap)continue;
      checks++;
      vector<int>succ(n,-1);for(int t=1;t<n;t++)succ[p[t-1]]=p[t];
      bool all=true;for(int i=0;i<n;i++)if(next[i]>=0&&next[i]!=succ[i])all=false;
      if(all)throw runtime_error("budget-conflict cut invalid");
   }while(next_permutation(p.begin(),p.end()));
 }
 cout<<"cases="<<N<<" subset_models="<<masks<<" budget_proofs="<<proofs<<" support_edges="<<edgesProof<<" single_arc_proofs="<<direct<<" original_permutations="<<perms<<" valid_budget_checks="<<checks<<" errors=0\n";
}
