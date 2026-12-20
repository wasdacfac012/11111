// Diagnostic only: independent budget conflict evidence from root AP locks.
#define ASTRA_CONFLICT_NO_MAIN
#include "AstraConflict.cpp"
#include "budget_conflict.hpp"
using namespace conflict;
using namespace routing;
int main(int argc,char**argv){
 try{
  AstraTextReader in;if(!in.load()||!in.finish()||n<2)return 2;
  stopAt=2.0;
  int alpha=0;for(int i=0;i<n;i++)if(!job[i].tok)alpha=1;
  c.build(alpha,0,M,max(1,Q+85000*(n-1)),n>=350?18:32);graph.build();
  Check k;k.verify({},0,false);
  auto v=locks(k);auto pairs=pairCuts(v);
  int m=v.size();vector<char>on(m,1);vector<double>jitter(m,1);removeSubcycles(v,on,jitter);
  vector<budget_conflict::Job>jj(n);for(int i=0;i<n;i++)jj[i]={job[i].tok,job[i].fee};
  auto report=[&](const char* phase){
     Partition p(v,on);vector<Seq>parts;for(auto&x:p.a)parts.push_back(x.task);
     budget_conflict::Model B(jj,parts,fixedBill);vector<char>all(parts.size(),1);
     auto ans=B.extract(capB);int support=0;for(int x:ans.forcedBlocks)support+=parts[x].size()-1;
     cerr<<phase<<" n="<<n<<" smith="<<B.base<<" cap="<<capB<<" locked_bound="<<B.lower(all)<<" evidence="<<ans.proved
       <<" evidence_bound="<<ans.lowerBound<<" support_blocks="<<ans.forcedBlocks.size()<<" support_arcs="<<support<<" locks="<<count(on.begin(),on.end(),1)<<'\n';
  };
  report("root");
  for(auto&p:pairs)if(on[p.a]&&on[p.b])on[weak({p.a,p.b},v,jitter)]=0;
  for(int it=0;it<m;it++){
    Partition p(v,on);Seq co=p.badPath();if(co.empty())co=p.badDag();if(co.empty())co=p.badHall();
    if(co.empty())break;on[weak(co,v,jitter)]=0;
  }
  report("structural");
  return 0;
 }catch(exception&e){cerr<<e.what()<<'\n';return 2;}
}
