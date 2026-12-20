"""Generate independent single-file integrated candidate from fixed sources."""
from pathlib import Path
P=Path(__file__).resolve().parent
s=(P/'warm_single.cpp').read_text()
p=(P/'price_main.inc').read_text().split('int runPrice(')[0].replace('(76ULL<<20)','(32ULL<<20)')
assert s.count('namespace warm_single {')==1
hook="""
namespace astra_chain {
"""+p+"""
bool price_stage(double end){
 stopAt=end;
 L lo=1,hi=Q+100000LL*(n-1),h=max(1,Q+bestSol.arcs.gain);
 while(lo<=hi&&sec()<stopAt){
   L x=price(h);if(x<0)break;
   if(bank[0].u[0]<=bank[0].cutoff||x==h)break;
   if(x>h)lo=h+1;else hi=h-1;
   h=(lo+hi)/2;
 }
 bool complete=!bank.empty()&&sec()<stopAt&&visit(0,k,0,0,0);
 cerr<<"Tangent passes="<<passes<<" calls="<<calls<<" leaves="<<leaf<<" complete="<<complete<<"\\n";
 vector<Plane>().swap(bank);path.clear();
 return complete&&have&&otherHi<=bestLo;
}
}
"""
s=s.replace('namespace warm_single {',hook+'namespace warm_single {')
s=s.replace('  resourceGraph.train(min(goal-', '''  if(!warmOnly)proof=price_stage(sec()+max(0.,(goal-sec())*.72));
  stopAt=goal;
  if(!proof){
  resourceGraph.train(min(goal-''')
s=s.replace('  proof=!interrupted&&have&&otherHi<=bestLo;', '''  proof=!interrupted&&have&&otherHi<=bestLo;
  }''')
assert s.count('price_stage(')==2
(P/'AstraTide.cpp').write_text('// Astra V14b single-thread, no files or external witness needed.\n'+s)
