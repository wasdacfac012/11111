from pathlib import Path
s=Path('chain0.cpp').read_text()
s=s.replace('static void search(const Options& o,double end){',Path('replay.inc').read_text()+'''
static void search(const Options& o,double end){
   auto replay=make_unique<AllReplay>();''')
s=s.replace('      sum+=stage->amount;', '''      replay->recover(d,*stage,end-.02);
      sum+=stage->amount;''')
i=s.index('static void configure(')
a=s.rfind('\n}',0,i)
s=s[:a]+'''
   if(valid()&&sec()+.03<end){
      graph.reset();double old=points(bestSol),ts=sec();
      bool ok=replay->solve(c,max(1,Q+bestSol.arcs.gain),end-.005);
      if(o.diag)cerr<<"full="<<ok<<" cuts="<<replay->captured<<" states="<<replay->states<<" edges="<<replay->arcs<<" relax="<<replay->cross<<" time="<<sec()-ts<<" delta="<<points(bestSol)-old<<"\\n";
   }'''+s[a:]
Path('chain7.cpp').write_text(s)
