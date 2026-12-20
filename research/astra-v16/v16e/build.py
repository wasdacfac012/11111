"""Build a separate development fork from the locked OrderTrial source."""
from pathlib import Path
import hashlib,sys
d=Path(__file__).resolve().parent
source=d/'../ordertrial/OrderTrial.cpp'
assert hashlib.sha256(source.read_bytes()).hexdigest()=='20798e32d77af8b02486e4344777aa7a62f7549ea18d3fe5abb36aa2f3c7f10b'
s=source.read_text()
def edit(a,b):
    global s
    assert s.count(a)==1, a
    s=s.replace(a,b)
edit('namespace fused_part4 {','namespace fused_part4 {\ninline bool limited=false;')
edit('fprintf(stderr,"limited sent%zu','::fused_part4::limited=true;\n            fprintf(stderr,"limited sent%zu')
edit('    I64 smithLower=0,chosen=0;','    I64 smithLower=0,chosen=0;\n    I64 unconstrainedCost=-1;')
edit('    void bundle(){',(d/'first.inc').read_text()+'    void bundle(bool exact=false){')
edit('I64 a=s.bill,b=pricePath(1);','I64 a=s.bill,b=exact?exactFirst():pricePath(1);\n        unconstrainedCost=b;')
edit('namespace dag {', '''namespace dag {
// The best feasible proposal across both order projections is retained.
// A positive shadow price is inferred only from an actual budget violation
// by the unpenalized optimum, never from a floating-point price threshold.
bool measured=false, pressure=false, fallback=false;
''')
edit('            m->bundle();','''            m->bundle(true);
            if(m->unconstrainedCost>=0){
                measured=true;
                pressure|=m->unconstrainedCost>capB;
                cerr<<"budget_test projection="<<(phase==1?"relative":"absolute")
                    <<" free="<<m->unconstrainedCost<<" cap="<<capB
                    <<" violation="<<(m->unconstrainedCost>capB)<<'\\n';
            }''')
edit('''        if(!m->answer.empty())p=m->answer;
    }
    if(eval(p).bill>capB)return {};''','''        if(!m->answer.empty())p=m->answer;
        // Phase 2 revisits the absolute scale with a new anchor.  Do not spend
        // another graph or chart on a pair of budget-inactive projections.
        if(phase==1&&!pressure&&eval(p).bill<=capB)break;
    }
    if(eval(p).bill>capB)return {};
    if(!pressure){
        fallback=true;
        cerr<<"dag_fallback measured="<<measured<<" time="<<sec()<<'\\n';
        return p;
    }''')
edit('if(active&&!s.empty()&&take(s))mode="weighted";','''if(active&&!s.empty()){
        bool better=take(s);
        if(better&&!dag::fallback)mode="weighted";
     }''')
edit('  if(rest>.12)mature(rest,seed);','''  if(rest>.12)mature(rest,seed);
  if(dag::fallback){
    mode="dual-mature";
    if(fused_part4::limited&&champion.lo>=0&&routing::sec()+.03<limit-.07){
      // Only recycle time the original mature solver has returned unused.
      try{
        auto chart=make_unique<restore::Chart>(seed);
        chart->run(champion.p,limit-.07,5);
        take(chart->p);
        mode="dual-recovery";
      }catch(const bad_alloc&){}
    }
  }''')
Path(sys.argv[1]).write_text(s)
