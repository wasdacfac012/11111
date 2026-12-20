"""Assemble the fixed V16a prototype from the user archive."""
from pathlib import Path
from build_chain import apply
import sys,hashlib
p=Path(__file__).parent
base=Path(sys.argv[1]).read_text()
s=apply(base)
mark='namespace warm_single {'
assert s.count(mark)==1
s=s.replace(mark,(p/'gap.hpp').read_text()+'\n'+(p/'relay.hpp').read_text()+'\n'+mark)
mark=' // Only original feasible complete route may leave the program.'
assert s.count(mark)==1
s=s.replace(mark,''' if(!proof && champion.lo>=0 && routing::sec()+.02<limit-.008){
   try{
     if(routing::freeRun&&!routing::flat)
       take(make_unique<gap16::Gap>()->improve(champion.p,limit-.008,seed));
     else if(routing::flat && routing::n>18)
       take(make_unique<relay16::Relay>()->run(champion.p,limit-.008,seed));
   }catch(const bad_alloc&){}
 }
'''+mark)
Path(sys.argv[2]).write_text(s)
