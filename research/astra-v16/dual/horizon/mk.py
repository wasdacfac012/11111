from pathlib import Path
s=Path('../../open/chain0.cpp').read_text()
s=s.replace('   struct Choice{',Path('oracle.inc').read_text()+'   struct Choice{')
s=s.replace('      int cap=o.width?', '      horizon.init(d,f);\n      int cap=o.width?')
s=s.replace('float v=o.strength==2?two(d,f,parent,x,k,o):\n                          o.strength?forecast<true>(d,f,parent,x,o.tether):forecast<false>(d,f,parent,x,0);','float v=horizon.value(d,f,parent,x,k,o);')
s=s.replace('float v=o.strength==2?two(d,f,parent,x,k,o):forecast<false>(d,f,parent,x,0);','float v=horizon.value(d,f,parent,x,k,o);')
Path('full.cpp').write_text(s)
