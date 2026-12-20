from pathlib import Path
s=Path('chain15.cpp').read_text()
p=Path('cutrank.hpp').read_text().split('struct Model{')[0].replace('#pragma once','')+'}\n'
s=p+s.replace(Path('coincide.inc').read_text(),Path('exclusive.inc').read_text())
s=s.replace('if(t<opt.iters)separate();','if(t+1==opt.iters)separate(until);\n         memset(countMass,0,sizeof(countMass));')
s=s.replace('coincide rows="<<added','exclusive scans="<<scanned<<" rows="<<added<<" terms="<<terms')
Path('chain16.cpp').write_text(s)
