from pathlib import Path
s='#include "cutrank.hpp"\n'+Path('free0.cpp').read_text()
s=s.replace('struct Wave: Model {','struct Wave: Model {\n'+Path('cut.inc').read_text())
s=s.replace('        prepareFlow();\n        for(int i=0;i<=n;i++){','        prepareFlow();\n        orderCut(stop);\n        for(int i=0;i<=n;i++){')
s=s.replace('trial<40','trial<1')
assert s.count('orderCut(stop)')==1
Path('cut.cpp').write_text(s)
