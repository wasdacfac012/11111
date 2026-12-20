from pathlib import Path
import sys
from build import patch
def apply(src):
 a=src.index('// Standalone full-window branch.')
 b=src.index('vector<int> invoke',a)
 s=src[a:b]
 u=s.index('    bool fb(bool finish,double pressure)')
 v=s.index('    alignas(64) double overlap',u)
 basic=s[u:v].replace('bool fb(','bool initialField(')
 s=patch(s).replace('        chooseWords();','').replace('if(!fb(false,q))','if(!initialField(false,q))').replace('if(!fb(true,q))','chooseWords();\n        if(!fb(true,q))')
 x=s.index('    struct Way{')
 return src[:a]+s[:x]+basic+s[x:]+src[b:]
if __name__=='__main__':
 src=apply(Path('../v16b/Astra_V16b.cpp').read_text())
 if 'full' not in sys.argv:
    src=src[src.index('// Standalone full-window branch.'):];src=src[:src.index('vector<int> invoke')]
    src=src.replace('trial<40','trial<1')
    h=Path('../open/build.py').read_text().split("main='''")[1].split("'''")[0].encode().decode('unicode_escape')
    src='#include <bits/stdc++.h>\n'+src+h
 Path(sys.argv[1]).write_text(src)
