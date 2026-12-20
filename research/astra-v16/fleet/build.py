from pathlib import Path
s=Path('../v16c/Astra_V16c.cpp').read_text()
s=s[s.index('// Standalone full-window branch.'):]
s=s[:s.index('vector<int> invoke')]
h=Path('../open/build.py').read_text().split("main='''")[1].split("'''")[0].encode().decode('unicode_escape')
s=s.replace('trial<40','trial<1')
s=s.replace('    bool run(int width',Path('fleet.inc').read_text()+'    bool run(int width')
s=s.replace('bool ok=m->run(width,k,deadline-.020);','bool ok=m->fleet(24,deadline-.020);')
assert s.count('m->fleet(')==1
Path('Fleet.cpp').write_text('#include <bits/stdc++.h>\nusing namespace std;\n'+Path('alloc.hpp').read_text()+s+h)
