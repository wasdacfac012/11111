from pathlib import Path
s=Path('../v16c/Astra_V16c.cpp').read_text()
s=s[s.index('// Standalone full-window branch.'):]
s=s[:s.index('vector<int> invoke')]
h=Path('../open/build.py').read_text().split("main='''")[1].split("'''")[0].encode().decode('unicode_escape')
s=s.replace('trial<40','trial<1').replace('    bool solveField(',Path('update.inc').read_text()+'    bool solveField(')
s=s.replace('if(!fb(true,q))return false;', 'if(!fb(true,q))return false; renewal(q);')
assert s.count('renewal(q);')==1
Path('Renew.cpp').write_text('#include <bits/stdc++.h>\nusing namespace std;\n'+Path('core.hpp').read_text()+s+h)
