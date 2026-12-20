from pathlib import Path
from decimal import Decimal as D
import csv,json
base=Path(__file__).resolve().parent
def load(path):
 return {r['case']:r for r in csv.DictReader(path.open())}
s=load(base/'S03/cases.csv')
hist=load(base/'adaptive_bounds.csv')
tight=load(base.parent/'refs/gsd/projection/ledger.csv')
clock=(base.parent/'dual/proof.log').read_text().splitlines()[-1].split()
assert clock[0]=='GLOBAL_OPTIMUM'
rev11=(base.parent/'dual/free/rev11.log').read_text().splitlines()[-1].split()
assert rev11[0]=='out'
with (base/'audit.csv').open('w')as f:
 w=csv.writer(f)
 w.writerow(['case','kind','V15a','V16a','delta','archived_ub','min_ub','distance','source'])
 cap=gap=need=D(0)
 for c,v in s.items():
  up=D(hist[c]['upper']);src='V15 historical'
  if c in tight:
   assert hist[c]['input_sha']==tight[c]['input_sha']
   up=min(up,D(tight[c]['projected_bound']));src='28-edge window + displacement'
  if c=='S03-24':
   up=min(up,D(clock[2]));src='reverse clock unique optimum'
  if c=='S03-11':
   up=min(up,D(rev11[2]));src='reverse clock upper'
  assert D(v['candidate'])-up<D('5.01e-11')
  cap+=up;gap+=up-D(v['candidate'])
  if hist[c]['kind']=='lattice':need+=up-D(v['candidate'])
  w.writerow([c,hist[c]['kind'],v['baseline'],v['candidate'],v['delta'],v['upper'],up,up-D(v['candidate']),src])
print('S03 merged upper',cap,'gap',gap,'minimum gain on chains to reach 915',915-cap+need)
for group in set(r['kind']for r in hist.values()):
 print(group,sum(D(s[c]['delta'])for c in s if hist[c]['kind']==group))
