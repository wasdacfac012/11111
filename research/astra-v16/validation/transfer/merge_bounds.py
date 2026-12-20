from pathlib import Path
from decimal import Decimal as D
import csv
p=Path(__file__).parent
def rows(f):return list(csv.DictReader(f.open()))
out=[]
for key in ['first','next']:
 r=rows(p/key/'gaps.csv')
 a={v['case']:v for v in rows(p/key/'price.csv')}
 for x in r:
  y=a[x['case']]
  bound=min(D(x['upper']),D(y['pricebound']))
  assert bound>=max(D(x[j])for j in ['candidate1','candidate2','baseline1','baseline2'])-D('0.000000000051')
  out.append(dict(**x,price=y['multiplier'],extra=y['pricebound'],best_bound=bound,best_gap=bound-D(x['candidate'])))
assert len(out)==75
with (p/'combined.csv').open('w')as f:
 w=csv.DictWriter(f,out[0]);w.writeheader();w.writerows(out)
for group in ['U1','U2','U3','U']:
 r=[x for x in out if x['case'].startswith(group)]
 print(group,*(sum(D(x[j])for x in r)*25/len(r) for j in ['baseline','candidate','delta','upper','best_bound','best_gap']))
