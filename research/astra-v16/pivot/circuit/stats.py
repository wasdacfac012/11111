import csv,statistics as st
from decimal import Decimal as D
a=list(csv.DictReader(open('cases.csv')));b=list(csv.DictReader(open('pairs.csv')))
assert len(a)==23 and sum(int(r['pairs']) for r in a)==len(b)
for g in ['chain','flat','open','all']:
 c=[r for r in a if g=='all' or g==r['group']]
 p=[r for r in b if r['case'] in [t['case'] for t in c]]
 print(g,len(c),'pairs',len(p),'nonzero hybrids',sum(int(r['budget'])>0 for r in p),'improved pairs',sum(int(r['beat_pair'])>0 for r in p),'median_changed',st.median(int(r['changed_arcs']) for r in p),'median_cycles',st.median(int(r['nontrivial_cycles']) for r in p),'median_largest_share',st.median(int(r['largest_cycle'])/int(r['changed_arcs']) for r in p))
 for name in ['hybrids','one_cycle','precedence','position','budget','beat_pair','beat_pool','tangent_positive','delta','score_bound']:
  print(name,sum(D(r[name]) for r in c),end=' ')
 print()
for r in a:
 if D(r['delta']) or D(r['score_bound']):print(r)
