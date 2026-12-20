import csv,sys
from pathlib import Path
from decimal import Decimal as D
record={}
for f in sys.argv[1:] or ['switch','pair','interval','path']:
 d=list(csv.DictReader(open(f+'_frozen.csv')))
 assert len(d)==23
 for r in d:
   if r['case'] in record:assert record[r['case']]==r['bestparent']
   else:record[r['case']]=r['bestparent']
 for group in ['open','flat','chain','']:
  a=[p for p in d if not group or p['type']==group]
  keys=['runs','variables','mixed','valid','valid_mixed','bad_cycle','wins','delta','cpu'] if 'runs' in d[0] and 'variables' in d[0] else (['components','subsets','mixed','valid','valid_mixed','bad_cycle','wins','delta','cpu'] if 'components' in d[0] else ['runs','nodes','leaves','wins','cutoffs','delta','cpu'])
  print(f,group or 'all',len(a),*[k+'='+str(sum(D(x[k])for x in a)) for k in keys])
 for x in d:
  if float(x['delta']):print(x)
