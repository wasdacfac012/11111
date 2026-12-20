from pathlib import Path
from decimal import Decimal as D
from collections import defaultdict
import csv,sys
rows=defaultdict(list)
for a in csv.DictReader(open('effects.csv')):
    key=a['phase'],a['method'],a['round'],a['source']
    rows[key].append(a)
w=csv.writer(sys.stdout);w.writerow('phase method round cases wins ties losses bad_base bad_new baseline candidate delta source'.split())
for (phase,method,num,src),v in rows.items():
    a=sum(D(x['baseline'])for x in v);b=sum(D(x['candidate'])for x in v)
    d=[D(x['delta']) for x in v];assert sum(d)==b-a
    w.writerow([phase,method,num,len(v),sum(x>0 for x in d),sum(x==0 for x in d),sum(x<0 for x in d),sum(x['status0']!='OK'for x in v),sum(x['status']!='OK'for x in v),a,b,b-a,src])
