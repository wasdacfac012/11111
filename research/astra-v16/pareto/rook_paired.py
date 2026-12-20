"""Aggregate both orders of developmental trials. Require same input hash and seed."""
from pathlib import Path
import csv,sys,json
from decimal import Decimal as D
R=[]
for file in ('rook_full.jsonl','rook_rev.jsonl'):
    rows={}
    for line in Path(file).read_text().splitlines():
       r=json.loads(line,parse_float=D);rows.setdefault(r['case'],{})[r['solver']]=r
    R.append(rows)
assert R[0].keys()==R[1].keys()
w=csv.writer(sys.stdout)
w.writerow(['case','sha256','base1','rook1','base2','rook2','mean_base','mean_rook','difference','worst_wall','failures'])
sums=[[D(0)]*7 for _ in range(3)]
for case in R[0]:
    runs=[d[case][p] for d in R for p in ('base','rook')]
    assert len({(r['sha256'],r['seed']) for r in runs})==1
    a,b,x,y=[r['score'] for r in runs]
    fields=[a,b,x,y,(a+x)/2,(b+y)/2,(b+y-a-x)/2]
    w.writerow([case,runs[0]['sha256'],*fields,max(r['wall'] for r in runs),sum(r['status']!='OK' for r in runs)])
    for k in (int(case.startswith('G')),2):sums[k]=[s+z for s,z in zip(sums[k],fields)]
for i,title in enumerate(('I7','G5','total')):w.writerow([title,'',*sums[i]])
