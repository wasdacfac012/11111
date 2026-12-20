"""Post-scoring audit. It never changes scores or feeds back to the solvers."""
import csv,sys,json
from decimal import Decimal as D
from pathlib import Path
root=Path(sys.argv[1])
raw=list(csv.DictReader((root/'runs.csv').open()))
cases=list(csv.DictReader((root/'gaps.csv').open()))
assert len(raw)==68 and len(cases)==17
rows=[]
for i,case in enumerate(cases):
    row=dict(case=case['case'],baseline=case['baseline'],candidate=case['candidate'],delta=case['delta'])
    for rnd in (1,2):
        logs={}
        for v in ('baseline','candidate'):
            text=(root/'runs'/f'{i:03}-{rnd}-{v}.err').read_text().splitlines()
            logs[v]=text
        def token(prefix,logs,at):
            return next((t.split()[at]for t in logs if t.startswith(prefix)),None)
        c=logs['candidate'];b=logs['baseline']
        row[f'entry{rnd}']=int(any(t.startswith('edf ')for t in c))
        row[f'baseline_limited{rnd}']=int(any(t.startswith('limited ')for t in b))
        row[f'baseline_lattice{rnd}']=int(any(t.startswith('Pool ')for t in b))
        row[f'branch{rnd}']=token('fused branch=',c,-1)
        row[f'candidate_price{rnd}']=token('rate ',c,1)
        row[f'candidate_edf{rnd}']=token('edf ',c,1)
        row[f'candidate_min{rnd}']=token('phase 0 cheapest ',c,3)
    rows.append(row)
with (root/'activation.csv').open('w')as f:
    wr=csv.DictWriter(f,rows[0].keys());wr.writeheader();wr.writerows(rows)
for category in ['grid','regular','active','inactive']:
    if category in ('grid','regular'):
        q=[r for r in rows if r['case'].startswith(category+'/')]
    else:
        q=[r for r in rows if (r['entry1']==r['entry2']==1)==(category=='active')]
    print(category,'n',len(q),'wins',sum(D(t['delta'])>0 for t in q),'losses',sum(D(t['delta'])<0 for t in q),'active',sum(t['entry1'] for t in q),'delta',sum(D(t['delta'])for t in q))
for a in range(1,5):
    d=sum(D(r['delta'])for r in rows if r['case'].startswith(f'grid/cell{a}'))
    print('ppm',[70,250,900,3000][a-1],d)
for b in range(1,4):
    d=sum(D(r['delta'])for r in rows if r['case'].startswith('grid/')and r['case'].endswith(str(b)))
    print('edges per task',[.7,3,9][b-1],d)
for r in raw:
    if r['status']!='OK':
        assert D(r['points'])==0
        print('failure',r['case'],r['version'],r['round'],r['status'],r['wall'])
