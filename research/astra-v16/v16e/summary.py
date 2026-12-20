"""Post-run development diagnostics only. Compare with existing valid broad bounds."""
from pathlib import Path
from decimal import Decimal as D
import csv,sys,re,json
d=Path(__file__).resolve().parent
root=Path(sys.argv[1])
def load(p):
    with p.open()as f:return list(csv.DictReader(f))
def write(p,rows,keys=None):
    with p.open('w')as f:
        wr=csv.DictWriter(f,keys or list(rows[0]));wr.writeheader();wr.writerows(rows)
anchors=[d/'../ordertrial/results',d/'../validation/transfer/first']
interval=dict()
for path in anchors:
    names=json.loads((path/'meta.json').read_text())['names']
    for r in load(path/'gaps.csv'):
        k=r['case'];interval[k]=(D(r['upper']),names[k],str(path.relative_to(d)))
rows=load(root/'cases.csv');runs=load(root/'runs.csv')
assert len(rows)==19 and len(runs)==76
meta=json.loads((root/'meta.json').read_text())
assert meta['seeds']==[15076213,21845899] and meta['limit']==4.3 and meta['memory']==262144
failed=[]
for r in runs:
    if r['status']!='OK':
        assert D(r['points'])==0
        failed.append(r)
write(root/'failures.csv',failed,list(runs[0]))
activation=[]
for i,r in enumerate(rows):
    k=r['case'];upper,sha,source=interval[k];assert sha==meta['names'][k]
    assert max(D(r[x]) for x in ['candidate1','candidate2','baseline1','baseline2'])<=upper+D('0.000000000051')
    r.update(upper=upper,gap=upper-D(r['candidate']),source=source)
    a=dict(case=k,delta=r['delta'])
    for rnd in (1,2):
        c=(root/'runs'/f'{i:03}-{rnd}-candidate.err').read_text()
        b=(root/'runs'/f'{i:03}-{rnd}-baseline.err').read_text()
        btests=re.findall(r'budget_test projection=(absolute|relative) free=(\d+) cap=(\d+) violation=(\d+)',c)
        decisions=[int(bill)>int(B)for _,bill,B,_ in btests]
        for ok,test in zip(decisions,btests):assert ok==bool(int(test[-1]))
        for j in range(3):
            a[f'over_{rnd}_{j}']=int(btests[j][1])-int(btests[j][2]) if j<len(btests)else None
        mode=re.search(r'"mode":"([^"]+)"',c)
        a[f'mode{rnd}']=mode[1] if mode else 'incomplete'
        a[f'pressure{rnd}']=int(any(decisions))if decisions else None
        a[f'baseline_limited{rnd}']=int('limited sent'in b)
        a[f'fallback{rnd}']=int('dag_fallback'in c)
        a[f'candidate_limited{rnd}']=int('limited sent'in c)
    activation.append(a)
write(root/'gaps.csv',rows)
write(root/'activation.csv',activation)
print('Failures',len(failed))
for category in ('grid','regular','U1','baseline-pressure','relative-pressure','fallback','limited'):
    subset=[]
    for r,a in zip(rows,activation):
        if category=='baseline-pressure':
            yes=all(a[f'over_{k}_0'] is not None and a[f'over_{k}_0']>0 for k in(1,2))
        elif category=='relative-pressure':
            yes=all(a[f'over_{k}_0'] is not None and a[f'over_{k}_0']<=0 and a[f'over_{k}_1'] is not None and a[f'over_{k}_1']>0 for k in(1,2))
        elif category=='fallback':
            yes=all(a[f'fallback{k}'] for k in(1,2))
        elif category=='limited':
            yes=all(a[f'baseline_limited{k}'] for k in(1,2))
        else: yes=r['case'].startswith(category+'/')
        if yes:subset.append(r)
    score=lambda k:sum(D(r[k]) for r in subset)
    print(category,'n',len(subset),'wins',sum(D(r['delta'])>0 for r in subset),'losses',sum(D(r['delta'])<0 for r in subset),
          'baseline',score('baseline'),'candidate',score('candidate'),'delta',score('delta'),'upper',score('upper'),'gap',score('gap'))
