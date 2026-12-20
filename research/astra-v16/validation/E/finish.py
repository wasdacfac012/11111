"""Merge offline certificates after paired scores are fixed."""
from pathlib import Path
from decimal import Decimal as D
import csv
v=Path(__file__).resolve().parent
r=v/'results'
def rows(p):return list(csv.DictReader(p.open()))
def dump(p,a,keys=None):
 with p.open('w')as f:
    w=csv.DictWriter(f,keys or a[0].keys());w.writeheader();w.writerows(a)
a=rows(r/'gaps.csv');z=rows(r/'price.csv');assert len(a)==len(z)==50
for x,y in zip(a,z):
 assert x['case']==y['case']
 x.update(y)
 group,idx=x['case'].split('/');i=int(idx)
 p=rows(v.parent/'profiles.csv' if group=='ordinary' else v/'stress.csv')[i-1]
 assert int(p['point'])==i
 x.update(n=p['n'],family=p.get('mode',p.get('family')))
 t=min(D(x['upper']),D(x['pricebound']));x.update(best_bound=t,remaining=t-D(x['candidate']))
 assert t>=max(D(x[k])for k in ['baseline1','baseline2','candidate1','candidate2'])-D('5.1e-11')
dump(v/'by_case.csv',a)
data=rows(r/'runs.csv');dump(v/'failures.csv',[x for x in data if x['status']!='OK'],data[0].keys())
s=[]
for g in ['ordinary','stressE']:
 b=[x for x in a if x['case'].startswith(g+'/')]
 assert len(b)==25
 for t in ['all']+sorted(set(x['family']for x in b)):
    subset=[x for x in b if t=='all' or x['family']==t]
    u=dict(group=g,family=t,count=len(subset))
    u.update({k:sum(D(x[k])for x in subset)for k in ['baseline1','baseline2','baseline','candidate1','candidate2','candidate','delta','upper','best_bound','remaining']})
    u.update(win=sum(D(x['delta'])>0 for x in subset),tie=sum(D(x['delta'])==0 for x in subset),loss=sum(D(x['delta'])<0 for x in subset))
    s.append(u)
dump(v/'by_family.csv',s)
