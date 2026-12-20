"""Combine comparable rows only. No selection across candidates or seeds."""
from decimal import Decimal as D
from pathlib import Path
import csv, json
from collections import Counter
p=Path(__file__).resolve().parent
def rows(path):
 with path.open()as f:return list(csv.DictReader(f))
def save(path, table):
 with path.open('w') as f:
  w=csv.DictWriter(f,table[0]);w.writeheader();w.writerows(table)
groups={int(x['point']):x['family'] for x in rows(p/'profiles.csv')}
history={x['case']:x for x in rows(p/'audit.csv')}
col=['baseline1','baseline2','baseline','candidate1','candidate2','candidate','delta','upper','gap']
def report(k,v,d=1):
 return dict(group=k,count=len(v),**{i:sum(D(x[i]) for x in v)/d for i in col},win=sum(D(x['delta'])>0 for x in v),tie=sum(D(x['delta'])==0 for x in v),loss=sum(D(x['delta'])<0 for x in v))
allcases=[];groupsums=[];status=Counter()
for folder in ['Blind','BlindB','BlindC','S03','HistoryC']:
 base=p/folder
 if not (base/'summary.json').exists():continue
 version={'Blind':'a','BlindB':'b','BlindC':'c','S03':'a','HistoryC':'c'}[folder]
 m=json.loads((base/'summary.json').read_text())
 status.update(m['status'])
 historyrun=folder in ('S03','HistoryC')
 cases=rows(base/('cases.csv' if historyrun else 'gaps.csv'))
 objects=[]
 for i,a in enumerate(cases):
  code=a['case']
  if historyrun:
   u=D(history[code]['min_ub'])
   a.update(upper=u,gap=u-D(a['candidate']),cert=history[code]['source'])
   family=history[code]['kind']
  else: family=groups[int(code[-2:])] if code.startswith('V-')else 'stress'
  assert abs(D(a['gap'])+D(a['candidate'])-D(a['upper']))<D('1e-8')
  assert max(D(a[k]) for k in col[:6])<=D(a['upper'])+D('1e-8')
  kind='history' if historyrun else 'ordinary' if code.startswith('V-') else 'stress'
  objects.append(dict(model='V16'+version,kind=kind,family=family,**a))
 allcases+=objects
 for key in sorted(set(z['case'].split('/')[0] for z in objects) if not historyrun else ['S03']):
  w=[z for z in objects if z['case'].startswith(key)]
  assert len(w)==25
  groupsums.append(report('V16'+version+' '+key,w))
 if folder=='BlindC':
  w=[z for z in objects if z['kind']=='ordinary']
  assert len(w)==50
  groupsums.append(report('V16c Main per 25',w,2))
  save(p/'V16c_ordinary.csv',w)
  save(p/'V16c_by_family.csv',[report(g,[z for z in w if z['family']==g],2)for g in sorted(set(groups.values()))])
save(p/'all_cases.csv',allcases);save(p/'all_panels.csv',groupsums)
print(status);print((p/'all_panels.csv').read_text())
