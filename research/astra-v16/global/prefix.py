from pathlib import Path
import csv,zipfile,sys
from collections import defaultdict
base=Path(sys.argv[1])/'global/fresh'
groups=defaultdict(list);allrows=[]
size={int(r['case']):int(r['n']) for r in csv.DictReader(open('fresh.csv'))}
with zipfile.ZipFile('prefix.zip','w',zipfile.ZIP_DEFLATED) as z:
 for i in range(1,6):
  p=base/f'{i}.prefix'
  assert p.exists() and len(p.read_text().splitlines())==1+9*size[i]
  z.write(p,p.name)
  for r in csv.DictReader(p.open()):
   if None in r.values():continue
   r={k:float(v) for k,v in r.items()}
   r['case']=i;r['dummy']=int(r['alt']==size[i]);r['blocked_pre']*=1-r['dummy']
   for c in [0,i]:
    for a in [-1,int(r['part'])]:
      groups[c,int(r['route']),int(r['model']),a].append(r)
   if r['model']==2:allrows.append(r)
with open('prefix.csv','w') as f:
 w=csv.writer(f)
 w.writerow(['case','route','model','part','n','loss_sum','median','p90','p99','bill','excess','gain','risk','different','dummy','pre','window','budget','ap_improve','improve','no_pre','no_window','no_budget','best'])
 for g,s in sorted(groups.items()):
  n=len(s);v=sorted(x['loss'] for x in s)
  w.writerow([*g,n,round(sum(v),3),*(round(v[int(n*p)],3) for p in (.5,.9,.99)),*(round(sum(x[k] for x in s),3) for k in ('bill','excess','gain','risk')),sum(x['x']!=x['alt'] for x in s),*(sum(x[k]>1e-9 for x in s) for k in ('dummy','blocked_pre','blocked_window','blocked_budget','alt_delta','best_delta','neglect_pre','neglect_window','neglect_budget')),max(x['best_delta'] for x in s)])
for c in (0,1,2):
 print(max((x for x in allrows if x['route']==c),key=lambda x:x['best_delta']))
