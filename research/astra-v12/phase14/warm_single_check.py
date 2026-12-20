#!/usr/bin/env python3
"""Post-freeze development-only single-file integration check."""
from pathlib import Path
from decimal import Decimal
import csv,json,sys
P=Path(__file__).resolve().parent
P12=P.parent/'phase12'
sys.path.insert(0,str(P12))
from benchmark import read_problem,parse_output,score_order,validator,limited_run
dest=P/'warm_single_check';dest.mkdir(exist_ok=True)
truth={x['case']:Decimal(x['opt_score']) for x in csv.DictReader((P12/'small_exact/results.csv').open())}
small=sorted((P12/'small_exact/inputs').glob('*.in'))
P13=P.parent/'phase13'
dev=[P13/'chain_blind/inputs'/f'C13-{i:02}.in' for i in (3,7,8,12)]
dev += [P13/'chain_resource_dev/inputs/R05_500_3_normal.in',P12/'dev/inputs/D1-01.in',P12/'dev/inputs/DS-06.in']
rows=[]
for f in small+dev:
 p=read_problem(str(f));out=dest/(f.stem+'.out');err=out.with_suffix('.err')
 st=limited_run([str(P/'bin/warm_single'),'4.05','15076213'],f,str(out),str(err),4.3,4)
 if st['status']=='OK':st.update(validator(f,out,str(P12/'bin/scorer')))
 d={}
 try:d=json.loads(err.read_text().splitlines()[-1])
 except Exception:pass
 if st['status']=='OK':
  val=score_order(p,parse_output(out),True)['score']
  if f in small:
   assert val==truth[f.stem] and d.get('global_exact'),(f,val,truth[f.stem],d)
  st['decimal_score']=str(val)
 else: raise RuntimeError((f,st,err.read_text()))
 row=dict(case=f.stem,role='exact-small' if f in small else 'revealed-dev',**st,**{f'cert_{k}':v for k,v in d.items()})
 rows.append(row)
 if f in dev:print(f.stem,st['score'],st['wall_s'],st['rss_kib'],d,flush=True)
with (dest/'runs.csv').open('w') as fp:
 w=csv.DictWriter(fp,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
print('PASS',len(small),'small exact,',len(dev),'revealed development,',len(rows),'legal runs, peak RSS',max(r['rss_kib'] for r in rows),flush=True)
