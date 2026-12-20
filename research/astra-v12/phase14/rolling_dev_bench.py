#!/usr/bin/env python3
"""Post-reveal development A/B only. Two rounds reversed order, exact scorer."""
from pathlib import Path
import sys,csv,json,hashlib
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'phase12'))
from benchmark import limited_run,validator
D=ROOT/'phase14/rolling_dev_final';D.mkdir(exist_ok=True)
cases=sorted((ROOT/'phase13/chain_blind/inputs').glob('*.in'))+sorted((ROOT/'phase13/chain_resource_dev/inputs').glob('R0[0-7]*.in'))+[ROOT/'phase14/benchmark/blind/inputs/C14-08.in']
bins={'rolling':ROOT/'phase14/bin/rolling','union':ROOT/'phase14/bin/rolling_union_cuts'}
scorer=ROOT/'phase12/bin/scorer'
cpu=1;rows=[]
for round in (1,2):
 for inp in cases:
  order=list(bins)
  if round==2:order.reverse()
  for ordinal,name in enumerate(order):
   out=D/f'{inp.stem}.{name}.r{round}.out';err=D/f'{inp.stem}.{name}.r{round}.err'
   d=limited_run([str(bins[name]),'3.95'],inp,out,err,4.30,cpu)
   if d['status']=='OK':d.update(validator(inp,out,str(scorer)))
   try:aux=json.loads(err.read_text())
   except:aux={}
   rows.append({'case':inp.stem,'round':round,'order':ordinal+1,'solver':name,**d,'upper':aux.get('score_upper'),'pass':aux.get('passes'),'labels':aux.get('union_labels'),'cut':aux.get('scalar_union_cuts'),'affine':aux.get('affine_union_cuts'),'union_complete':aux.get('union_complete'),'pre_union':aux.get('pre_union'),'path_sha256':hashlib.sha256(out.read_bytes()).hexdigest() if out.exists() else ''})
   print(inp.stem,round,name,d['status'],d['score'],d['wall_s'],aux.get('union_labels'),flush=True)
keys=list(dict.fromkeys(k for d in rows for k in d))
with (D/'runs.csv').open('w') as f:
 w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rows)
for name in bins:
 a=[r for r in rows if r['solver']==name]
 print(name,'sum',sum(x['score']for x in a),'ok',sum(x['status']=='OK'for x in a),'rss',max(x['rss_kib']for x in a),'max time',max(x['wall_s']for x in a))
pairs=[]
for p in cases:
 a=[r for r in rows if r['case']==p.stem and r['solver']=='rolling'];b=[r for r in rows if r['case']==p.stem and r['solver']=='union']
 x=sum(r['score']for r in a)/2;y=sum(r['score']for r in b)/2
 pairs.append({'case':p.stem,'rolling':x,'union':y,'delta':y-x,'rolling_upper':min(r['upper']for r in a if r['upper']is not None),'union_upper':min(r['upper']for r in b if r['upper']is not None),'rolling_wall':sum(r['wall_s']for r in a)/2,'union_wall':sum(r['wall_s']for r in b)/2,'union_complete':all(r['union_complete']for r in b)})
with (D/'comparison.csv').open('w') as f:
 w=csv.DictWriter(f,list(pairs[0]));w.writeheader();w.writerows(pairs)
print('pair gain',sum(x['delta']for x in pairs))
