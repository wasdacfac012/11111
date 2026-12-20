#!/usr/bin/env python3
# Post hoc diagnostic on historical mature mixed witnesses; never blind.
from pathlib import Path
import sys,json,csv,hashlib
P=Path(__file__).resolve().parents[2];sys.path.insert(0,str(P/'phase12'))
from benchmark import limited_run,validator
D=P/'phase14'/'fast'/'rolling_release_dev';D.mkdir(exist_ok=True)
src=P/'phase13/v47_vs_mixed_dev/r1';inputs=P/'phase12/dev/inputs';bin=P/'phase14/bin/rolling_release';judge=P/'phase12/bin/scorer'
rows=[]
for w in sorted(src.glob('*.baseline.out')):
 case=w.name.split('.')[0];i=inputs/(case+'.in')
 if not i.exists():continue
 base=validator(i,w,str(judge))
 if base['status']!='OK':continue
 out=D/(case+'.out');err=D/(case+'.err')
 st=limited_run([str(bin),'1.1',str(w),'9'],i,out,err,1.35,0)
 if st['status']=='OK':st.update(validator(i,out,str(judge)))
 try:d=json.loads(err.read_text())
 except:d={}
 r={'case':case,'before':base['score'],'after':st['score'],'delta':st['score']-base['score'],'status':st['status'],'wall':st['wall_s'],'rss':st['rss_kib'],'labels':d.get('labels',0),'width':d.get('width',0),'displacement':d.get('max_displacement',0),'releases':d.get('released',0),'complete':d.get('complete_scalar',0),'seed_sha':hashlib.sha256(w.read_bytes()).hexdigest()}
 rows.append(r);print(r,flush=True)
with (D/'results.csv').open('w')as f:
 wr=csv.DictWriter(f,list(rows[0]));wr.writeheader();wr.writerows(rows)
print('N',len(rows),'ok',sum(x['status']=='OK'for x in rows),'improved',sum(x['delta']>1e-9 for x in rows),'gain',sum(x['delta']for x in rows),'max_runtime',max(x['wall']for x in rows),'rss',max(x['rss']for x in rows),'max_displacement',max(x['displacement']for x in rows))
