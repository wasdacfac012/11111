from pathlib import Path
from decimal import Decimal as D
import csv,json,sys
rows={}
for line in Path('chain_fresh.jsonl').read_text().splitlines():
    r=json.loads(line,parse_float=D);rows.setdefault(r['case'],{})[r['mode']]=r
writer=csv.writer(sys.stdout);s=t=D(0);wins=losses=0
writer.writerow('case n seed sha256 base walsh diff baseline_status walsh_status full0 full1 wall0 wall1'.split())
for name,group in rows.items():
    if len(group)!=2:continue
    a,b=group[0],group[1];s+=a['score'];t+=b['score']
    diff=b['score']-a['score'];wins+=diff>0;losses+=diff<0
    writer.writerow([name,a['n'],a['seed'],a['sha256'],a['score'],b['score'],diff,a['status'],b['status'],*['depth='+str(r['n'])+' ' in r.get('log','') for r in (a,b)],*[round(r['wall'],6)for r in (a,b)]])
writer.writerow(['total','','','',s,t,t-s,wins,losses])
