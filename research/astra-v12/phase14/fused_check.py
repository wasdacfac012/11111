#!/usr/bin/env python3
"""Development smoke of fused Tide + all four original V11 branches."""
from pathlib import Path
import sys,csv,re,json,subprocess
P=Path(__file__).resolve().parent;P12=P.parent/'phase12';P13=P.parent/'phase13'
sys.path.insert(0,str(P12))
from benchmark import limited_run,validator
dest=P/'fused_smoke';dest.mkdir(exist_ok=True)
cases=[P12/'dev/inputs'/f'D1-{i:02}.in' for i in (1,2,3,5)]
cases+=[P13/'chain_blind/inputs/C13-08.in']
rows=[]
for f in cases:
 expected=subprocess.run([str(P13/'bin/classify')],input=f.read_bytes(),stdout=subprocess.PIPE,check=True).stdout.decode().split()[0]
 out=dest/(f.stem+'.out');err=out.with_suffix('.err')
 st=limited_run([str(P/'bin/fused'),'4.05','15076213'],f,str(out),str(err),4.3,4)
 if st['status']=='OK':st.update(validator(f,out,str(P12/'bin/scorer')))
 log=err.read_text();actual=re.search(r'^fused branch=(\w+)',log,re.M)
 if st['status']!='OK' or not actual or actual[1]!=expected:
  raise RuntimeError((f,expected,st,log[-3000:]))
 d=json.loads(log.splitlines()[-1])
 rows.append(dict(case=f.stem,expected_branch=expected,actual_branch=actual[1],**st,**{f'cert_{k}':v for k,v in d.items()}))
 print(f.stem,expected,st['score'],st['wall_s'],st['rss_kib'],d,flush=True)
with (dest/'runs.csv').open('w') as fp:
 w=csv.DictWriter(fp,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
print('PASS',len(rows),'legal runs, exact branch selection agrees, peak RSS KiB',max(r['rss_kib'] for r in rows),flush=True)
