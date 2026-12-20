#!/usr/bin/env python3
"""Postprocess frozen A stdout/stderr (does not modify executable/harness)."""
import csv,re
from pathlib import Path
from collections import Counter
BASE=Path(__file__).resolve().parent
rroot=BASE/'formal_A'
rows=list(csv.DictReader((rroot/'runs.csv').open()))
baseline={(r['case'],r['round']):float(r['score'])for r in rows if r['solver']=='baseline'}
allbase={}
for (i,j),s in baseline.items():allbase[i]=max(allbase.get(i,0),s)
data=[];errors=Counter()
for r in rows:
 if r['solver']!='candidate':continue
 p=rroot/f"r{r['round']}"/f"{r['case']}.candidate.err"
 log=p.read_text(errors='replace')
 a=re.search(r'\brootUB=(-?[\d.]+)',log)
 v=float(a[1])if a else None
 flags=[]
 for line in log.splitlines():
    if re.search(r'(?i)(model skipped|model failure|actual.*(?:cell|weight|>|round|bound)|(?:round|bound).*actual|certificate|exception|skipped|failure)',line) and not line.startswith('primal score='):
      flags.append(line);errors[line.split(':')[0]]+=1
 same=baseline[r['case'],r['round']];maxb=allbase[r['case']]
 good=v is not None and v>=0
 data.append(dict(case=r['case'],round=r['round'],status=r['status'],candidate_score=r['score'],baseline_same=same,baseline_max=maxb,
                  root_upper=''if v is None else v,
                  gap_same=''if not good else v-same,gap_max=''if not good else v-maxb,
                  under_baseline_same=bool(good and v<same-5e-9),
                  under_baseline_any=bool(good and v<maxb-5e-9),
                  under_candidate=bool(good and v<float(r['score'])-5e-9),
                  missing_or_negative=not good,diagnostic=' | '.join(flags)))
cols=list(data[0])
with (BASE/'formal_A_root_ub_audit.csv').open('w',newline='')as f:
 w=csv.DictWriter(f,cols);w.writeheader();w.writerows(data)
print('records',len(data),'root upper valid',sum(not r['missing_or_negative']for r in data),'missing/negative',sum(r['missing_or_negative']for r in data))
print('under baseline same',sum(r['under_baseline_same']for r in data),'any',sum(r['under_baseline_any']for r in data),'under self',sum(r['under_candidate']for r in data))
print('diagnostic runs',sum(bool(r['diagnostic'])for r in data),'diagnostic lines',dict(errors))
for r in data:
 if r['missing_or_negative'] or r['under_baseline_any'] or r['diagnostic']:print(r['case'],r['round'],r['root_upper'],r['baseline_max'],r['diagnostic'])
