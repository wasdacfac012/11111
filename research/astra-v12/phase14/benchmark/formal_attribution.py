#!/usr/bin/env python3
"""Post-reveal attribution by actual V14 mode; same-run mature witness only."""
import csv,json,re
from pathlib import Path
BASE=Path(__file__).resolve().parent
runs={(r['case'],r['round'],r['solver']):r for r in csv.DictReader((BASE/'formal/runs.csv').open())}
C={r['case']:r for r in csv.DictReader((BASE/'formal/comparison.csv').open())}
rows=[]
for c in C:
 for j in (1,2):
  r=runs[c,str(j),'candidate']; b=runs[c,str(j),'baseline']
  txt=(BASE/'formal'/f'r{j}'/f'{c}.candidate.err').read_text()
  x=[json.loads(l)for l in txt.splitlines()if l.startswith('{"proof"')][-1]
  mode=x['mode']; branch=re.search(r'warm_portfolio branch=(\w+)',txt).group(1)
  family={'mature-only':'pure_mature_passthrough','exact':'exact','sparse-warm':'sparse_probe_fallback','mature-fallback':'sparse_probe_fallback','rolling-warm':'rolling_warm'}.get(mode,'other')
  def g(k):
   m=re.search(k+r'=([-\d.]+)',txt)
   return float(m[1])if m else ''
  rows.append(dict(case=c,role=r['role'],round=j,mode=mode,family=family,branch=branch,chains=x['chains'],graph_ready=x['graph_ready'],
    candidate_score=float(r['score']),mixed_score=float(b['score']),delta=float(r['score'])-float(b['score']),
    mature_score_same_run=g('mature_score'),probe_score_same_run=g('probe_score'),structural_final=g('final'),
    candidate_wall=float(r['wall_s']),mixed_wall=float(b['wall_s']),candidate_cpu=float(r['cpu_s']),mixed_cpu=float(b['cpu_s']),global_exact=x['global_exact']))
with (BASE/'formal_attribution.csv').open('w',newline='')as f:
 w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
stats={}
for role in ('blind-ordinary','blind-chains'):
 stats[role]={}
 for r in rows:
  if r['role']!=role:continue
  t=stats[role].setdefault(r['family'],{})
  d=t.setdefault(f'r{r["round"]}',dict(n=0,delta=0.,candidate_total=0.,mixed_total=0.,same_run_improvements=0,same_run_gain=0.))
  d['n']+=1;d['delta']+=r['delta'];d['candidate_total']+=r['candidate_score'];d['mixed_total']+=r['mixed_score']
  ms=r['mature_score_same_run']
  if isinstance(ms,float)and ms>=0 and r['candidate_score']>ms+1e-8:
   d['same_run_improvements']+=1;d['same_run_gain']+=r['candidate_score']-ms
(BASE/'formal_attribution.json').write_text(json.dumps(stats,indent=2)+'\n')
print(json.dumps(stats,indent=2))
