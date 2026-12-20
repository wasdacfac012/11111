"""Keep the two frozen cohorts separate. Merge later certificates without overwriting paired scores."""
from pathlib import Path
import csv, decimal, json,sys
from decimal import Decimal as D
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'phase13'))
from benchmark import save_csv,read_problem,parse_output,score_order
decimal.getcontext().prec=75
rows=[];totals=[]
for suite,folder,tag in [('V14','benchmark','audit'),('Tide','tide','tide/audit'),('Fused','fusion','fusion/audit')]:
 meta={r['case']:r for r in csv.DictReader((P/folder/'blind/manifest.csv').open())}
 scores=list(csv.DictReader((P/folder/'formal/runs.csv').open()))
 by={r['case']:r for r in csv.DictReader((P/tag/'upper_gaps.csv').open())}
 assert len(scores)==(168 if suite=='Fused' else 120) and len(meta)==len(by)==(36 if suite=='Fused' else 24)
 for c,r in by.items():
  t=meta[c]
  group='chain' if c.startswith('C') else 'ordinary'
  precise=r['proved']=='1';ub=D(r['best']) if precise else D(r['upper'])
  evidence='online' if int(r['primary_proof']) else 'last' if precise else 'joint'
  if c=='C14-08':
   x=json.loads((P/'benchmark/post_exact_independent.json').read_text())
   assert x['global_optimal'] and x['input_sha']==t['sha256']
   ub=D(x['score']);precise=True;evidence='price+independent'
  subset=[q for q in scores if q['case']==c]
  mean={}
  for alg in ('candidate','baseline','v13'):
   records=[q for q in subset if q['solver']==alg]
   if records:
    assert len(records)==2
    raw=[D(q['decimal_score_60digit']) if q['status']=='OK' else D(0) for q in records]
    assert all(a<=ub+D('1e-50') for a in raw)
    mean[alg]=sum(raw)/2
  gap=ub-mean['candidate']
  if precise and abs(gap)<D('1e-49'):gap=D(0)
  e=dict(suite=suite,group=group,case=c,n=t['n'],shape=t['type'],reward=t['reward'],window=round(int(t['window_volume'])/int(t['n'])**2,6),
    mixed=mean['baseline'],v13=mean.get('v13',''),candidate=mean['candidate'],delta_mixed=mean['candidate']-mean['baseline'],delta_v13=mean['candidate']-mean['v13'] if 'v13'in mean else '',
    upper=ub,gap=gap,known=int(precise),achieved=int(precise and gap==0),evidence=evidence)
  rows.append(e)
 for g in ('chain','ordinary'):
  r=[q for q in rows if q['suite']==suite and q['group']==g]
  totals.append(dict(suite=suite,group=g,**{k:sum(q[k] for q in r) if r[0][k]!='' else '' for k in ('mixed','v13','candidate','delta_mixed','delta_v13','upper','gap','known','achieved')}))
save_csv(P/'paired_gaps.csv',rows);save_csv(P/'cohort_totals.csv',totals)
for t in totals:print(*[f'{k}={v:.10f}' if isinstance(v,D) else v for k,v in t.items()])
