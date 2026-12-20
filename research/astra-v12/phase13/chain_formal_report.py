#!/usr/bin/env python3
"""V13 formal narrow-chain report; preserve reported proofs but cross-check against legal scores."""
import csv,json,collections,statistics,hashlib
from pathlib import Path
P=Path(__file__).resolve().parent
meta={r['case']:r for r in csv.DictReader((P/'chain_blind/manifest.csv').open())}
F=json.loads((P/'chain_blind/freezes.json').read_text())
assert len(meta)==12 and len(F)==2
A,B='chain_formal_mixed','chain_formal_V12'
R={}
for name in (A,B):
 d=P/name
 rs=list(csv.DictReader((d/'runs.csv').open()))
 cfg=json.loads((d/'config.json').read_text())
 assert cfg['workers']==2 and cfg['cpus']==[6,7] and cfg['rounds']==2 and cfg['internal']==4.12 and cfg['external']==4.30
 assert len(rs)==48
 for r in rs:
  ident=(name,r['case'],int(r['round']),r['solver']);assert ident not in R
  assert r['case'] in meta
  o=d/f'r{r["round"]}'/f'{r["case"]}.{r["solver"]}.out'
  assert hashlib.sha256(o.read_bytes()).hexdigest()==r['out_sha256']
  if r['status']=='OK':
   assert float(r['wall_s'])<=4.30 and int(r['rss_kib'])<=262144 and int(r['returncode'])==0
  else:assert float(r['score'])==0
  assert int(r['seed'])==cfg['seeds'][int(r['round'])-1]
  R[ident]=r
  e=d/f'r{r["round"]}'/f'{r["case"]}.{r["solver"]}.err'
  p={}
  for line in e.read_text(errors='replace').splitlines():
   if line.strip().startswith('{'):
    try:
     x=json.loads(line)
     if isinstance(x,dict)and 'proof'in x:p=x
    except json.JSONDecodeError:pass
  r['_proof']=p
 for c in meta:
  for s in ('baseline','candidate'):
   assert sum(int(R[name,c,i,s]['run_order'])for i in (1,2))==3
def selected(tag):
 if tag=='mixed':return [r for (d,_,i,s),r in R.items()if d==A and s=='baseline']
 if tag=='V12':return [r for (d,_,i,s),r in R.items()if d==B and s=='baseline']
 if tag=='V13_vs_mixed':return [r for (d,_,i,s),r in R.items()if d==A and s=='candidate']
 if tag=='V13_vs_V12':return [r for (d,_,i,s),r in R.items()if d==B and s=='candidate']
 raise ValueError(tag)
T=['mixed','V12','V13_vs_mixed','V13_vs_V12']
best={c:max((float(v['score'])for (_,p,_,_),v in R.items()if p==c and v['status']=='OK'),default=0.)for c in meta}
proofs=[]
for tag in T[1:]:
 for r in selected(tag):
  x=r['_proof'];a=dict(version=tag,case=r['case'],round=r['round'],solver_status=r['status'],actual_score=r['score'],best_legal_any_run=best[r['case']])
  a.update(x)
  if 'score_upper'in x:
   a['upper_below_best']=float(x['score_upper'])<best[r['case']]-5e-9
   a['gap_best']=float(x['score_upper'])-best[r['case']]
   if 'score_lo'in x:a['interval_own_below']=float(x['score_upper'])+5e-9<float(r['score']) or float(x['score_lo'])>float(r['score'])+5e-9
  else:a['missing_proof']=True
  proofs.append(a)
def save(out,rows):
 cols=list(dict.fromkeys(k for a in rows for k in a))
 with (P/out).open('w',newline='')as f:
  w=csv.DictWriter(f,cols,lineterminator='\n');w.writeheader();w.writerows(rows)
save('chain_formal_proofs.csv',proofs)
comp=[]
for c,m in meta.items():
 out={k:m[k]for k in ('case','n','type','chains_exact','sha256','cross_edges')}
 out['best_legal_any_run']=best[c]
 for tag in T:
  rr=sorted([r for r in selected(tag)if r['case']==c],key=lambda x:int(x['round']))
  for r in rr:
   for k in ('score','status','wall_s','cpu_s','rss_kib','out_sha256'):
    out[tag+'_r'+r['round']+'_'+k]=r[k]
   pr=r['_proof']
   for k in ('proof','global_exact','score_lo','score_upper'):
    out[tag+'_r'+r['round']+'_'+k]=pr.get(k,'')
  out[tag+'_mean']=statistics.mean(float(r['score'])for r in rr)
 out['delta_vs_mixed']=out['V13_vs_mixed_mean']-out['mixed_mean']
 out['delta_vs_V12']=out['V13_vs_V12_mean']-out['V12_mean']
 comp.append(out)
save('chain_formal_comparison.csv',comp)
summary={}
for base,cand,delta in [('mixed','V13_vs_mixed','delta_vs_mixed'),('V12','V13_vs_V12','delta_vs_V12')]:
 def sums(rows):
  d=[v[delta]for v in rows]
  return dict(cases=len(rows),base=sum(v[base+'_mean']for v in rows),candidate=sum(v[cand+'_mean']for v in rows),delta=sum(d),wins=sum(x>1e-8 for x in d),ties=sum(abs(x)<=1e-8 for x in d),losses=sum(x<-1e-8 for x in d))
 summary[base]={'all':sums(comp),'by_k':{str(k):sums([v for v in comp if int(v['chains_exact'])==k])for k in (2,3,4)}}
summary['resources']={}
summary['proofs']={}
for t in T:
 q=selected(t)
 summary['resources'][t]=dict(status=dict(collections.Counter(r['status']for r in q)),max_wall_s=max(float(r['wall_s'])for r in q),max_rss_kib=max(int(r['rss_kib'])for r in q),mean_cpu_s=statistics.mean(float(r['cpu_s'])for r in q))
 if t=='mixed':continue
 pr=[x for x in proofs if x['version']==t]
 summary['proofs'][t]=dict(status=dict(collections.Counter(x.get('proof','MISSING')for x in pr)),reported_global=sum(bool(x.get('global_exact'))for x in pr),global_both_rounds=[c for c in meta if all(x.get('global_exact')and x['solver_status']=='OK'and not x.get('upper_below_best')and not x.get('interval_own_below')for x in pr if x['case']==c)],upper_below_best=sum(bool(x.get('upper_below_best'))for x in pr),interval_own_below=sum(bool(x.get('interval_own_below'))for x in pr))
upper_rows=[]
for row in comp:
 c=row['case'];u=[float(x['score_upper'])for x in proofs if x['case']==c and 'score_upper'in x and x['solver_status']=='OK'and not x.get('upper_below_best')]
 if u:
  u=min(u)
  upper_rows.append(dict(case=c,reported_min_upper=u,mixed_mean=row['mixed_mean'],V12_mean=row['V12_mean'],V13_mean=row['V13_vs_mixed_mean'],gap_mixed=u-row['mixed_mean'],gap_V12=u-row['V12_mean'],gap_V13=u-row['V13_vs_mixed_mean']))
if upper_rows:
 save('chain_formal_upper_gaps.csv',upper_rows)
 summary['reported_min_uppers']={'coverage':len(upper_rows),'sum_upper':sum(x['reported_min_upper']for x in upper_rows),**{k:sum(x[k]for x in upper_rows)for k in ('gap_mixed','gap_V12','gap_V13')},'note':'solver-reported certified bounds, checked numerically against every valid route; not independent mathematical proof'}
summary['scope']='12 independent narrow-chain structured tests (k=2/3/4), not broad or official benchmark'
(P/'chain_formal_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
