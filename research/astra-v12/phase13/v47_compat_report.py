#!/usr/bin/env python3
"""Assess C++17/20 V47 port legality and exact output equality. No solver run."""
from pathlib import Path
import csv, hashlib, json, collections, statistics
P=Path(__file__).resolve().parent
D=P/'v47_cxx17_vs_cxx20'
conf=json.loads((D/'config.json').read_text())
rows=list(csv.DictReader((D/'runs.csv').open()))
assert conf['workers']==2 and conf['cpus']==[6,7] and conf['rounds']==2 and len(rows)==60
pairs=collections.defaultdict(dict)
for x in rows:
 assert hashlib.sha256((D/f'r{x["round"]}'/f'{x["case"]}.{x["solver"]}.out').read_bytes()).hexdigest()==x['out_sha256']
 pairs[(x['case'],int(x['round']))][x['solver']]=x
 if x['status']=='OK':assert float(x['wall_s'])<=4.30 and int(x['rss_kib'])<=262144
 else:assert float(x['score'])==0
ids=sorted({k[0]for k in pairs});assert len(ids)==15 and len(pairs)==30 and all(len(d)==2 for d in pairs.values())
outputs=[]
for (c,i),d in sorted(pairs.items()):
 for z in ('baseline','candidate'):
  assert sum(int(pairs[(c,j)][z]['run_order'])for j in (1,2))==3
  assert int(d[z]['seed'])==conf['seeds'][i-1]
 a,b=d['baseline'],d['candidate']
 out=dict(case=c,round=i,seed=a['seed'],n=a['n'],type=a['type'])
 for z,x in [('CXX20',a),('CXX17',b)]:
  for k in ('score','status','cost','gain_milli','risk_milli','wall_s','cpu_s','rss_kib','out_sha256'):
   out[z+'_'+k]=x.get(k,'')
 out['same_stdout']=a['out_sha256']==b['out_sha256']
 out['same_score']=abs(float(a['score'])-float(b['score']))<1e-9
 out['delta']=float(b['score'])-float(a['score'])
 outputs.append(out)
with (P/'v47_cxx17_comparison.csv').open('w',newline='')as f:
 w=csv.DictWriter(f,list(outputs[0]));w.writeheader();w.writerows(outputs)
report={}
for z in ('CXX20','CXX17'):
 report[z]={'status':dict(collections.Counter(x[z+'_status']for x in outputs)),
            'max_wall':max(float(x[z+'_wall_s'])for x in outputs),
            'max_rss_kib':max(int(x[z+'_rss_kib'])for x in outputs),
            'mean_cpu':statistics.mean(float(x[z+'_cpu_s'])for x in outputs),
            'total_score_two_rounds':sum(float(x[z+'_score'])for x in outputs)}
report['pairs']=len(outputs)
report['same_stdout']=sum(x['same_stdout']for x in outputs)
report['same_score']=sum(x['same_score']for x in outputs)
report['same_both_rounds']=list(c for c in ids if all(x['same_stdout']for x in outputs if x['case']==c))
report['different_stdout_cases']=list(c for c in ids if any(not x['same_stdout']for x in outputs if x['case']==c))
report['delta_min']=min(x['delta']for x in outputs);report['delta_max']=max(x['delta']for x in outputs)
report['max_abs_delta']=max(abs(x['delta'])for x in outputs)
report['note']='Wall-clock search: differing stdout/score cannot establish changed algorithm semantics. Equal output on selected trials is not a proof of equality across all instances.'
(P/'v47_cxx17_summary.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
