#!/usr/bin/env python3
"""V47/mixed two-round development result analysis; no solver invocation."""
from pathlib import Path
import csv,collections,json,statistics,hashlib,sys
P=Path(__file__).resolve().parent
D=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else P/'v47_vs_mixed_dev'
r=list(csv.DictReader((D/'runs.csv').open()))
conf=json.loads((D/'config.json').read_text())
assert conf['rounds']==2 and conf['workers']==2 and conf['cpus']==[6,7] and conf['external']==4.30
p=collections.defaultdict(dict)
for x in r:
 k=(x['case'],int(x['round']))
 assert x['solver'] not in p[k]
 p[k][x['solver']]=x
 fn=D/f'r{x["round"]}'/f'{x["case"]}.{x["solver"]}.out'
 assert hashlib.sha256(fn.read_bytes()).hexdigest()==x['out_sha256']
 if x['status']!='OK':assert float(x['score'])==0
 else: assert float(x['wall_s'])<=4.30 and int(x['rss_kib'])<=262144
assert len(r)==140 and len(p)==70 and all(len(v)==2 for v in p.values())
ids=sorted({k[0]for k in p});assert len(ids)==35
for c in ids:
 for s in ('baseline','candidate'):
  assert sum(int(p[(c,i)][s]['run_order'])for i in (1,2))==3
  assert [int(p[(c,i)][s]['seed'])for i in (1,2)]==conf['seeds']
rows=[]
for c in ids:
 a,b=[p[(c,i)]['baseline']for i in (1,2)],[p[(c,i)]['candidate']for i in (1,2)]
 out=dict(case=c,type=a[0]['type'],n=a[0]['n'],branch=a[0]['program'])
 for i in range(2):
  for z,x in [('mixed',a[i]),('V47',b[i])]:
   for k in ('score','status','wall_s','cpu_s','rss_kib'):
    out[f'{z}_r{i+1}_{k}']=x[k]
  out[f'delta_r{i+1}']=float(b[i]['score'])-float(a[i]['score'])
 out['mixed_mean']=statistics.mean(float(x['score'])for x in a)
 out['V47_mean']=statistics.mean(float(x['score'])for x in b)
 out['delta']=out['V47_mean']-out['mixed_mean']
 rows.append(out)
cols=list(rows[0])
path=P/'v47_comparison.csv'
with path.open('w',newline='')as f:
 w=csv.DictWriter(f,cols);w.writeheader();w.writerows(rows)
info={}
def summ(q):
 a=sum(x['mixed_mean']for x in q);b=sum(x['V47_mean']for x in q);ds=[x['delta']for x in q]
 return {'cases':len(q),'mixed':a,'V47':b,'delta':b-a,'folded25_delta':25*(b-a)/len(q),
         'wins':sum(d>1e-8 for d in ds),'losses':sum(d< -1e-8 for d in ds),'ties':sum(abs(d)<=1e-8 for d in ds)}
info['overall']=summ(rows)
info['ordinary']=summ([x for x in rows if not x['case'].startswith('DS-')])
info['stress']=summ([x for x in rows if x['case'].startswith('DS-')])
info['by_branch']={b:summ([x for x in rows if x['branch']==b])for b in sorted({x['branch']for x in rows})}
info['by_round']={}
for i in (1,2):
 q=[x for x in r if int(x['round'])==i];a=sum(float(x['score'])for x in q if x['solver']=='baseline');b=sum(float(x['score'])for x in q if x['solver']=='candidate')
 info['by_round'][i]={'mixed':a,'V47':b,'delta':b-a}
info['resource']={}
for s in ('baseline','candidate'):
 q=[x for x in r if x['solver']==s]
 info['resource'][s]={'n':len(q),'status':dict(collections.Counter(x['status']for x in q)),
   'max_wall':max(float(x['wall_s'])for x in q),'max_rss_kib':max(int(x['rss_kib'])for x in q),
   'avg_cpu':statistics.mean(float(x['cpu_s'])for x in q),'max_cpu':max(float(x['cpu_s'])for x in q)}
info['largest_deltas']=[{'case':x['case'],'delta':x['delta']}for x in sorted(rows,key=lambda x:-abs(x['delta']))[:8]]
(P/'v47_summary.json').write_text(json.dumps(info,indent=2)+'\n')
print(json.dumps(info,indent=2))
