"""Single round S03 development reference. Never submitted as a formal baseline."""
import os, sys, csv, json
from decimal import Decimal as D
from pathlib import Path
sys.dont_write_bytecode=True
P=Path(__file__).resolve().parent;R=P.parents[1]; os.chdir(R)
sys.path.insert(0,str(R/'phase13'))
import benchmark as h
assert os.sched_getaffinity(0)=={6}
d=P/'dev';inp=R/'phase15/s03';d.mkdir(exist_ok=False)
rows=[r for r in csv.DictReader(open('old/Astra_V11_逐题对照.csv',encoding='utf-8-sig'))if r['试卷']=='S03']
sha={l.split()[1][:-3]:l.split()[0]for l in open('phase13/s03_recovery/S03.sha256')}
assert len(rows)==len(sha)==25
for r in rows: assert h.sha(inp/r['原文件名'])==sha[r['题号']]==r['输入SHA256']
exe='phase14/bin/fused';scorer='phase13/bin/scorer'
sol={'fused':{'kind':'command','command':[str(R/exe),'{limit}','{seed}']}}
(d/'config.json').write_text(json.dumps(dict(cpu=6,solvers=sol,sources={c:h.sha(c)for c in [exe,scorer,'phase14/fused.cpp','phase12/local_scorer.cpp','phase13/benchmark.py',str(P/'dev_fused.py')]},seed=h.SEEDS[0],internal=4.05,external=4.30,mem=h.AS_LIMIT,formal=False,hashes=sha),indent=2))
print('25/25 inputs and V11 hashes verified', flush=True)
runs=[]
for x in rows:
 c=x['题号'];m={'case':c,'role':'S03-development','type':x['类别'],'n':x['任务数']}
 p=inp/x['原文件名']
 r,=h.one((str(p),m,1,'command',sol,str(d),scorer,None,4.05,4.30,h.SEEDS[0],6))
 r.update(cpu=6,input_sha=sha[c],V11_mean=x['V11_均分'],upper=x['S03已核上界'],delta_vs_V11mean=D(str(r['score']))-D(x['V11_均分']),gap=D(x['S03已核上界'])-D(str(r['score'])))
 if r['status']=='OK':r['decimal_score']=h.score_order(h.read_problem(str(p)),h.parse_output(d/'r1'/f'{c}.fused.out'),True)['score']
 runs.append(r)
 h.save_csv(d/'runs.csv',runs)
 print(c,r['status'],r['score'],r['delta_vs_V11mean'],r['gap'],flush=True)
print('single round',sum(D(str(r['score'])) for r in runs),'OK',sum(x['status']=='OK'for x in runs),flush=True)
