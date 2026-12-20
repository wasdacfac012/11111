"""Regenerate private synthetic suites using the V11 generator. Never passes witnesses to timed solvers."""
import argparse, csv, hashlib, sys
from pathlib import Path
import importlib.util
p=argparse.ArgumentParser()
p.add_argument('kind',choices=['dev','blind','edge'])
p.add_argument('target',type=Path)
p.add_argument('--generator',type=Path,default=Path(__file__).resolve().parent.parent/'input/Astra_V11_samples.py')
p.add_argument('--seed',help='ASCII salt; final blind salt is disclosed in results')
a=p.parse_args()
spec=importlib.util.spec_from_file_location('v11g',a.generator); m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
salt=a.seed or ('Astra-primal-dev-2026-12-20-v1' if a.kind=='dev' else 'Astra-primal-edge-2026-12-20-v1')
if a.kind=='blind' and not a.seed: p.error('freeze tested algorithms first, then give a new blind salt')
key=hashlib.sha256(salt.encode()).digest()
rows=m.recipes()
for sub in ('inputs','witnesses'): (a.target/sub).mkdir(parents=True,exist_ok=False)
schedule=[]
if a.kind=='blind':
 for name,slot,n,d in m.schedule(key):
  if d['group']=='V3': schedule.append((name,slot,n,dict(d)))
elif a.kind=='dev':
 for g,i,n in [('V1',1,443),('V1',2,407),('V1',3,481),('V1',4,257),('V1',5,352),('V1',20,16),('V2',3,114),('V2',5,391),('V2',9,78),('V2',12,323),('V2',13,437),('V2',19,244)]:
  d=next(r for r in rows if r['group']==g and int(r['template'])==i)
  schedule.append((f'D{len(schedule)+1:02}',len(schedule)+1,n,dict(d)))
else:
 for i,(shape,reward,n,rad,head,deg) in enumerate([
  ('open','spike',500,0,1.25,0),('open','trade',500,0,.03,0),
  ('flat','shelf',499,.22,.29,.9),('flat','lowrisk',500,.34,.29,2),
  ('chain','paired',500,.31,.17,1.17),('chain','trade',499,.24,.17,1.38),
  ('band','skew',498,.002,.03,8.4),('band','trade',499,.02,.01,9.75),
  ('tight','row',500,.17,.0002,.65),('local','trade',500,.16,.012,9.5)
 ],1):
  d=dict(group='V3',template=str(i),nmid=str(n),shape=shape,degree=str(deg),partial='0.72',radius=str(rad),noise='0.14' if shape!='tight' else '0.002',headroom=str(head),reward=reward)
  schedule.append((f'X{i:02}',i,n,d))
manifest=[]
for case,slot,n,d in schedule:
 inp,wit,row=m.instance(key,case,slot,n,d)
 (a.target/'inputs'/f'{case}.in').write_bytes(inp)
 (a.target/'witnesses'/f'{case}.out').write_bytes(wit)
 manifest.append(row)
with (a.target/'manifest.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,list(manifest[0]),lineterminator='\n');w.writeheader();w.writerows(manifest)
print(a.kind,len(manifest),hashlib.sha256((a.target/'manifest.csv').read_bytes()).hexdigest())
