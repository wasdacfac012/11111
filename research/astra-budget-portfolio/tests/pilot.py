import argparse, concurrent.futures as cf, csv, subprocess as sp, pathlib, re, os
A=argparse.ArgumentParser();A.add_argument('out',type=pathlib.Path);A.add_argument('--anchor-root',type=pathlib.Path,required=True);A.add_argument('--inputs',type=pathlib.Path,required=True)
A.add_argument('--binary',default='bin/portfolio',type=pathlib.Path);A.add_argument('--scorer',default='../frozen/bin/scorer',type=pathlib.Path)
A.add_argument('--seconds',type=float,default=.5);A.add_argument('--rounds',type=int,default=0);A.add_argument('--round',type=int,default=1)
a=A.parse_args()
a.out.mkdir(parents=True,exist_ok=False)
anchors=sorted(a.anchor_root.glob(f'R{a.round}_*_candidate.warm'))
cores=sorted(os.sched_getaffinity(0))
seed={1:15076213,2:21845899}[a.round]
def score(i,x):
 p=sp.run([a.scorer.resolve(),i,x],capture_output=True,text=True)
 m=re.search(r'^points: (.+)$',p.stdout,re.M)
 return float(m.group(1)) if m and p.returncode==0 else 0.
def run(z):
 idx,w=z; k=w.name.split('_')[1];inp=a.inputs/(k+'.in')
 initial=score(inp,w);rows=[];core=cores[idx%len(cores)]
 methods=[('pair','conflict'),('one','conflict'),('nodebt','conflict'),('pair','random'),('pair','weak')]
 if idx%2: methods=methods[::-1]
 for mode,guide in methods:
  x=a.out/f'{k}_{mode}_{guide}.out'
  with inp.open('rb') as f:
   r=sp.run(['taskset','-c',str(core),a.binary.resolve(),w,str(a.seconds),str(seed),str(a.rounds),mode,guide,'14'],stdin=f,capture_output=True,timeout=2.5)
  x.write_bytes(r.stdout)
  st=score(inp,x) if r.returncode==0 else 0.
  kv=dict(q.split('=',1) for q in r.stderr.decode('utf-8','replace').strip().splitlines()[-1].split() if '=' in q) if r.stderr else {}
  row=dict(case=k,mode=mode,guide=guide,anchor=initial,score=st,gain=st-initial,exit=r.returncode)
  row.update(kv);rows.append(row)
 return rows
rows=[]
with cf.ThreadPoolExecutor(max_workers=len(cores)) as ex:
 for r in ex.map(run,enumerate(anchors)):
  rows+=r
  print(r[0]['case'],[(x['mode'],x['guide'],round(x['gain'],8),x.get('rescued',''))for x in r],flush=True)
with (a.out/'runs.csv').open('w',newline='') as f:
 k=list(dict.fromkeys(q for r in rows for q in r))
 w=csv.DictWriter(f,k);w.writeheader();w.writerows(rows)
for mode,guide in [('pair','conflict'),('one','conflict'),('nodebt','conflict'),('pair','random'),('pair','weak')]:
 b=[x for x in rows if (x['mode'],x['guide'])==(mode,guide)]
 print(mode,guide,len(b),sum(x['gain']for x in b),sum(int(x.get('rescued','0'))for x in b),sum(int(x.get('crosswin','0'))for x in b))
