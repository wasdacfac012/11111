#!/usr/bin/env python3
"""Frozen V13 development validation/ablation; separate from independent agent6 blind."""
from pathlib import Path
import sys
P13=Path(__file__).resolve().parent
sys.path.insert(0,str(P13.parent/'phase12'))
from benchmark import *
from chain_bench import gen,integer_gain_oracle,encode
from collections import Counter
import statistics
DEST=P13/'chain_resource_dev'
A=['v12','resource','seed','single','full']
B=['v12','full']
def worker(arg):
 cpu,jobs=arg;rows=[]
 for rnd,f,meta,modes in jobs:
  folder=DEST/f'r{rnd}';folder.mkdir(exist_ok=True)
  if rnd==2:modes=modes[::-1]
  for mode in modes:
   out=folder/f'{f.stem}.{mode}.out';err=out.with_suffix('.err')
   cmd=[str(BASE/'bin'/'chain_exact'),'3.65','affine'] if mode=='v12' else [str(P13/'bin'/'chain_resource'),'3.65','affine',mode]
   st=limited_run(cmd,f,str(out),str(err),4.3,cpu);d={}
   try:d=json.loads(err.read_text())
   except Exception:pass
   p=read_problem(str(f))
   if st['status']=='OK':
    st.update(validator(f,out,str(BASE/'bin'/'scorer')))
    if st['status']=='OK':
      z=score_order(p,parse_output(out),True)['score'];st['decimal_score']=str(z)
      if d:
       with localcontext()as c:
        c.prec=70;lo=Decimal(d['raw_lo'])*100/Decimal(d['raw_scale'])/d['normalizer'];hi=Decimal(d['raw_upper'])*100/Decimal(d['raw_scale'])/d['normalizer']
        assert lo<=z<=hi,(f,mode,lo,z,hi)
      if meta.get('oracle_gain') is not None and d.get('global_exact'):
        assert st['gain_milli']==meta['oracle_gain'],(f,mode,st,meta)
   row=dict(case=f.stem,round=rnd,mode=mode,affinity=cpu,**meta,**st,**{f'cert_{k}':v for k,v in d.items()})
   rows.append(row)
   print(rnd,meta['role'],f.stem,mode,st['status'],d.get('proof'),st['wall_s'],d.get('expanded_labels'),st['score'],d.get('score_upper'),flush=True)
 return rows

def main():
 DEST.mkdir(exist_ok=True);(DEST/'inputs').mkdir(exist_ok=True)
 # Old development ablation; frozen source, no parameter selection afterward.
 old=[]
 for f in sorted((BASE/'chain_exact_bench'/'inputs').glob('*.in')):
    if f.name[:3] in ('C03','C04','C05','C09','C10','C11'):
      p=read_problem(str(f));old.append((f,dict(role='prior_ablation',n=p.n,kind=f.stem.split('_')[-1],window_width=-1,generator_chains=-1,oracle_gain=None,oracle_states=None,sha256=sha(f)),A))
 # New independent development seeds chosen after freeze (not the formal blind
 # sample). Include radix-overflow narrow-chain progress tuples.
 defs=[(100,3,100,'normal'),(200,4,20,'tight'),(500,3,8,'tight'),(500,3,25,'tight'),(500,3,70,'normal'),(500,3,500,'normal'),(500,4,8,'tight'),(500,4,14,'corr'),(500,5,6,'cross'),(500,6,4,'tight'),(500,8,4,'corr'),(500,12,2,'flat0')]
 new=[]
 for i,(n,k,w,kind) in enumerate(defs):
   p,ch,seq=gen(20261220500+i,n,k,w,kind)
   f=DEST/'inputs'/f'R{i:02}_{n}_{k}_{kind}.in';f.write_bytes(encode(p))
   og,osz=integer_gain_oracle(p,ch)if kind=='flat0'else(None,None)
   if og is not None:print('independent integer oracle',f.stem,og,osz,flush=True)
   meta=dict(role='new_development',n=n,kind=kind,window_width=w,generator_chains=k,oracle_gain=og,oracle_states=osz,sha256=sha(f));new.append((f,meta,B))
 cpus=sorted(os.sched_getaffinity(0))[:2];rows=[]
 for rnd in (1,2):
   tasks=[(rnd,f,m,modes)for f,m,modes in old+new]
   with ProcessPoolExecutor(max_workers=len(cpus))as ex:
     for rs in ex.map(worker,[(cpu,tasks[i::len(cpus)])for i,cpu in enumerate(cpus)]):rows+=rs
   save_csv(DEST/'runs.csv',rows)
 for r in rows:
  if r['status']=='OK' and r.get('cert_global_exact'):
   for z in rows:
    if z['case']==r['case']and z['status']=='OK':assert Decimal(z['decimal_score'])<=Decimal(r['decimal_score']),(r,z)
 for role in ('prior_ablation','new_development'):
  for mode in A:
   a=[r for r in rows if r['role']==role and r['mode']==mode]
   if not a:continue
   print(role,mode,len(a),dict(Counter(r['status']for r in a)),dict(Counter(r.get('cert_proof','missing')for r in a)),'expanded',sum(r.get('cert_expanded_labels',0)for r in a),'peakRSS',max(r['rss_kib']for r in a),'score_sum',sum(r['score']for r in a))
if __name__=='__main__':main()
