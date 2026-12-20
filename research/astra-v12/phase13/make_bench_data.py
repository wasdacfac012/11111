#!/usr/bin/env python3
"""V13 narrow-chain STRATIFIED blind generator; hidden seed until freeze."""
from pathlib import Path
import os,csv,json,hashlib,secrets,argparse,importlib.util
import numpy as np
BASE=Path(__file__).resolve().parent
OLD=BASE.parent/'old'/'Astra_V11_samples.py'
spec=importlib.util.spec_from_file_location('oldgen',OLD)
mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
# The complete fixed design before the seed is revealed. Each k occurs 4 times.
# n, k, window, cross per task, tight-near-smith, headroom, equal fee ratio, reward mode
DESIGN=[
 (30, 2,'wide', 0.0, False,.30,False,'range'),
 (160,2,'medium',.14,False,.12,False,'spike'),
 (500,2,'full', .0, False,.25,False,'paired'),
 (500,2,'narrow',.8,True,.00005,False,'range'),
 (55, 3,'full', .0, True,.00005,False,'corr'),
 (240,3,'medium',.6,False,.18,False,'range'),
 (500,3,'wide',.1,False,.20,False,'spike'),
 (500,3,'narrow',2.0,True,.00001,False,'range'),
 (60, 4,'medium',.3,False,.15,True,'corr'),
 (180,4,'wide',1.5,False,.05,False,'corr'),
 (360,4,'narrow',.4,True,.00001,False,'paired'),
 (500,4,'medium',1.8,False,.30,True,'range'),
]
def generate_case(key,no,it):
 n,k,win,degree,tight,reserve,equal,reward=it
 case=f'C13-{no:02}'
 z=mod.rng(key,case)
 q=z.integers(0,100001,n,dtype=np.int64)
 tok=z.integers(1,50001,n,dtype=np.int64)
 fee=z.integers(1,10001,n,dtype=np.int64)
 pout=z.integers(1,10001,n,dtype=np.int64)
 if equal:tok=fee*4
 L=int(z.integers(1,200001))
 path=z.permutation(n)
 if tight:
  order=np.argsort(tok/fee,kind='stable')
  path=order[np.argsort(np.arange(n)+z.normal(0,max(.5,.007*n),n),kind='stable')]
 # Balanced random interleaving of k disjoint total-order lanes in the witness.
 lane=np.arange(n)%k;z.shuffle(lane)
 first={};last={};E=set()
 for i,h in enumerate(map(int,lane)):
  if h in last:E.add((last[h],i))
  else:first[h]=i
  last[h]=i
 # Plant cross edges consistent with witness; never target a lane root.
 # Consequently k graph roots are an antichain, while k chains cover all jobs.
 # By Dilworth width is EXACTLY k, not merely at most k.
 root=set(first.values());target=round(degree*n);cross=set()
 while len(cross)<target:
  i,j=sorted(map(int,z.integers(0,n,2)))
  if i!=j and j not in root and lane[i]!=lane[j]:cross.add((i,j))
 E|=cross
 edges=[(int(path[i]),int(path[j]))for i,j in sorted(E)];z.shuffle(edges)
 pos=np.arange(n)
 lo=np.zeros(n,dtype=np.int64);hi=np.full(n,n-1,dtype=np.int64)
 if win!='full':
  rad={'wide':round(.36*n),'medium':round(.24*n),'narrow':max(1,round(.025*n))}[win]
  lo[path]=np.maximum(0,pos-z.integers(max(1,rad//2),rad+1,n))
  hi[path]=np.minimum(n-1,pos+z.integers(max(1,rad//2),rad+1,n))
 data=np.column_stack([q,tok,fee,pout])
 fixed=L*int(fee.sum())+int(tok@pout)
 prod=np.outer(tok,fee)
 smith=fixed+int(np.tril(np.minimum(prod,prod.T),-1).sum())
 bill=fixed+int((np.cumsum(tok[path])-tok[path])@fee[path])
 B=bill+max(0,round(bill*reserve))
 if reward=='corr':
  g=z.integers(0,100001,(n,n),dtype=np.int32)
  r=(g//100).astype(np.int32)
 else:g,r=mod.matrices({'reward':reward,'group':'V1'},data,path,z)
 np.fill_diagonal(g,0);np.fill_diagonal(r,0)
 body=mod.encode(n,L,B,data,g,r,edges,lo,hi)
 witness=(' '.join(str(i+1)for i in path)+'\n').encode()
 meta=dict(case=case,group='v13-chain',slot=no,type=f'k{k}-{win}-'+('tight'if tight else'equal'if equal else'mixed'),
   n=n,m=len(edges),sha256=mod.digest(body),template=f'{no:02}',reward=reward,initial=L,budget=B,nominal=B,
   smith_cost=smith,witness_cost=bill,witness_sha256=mod.digest(witness),
   window_volume=int((hi-lo+1).sum()),complete_windows=int(((lo==0)&(hi==n-1)).sum()),
   role='blind-narrow-chain',chains_exact=k,cross_edges=len(cross),equal_ratio=equal,near_smith=tight)
 return body,witness,meta

def emit(dest,cases):
 if dest.exists():raise FileExistsError(dest)
 (dest/'inputs').mkdir(parents=True)
 (dest/'witnesses').mkdir()
 meta=[]
 for b,w,m in cases:
  (dest/'inputs'/f"{m['case']}.in").write_bytes(b)
  (dest/'witnesses'/f"{m['case']}.out").write_bytes(w)
  meta.append(m)
 with (dest/'manifest.csv').open('x',newline='') as f:
  wr=csv.DictWriter(f,list(meta[0]),lineterminator='\n');wr.writeheader();wr.writerows(meta)
 print(dest,len(meta),'manifest_sha256',mod.digest((dest/'manifest.csv').read_bytes()))

def main():
 p=argparse.ArgumentParser()
 p.add_argument('mode',choices=['commit','blind'])
 p.add_argument('--dest',type=Path)
 p.add_argument('--secret',type=Path,default=Path('/tmp/astra13_chain_blind_seed.bin'))
 p.add_argument('--freeze',type=Path,action='append')
 a=p.parse_args()
 if a.mode=='commit':
  with a.secret.open('xb')as f:f.write(secrets.token_bytes(32))
  h=mod.digest(a.secret.read_bytes())
  (BASE/'blind_seed_commit.txt').open('x').write('Seed commitment '+h+'\n')
  print('Seed commitment',h)
  return
 if not a.dest or not a.freeze or len(a.freeze)!=2:p.error('need --dest and TWO freeze records')
 if a.dest.exists():raise FileExistsError(a.dest)
 key=a.secret.read_bytes();F=[json.loads(f.read_text())for f in a.freeze]
 from benchmark import verify_frozen
 for f in F:
  verify_frozen(f)
  if mod.digest(key) not in f['seed_commitment']:raise RuntimeError('seed commitment mismatch')
  if not f['solvers'].get('candidate'):raise RuntimeError('missing frozen candidate')
 if F[0]['solvers']['candidate']!=F[1]['solvers']['candidate']:raise RuntimeError('different candidates')
 if F[0]['solvers']['baseline']==F[1]['solvers']['baseline']:raise RuntimeError('duplicate comparator')
 if len({(f['workers'],f['internal_time'],f['external_time'],tuple(f['fixed_seed_pair']))for f in F})!=1:raise RuntimeError('timing disagreement')
 emit(a.dest,[generate_case(key,i,d)for i,d in enumerate(DESIGN,1)])
 (a.dest/'blind_seed_revealed.txt').write_text(key.hex()+'\n')
 (a.dest/'freezes.json').write_text(json.dumps(F,indent=2)+'\n')
if __name__=='__main__':main()
