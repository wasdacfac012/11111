"""Brute-force full exact reference for the supplied direct prefix solver."""
import argparse, os, subprocess as sp, sys, math, itertools as it
from random import Random
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('executable',type=Path);p.add_argument('--count',type=int,default=120);p.add_argument('--seed',type=int,default=10540667317);p.add_argument('--audit',action='store_true');a=p.parse_args()
z=Random(a.seed);perm=valid=better=nodes=bp=up=0
winner_counts=[0,0,0]
for c in range(a.count):
 n=2+c%7; ids=range(n); planted=z.sample(list(ids),n);rank={i:t for t,i in enumerate(planted)}
 initial=z.randrange(1,250); q=[z.randrange(100001) for i in ids]
 if c%17==0:q=[0]*n
 o=[z.randrange(0 if c%3 else 1,600) for i in ids]; pin=[z.randrange(1,120) for i in ids]; pout=[z.randrange(1,150) for i in ids]
 if c%5==0:o=[2*v for v in pin]
 if c%13==0:o=[0]*n
 g=[[z.randrange(100001) if i!=j else 0 for j in ids] for i in ids]
 if c%19==0:g=[[0]*n for i in ids]
 r=[[z.randrange(1001) if i!=j else 0 for j in ids] for i in ids]
 ed=[(i,j) for i in ids for j in ids if rank[i]<rank[j] and z.random()<[0.,.13,.45][c%3]]
 lo=[0 if c%4==0 else z.randint(0,rank[i]) for i in ids];hi=[n-1 if c%4==0 else z.randint(rank[i],n-1) for i in ids]
 def bill(x):
  s=initial;b=0
  for i in x:b+=s*pin[i]+o[i]*pout[i];s+=o[i]
  return b
 B=bill(planted)+[0,7,30000,250000][c%4]
 def score(x):
  xg=sum(q)+sum(g[i][j] for i,j in zip(x,x[1:]));xr=sum(r[i][j] for i,j in zip(x,x[1:]))
  return 100*xg/(sum(q)+100000*(n-1))*math.exp(-bill(x)/B-xr/500000)
 def checks(x):
  if len(x)!=n or set(x)!=set(ids):return False
  d={i:t for t,i in enumerate(x)}
  return all(lo[i]<=d[i]<=hi[i] for i in ids) and all(d[i]<d[j] for i,j in ed) and bill(x)<=B
 def fmt(x):return f'{x//1000}.{x%1000:03}'
 body='\n'.join([f'{n} {initial} {B}']+[f'{fmt(q[i])} {o[i]} {pin[i]} {pout[i]}' for i in ids]+[' '.join(map(fmt,row)) for row in g+r]+[str(len(ed))]+[f'{i+1} {j+1}' for i,j in ed+list(zip(lo,hi))])+'\n'
 best=-1
 for x in it.permutations(ids):
  perm+=1
  if checks(x):valid+=1;best=max(best,score(x))
 better+=best>score(planted)+5e-11
 for k, (fit, eta) in enumerate(((0,1),(4,1),(3,4))):
  run=sp.run([str(a.executable.resolve()),'none','30','bnb',str(fit),'0',str(eta),str(int(a.audit))],input=body,text=True,capture_output=True,timeout=32)
  if run.returncode:raise AssertionError((c,k,run.returncode,run.stderr,body))
  x=tuple(int(t)-1 for t in run.stdout.split())
  if not checks(x) or abs(best-score(x))>5e-10:raise AssertionError((c,k,best,score(x) if checks(x) else 'invalid',x,run.stderr,body))
  line=run.stderr.strip().splitlines()[-1]
  fields=dict(t.split('=') for t in line.split() if '=' in t)
  assert float(fields['root_ub'])>=best-5e-10,(c,k,best,fields)
  winner_counts[k]+=1; nodes+=int(fields['nodes']);bp+=int(fields['budget_cuts']);up+=int(fields['ub_cuts'])
print(f'PASS cases={a.count} seed={a.seed} permutations={perm} feasible={valid} planted_suboptimal={better} variants={winner_counts} nodes={nodes} budget_cuts={bp} upper_cuts={up}')
