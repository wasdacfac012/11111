"""Generate tiny independent instances. Verify all terminal counts and best scores."""
from itertools import permutations
from random import Random
from pathlib import Path
import math,re,subprocess as sp,sys
def fmt(v):return f"{v//1000}.{v%1000:03d}"
def check(seed,exe):
  g=Random(932200+seed);n=3+seed%5;U=range(n)
  o=[g.randint(0,7000)for _ in U]
  p=[g.randint(1,600)for _ in U]
  if seed%4==0:o=[2*t for t in p]
  F=sum(o)+500*sum(p)
  def bill(w):
     t=0;v=F
     for j in w:v+=t*p[j];t+=o[j]
     return v
  B=bill(U)+g.randrange(200000)
  gain=[[g.randrange(100000)for _ in U]for _ in U]
  risk=[[g.randrange(1000)for _ in U]for _ in U]
  edges=[(i,j)for i in U for j in U if i<j and g.random()<.13]
  win=[(g.randrange(i+1),g.randrange(i,n)) if seed%3 else (0,n-1) for i in U]
  seq=[f"{n} 500 {B}"]+[f"50.000 {o[i]} {p[i]} 1" for i in U]
  for x in gain+risk:seq.append(' '.join(map(fmt,x)))
  seq.append(str(len(edges)));seq.extend(f"{i+1} {j+1}"for i,j in edges+win)
  content=('\n'.join(seq)+'\n').encode()
  result=sp.run([exe,'2.5'],input=content,capture_output=True)
  assert not result.returncode,(seed,result.stderr)
  d=result.stderr.decode();labels=d.strip().split()
  stats=dict(zip(labels[::2],labels[1::2]))
  out=tuple(int(x)-1 for x in result.stdout.split())
  tried=valid=0;chosen=-1.;best=-1.
  for w in permutations(U):
     tried+=1
     if any(w.index(x)>w.index(y)for x,y in edges):continue
     if any(not win[j][0]<=i<=win[j][1]for i,j in enumerate(w)):continue
     c=bill(w)
     if c>B:continue
     valid+=1
     a=50000*n+sum(gain[x][y]for x,y in zip(w,w[1:]))
     r=sum(risk[x][y]for x,y in zip(w,w[1:]))
     f=100*a/(50000*n+100000*(n-1))*math.exp(-c/B-r/500000)
     if w==out:chosen=f
     best=max(best,f)
  assert valid==int(stats['leaves']) and int(stats['queued'])==0 and abs(chosen-best)<1.e-9,(seed,stats,valid,best,chosen)
  return [1,tried,valid,int(stats['nodes']),int(stats['defects']),int(stats['augment'])]
r=[check(i,str(Path(sys.argv[1]).resolve()))for i in range(int(sys.argv[2]))]
print('cases orders feasible nodes defects augment')
print(*map(sum,zip(*r)))
