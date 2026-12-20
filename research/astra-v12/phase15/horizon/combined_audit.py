import sys,math,csv,subprocess as sp
from pathlib import Path
sys.path.insert(0, 'phase12')
from small_exact import mk,encode,exact,score_order
from itertools import permutations
def run(seed):
 p,w=mk(seed);fmt=encode(p);best,bp,num=exact(p)
 r=sp.run(['phase15/bin/survival','0.6','15076213'],input=fmt,capture_output=True)
 val=0
 if not r.returncode:
  seq=tuple(x-1 for x in map(int,r.stdout.split()))
  q=score_order(p,seq,exact=True)
  assert q['cost']<=p.budget
  val=float(q['score']);assert val<=float(best['score'])+1e-10
 found=bool(not r.returncode and abs(val-float(best['score']))<1e-10)
 return seed,p.n,math.factorial(p.n),num,r.returncode,float(best['score']),val,int(found)
rows=[run(5089950+i) for i in range(126)]
with open('phase15/horizon/combined_small.csv','w')as f:
 w=csv.writer(f);w.writerow(['seed','n','permutations','legal','exit','opt','actual','hit']);w.writerows(rows)
print(len(rows),sum(x[2]for x in rows),sum(x[3]for x in rows),sum(x[4]==0 for x in rows),sum(x[-1]for x in rows))
