import sys,csv,subprocess as sp,math,tempfile
from pathlib import Path
sys.path.insert(0,'phase12')
from small_exact import mk,exact,encode,score_order
from decimal import Decimal as D
def test(k,folder):
 p,w=mk(k);sol,perm,count=exact(p)
 ref=score_order(p,w,exact=True)
 path=Path(folder)/'ref.txt';path.write_text(' '.join(str(t+1)for t in w))
 r=sp.run(['phase15/bin/stitch',str(path),'1500','2.0','2'],input=encode(p),capture_output=True)
 assert r.returncode==0,(k,r.stderr)
 seq=[i-1 for i in map(int,r.stdout.split())]
 z=score_order(p,seq,exact=True)
 assert z['cost']<=p.budget and z['score']>=ref['score']-D('1e-25') and z['score']<=sol['score']+D('1e-25')
 return k,p.n,math.factorial(p.n),count,sol['score'],ref['score'],z['score'],int(z['score']==sol['score']),int(z['score']>ref['score'])
with tempfile.TemporaryDirectory() as f:data=[test(5143985+k,f)for k in range(168)]
with open('phase15/stitch/checked.csv','w')as f:
 w=csv.writer(f);w.writerow('seed n permutations legal optimum initial actual hit improve'.split());w.writerows(data)
print(len(data),sum(r[2]for r in data),sum(r[3]for r in data),sum(r[-2]for r in data),sum(r[-1]for r in data))
