"""Independent enumeration for price and single-process integration."""
from pathlib import Path
import csv,sys,os,json,tempfile,math
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'phase12'))
from small_exact import mk,exact,encode
from benchmark import limited_run,save_csv,parse_output,score_order
cpu=min(os.sched_getaffinity(0))
rows=[]
with tempfile.TemporaryDirectory() as t:
 d=Path(t)
 for seed in range(278100,278226):
  p,w=mk(seed)
  if seed%9==0:
   p.win=[(0,p.n-1)]*p.n;p.edges=[]
   if seed%2==0:p.quality=[max(1,x//10) for x in p.quality]
  if seed%11==0:p.budget=10**15
  if seed%13==0:p.risk=[[0]*p.n for _ in w];p.gain=[[0]*p.n for _ in w]
  best,b,k=exact(p)
  (d/'in').write_bytes(encode(p))
  for name in ['price','tide']:
   out=d/'out';err=d/'err'
   s=limited_run([P/'bin'/name,'2'],d/'in',out,err,4.3,cpu);assert s['status']=='OK'
   value=score_order(p,parse_output(out),True)['score']
   f=json.loads(err.read_text().splitlines()[-1])
   assert f.get('global_exact',f.get('exact')) and value==best['score'],(seed,name,value,best,f)
   rows.append(dict(seed=seed,solver=name,perms=math.factorial(p.n),legal=k,truth=str(value),**f))
save_csv(P/'price_small.csv',rows)
print('PASS',len(rows),sum(x['perms'] for x in rows[::2]),sum(x['legal'] for x in rows[::2]))
