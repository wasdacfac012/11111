from pathlib import Path
import subprocess,csv,resource
R=Path(__file__).resolve().parent.parent
B=R/'phase13/bin/conditional_graph'
H='case status n witness root threshold arc0 arc_forced arc_rank slot0 slot_forced rank0 rank_static rank_full legal better force_time time diagnostic'.split()
def one(p,a,limit):
 with p.open('rb') as f:
  try:q=subprocess.run(['taskset','-c','8',str(B),str(a)],stdin=f,text=True,capture_output=True,timeout=limit,preexec_fn=lambda:resource.setrlimit(resource.RLIMIT_AS,(256*1024**2,256*1024**2)))
  except subprocess.TimeoutExpired:return [p.stem,'TIMEOUT']+['']*17
 x=q.stdout.strip().split(',')
 return [p.stem,'OK' if q.returncode==0 else f'FAIL{q.returncode}']+(x if len(x)==16 else ['']*16)+[q.stderr]
for kind,ps in [('small',sorted((R/'phase12/small_exact/inputs').glob('*.in'))),('dev',sorted((R/'phase12/dev/inputs').glob('*.in')))]:
 with (R/f'phase13/conditional_graph_{kind}.csv').open('w') as f:
  w=csv.writer(f);w.writerow(H)
  for p in ps:
   a='-' if kind=='small' else R/'phase12/dev_baseline/r1'/(p.stem+'.baseline.out')
   z=one(p,a,12);w.writerow(z);f.flush()
   if z[1]!='OK' or kind=='dev':print(*z[:18],flush=True)
