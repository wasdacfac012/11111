from pathlib import Path
import sys,csv,json,hashlib,time,os
from decimal import Decimal
P=Path(__file__).resolve().parent
ROOT=P.parent.parent
sys.path[:0]=[str(ROOT/'phase12'),str(ROOT/'phase14/fast')]
from benchmark import limited_run
from bench_roots import check,read_problem,sha
os.chdir(ROOT)
def go(solver,outdir,limit,cohort,extra=[]):
 outdir=P/outdir
 outdir.mkdir(exist_ok=False)
 rows=[]
 if cohort in ['s03','both','fused']:
  for i in sorted(Path('phase15/s03').glob('S03-*.in')):
   if cohort=='fused': w=Path('phase15/bench/dev/r1')/(i.stem+'.fused.out')
   else:w=Path('upload15/Primal/formal_historical_S03_macro')/('R1_'+i.stem+'_control.out')
   rows.append(('s03',i,w))
 if cohort in ['dev','both']:
  for i in sorted(Path('phase12/dev/inputs').glob('*.in')):
   rows.append(('dev',i,Path('phase12/dev_baseline/r1')/(i.stem+'.baseline.out')))
 results=[]
 for group,ins,w in rows:
  prob=read_problem(ins); b=check(prob,w);o=outdir/(ins.stem+'.out'); e=outdir/(ins.stem+'.err')
  r=limited_run([P/solver,limit,'15076213',w,*extra],ins,o,e,4.30,3)
  if r['status']=='OK':
   try:v=check(prob,o); rec=json.loads(e.read_text().splitlines()[-1])
   except Exception as er:r['status']='INVALID';v=(Decimal(0),0,0,0);rec={}
  else:v=(Decimal(0),0,0,0);rec={}
  t=dict(group=group,case=ins.stem,n=prob[0],instance=ins,instance_sha=sha(ins),warm=w,warm_sha=sha(w),out_sha=sha(o),seed=15076213,extra_limit=limit,before_pts=b[0],pts=v[0],delta=v[0]-b[0],bill=v[1],gain=v[2],risk=v[3],**{k:v for k,v in r.items()if k!='score'},**rec)
  results.append(t);print(ins.stem,r['status'],round(float(t['delta']),9),rec.get('wins'),rec.get('calls'),rec.get('max_move'),flush=True)
  with (outdir/'results.csv').open('w',newline='')as f:
   c=csv.DictWriter(f,list(dict.fromkeys(k for a in results for k in a)));c.writeheader();c.writerows(results)
 for group in ['s03','dev']:
  rs=[r for r in results if r['group']==group]
  if rs:print(group,'N',len(rs),'wins',sum(r['delta']>0 for r in rs),'sum',sum(r['delta'] for r in rs),'fail',sum(r['status']!='OK' for r in rs),'peak',max(r['rss_kib'] for r in rs),'longest',max(r['wall_s']for r in rs),flush=True)
if __name__=='__main__':go(*sys.argv[1:5],sys.argv[5:])
