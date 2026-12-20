import itertools
from dev import *
outdir=P/'mesh_dev';outdir.mkdir(exist_ok=False)
def s03():
 for i in sorted(Path('phase15/s03').glob('S03-*.in')):
  w=Path('phase15/bench/dev/r1')/(i.stem+'.fused.out')
  meta=json.loads(w.with_suffix('.err').read_text().splitlines()[-1])
  if meta['width']>16 or meta['global_exact']:continue
  if 10<=meta['width']<=16:
   for group in ['historical','same']:
    if group=='historical':
     x=Path('upload15/Primal/formal_historical_S03_macro')/('R1_'+i.stem+'_control.out')
    else:
     x=outdir/(i.stem+'.new.out')
     log=limited_run(['phase14/bin/fused','4.05','21845899'],i,x,x.with_suffix('.err'),4.30,3)
     (outdir/(i.stem+'.new.json')).write_text(json.dumps(log))
     if log['status']!='OK':print('failed seed',i,log);continue
    yield group,i,w,x
def dev():
 for i in sorted(Path('phase12/dev/inputs').glob('*.in')):
  path=P/'cross_dev'/(i.stem+'.err')
  meta=json.loads(path.read_text().splitlines()[-1])
  if 10<=meta['k']<=16:
   w=Path('phase12/dev_baseline/r1')/(i.stem+'.baseline.out')
   x=Path('phase13/v47_vs_mixed_dev/r2')/(i.stem+'.baseline.out')
   yield 'dev',i,w,x
rs=[]
for group,i,w,x in itertools.chain(s03(),dev()):
 prob=read_problem(i);s=check(prob,w)[0];t=check(prob,x)[0];before=max(s,t)
 o=outdir/(i.stem+'.'+group+'.out');e=o.with_suffix('.err')
 r=limited_run([P/'mesh','3.8',w,x,'65536','0'],i,o,e,4.30,3)
 if r['status']=='OK':
  try:
   v=check(prob,o)[0];rec=json.loads(e.read_text().splitlines()[-1])
  except Exception:r['status']='INVALID';v=Decimal(0);rec={}
 else:v=Decimal(0);rec={}
 row=dict(group=group,case=i.stem,inp=i,sha_in=sha(i),a=w,b=x,sha_a=sha(w),sha_b=sha(x),base_a=s,base_b=t,delta=v-before,true_pts=v,out_hash=sha(o),**{k:v for k,v in r.items()if k!='score'},**rec)
 rs.append(row);print(group,i.stem,round(s,6),round(t,6),r['status'],round(row['delta'],8),rec.get('first_gain'),flush=True)
 with (outdir/'results.csv').open('w')as f:
  c=csv.DictWriter(f,list(dict.fromkeys(k for a in rs for k in a)));c.writeheader();c.writerows(rs)
