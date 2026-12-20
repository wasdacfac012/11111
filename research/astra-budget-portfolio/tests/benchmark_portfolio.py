"""Paired replay. Timed solvers see original input only, or an internal M04 output produced in the same timed run."""
import argparse, concurrent.futures as cf, csv, hashlib, os, re, signal, subprocess as sp, sys, time
from pathlib import Path
A=argparse.ArgumentParser()
A.add_argument('input_dir',type=Path);A.add_argument('dest',type=Path);A.add_argument('--bin',type=Path,required=True)
A.add_argument('--mode',choices=['prefix','primal-dual','primal-arc','primal-random','primal-solo','gap','macro','portfolio','transfer'],default='portfolio')
A.add_argument('--portfolio-mode',default='pair',choices=('pair','nodebt','one'));A.add_argument('--portfolio-guide',default='conflict',choices=('conflict','arc','random','weak'))
A.add_argument('--workers',type=int,default=3);A.add_argument('--rounds',type=int,choices=(1,2),default=2)
A.add_argument('--warm',type=float,default=2.95);A.add_argument('--fit',type=int,default=0)
A.add_argument('--cap',type=float,default=4.3);A.add_argument('--baseline-internal',type=float,default=4.14)
A.add_argument('--train',type=float,default=0.45);A.add_argument('--limit',type=int,default=0)
A.add_argument('--control',default='m04');A.add_argument('--compare',choices=['full','equal-warm'],default='full')
a=A.parse_args();a.bin=a.bin.resolve();a.input_dir=a.input_dir.resolve();a.dest=a.dest.resolve()
a.dest.mkdir(parents=True,exist_ok=False)
cases=sorted(a.input_dir.glob('*.in'));assert cases
if a.limit:cases=cases[:a.limit]
cpu=sorted(os.sched_getaffinity(0))[:a.workers];assert cpu
seeds=[15076213,21845899]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
with (a.dest/'input_sha256.txt').open('w') as f:
 for p in cases:f.write(f'{sha(p)}  {p.name}\n')
(a.dest/'config.txt').write_text(repr(a)+'\n'+repr(cpu)+'\n'+sys.version+'\n')
def execute(cmd,inp,out,err,until,core):
 if time.monotonic()>=until:return 'TIME',0,0,0
 start=time.monotonic()
 with open(inp,'rb') as f,open(out,'wb') as g,open(err,'wb') as h:
  pr=sp.Popen(['/usr/bin/taskset','-c',str(core),'/usr/bin/prlimit','--as=268435456:268435456','--']+list(map(str,cmd)),stdin=f,stdout=g,stderr=h,start_new_session=True)
  killed=False
  while True:
   try: pid,status,ru=os.wait4(pr.pid,os.WNOHANG)
   except InterruptedError:continue
   if pid:break
   if time.monotonic()>=until:
    try:os.killpg(pr.pid,signal.SIGKILL)
    except ProcessLookupError:pass
    pid,status,ru=os.wait4(pr.pid,0);killed=True;break
   time.sleep(.003)
  pr.returncode=os.waitstatus_to_exitcode(status)
 wall=time.monotonic()-start
 stderr=err.read_text(errors='replace')
 status=('TIME' if killed or start+wall>until else 'OK' if pr.returncode==0 else 'OOM' if 'bad_alloc' in stderr or 'Cannot allocate memory' in stderr else 'EXIT'+str(pr.returncode))
 return status,wall,ru.ru_utime+ru.ru_stime,ru.ru_maxrss
def verify(inp,out):
 x=sp.run([str(a.bin/'scorer'),str(inp),str(out)],capture_output=True,text=True,timeout=10)
 m=re.search(r'^points: (\d+\.\d+)$',x.stdout,re.M)
 return ('OK',float(m.group(1))) if x.returncode==0 and m and 'valid: yes' in x.stdout else ('INVALID',0.)
def run(p,r,v,core):
 seed=seeds[r-1];base=a.dest/f'R{r}_{p.stem}_{v}';out=base.with_suffix('.out');err=base.with_suffix('.err')
 start=time.monotonic();until=start+a.cap
 warmstatus='';warmscore='';solversec=0.;allcpu=0.;rss=0.;stage=base.with_suffix('.warm')
 if v=='control':
  cmd=[a.bin/a.control,a.baseline_internal if a.compare=='full' else a.warm,seed]
  st,solversec,allcpu,rss=execute(cmd,p,out,err,until,core)
 elif a.mode=='primal-solo':
  cmd=[a.bin/'primal','--guide','dual','--seconds',a.baseline_internal,'--train',a.train,'--seed',seed,'--verbose']
  st,solversec,allcpu,rss=execute(cmd,p,out,err,until,core)
 else:
  warmstatus,stagewall,c,mem=execute([a.bin/a.control,a.warm,seed],p,stage,base.with_suffix('.warmerr'),until,core);allcpu+=c;rss=max(rss,mem)
  if warmstatus=='OK':
   left=max(.001,min(a.baseline_internal-stagewall,until-time.monotonic()-.07))
   if a.mode=='prefix':
    cmd=[a.bin/'prefix',stage,left,'exactloss',a.fit,6,1,0]
   elif a.mode=='portfolio':
    cmd=[a.bin/'portfolio',stage,left,seed,0,a.portfolio_mode,a.portfolio_guide,14]
   elif a.mode=='transfer':
    cmd=[a.bin/'transfer',stage,left,seed]
   elif a.mode in ('gap','macro'):
    cmd=[a.bin/a.mode,stage,left,seed,0,1]
   else:
    cmd=[a.bin/'primal','--witness',stage,'--guide',{'primal-dual':'dual','primal-arc':'arc','primal-random':'none'}[a.mode],'--seconds',left,'--train',a.train,'--seed',seed,'--verbose']
   st,solversec,c2,mem2=execute(cmd,p,out,err,until,core);allcpu+=c2;rss=max(rss,mem2)
  else: st=warmstatus
 wall=time.monotonic()-start
 if st=='OK': st,score=verify(p,out)
 else: score=0.
 if warmstatus=='OK': warmstatus,warmscore=verify(p,stage)
 info={}
 if err.exists():
  for x in reversed(err.read_text(errors='replace').splitlines()):
   if 'root_ub=' in x or 'attempts=' in x or 'trials=' in x:
    info=dict(t.split('=',1) for t in x.split() if '=' in t);break
 return dict(round=r,seed=seed,case=p.stem,version=v,status=st,score=f'{score:.10f}',wall=f'{wall:.5f}',cpu=f'{allcpu:.5f}',rss_kib=rss,warm_status=warmstatus,warm_score=warmscore,stage2=f'{solversec:.5f}',root_ub=info.get('root_ub',''),nodes=info.get('nodes',''),details=' '.join(f'{k}={v}' for k,v in info.items()))
def worker(arg):
 idx,core,r=arg; rows=[]
 for j in range(idx,len(cases),len(cpu)):
  p=cases[j];order=['control','candidate'] if (j+r)%2 else ['candidate','control']
  for v in order:
   q=run(p,r,v,core);rows.append(q)
   with (a.dest/f'partial_R{r}_CPU{core}.csv').open('a',newline='') as f:
    cw=csv.DictWriter(f,list(q)); 
    if f.tell()==0:cw.writeheader()
    cw.writerow(q)
 return rows
rows=[]
for r in range(1,a.rounds+1):
 with cf.ThreadPoolExecutor(max_workers=len(cpu)) as ex:
  for result in ex.map(worker,[(i,c,r) for i,c in enumerate(cpu)]):rows+=result
 print('round',r,'complete',len(rows),flush=True)
rows.sort(key=lambda v:(v['round'],v['case'],v['version']))
with (a.dest/'runs.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
print('DONE',len(rows))
