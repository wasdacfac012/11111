import argparse,csv,subprocess as sp,os,sys,signal,hashlib,time,concurrent.futures as cf,re
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('inputs',type=Path);p.add_argument('dest',type=Path);p.add_argument('--bin',type=Path,required=True);p.add_argument('--arms',nargs='+',default=['m04','f15','tide']);p.add_argument('--workers',type=int,default=4);p.add_argument('--rounds',type=int,default=2);a=p.parse_args()
a.dest.mkdir(parents=True,exist_ok=False);a.bin=a.bin.resolve()
cases=sorted(a.inputs.glob('*.in'));cores=sorted(os.sched_getaffinity(0))[:a.workers]
a.dest.joinpath('input_sha256.txt').write_text(''.join(f'{hashlib.sha256(i.read_bytes()).hexdigest()} {i.name}\n' for i in cases))
def one(i,k,arm,seed,core):
 name=f'R{k}_{i.stem}_{arm}';o=a.dest/(name+'.out');e=a.dest/(name+'.err')
 with i.open('rb')as fi,o.open('wb')as fo,e.open('wb')as fe:
  s=time.monotonic()
  c=sp.Popen(['taskset','-c',str(core),'prlimit','--as=268435456:268435456','--',a.bin/('beacon' if arm=='sterile' else arm),'4.14',str(seed)]+(['sterile'] if arm=='sterile' else []),stdin=fi,stdout=fo,stderr=fe,start_new_session=True)
  killed=False
  while True:
   try:id,status,ru=os.wait4(c.pid,os.WNOHANG)
   except InterruptedError:continue
   if id:break
   if time.monotonic()-s>=4.30:
    try:os.killpg(c.pid,signal.SIGKILL)
    except ProcessLookupError:pass
    id,status,ru=os.wait4(c.pid,0);killed=True;break
   time.sleep(.003)
  wall=time.monotonic()-s;c.returncode=os.waitstatus_to_exitcode(status)
  kind='TIME' if killed or wall>4.30 else 'OK' if c.returncode==0 else 'OOM' if 'bad_alloc' in e.read_text(errors='replace') else ('EXIT'+str(c.returncode))
 sc=0.
 if kind=='OK':
   j=sp.run([a.bin/'scorer',i,o],capture_output=True,text=True,timeout=10)
   m=re.search(r'^points: ([0-9.]+)$',j.stdout,re.M)
   if j.returncode==0 and m:sc=float(m.group(1))
   else:kind='INVALID'
 return dict(case=i.stem,round=k,arm=arm,seed=seed,status=kind,score=f'{sc:.10f}',wall=f'{wall:.6f}',cpu=f'{ru.ru_utime+ru.ru_stime:.6f}',rss_kib=ru.ru_maxrss,stdout_sha256=hashlib.sha256(o.read_bytes()).hexdigest(),log=e.read_text(errors='replace').strip().split('\n')[-1])
def work(t):
 index,core,k0=t;R=[];seed=[15076213,21845899][k0-1]
 for j in range(index,len(cases),len(cores)):
  order=a.arms[j%len(a.arms):]+a.arms[:j%len(a.arms)]
  if k0==2:order=order[::-1]
  for arm in order:
   x=one(cases[j],k0,arm,seed,core);R.append(x)
   with (a.dest/f'partial_R{k0}_{core}.csv').open('a',newline='')as f:
    w=csv.DictWriter(f,list(x))
    if not f.tell():w.writeheader()
    w.writerow(x)
 return R
rows=[]
for k in range(1,a.rounds+1):
 with cf.ThreadPoolExecutor(max_workers=len(cores))as e:
  for x in e.map(work,[(j,c,k)for j,c in enumerate(cores)]):rows+=x
 print('round',k,'done',len(rows),flush=True)
with (a.dest/'runs.csv').open('w',newline='')as f:
 w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(sorted(rows,key=lambda r:(r['round'],r['case'],r['arm'])))
