"""Fixed two-sweep comparison on available development tasks.
python3 development.py manifest_directory executable_directory scorer output_directory cpu_id
"""
import csv, hashlib, os, re, resource, subprocess, sys, time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
DATA,BIN,SCORER,OUT=map(Path,sys.argv[1:5])
OUT.mkdir(exist_ok=True)
os.sched_setaffinity(0,{int(sys.argv[5])})
cases=sorted({r['case']for r in csv.DictReader((ROOT/'audit.csv').open())})
manifest={r['case']:r for r in csv.DictReader((DATA/'manifest.csv').open())}
def reserve():
    resource.setrlimit(resource.RLIMIT_AS,(256*1024**2,)*2)
def run(t,c,exe,order):
    row=manifest[c]
    path=DATA/'inputs'/f'{c}.in'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==row['sha256']
    name=OUT/f'{c}.{exe}.{t}.out'
    status='ok';score=0.
    with path.open('rb')as inp,name.open('wb')as out,name.with_suffix('.log').open('wb')as log:
        begin=time.monotonic()
        p=subprocess.Popen([str((BIN/exe).resolve()),'3.70','110','1','0','2','0'],stdin=inp,stdout=out,stderr=log,preexec_fn=reserve)
        while True:
            ret=os.wait4(p.pid,os.WNOHANG)
            if ret[0]:break
            if time.monotonic()-begin>=4.3:
               status='timeout';p.kill();ret=os.wait4(p.pid,0);break
            time.sleep(.002)
        wall=time.monotonic()-begin
        rss=ret[2].ru_maxrss
        p.returncode=os.waitstatus_to_exitcode(ret[1])
        if status=='ok'and p.returncode:status='exit_'+str(p.returncode)
    if 'bad_alloc'in name.with_suffix('.log').read_text() or rss>256*1024:status='memory'
    if status=='ok':
        q=subprocess.run([str(SCORER.resolve()),str(path),str(name)],capture_output=True,text=True)
        m=re.search(r'points: ([0-9.]+)',q.stdout)
        if q.returncode or 'valid: yes'not in q.stdout or not m:status='invalid'
        else:score=float(m[1])
    return [c,row['type'],t,order,exe,status,'%.10f'%score,'%.6f'%wall,rss,hashlib.sha256(name.read_bytes()).hexdigest()]
with (OUT/'dev.csv').open('w')as f:
 w=csv.writer(f);w.writerow('case,type,round,order,method,status,score,wall,rss_kib,route_sha'.split(','))
 for t in (1,2):
    for c in cases:
      for order,exe in enumerate(('base','live')if t==1 else('live','base'),1):
         item=run(t,c,exe,order);w.writerow(item);f.flush();print(*item[:-1],flush=True)
