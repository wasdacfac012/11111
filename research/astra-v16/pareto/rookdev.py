"""Development diagnostics only. One input per subprocess. Timeouts score zero."""
from pathlib import Path
import os,resource, time, sys, csv, hashlib, tempfile, json, subprocess
scorer,I,tmp,extra=map(lambda p:Path(p).resolve(),sys.argv[1:5])
tmp.mkdir(exist_ok=True)
paths=[I/('V%03d.in'%i) for i in map(int,os.getenv("ROOK_IDS","2,3,12,18,21,58,59").split(","))]+sorted(extra.glob('*.in'))
def limit():resource.setrlimit(resource.RLIMIT_AS,(268435456,268435456))
seed=14035119
def take(p,exe):
    data=p.read_bytes()
    r={'case':p.stem,'sha256':hashlib.sha256(data).hexdigest(),'solver':exe.name,'seed':seed}
    output=tmp/(p.stem+'.'+exe.name+'.out')
    cpu=resource.getrusage(resource.RUSAGE_CHILDREN)
    start=time.monotonic()
    try:
        proc=subprocess.run([exe,'auto','4.04',str(seed)],input=data,capture_output=True,timeout=4.30,preexec_fn=limit)
        r.update(status='OK' if proc.returncode==0 else 'exit'+str(proc.returncode),log=proc.stderr.decode().strip())
    except subprocess.TimeoutExpired:
        r.update(status='timeout')
    c=resource.getrusage(resource.RUSAGE_CHILDREN)
    r.update(wall=round(time.monotonic()-start,6),cpu=round(c.ru_utime-cpu.ru_utime+c.ru_stime-cpu.ru_stime,6),score=0.0)
    if r['status']=='OK':
        output.write_bytes(proc.stdout)
        t=subprocess.run([scorer,p,output],capture_output=True,text=True)
        if t.returncode==0 and 'points: ' in t.stdout:r.update(score=float(t.stdout.split('points: ')[1]),order=proc.stdout.decode().strip())
        else:r['status']='invalid'
    print(json.dumps(r),flush=True)
for p in paths:
    for exe in sys.argv[5:]:take(p,Path(exe).resolve())
