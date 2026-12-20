from pathlib import Path
import subprocess,resource,sys,time,csv,hashlib,json,tempfile
def cap():resource.setrlimit(resource.RLIMIT_AS,(268435456,268435456))
app,scorer,I=map(lambda p:Path(p).resolve(),sys.argv[1:4])
def run(path,mode):
 data=path.read_bytes();r=dict(case=path.stem,mode=mode,score=0,sha256=hashlib.sha256(data).hexdigest())
 start=time.monotonic()
 try:
    a=subprocess.run([app,str(mode)],input=data,capture_output=True,timeout=4.30,preexec_fn=cap)
    r.update(status='exit'+str(a.returncode),wall=round(time.monotonic()-start,6),log=a.stderr.decode().strip())
 except subprocess.TimeoutExpired:r.update(status='timeout',wall=time.monotonic()-start);return r
 if a.returncode:return r
 with tempfile.NamedTemporaryFile()as f:
    f.write(a.stdout);f.flush()
    z=subprocess.run([scorer,path,f.name],text=True,capture_output=True)
    if z.returncode:r['status']='invalid'
    else:r.update(status='OK',order=a.stdout.decode().strip(),score=float(z.stdout.split('points: ')[1]),cost=int(z.stdout.split('cost: ')[1].split()[0]))
 return r
for i in (1,6,15,20,25,54,72):
 for m in ([4,3,2] if 'reverse' in sys.argv else [2,3,4]):
    r=run(I/f'V{i:03}.in',m);print(json.dumps(r),flush=True)
