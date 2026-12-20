from pathlib import Path
import csv,sys,time,subprocess,resource,tempfile,hashlib,json
app,scorer,root=map(lambda x:Path(x).resolve(),sys.argv[1:4])
def limits():resource.setrlimit(resource.RLIMIT_AS,(268435456,268435456))
def take(p,mode):
 data=p.read_bytes()
 r={'case':p.stem,'sha256':hashlib.sha256(data).hexdigest(),'mode':mode,'status':'timeout','score':0}
 run=[app,str(mode)]
 if 'old' in sys.argv and not mode:run=[Path(sys.argv[sys.argv.index('old')+1]).resolve(),'1']
 if 'baseline' in sys.argv and not mode:run=[Path(sys.argv[sys.argv.index('baseline')+1]).resolve(),'4.12','15076213']
 start=time.monotonic()
 try:q=subprocess.run(run,input=data,capture_output=True,preexec_fn=limits,timeout=4.30)
 except subprocess.TimeoutExpired:r['wall']=time.monotonic()-start;return r
 r.update(status='exit'+str(q.returncode),wall=round(time.monotonic()-start,6),log=q.stderr.decode().strip())
 if q.returncode:return r
 with tempfile.NamedTemporaryFile()as f:
    f.write(q.stdout);f.flush()
    v=subprocess.run([scorer,p,f.name],text=True,capture_output=True)
    if v.returncode or 'points: ' not in v.stdout:r['status']='invalid'
    else:r.update(status='OK',score=float(v.stdout.split('points: ')[1]),order=q.stdout.decode().strip(),bill=int(v.stdout.split('cost: ')[1].split()[0]))
 return r
for p in sorted(root.glob('*.in')):
 for mode in ([1,0]if 'reverse' in sys.argv[4:]else[0,1]):
    print(json.dumps(take(p,mode)),flush=True)
