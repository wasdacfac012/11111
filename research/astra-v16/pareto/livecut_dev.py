from pathlib import Path
import sys,resource,subprocess,time,json,tempfile,csv,hashlib
app,scorer,I=map(lambda a:Path(a).resolve(),sys.argv[1:4])
def limit():resource.setrlimit(resource.RLIMIT_AS,(268435456,268435456))
for case in range(1,26):
    path=I/f'V{case:03}.in';data=path.read_bytes()
    for enabled in ([2] if 'guard' in sys.argv[4:] else [1,0] if 'reverse' in sys.argv[4:] else [0,1]):
        cmd=[app,str(enabled)]
        r={'case':path.stem,'sha256':hashlib.sha256(data).hexdigest(),'solver':['blocks','adaptive','guard'][enabled],'score':0.}
        start=time.monotonic()
        try:
            proc=subprocess.run(cmd,input=data,capture_output=True,timeout=4.30,preexec_fn=limit)
            r.update(wall=round(time.monotonic()-start,6),log=proc.stderr.decode().strip(),status='exit'+str(proc.returncode))
            if proc.returncode==0:
                with tempfile.NamedTemporaryFile()as f:
                    f.write(proc.stdout);f.flush()
                    response=subprocess.run([scorer,path,f.name],text=True,capture_output=True)
                    if response.returncode==0 and 'points: ' in response.stdout:r.update(status='OK',score=float(response.stdout.split('points: ')[1]),order=proc.stdout.decode().strip())
                    else:r['status']='invalid'
        except subprocess.TimeoutExpired:r.update(wall=time.monotonic()-start,status='timeout')
        print(json.dumps(r),flush=True)
