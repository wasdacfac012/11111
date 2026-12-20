"""Fixed work or timed comparison of the two chain estimators."""
from pathlib import Path
import os,json,sys,resource,subprocess,time,tempfile
exe,scorer,I=map(lambda x:Path(x).resolve(),sys.argv[1:4])
modes=list(map(int,os.getenv('CHAIN_MODES','0,1,2').split(',')))
def limit():resource.setrlimit(resource.RLIMIT_AS,(268435456,268435456))
for i in [1,6,15,20,25,54,72]:
    path=I/('V%03d.in'%i)
    if not path.is_file():continue
    inp=path.read_bytes()
    for j in modes:
        cmd=[exe,'auto','4.04','14035119',str(j),*sys.argv[4:]]
        r={'case':path.stem,'solver':['none','quadratic','allmasks'][j],'score':0.}
        start=time.monotonic()
        try:
            proc=subprocess.run(cmd,input=inp,capture_output=True,timeout=4.30,preexec_fn=limit)
            r.update(wall=time.monotonic()-start,log=proc.stderr.decode().strip(),status='exit'+str(proc.returncode))
            if proc.returncode==0:
                with tempfile.NamedTemporaryFile()as f:
                    f.write(proc.stdout);f.flush()
                    response=subprocess.run([scorer,path,f.name],text=True,capture_output=True)
                    if response.returncode==0 and 'points: ' in response.stdout:r.update(status='OK',score=float(response.stdout.split('points: ')[1]),order=proc.stdout.decode().strip())
                    else:r['status']='invalid'
        except subprocess.TimeoutExpired:r.update(wall=time.monotonic()-start,status='timeout')
        print(json.dumps(r),flush=True)
