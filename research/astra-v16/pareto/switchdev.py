"""Offline additional time, historical anchors only. Inputs from V15a and V11 I."""
import sys,subprocess,resource,tempfile,hashlib,json,time
from pathlib import Path
exe,scorer,I,S,U,V=map(lambda s:Path(s).resolve(),sys.argv[1:])
def lim():resource.setrlimit(resource.RLIMIT_AS,(262144*1024,262144*1024))
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(file,anchor):
 start=time.monotonic()
 proc=subprocess.run([exe,anchor,'3.85'],input=file.read_bytes(),capture_output=True,timeout=4.3,preexec_fn=lim)
 w=time.monotonic()-start
 rec=dict(case=file.stem,sha256=digest(file),anchor_sha256=digest(anchor),status=proc.returncode,wall_s=round(w,6),stderr=proc.stderr.decode().strip())
 def score(p):
    s=subprocess.check_output([scorer,file,p],text=True)
    return float(s.split('points: ')[1])
 with tempfile.NamedTemporaryFile() as temp:
    temp.write(proc.stdout);temp.flush()
    v=score(anchor);q=score(temp.name)
    rec.update(old=v,new=q,delta=round(q-v,10),order=proc.stdout.decode().strip())
 print(json.dumps(rec),flush=True)
for i in (2,7,10,15,19):run(S/f'S03-{i:02}.in',V/f'S03-{i:02}.candidate.out')
for i in (2,3,12,18,21):run(I/f'V{i:03}.in',U/f'{i:03}.out')
