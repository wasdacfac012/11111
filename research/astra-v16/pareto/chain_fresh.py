"""Ten development inputs, two fresh public seeds, fixed-work order reversal."""
import os,sys,csv,resource,subprocess,json,time,tempfile,hashlib
from pathlib import Path
root,out,exe=map(lambda x:Path(x).resolve(),sys.argv[1:4])
out.mkdir(exist_ok=True);os.chdir(root)
sys.path.insert(0,str(root));import generate
def limit():resource.setrlimit(resource.RLIMIT_AS,(268435456,268435456))
for k,seed in enumerate([140662311,582040615]):
 for row in csv.DictReader(open('profiles.csv')):
    if row['family']!='chains':continue
    path=out/f"M{k}_{int(row['point']):02d}.in"
    generate.build(row,seed,path);data=path.read_bytes()
    for j in ([0,1]if not k else [1,0]):
       r=dict(case=path.stem,seed=seed,sha256=hashlib.sha256(data).hexdigest(),n=int(row['n']),mode=j,score=0.)
       start=time.monotonic()
       try:
          z=subprocess.run([exe,'auto','4.04','14035119',str(j),'450'],input=data,capture_output=True,preexec_fn=limit,timeout=4.3)
          r.update(wall=time.monotonic()-start,log=z.stderr.decode().strip(),status='exit'+str(z.returncode))
          if z.returncode==0:
             with tempfile.NamedTemporaryFile() as p:
                p.write(z.stdout);p.flush()
                q=subprocess.run([root/'local_scorer',path,p.name],capture_output=True,text=True)
                if q.returncode==0 and 'points: ' in q.stdout:r.update(status='OK',score=float(q.stdout.split('points: ')[1]),order=z.stdout.decode().strip())
                else:r['status']='invalid'
       except subprocess.TimeoutExpired:r.update(wall=time.monotonic()-start,status='timeout')
       print(json.dumps(r),flush=True)
