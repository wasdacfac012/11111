from pathlib import Path
import csv,sys,subprocess as sp,re,resource,zipfile,time
from decimal import Decimal as D
here=Path(__file__).resolve().parent
folder,work=map(Path,sys.argv[1:3])
def lim():resource.setrlimit(resource.RLIMIT_AS,(256*1024**2,)*2)
with (here/'entropy.csv').open('w') as f,zipfile.ZipFile(here/'entropy.zip','w',compression=8)as out:
 w=csv.writer(f);w.writerow('case mode rounds monotone tv score sweep delta status wall'.split())
 for m in ['single','fraction','local','prox']:
  for row in csv.DictReader((here/'sweep.csv').open()):
    s=row['case'];inp=work/'I'/'inputs'/(s+'.in');t=time.monotonic()
    try:
     run=sp.run([folder/m,'2','450'],stdin=inp.open(),capture_output=True,timeout=4.30,preexec_fn=lim)
     status='ok' if run.returncode==0 else 'exit'+str(run.returncode)
    except sp.TimeoutExpired:run=sp.CompletedProcess([],124,b'',b'');status='timeout'
    elapsed=time.monotonic()-t
    log=run.stderr.decode()
    temp=folder/(s+'.new.out');temp.write_bytes(run.stdout)
    q=sp.run([work/'Astra_research/reproduce/local_scorer',inp,temp],text=True,capture_output=True)
    val=D(0)
    if 'valid: yes'in q.stdout and status=='ok':val=D(q.stdout.split('points: ')[1].split()[0])
    elif status=='ok':status='invalid'
    tr=re.findall(r'relax=([^ ]+)',log);tv=re.findall(r'tv=([^ ]+)',log)
    good=all(float(b)<=float(a)+1.e-7 for j,(a,b)in enumerate(zip(tr,tr[1:])) if m!='prox'or j not in [2,5])
    w.writerow([s,m,len(tr)-1,good,tv[-1] if tv else '',val,row['sweep_score'],val-D(row['sweep_score']),status,elapsed]);f.flush()
    out.writestr(m+'/'+s+'.log',run.stderr);out.writestr(m+'/'+s+'.out',run.stdout)
