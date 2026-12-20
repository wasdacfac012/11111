from pathlib import Path
from decimal import Decimal as D
import subprocess as sp,sys,csv,resource,time
folder=Path(__file__).resolve().parent
exe=Path(sys.argv[1]).resolve();work=Path(sys.argv[2])
data=work/'I'/'inputs';scorer=work/'Astra_research/reproduce/local_scorer'
dest=folder/sys.argv[3];dest.mkdir(exist_ok=True)
def limit():
    resource.setrlimit(resource.RLIMIT_AS,(256*1024*1024,)*2)
with (dest/'results.csv').open('w')as f:
 w=csv.writer(f);w.writerow(['case','mode','width','score','status','wall','prior_first'])
 for r in csv.DictReader((folder/'../../pareto/chain_first.csv').open()):
    s=r['case']
    if s=='Total':continue
    src=data/(s+'.in')
    for m in sys.argv[4:]:
      a=dest/(s+'-'+m+'.out');b=a.with_suffix('.log')
      t=time.monotonic();z=D(0)
      try:
       with src.open() as inp,a.open('wb')as out,b.open('wb')as err:
        p=sp.run([exe,m,'450'],stdin=inp,stdout=out,stderr=err,timeout=4.30,preexec_fn=limit)
       status=str(p.returncode)
      except sp.TimeoutExpired:status='time'
      wall=time.monotonic()-t
      if wall>4.3:status='time'
      if status=='0':
       q=sp.run([scorer,src,a],text=True,capture_output=True)
       if q.returncode==0 and 'valid: yes' in q.stdout:
        z=D(q.stdout.split('points: ')[1].split()[0]);status='ok'
       else:status='invalid'
      w.writerow([s,m,450,z,status,round(wall,5),r['none']]);f.flush()
