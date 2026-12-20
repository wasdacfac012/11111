from pathlib import Path
from decimal import Decimal
import subprocess as sp, zipfile, sys, csv, resource, time, hashlib
r=Path(sys.argv[1]).resolve()
base=r/'global/fresh'
ref={a['case']:a for a in csv.DictReader(open('fresh_base.csv'))}
def cap():
 resource.setrlimit(resource.RLIMIT_AS,(268435456,268435456))
with open('joined.csv','w') as table,zipfile.ZipFile('joined_routes.zip','w',zipfile.ZIP_DEFLATED) as z:
 w=csv.writer(table)
 w.writerow(['id','family','seed','sha256','status','baseline','initial','candidate','delta_initial','delta','graphs','nodes','updates','repairs','wall'])
 for key,d in ref.items():
    inp=base/(key+'.in');sol=inp.with_suffix('.joined');log=inp.with_suffix('.joinedlog')
    assert hashlib.sha256(inp.read_bytes()).hexdigest()==d['sha256']
    pts=initial=graphs=nodes=updates=repairs=0;status='timeout'
    start=time.monotonic()
    try:
      with inp.open('rb') as f:
       a=sp.run([r/'global/joined','3.90','15076213'],stdin=f,capture_output=True,timeout=4.30,preexec_fn=cap)
      dur=time.monotonic()-start
      sol.write_bytes(a.stdout);log.write_bytes(a.stderr)
      for p in [sol,log]:z.write(p,p.name)
      status=a.returncode
      if status==0 and dur<=4.30:
        initial,_,graphs,nodes,updates,_,repairs=a.stderr.decode().split()
        score=sp.run([r/'Astra_research/reproduce/local_scorer',inp,sol],text=True,capture_output=True)
        if score.returncode:status='invalid'
        else:pts=Decimal(score.stdout.split('points: ')[1])
      elif dur>4.30:status='timeout'
    except sp.TimeoutExpired:
      dur=time.monotonic()-start
    w.writerow([key,d['family'],15076213,d['sha256'],status,d['baseline'],initial,pts,pts-Decimal(initial),pts-Decimal(d['baseline']),graphs,nodes,updates,repairs,round(dur,6)]);table.flush()
