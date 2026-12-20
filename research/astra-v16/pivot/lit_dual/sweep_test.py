from pathlib import Path
import csv,sys,subprocess as sp,re,resource,zipfile
from decimal import Decimal as D
here=Path(__file__).resolve().parent
exe,work=map(Path,sys.argv[1:3])
def lim():resource.setrlimit(resource.RLIMIT_AS,(256*1024**2,)*2)
other=here/'../bridge/dev'
with (here/'sweep.csv').open('w') as f,zipfile.ZipFile(here/'sweep.zip','w',compression=8)as out:
 w=csv.writer(f);w.writerow('case rounds old_dual last_dual old_tv last_tv old_score sweep_score delta prior_first'.split())
 for row in csv.DictReader((other/'results.csv').open()):
    if row['mode']!='2':continue
    s=row['case'];inp=work/'I'/'inputs'/(s+'.in')
    run=sp.run([exe.resolve(),'2','450'],stdin=inp.open(),capture_output=True,timeout=4.30,preexec_fn=lim,check=True)
    log=run.stderr.decode()
    temp=exe.resolve().parent/(s+'.sweep.out');temp.write_bytes(run.stdout)
    q=sp.check_output([work/'Astra_research/reproduce/local_scorer',inp,temp],text=True)
    assert 'valid: yes'in q
    val=D(q.split('points: ')[1].split()[0])
    trace=re.findall(r'relax=([^ ]+) tv=([^ ]+)',log)
    old=re.findall(r'relax=([^ ]+) tv=([^ ]+)',(other/(s+'-2.log')).read_text())
    assert all(float(b[0])<=float(a[0])+1.e-8 for a,b in zip(trace,trace[1:]))
    w.writerow([s,len(trace)-1,old[-1][0],trace[-1][0],old[-1][1],trace[-1][1],row['score'],val,val-D(row['score']),row['prior_first']]);f.flush()
    out.writestr(s+'.log',run.stderr);out.writestr(s+'.out',run.stdout)
