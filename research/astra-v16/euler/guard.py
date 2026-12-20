from pathlib import Path
import csv,subprocess as s,sys,resource,time
base=Path('../../scratch');result=Path('guard');result.mkdir(exist_ok=True)
with open('guard.csv','w')as f:
 w=csv.writer(f);w.writerow(['id','type','code','status','score','ms','rss','log'])
 for k,x in enumerate(csv.DictReader(open(base/'I/manifest.csv'))):
    name=x['case'];p=base/'I/inputs'/(name+'.in')
    if k>=25 and x['type']!='open':continue
    q=result/(name+'.out');err=result/(name+'.err')
    t=time.monotonic();status='OK';score='0'
    with p.open()as fi,q.open('w')as out,err.open('w')as er:
      try:
       ret=s.run(['bash','-c','ulimit -v 262144;exec ../../scratch/eulerguard'],stdin=fi,stdout=out,stderr=er,timeout=4.3).returncode
      except s.TimeoutExpired:ret=-1;status='TIME'
    ms=(time.monotonic()-t)*1000
    if ms>4300:status='TIME'
    if ret or status!='OK':status='EXIT' if status=='OK'else status
    else:
      v=s.run([base/'Astra_research/reproduce/local_scorer',p,q],text=True,capture_output=True)
      if v.returncode:status='INVALID'
      else:score=v.stdout.split('points: ')[1].strip()
    w.writerow([name,x['type'],ret,status,score,round(ms,2),resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,err.read_text().strip()])
    f.flush()
