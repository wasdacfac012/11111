from pathlib import Path
import csv,hashlib,zipfile,subprocess as sp,sys,re
from decimal import Decimal as D
HERE=Path(__file__).resolve().parent
data,exe,folder=map(Path,sys.argv[1:4])
source=list(csv.DictReader((data/'manifest.csv').open()))
with (HERE/'starter.csv').open('w')as f,zipfile.ZipFile(HERE/'starter_routes.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
 w=csv.writer(f);w.writerow('case,type,status,score,internal_seconds,sha256'.split(','))
 for row in source:
    c=row['case'];out=folder/(c+'.out');log=out.with_suffix('.log')
    v,t=log.read_text().strip().split(',')
    z.write(out,out.name);z.write(log,log.name)
    status='no_solution';score=D(0)
    if D(v)>=0:
       inp=data/'inputs'/(c+'.in')
       assert hashlib.sha256(inp.read_bytes()).hexdigest()==row['sha256']
       result=sp.check_output([exe.resolve(),inp,out],text=True)
       assert 'valid: yes'in result
       score=D(re.search(r'points: ([0-9.]+)',result)[1]);assert abs(score-D(v))<D('1e-8');status='ok'
    w.writerow([c,row['type'],status,score,t,hashlib.sha256(out.read_bytes()).hexdigest()]);f.flush()
