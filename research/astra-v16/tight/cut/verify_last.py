"""Verify additional development archives and direct search outputs."""
import csv,hashlib,sys,tempfile,subprocess as sp,re,zipfile
from pathlib import Path
from decimal import Decimal as D
HERE=Path(__file__).resolve().parent
data,exe=map(Path,sys.argv[1:3])
def readscore(path,name):
 q=sp.check_output([exe.resolve(),data/'inputs'/(name+'.in'),path],text=True)
 assert 'valid: yes'in q
 return D(re.search(r'points: ([0-9.]+)',q)[1])
with (HERE/'direct.csv').open('w')as out:
 w=csv.writer(out)
 for i,p in enumerate(sorted((HERE/'direct').glob('*.out'))):
    s=readscore(p,'V'+p.stem)
    r=p.with_suffix('.log').read_text().split()
    label=r[0::2];values=r[1::2]
    if i==0:w.writerow(['case',*label,'rescore'])
    assert abs(s-D(values[label.index('score')]))<D('1e-8')
    w.writerow(['V'+p.stem,*values,s])
with tempfile.TemporaryDirectory()as x:
 root=Path(x)
 with zipfile.ZipFile(HERE/'guard_routes.zip')as z:z.extractall(root)
 rows=list(csv.DictReader((HERE/'guard.csv').open()))
 for item in rows:
    name=item['case'];p=root/(name+'.'+item['method']+'.'+item['round']+'.out')
    assert hashlib.sha256(p.read_bytes()).hexdigest()==item['route_sha']
    assert readscore(p,name)==D(item['score'])
 print('guard rescored',len(rows),'direct rescored',i+1,'deviations 0')
