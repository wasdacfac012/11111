"""Summarize archived dev runs. Inputs are 18 V cases from the I development batch."""
from pathlib import Path
from decimal import Decimal as D
import csv,hashlib,re,statistics,subprocess as sp,sys,tempfile,zipfile
root=Path(__file__).resolve().parent
cases=sorted({r['case']for r in csv.DictReader((root/'audit.csv').open())})
data,exe=map(Path,sys.argv[1:3])
def readscore(path,name):
  p=sp.check_output([exe.resolve(),data/'inputs'/(name+'.in'),path],text=True)
  assert 'valid: yes'in p
  return D(re.search(r'points: ([0-9.]+)',p)[1])
def tables(folder):
  rows=list(csv.DictReader((root/'dev.csv').open()))
  assert len(rows)==4*len(cases)
  mem=0
  index={}
  for r in rows:
    path=folder/'paired'/f"{r['case']}.{r['method']}.{r['round']}.out"
    assert hashlib.sha256(path.read_bytes()).hexdigest()==r['route_sha']
    score=readscore(path,r['case']) if r['status']=='ok' else D(0)
    assert D(r['score'])==score
    mem=max(mem,int(r['rss_kib']))
    index[r['case'],r['method'],r['round']]=score
  with(root/'by_case.csv').open('w')as f:
    w=csv.writer(f)
    w.writerow('case,type,base1,live1,base2,live2,delta_1,delta_2,v15a,donor,donor_change,pack,pack_change'.split(','))
    for c in cases:
       v=next(x['type']for x in rows if x['case']==c)
       a,b,u,y=[index[c,m,r]for r in ('1','2')for m in ('base','live')]
       base,donor,pack=[readscore(folder/s/(c[1:]+'.out'),c)for s in ('anchors','donor','pack')]
       w.writerow([c,v,a,b,u,y,b-a,y-u,base,donor,donor-base,pack,pack-base])
  for r in ('1','2'):
    v=[z for z in rows if z['round']==r]
    print('round',r,*(sum(D(x['score'])for x in v if x['method']==m)for m in ('base','live')),sum(x['status']!='ok'for x in v))
  p=list(csv.DictReader((root/'by_case.csv').open()))
  print('peak_rss',mem)
  print('anchor',sum(D(r['v15a'])for r in p))
  for name in ('donor_change','pack_change'):
    v=[D(x[name])for x in p]
    print(name,sum(v),sum(x>0 for x in v))
with tempfile.TemporaryDirectory()as tmp:
  with zipfile.ZipFile(root/'development_routes.zip')as f:f.extractall(tmp)
  tables(Path(tmp))
