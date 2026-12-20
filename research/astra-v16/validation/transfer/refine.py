"""Budget-price sweep after scoring. Never read during timed runs."""
from pathlib import Path
import sys,csv,json,subprocess,hashlib
from decimal import Decimal as D
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).parent
panel=root/sys.argv[1]
log=panel/'price'
log.mkdir(exist_ok=True)
base=Path(sys.argv[2])
binary=Path(sys.argv[3])
r=list(csv.DictReader((panel/'cases.csv').open()))
data=list(csv.DictReader((panel/'runs.csv').open()))
manifest=json.loads((panel/'meta.json').read_text())['names']
def single(row):
 k,x=row;name=x['case'];score=max(D(x[a])for a in ['baseline1','baseline2','candidate1','candidate2'])
 src=base/(name+'.in')
 assert hashlib.sha256(src.read_bytes()).hexdigest()==manifest[name]
 t=max((v for v in data if v['case']==name),key=lambda v:D(v['points']))
 a=panel/'runs'/('%03d-%s-%s.out'%(k,t['round'],t['version']))
 z=D(100);d=0
 for mu in [1,3,12,48]:
   if score==0:break
   if mu>1 and D(t['cost'])<D(src.open().readline().split()[2])*D('.975'):break
   args=[str(binary),str(a),'14','36','0','0','52',str(1000000*mu),'2.35']
   with src.open() as fp:
    p=subprocess.run(['bash','-c','ulimit -v 262144;exec "$@"','solver',*args],stdin=fp,capture_output=True,text=True)
   (log/f'{k:03}-{mu}.txt').write_text(' '.join(args)+'\n'+p.stderr+p.stdout)
   v=p.stdout.split()
   if p.returncode or len(v)<19:continue
   h=min(D(v[17]),D(v[18]))
   assert h>=score-D('5.1e-11')
   if h<z:z=h;d=mu
   elif mu>1:break
 print(name,z,d,flush=True)
 return dict(case=name,pricebound=z,multiplier=d)
with ThreadPoolExecutor(2) as pool:
 out=list(pool.map(single,enumerate(r)))
with (panel/'price.csv').open('w')as f:
 w=csv.DictWriter(f,out[0].keys());w.writeheader();w.writerows(out)
