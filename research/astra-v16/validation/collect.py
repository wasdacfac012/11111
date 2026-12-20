"""Compute archived certificate(s) offline. Never expose test feedback to either solver."""
import json,csv,hashlib,subprocess,sys,resource
from pathlib import Path
from decimal import Decimal as D
from concurrent.futures import ThreadPoolExecutor
base=Path(__file__).parent
panel=Path(sys.argv[1])
data=Path(sys.argv[2])
joint=Path(sys.argv[3]).resolve()
files=json.loads((panel/'meta.json').read_text())['names']
raw=panel/'certificates'
raw.mkdir(exist_ok=True)
rows=list(csv.DictReader((panel/'cases.csv').open()))
def single(item):
 i,r=item
 name=r['case'];src=data/(name+'.in')
 assert hashlib.sha256(src.read_bytes()).hexdigest()==files[name]
 stem=panel/'runs'/f'{i:03}-1-candidate.out'
 if D(r['candidate1'])==0:stem=panel/'runs'/f'{i:03}-1-baseline.out'
 opts=['10','24','0','0','40','1000000','1.6']
 cmd=[str(joint),str(stem)]+opts
 with src.open('rb')as fi:
  a=subprocess.run(['bash','-c','ulimit -v 262144;exec "$@"','runner',*cmd],stdin=fi,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
 (raw/f'{i:03}.log').write_text(' '.join(cmd[1:])+'\n'+a.stderr+a.stdout)
 b=a.stdout.split()
 if a.returncode or len(b)<19:
  print(name,'joint refused',a.returncode,flush=True)
  return dict(**r,upper='100',gap=D(100)-D(r['candidate']),cert='trivial')
 cap=min(D(b[17]),D(b[18]),D(100))
 assert cap>=max(D(r[x]) for x in ['candidate1','candidate2','baseline1','baseline2'])-D('0.000000000051')
 print(name,cap,flush=True)
 return dict(**r,upper=cap,gap=cap-D(r['candidate']),cert='AstraJoint')
with ThreadPoolExecutor(int(sys.argv[4]))as pool:result=list(pool.map(single,enumerate(rows)))
with (panel/'gaps.csv').open('w')as f:
 w=csv.DictWriter(f,result[0].keys());w.writeheader();w.writerows(result)
for g in sorted(set(x['case'].split('/')[0]for x in result)):
 print(g,*(sum(D(x[k])for x in result if x['case'].startswith(g+'/'))for k in ['baseline','candidate','upper','gap']))
