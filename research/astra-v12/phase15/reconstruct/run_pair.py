import os, subprocess as sp,json,csv,hashlib,resource,pathlib,time,sys
from decimal import Decimal as D
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
os.chdir(ROOT)
src=ROOT/'phase14/bin/pair'
rows=list(csv.DictReader((HERE/'s03_915_cases.csv').open()))
def child():
 resource.setrlimit(resource.RLIMIT_AS,(256*1024*1024,)*2)
out=[];total=D(0)
for r in rows:
 key=r['case']
 orig=ROOT/'phase15/s03'/(key+'.in')
 warm=ROOT/'upload15/Primal/formal_historical_S03_macro'/('R1_'+key+'_control.out')
 assert hashlib.sha256(orig.read_bytes()).hexdigest()==r['input_sha256']
 h=time.perf_counter()
 run=sp.run([str(src),str(warm), '400','2.65'],stdin=orig.open('rb'),capture_output=True,preexec_fn=child,timeout=4.3)
 el=time.perf_counter()-h
 x=json.loads(run.stderr,parse_float=D) if run.returncode==0 else {}
 prior=D(r['upper'])
 best=min(prior,D(str(x.get('best_upper',prior))))
 delta=prior-best;total+=delta
 row=dict(case=key,n=r['n'],branch=r['branch'],rc=run.returncode,wall_s=el,prior=prior,best=best,change=delta,**{k:v for k,v in x.items() if k!='n'})
 print(key,run.returncode,el,delta,x,file=sys.stdout,flush=True)
 out.append(row)
keys=list(dict.fromkeys(k for r in out for k in r.keys()))
with (HERE/'s03_pair.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(out)
print('tightening: ',total,'sum_upper',sum(r['best']for r in out))
