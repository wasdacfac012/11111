from pathlib import Path
import csv,hashlib,sys,json,subprocess as sp,time,resource,tempfile
from decimal import Decimal as D
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'phase14/fast'))
from pair_check import all_feasible,chains_case,mk,encode
EXE=sys.argv[1]if len(sys.argv)>1 else 'orient'
def limits(): resource.setrlimit(resource.RLIMIT_AS,(256*1024**2,)*2)
def call(data,warm,mu,steps=90,sec=3.65):
 h=time.perf_counter()
 try:p=sp.run([str(HERE/EXE),str(warm),str(mu),str(steps),str(sec)],input=data,capture_output=True,preexec_fn=limits,timeout=max(sec+1,4.30)if sec>4.0 else 4.30)
 except sp.TimeoutExpired:return dict(wall=time.perf_counter()-h,status='TIMEOUT')
 if p.returncode==3:return dict(wall=time.perf_counter()-h,status='NO')
 assert not p.returncode,(p.returncode,p.stderr)
 return dict(wall=time.perf_counter()-h,status='OK',**json.loads(p.stdout,parse_float=D))
def save(name,rows):
 with (HERE/name).open('w')as f:
  w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
if __name__=='__main__':
 if 'small' in sys.argv:
  small=[]
  with tempfile.TemporaryDirectory() as td:
   f=Path(td)/'w.out'
   for i in range(152):
    src=chains_case if i%2 else mk
    p,w=src(2582710+i)
    H,den,mx,best,count=all_feasible(p,w)
    if H<10000:continue
    f.write_text(' '.join(str(x+1)for x in w))
    for mu in [1000000,13000000,31000000]:
     x=call(encode(p),f,mu,80,3.2)
     assert x['status']=='OK' and x['H']==H and x['val']*den>=mx and x['upper']>=best,(i,x,H,mx/den,best)
     small.append(dict(id=i,kind=src.__name__,valid=count,exact=best,slack=x['upper']-best,**x))
  save(EXE+'_small.csv',small)
  print('small',len(small),'legal',sum(r['valid']for r in small)//3,'mean UB gap',sum(r['slack'] for r in small)/len(small),flush=True)
 if 'dev' in sys.argv:
  rows=[]
  for key,prior in [(r['case'],D(r['upper']))for r in csv.DictReader((HERE/'s03_915_cases.csv').open())if r['branch']=='tight']:
   orig=ROOT/'phase15/s03'/(key+'.in')
   warm=ROOT/'phase15/bench/dev/r1'/(key+'.fused.out')
   x=call(orig.read_bytes(),warm,13000000,120,3.75)
   row=dict(case=key,prior=prior,**x)
   rows.append(row)
   print(key,row,flush=True)
  save(EXE+'_s03.csv',rows)
