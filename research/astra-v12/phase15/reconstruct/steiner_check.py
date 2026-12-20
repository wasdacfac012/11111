from pathlib import Path
import csv,hashlib,sys,json,subprocess as sp,time,resource,tempfile
from decimal import Decimal as D
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'phase14/fast'))
from pair_check import all_feasible,chains_case,mk,encode
def limits(): resource.setrlimit(resource.RLIMIT_AS,(256*1024**2,)*2)
def call(data,warm,steps=400,sec=3):
 h=time.perf_counter();p=sp.run([str(HERE/'steiner'),str(warm),str(steps),str(sec)],input=data,capture_output=True,preexec_fn=limits,timeout=4.30)
 if p.returncode==3:return None
 assert not p.returncode,p.stderr
 return dict(wall=time.perf_counter()-h,**json.loads(p.stdout,parse_float=D))
def save(name,rows):
 with (HERE/name).open('w')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
 rows=[]
 for r in csv.DictReader((HERE/'s03_pair.csv').open()):
  if r['branch']!='lattice':continue
  key=r['case'];orig=ROOT/'phase15/s03'/(key+'.in')
  warm=ROOT/'upload15/Primal/formal_historical_S03_macro'/('R1_'+key+'_control.out')
  x=call(orig.read_bytes(),warm,400,3.5)
  row=dict(case=key,prior=D(r['prior']),pair=D(r['pair_upper']),**x)
  rows.append(row)
  print(key,row['prior'],row['pair'],row['upper'],row['passes'],row['wall'],flush=True)
 save('steiner_s03.csv',rows)
 print('sum pair-steiner over 5',sum(x['pair']-x['upper']for x in rows),flush=True)
 small=[]
 with tempfile.TemporaryDirectory() as td:
  f=Path(td)/'w.out'
  for i in range(140):
   src=chains_case if i%2 else mk
   p,w=src(1825710+i)
   H,den,mx,best,count=all_feasible(p,w)
   if H<10000:continue
   f.write_text(' '.join(str(x+1)for x in w))
   x=call(encode(p),f,180,3.2)
   if x is None:continue
   assert x["first"] <= x["pair0"] + D("0.000002")
   assert x['H']==H and x['val']*den>=mx and x['upper']>=best
   small.append(dict(id=i,kind=src.__name__,valid=count,exact=best,slack=x['upper']-best,**x))
 save('steiner_small.csv',small)
 print('small',len(small),'legal',sum(r['valid']for r in small),'mean UB gap',sum(r['slack'] for r in small)/len(small))
