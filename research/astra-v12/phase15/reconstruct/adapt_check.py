from pathlib import Path
import csv,hashlib,sys,json,subprocess as sp,time,resource,tempfile
from decimal import Decimal as D
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'phase14/fast'))
from pair_check import all_feasible,chains_case,mk,encode
def scalar(p,H):
    q=sum(p.quality)
    m0=p.initial*sum(p.pin)+sum(a*b for a,b in zip(p.out,p.pout))
    n=p.n;T=10**10;B=p.budget
    rev=[0]*n;mx=None
    for i,j in p.edges:rev[j]|=1<<i
    def walk(t,mask,last,v,g,r,o):
        nonlocal mx
        if v>B:return
        if t==n:
            z=T*g*B-(T//500000)*r*H*B-T*v*H
            if mx is None or z>mx:mx=z
            return
        for i in range(n):
            if mask>>i&1 or rev[i]&~mask or not p.win[i][0]<=t<=p.win[i][1]:continue
            walk(t+1,mask|1<<i,i,v+o*p.pin[i],g+(p.gain[last][i] if t else 0),r+(p.risk[last][i] if t else 0),o+p.out[i])
    walk(0,0,-1,m0,0,0,0)
    assert mx is not None
    return H*B,mx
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
     den1,mx1=(den,mx)if x['H']==H else scalar(p,x['H'])
     assert x['status']=='OK' and x['val']*den1>=mx1 and x['upper']>=best,(i,x,H,mx/den,best)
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
