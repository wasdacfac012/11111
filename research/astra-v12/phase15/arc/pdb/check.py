import csv,json,sys,time,subprocess,os,resource,decimal
from itertools import permutations
from pathlib import Path
D=Path(__file__).resolve().parent;root=D.parents[2];sys.path.insert(0,str(root/'phase12'))
sys.path.insert(0,str(D.parent/'carry'))
from small_exact import mk,encode
from benchmark import read_problem,score_order
from probe import samples,get
os.sched_setaffinity(0,{2})
def save(name,rows):
 with open(D/(name+'.csv'),'w')as f:
  w=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
def run(exe,inp,passes,anchor='-'):
 t=time.perf_counter()
 r=subprocess.run([exe,str(passes),anchor],input=inp,capture_output=True,check=True,timeout=4.3,preexec_fn=lambda:resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20)))
 st=json.loads(r.stdout,parse_float=decimal.Decimal);st['wall']=time.perf_counter()-t
 assert st['after']<=st['before'] and st['new']<=st['old']
 return st
def small(ex):
 rows=[];T=10**10
 for i in range(720000,720126):
  p,w=mk(i);H=sum(p.quality)+65000*(p.n-1)
  st=run(ex,encode(p),3);assert st['h']==H
  count=0;top=None;paid=0
  fixed=p.initial*sum(p.pin)+sum(a*b for a,b in zip(p.out,p.pout))
  for P in permutations(range(p.n)):
   if any(not a<=P.index(x)<=b for x,(a,b)in enumerate(p.win))or any(P.index(x)>=P.index(y)for x,y in p.edges):continue
   c=fixed+sum(p.out[a]*p.pin[b]for t,a in enumerate(P)for b in P[t+1:])
   if c>p.budget:continue
   g=sum(p.gain[a][b]for a,b in zip(P,P[1:]));r=sum(p.risk[a][b]for a,b in zip(P,P[1:]))
   z=T*(g*500000*p.budget-r*H*p.budget-c*H*500000)
   assert st['after']*H*p.budget*500000>=z,(i,P,z,st)
   count+=1
   if top is None or z>top:top=z
  assert count
  ev=score_order(p,w,exact=True)
  assert st['new']>=ev['score']
  rows.append(dict(seed=i,valid=count,**st))
 save('small',rows)
 print('PASS',len(rows),sum(t['valid']for t in rows),sum(t['new']<t['old'] for t in rows),flush=True)
def dev(ex):
 rows=[]
 for r in csv.DictReader(open(D.parent/'cold.csv')):
  c=r['case'];inp,anchor,_=samples(c);p=read_problem(inp)
  ref=score_order(p,get(anchor),exact=True)['score']
  try:
   st=run(ex,inp.read_bytes(),1,anchor)
   assert st['new']>=ref
   st.update(status='OK',cut=st['old']-st['new'])
  except subprocess.TimeoutExpired:st=dict(status='Timeout')
  except subprocess.CalledProcessError as e:st=dict(status='error '+str(e.returncode))
  print(c,st.get('old'),st.get('new'),st.get('wall'),st['status'],flush=True)
  rows.append(dict(case=c,ref=ref,**st));save('dev',rows)
if __name__=='__main__':small(sys.argv[1]);dev(sys.argv[1])
