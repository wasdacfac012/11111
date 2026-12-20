#!/usr/bin/env python3
"""Independent narrow-chain solver validation and timed developer diagnostics."""
from benchmark import *
from small_exact import encode
from random import Random
from functools import lru_cache
from collections import Counter
import statistics
DEST=BASE/'chain_exact_bench';MODES=['pareto','affine','envelope']

def gen(seed,n,k,win,kind):
 z=Random(seed);w=list(range(n));z.shuffle(w);rk={j:i for i,j in enumerate(w)}
 ch=[w[a::k] for a in range(k)]
 e=[(a,b)for c in ch for a,b in zip(c,c[1:])]
 if kind=='cross':
   e+= [(w[a],w[b])for a in range(n)for b in range(a+1,min(n,a+7))if z.random()<.08 and a%k!=b%k]
 q=[z.randrange(100001)for _ in range(n)];p=[z.randrange(1,10001)for _ in range(n)]
 o=[z.randrange(50001)for _ in range(n)];f=[z.randrange(1,10001)for _ in range(n)]
 if kind in ('flat','flat0'):o=[3*x for x in p]
 g=[[0 if i==j else z.randrange(100001)for j in range(n)]for i in range(n)]
 r=[[0 if i==j or kind=='flat0' else g[i][j]//100 if kind=='corr' else z.randrange(1001)for j in range(n)]for i in range(n)]
 if win>=n:windows=[(0,n-1)]*n
 else:windows=[(max(0,rk[j]-z.randrange(win+1)),min(n-1,rk[j]+z.randrange(win+1)))for j in range(n)]
 initial=z.randrange(1,200001);C0=initial*sum(p)+sum(a*b for a,b in zip(o,f))
 C=C0+sum(o[a]*p[b]for t,a in enumerate(w)for b in w[t+1:])
 B=C if kind in ('tight','flat0') else C+int(.08*C)
 return Problem(n,initial,B,q,o,p,f,g,r,e,windows),ch,w

def integer_gain_oracle(p,ch):
 """Independent exact scalar gain oracle for equal-ratio cost, zero risk only."""
 sys.setrecursionlimit(10000)
 k=len(ch);lens=tuple(map(len,ch));where={j:(a,t)for a,c in enumerate(ch)for t,j in enumerate(c)}
 req=[[]for _ in range(p.n)]
 for a,b in p.edges:req[b].append(where[a])
 @lru_cache(None)
 def f(q,last):
  t=sum(q)
  if t==p.n:return 0
  top=-10**18
  for a in range(k):
   if q[a]>=lens[a]:continue
   j=ch[a][q[a]]
   if not p.win[j][0]<=t<=p.win[j][1]or any(q[b]<=u for b,u in req[j]):continue
   qq=list(q);qq[a]+=1
   top=max(top,(0 if last<0 else p.gain[last][j])+f(tuple(qq),j))
  return top
 return f((0,)*k,-1),f.cache_info().currsize

def worker(arg):
 cpu,jobs=arg;rows=[]
 for rnd,f,meta in jobs:
  folder=DEST/f'r{rnd}';folder.mkdir(exist_ok=True)
  modes=MODES if rnd==1 else MODES[::-1]
  for mode in modes:
   out=folder/f'{f.stem}.{mode}.out';err=out.with_suffix('.err')
   st=limited_run([str(BASE/'bin'/'chain_exact'),'3.65',mode],f,str(out),str(err),4.3,cpu)
   d={}
   try:d=json.loads(err.read_text())
   except Exception:pass
   p=read_problem(str(f))
   if st['status']=='OK':
    st.update(validator(f,out,str(BASE/'bin'/'scorer')))
    if st['status']=='OK':
      v=score_order(p,parse_output(out),True)['score']
      if d:
       with localcontext()as c:
        c.prec=70
        lo=Decimal(d['raw_lo'])*100/Decimal(d['raw_scale'])/d['normalizer']
        hi=Decimal(d['raw_upper'])*100/Decimal(d['raw_scale'])/d['normalizer']
        assert lo<=v<=hi,(f,mode,lo,v,hi)
      if meta['oracle_gain'] is not None:
       assert st['gain_milli']<=meta['oracle_gain']
       if d.get('global_exact'):assert st['gain_milli']==meta['oracle_gain']
      st['decimal_score']=str(v)
   row=dict(case=f.stem,round=rnd,mode=mode,affinity=cpu,**meta,**st,**{f'cert_{key}':v for key,v in d.items()})
   rows.append(row)
   print(rnd,f.stem,mode,st['status'],d.get('proof'),st['wall_s'],st['rss_kib'],d.get('expanded_labels'),st.get('score'),flush=True)
 return rows

def main():
 DEST.mkdir(exist_ok=True);(DEST/'inputs').mkdir(exist_ok=True)
 defs=[(30,2,30,'normal'),(60,3,12,'normal'),(100,2,100,'flat0'),(100,3,18,'tight'),(200,2,200,'flat'),(200,3,10,'cross'),(300,3,6,'flat0'),(500,1,500,'normal'),(500,2,500,'flat0'),(500,2,25,'normal'),(500,3,8,'tight'),(500,4,6,'corr')]
 jobs=[]
 for i,(n,k,win,kind) in enumerate(defs):
  p,ch,w=gen(20261220400+i,n,k,win,kind)
  f=DEST/'inputs'/f'C{i:02}_{n}_{k}_{kind}.in';f.write_bytes(encode(p))
  og,osz=integer_gain_oracle(p,ch) if kind=='flat0' else (None,None)
  if og is not None:print('independent scalar oracle',f.stem,og,osz,flush=True)
  meta=dict(n=n,generator_chains=k,kind=kind,window_width=win,oracle_gain=og,oracle_states=osz,sha256=sha(f))
  jobs.append((f,meta))
 cpus=sorted(os.sched_getaffinity(0))[:4];rows=[]
 for rnd in (1,2):
  tasks=[(rnd,f,m)for f,m in jobs]
  with ProcessPoolExecutor(max_workers=len(cpus))as ex:
    for rs in ex.map(worker,[(cpu,tasks[i::len(cpus)])for i,cpu in enumerate(cpus)]):rows+=rs
  save_csv(DEST/'runs.csv',rows)
 for r in rows:
  if r['status']=='OK' and r.get('cert_global_exact'):
   for z in rows:
    if z['case']==r['case']and z['status']=='OK':assert Decimal(z['decimal_score'])<=Decimal(r['decimal_score']),(r,z)
 for mode in MODES:
  a=[r for r in rows if r['mode']==mode]
  print(mode,len(a),dict(Counter(r['status']for r in a)),dict(Counter(r.get('cert_proof','missing')for r in a)),'expanded',sum(r.get('cert_expanded_labels',0)for r in a),'peakRSS',max(r['rss_kib']for r in a),'score_sum',sum(r['score']for r in a))
if __name__=='__main__':main()
