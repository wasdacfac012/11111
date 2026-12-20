from pathlib import Path
from decimal import Decimal as D
import csv,json,tempfile,os,sys,itertools,math
P=Path(__file__).resolve().parent;R=P.parents[1]/'phase12'
sys.path.insert(0,str(R))
from small_exact import mk,encode
from benchmark import read_problem,parse_output,score_order,limited_run,save_csv
cpu=min(os.sched_getaffinity(0))
def run(f,inc,mode,o):
 c=limited_run([P.parent/'bin/forest',inc,str(mode),'3.65',o.with_suffix('.scalar')],f,o,o.with_suffix('.err'),4.3,cpu)
 assert c['status']=='OK',c
 x=json.loads(o.with_suffix('.err').read_text())
 p=read_problem(str(f))
 sc=score_order(p,parse_output(o),True)['score'];b=score_order(p,parse_output(inc),True)['score']
 assert sc>=b and abs(float(sc)-x['score'])<1e-9
 return dict(**x,wall=c['wall_s'],delta=float(sc-b),top_feasible=int(x['scalar_bill']<=p.budget),status='OK')
def check(i,td,mode):
 p,w=mk(i);n=p.n;f=td/'i';inc=td/'w'
 if i%4==0:p.edges=[];p.win=[(0,n-1)]*n
 f.write_bytes(encode(p));inc.write_text(' '.join(str(j+1)for j in w))
 read_problem.cache_clear();x=run(f,inc,mode,td/'o')
 H=sum(p.quality)+sum(p.gain[a][b] for a,b in zip(w,w[1:]))
 def edge(a,b):return 500000*p.gain[a][b]-H*p.risk[a][b]
 def W(t):
  return p.budget*sum(edge(a,b)for a,b in zip(t,t[1:]))-500000*H*sum(p.out[a]*p.pin[b]for k,a in enumerate(t) for b in t[k+1:])
 cuts=sorted(sorted(range(1,n),key=lambda x:edge(w[x-1],w[x]))[:mode-1])
 atoms=[tuple(w[a:b]) for a,b in zip([0]+cuts,cuts+[n])]
 # Independent recognition of separable permutations by forbidden 2413, 3142 patterns.
 def ok(order):
  for i,j,k,l in itertools.combinations(order,4):
   if k<i<l<j or j<l<i<k:return False
  return True
 g=[list(itertools.chain.from_iterable(atoms[j] for j in x)) for x in itertools.permutations(range(len(atoms))) if ok(x)]
 valid=[z for z in g if all(p.win[j][0]<=k<=p.win[j][1]for k,j in enumerate(z)) and all(z.index(a)<z.index(b)for a,b in p.edges)]
 assert x['complete_scalar'] and max(map(W,valid))==W(w)+int(x['margin'])
 s=list(parse_output(td/'o.scalar'));assert s in valid and W(s)==max(map(W,valid))
 return dict(seed=i,total=len(g),valid=len(valid),**x)
if __name__=='__main__':
 with tempfile.TemporaryDirectory() as td:
  small=[check(i,Path(td),m)for i in range(650300,650370)for m in [32,3+i%4]]
 save_csv(P/'forest_small.csv',small)
 print('small pass',len(small),sum(r['total']for r in small),sum(r['valid']for r in small),flush=True)
 d=P/'forest_dev';d.mkdir(exist_ok=True)
 rows=[]
 for f in sorted((R/'dev/inputs').glob('*.in')):
  for m in [32]:
   r=run(f,R/'dev_baseline/r1'/(f.stem+'.baseline.out'),m,d/(f.stem+'-'+str(m)+'.out'))
   rows.append(dict(case=f.stem,**r))
   save_csv(P/'forest_results.csv',rows)
 for m in [32]:
  a=rows
  print(m,'runs',len(a),'complete',sum(r['complete_scalar']for r in a),'positive',sum(int(r['margin'])>0 for r in a),'infeasible',sum(not r['top_feasible']for r in a),'wins',sum(r['delta']>1e-9 for r in a),'delta',sum(r['delta']for r in a),'maxwall',max(r['wall']for r in a),'peak',max(r['rss_kib']for r in a))
