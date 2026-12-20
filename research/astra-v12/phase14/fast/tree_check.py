from pathlib import Path
from decimal import Decimal as D
import csv,json,tempfile,os,sys,itertools,math
P=Path(__file__).resolve().parent;R=P.parents[1]/'phase12'
sys.path.insert(0,str(R))
from small_exact import mk,encode
from benchmark import read_problem,parse_output,score_order,limited_run,save_csv
cpu=min(os.sched_getaffinity(0))
def run(f,inc,mode,o):
 c=limited_run([P.parent/'bin/tree',inc,str(mode),'3.65',o.with_suffix('.scalar')],f,o,o.with_suffix('.err'),4.3,cpu)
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
 def generate(w):
  s=len(w)
  if s==1:return [w]
  d=s//2
  if mode and s>=4:
   l=(s+2)//3
   for r in range(l,s-l+1):
    if edge(w[r-1],w[r])<edge(w[d-1],w[d]):d=r
  return [p for a in generate(w[:d]) for b in generate(w[d:])for p in (a+b,b+a)]
 g=generate(w);assert len(g)==2**(n-1)
 valid=[z for z in g if all(p.win[j][0]<=k<=p.win[j][1]for k,j in enumerate(z)) and all(z.index(a)<z.index(b)for a,b in p.edges)]
 assert x['complete_scalar'] and max(map(W,valid))==W(w)+int(x['margin'])
 s=list(parse_output(td/'o.scalar'));assert s in valid and W(s)==max(map(W,valid))
 return dict(seed=i,total=len(g),valid=len(valid),**x)
if __name__=='__main__':
 with tempfile.TemporaryDirectory() as td:
  small=[check(i,Path(td),m)for i in range(650300,650440)for m in [0,1]]
 save_csv(P/'tree_small.csv',small)
 print('small pass',len(small),sum(r['total']for r in small),sum(r['valid']for r in small),flush=True)
 d=P/'tree_dev';d.mkdir(exist_ok=True)
 rows=[]
 for f in sorted((R/'dev/inputs').glob('*.in')):
  for m in [0,1]:
   r=run(f,R/'dev_baseline/r1'/(f.stem+'.baseline.out'),m,d/(f.stem+'-'+str(m)+'.out'))
   rows.append(dict(case=f.stem,**r))
   save_csv(P/'tree_results.csv',rows)
 for m in [0,1]:
  a=[r for r in rows if r['tree']==m]
  print(m,'runs',len(a),'complete',sum(r['complete_scalar']for r in a),'positive',sum(int(r['margin'])>0 for r in a),'infeasible',sum(not r['top_feasible']for r in a),'wins',sum(r['delta']>1e-9 for r in a),'delta',sum(r['delta']for r in a),'maxwall',max(r['wall']for r in a),'peak',max(r['rss_kib']for r in a))
