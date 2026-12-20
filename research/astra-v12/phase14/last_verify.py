"""Exact independent audit of last-divergence classes, including infeasible bills."""
from pathlib import Path
import itertools,json,math,sys,os,csv,tempfile,random
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'phase12'))
from small_exact import mk,encode
from benchmark import limited_run,save_csv,parse_output,score_order
cpu=min(os.sched_getaffinity(0));E=P/'bin/last'
def test(seed,d):
 p,w=mk(seed);n=p.n
 k=min(n,2+seed%3)
 # The generated order covers k disjoint subsequences, plus any original arcs.
 p.edges=sorted(set(p.edges)|set(zip(w,w[k:])))
 if seed%5==0:
  p.edges=list(zip(w,w[k:]));p.win=[(0,n-1)]*n
 if seed%8==0:p.risk=[[0]*n for _ in w];p.gain=[[0]*n for _ in w]
 if seed%11==0:p.budget=10**15
 (d/'instance').write_bytes(encode(p))
 z=[];base=p.initial*sum(p.pin)+sum(a*b for a,b in zip(p.out,p.pout))
 for x in itertools.permutations(range(n)):
  if any(not p.win[i][0]<=t<=p.win[i][1]for t,i in enumerate(x)):continue
  if any(x.index(a)>x.index(b)for a,b in p.edges):continue
  g=sum(p.gain[a][b]for a,b in zip(x,x[1:]));r=sum(p.risk[a][b]for a,b in zip(x,x[1:]))
  cost=base+sum(p.out[u]*p.pin[v]for i,u in enumerate(x)for v in x[i+1:])
  score=score_order(p,x,True)['score'] if cost<=p.budget else -1
  z.append((x,cost,g,r,score))
 # Alternate optimal and arbitrary legal witnesses; no parent route supplied to the blind solver.
 best=max(z,key=lambda a:a[-1]);w,bc,bg,br,bv=best if seed%2 else next(x for x in z if x[0]==tuple(w))
 (d/'inc').write_text(' '.join(str(j+1)for j in w))
 ans=[];H=sum(p.quality)+bg
 for prices in [[1024],[2048],[1024,4096,1536,1280]]:
  cmd=[E,'1',d/'inc']+list(map(str,prices));o=d/'result'
  s=limited_run(cmd,d/'instance',o,d/'err',4.3,cpu);assert s['status']=='OK'
  f=json.loads((d/'err').read_text());out=tuple(parse_output(o));score=score_order(p,out,True)['score']
  assert score>=bv or bv-score<1e-20
  if f['exact_reference']:assert bv==best[-1]
  if f['chains']==1:assert len(z)==1 and f['exact_reference']
  else:
   assert f['completed']>0 and H>0
   # Directly compute all maxima for each final differing position / final differing task.
   by={}
   for a,c,g,r,v in z:
    if a==w:continue
    i=max(i for i in range(n)if a[i]!=w[i]);key=(i,a[i])
    for m in prices[:f['completed']]:
     delta=((g-bg)*500000-H*(r-br))*p.budget*1024 + H*500000*(1024*bc-m*c+(m-1024)*p.budget)
     assert (delta>0 or v<=bv)
     u=by.setdefault(key,{});u[m]=max(delta,u.get(m,delta))
   worst=[min(a.values())for a in by.values()]
   assert len(worst)==f['classes'] and sum(v>0 for v in worst)==f['unresolved'],(seed,f,worst)
   if worst:assert max(worst)==int(f['excess'])
   assert (not any(v>0 for v in worst))==bool(f['exact_reference'])
  ans.append(dict(seed=seed,n=n,perms=math.factorial(n),structural=len(z),feasible=sum(x[-1]>=0 for x in z),prices=' '.join(map(str,prices)),optimum=str(best[-1]),**f))
 return ans
if __name__=='__main__':
 rows=[]
 with tempfile.TemporaryDirectory() as t:
  for i in range(126):rows+=test(443000+i,Path(t))
 save_csv(P/'last_small.csv',rows)
 print('PASS',len(rows),'trials',len(rows)//3,'cases',*(sum(x[k]for x in rows[::3]) for k in ('perms','structural','feasible')))
 print('exact',sum(r['exact_reference'] for r in rows),'classes',sum(r['classes'] for r in rows),'primal improves',sum(r['result']>r['initial']+1e-10 for r in rows))
