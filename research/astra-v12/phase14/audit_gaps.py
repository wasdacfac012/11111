"""Post-reveal score certificates. No candidate program reads these files."""
from pathlib import Path
from decimal import Decimal as D,ROUND_CEILING, getcontext
import json,os,sys,csv
P=Path(__file__).resolve().parent
R=P.parent
sys.path.insert(0,str(R/'phase13'))
from benchmark import read_problem,parse_output,score_order,limited_run,save_csv,sha
getcontext().prec=65
B=P/'benchmark';data=B/'blind';run=B/'formal';dest=P/'audit'
cpu=min(os.sched_getaffinity(0))
def evaluate(path,p):
 return score_order(p,parse_output(path),True)
def invoke(path,cmd,f,limit=6):
 s=limited_run(list(map(str,cmd)),f,path,path.with_suffix('.err'),limit,cpu)
 print(path.stem,s['status'],round(s['wall_s'],4),flush=True)
 return s
def original(tag,f,p,baseline):
 a=dest/(tag+'.mu1.txt');bounds=[]
 for m in ([1,14] if evaluate(baseline,p)['cost']*40>39*p.budget else [1]):
  a=dest/(tag+f'.mu{m}.txt')
  s=invoke(a,[R/'phase12/bin/joint_bound_offline',baseline,10,24,0,0,60,m*1000000,2.8],f,7)
  if s['status']=='OK':
   w=a.read_text().split();assert len(w)==20
   bounds.append(min(D(w[17]),D(w[18])))
 return min(bounds) if bounds else D(100)
def dev():
 rows=[]
 for t in range(1,13):
  c='C13-%02d'%t
  f=R/'phase13/chain_blind/inputs'/(c+'.in');p=read_problem(str(f))
  inc=R/'phase13/chain_formal_mixed/r1'/(c+'.baseline.out')
  for j in range(2):
   a=dest/f'{c}.pass{j}.out'
   st=invoke(a,[P/'bin/last',3.7,inc],f)
   assert st['status']=='OK'
   x=json.loads(a.with_suffix('.err').read_text())
   rows.append(dict(case=c,stage=j,inc_sha=sha(inc),result_sha=sha(a),**x))
   if x['exact_reference'] or not x['won']:break
   inc=a
 save_csv(dest/'old_cases.csv',rows)
def formal():
 rows=[]
 for z in csv.DictReader((run/'comparison.csv').open()):
  c=z['case'];f=data/'inputs'/(c+'.in');p=read_problem(str(f))
  files={s:[run/f'r{r}'/f'{c}.{s}.out' for r in (1,2) if z.get(f'{s}_r{r}_status')=='OK'] for s in ['baseline','candidate','v13']}
  best=max(sum(files.values(),[]),key=lambda a:evaluate(a,p)['score'])
  baseline=max(files['baseline'],key=lambda a:evaluate(a,p)['score'])
  best_score=evaluate(best,p)['score']
  upper=D(z.get('reported_min_upper') or '100')
  if upper<best_score:assert best_score-upper<D('1e-8');upper+=D('1e-8')
  row=dict(case=c,n=p.n,best=best_score,best_file=str(best.relative_to(P)),baseline_sha=sha(baseline),reported=upper)
  known=any(z.get(f'{s}_r{r}_global_exact')=='True' for s in ('candidate','v13')for r in (1,2))
  row['primary_proof']=int(known)
  if c.startswith('C'):
   a=dest/f'{c}.last.out'
   s=invoke(a,[P/'bin/last',4,best],f)
   if s['status']=='OK':
    x=json.loads(a.with_suffix('.err').read_text())
    row.update({f'last_{k}':v for k,v in x.items()})
    if x['exact_reference']:known=True
    assert not known or evaluate(a,p)['score']<=best_score
  if not known:
   b=original(c,f,p,baseline);row['joint']=b;upper=min(b,upper)
  else:
   # Decimal rounding for display. The proof uses exact integer scores.
   upper=best_score.quantize(D('0.0000000001'),rounding=ROUND_CEILING)
  assert upper>=best_score
  row.update(proved=int(known),upper=upper)
  for s in files:
   if files[s]:
    mean=sum(evaluate(a,p)['score'] for a in files[s])/2
    row[s]=mean;row[s+'_gap']=upper-mean
  rows.append(row);save_csv(dest/'upper_gaps.csv',rows)
 for key in ('C','O'):
  subset=[x for x in rows if x['case'].startswith(key)]
  print(key,'count',len(subset),'global',sum(r['proved']for r in subset),'bound',sum(r['upper'] for r in subset),'candidate_gap',sum(r['candidate_gap'] for r in subset))
if __name__=='__main__':
 dest.mkdir(exist_ok=True)
 if 'old' in sys.argv:dev()
 if 'formal' in sys.argv:formal()
