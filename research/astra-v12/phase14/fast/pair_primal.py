"""Cold pricing, pre-disclosed development and post-reveal feasibility diagnostic only."""
import sys,csv,json,os,tempfile
from pathlib import Path
P=Path(__file__).resolve().parent;R=P.parents[1]
sys.path.insert(0,str(R/'phase12'))
from small_exact import mk,encode,exact
from benchmark import read_problem,score_order,limited_run,save_csv,parse_output
cpu=min(os.sched_getaffinity(0));pr=P/'pair_primal';pr.mkdir(exist_ok=True)
def run(f,tag,d,passes):
 p=read_problem(str(f));out=d/(tag+'.out');e=d/(tag+'.err')
 a=limited_run([P.parent/'bin/pair_search','3.8',str(passes),'1.7'],f,out,e,4.3,cpu)
 val=0;status=a['status']
 if status=='OK':
  try: val=float(score_order(p,parse_output(out),True)['score'])
  except Exception:status='INVALID';val=0
 try:z=json.loads(e.read_text())
 except Exception:z={}
 if val:assert abs(z['score']-val)<1e-8
 return dict(case=tag,n=p.n,actual=val,status=status,wall=a['wall_s'],**z)
if __name__=='__main__':
 rows=[]
 with tempfile.TemporaryDirectory() as tmp:
  d=Path(tmp)
  for i in range(120):
   p,w=mk(94700+i)
   f=d/(str(i)+'.in');f.write_bytes(encode(p))
   a=run(f,str(i),d,25);best,b,legal=exact(p)
   a.update(truth=str(best['score']),legal=legal)
   assert a['actual']<=float(a['truth'])+1e-9
   rows.append(a)
 save_csv(P/'pair_primal_small.csv',rows)
 print('small',len(rows),sum(r['status']=='OK'for r in rows),sum(abs(r['actual']-float(r['truth']))<1e-9 for r in rows),flush=True)
 dev=[]
 for meta in csv.DictReader((P/'pair_bench/results.csv').open()):
  if meta['status']!='OK' or meta['group']!='ordinary' or int(meta['n'])<100:continue
  dev.append((meta['case'],R/meta['input'],float(meta['reference_candidate_mean'])))
 for t in ('D1-03','D2-12'):
  f=R/'phase12/dev/inputs'/(t+'.in')
  if f.exists():dev.append((t,f,float(score_order(read_problem(str(f)),parse_output(R/'phase12/dev_baseline/r1'/(t+'.baseline.out')))['score'])))
 rows=[]
 for tag,f,ref in dev:
  a=run(f,tag,pr,400);a.update(reference=ref,change=a['actual']-ref);rows.append(a)
  print(tag,a['status'],a['actual'],ref,a.get('leaves','-'),flush=True)
  save_csv(P/'pair_primal.csv',rows)
 print('large',len(rows),sum(r['status']=='OK'for r in rows),sum(r['change'] for r in rows))
