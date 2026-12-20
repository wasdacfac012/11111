from pathlib import Path
import os,sys,random,itertools,json,math,csv
P=Path(__file__).resolve().parent
R=P.parent/'phase12'
sys.path.insert(0,str(R))
from benchmark import read_problem,score_order,parse_output,limited_run,save_csv,validator
from small_exact import mk,encode
cpu=min(os.sched_getaffinity(0))
def go(f,par,m,out,seconds):
 s=limited_run([str(P/'bin/consensus'),str(seconds),m]+list(map(str,par)),f,out,out.with_suffix('.err'),4.3,cpu)
 if s['status']!='OK':return dict(status=s['status'],score=0,time=s['wall_s'])
 score=validator(f,out,str(R/'bin/scorer'))
 assert score['status']=='OK'
 d=json.loads(out.with_suffix('.err').read_text().splitlines()[-1])
 assert abs(d['score']-score['score'])<1e-8
 return dict(**d,status='OK')
def small():
 d=P/'consensus_small';d.mkdir(exist_ok=True);rows=[]
 for i in range(126):
  b,w=mk(311000+i);N=b.n
  ff=d/'case.in';ff.write_bytes(encode(b));read_problem.cache_clear();valid=[]
  for z in itertools.permutations(range(N)):
   try:ev=score_order(b,z)
   except ValueError:continue
   valid.append((z,ev['score']))
  rng=random.Random(803+i)
  a,bp=rng.choice(valid)[0],rng.choice(valid)[0];files=[]
  for j,x in enumerate((a,bp)):
   q=d/f'p{j}.out';files.append(q);q.write_text(' '.join(str(y+1) for y in x))
  pairs=[(u,v) for u in a for v in a if a.index(u)<a.index(v) and bp.index(u)<bp.index(v)]
  opt=max(sc for x,sc in valid if all(x.index(u)<x.index(v) for u,v in pairs))
  ideals=1;states=1
  for bits in range(1,1<<N):
   if any(bits>>v&1 and not bits>>u&1 for u,v in pairs):continue
   ideals+=1;states+=sum((bits>>u&1) and not any(i==u and bits>>j&1 for i,j in pairs) for u in a)
  # state count independent of windows, primal comparison includes them
  z=go(ff,files,'pair',d/'z.out',1)
  assert z['status']=='OK' and z['restricted_exact'] and z['raw_ideals']==ideals and z['raw_states']==states and abs(z['score']-opt)<2e-10,(z,i,opt,ideals,states)
  rows.append(dict(seed=311000+i,n=N,parent1=' '.join(map(str,a)),parent2=' '.join(map(str,bp)),perm=math.factorial(N),valid=len(valid),opt=opt,**z))
 save_csv(P/'consensus_small.csv',rows)
 print(len(rows),'passed',sum(i['perm']for i in rows),sum(i['valid']for i in rows))
 for f in d.glob('*'):f.unlink()
 d.rmdir()
def dev():
 d=P/'consensus_dev';d.mkdir(exist_ok=True);rows=[]
 for m in ('pair','joint','slot'):
  for f in sorted((R/'dev/inputs').glob('*.in')):
   tag=f.stem;b=read_problem(f);pp=[R/z/'r1'/f'{tag}.baseline.out' for z in ('dev_baseline','dev_baseline_160')]
   if m!='pair':pp=pp[:1]
   before=max(score_order(b,parse_output(x))['score']for x in pp)
   z=go(f,pp,m,d/f'{tag}.{m}.out',1.5)
   row=dict(case=tag,n=b.n,mode=m,parent=before,delta=z['score']-before,**z)
   rows.append(row);print(tag,m,z['status'],round(row['delta'],9),round(z['time'],4),flush=True)
   save_csv(d/'results.csv',rows)
if __name__=='__main__':
 if 'small' in sys.argv:small()
 if 'dev' in sys.argv:dev()
