#!/usr/bin/env python3
"""Offline post-reveal independent original AstraJoint bounds for only the capped cases."""
from benchmark import *
P=Path(__file__).resolve().parent
D=P/'chain_cap_bounds'
CAP=('C13-07','C13-08','C13-12')
ROOT=P/'chain_blind'
EXE=P.parent/'phase12/bin/joint_bound_offline'
def work(job):
 c,cpu,r,a,prior=job
 p=ROOT/'inputs'/f'{c}.in'
 anchor=P/'chain_formal_mixed'/f'r{a["round"]}'/f'{c}.baseline.out'
 b=read_problem(str(p));v=score_order(b,parse_output(anchor));assert v['cost']==int(a['cost'])
 best=float(r['best_legal_any_run'])
 row=dict(case=c,anchor_round=a['round'],anchor_sha=sha(anchor),anchor_score=a['score'],anchor_cost=v['cost'],budget=b.budget,legal_max=best,old_upper=float(prior['reported_min_upper']))
 selected=[1000000]
 if (b.budget-v['cost'])/b.budget<.025:selected+=[14000000]
 bounds=[]
 for mult in selected:
  out=D/f'{c}.mu{mult}.txt';err=D/f'{c}.mu{mult}.err'
  cmd=[str(EXE),str(anchor),'10','24','0','0','60',str(mult),'2.8']
  t=limited_run(cmd,p,out,err,6.0,cpu)
  stat=t['status']
  row[f'mu{mult}_wall_s']=t['wall_s'];row[f'mu{mult}_rss_kib']=t['rss_kib']
  if stat=='OK':
   try:
    x=out.read_text().split();assert len(x)==20
    lo,plain,hi=map(float,x[16:19])
    assert hi+1e-9>=best and plain+1e-9>=best
    row.update({f'mu{mult}_lo':lo,f'mu{mult}_plain':plain,f'mu{mult}_ub':hi})
    bounds.append(hi)
   except Exception as e:stat='INVALID_CERTIFICATE';row[f'mu{mult}_reason']=str(e)
  row[f'mu{mult}_status']=stat
 row['joint_upper']=min(bounds)if bounds else ''
 row['combined_upper']=min([row['old_upper']]+bounds)
 for k in ('mixed_mean','V12_mean','V13_vs_mixed_mean'):
  row[k]=r[k];row['gap_'+k]=row['combined_upper']-float(r[k])
 row['gap_best_legal']=row['combined_upper']-best
 return row
def main():
 D.mkdir(exist_ok=False)
 a=list(csv.DictReader((P/'chain_formal_mixed/runs.csv').open()))
 R={r['case']:r for r in csv.DictReader((P/'chain_formal_comparison.csv').open())}
 U={r['case']:r for r in csv.DictReader((P/'chain_formal_upper_gaps.csv').open())}
 cpus=sorted(os.sched_getaffinity(0))
 jobs=[]
 for i,c in enumerate(CAP):
  x=max((x for x in a if x['case']==c and x['solver']=='baseline' and x['status']=='OK'),key=lambda x:float(x['score']))
  jobs.append((c,cpus[i%len(cpus)],R[c],x,U[c]))
 with ProcessPoolExecutor(max_workers=len(cpus)) as pool:
  rows=[]
  for i in range(0,len(jobs),len(cpus)):
   for x in pool.map(work,jobs[i:i+len(cpus)]):rows.append(x);print(x,flush=True)
   save_csv(D/'bounds.csv',rows)
 print('Original AstraJoint binary SHA256',sha(EXE))
 print('Combined all12 upper',sum(float(r['reported_min_upper'])for c,r in U.items()if c not in CAP)+sum(r['combined_upper']for r in rows))
if __name__=='__main__':main()
