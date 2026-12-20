#!/usr/bin/env python3
"""Warm-start development diagnostic only, never a formal main-algorithm blind test."""
from benchmark import *
from collections import Counter
import statistics

DEST=BASE/'holes_dev_bench'
SEEDFOLDERS=[('base200',BASE/'dev_baseline_200'/'r1'),('base160',BASE/'dev_baseline_160'/'r1')]
NAMES=['holes_exact','holes_cycle']

def worker(joblist):
    cpu,jobs=joblist;rows=[]
    for rnd,kind,f,w in jobs:
      base=validator(f,w,str(BASE/'bin'/'scorer'))
      if base['status']!='OK':continue
      names=NAMES[:]
      if rnd==2:names.reverse()
      for name in names:
        # Independent 1.9-second extension; a 1.6/2.0-second cold base budget
        # plus extension has not here been timed as one process.
        path=DEST/f'r{rnd}-{kind}-{f.stem}-{name}.out';err=path.with_suffix('.err')
        st=limited_run([str(BASE/'bin'/name),str(w),'1.9',str(SEEDS[rnd-1])],f,str(path),str(err),2.15,cpu)
        if st['status']=='OK':st.update(validator(f,path,str(BASE/'bin'/'scorer')))
        d={}
        try:d=json.loads(err.read_text())
        except Exception:pass
        row=dict(case=f.stem,n=read_problem(str(f)).n,round=rnd,base=kind,solver=name,affinity=cpu,base_score=base['score'],delta=st['score']-base['score'],**st,**{f'info_{k}':v for k,v in d.items()})
        rows.append(row);print(rnd,kind,f.stem,name,st['status'],row['delta'],flush=True)
    return rows

def main():
    pa=argparse.ArgumentParser();pa.add_argument('--workers',type=int,default=4);pa.add_argument('--rounds',type=int,default=2);pa.add_argument('--limit-cases',type=int,default=0);a=pa.parse_args()
    DEST.mkdir(exist_ok=True)
    inputs=sorted((BASE/'dev'/'inputs').glob('*.in'))
    if a.limit_cases:inputs=inputs[:a.limit_cases]
    cpus=sorted(os.sched_getaffinity(0))[:a.workers];rows=[]
    for rnd in range(1,a.rounds+1):
        jobs=[]
        for name,folder in SEEDFOLDERS:
            for f in inputs:
                w=folder/(f.stem+'.baseline.out')
                if w.exists():jobs.append((rnd,name,f,w))
        batches=[(cpu,jobs[i::len(cpus)])for i,cpu in enumerate(cpus)]
        with ProcessPoolExecutor(max_workers=len(cpus))as ex:
            for rs in ex.map(worker,batches):rows+=rs
        save_csv(DEST/'runs.csv',rows)
    for base,_ in SEEDFOLDERS:
     for name in NAMES:
       v=[r for r in rows if r['base']==base and r['solver']==name]
       if not v:continue
       print(base,name,'runs',len(v),'statuses',dict(Counter(r['status']for r in v)),'delta_sum',sum(r['delta']for r in v),'median_delta',statistics.median(r['delta']for r in v),'peak_kib',max(r['rss_kib']for r in v))
if __name__=='__main__':main()
