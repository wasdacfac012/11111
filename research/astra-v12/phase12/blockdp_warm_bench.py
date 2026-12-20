"""Offline warm-start development diagnostics; NOT formal paired runtime."""
from benchmark import *

def work(job):
    row,seed_root,dest,internal,cpu,exe,mode=job
    case=row['case'];p=BASE/'dev'/'inputs'/f'{case}.in';seed=seed_root/'r1'/f'{case}.baseline.out'
    out=dest/f'{case}.out';err=dest/f'{case}.err'
    score0=validator(p,seed,str(BASE/'bin'/'scorer'))
    if score0['status']!='OK':return dict(case=case,status='BAD_SEED',score=0.,baseline_score=0.,delta=0.)
    stat=limited_run([str(exe),'auto',str(internal),str(SEEDS[0]),str(seed),str(mode)],p,out,err,internal+.15,cpu)
    if stat['status']=='OK':stat.update(validator(p,out,str(BASE/'bin'/'scorer')))
    return dict(case=case,n=row['n'],type=row['type'],baseline_score=score0['score'],delta=stat['score']-score0['score'],**stat)
def main():
    a=argparse.ArgumentParser()
    a.add_argument('--baseline',type=Path,default=BASE/'dev_baseline_200')
    a.add_argument('--dest',type=Path,required=True)
    a.add_argument('--internal',type=float,default=1.9)
    a.add_argument('--workers',default=3,type=int)
    a.add_argument('--select')
    a.add_argument('--exe',type=Path,default=BASE/'bin'/'blockdp2')
    a.add_argument('--mode',type=int,default=0)
    a=a.parse_args()
    rows=list(csv.DictReader((BASE/'dev'/'manifest.csv').open()))
    if a.select:rows=[r for r in rows if r['case']in a.select.split(',')]
    a.dest.mkdir()
    results=[];cpus=sorted(os.sched_getaffinity(0))
    jobs=[(r,a.baseline,a.dest,a.internal,cpus[i%a.workers],a.exe.resolve(),a.mode)for i,r in enumerate(rows)]
    with ProcessPoolExecutor(max_workers=a.workers)as pool:
      for k in range(0,len(jobs),a.workers):
        for r in pool.map(work,jobs[k:k+a.workers]):
           results.append(r);print(r['case'],r['status'],r['baseline_score'],r['score'],r['delta'],flush=True)
        save_csv(a.dest/'results.csv',results)
    print("WARM DEV ONLY",len(results),"delta",sum(r['delta']for r in results),"fail",sum(r['status']!='OK'for r in results))
if __name__=='__main__':main()
