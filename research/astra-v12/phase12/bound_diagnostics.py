#!/usr/bin/env python3
"""Independent offline bound diagnostics on frozen results, NOT timed solving."""
from benchmark import *
from decimal import ROUND_CEILING
def work(job):
    meta,rows,root,dest,exe,cpu=job
    os.sched_setaffinity(0,{cpu})
    name=meta['case'];p=root/'inputs'/f'{name}.in';problem=read_problem(str(p))
    legal=[r for r in rows if r['status']=='OK']
    witness=None;best=max((float(r['score'])for r in legal),default=-1.);anchor=-1.;c=0
    # Select only one of the actual formal baseline outputs as the price
    # tangent anchor, never a candidate route or a generator witness.
    for r in legal:
        if r['solver']!='baseline':continue
        s=float(r['score'])
        if s>anchor:
            anchor=s;witness=r['out_path'];c=int(r['cost'])
    anchored=witness is not None
    if anchored:
        v=score_order(problem,parse_output(witness))
        if sum(problem.quality)+v['gain_milli']==0:anchored=False
    row=dict(case=name,role=meta['role'],type=meta['type'],n=meta['n'],best_legal=best,baseline_anchor=anchor,witness_cost=c,
        baseline_A_mean=0,candidate_A_mean=0,baseline_B_mean=0,candidate_B_mean=0)
    for group in ('A','B'):
        for solver in ('baseline','candidate'):
            xs=[float(r['score'])for r in rows if r['group']==group and r['solver']==solver]
            if xs:row[f'{solver}_{group}_mean']=sum(xs)/len(xs)
    if sum(problem.quality)==0 and all(g==0 for a in problem.gain for g in a) and problem.n>=2:
        row.update(upper=0.,bound_method='zero_quality_identity',certified=True)
    else:
        # A predeclared multiplier rule, not tuned to reported bound gaps.
        mu=[1000000]
        if anchored and (problem.budget-c)/problem.budget<.025:mu.append(14000000)
        bounds=[]
        # Existing exact small-solver integer interval, if returned.
        for r in legal:
            if r['group']!='B' or r['solver']!='candidate':continue
            log=Path(r['err_path']).read_text(errors='replace')
            a=re.search(r'"raw_upper":"(\d+)".*?"raw_scale":(\d+).*?"normalizer":(\d+)',log)
            if a and 'second ret=0 killed=0' in log:
                num=100*int(a[1])*10**10;den=int(a[2])*int(a[3])
                if den<=0:continue
                q=Decimal((num+den-1)//den)/10**10
                if float(q)+1e-9>=best:bounds.append((float(q),'Pareto_interval'))
        n=problem.n;nb=min(n,24 if n>=380 else 40 if n>=260 else 64 if n>=170 else 112)
        for mult in mu:
            out=dest/f'{name}.mu{mult}.txt';err=dest/f'{name}.mu{mult}.err'
            cmd=[str(exe),str(witness) if anchored else 'none','10',str(nb),'0','0','60',str(mult),'2.8']
            stat=limited_run(cmd,p,out,err,6.0,cpu)
            status=stat['status'];row[f'mu{mult}_wall_s']=stat['wall_s'];row[f'mu{mult}_rss_kib']=stat['rss_kib']
            if status=='OK':
                try:
                    a=out.read_text().split();assert len(a)==20
                    lo,plain,hi=map(float,a[16:19])
                    if hi+1e-9<best or plain+1e-9<best:raise ValueError('bound conflicts with witnessed lower bound')
                    row.update({f'mu{mult}_lo':lo,f'mu{mult}_plain':plain,f'mu{mult}_ub':hi})
                    bounds.append((hi,f'joint_mu{mult}'))
                except Exception as e:
                    status='INVALID_CERTIFICATE';row[f'mu{mult}_reason']=str(e)
            row[f'mu{mult}_status']=status
        if bounds:
            x,m=min(bounds);row.update(upper=x,bound_method=m,certified=True)
        else:row.update(upper=100.,bound_method='trivial100_no_new_certificate',certified=False)
    for group in ('A','B'):
        for solver in ('baseline','candidate'):row[f'gap_{solver}_{group}']=row['upper']-row[f'{solver}_{group}_mean']
    row['gap_best_legal']=row['upper']-best
    return row

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--data',type=Path,required=True)
    a.add_argument('--results-A',type=Path,required=True)
    a.add_argument('--results-B',type=Path,required=True)
    a.add_argument('--dest',type=Path,required=True)
    a.add_argument('--exe',type=Path,default=BASE/'bin'/'joint_bound_offline')
    a.add_argument('--workers',type=int,default=4)
    args=a.parse_args();args.dest.mkdir()
    allrows=[]
    for group,root in (('A',args.results_A),('B',args.results_B)):
        for r in csv.DictReader((root/'runs.csv').open()):
            f=root/f"r{r['round']}"/f"{r['case']}.{r['solver']}"
            r['group']=group;r['out_path']=str(f)+'.out';r['err_path']=str(f)+'.err';allrows.append(r)
    meta=list(csv.DictReader((args.data/'manifest.csv').open()));cpus=sorted(os.sched_getaffinity(0))
    jobs=[(m,[r for r in allrows if r['case']==m['case']],args.data,args.dest,args.exe.resolve(),cpus[i%args.workers])for i,m in enumerate(meta)]
    rows=[]
    with ProcessPoolExecutor(max_workers=args.workers)as pool:
      for i in range(0,len(jobs),args.workers):
        for r in pool.map(work,jobs[i:i+args.workers]):
          rows.append(r);print(r['case'],r['best_legal'],r['upper'],r['bound_method'],flush=True)
        save_csv(args.dest/'bounds.csv',rows)
    for role in sorted({r['role']for r in rows})+['ALL']:
      rs=[r for r in rows if role=='ALL'or r['role']==role]
      print(role,len(rs), 'sum_ub',sum(x['upper']for x in rs),'best_gap',sum(x['gap_best_legal']for x in rs),'certified',sum(x['certified']for x in rs))
if __name__=='__main__':main()
