#!/usr/bin/env python3
"""Reproducible paired harness. Timed input only; no external answers."""
from __future__ import annotations
import argparse, csv, hashlib, itertools, json, math, os, re, resource, shlex, signal, subprocess, sys, time, platform
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal, localcontext
from dataclasses import dataclass
from functools import lru_cache
BASE=Path(__file__).resolve().parent
SEEDS=(15076213,21845899)
AS_LIMIT=256*1024**2
PINF=10**18

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def milli(b):
    a,_,f=b.partition(b'.')
    if not a: a=b'0'
    return int(a)*1000 + int((f+b'000')[:3])

@dataclass
class Problem:
    n:int; initial:int; budget:int
    quality:list[int]; out:list[int]; pin:list[int]; pout:list[int]
    gain:list[list[int]]; risk:list[list[int]]
    edges:list[tuple[int,int]]; win:list[tuple[int,int]]

@lru_cache(maxsize=2)
def read_problem(p):
    f=iter(Path(p).read_bytes().split())
    n,L,B=int(next(f)),int(next(f)),int(next(f))
    q=[];o=[];c=[];y=[]
    for _ in range(n):
        q.append(milli(next(f)));o.append(int(next(f)));c.append(int(next(f)));y.append(int(next(f)))
    g=[[milli(next(f)) for _ in range(n)]for _ in range(n)]
    r=[[milli(next(f)) for _ in range(n)]for _ in range(n)]
    edges=[(int(next(f))-1,int(next(f))-1)for _ in range(int(next(f)))]
    win=[(int(next(f))-1,int(next(f))-1)for _ in range(n)]
    assert next(f,None)==None
    return Problem(n,L,B,q,o,c,y,g,r,edges,win)

def score_order(p, seq, exact=False):
    if len(seq)!=p.n or set(seq)!=set(range(p.n)):raise ValueError('invalid permutation')
    positions={i:t for t,i in enumerate(seq)}
    if any(not p.win[i][0]<=t<=p.win[i][1]for t,i in enumerate(seq)):raise ValueError('window')
    if any(positions[a]>=positions[b]for a,b in p.edges):raise ValueError('precedence')
    cost=0;context=p.initial;G=R=0
    for i in seq:
        cost+=context*p.pin[i]+p.out[i]*p.pout[i]
        context+=p.out[i]
    if cost>p.budget:raise ValueError('budget')
    for a,b in zip(seq,seq[1:]):
        G+=p.gain[a][b];R+=p.risk[a][b]
    Q=sum(p.quality);den=Q+100000*(p.n-1)
    if exact:
        with localcontext() as c:
            c.prec=60
            quality=Decimal(Q+G)/den if den else Decimal(1)
            points=Decimal(100)*quality*(-Decimal(cost)/p.budget-Decimal(R)/500000).exp()
    else:
        quality=(Q+G)/den if den else 1.
        points=100*quality*math.exp(-cost/p.budget-R/500000)
    return dict(score=points,cost=cost,gain_milli=G,risk_milli=R)

def parse_output(out):
    vals=Path(out).read_bytes().split()
    if any(not x or len(x)>10 or not x.isdigit()for x in vals):raise ValueError('invalid id token')
    return [int(x)-1 for x in vals]

def validator(p,out,score_exe):
    # Repository scorer is authoritative; integer independent calculation audits it.
    run=subprocess.run([score_exe,str(p),str(out)],capture_output=True,text=True,timeout=15)
    if run.returncode!=0:
        return dict(status='INVALID',score=0.0,reason=run.stdout.replace('\n','; ')[:160]+run.stderr[:160])
    pts=re.search(r'^points:\s*([\d.]+)',run.stdout,re.M)
    if not pts:return dict(status='SCORER_ERROR',score=0.,reason=run.stdout[:160])
    score=float(pts[1])
    try: check=score_order(read_problem(str(p)),parse_output(out))
    except ValueError as e:
        return dict(status='AUDIT_ERROR',score=0.,reason=str(e))
    if abs(score-check['score'])>5.01e-10:
        return dict(status='AUDIT_ERROR',score=0.,reason=f"scorer {score} audit {check['score']}")
    return dict(status='OK',reason='',**(check|{'score':score}))

def limited_run(cmd,inp,out,err,cutoff,cpu):
    # Single-threaded worker child. Address-space limit and one CPU are set prior to exec.
    def setup():
        resource.setrlimit(resource.RLIMIT_AS,(AS_LIMIT,AS_LIMIT))
        resource.setrlimit(resource.RLIMIT_FSIZE,(16*1024**2,16*1024**2))
        if cpu is not None:os.sched_setaffinity(0,{cpu})
    start=time.monotonic()
    timedout=False
    with open(inp,'rb')as a,open(out,'wb')as b,open(err,'wb')as c:
        proc=subprocess.Popen(cmd,stdin=a,stdout=b,stderr=c,start_new_session=True,preexec_fn=setup)
        pid=proc.pid
        while True:
            x,status,usage=os.wait4(pid,os.WNOHANG)
            if x:
                break
            remaining=cutoff-(time.monotonic()-start)
            if remaining<=0:
                timedout=True
                try:os.killpg(pid,signal.SIGKILL)
                except ProcessLookupError:pass
                x,status,usage=os.wait4(pid,0)
                break
            time.sleep(min(.003,remaining))
        wall=time.monotonic()-start
        code=os.waitstatus_to_exitcode(status)
        proc.returncode=code
    status='OK' if code==0 else 'NONZERO'
    if code in (-signal.SIGSEGV,-signal.SIGABRT,-signal.SIGKILL):status='CRASH'
    if code==-signal.SIGXFSZ:status='FILE_LIMIT'
    if code!=0:
        tail=Path(err).read_bytes()[-4096:].lower()
        if b'bad_alloc' in tail or b'out of memory' in tail or b'cannot allocate memory' in tail:
            status='MEMORY_FAIL'
    if timedout or wall>cutoff:status='TIMEOUT'
    return dict(status=status,returncode=code,wall_s=wall,cpu_s=usage.ru_utime+usage.ru_stime,rss_kib=usage.ru_maxrss,reason='',score=0.)

def fmt_cmd(cmd,limit,seed):
    return [s.format(limit=f'{limit:.6f}',seed=seed)for s in cmd]

def one(job):
    case,meta,round_no,mode,solvers,result_dir,score_exe,classify,internal,external,seed,cpu=job
    if cpu is not None:os.sched_setaffinity(0,{cpu})
    case_path=Path(case);folder=Path(result_dir)/f'r{round_no}'
    base_name=meta['case'];folder.mkdir(parents=True,exist_ok=True)
    prefix=folder/base_name
    ret=[]
    order=list(solvers)
    # counterbalanced per-case, exactly reversed in round two.
    if (int(hashlib.sha256(base_name.encode()).hexdigest()[:8],16)+round_no)%2:order.reverse()
    for ordinal,name in enumerate(order):
        entry=solvers[name]
        out=str(prefix)+f'.{name}.out';err=str(prefix)+f'.{name}.err'
        classifier_wall=0.;classifier_cpu=0.;classifier_rss=0
        actual=name
        if entry['kind']=='mixed':
            co=str(prefix)+f'.{name}.class'
            ce=str(prefix)+f'.{name}.class.err'
            time_stats=limited_run([classify],case_path,co,ce,min(.7,external),cpu)
            classifier_wall=time_stats['wall_s'];classifier_cpu=time_stats['cpu_s'];classifier_rss=time_stats['rss_kib']
            if time_stats['status']!='OK':
                ret.append(dict(case=base_name,role=meta['role'],type=meta['type'],n=meta['n'],solver=name,
                    program='classifier',round=round_no,run_order=ordinal+1,seed=seed,**(time_stats|{'status':'CLASSIFIER_'+time_stats['status']})))
                continue
            branch=Path(co).read_text().split()[0];actual=branch
            cmd=[str(BASE/'bin'/branch),'auto','{limit}','{seed}','2.35']
        else:cmd=entry['command']
        limit=max(.01,internal-classifier_wall);timeleft=external-classifier_wall
        if timeleft<=0:
            stats=dict(status='TIMEOUT',returncode=0,wall_s=classifier_wall,cpu_s=classifier_cpu,rss_kib=classifier_rss,score=0.,reason='classifier exhausted deadline')
        else:
            cmd=fmt_cmd(cmd,limit,seed)
            try:stats=limited_run(cmd,case_path,out,err,timeleft,cpu)
            except Exception as e:
                stats=dict(status='HARNESS_ERROR',returncode=-999,wall_s=0.,cpu_s=0.,rss_kib=0,score=0.,reason=str(e))
            stats['wall_s']+=classifier_wall
            stats['cpu_s']+=classifier_cpu
            stats['rss_kib']=max(stats['rss_kib'],classifier_rss)
            if stats['status']=='OK':
                try:stats.update(validator(case_path,out,score_exe))
                except Exception as e:stats.update(status='SCORER_ERROR',score=0.,reason=str(e))
        if Path(err).exists():
            log=Path(err).read_text(errors='replace')
            for phase in ('classifier','first','second'):
                m1=re.search(r'^'+phase+r' ret=(-?\d+) killed=(\d+) wall=([\d.]+) cpu=([\d.]+) rss=(\d+)',log,re.M)
                if m1:
                    rc,kill,wall,cput,rss=m1.groups()
                    stats.update({phase+'_ret':int(rc),phase+'_killed':int(kill),phase+'_wall_s':float(wall),phase+'_cpu_s':float(cput),phase+'_rss_kib':int(rss)})
            m2=re.search(r'^stage_wrapper branch=(\w+) seedscore=(-?[\d.]+) final=(-?[\d.]+)',log,re.M)
            if m2:stats.update(stage_branch=m2[1],stage_seed_score=float(m2[2]),stage_final_score=float(m2[3]))
            m3=re.search(r'(?:rootUB|root_upper)=([\d.]+)',log)
            if m3:stats['reported_root_upper']=float(m3[1])
        ret.append(dict(case=base_name,role=meta['role'],type=meta['type'],n=meta['n'],solver=name,program=actual,round=round_no,run_order=ordinal+1,seed=seed,out_sha256=sha(out) if Path(out).exists()else '',**stats))
    return ret

def executable_path(s):
    p=Path(s).resolve()
    if not p.is_file():raise FileNotFoundError(p)
    return str(p)

def get_solvers(args):
    sol={}
    if args.baseline=='m04':sol['baseline']={'kind':'command','command':[executable_path(BASE/'bin'/'m04'),'auto','{limit}','{seed}','2.35']}
    elif args.baseline=='v10repo':sol['baseline']={'kind':'command','command':[executable_path(BASE/'bin'/'v10repo'),'auto','{limit}','{seed}','2.35']}
    elif args.baseline=='mixed':sol['baseline']={'kind':'mixed','command':[]}
    elif args.baseline=='none':pass
    else:
        cmd=shlex.split(args.baseline)
        cmd[0]=executable_path(cmd[0]);sol['baseline']={'kind':'command','command':cmd}
    if args.candidate:
        cmd=shlex.split(args.candidate);cmd[0]=executable_path(cmd[0]);sol['candidate']={'kind':'command','command':cmd}
    return sol

def files_for(sol):
    res=set()
    for entry in sol.values():
        if entry['kind']=='mixed':
            res.update(str(BASE/'bin'/k)for k in ('flat','free','lattice','tight','v10repo','classify'))
        else:
            cmd=entry['command'];res.add(cmd[0])
            if Path(cmd[0]).name=='stage_wrapper':
                if len(cmd)<7:raise RuntimeError('stage wrapper command must include optimizer and style')
                res.update(str(Path(cmd[0]).parent/k)for k in ('flat','free','lattice','tight','v10repo','classify'))
                res.add(executable_path(cmd[5]))
    return sorted(res)

def freeze(args):
    p=Path(args.dest)
    if p.exists():raise FileExistsError(p)
    solvers=get_solvers(args)
    binaries={f:sha(f)for f in files_for(solvers)+[str(BASE/'bin'/'scorer')]+[executable_path(x) for x in args.extra_binaries]}
    sources={str(Path(f).resolve()):sha(f) for f in args.sources}
    data=dict(solvers=solvers,binaries=binaries,sources=sources,
        case_generation_sha=sha(BASE/'make_bench_data.py'),
        original_generator_sha=sha(BASE.parent/'old'/'Astra_V11_samples.py'),
        seed_commitment=(BASE/'blind_seed_commit.txt').read_text().strip(),
        harness_sha=sha(__file__),fixed_seed_pair=SEEDS,
        external_time=4.30,internal_time=args.internal,workers=args.workers,
        machine=platform.platform(),cores=sorted(os.sched_getaffinity(0)))
    p.write_text(json.dumps(data,indent=2,ensure_ascii=False)+'\n')
    print("Frozen",p,sha(p))
def verify_frozen(f):
    for p,h in f['binaries'].items():
        if sha(p)!=h:raise RuntimeError(f'frozen binary mismatch {p}')
    for p,h in f['sources'].items():
        if sha(p)!=h:raise RuntimeError(f'frozen source changed {p}')
    if sha(BASE/'make_bench_data.py')!=f['case_generation_sha']:raise RuntimeError('generator changed')
    if sha(BASE.parent/'old'/'Astra_V11_samples.py')!=f['original_generator_sha']:raise RuntimeError('original generator changed')
    if sha(__file__)!=f['harness_sha']:raise RuntimeError('harness changed')

def save_csv(path,rows):
    cols=list(dict.fromkeys(k for r in rows for k in r))
    with Path(path).open('w',newline='')as f:
        w=csv.DictWriter(f,cols,lineterminator='\n')
        w.writeheader();w.writerows(rows)
def summarize(rows,meta,path):
    groups={}
    for row in rows:
        groups.setdefault(row['case'],{}).setdefault(row['solver'],[]).append(row)
    comp=[]
    for case,d in sorted(groups.items()):
        m=meta[case];c={k:m[k]for k in ('case','role','type','n','sha256')}
        c['window_ratio']=float(m['window_volume'])/int(m['n'])**2
        c['smith_ratio']=int(m['smith_cost'])/int(m['budget'])
        for name,rr in d.items():
            for r in rr:
                for k in ['score','status','wall_s','cpu_s','rss_kib','program']:
                    c[f'{name}_r{r["round"]}_{k}']=r[k]
            c[name+'_mean']=sum(float(r['score'])for r in rr)/len(rr)
        if 'candidate' in d and 'baseline' in d:c['delta']=c['candidate_mean']-c['baseline_mean']
        comp.append(c)
    save_csv(path/'comparison.csv',comp)
    report={}
    for role in sorted(set(r['role'] for r in rows))+['ALL']:
        rr=[r for r in rows if r['role']==role or role=='ALL']
        cc=[c for c in comp if c['role']==role or role=='ALL']
        data=dict(cases=len(cc),runs=len(rr),by_solver={})
        for solver in sorted(set(r['solver']for r in rr)):
            ss=[r for r in rr if r['solver']==solver]
            data['by_solver'][solver]=dict(total=sum(float(c.get(solver+'_mean',0))for c in cc),
                folded25=25*sum(float(c.get(solver+'_mean',0))for c in cc)/len(cc),
                status={s:sum(r['status']==s for r in ss)for s in sorted(set(r['status']for r in ss))},
                max_wall=max(r['wall_s']for r in ss),avg_cpu=sum(r['cpu_s']for r in ss)/len(ss),max_rss=max(r['rss_kib']for r in ss))
        if all('delta'in c for c in cc):
            dd=[c['delta']for c in cc]
            data.update(delta=sum(dd),wins=sum(x>1e-8 for x in dd),ties=sum(abs(x)<=1e-8 for x in dd),losses=sum(x< -1e-8 for x in dd))
        report[role]=data
    (path/'summary.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(report,ensure_ascii=False,indent=2))

def benchmark(args):
    root=Path(args.data).resolve();out=Path(args.dest).resolve()
    if out.exists():raise FileExistsError(out)
    out.mkdir(parents=True)
    meta={r['case']:r for r in csv.DictReader((root/'manifest.csv').open())}
    if args.select:
        picks=args.select.split(',')
        meta={k:v for k,v in meta.items()if any(k==p or k.startswith(p)for p in picks)}
    for m in meta.values():
        if sha(root/'inputs'/f"{m['case']}.in")!=m['sha256']:raise RuntimeError('input hash mismatch')
    if args.freeze:
        f=json.loads(Path(args.freeze).read_text());verify_frozen(f)
        # Formal runs cannot change timings, seed pair, concurrency, or program.
        if args.select or args.rounds!=2:raise RuntimeError('Formal benchmark must use all precommitted cases and two rounds')
        if args.workers!=f['workers'] or abs(args.internal-f['internal_time'])>1e-9 or args.external!=4.30:raise RuntimeError('Frozen configuration mismatch')
        if (root/'freezes.json').exists():
            if f not in json.loads((root/'freezes.json').read_text()):raise RuntimeError('candidate not included in pre-generation freeze bundle')
        elif (root/'freeze.json').exists():
            if json.loads((root/'freeze.json').read_text())!=f:raise RuntimeError('Blind input freeze record mismatch')
        elif 'blind' in ' '.join(m['role']for m in meta.values()):raise RuntimeError('missing blind record')
        solvers=f['solvers']
    else:
        if any(m['role'].startswith('blind')for m in meta.values()):raise RuntimeError('Cannot benchmark blind data without freeze record')
        solvers=get_solvers(args)
        f=None
    if not solvers or not meta:raise RuntimeError('no cases/solvers')
    cpus=sorted(os.sched_getaffinity(0))
    if args.workers>len(cpus):raise RuntimeError('workers exceed available cpus')
    env=dict(solvers=solvers,workers=args.workers,cpus=cpus[:args.workers],
             rounds=args.rounds,internal=args.internal,external=args.external,seeds=SEEDS,
             machine=platform.platform(),data=str(root),manifest_sha=sha(root/'manifest.csv'),
             binaries={p:sha(p)for p in files_for(solvers)},selection=args.select,freeze=args.freeze)
    (out/'config.json').write_text(json.dumps(env,ensure_ascii=False,indent=2)+'\n')
    rows=[]
    for round_no in range(1,args.rounds+1):
        jobs=[]
        for k,m in enumerate(meta.values()):
            jobs.append((str(root/'inputs'/f"{m['case']}.in"),m,round_no,args.baseline,solvers,str(out),
                        str(BASE/'bin'/'scorer'),str(BASE/'bin'/'classify'),args.internal,args.external,
                        SEEDS[round_no-1],cpus[k%args.workers]))
        # Process tasks grouped by CPU to avoid overlapping assignments to a core.
        with ProcessPoolExecutor(max_workers=args.workers)as pool:
            # Single row per cpu in each batch, all complete before next batch.
            for k in range(0,len(jobs),args.workers):
                for rr in pool.map(one,jobs[k:k+args.workers]):
                    rows+=rr
                    print('round',round_no,rr[0]['case'],[(x['solver'],x['program'],x['status'],x['score'])for x in rr],flush=True)
                save_csv(out/'runs.csv',rows)
    summarize(rows,meta,out)
    if f:verify_frozen(f)

def check_witnesses(args):
    root=Path(args.data)
    n=0
    for m in csv.DictReader((root/'manifest.csv').open()):
        case=m['case'];p=root/'inputs'/f'{case}.in';w=root/'witnesses'/f'{case}.out'
        assert sha(p)==m['sha256'] and sha(w)==m['witness_sha256']
        r=validator(p,w,str(BASE/'bin'/'scorer'))
        assert r['status']=='OK'and r['cost']==int(m['witness_cost']),(case,r)
        n+=1
    print("Witness audits passed",n)

def cli():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='mode',required=True)
    for mode in ('freeze','bench'):
        s=sub.add_parser(mode)
        s.add_argument('--dest',required=True)
        s.add_argument('--baseline',default='mixed',help='mixed=V11 four branches with repository V10 fallback, m04, none, or quoted command')
        s.add_argument('--candidate',help='quoted executable command, using {seed} and {limit}')
        s.add_argument('--workers',default=4,type=int)
        s.add_argument('--internal',default=4.12,type=float)
        if mode=='freeze':
            s.add_argument('--sources',nargs='*',default=[])
            s.add_argument('--extra-binaries',nargs='*',default=[])
        else:
            s.add_argument('--data',required=True)
            s.add_argument('--freeze')
            s.add_argument('--rounds',type=int,choices=[1,2],default=2)
            s.add_argument('--external',default=4.30,type=float)
            s.add_argument('--select',help='comma-separated case names/prefixes, development only')
    s=sub.add_parser('check-witnesses');s.add_argument('--data',required=True)
    a=p.parse_args()
    if a.mode=='freeze':freeze(a)
    elif a.mode=='bench':benchmark(a)
    else:check_witnesses(a)
if __name__=='__main__':cli()
