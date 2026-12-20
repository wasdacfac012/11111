#!/usr/bin/env python3
"""V14 precommitted benchmark: reuse exact V13 timer and verifier, compare on 2 ordered rounds."""
from __future__ import annotations
import argparse, csv, hashlib, importlib.util, json, math, os, platform, shlex, statistics, sys, time
from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
BASE=Path(__file__).resolve().parent
ROOT=BASE.parent.parent
V13=ROOT/'phase13'
for s in ("OMP_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[s]="1"
spec=importlib.util.spec_from_file_location('inherited_benchmark',V13/'benchmark.py')
H=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=H;spec.loader.exec_module(H)
SEEDS=H.SEEDS
LIMIT=4.12
EXTERNAL=4.30

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(path,obj):
    with Path(path).open('x')as f:json.dump(obj,f,indent=2,ensure_ascii=False);f.write('\n')
def absfile(s):
    p=Path(s).resolve()
    if not p.is_file():raise FileNotFoundError(p)
    return str(p)
def solvers(cmd):
    c=shlex.split(cmd);c[0]=absfile(c[0])
    return {
        'baseline':{'kind':'mixed','command':[]},
        'v13':{'kind':'command','command':[str(V13/'bin/chain_resource_frozen'),'{limit}','affine','full']},
        'candidate':{'kind':'command','command':c},
    }
def actual_solvers(solvers, role):
    d={k:v for k,v in solvers.items()}
    if role=='blind-ordinary':d.pop('v13')
    elif role!='blind-chains' and role.startswith('blind'):raise ValueError(role)
    return d
def file_set(sol,more):
    return {absfile(p):sha(p)for p in H.files_for(sol)+[str(V13/'bin/scorer')]+more}
def source_set(more):
    src=[BASE/'harness.py',BASE/'generate.py',ROOT/'phase13/benchmark.py',ROOT/'phase13/make_bench_data.py',
    ROOT/'phase12/make_bench_data.py',ROOT/'old/Astra_V11_samples.py',ROOT/'old/Astra_V11.cpp',
    ROOT/'phase12/baseline_classify.cpp',ROOT/'phase12/baseline_Astra_V10.cpp',ROOT/'phase12/baseline_V10_instrumented.cpp',
    ROOT/'phase12/local_scorer.cpp',
    ROOT/'phase13/frozenChain/phase13/AstraChainResource.cpp',
    ROOT/'phase13/frozenChain/phase12/AstraChainExact.cpp',
    ROOT/'phase13/frozenChain/phase12/pareto_envelope.hpp',
    ROOT/'phase13/frozenChain/old/AstraJoint.cpp',BASE/'blind_seed_commitment.txt']
    return {absfile(p):sha(p) for p in src+more}
def freeze(a):
    if Path(a.dest).exists():raise FileExistsError(a.dest)
    cpus=sorted(os.sched_getaffinity(0))
    if len(cpus)!=a.workers:raise ValueError("Set CPU affinity exactly equal to the frozen worker count.")
    s=solvers(a.candidate)
    f=dict(solvers=s,binaries=file_set(s,a.binary),sources=source_set(a.source),binaries_extra=a.binary,
           sources_extra=a.source,blind_seed_commitment=(BASE/'blind_seed_commitment.txt').read_text().strip(),
           case_roles={'blind-chains':list(s),'blind-ordinary':['baseline','candidate']},rounds=2,workers=a.workers,
           internal=LIMIT,external=EXTERNAL,as_limit=H.AS_LIMIT,cpus=cpus,seeds=list(SEEDS),
           machine=platform.platform(),cwd=str(ROOT),note='two rounds reversed per case; fixed shared seed pair; V13 only on targeted chains')
    dump(a.dest,f)
    print('Frozen',a.dest,sha(a.dest))
def verify_frozen(f):
    for tag in ('binaries','sources'):
        for p,s in f[tag].items():
            if sha(p)!=s:raise RuntimeError(f'frozen file changed: {p}')
    if f['blind_seed_commitment']!=(BASE/'blind_seed_commitment.txt').read_text().strip():raise RuntimeError('seed commitment changed')
    if f['internal']!=LIMIT or f['external']!=EXTERNAL or f['rounds']!=2 or f['seeds']!=list(SEEDS) or f['as_limit']!=H.AS_LIMIT:
        raise RuntimeError('freeze timing or seed or memory mismatch')
    if f['cpus']!=sorted(os.sched_getaffinity(0)) or f['workers']!=len(f['cpus']):raise RuntimeError('frozen CPU set mismatch')
    if f['machine']!=platform.platform() or f['cwd']!=str(ROOT):raise RuntimeError('environment mismatch')
def manifest(data,sel=None):
    d={r['case']:r for r in csv.DictReader((data/'manifest.csv').open())}
    if sel:d={k:v for k,v in d.items()if any(k.startswith(t)for t in sel.split(','))}
    if not d:raise ValueError('no cases selected')
    for k,v in d.items():
        if sha(data/'inputs'/f'{k}.in')!=v['sha256']:raise ValueError(f'input hash mismatch {k}')
    return d
def job(j):
    result=H.one(j)
    for r in result:r['cpu']=j[-1]
    return result
def score_audit(data,out,rows):
    for r in rows:
        if r['status']!='OK':
            assert float(r['score'])==0.
            continue
        p=data/'inputs'/f'{r["case"]}.in';o=out/f'r{r["round"]}'/f'{r["case"]}.{r["solver"]}.out'
        assert sha(o)==r['out_sha256']
        c=H.score_order(H.read_problem(str(p)),H.parse_output(o),exact=True)
        assert abs(float(c['score'])-float(r['score']))<=5.01e-10
        assert c['cost']==int(r['cost']) and c['gain_milli']==r['gain_milli'] and c['risk_milli']==r['risk_milli']
        r['decimal_score_60digit']=str(c['score'])
def compare(data,out,rows,meta,rounds,formal):
    by={}
    for r in rows:
        by.setdefault(r['case'],{}).setdefault(r['solver'],[]).append(r)
        if r['status']=='OK':
            assert r['wall_s']<=EXTERNAL and r['rss_kib']<=H.AS_LIMIT//1024 and r['returncode']==0
        else:assert r['score']==0.
    # Audits exact reversal, complete run grid, CPU pinning across paired runs.
    assert set(by)==set(meta)
    for c,s in by.items():
        if formal:
            expect={'baseline','candidate','v13'} if meta[c]['role']=='blind-chains' else {'baseline','candidate'}
            assert set(s)==expect
        assert all(len(rr)==rounds for rr in s.values())
        assert len({r['cpu']for rr in s.values()for r in rr})==1
        if rounds==2:
            assert all(sum(r['run_order']for r in rr)==len(s)+1 for rr in s.values())
    score_audit(data,out,rows)
    H.save_csv(out/'runs.csv',rows)
    comps=[];proofs=[]
    for c,sol in by.items():
        m=meta[c]
        b={k:m.get(k,'')for k in ('case','role','type','n','m','group','sha256','chains_exact','cross_edges')}
        b['window_ratio']=int(m['window_volume'])/int(m['n'])**2
        b['smith_ratio']=int(m['smith_cost'])/int(m['budget'])
        best=max(float(r['score'])for rr in sol.values()for r in rr)
        b['best_legal_observed']=best
        upper=[]
        for tag,rr in sol.items():
            b[tag+'_mean']=statistics.mean(r['score']for r in rr)
            for r in rr:
                e=out/f'r{r["round"]}'/f'{c}.{tag}.err'
                pr={}
                # Solver-reported certificates may be nested in a stage wrapper.
                # Keep all matching records; no exact proof claim without audit.
                if e.exists():
                    for ln in e.read_text(errors='replace').splitlines():
                        try:x,_=json.JSONDecoder().raw_decode(ln[ln.index('{'):])
                        except (ValueError,json.JSONDecodeError):continue
                        if not isinstance(x,dict)or 'proof'not in x:continue
                        top_level=ln.lstrip().startswith('{')
                        if top_level or not pr:pr=x
                        q=x|dict(case=c,solver=tag,round=r['round'],solver_status=r['status'],actual_score=r['score'],best_legal_observed=best,top_level=top_level)
                        u=x.get('score_upper')
                        if u is not None and math.isfinite(float(u)):
                            q['upper_below_best']=float(u)<best-5e-9
                            q['upper_gap_to_best']=float(u)-best
                            q['interval_own_bad']=float(u)+5e-9<r['score'] or float(x.get('score_lo',x.get('score_lower',0)))>r['score']+5e-9
                            if r['status']=='OK'and not q['upper_below_best']:upper.append(float(u))
                        proofs.append(q)
                for k in ('score','status','wall_s','cpu_s','rss_kib','program','out_sha256'):
                    b[f'{tag}_r{r["round"]}_{k}']=r.get(k,'')
                for k in ('proof','global_exact','score_lo','score_upper'):
                    b[f'{tag}_r{r["round"]}_{k}']=pr.get(k,'')
        b['delta_vs_mixed']=b['candidate_mean']-b['baseline_mean']
        if 'v13'in sol:b['delta_vs_v13']=b['candidate_mean']-b['v13_mean']
        if upper:
            b['reported_min_upper']=min(upper)
            for tag in sol:b[f'gap_to_reported_upper_{tag}']=min(upper)-b[f'{tag}_mean']
        comps.append(b)
    H.save_csv(out/'comparison.csv',comps)
    if proofs:H.save_csv(out/'proofs_reported.csv',proofs)
    report={}
    for role in sorted({r['role'] for r in rows})+['ALL']:
        cc=[r for r in comps if role=='ALL'or r['role']==role]
        rr=[r for r in rows if role=='ALL'or r['role']==role]
        a=dict(cases=len(cc),runs=len(rr),solvers={},comparisons={})
        for s in sorted({r['solver']for r in rr}):
            ss=[r for r in rr if r['solver']==s]
            own=[r for r in cc if s+'_mean'in r]
            a['solvers'][s]=dict(cases=len(own),total=sum(c[s+'_mean']for c in own),folded25=25*statistics.mean(c[s+'_mean'] for c in own),
                status=dict(Counter(r['status']for r in ss)),max_wall_s=max(r['wall_s']for r in ss),mean_cpu_s=statistics.mean(r['cpu_s']for r in ss),
                max_rss_kib=max(r['rss_kib']for r in ss),global_both_rounds_claimed=[c['case']for c in own if all(c.get(f'{s}_r{i}_global_exact') is True for i in range(1,rounds+1))])
        for name,delta,mkey in [('mixed','delta_vs_mixed','baseline_mean'),('V13','delta_vs_v13','v13_mean')]:
            use=[c for c in cc if delta in c]
            if not use:continue
            dd=[c[delta]for c in use]
            a['comparisons'][name]=dict(cases=len(use),candidate=sum(c['candidate_mean']for c in use),baseline=sum(c[mkey]for c in use),
                delta=sum(dd),folded25_delta=25*statistics.mean(dd),wins=sum(d>1e-8 for d in dd),ties=sum(abs(d)<=1e-8 for d in dd),losses=sum(d< -1e-8 for d in dd))
        if cc:
            cov=[c for c in cc if 'reported_min_upper'in c]
            a['reported_upper_coverage']=len(cov)
            a['upper_gaps_by_solver']={}
            for s in a['solvers']:
                d=[c for c in cov if 'gap_to_reported_upper_'+s in c]
                a['upper_gaps_by_solver'][s]=dict(coverage=len(d),gap=sum(c['gap_to_reported_upper_'+s]for c in d))
        report[role]=a
    report['certificate_audit']=dict(reported_records=len(proofs),upper_below_best=sum(bool(q.get('upper_below_best'))for q in proofs),interval_own_bad=sum(bool(q.get('interval_own_bad'))for q in proofs),note='Cross-check solver-reported intervals, not independent proof of validity.')
    # Relative fixed-budget score performance profiles, adaptation of
    # Dolan-More ratio: best observed legal mean / solver mean, failure infinite.
    profile=[]
    for role in sorted({r['role']for r in comps}):
        cc=[r for r in comps if r['role']==role]
        s=sorted(set.intersection(*[{k[:-5]for k in c if k.endswith('_mean')}for c in cc]))
        for name in s:
            ratios=[]
            for c in cc:
                valid=(all(c[f'{name}_r{i}_status']=='OK'for i in range(1,rounds+1)) and c[name+'_mean']>0)
                ratios.append(max(c[k+'_mean']for k in s)/c[name+'_mean'] if valid else math.inf)
            for tau in (1.,1.001,1.01,1.05,1.10,1.25,1.50,2.):
                profile.append(dict(role=role,solver=name,tau=tau,fraction=sum(r<=tau+1e-10 for r in ratios)/len(ratios),cases=len(ratios)))
    H.save_csv(out/'performance_profiles.csv',profile)
    report['formal']=formal
    dump(out/'summary.json',report)
    print(json.dumps(report,ensure_ascii=False,indent=2))
def bench(a):
    data=Path(a.data).resolve();out=Path(a.dest).resolve()
    if out.exists():raise FileExistsError(out)
    f=None;formal=bool(a.freeze)
    if formal:
        f=json.loads(Path(a.freeze).read_text());verify_frozen(f)
        if a.select or a.rounds!=2 or a.workers!=f['workers']:raise ValueError('formal all cases two frozen rounds')
        if (data/'freeze.json').read_bytes()!=Path(a.freeze).read_bytes():raise ValueError('data freeze mismatch')
        if hashlib.sha256(bytes.fromhex((data/'blind_seed_revealed.txt').read_text().strip())).hexdigest()!=f['blind_seed_commitment']:raise ValueError('revealed seed mismatch')
        sol=f['solvers']
    else:
        if not a.candidate:raise ValueError('development needs candidate')
        sol=solvers(a.candidate)
    meta=manifest(data,a.select)
    if formal:
        counts=Counter(m['role']for m in meta.values())
        if counts!={'blind-chains':12,'blind-ordinary':24}:raise ValueError(f'blind design mismatch {counts}')
    elif any(m['role'].startswith('blind') for m in meta.values()) and not a.revealed_development:
        raise RuntimeError('Use --revealed-development only for previously revealed V13 data')
    cpus=sorted(os.sched_getaffinity(0))
    if a.workers>len(cpus):raise ValueError('workers exceed pinned CPU count')
    cpus=cpus[:a.workers]
    out.mkdir(parents=True)
    cfg=dict(solvers=sol,workers=a.workers,cpus=cpus,rounds=a.rounds,internal=LIMIT,external=EXTERNAL,seeds=list(SEEDS),as_limit=H.AS_LIMIT,
             data=str(data),manifest_sha=sha(data/'manifest.csv'),formal=formal,freeze=str(Path(a.freeze).resolve())if formal else None,
             binaries=file_set(sol,[]),selection=a.select,cwd=str(ROOT),machine=platform.platform())
    dump(out/'config.json',cfg)
    rows=[]
    for r in range(1,a.rounds+1):
        jobs=[]
        for k,m in enumerate(meta.values()):
            s=actual_solvers(sol,m['role'])if formal else (sol if a.dev_v13 else {n:v for n,v in sol.items()if n!='v13'})
            jobs.append((str(data/'inputs'/f'{m["case"]}.in'),m,r,'mixed',s,str(out),str(V13/'bin/scorer'),str(V13/'bin/classify'),LIMIT,EXTERNAL,SEEDS[r-1],cpus[k%len(cpus)]))
        with ProcessPoolExecutor(max_workers=len(cpus))as pool:
            for k in range(0,len(jobs),len(cpus)):
                for result in pool.map(job,jobs[k:k+len(cpus)]):
                    rows+=result
                    print('round',r,result[0]['case'],[(x['solver'],x['status'],x['score'])for x in result],flush=True)
                H.save_csv(out/'runs.csv',rows)
    if formal:verify_frozen(f)
    compare(data,out,rows,meta,a.rounds,formal)
    if formal:verify_frozen(f)
def witness(a):
    data=Path(a.data).resolve()
    meta=manifest(data)
    for c,m in meta.items():
        p=data/'inputs'/f'{c}.in';w=data/'witnesses'/f'{c}.out'
        assert sha(w)==m['witness_sha256']
        r=H.validator(p,w,str(V13/'bin/scorer'));assert r['status']=='OK'and r['cost']==int(m['witness_cost']),(c,r)
    print('All',len(meta),'witnesses pass score/constraint audit.')
def main():
    os.chdir(ROOT)
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='mode',required=True)
    f=sub.add_parser('freeze');f.add_argument('--dest',required=True);f.add_argument('--candidate',required=True);f.add_argument('--source',action='append',default=[]);f.add_argument('--binary',action='append',default=[]);f.add_argument('--workers',type=int,default=2)
    b=sub.add_parser('bench');b.add_argument('--dest',required=True);b.add_argument('--data',required=True);b.add_argument('--freeze');b.add_argument('--candidate');b.add_argument('--workers',type=int,default=2);b.add_argument('--rounds',type=int,choices=[1,2],default=2);b.add_argument('--select');b.add_argument('--revealed-development',action='store_true');b.add_argument('--dev-v13',action='store_true')
    w=sub.add_parser('check-witnesses');w.add_argument('--data',required=True)
    a=p.parse_args()
    if a.mode=='freeze':freeze(a)
    elif a.mode=='bench':bench(a)
    else:witness(a)
if __name__=='__main__':main()
