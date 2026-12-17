"""Linux-only, single-core, fail-closed contest benchmark with reproducible job order."""
import argparse, csv, hashlib, random, os, subprocess as sp, concurrent.futures as cf
import json, sys, time, resource, platform, re
from pathlib import Path as P
from decimal import Decimal as D
SEEDS = [20261208,4018813,7388503]
SCORER_SHA = 'b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e'
def sha(p):
    return hashlib.sha256(P(p).read_bytes()).hexdigest()
def build(src, target):
    raw=P(src).read_text()
    if raw.count('=20261208;')!=1:
        raise ValueError('expected one seed declaration')
    # Change the initial seed only. All solver logic including the clock remains intact.
    edited=raw.replace('=20261208;', '=getenv("ROUTE_SEED")?strtoull(getenv("ROUTE_SEED"),nullptr,10):20261208;')
    path=P(target+'.cpp')
    path.write_text(edited)
    sp.run(['g++','-std=c++23','-O2','-Wall','-Wextra','-Wno-misleading-indentation',str(path),'-o',target],check=True)
def verify(group):
    manifest=P('inputs.sha256' if group in ('S01','S02') else group+'.sha256')
    matches={}
    for line in manifest.read_text().splitlines():
        h,k=line.split()
        if k.startswith(group+'-'):
            if sha(P('inputs',k))!=h: raise ValueError(k)
            matches[k]=h
    if len(matches)!=25:raise ValueError(manifest)
    return sha(manifest)
def verdict(path,out):
    s=sp.run(['./scorer',str(path),str(out)],capture_output=True,text=True,timeout=10)
    r=dict(line.split(': ',1) for line in s.stdout.splitlines() if ': ' in line)
    if s.returncode!=0 or r.get('valid')!='yes':
        return dict(points='0',valid=0,cost='',gain='',risk='',reason=r.get('reason',s.stderr.strip()))
    return dict(points=r['points'],valid=1,cost=r['cost'].split()[0],gain=r['gain'],risk=r['risk'],reason='')
def run_cpu(exe,save,cpu,batch):
    os.sched_setaffinity(0,{cpu})
    for case,seed in batch:
        name=f'{case}_{seed}'
        inp=P('inputs',case+'.in')
        out=save/(name+'.out')
        err=save/(name+'.log')
        row=dict(case=case,seed=seed,cpu=cpu)
        with inp.open('rb') as f,out.open('wb') as fo,err.open('wb') as fe:
            t=time.perf_counter()
            p=sp.Popen(['./'+exe],stdin=f,stdout=fo,stderr=fe,env={**os.environ,'ROUTE_SEED':str(seed)})
            try:
                resource.prlimit(p.pid,resource.RLIMIT_AS,(256*2**20,256*2**20))
                resource.prlimit(p.pid,resource.RLIMIT_CPU,(5,5))
            except ProcessLookupError:pass
            _,status,ru=os.wait4(p.pid,0)
            p.returncode=os.waitstatus_to_exitcode(status)
            elapsed=time.perf_counter()-t
            row.update(seconds=round(elapsed,6),cpu_time=round(ru.ru_utime+ru.ru_stime,6),rss_kib=ru.ru_maxrss,code=p.returncode)
        row.update(verdict(inp,out))
        if p.returncode or elapsed>5. or ru.ru_maxrss>262144:
            row.update(points='0',valid=0,reason='time/memory/process')
        row['sha256']=sha(out)
        (save/(name+'.json')).write_text(json.dumps(row))
        print(name, row['points'],row['seconds'],row['reason'],flush=True)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('source')
    ap.add_argument('name')
    ap.add_argument('--group', default='S03')
    ap.add_argument('--cpus',default='0,2,4,6,8,10')
    ap.add_argument('--cases',default=','.join(str(i)for i in range(1,26)))
    ap.add_argument('--seeds',default=','.join(map(str,SEEDS)))
    ap.add_argument('--run-binary')
    ap.add_argument('--check', action='store_true')
    opt=ap.parse_args()
    seeds=list(map(int,opt.seeds.split(',')))
    cases=list(map(int,opt.cases.split(',')))
    cpus=list(map(int,opt.cpus.split(',')))
    assert len(cases)==len(set(cases)) and all(1<=i<=25 for i in cases)
    assert len(seeds)==len(set(seeds))
    assert sha('local_scorer.cpp')==SCORER_SHA
    group=opt.group
    mh=verify(group)
    save=P('records',opt.name)
    assert re.fullmatch(r'[A-Za-z0-9_-]+',opt.name)
    if not opt.check:
        exe=opt.run_binary or 'bench_'+opt.name
        if not opt.run_binary:
            build(opt.source,exe)
        save.mkdir(parents=True,exist_ok=False)
        meta=dict(source_sha=sha(opt.source),manifest=mh,scorer_src=SCORER_SHA,binary_sha=sha(exe),scorer_sha=sha('scorer'),seeds=seeds,cpus=cpus,group=group,cases=cases,compiler=sp.check_output(['g++','--version'],text=True).splitlines()[0],system=platform.platform())
        (save/'meta.json').write_text(json.dumps(meta,indent=2))
        rng=random.Random(22353)
        arr=[]
        for j in range(len(seeds)):
            q=[(f'{group}-{i:02d}',seeds[(i+j)%len(seeds)]) for i in cases]
            rng.shuffle(q);arr+=q
        with cf.ThreadPoolExecutor(len(cpus))as pool:
            fs=[pool.submit(run_cpu,exe,save,cpu,arr[i::len(cpus)])for i,cpu in enumerate(cpus)]
            for f in fs:f.result()
    else:
        meta=json.loads((save/'meta.json').read_text())
        assert meta['manifest']==mh and meta['source_sha']==sha(opt.source)
    rows=[]
    for i in cases:
        for seed in seeds:
            case=f'{group}-{i:02d}'
            stem=f'{case}_{seed}'
            r=json.loads((save/(stem+'.json')).read_text())
            if opt.check:
                out=save/(stem+'.out')
                assert sha(out)==r['sha256']
                v=verdict(P('inputs',case+'.in'),out)
                if r['valid']:
                    assert all(v[k]==r[k] for k in v)
            rows.append(r)
    with (save/'results.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
    totals=[sum(D(r['points']) for r in rows if r['seed']==seed) for seed in seeds]
    mean=sum(totals)/len(seeds)
    summary=dict(name=opt.name,group=group,seeds=seeds,totals=[str(x) for x in totals],mean=str(mean),valid=sum(x['valid'] for x in rows),runs=len(rows),max_time=max(x['seconds']for x in rows),max_rss_kib=max(x['rss_kib']for x in rows))
    print(json.dumps(summary),flush=True)
    (save/'summary.json').write_text(json.dumps(summary,indent=2))
    if summary['valid']!=summary['runs']:sys.exit(1)
if __name__=='__main__':main()
