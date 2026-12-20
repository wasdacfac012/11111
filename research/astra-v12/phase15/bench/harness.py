#!/usr/bin/env python3
"""V15 original S03 and independent blind paired comparison. Run from repository root."""
import os,sys,hashlib,csv,json,shlex,platform,argparse,time,statistics
from pathlib import Path
from decimal import Decimal as D, getcontext, ROUND_CEILING
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
sys.dont_write_bytecode=True
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
P=Path(__file__).resolve().parent
ROOT=P.parents[1]
sys.path.insert(0,str(ROOT/'phase13'))
import benchmark as H
sys.path.insert(0,str(ROOT/'phase12'))
# The V13 timer and V12 data generator share module names with historical versions.
import importlib.util
spec=importlib.util.spec_from_file_location('generator15',ROOT/'phase12/make_bench_data.py')
gen=importlib.util.module_from_spec(spec);spec.loader.exec_module(gen)
import numpy as np
getcontext().prec=90
LIMIT=4.12
EXT=4.30
SEEDS=(15076213,21845899)
MEM=256*1024**2
SCORER=ROOT/'phase13/bin/scorer'
DEFAULT='phase14/bin/fused {limit} {seed}'
S03=ROOT/'phase15/s03'
KEY=P/'.private'/'blind_key.bin'
COM=P/'commitment.json'
def need(ok,why):
    if not ok:raise RuntimeError(str(why))
def dump(path,d):
    with Path(path).open('x') as f:json.dump(d,f,indent=2,ensure_ascii=False,default=str);f.write('\n')
def read(path):return json.loads(Path(path).read_text())
def sha(p):return H.sha(str(p))
def rows(path):
    with Path(path).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def boths03():
    old={r['题号']:r for r in rows(ROOT/'old/Astra_V11_逐题对照.csv')if r['试卷']=='S03'}
    sh={x.split()[1][:-3]:x.split()[0]for x in (ROOT/'phase13/s03_recovery/S03.sha256').read_text().splitlines()}
    need(len(old)==len(sh)==25 and set(old)==set(sh),'S03 historical manifest')
    need(sum(D(r['S03已核上界'])for r in old.values())==D('917.639359835372'),'S03 bound sum')
    return old,sh
def original(inp):
    if (inp/'inputs').is_dir():inp=inp/'inputs'
    old,sh=boths03(); ms=[]
    for c in sorted(sh):
        m=old[c]; p=inp/f'{c}.in'
        need(sh[c]==m['输入SHA256']==sha(p),f'S03 SHA mismatch {p}')
        ms.append(dict(case=c,role='historical-S03',n=m['任务数'],type=m['类别'],sha256=sh[c],window_ratio=m['平均窗宽比'],upper=m['S03已核上界'],upper_method='historical-S03',V11_mean=m['V11_均分']))
    return inp,ms
def check_commit():
    need(SEEDS==H.SEEDS and MEM==H.AS_LIMIT,'inherited harness constants')
    c=read(COM)
    for f,h in c['files'].items():
        if f in ('phase14/bin/fused','phase13/bin/scorer'):continue
        need(sha(ROOT/f)==h,f'precommitted file changed {f}')
    return c
def command(cmd):
    z=shlex.split(cmd); z[0]=str(Path(z[0]).resolve())
    need(Path(z[0]).is_file() and os.access(z[0],os.X_OK),z[0])
    for n in SEEDS:H.fmt_cmd(z,LIMIT,n)
    return dict(kind='command',command=z)
def machine():
    return dict(cpus=sorted(os.sched_getaffinity(0)),platform=platform.platform(),python=platform.python_version(),numpy=np.__version__,root=str(ROOT))
def freeze(a):
    c=check_commit();d=a.dest.resolve()
    if a.scope!='s03':
        need(not (KEY.parent/'revealed.json').exists(),'blind suite already consumed')
        need(sha(KEY)==c['sha256'],'blind key mismatch')
    inp=None
    if a.scope!='blind':
        inp,ms=original(a.s03.resolve())
    sol={'baseline':command(a.baseline),'candidate':command(a.candidate)}
    src=[ROOT/s for s in c['files']if not s.endswith('/bin/fused')and not s.endswith('/bin/scorer')]+[COM,P/'harness.py',*a.source]
    bins=[SCORER,*map(Path,H.files_for(sol)),*a.binary]
    f=dict(schema=15,scope=a.scope,created_ns=time.time_ns(),machine=machine(),workers=len(os.sched_getaffinity(0)),S03=str(inp)if inp else None,solvers=sol,blind_seed_sha=c['sha256'],sources={str(p.resolve()):sha(p)for p in src},binaries={str(p.resolve()):sha(p) for p in bins},seeds=list(SEEDS),rounds=2,internal=LIMIT,external=EXT,AS_limit=MEM)
    d.mkdir(parents=True,exist_ok=False);dump(d/'freeze.json',f)
    print('Frozen',d,sha(d/'freeze.json'),flush=True)
def verify(f):
    need(f['machine']==machine()and f['workers']==len(os.sched_getaffinity(0)),'environment/affinity changed')
    need((f['internal'],f['external'],f['rounds'],f['seeds'],f['AS_limit'])==(LIMIT,EXT,2,list(SEEDS),MEM),'timing, rounds or seeds changed')
    for fn,h in (f['sources']|f['binaries']).items():need(sha(fn)==h,f'frozen artifact changed {fn}')
    need(f['blind_seed_sha']==check_commit()['sha256'],'commitment changed')
def synthetic(key,blind):
    prefix,stress=('B15','P15') if blind else ('D15','O15')
    role='blind'if blind else'dev'
    yield from gen.selected(key,prefix,'V1',range(1,26),role+'-ordinary')
    yield from gen.stress(key,stress,role+'-stress')
def emit(d,key,blind):
    pack=list(synthetic(key,blind))
    inp={m['sha256']for b,w,m in pack}
    need(len(inp)==len(pack)==37,'duplicate inputs')
    old,sh=boths03(); prior=set(sh.values())
    prior.update(r['输入SHA256']for r in rows(ROOT/'old/Astra_V11_逐题对照.csv'))
    if blind:
        devkey=hashlib.sha256(b'public-Astra-dev-V15-2026-12-20').digest()
        prior.update(m['sha256']for b,w,m in synthetic(devkey,False))
        for x in range(12,15):
            for mf in sorted((ROOT/f'phase{x}').rglob('manifest.csv')):
                prior.update(r.get('sha256','')for r in rows(mf))
    need(not prior.intersection(inp),'historical duplicate')
    gen.emit(d,pack)
    dump(d/'generation.json',dict(blind=blind,seed_hex=key.hex(),prior_hashes=len(prior),overlaps=0,manifest_sha256=sha(d/'manifest.csv')))
    for _,__,m in pack:
        c=m['case'];i=d/'inputs'/f'{c}.in';o=d/'witnesses'/f'{c}.out'
        need(sha(i)==m['sha256']and sha(o)==m['witness_sha256'],c)
        v=H.validator(i,o,str(SCORER))
        need(v['status']=='OK'and v['cost']==int(m['witness_cost']),(c,v))
    print('37 generation witnesses valid',flush=True)
def materialize(d,f):
    suites=[]
    if f['scope']!='blind':
        inp,ms=original(Path(f['S03']))
        H.save_csv(d/'S03_manifest.csv',ms)
        suites.append((inp,ms))
    if f['scope']!='s03':
        need(sha(KEY)==f['blind_seed_sha'],'missing or wrong secret')
        # Exclusive lock is created BEFORE the first call to the blind generator.
        dump(KEY.parent/'revealed.json',dict(path=str(d),ns=time.time_ns(),freeze=sha(d/'freeze.json')))
        emit(d/'blind',KEY.read_bytes(),True)
        ms=rows(d/'blind/manifest.csv')
        need(Counter(m['role']for m in ms)=={'blind-ordinary':25,'blind-stress':12},'design')
        suites.append((d/'blind/inputs',ms))
    return suites
def job(j):
    rr=H.one(j)
    for r in rr:
        r.update(cpu=j[-1],input_sha256=j[1]['sha256'])
        if r['rss_kib']>MEM//1024 and r['status']=='OK':
            r.update(status='MEMORY_FAIL',score=0.,reason='RSS over 256 MiB')
    return rr
def schedule(d,f,suites):
    out=d/'formal';out.mkdir()
    cpus=f['machine']['cpus']
    meta=[(inp,m)for inp,ms in suites for m in ms]
    need(len({m['sha256']for inp,m in meta})==len(meta),'input collision')
    dump(out/'config.json',dict(suites=[(str(inp),ms)for inp,ms in suites],freeze_sha256=sha(d/'freeze.json'),start_ns=time.time_ns()))
    runs=[]
    for round_no,seed in enumerate(SEEDS,1):
        jobs=[]
        for idx,(inp,m) in enumerate(meta):
            i=inp/(m['case']+'.in')
            need(sha(i)==m['sha256'],str(i))
            jobs.append((str(i),m,round_no,'command',f['solvers'],str(out),str(SCORER),None,LIMIT,EXT,seed,cpus[idx%len(cpus)]))
        with ProcessPoolExecutor(max_workers=len(cpus))as pool:
            for ix in range(0,len(jobs),len(cpus)):
                for rr in pool.map(job,jobs[ix:ix+len(cpus)]):
                    runs.extend(rr)
                    print('round',round_no,rr[0]['case'],[(r['solver'],r['status'],r['score'])for r in rr],flush=True)
                H.save_csv(out/'runs.tmp',runs);os.replace(out/'runs.tmp',out/'runs.csv')
    verify(f)
    audit(d,True)
def easy_upper(p):
    # Decompose C into constant F and pairwise order charges.
    # Independent row/column extrema include every real order once.
    from decimal import localcontext
    if p.n==1:return D(100)
    n=p.n
    f=p.initial*sum(p.pin)+sum(x*y for x,y in zip(p.out,p.pout))
    c=f+sum(min(p.out[i]*p.pin[j],p.out[j]*p.pin[i])for i in range(n)for j in range(i))
    G=np.asarray(p.gain,dtype=np.int64);R=np.asarray(p.risk,dtype=np.int64)
    np.fill_diagonal(G,-1);np.fill_diagonal(R,10**9)
    top=min(int(a.sum()-a.min())for a in [G.max(axis=0),G.max(axis=1)])
    low=max(int(a.sum()-a.max())for a in [R.min(axis=0),R.min(axis=1)])
    Q=sum(p.quality)
    with localcontext()as ctx:
        ctx.prec=75;ctx.rounding=ROUND_CEILING
        expo=(D(-c)/p.budget+D(-low)/500000).exp().next_plus()
        return min(D(100),(D(100)*(Q+top)/(Q+100000*(n-1))*expo).quantize(D('1e-12'),rounding=ROUND_CEILING))
def audit(d,save):
    f=read(d/'freeze.json');o=d/'formal';cfg=read(o/'config.json')
    need(sha(d/'freeze.json')==cfg['freeze_sha256'],'freeze mutation')
    cpus=f['machine']['cpus']
    specs={m['case']:(Path(base)/f"{m['case']}.in",m)for base,ms in cfg['suites']for m in ms}
    if f['scope']!='blind':
        _,ms=original(Path(f['S03']))
        need(all(specs[m['case']][1]==m for m in ms),'S03 metadata')
    if f['scope']!='s03':
        reveal=read(d/'blind/generation.json')
        need(hashlib.sha256(bytes.fromhex(reveal['seed_hex'])).hexdigest()==f['blind_seed_sha'],'revealed key')
        need(sha(d/'blind/manifest.csv')==reveal['manifest_sha256'],'blind manifest')
        need(all(specs[m['case']][1]==m for m in rows(d/'blind/manifest.csv')),'blind metadata')
    rr=rows(o/'runs.csv'); joined={(r['case'],r['solver'],int(r['round'])):r for r in rr}
    counts={'s03':25,'blind':37,'both':62}
    need(len(specs)==counts[f['scope']]and len(rr)==len(joined)==4*len(specs),'run grid')
    comp=[]; failures=[];ints=[]
    for idx,(name,(i,m))in enumerate(specs.items()):
        need(sha(i)==m['sha256'],name)
        p=H.read_problem(str(i))
        b={k:m[k]for k in ('case','role','type','n','sha256')}
        b['window_ratio']=m.get('window_ratio') or str(D(m['window_volume'])/(p.n*p.n))
        b['upper']=D(m['upper'])if m.get('upper')else easy_upper(p)
        b['upper_method']=m.get('upper_method','row-col+Smith')
        b['V11_historical_mean']=m.get('V11_mean','')
        for s in ('baseline','candidate'):
            dec=[];raw=[]
            for rn,seed in enumerate(SEEDS,1):
                r=joined[name,s,rn]; cpu=cpus[idx%len(cpus)]
                order=['baseline','candidate']
                if (int(hashlib.sha256(name.encode()).hexdigest()[:8],16)+rn)%2:order.reverse()
                need((int(r['cpu']),int(r['run_order']),int(r['seed']),r['input_sha256'])==(cpu,order.index(s)+1,seed,m['sha256']),r)
                out=o/f'r{rn}'/f'{name}.{s}.out'
                if r['out_sha256']:need(sha(out)==r['out_sha256'],str(out))
                score=D(r['score'])
                if r['status']=='OK':
                    need(int(r['returncode'])==0 and float(r['wall_s'])<=EXT and int(r['rss_kib'])*1024<=MEM,r)
                    x=H.score_order(p,H.parse_output(out),True)
                    for k in ('cost','gain_milli','risk_milli'):need(x[k]==int(r[k]),(name,k))
                    need(abs(x['score']-score)<=D('5.01e-11'),str(out))
                    need(x['score']<=b['upper']+D('5e-11'),(name,x['score'],b['upper']))
                    dec.append(x['score'])
                else:
                    need(score==0,r);dec.append(D(0));failures.append(r)
                    if r['status'] in ('SCORER_ERROR','AUDIT_ERROR','HARNESS_ERROR'):ints.append(r)
                r['decimal_score']=str(dec[-1]);raw.append(score)
                for k in ('score','status','wall_s','cpu_s','rss_kib','out_sha256'):b[f'{s}_r{rn}_{k}']=r[k]
            b[s+'_mean']=sum(raw)/2;b[s+'_decimal_mean']=sum(dec)/2
            b[s+'_gap']=max(D(0),b['upper']-b[s+'_decimal_mean'])
        b['delta']=b['candidate_mean']-b['baseline_mean']
        comp.append(b)
    rep=dict(freeze_sha256=cfg['freeze_sha256'],runs=len(rr),failures=len(failures),internal_failures=len(ints),S03_915='UNVERIFIED',groups={})
    for role in sorted(set(m['role']for m in comp)):
        case=[m for m in comp if m['role']==role]
        z=dict(cases=len(case),wins=sum(m['delta']>D('1e-8')for m in case),ties=sum(abs(m['delta'])<=D('1e-8')for m in case),losses=sum(m['delta']<-D('1e-8')for m in case),delta=sum(m['delta']for m in case),upper=sum(m['upper']for m in case))
        for s in ('baseline','candidate'):
            run=[r for r in rr if r['solver']==s and r['role']==role]
            w=[sum(D(m[f'{s}_r{rn}_score'])for m in case)for rn in (1,2)]
            z[s]=dict(round1=w[0],round2=w[1],mean=sum(w)/2,decimal_mean=sum(m[s+'_decimal_mean']for m in case),upper_gap=sum(m[s+'_gap']for m in case),statuses=dict(Counter(r['status']for r in run)),max_wall_s=max(float(r['wall_s'])for r in run),max_rss_kib=max(int(r['rss_kib'])for r in run))
            if role=='historical-S03'and s=='candidate':
                rep['S03_915']='CHECK_HARNESS'if ints else('PASS'if sum(w)/2>=915 else'BELOW_TARGET')
                rep['S03_both_rounds_915']=min(w)>=915
        rep['groups'][role]=z
    if save:
        H.save_csv(o/'audited_runs.csv',rr)
        H.save_csv(o/'comparison.csv',comp)
        if failures:H.save_csv(o/'failures.csv',failures)
        dump(o/'summary.json',rep)
    else:
        need(read(o/'summary.json')==json.loads(json.dumps(rep,default=str)),'summary mismatch')
    print(json.dumps(rep,default=str,indent=2),flush=True)
def main():
    os.chdir(ROOT)
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='action',required=True)
    for act in ['freeze','run','audit','dev-data','verify-s03']:
        a=sub.add_parser(act)
        if act!='verify-s03':a.add_argument('--dest',type=Path,required=True)
        if act in ('freeze','verify-s03'):a.add_argument('--s03',type=Path,default=S03)
        if act=='freeze':
            a.add_argument('--scope',choices=['s03','blind','both'],required=True)
            a.add_argument('--candidate',required=True,help='quoted executable with optional {limit} and {seed}')
            a.add_argument('--baseline',default=DEFAULT)
            a.add_argument('--source',action='append',type=Path,required=True)
            a.add_argument('--binary',action='append',type=Path,default=[])
    a=p.parse_args()
    if a.action=='verify-s03':
        check_commit();_,ms=original(a.s03); print('S03 25/25 SHA-256 verified, historical upper',sum(D(m['upper'])for m in ms))
    elif a.action=='freeze':freeze(a)
    elif a.action=='dev-data':
        emit(a.dest,hashlib.sha256(b'public-Astra-dev-V15-2026-12-20').digest(),False)
    else:
        d=a.dest.resolve()
        if a.action=='audit':audit(d,False);return
        f=read(d/'freeze.json');verify(f)
        need(not (d/'formal').exists(),'formal data already exists')
        suites=materialize(d,f);verify(f)
        schedule(d,f,suites)
if __name__=='__main__':main()
