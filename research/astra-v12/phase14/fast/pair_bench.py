#!/usr/bin/env python3
"""POSTBLIND paired-chain relaxation bound comparison; never a solver."""
import sys,os,json,csv,hashlib,collections,platform
from pathlib import Path
from decimal import Decimal,localcontext
from bench_roots import P,ROOT,sha,read_problem,check,load
sys.path.insert(0,str(ROOT/'phase13'))
from benchmark import limited_run,AS_LIMIT
assert AS_LIMIT==256*1024*1024
assert os.sched_getaffinity(0)=={6}
D=Decimal
DEST=P/'pair_bench'
def save(p,r):
    keys=list(dict.fromkeys(k for x in r for k in x))
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,keys,lineterminator='\n');w.writeheader();w.writerows(r)

def main():
    DEST.mkdir(exist_ok=False)
    exe=ROOT/'phase14/bin/pair'
    pairs=ROOT/'phase14/paired_gaps.csv'
    source=ROOT/'phase14/fast/pair.cpp'
    groups={'V14':'benchmark','Tide':'tide','Fused':'fusion'}
    config=dict(classification='POSTBLIND_REVEALED_OFFLINE_UPPER_BOUND_ONLY',cpu=6,internal_s=2.65,passes=400,external_s=4.3,address_space_bytes=AS_LIMIT,executable=str(exe.relative_to(ROOT)),executable_sha256=sha(exe),source_sha256=sha(source),paired_gaps_sha256=sha(pairs),machine=platform.platform(),anchor_rule='max 100-digit baseline score, tie earlier round',command='phase14/bin/pair <baseline-witness> 400 2.65 < input')
    config['source_dependencies']={str(p.relative_to(ROOT)):sha(p) for p in (source,ROOT/'old/AstraJoint.cpp',ROOT/'phase12/chain_pair_budget.hpp',P/'bench_roots.py',P/'pair_bench.py',ROOT/'phase13/benchmark.py')}
    (DEST/'config.json').write_text(json.dumps(config,indent=2)+'\n')
    meta={};runs={}
    for g,folder in groups.items():
        r=ROOT/'phase14'/folder
        meta[g]={x['case']:x for x in load(r/'blind/manifest.csv')}
        runs[g]=collections.defaultdict(list)
        for x in load(r/'formal/runs.csv'):runs[g][x['case']].append(x)
    refs=load(pairs);assert len(refs)==84
    out=[]
    with localcontext()as ctx:
      ctx.prec=110
      for x in refs:
        g,c=x['suite'],x['case'];r=ROOT/'phase14'/groups[g]
        inp=r/'blind/inputs'/f'{c}.in';ih=sha(inp);assert ih==meta[g][c]['sha256']
        n=int(inp.open('rb').readline().split()[0]);assert n==int(x['n'])
        pr=read_problem(inp)
        rr=runs[g][c]
        best=max((z for z in rr if z['solver']=='baseline' and z['status']=='OK'),key=lambda z:(D(z['decimal_score_60digit']),-int(z['round'])))
        assert sum(z['solver']=='baseline' for z in rr)==2
        anchor=r/'formal'/f'r{best["round"]}'/f'{c}.baseline.out'
        score,cost,gain,risk=check(pr,anchor)
        assert sha(anchor)==best['out_sha256']
        assert abs(score-D(best['decimal_score_60digit']))<D('1e-55')
        assert (cost,gain,risk)==tuple(int(best[name])for name in ('cost','gain_milli','risk_milli'))
        maxobs=max(D(z['decimal_score_60digit']) for z in rr if z['status']=='OK')
        bestmean=D(x['candidate']) # paired_gaps originally measured upper minus candidate two-round mean
        old=D(x['upper']);oldgap=D(x['gap'])
        # Original exact upper entries may be rounded to 60 digit; original gap against candidate mean.
        assert abs(max(D(0),old-bestmean)-oldgap)<D('1e-55'),(c,old,bestmean,oldgap)
        log=DEST/f'{c}.err';empty=DEST/f'{c}.out'
        stat=limited_run([str(exe),str(anchor),'400','2.65'],str(inp),str(empty),str(log),4.30,6)
        assert empty.stat().st_size==0 # instrument is not a route solver
        st=stat['status']
        if stat['returncode']==3 and st!='TIMEOUT':st='UNSUPPORTED'
        z=dict(suite=g,group=x['group'],case=c,n=n,shape=x['shape'],input=str(inp.relative_to(ROOT)),input_sha256=ih,anchor=str(anchor.relative_to(ROOT)),anchor_sha256=sha(anchor),anchor_round=best['round'],anchor_score=str(score),anchor_cost=cost,anchor_gain_milli=gain,anchor_risk_milli=risk,best_observed=str(maxobs),reference_candidate_mean=str(bestmean),old_upper=str(old),old_gap=str(oldgap),status=st,returncode=stat['returncode'],wall_s=stat['wall_s'],cpu_s=stat['cpu_s'],rss_kib=stat['rss_kib'],solver_stderr=str(log.relative_to(ROOT)),bound_tighter='NO',combined_upper=str(old),combined_gap=str(oldgap),gap_reduction='0')
        if st=='OK':
            lines=[j for j in log.read_text().splitlines() if j.startswith('{')]
            assert len(lines)==1,(c,lines)
            d=json.loads(lines[0],parse_float=D);assert d['n']==n and d['width']<=32
            for k,v in d.items():z['pair_'+k]=str(v)
            # C++ exact::show() serializes an outward-rounded 1e-10 bound.
            # Check it is not below any prior feasible witness beyond display error.
            assert d['H']==sum(pr[3])+gain,(c,d['H'],sum(pr[3])+gain)
            ub=D(d['best_upper']);assert ub==min(D(d['pair_upper']),D(d['ap_upper']))
            if ub+ D('1e-10') < maxobs: z['status']='BOUND_CONFLICT'
            else:
                new=min(ub,old)
                z.update(combined_upper=str(new),combined_gap=str(max(D(0),new-bestmean)),gap_reduction=str(max(D(0),oldgap-max(D(0),new-bestmean))),bound_tighter='YES' if ub<old-D('1e-10') else 'NO')
        out.append(z)
        print(g,c,n,z['status'],z.get('pair_width','-'),'wall',f"{stat['wall_s']:.3f}",'old',x['upper'][:13],'best',z.get('pair_best_upper','-'),'tighter',z['bound_tighter'],'reduction',z['gap_reduction'][:16],flush=True)
        save(DEST/'results.csv',out)
    assert sha(exe)==config['executable_sha256']
    assert sha(pairs)==config['paired_gaps_sha256']
    assert len(out)==84
    summary={}
    for name in ['all',*groups,'chain','ordinary','supported']:
        sel=[z for z in out if name=='all' or z['suite']==name or z['group']==name or name=='supported' and z['status']=='OK']
        summary[name]=dict(n=len(sel),status=dict(collections.Counter(z['status'] for z in sel)),tighter=[z['case'] for z in sel if z['bound_tighter']=='YES'],gap_old=str(sum(D(z['old_gap']) for z in sel)),gap_combined=str(sum(D(z['combined_gap']) for z in sel)),reduction=str(sum(D(z['gap_reduction']) for z in sel)),max_wall_s=max(float(z['wall_s']) for z in sel),max_rss_kib=max(int(z['rss_kib']) for z in sel))
    (DEST/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
