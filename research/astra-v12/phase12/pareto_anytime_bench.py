#!/usr/bin/env python3
"""Two-round fixed compare: exact Pareto vs pre-/post-frontier guided complete DFS.
The previous 11 medium files are development; six new independent seeds are
held out for this exact solver only. This is not the project's main blind test.
"""
from benchmark import *
from pareto_exact_bench import medium,encode
from collections import Counter
import statistics

dest=BASE/'pareto_anytime_bench'
dest.mkdir(exist_ok=True);(dest/'heldout_inputs').mkdir(exist_ok=True)
new=[(16,'open'),(18,'open'),(20,'medium_window'),(22,'open'),(22,'flat'),(22,'correlated')]
for i,(n,kind) in enumerate(new):
    p=dest/'heldout_inputs'/f'H{i:02}_{kind}.in'
    p.write_bytes(encode(medium(20261220250+i,n,kind)))
dev=sorted((BASE/'pareto_exact_bench'/'medium_inputs').glob('*.in'))
test=[(f,'development')for f in dev]+[(f,'heldout')for f in sorted((dest/'heldout_inputs').glob('*.in'))]
cpu=max(os.sched_getaffinity(0));rows=[]
for rnd in (1,2):
    folder=dest/f'r{rnd}';folder.mkdir(exist_ok=True)
    for f,role in test:
        names=['pareto_exact','pareto_anytime']
        if rnd==2:names.reverse()
        for name in names:
            out=folder/f'{f.stem}.{name}.out';err=folder/f'{f.stem}.{name}.err'
            stats=limited_run([str(BASE/'bin'/name),'envelope','3.65'],f,str(out),str(err),4.30,cpu)
            d={}
            try:d=json.loads(err.read_text())
            except Exception:pass
            p=read_problem(str(f))
            if stats['status']=='OK':
                stats.update(validator(f,out,str(BASE/'bin'/'scorer')))
                if stats['status']=='OK':
                    v=score_order(p,parse_output(out),True)['score']
                    with localcontext()as c:
                        c.prec=70
                        lo=Decimal(d['raw_lo'])*100/Decimal(d['raw_scale'])/d['normalizer']
                        hi=Decimal(d['raw_upper'])*100/Decimal(d['raw_scale'])/d['normalizer']
                        assert lo<=v<=hi,(f,name,lo,v,hi)
                    stats.update(decimal_score=str(v))
            row=dict(case=f.stem,role=role,n=p.n,mode=name,round=rnd,affinity=cpu,sha256=sha(f),**stats)
            row.update({f'cert_{k}':v for k,v in d.items()})
            rows.append(row)
            print(rnd,role,f.stem,name,stats['status'],d.get('proof'),stats['wall_s'],stats['rss_kib'],stats.get('score'),d.get('global_upper'),flush=True)
    save_csv(dest/'runs.csv',rows)
# Compare certificate against every other valid incumbent in its case, both rounds.
for r in rows:
    if r['status']!='OK':continue
    if r.get('cert_global_exact'):
        for z in rows:
            if z['case']==r['case'] and z['status']=='OK':
                assert Decimal(z['decimal_score'])<=Decimal(r['decimal_score']),(r,z)
for role in ('development','heldout'):
    for name in ('pareto_exact','pareto_anytime'):
        a=[r for r in rows if r['role']==role and r['mode']==name]
        print(role,name,'runs',len(a),'status',dict(Counter(r['status']for r in a)),'proof',dict(Counter(r.get('cert_proof','missing')for r in a)),
              'medwall',statistics.median(r['wall_s']for r in a),'peakRSS',max(r['rss_kib']for r in a),
              'expanded',sum(int(r.get('cert_expanded_labels',0))for r in a),'score_sum',sum(r['score']for r in a))
