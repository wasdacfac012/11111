#!/usr/bin/env python3
"""Correctness and bounded exact-Pareto development tests; not official blind results."""
from benchmark import *
from small_exact import encode
from random import Random
from collections import Counter
import statistics

MODES=['brute','pareto','affine','envelope']
def medium(seed,n,kind):
    z=Random(seed)
    order=list(range(n));z.shuffle(order)
    rank={j:k for k,j in enumerate(order)}
    initial=z.randrange(1,200001)
    q=[z.randrange(100001)for _ in order]
    p=[z.randrange(1,10001)for _ in order]
    o=[z.randrange(50001)for _ in order]
    f=[z.randrange(1,10001)for _ in order]
    g=[[0 if i==j else z.randrange(100001) for j in order]for i in order]
    r=[[0 if i==j else (g[i][j]//100 if kind=='correlated' else z.randrange(1001)) for j in order]for i in order]
    edges=[]
    if kind in ('medium_window','dense','narrow','correlated'):
        density={'medium_window':.07,'dense':.48,'narrow':.12,'correlated':.15}[kind]
        edges=[(i,j)for i in order for j in order if rank[i]<rank[j] and z.random()<density]
    elif kind=='chains':
        chains=[order[i::3] for i in range(3)]
        edges=[(a,b)for ch in chains for a,b in zip(ch,ch[1:])]
    if kind=='flat':o=[3*x for x in p]
    if kind in ('medium_window','dense','chains','narrow','correlated'):
        width={'medium_window':n//4,'dense':n//3,'chains':n//3,'narrow':2,'correlated':n//3}[kind]
        w=[(max(0,rank[j]-z.randrange(width+1)),min(n-1,rank[j]+z.randrange(width+1))) for j in range(n)]
    else:w=[(0,n-1)]*n
    base=initial*sum(p)+sum(a*b for a,b in zip(o,f))
    bc=base+sum(o[a]*p[b]for t,a in enumerate(order)for b in order[t+1:])
    B=bc if kind in ('flat','correlated') else bc+int(.08*bc)
    return Problem(n,initial,B,q,o,p,f,g,r,edges,w)

def run_all():
    dest=BASE/'pareto_exact_bench'
    dest.mkdir(exist_ok=True);(dest/'medium_inputs').mkdir(exist_ok=True)
    small=BASE/'small_exact'
    small_oracle={x['case']:Decimal(x['opt_score'])for x in csv.DictReader((small/'results.csv').open())}
    test_cases=[(f,'small',small_oracle[f.stem],MODES) for f in sorted((small/'inputs').glob('*.in'))]
    desc=[(10,'open'),(12,'medium_window'),(14,'medium_window'),(16,'dense'),(18,'chains'),(18,'open'),(22,'chains'),(22,'open'),(22,'flat'),(22,'narrow'),(22,'correlated')]
    for i,(n,k) in enumerate(desc):
        f=dest/'medium_inputs'/f'M{i:02}_{k}.in'
        f.write_bytes(encode(medium(20261220100+i,n,k)))
        test_cases.append((f,k,None,MODES if (n<=12 or k in ('dense','narrow','chains')) else MODES[1:]))
    rows=[]
    cpu=max(os.sched_getaffinity(0))
    for rnd in (1,2):
        folder=dest/f'r{rnd}';folder.mkdir(exist_ok=True)
        for f,kind,opt,modes in test_cases:
            if rnd==2:modes=modes[::-1]
            for mode in modes:
                out=folder/f'{f.stem}.{mode}.out';err=folder/f'{f.stem}.{mode}.err'
                s=limited_run([str(BASE/'bin'/'pareto_exact'),mode,'3.65'],f,str(out),str(err),4.30,cpu)
                p=read_problem(str(f))
                d={}
                try:d=json.loads(err.read_text())
                except Exception:pass
                if s['status']=='OK':
                    s.update(validator(f,out,str(BASE/'bin'/'scorer')))
                    if s['status']=='OK':
                        v=score_order(p,parse_output(out),True)['score']
                        if d:
                            with localcontext()as c:
                                c.prec=70
                                lo=Decimal(d['raw_lo'])*100/Decimal(d['raw_scale'])/d['normalizer']
                                hi=Decimal(d['raw_upper'])*100/Decimal(d['raw_scale'])/d['normalizer']
                                assert lo<=v<=hi, (f,mode,lo,v,hi)
                        if opt is not None:
                            assert abs(v-opt)<Decimal('1e-45'),(f,mode,v,opt)
                            assert d['global_exact'],(f,mode,d)
                        s['decimal_score']=str(v)
                row=dict(case=f.stem,n=p.n,kind=kind,mode=mode,round=rnd,affinity=cpu,sha256=sha(f),**s)
                row.update({f'cert_{k}':v for k,v in d.items()})
                rows.append(row)
                if kind!='small':
                    print(rnd,f.stem,mode,s['status'],d.get('proof'),s['wall_s'],s['rss_kib'],d.get('expanded_labels'),s.get('score'),flush=True)
        print('round',rnd,'completed',len(rows),flush=True)
        save_csv(dest/'runs.csv',rows)
    for kind in ('small','medium'):
        subset=[r for r in rows if (r['kind']=='small')==(kind=='small')]
        for m in MODES:
            rs=[r for r in subset if r['mode']==m]
            print(kind,m,'runs',len(rs),'statuses',dict(Counter(r['status'] for r in rs)),'proof',dict(Counter(r.get('cert_proof','missing')for r in rs)),
                  'medwall',statistics.median(r['wall_s']for r in rs),'peakRSS',max(r['rss_kib']for r in rs),
                  'expanded',sum(int(r.get('cert_expanded_labels',0))for r in rs),'score_sum',sum(r['score']for r in rs))
if __name__=='__main__':run_all()
