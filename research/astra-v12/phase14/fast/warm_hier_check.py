"""Compare against independent brute enumeration of the restricted tree family.
Also audit archived development parent pairs. No blind use, no computed answers in solver.
Run at repository root: taskset -c 4 python phase14/fast/warm_hier_check.py
"""
import csv, random, itertools, json, sys, subprocess, pathlib, tempfile, time
sys.path.insert(0,'phase12')
from benchmark import score_order, read_problem, parse_output
ROOT=pathlib.Path('.')
BIN='./phase14/bin/warm_hier'
OUT=ROOT/'phase14/fast'
def run(inpath,p,q):
    with open(inpath,'rb') as inp:
        t=time.monotonic(); r=subprocess.run([BIN,str(p),str(q)],stdin=inp,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=4)
    assert r.returncode==0,r.stderr
    dd=json.loads(r.stderr);dd['wall']=time.monotonic()-t
    seq=[int(x)-1 for x in r.stdout.split()]
    check=score_order(read_problem(inpath),seq,True)
    assert abs(float(check['score'])-dd['score'])<1e-10,(dd,check)
    return dd,seq
def family(a,b):
    """Set-based independent strong-interval implementation (not O(n²))."""
    n=len(a); nxt=dict(zip(b,b[1:])); blocks=[]
    for i,u in enumerate(a):
        if i==0 or nxt.get(a[i-1],-1)!=u: blocks.append([])
        blocks[-1].append(u)
    m=len(blocks); index={u:i for i,blk in enumerate(blocks) for u in blk}
    bb=[x for i,x in enumerate([index[u] for u in b]) if i==0 or index[b[i-1]]!=x]
    def intervals(x):
        return {frozenset(x[i:j]) for i in range(m) for j in range(i+1,m+1)}
    com=intervals(list(range(m))) & intervals(bb)
    strong={x for x in com if all(not (x&y and x-y and y-x) for y in com)}
    bi={u:i for i,u in enumerate(bb)}
    def choices(s):
        if len(s)==1:return [tuple(blocks[next(iter(s))])]
        sub=[x for x in strong if x < s and not any(x < y < s for y in strong)]
        aa=sorted(sub,key=min);zz=sorted(sub,key=lambda x:min(bi[u] for u in x))
        def comb(items):
            for xs in itertools.product(*(choices(x) for x in items)):yield sum(xs,())
        def rev(items):
            if len(items)==1:return choices(items[0])
            p=rev(items[:len(items)//2]);q=rev(items[len(items)//2:])
            return list({x+y for x,y in itertools.product(p,q)}|{y+x for x,y in itertools.product(p,q)})
        if len(aa)>2 and zz==aa[::-1]:return rev(aa)
        return list(set(comb(aa))|set(comb(zz)))
    return choices(frozenset(range(m)))
def micro():
    rng=random.Random(190151);cases=144;valid=0;winReject=budgetReject=0;largest=0;improved=0;nonparent=0
    with tempfile.TemporaryDirectory()as td:
        d=pathlib.Path(td);p=d/'a';q=d/'b';inp=d/'i'
        for case in range(cases):
            n=rng.randrange(4,10);a=list(range(n));rng.shuffle(a);b=a[:]
            if case%4==0:b.reverse()
            elif case%4==1:
                cut=n//2;b=b[cut:]+b[:cut]
                b[:n-cut]=b[:n-cut][::-1]
            else:rng.shuffle(b)
            pa={u:i for i,u in enumerate(a)};pb={u:i for i,u in enumerate(b)}
            preced=[(u,v) for u in a for v in a if pa[u]<pa[v] and pb[u]<pb[v] and rng.random()<.45]
            win=[(max(0,min(pa[u],pb[u])-rng.randrange(2)),min(n-1,max(pa[u],pb[u])+rng.randrange(2))) for u in range(n)] if case%3 else [(0,n-1)]*n
            initial=rng.randrange(1,100);jobs=[(rng.randrange(1,100),rng.randrange(0,51),rng.randrange(1,11),rng.randrange(1,11))for _ in a]
            def cost(s):
                v=0;c=initial
                for u in s: _,o,f,y=jobs[u];v+=c*f+o*y;c+=o
                return v
            budget=max(cost(a),cost(b))+(0 if case%2 else 100000)
            gain=[[rng.randrange(0,101)for _ in a]for _ in a]
            risk=[[rng.randrange(0,2)for _ in a]for _ in a]
            rows=[f'{n} {initial} {budget}']+[' '.join(map(str,j))for j in jobs]+[' '.join(map(str,r))for r in gain+risk]+[str(len(preced))]+[f'{u+1} {v+1}'for u,v in preced]+[f'{l+1} {r+1}'for l,r in win]
            inp.write_text('\n'.join(rows)+'\n');p.write_text(' '.join(str(u+1)for u in a));q.write_text(' '.join(str(u+1)for u in b));read_problem.cache_clear()
            prob=read_problem(inp);fs=set(family(a,b));assert tuple(a)in fs and tuple(b)in fs
            largest=max(largest,len(fs));expected=max(score_order(prob,a,True)['score'],score_order(prob,b,True)['score'])
            base=expected
            for s in fs:
                pos={u:i for i,u in enumerate(s)}
                assert all(pos[u]<pos[v]for u,v in preced),(a,b,s,preced)
                if not all(l<=pos[u]<=r for u,(l,r)in enumerate(win)):winReject+=1;continue
                if cost(s)>budget:budgetReject+=1;continue
                expected=max(expected,score_order(prob,s,True)['score']);valid+=1
            dd,seq=run(inp,p,q)
            assert dd['complete_restricted_front']==1 and tuple(seq)in fs,(case,dd,seq)
            got=score_order(prob,seq,True)['score']
            assert abs(got-expected)<1e-25,(case,got,expected,a,b,seq)
            improved+=expected>base
            nonparent+=tuple(seq)not in (tuple(a),tuple(b))
    res=dict(cases=cases,legal_children=valid,window_rejected=winReject,budget_rejected=budgetReject,maximum_family=largest,improved_over_both=improved,nonparent=nonparent)
    (OUT/'warm_hier_micro.json').write_text(json.dumps(res,indent=2)+'\n');print('micro',res,flush=True)
def dev():
    rows=[];base=ROOT/'phase13/v47_vs_mixed_dev'
    for p in sorted((base/'r1').glob('*.baseline.out')):
        name=p.name.split('.')[0];q=p.with_name(name+'.candidate.out');inp=ROOT/'phase12/dev/inputs'/f'{name}.in'
        try:
            dd,_=run(inp,p,q);dd['pair']='baseline_vs_v47_r1';dd['case']=name;dd['status']='OK'
            dd['delta']=dd['score']-max(dd['score_a'],dd['score_b'])
        except Exception as e:dd=dict(case=name,pair='baseline_vs_v47_r1',status='ERROR',error=str(e))
        rows.append(dd)
    # Compare two baseline random seeds (same classifier).
    for p in sorted((base/'r1').glob('*.baseline.out')):
        name=p.name.split('.')[0];q=base/'r2'/p.name;inp=ROOT/'phase12/dev/inputs'/f'{name}.in'
        try:
            dd,_=run(inp,p,q);dd['pair']='baseline_r1_vs_r2';dd['case']=name;dd['status']='OK';dd['delta']=dd['score']-max(dd['score_a'],dd['score_b'])
        except Exception as e:dd=dict(case=name,pair='baseline_r1_vs_r2',status='ERROR',error=str(e))
        rows.append(dd)
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with (OUT/'warm_hier_dev.csv').open('w')as f:
        wr=csv.DictWriter(f,fields);wr.writeheader();wr.writerows(rows)
    for pair in sorted({r['pair'] for r in rows}):
        aa=[r for r in rows if r['pair']==pair];ok=[r for r in aa if r['status']=='OK']
        print(pair,dict(total=len(aa),ok=len(ok),complete=sum(r['complete_restricted_front']for r in ok),improved=sum(r['delta']>1e-12 for r in ok),
            gain=sum(r['delta']for r in ok),maxdelta=max(r['delta']for r in ok),avg_choices=sum(r['choices']for r in ok)/len(ok),avg_shifted=sum(r['shifted_choices']for r in ok)/len(ok),
            peak=max(r['peak']for r in ok),max_time=max(r['wall']for r in ok)),flush=True)
if __name__=='__main__':
    micro()
    dev()
