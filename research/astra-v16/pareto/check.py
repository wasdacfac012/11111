"""Independent exhaustive check of integer components, score and envelope joins."""
import random, decimal, itertools, io, collections, sys, subprocess, json
from pathlib import Path
decimal.getcontext().prec=60
D=decimal.Decimal
exe=Path(sys.argv[1]).resolve()
M=int(sys.argv[2]) if len(sys.argv)>2 else 420
def fmt(x): return f'{x//1000}.{x%1000:03d}'
counts=collections.Counter()
for t in range(M):
    z=random.Random(279641*t+345)
    n=t%7+2
    ids=list(range(n))
    ref=z.sample(ids,n)
    init=z.randint(1,200000)
    q=[z.randrange(100001) for _ in ids]
    o=[z.randint(0,50000) for _ in ids]
    p=[z.randint(1,10000) for _ in ids]
    h=[z.randint(1,10000) for _ in ids]
    w=[(z.randint(0,i),z.randint(i,n-1)) for i in map(ref.index,ids)]
    pred=[(x,y) for x in ids for y in ids if ref.index(x)<ref.index(y) and z.random()<0.17]
    if t%2==0:w=[(0,n-1)]*n
    if t%3==0:pred=[]
    if t%4==0:o=[p[i]*2 for i in ids]
    if t%13==0:o=[0]*n
    if t%17==0:q=[0]*n
    g=[[0 if i==j or t%11==0 else z.randrange(100001) for j in ids] for i in ids]
    r=[[0 if i==j else (z.randrange(1001) if t%5 else g[i][j]//100) for j in ids] for i in ids]
    def price(seq):
        c=init;s=0
        for x in seq:s+=p[x]*c+o[x]*h[x];c+=o[x]
        return s
    B=price(ref)+z.choice([0,0,10**8,10**14])
    lines=[f'{n} {init} {B}']+[f'{fmt(q[i])} {o[i]} {p[i]} {h[i]}' for i in ids]
    lines+=[' '.join(map(fmt,row)) for row in g+r]+[str(len(pred))]+[f'{i+1} {j+1}' for i,j in pred+w]
    proc=subprocess.run([exe,'3.95','audit',*sys.argv[3:]],input='\n'.join(lines)+'\n',text=True,capture_output=True)
    assert proc.returncode==0,(t,proc.stderr)
    for chunk in proc.stderr.split():
        name,val=chunk.split('=')
        if name=='mode':counts['mode_'+val]+=1
        if name in ('expanded' ,'dropped','kept','filter','profile','loose','checks','pairs','queries','series'):counts[name]+=int(val)
    sol=tuple(int(x)-1 for x in proc.stdout.split())
    assert sorted(sol)==ids
    target=None;best=-1
    Q=sum(q)
    for seq in itertools.permutations(ids):
        counts['permutations']+=1
        if any(not w[i][0]<=j<=w[i][1] for j,i in enumerate(seq)):continue
        if any(seq.index(i)>seq.index(j) for i,j in pred):continue
        c=price(seq)
        if c>B:continue
        counts['feasible']+=1
        X=Q+sum(g[i][j] for i,j in zip(seq,seq[1:]))
        R=sum(r[i][j] for i,j in zip(seq,seq[1:]))
        # Compute the combined exponent once, avoiding separate rounding.
        val=X*(-D(500000*c+B*R)/D(500000*B)).exp()
        if val>best:best=val
        if seq==sol:target=val
    assert target is not None and target==best,(t,target,best)
    counts['cases']+=1
print(json.dumps(counts,sort_keys=True,indent=2))
