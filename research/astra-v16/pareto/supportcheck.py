"""Independent exact support, tie-set and nonlinear regret tests."""
from pathlib import Path
from support_metrics import certificate
import decimal, itertools, subprocess, random, collections, sys, json, math
decimal.getcontext().prec=70
D=decimal.Decimal
exe=Path(sys.argv[1]).resolve()
def fmt(x):return f'{x//1000}.{x%1000:03d}'
counts=collections.Counter()
for k in range(int(sys.argv[2]) if len(sys.argv)>2 else 420):
    n=k%7+2;ids=tuple(range(n));z=random.Random(18762*k+912034)
    w=[(z.randint(0,i),z.randint(i,n-1)) if k%3 else (0,n-1) for i in ids]
    pre=[(i,j) for i in ids for j in range(i+1,n) if k%5 and z.random()<.16]
    q=[z.randint(0,100000) for i in ids]
    a=[z.randint(0,50000) for i in ids]
    b=[z.randint(1,10000) for i in ids]
    R=[[z.randint(0,1000) if i!=j else 0 for i in ids] for j in ids]
    G=[[z.randint(0,100000) if i!=j else 0 for i in ids] for j in ids]
    if k%4 in (0,1):
        # Force many supported ties at the same H=500000.
        a=b[:];G=[row[:] for row in R]
        Q=500000-500*(n-1)
        q=[max(0,min(100000,Q-i*100000)) for i in ids]
        if k%4==1:
            x,y=z.sample(ids,2); G[x][y]=min(100000,G[x][y]+1)
    if k%31==0:q=[0]*n;G=[[0]*n for i in ids]
    B=10**12
    K=500000*B
    Q=sum(q)
    inp=[f'{n} 100 {B}']+[f'{fmt(q[i])} {a[i]} {b[i]} 1' for i in ids]
    inp+=[' '.join(map(fmt,row)) for row in G+R]+[str(len(pre))]+[f'{i+1} {j+1}'for i,j in pre+w]
    proc=subprocess.run([exe,'3.9'],input='\n'.join(inp)+'\n',capture_output=True,text=True)
    assert proc.returncode==0,(k,proc.stderr)
    mode,gap=certificate(proc.stderr,Q+100000*(n-1))
    data={v[0]:int(v[1]) for v in [s.split('=')for s in proc.stderr.split()]if v[0]!='sec' and v[1]!='inf'}
    sol=tuple(int(x)-1 for x in proc.stdout.split())
    scores=[];xs=[];truth=None;best=-1
    u=data['u'];v=data['v']
    for seq in itertools.permutations(ids):
        counts['permutations']+=1
        if any(not w[i][0]<=t<=w[i][1] for t,i in enumerate(seq)):continue
        if any(seq.index(i)>=seq.index(j) for i,j in pre):continue
        counts['feasible']+=1
        C=sum((100+sum(a[x] for x in seq[:j]))*b[i]+a[i] for j,i in enumerate(seq))
        X=Q+sum(G[i][j] for i,j in zip(seq,seq[1:]))
        J=500000*C+B*sum(R[i][j] for i,j in zip(seq,seq[1:]))
        val=D(100)*X/(Q+100000*(n-1))*(-D(J)/K).exp()
        scores.append(u*X-v*J);xs.append(X)
        best=max(best,val)
        if seq==sol:truth=val;assert data['x']==X and data['j']==J
    assert truth!=None and best<=truth+D(gap.numerator)/gap.denominator,(k,proc.stderr,truth,best,gap)
    order=sorted(set(scores),reverse=True)
    assert order[0]==data['first']
    assert (order[0]-order[1] if len(order)>1 else None)==data.get('secondGap')
    same={x for x,h in zip(xs,scores) if h==data['first']}
    assert data['supportLow'] in same and data['supportHigh'] in same
    for a0,z0 in [(xs,'allGCD'),(same,'supportGCD')]:
        u0=min(a0)
        assert data[z0]==math.gcd(*(x-u0 for x in a0))
    assert data['tieLow']==max(x for x in same if x*u<=K*v)
    assert data['tieHigh']==min(x for x in same if x*u>=K*v)
    if data['tieExact']:
        assert truth==max(D(100)*x/(Q+100000*(n-1))*(-D((u*x-data['first'])//v)/K).exp()for x in same) if v else True
    counts['cases']+=1;counts[mode]+=1
print(json.dumps(counts,indent=2))
