"""Adversarial integer tests for tiny tangent gaps and unsupported optima."""
import sys,subprocess,re,itertools,decimal,json
from pathlib import Path
exe=Path(sys.argv[1]).resolve()
decimal.getcontext().prec=100
D=decimal.Decimal
results=[]
def fm(x):return f'{x//1000}.{x%1000:03d}'
def run(name,B,Q,o,p,w,g,r,e,tests):
 n=len(o)
 q=[max(0,min(100000,Q-100000*i)) for i in range(n)]
 assert sum(q)==Q
 def fmt(m):return [' '.join(fm(m.get((i,j),0)) for j in range(n)) for i in range(n)]
 tok=[f'{n} 1 {B}']+[f'{fm(q[i])} {o[i]} {p[i]} 1' for i in range(n)]
 tok+=fmt(g)+fmt(r)+[str(len(e))]+[f'{i+1} {j+1}'for i,j in e+w]
 choices=[]
 for z in itertools.permutations(range(n)):
    if not all(w[i][0]<=k<=w[i][1] for k,i in enumerate(z)) or any(z.index(i)>=z.index(j) for i,j in e):continue
    C=sum(p[i]*(1+sum(o[j] for j in z[:k]))+o[i] for k,i in enumerate(z))
    if C>B:continue
    X=Q+sum(g.get(i,0) for i in zip(z,z[1:])); R=sum(r.get(i,0) for i in zip(z,z[1:]))
    J=500000*C+B*R
    S=D(100)*X/(Q+100000*(n-1))*(-D(J)/(500000*B)).exp()
    choices.append((S,z,X,J))
 def tang(m,H):return 500000*B*m[2]-H*m[3]
 ref=max(choices,key=lambda m:tang(m,Q+65000*(n-1)))
 H=ref[2];gap=max(tang(m,H)-tang(ref,H) for m in choices)
 best=max(m[0] for m in choices)
 for flag in ([],['no-focus']):
    p0=subprocess.run([exe,'3.90','audit']+flag,input='\n'.join(tok)+'\n',text=True,capture_output=True)
    assert p0.returncode==0,(name,p0.stderr)
    sol=tuple(int(x)-1 for x in p0.stdout.split())
    result=next(m for m in choices if m[1]==sol)
    assert result[0]==best,(name,p0.stderr,str(best-result[0]))
    if not flag:
        low,high=map(int,re.search('low=(\\d+) high=(\\d+)',p0.stderr).groups())
        if H and 'loose=1' in p0.stderr:
            assert all(low<=m[2]<=high for m in choices if m[0]>=ref[0]),(name,p0.stderr)
            assert (low==1 or 2*max(H,low-1)*gap<500000*B*(low-1-H)**2)
            assert (high==Q+100000*(n-1) or 2*max(H,high+1)*gap<500000*B*(high+1-H)**2)
        if tests is not None:assert gap==tests,(name,gap)
        results.append(dict(name=name,anchor=H,gap=gap,interval=[low,high],winner_X=result[2],best=str(best),feasible=len(choices)))
for d in (-1,0,1,500000000000):
 run('rise'+str(d),249999500000+d,499999,[0,1,0,0,0],[1]*5,[(0,1)]*2+[(i,i) for i in range(2,5)],{(1,0):1},{(1,0):1},[],max(d,0))
 run('fall'+str(d),250000500000+d,100000,[0,1]+[0]*5,[1]*7,[(0,1)]*2+[(i,i) for i in range(2,7)],{(0,1):1,**{(i,i+1):100000 for i in range(2,6)}},{(0,1):1},[],max(d,0))
run('all-zero',2,0,[0,0],[1,1],[(0,1)]*2,{},{},[],0)
run('ties',12,400000,[0]*4,[1]*4,[(0,3)]*4,{},{},[],0)
run('V11-unsupported',10000,100000,[0,36,34,0],[100,1,1,1],[(0,3)]*4,{(1,0):50000,(2,0):100000},{},[(1,2),(0,3),(2,3)],None)
print(json.dumps(results,indent=2))
