"""Exhaustion of the entire disjoint 2/3-cycle family for size 2..5."""
import sys,subprocess,itertools,random,tempfile,json,decimal
from pathlib import Path
D=decimal.Decimal
decimal.getcontext().prec=60
exe=Path(sys.argv[1]).resolve()
def family(z):
 n=len(z);p=[0]*(n+1)
 for i,j in zip((-1,)+z,z+(n,)):p[i+1]=j
 seen=set()
 for i in range(n+1):
    if i in seen:continue
    l=0
    while i not in seen:
        seen.add(i);l+=1;i=p[i]
    if l>3:return False
 return True
def fmt(x):return f'{x//1000}.{x%1000:03d}'
tot=0;feas=0;restricted=0;wins=0
for k in range(500):
 rng=random.Random(151640+k);n=k%4+2;ids=tuple(range(n))
 w=[(rng.randint(0,i),rng.randint(i,n-1)) if k%3 else (0,n-1) for i in ids]
 pre=[(i,j) for i in ids for j in range(i+1,n) if k%5 and rng.random()<.14]
 G=[[0 if i==j else rng.randint(0,100000) for j in ids]for i in ids]
 R=[[0 if i==j else rng.randint(0,1000) for j in ids]for i in ids]
 inp=[f'{n} 1 10000']+['100 1 1 1']*n+[' '.join(map(fmt,row)) for row in G+R]+[str(len(pre))]+[f'{u+1} {v+1}' for u,v in pre+w]
 def score(z):
    g=sum(G[i][j] for i,j in zip(z,z[1:]));r=sum(R[i][j] for i,j in zip(z,z[1:]))
    return (100000*n+g)*(-D(r)/500000).exp()
 feasible={}
 for z in itertools.permutations(ids):
    tot+=1
    if any(not w[i][0]<=t<=w[i][1] for t,i in enumerate(z)):continue
    if any(z.index(i)>z.index(j) for i,j in pre):continue
    feas+=1
    if family(z):restricted+=1;feasible[z]=score(z)
 with tempfile.NamedTemporaryFile(mode='w') as tmp:
    print(*(i+1 for i in ids),file=tmp,flush=True)
    proc=subprocess.run([exe,tmp.name,'3.9','6'],input='\n'.join(inp)+'\n',text=True,capture_output=True)
    assert proc.returncode==0,(k,proc.stderr)
    sol=tuple(int(i)-1 for i in proc.stdout.split())
    assert feasible.get(sol)==max(feasible.values()),(k,sol,feasible,proc.stderr)
    wins+=feasible[sol]>feasible[ids]
print(json.dumps(dict(cases=500,permutations=tot,feasible=feas,restricted=restricted,improved=wins)))
