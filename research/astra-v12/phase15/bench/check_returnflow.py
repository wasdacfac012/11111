"""Small independent exhaustive verifier for equal-rate price cuts, both types."""
import re
import itertools as it,random,tempfile,subprocess,json,hashlib,csv,os,sys
from pathlib import Path
from decimal import Decimal as D,getcontext
sys.dont_write_bytecode=True
getcontext().prec=60
P=Path(__file__).resolve().parent
os.chdir(P)
assert os.sched_getaffinity(0)=={6}
def fmt(v):return f'{v//1000}.{v%1000:03d}'
def one(seed):
 z=random.Random(seed);n=2+seed%7;idx=list(range(n));w=z.sample(idx,n)
 f=[z.randint(1,10000)for _ in idx];k=z.choice([0,1,2,4]);o=[k*p for p in f]
 q=[z.randint(10000,100000)for _ in idx];pout=[z.randint(1,10000)for _ in idx]
 if seed%8==0:q=[100000]*n
 G=[[z.randint(0,100000)if i!=j else 0 for j in idx]for i in idx]
 R=[[z.randint(0,1000)if i!=j else 0 for j in idx]for i in idx]
 if seed%5==0:R=[[v//100 for v in row] for row in G]
 L=z.randint(1,200000)
 fee=sum(f[j]*(L+sum(o[i]for i in w[:t]))+o[j]*pout[j] for t,j in enumerate(w))
 B=fee+z.choice([0,100000,10**13])
 full=seed%3==0
 E=[(i,j)for i in idx for j in idx if w.index(i)<w.index(j)and z.random()<(0 if seed%4==0 else .2)]
 win=[(0,n-1)if full else (z.randint(0,w.index(i)),z.randint(w.index(i),n-1))for i in idx]
 rows=[f'{n} {L} {B}']+[f'{fmt(q[i])} {o[i]} {f[i]} {pout[i]}'for i in idx]+[' '.join(map(fmt,u))for u in G+R]+[str(len(E))]+[f'{i+1} {j+1}'for i,j in E+win]
 inp=('\n'.join(rows)+'\n').encode()
 def val(s):
    assert len(s)==n and sorted(s)==idx
    if not all(win[j][0]<=t<=win[j][1]for t,j in enumerate(s)):return None
    if not all(s.index(i)<s.index(j)for i,j in E):return None
    bill=sum(f[j]*(L+sum(o[i]for i in s[:t]))+o[j]*pout[j] for t,j in enumerate(s))
    assert bill==fee<=B
    x=sum(q)+sum(G[i][j]for i,j in zip(s,s[1:]))
    risk=sum(R[i][j]for i,j in zip(s,s[1:]))
    return D(100)*x/(sum(q)+100000*(n-1))*(-D(bill)/B-D(risk)/500000).exp()
 with tempfile.TemporaryDirectory(dir=P)as d:
    h=Path(d)/'w.out';h.write_text(' '.join(str(i+1)for i in w)+'\n')
    bound=subprocess.run(['./returnflow',str(h),'3','2','10','1',str(0 if seed%2 else 3)],input=inp,capture_output=True,check=True)
    ub=D(bound.stdout.split()[3].decode());ap=D(bound.stdout.split()[2].decode())
    cdf=sum(int(q)for q in re.findall(r"cuts (\d+)",bound.stderr.decode()))
    gates=sum(int(q)for q in re.findall(r"noreturn (\d+)",bound.stderr.decode()))
    witness=val(w)
    total=ok=0;best=D(-1)
    for s in it.permutations(idx):
        total+=1;v=val(s)
        if v is None:continue
        ok+=1;best=max(best,v)
    assert D(0)<=witness<=best<=ub<=ap
    return dict(seed=seed,n=n,total=total,legal=ok,best=best,ub=ub,ap=ap,witness=witness,cuts=cdf,gates=gates,tighter=ub<ap)
rows=[]
for i in range(84):rows.append(one(1506102+i))
with open('returnflow_small.csv','w',newline='')as f:
 w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
print('PASS',len(rows),{k:sum(s[k]for s in rows)for k in ('total','legal','cuts','gates','tighter')})
