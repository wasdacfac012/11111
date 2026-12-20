import itertools,random,csv
from pathlib import Path
h=Path(__file__).resolve().parent
rng=random.Random(51239)
def dig(a,b):return a[0]*b[1]
def c(a,b):return min(dig(a,b),dig(b,a))
def total(a,b):return a[0]+b[0],a[1]+b[1]
def check(x):
    n=len(x)
    def bill(p):return sum(dig(x[i],x[j]) for i,j in itertools.combinations(p,2))
    def delta(i,j):
        return dig(x[i],x[j])-c(x[i],x[j])+sum(c(total(x[i],x[j]),x[k])-c(x[i],x[k])-c(x[j],x[k]) for k in range(n)if k!=i and k!=j)
    def adjust(e,f):
        a,b=x[e[0]],x[e[1]];p,q=x[f[0]],x[f[1]]
        return c(total(a,b),total(p,q))+c(a,p)+c(a,q)+c(b,p)+c(b,q)-c(total(a,b),p)-c(total(a,b),q)-c(a,total(p,q))-c(b,total(p,q))
    base=sum(c(i,j)for i,j in itertools.combinations(x,2))
    d={(i,j):delta(i,j)for i,j in itertools.permutations(range(n),2)}
    R=list(range(n));rng.shuffle(R)
    locks=list(zip(R[::2],R[1::2]))
    expected={};count=0;worst=0
    for mask in range(1<<len(locks)):
        q=[e for j,e in enumerate(locks)if mask>>j&1]
        expected[mask]=base+sum(d[e]for e in q)+sum(adjust(e,f)for e,f in itertools.combinations(q,2))
    cheap=[10**30]*len(expected)
    for p in itertools.permutations(range(n)):
        b=bill(p);edges=list(zip(p,p[1:]));count+=1
        add=sum(d[e]for e in edges)
        assert add<=4*(b-base)
        if b>base:worst=max(worst,add/(b-base))
        valid=sum(1<<j for j,e in enumerate(locks)if e in edges)
        mask=valid
        while True:
            cheap[mask]=min(cheap[mask],b)
            if not mask:break
            mask=(mask-1)&valid
    assert all(cheap[i]==v for i,v in expected.items())
    return [n,count,len(cheap),worst]
with (h/'merge_check.csv').open('w')as f:
    w=csv.writer(f);w.writerow(['n','perms','subsets','maxratio']);rows=[]
    for n in range(2,9):
        for _ in range(5):
            r=check([(rng.randint(0,50000),rng.randint(1,10000))for i in range(n)])
            w.writerow(r);rows.append(r)
    x=[(0,10000),(5050,5000),(50,100),(151,100),(5000,5000),(20100,10000)]
    r=check(x);w.writerow(r);rows.append(r)
    print(len(rows),sum(r[1]for r in rows),sum(r[2]for r in rows),max(r[3]for r in rows),r)
