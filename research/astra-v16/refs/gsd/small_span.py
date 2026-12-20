"""Projection test extending tight/small.py. Generate + verify + independently check all feasible routes."""
import csv,io
from itertools import permutations
import random, subprocess as sp, sys, tempfile, math, json
from pathlib import Path
from decimal import Decimal as D, getcontext
getcontext().prec=64
T=10**10
M=10**6
def test(seed,gen,chk,root):
    rng=random.Random(seed)
    n=5+seed%4
    a=[rng.randrange(7) for i in range(n)]
    p=[rng.randint(1,10) for i in range(n)]
    q=[rng.randint(30000,100000) for i in range(n)]
    fixed=200000*sum(p)+sum(a)
    m=range(n)
    def bill(v):
        out=0
        s=fixed
        for i in v:s+=out*p[i];out+=a[i]
        return s
    g=[[rng.randrange(25) for j in m]for i in m]
    r=[[rng.randrange(5) for j in m]for i in m]
    edges=[(i,j)for i in m for j in m if i<j and rng.random()<.12]
    B=bill(m)+rng.randrange(6)
    w=[(rng.randrange(i+1),rng.randrange(i,n)) if seed%3==0 else(0,n-1)for i in m]
    def fmt(v):return f"{v//1000}.{v%1000:03d}"
    content=[f"{n} 200000 {B}"]+[f"{fmt(q[i])} {a[i]} {p[i]} 1" for i in m]
    for mat in (g,r):content.extend(" ".join(map(fmt,row)) for row in mat)
    content.append(str(len(edges)));content.extend(f"{i+1} {j+1}" for i,j in edges+w)
    inp=("\n".join(content)+"\n").encode()
    pred=[set() for i in m]
    def close():
        for j in m:
            for i in m:
                if j in pred[i]:pred[i]|=pred[j]
    for i,j in edges:pred[j].add(i)
    close()
    lo=[max(len(pred[i]),w[i][0])for i in m]
    hi=[min(n-1-sum(i in pp for pp in pred),w[i][1])for i in m]
    for _ in m:
        for i,j in edges:lo[j]=max(lo[j],lo[i]+1);hi[i]=min(hi[i],hi[j]-1)
    for i in m:
        for j in m:
            if i!=j and hi[i]<=lo[j]:pred[j].add(i)
    while True:
        close()
        low=fixed
        for i in m:
            for j in range(i+1,n):
                x=a[i]*p[j];y=a[j]*p[i]
                low+=x if i in pred[j] else y if j in pred[i] else min(x,y)
        new=[(i,j)for i in m for j in m if i!=j and i not in pred[j] and j not in pred[i] and a[j]*p[i]-a[i]*p[j]>B-low]
        if not new:break
        for i,j in new:pred[j].add(i)
    H=sum(q)+rng.randint(0,25*n)
    mu=rng.choice([M,M,2*M,5*M])
    pairs=[];charge=[0]*(n+1)
    for i in m:
        for j in range(i+1,n):
            if i in pred[j] or j in pred[i]:continue
            d=a[j]*p[i]-a[i]*p[j]
            u,v=(i,j)if d>=0 else(j,i)
            amount=(T//M)*mu*abs(d)//B
            x=[amount//4+rng.randint(-9000,9000)for _ in range(3)]
            x.append(amount-sum(x));pairs.append([u,v]+x)
            charge[u]+=abs(x[0])+abs(x[1]);charge[v]+=abs(x[2])+abs(x[3])
    # Safe negative dual potentials for all arcs, irrespective of window filtering.
    u=[-((max(g[i])*T+H-1)//H)-charge[i]-max(charge)for i in m]+[-max(charge)]
    path=root/'prices';cert=root/'proof'
    with path.open('w')as f:
        print(n,H,mu,0,(T//M)*(mu-M)-(T//M)*mu*low//B,-sum(u),0,len(pairs),0,file=f)
        for z in pairs:print(*z,file=f)
        for i,t in enumerate(u):print(t,0,i,file=f)
    k=rng.randint(2,n-1);cap=rng.choice([350000,1700000,3200000,5500000,9800000])
    def cmd(args):
        u=sp.run(args,input=inp,capture_output=True)
        if u.returncode:raise RuntimeError((seed,u.stderr.decode(),u.stdout.decode()))
        return u.stdout.decode().split()
    left=cmd([gen,path,str(k),str(cap),'12',str(max(cap-100000,1)),cert])
    right=cmd([chk,path,cert]);assert right[6:8]==left[5:7] and right[8]==left[3] and right[10]==left[7]
    result=sp.run([sys.argv[4],path,cert],input=inp,capture_output=True,check=True)
    rows=list(csv.DictReader(io.StringIO(result.stdout.decode())))
    assert rows[0]['mode']=='base' and int(rows[0]['total'])==int(left[6])
    raised=max(int(row['total']) for row in rows)
    bound=int(right[6])*k-raised
    tested=valid=0;best=D(-1)
    for v in permutations(m):
        tested+=1
        if any(not w[i][0]<=t<=w[i][1]for t,i in enumerate(v)):continue
        if any(v.index(i)>v.index(j) for i,j in edges):continue
        C=bill(v)
        if C>B:continue
        valid+=1
        G=sum(g[i][j]for i,j in zip(v,v[1:]));R=sum(r[i][j]for i,j in zip(v,v[1:]))
        lhs=T*k*(G*B*500000-R*H*B-C*H*500000)
        assert lhs<=bound*H*B*500000,(seed,lhs,bound)
        score=D(100)*(sum(q)+G)/(sum(q)+100000*(n-1))*(-D(C)/B-D(R)/500000).exp()
        best=max(best,score)
    assert valid and best<=min(D(row['upper']) for row in rows),(seed,best,right)
    return tested,valid,int(any(int(r['conflict']) for r in rows)),int(left[3]),int(raised>int(right[7]))
if __name__=='__main__':
    with tempfile.TemporaryDirectory()as x:
        rows=[test(seed,sys.argv[1],sys.argv[2],Path(x))for seed in range(1,1+int(sys.argv[3]))]
    print(json.dumps(dict(cases=len(rows),orders=sum(x[0]for x in rows),feasible=sum(x[1]for x in rows),enumerated_spans=sum(x[3]for x in rows),positive_conflicts=sum(x[2]for x in rows),strict_drop=sum(x[4]for x in rows),violations=0)))
