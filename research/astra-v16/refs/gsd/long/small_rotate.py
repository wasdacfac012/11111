"""Exhaustive validation with independently generated signed orientation prices."""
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
    anchor=[rng.randint(0,80000) for i in range(n+1)]
    cert.write_text("ignored\n"+"".join(f"{i} 0\n" for i in anchor))
    rate=rng.randint(50000,300000)
    answer=cmd([gen,path,cert,str(k),str(rate),"1000000"])[0].split(",")
    assert answer[0] in ["proved","partial_path"]
    tested=valid=checked=0
    for v in permutations(m):
        tested+=1
        if any(not w[i][0]<=t<=w[i][1] for t,i in enumerate(v)):continue
        if any(v.index(i)>v.index(j) for i,j in edges):continue
        C=bill(v)
        if C>B:continue
        valid+=1
        G=sum(g[i][j]for i,j in zip(v,v[1:]));R=sum(r[i][j]for i,j in zip(v,v[1:]))
        if answer[0]=="proved":
            score=D(100)*(sum(q)+G)/(sum(q)+100000*(n-1))*(-D(C)/B-D(R)/500000).exp()
            assert score<=D(answer[-2]),(seed,score,answer)
            checked+=1
        # Separately check the strict boundary on signed, tied increments.
        vals=[rng.randrange(-2,3) for _ in range(n+1)]
        vals[-1]=-sum(vals[:-1])-1
        partial=[0]
        for x in vals[:-1]:partial.append(partial[-1]+x)
        start=max(range(n+1),key=lambda j:(partial[j],j))
        ordered=vals[start:]+vals[:start]
        assert all(sum(ordered[:t])<0 for t in range(1,n+2))
    assert valid
    return tested,valid,checked,int(answer[0]=="proved")
if __name__=="__main__":
    with tempfile.TemporaryDirectory() as work:
        rows=[test(i,sys.argv[1],None,Path(work)) for i in range(1,1+int(sys.argv[2]))]
    print(json.dumps(dict(cases=len(rows),orders=sum(r[0] for r in rows),feasible=sum(r[1]for r in rows),certificates=sum(r[3]for r in rows),nonlinear_checks=sum(r[2]for r in rows),violations=0)))
