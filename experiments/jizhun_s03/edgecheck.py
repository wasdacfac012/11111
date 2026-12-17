"""Boundary tests for the uninstrumented, single-file solver."""
import subprocess as sp
from pathlib import Path as P
from random import Random
from itertools import permutations
from tempfile import TemporaryDirectory
from decimal import Decimal as D
from math import exp
import sys
def rawmat(a):return '\n'.join(' '.join(map(str,x))for x in a)+'\n'
def checks(src):
    r=Random(1627309)
    amount=0
    with TemporaryDirectory() as d:
        inp=P(d)/'i';out=P(d)/'o'
        def judge(data):
            nonlocal amount
            inp.write_text(rawmat(data))
            result=sp.run(['./'+src],input=inp.read_bytes(),capture_output=True,check=True,timeout=5)
            assert not result.stderr and len(result.stdout.splitlines())==1
            out.write_bytes(result.stdout)
            o=sp.run(['./scorer',str(inp),str(out)],capture_output=True,check=True,text=True)
            amount+=1
            return D(o.stdout.split('points: ')[-1])
        for n in [1,2,3,4,5,6,7,8,9]:
            for mode in range(6):
                perm=list(range(n));r.shuffle(perm)
                q=[0 if mode<3 else r.randrange(100001)for _ in perm]
                O=[0 if mode in [0,3] else 50000 if mode in [1,4]else r.randrange(50001) for _ in perm]
                I=[10000 if mode in [1,4]else r.randrange(1,10001)for _ in perm]
                T=[r.randrange(1,10001)for _ in perm]
                L=1 if mode==2 else 200000
                def cost(p):
                    k=L;z=0
                    for a in p:z+=I[a]*k+T[a]*O[a];k+=O[a]
                    return z
                B=cost(perm)
                s=[[0 if i==j or mode==0 else r.randrange(100001)for j in perm]for i in perm]
                h=[[0 if i==j else r.randrange(1001) for j in perm] for i in perm]
                dag=[(a,b) for j,a in enumerate(perm)for b in perm[j+1:] if mode%3 and r.random()<.27]
                w=[(0,n-1) if mode%3==0 else (r.randrange(perm.index(i)+1),r.randrange(perm.index(i),n))for i in range(n)]
                data=[[n,L,B],*[[q[i]/1000,O[i],I[i],T[i]]for i in range(n)],*[[x/1000 for x in line]for line in s],
                    *[[x/1000 for x in line]for line in h],[len(dag)],*[[i+1,j+1]for i,j in dag],*[[l+1,t+1]for l,t in w]]
                best=-1
                for p in permutations(range(n)):
                    if any(not(w[u][0]<=i<=w[u][1])for i,u in enumerate(p))or any(p.index(a)>p.index(b)for a,b in dag):continue
                    c=cost(p)
                    if c>B:continue
                    gain=sum(s[u][v]for u,v in zip(p,p[1:]))
                    risk=sum(h[u][v]for u,v in zip(p,p[1:]))
                    den=sum(q)+100000*(n-1)
                    target=(sum(q)+gain)/den if den else 1
                    best=max(best,100*target*exp(-c/B-2e-6*risk))
                val=judge(data)
                assert abs(float(val)-best)<1e-8,(src,mode,n,val,best)
        print(src,amount,'optimal on exhaustive small cases',flush=True)
        n=500
        row=[[100 if i!=j else 0 for j in range(n)]for i in range(n)]
        risk=[[1 if i!=j else 0 for j in range(n)]for i in range(n)]
        B=sum(10000*(200000+50000*j)+10000*50000 for j in range(n))
        data=[[n,200000,B],*[[100,50000,10000,10000]for _ in range(n)],*row,*risk,[n-1],*[[i+1,i]for i in range(1,n)],*[[n-i,n-i]for i in range(n)]]
        val=judge(data)
        assert abs(float(val)-100*exp(-1-0.002*(n-1)))<1e-8
        print(src,'500-node maximum quantities, tight budget OK',flush=True)
for name in sys.argv[1:]:checks(name)
