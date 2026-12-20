#!/usr/bin/env python3
"""Independent fixed-membership band portfolio audit; no contest submission."""
from fractions import Fraction as F
from itertools import product, permutations, combinations
from functools import lru_cache
from collections import Counter
from dataclasses import dataclass
from random import Random
import argparse,json

@lru_cache(maxsize=1<<15)
def inner(a,b,n):
    assert b<=a<=2*b
    u=F(a-b,a+b); vv=u*u; p=u; acc=0
    for k in range(n):
        acc+=2*p/(2*k+1); p*=vv
    return acc,acc+2*p/((2*n+1)*(1-vv))

def log_ratio(a,b,n):
    if a<b:
        l,h=log_ratio(b,a,n)
        return -h,-l
    k=a.bit_length()-b.bit_length()
    if b<<k>a: k-=1
    l,h=inner(a,b<<k,n); x,y=inner(2,1,n)
    return l+k*x,h+k*y

def comp(x,j,y,k,K):
    if x==y:
        if x==0:return 0
        return (k>j)-(k<j)
    if x==0 or y==0:
        return (x>0)-(y>0)
    a,b=2*(x-y),x+y; c,d=(x-y)*(x+y),2*x*y
    if x<y:a,b,c,d=c,d,a,b
    if K*a>(j-k)*b:return 1
    if K*c<(j-k)*d:return -1
    z=F(j-k,K)
    for n in (6,12,24,48,96):
        l,h=log_ratio(x,y,n)
        if l>z:return 1
        if h<z:return -1
    raise ArithmeticError("non-equal terminal comparison unresolved")

@dataclass(frozen=True)
class A:
    c:int=0
    g:int=0
    j:int=0
    orders:tuple=()
    def add(self,o):
        return A(self.c+o.c,self.g+o.g,self.j+o.j,self.orders+o.orders)

class Model:
    def __init__(self,groups,o,p,q,g,r,lo,hi,edge,L=1):
        self.groups=groups; self.o=o;self.p=p;self.q=q;self.g=g;self.r=r
        self.lo=lo;self.hi=hi;self.edge=edge;self.n=len(o);self.L=L
        self.fixed_base=L*sum(p)+sum(o)
        self.Q=sum(q)
        self.warm=tuple(i for block in groups for i in block)
        self.B=self.bill(self.warm)

    def bill(self,x):
        w=self.L;v=0
        for i in x:
            v+=w*self.p[i]+self.o[i];w+=self.o[i]
        return v

    def eval(self,x):
        assert len(x)==self.n and set(x)==set(range(self.n))
        invert={j:t for t,j in enumerate(x)}
        if not all(self.lo[j]<=t<=self.hi[j] for t,j in enumerate(x)): return None
        if not all(invert[i]<invert[j] for i,j in self.edge): return None
        c=self.bill(x);g=sum(self.g[i][j] for i,j in zip(x,x[1:]));r=sum(self.r[i][j] for i,j in zip(x,x[1:]))
        return A(c,g,500000*c+self.B*r,(x,))

    def reference(self):
        best=None; count=0; all_routes=[]
        for segs in product(*(permutations(b) for b in self.groups)):
            a=self.eval(tuple(i for seq in segs for i in seq))
            if a is None:continue
            all_routes.append(a)
            if a.c>self.B:continue
            count+=1
            if self.better(a,best):best=a
        return best,count,all_routes

    def better(self,a,b):
        if a is None:return False
        return b is None or comp(self.Q+a.g,a.j,self.Q+b.g,b.j,self.B*500000)>0

    def decompose(self):
        groups=self.groups
        n=self.n
        group_id={x:k for k,g in enumerate(groups) for x in g}
        assert all(group_id[a]<=group_id[b] for a,b in self.edge)
        assert all(len(groups[k])==1 or len(groups[k+1])==1 for k in range(len(groups)-1))
        base=self.fixed_base
        for a,b in combinations(groups,2):
            base+=sum(self.o[i] for i in a)*sum(self.p[j] for j in b)
        g=r=0
        for a,b in zip(groups,groups[1:]):
            if len(a)==len(b)==1:g+=self.g[a[0]][b[0]];r+=self.r[a[0]][b[0]]
        output=[]; start=0; K=self.B*500000
        for k,s in enumerate(groups):
            if len(s)>1:
                p=groups[k-1][0] if k else None
                q=groups[k+1][0] if k+1<len(groups) else None
                sq=[]
                for ss in permutations(s):
                    idx={j:t for t,j in enumerate(ss)}
                    if not all(self.lo[j]<=start+t<=self.hi[j] for t,j in enumerate(ss)):continue
                    if not all(idx[i]<idx[j] for i,j in self.edge if i in idx and j in idx):continue
                    c=sum(self.o[i]*self.p[j] for i,j in combinations(ss,2))
                    seq=((p,) if p is not None else ())+ss+((q,) if q is not None else ())
                    st=sum(self.g[i][j] for i,j in zip(seq,seq[1:]));sk=sum(self.r[i][j] for i,j in zip(seq,seq[1:]))
                    sq.append(A(c,st,500000*c+self.B*sk,(ss,)))
                assert sq
                output.append(sq)
            start+=len(s)
        return A(base,g,500000*base+self.B*r),output

    def encode(self):
        vals=[f'{self.n} {self.L} {self.B}']+[f'{self.q[i]/1000:.3f} {self.o[i]} {self.p[i]} 1' for i in range(self.n)]
        vals+=[' '.join(f'{v/1000:.3f}' for v in row) for row in self.g+self.r]
        vals += [str(len(self.edge))]+[f'{i+1} {j+1}' for i,j in self.edge]+[f'{a+1} {b+1}' for a,b in zip(self.lo,self.hi)]
        return '\n'.join(vals)+'\n'

def prune(xs):
    # Exact cost-ordered sweep. Gain ranks descend; Fenwick stores minimum J.
    order=sorted(xs,key=lambda a:(a.c,-a.g,a.j))
    ranks={g:i+1 for i,g in enumerate(sorted({a.g for a in order},reverse=True))}
    BIT=[None]*(len(ranks)+1)
    f=[]
    for x in order:
        code=ranks[x.g]; i=code; dominated=False
        while i:
            if BIT[i] is not None and BIT[i]<=x.j:
                dominated=True; break
            i-=i&-i
        if dominated:continue
        f.append(x); i=code
        while i<len(BIT):
            if BIT[i] is None or x.j<BIT[i]:BIT[i]=x.j
            i+=i&-i
    return f

def dp(groups,base,K,limit):
    f=[base]; nex=[0]*(len(groups)+1)
    for i in range(len(groups)-1,-1,-1):
        nex[i]=nex[i+1]+min(x.c for x in groups[i])
    for i,gs in enumerate(groups):
        f=prune(x.add(y) for x in f for y in gs if x.c+y.c+nex[i+1]<=limit)
    return f

class DiscreteEnvelope:
    def __init__(self,x,K):
        self.x=x;self.K=K;self.tree={}
    def better(self,a,b,x):
        return a is not None and (b is None or comp(x+a.g,a.j,x+b.g,b.j,self.K)>0)
    def insert(self,fn):
        l,r,v=0,len(self.x)-1,1
        while l<=r:
            if v not in self.tree:
                self.tree[v]=fn;return
            here=self.tree[v];m=(l+r)//2
            left=self.better(fn,here,self.x[l]);mid=self.better(fn,here,self.x[m])
            if mid: self.tree[v],fn=fn,here
            if l==r:return
            if left!=mid:r=m;v*=2
            else:l=m+1;v=2*v+1
    def query(self,i):
        l,r,v=0,len(self.x)-1,1; y=None
        while l<=r:
            if v not in self.tree:return y
            k=self.tree[v]
            if self.better(k,y,self.x[i]):y=k
            if l==r:return y
            m=(l+r)//2
            if i<=m:r=m;v*=2
            else:l=m+1;v=2*v+1
        return y

def mitm(left,right,base,Q,B):
    K=B*500000
    if not left or not right:return None
    right=sorted(right,key=lambda t:t.c); left=sorted(left,key=lambda t:-t.c)
    xs=sorted({Q+base.g+a.g for a in left})
    xid={v:i for i,v in enumerate(xs)}
    ds=DiscreteEnvelope(xs,K); q=0; answer=None
    for x in left:
        cap=B-base.c-x.c
        while q<len(right) and right[q].c<=cap:ds.insert(right[q]);q+=1
        a=ds.query(xid[Q+base.g+x.g])
        if a is None:continue
        z=base.add(x).add(a)
        if answer is None or comp(Q+z.g,z.j,Q+answer.g,answer.j,K)>0:answer=z
    return answer

def greedy(m,groups,base):
    states=[x[0] for x in groups]
    def combine(xs):
        a=base
        for x in xs:a=a.add(x)
        return a
    now=combine(states)
    assert now.c<=m.B
    while True:
        best=now;pick=None
        for i,gs in enumerate(groups):
            for y in gs:
                nxt=combine(states[:i]+[y]+states[i+1:])
                if nxt.c<=m.B and m.better(nxt,best):
                    best,pick=nxt,(i,y)
        if pick is None:return now
        states[pick[0]]=pick[1];now=best

def support(best,others):
    l=F(0); u=None
    for a in others:
        dx=a.g-best.g;dj=a.j-best.j
        if dx>0:u=min(u,F(dj,dx)) if u is not None else F(dj,dx)
        elif dx<0:l=max(l,F(dj,dx))
        elif dj<0:return False
    return u is None or l<=u

def random_model(r,case):
    n=0;groups=[];lo=[];hi=[];ed=[]
    for k in range(2+case%3):
        if k:
            groups.append((n,));lo.append(n);hi.append(n);n+=1
            if case%7==0:
                groups.append((n,));lo.append(n);hi.append(n);n+=1
        d=r.randrange(2,4 if case%8 else 5);groups.append(tuple(range(n,n+d)))
        for j in range(n,n+d):
            lo.append(r.randrange(n,j+1) if case%6==0 else n)
            hi.append(r.randrange(j,n+d) if case%6==0 else n+d-1)
        ed += [(i,j) for i,j in combinations(groups[-1],2) if r.random()<.13]
        if k and case%5==0:ed += [(r.choice(groups[0]),groups[-1][0])]
        n+=d
    o=[r.randrange(51) for _ in range(n)]
    p=[r.randrange(1,51) for _ in range(n)]
    q=[r.randrange(20)*1000 for _ in range(n)]
    g=[[r.randrange(101)*1000 for _ in range(n)] for _ in range(n)]
    R=[[r.randrange(1001) for _ in range(n)] for _ in range(n)]
    for i in range(n):g[i][i]=R[i][i]=0
    if case%13==0:q=[0]*n
    if case%29==0:g=[[0]*n for _ in range(n)]
    m=Model(groups,o,p,q,g,R,lo,hi,ed,L=r.randrange(1,8))
    m.B+= (r.randrange(max(1,m.B//6)) if case%3 else 0)
    return m

def example(tangent):
    groups=[(0,1),(2,),(3,4)]
    g=[[0]*5 for _ in range(5)]
    if tangent:
        o=[0,4,0,0,70];p=[900,1,1,100,1];g[1][0]=50000;g[4][3]=100000
    else:
        o=[20,0,0,0,20];p=[1]*5;g[0][1]=30000;g[4][3]=60000
    m=Model(groups,o,p,[100000,0,0,0,0],g,[[0]*5 for _ in range(5)],[0,0,2,3,3],[1,1,2,4,4],[])
    if tangent:m.B=10000
    return m

def check(m,stat):
    oracle,count,allroutes=m.reference()
    K=m.B*500000
    base,bands=m.decompose()
    stat['legal_portfolios']+=len(allroutes);stat['budget_feasible']+=count
    options=[]
    for seq in product(*bands):
        z=base
        orders=iter(y.orders[0] for y in seq)
        full=tuple(i for block in m.groups for i in (block if len(block)==1 else next(orders)))
        for x in seq:z=z.add(x)
        a=m.eval(full)
        assert a is not None and (a.c,a.g,a.j)==(z.c,z.g,z.j)
        options.append(z)
        stat['component_sum_checks']+=1
    if m.better(oracle,greedy(m,bands,base)):stat['strictly_beats_single_band_greedy']+=1
    if not support(oracle,[a for a in allroutes if a.c<=m.B]):stat['unsupported_exact_winners']+=1
    bands=[prune(x) for x in bands]
    final=dp(bands,base,K,m.B)
    assert final
    a=final[0]
    for x in final:
        if m.better(x,a):a=x
    assert comp(m.Q+a.g,a.j,m.Q+oracle.g,oracle.j,K)==0
    mid=len(bands)//2; cap=m.B-base.c
    L=dp(bands[:mid],A(),K,cap);R=dp(bands[mid:],A(),K,cap)
    x=mitm(L,R,base,m.Q,m.B)
    assert x is not None and x.c<=m.B and comp(m.Q+x.g,x.j,m.Q+oracle.g,oracle.j,K)==0
    stat['dp_mitm_equal_exhaustive']+=1
    return {'B':m.B,'warm_bill':m.bill(m.warm),'winner':[x+1 for x in oracle.orders[0]],
            'portfolios':[{'C':r.c,'G':r.g,'legal_budget':r.c<=m.B} for r in allroutes],
            'supported_winner':support(oracle,[a for a in allroutes if a.c<=m.B])}

def test_envelope(r,stats):
    for ii in range(300):
        Q=r.randrange(0,50); B=r.randrange(1,200)
        base=A(r.randrange(B+1),r.randrange(0,300),r.randrange(900000))
        def make(n):
            for _ in range(n):
                c=r.randrange(B+1);g=r.randrange(0,50) if ii%5 else 0
                yield A(c,g,500000*c+B*r.randrange(100),())
        L=list(make(1+r.randrange(30)));R=list(make(1+r.randrange(30)))
        w=None
        for a,b in product(L,R):
            c=base.add(a).add(b)
            if c.c>B:continue
            if w is None or comp(Q+c.g,c.j,Q+w.g,w.j,500000*B)>0:w=c
        got=mitm(L,R,base,Q,B)
        assert (got is None)==(w is None)
        if got is not None:
            assert w is not None and comp(Q+got.g,got.j,Q+w.g,w.j,500000*B)==0
        stats['arbitrary_envelope_checks']+=1

def main():
    p=argparse.ArgumentParser();p.add_argument('--cases',type=int,default=200);p.add_argument('--seed',type=int,default=963242);p.add_argument('--fixtures-dir')
    a=p.parse_args(); s=Counter();g=check(example(False),s);t=check(example(True),s)
    assert g['B']==125 and g['winner']==[2,1,3,5,4] and s['strictly_beats_single_band_greedy']==1
    assert t['B']==10000 and t['winner']==[2,1,3,4,5] and not t['supported_winner']
    if a.fixtures_dir:
        from pathlib import Path
        p=Path(a.fixtures_dir);p.mkdir(parents=True,exist_ok=True)
        for n,b,k in [('greedy_barrier',g,False),('unsupported',t,True)]:
            (p/(n+'.in')).write_text(example(k).encode())
            (p/(n+'.expected')).write_text(' '.join(map(str,b['winner']))+'\n')
    rr=Random(a.seed);stats=Counter();test_envelope(rr,stats)
    for i in range(a.cases):
        m=random_model(rr,i)
        check(m,stats)
    print(json.dumps({'seed':a.seed,'random_cases':a.cases,'greedy_barrier':g,'unsupported':t,**stats},indent=2))

if __name__=='__main__':main()
