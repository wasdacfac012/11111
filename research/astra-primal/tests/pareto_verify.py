#!/usr/bin/env python3
"""Independent small-instance verifier for Astra nonlinear prefix pruning."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations
from math import floor, ceil
from random import Random
from argparse import ArgumentParser
import json

def log_inner(a,b,terms=22):
    """1 <= a/b <= 2. Rational enclosure from the atanh series."""
    t=F(a-b,a+b); t2=t*t; s=F(0); power=t
    for k in range(terms):
        s+=2*power/(2*k+1); power*=t2
    return s,s+2*power/((2*terms+1)*(1-t2))

@lru_cache(None)
def log2(terms):
    return log_inner(2,1,terms)

def log_ratio(a,b,terms=22):
    assert a>0 and b>0
    if a<b:
        lo,hi=log_ratio(b,a,terms)
        return -hi,-lo
    k=max(a.bit_length()-b.bit_length()-1,0)
    b <<= k
    while a>=2*b:
        b*=2; k+=1
    u,v=log_inner(a,b,terms)
    x,y=log2(terms)
    return u+k*x,v+k*y

def true_cmp(x,y,k): # x,y are (gain incl. Q, C, J, witness)
    a,_,j,_=x; b,_,q,_=y
    if min(a,b)==0:
        return (a>0)-(b>0)
    if a==b:
        return (q>j)-(q<j)
    lnum,lden=2*(a-b),a+b
    hnum,hden=(a-b)*(a+b),2*a*b
    if a<b:
        lnum,lden,hnum,hden=hnum,hden,lnum,lden
    if k*lnum>(j-q)*lden:
        return 1
    if k*hnum<(j-q)*hden:
        return -1
    threshold=F(j-q,k)
    for terms in [6,12,24,48,96]:
        lo,hi=log_ratio(a,b,terms)
        if lo>threshold:
            return 1
        if hi<threshold:
            return -1
    raise ArithmeticError("score comparison not resolved")

def dominates(a,b,rg,k,kind):
    xa,ca,ja,_=a; xb,cb,jb,_=b
    if ca>cb:
        return False
    if kind=="plain":
        return xa>=xb and ja<=jb
    t=rg[1] if xa>=xb else rg[0]
    u,v=xa+t,xb+t
    if v==0:
        return True if xa>=xb else False
    if u==0:
        return False
    if kind=="old":
        return k*(u-v)>=u*(ja-jb)
    if u>=v:
        return k*2*(u-v)>=(u+v)*(ja-jb)
    return k*(u-v)*(u+v)>=2*u*v*(ja-jb)

def solve_case(n,seed,mode,stats):
    rng=Random(seed)
    ref=list(range(n)); rng.shuffle(ref)
    rank={x:t for t,x in enumerate(ref)}
    lo=[]; hi=[]; pre=[0]*n
    for j in range(n):
        r=rank[j]
        width=n if mode in {"free","equal","correlated"} else 2 if mode=="narrow" else max(1,n//2)
        lo.append(max(0,r-rng.randint(0,width)))
        hi.append(min(n-1,r+rng.randint(0,width)))
        if width==n:
            lo[j],hi[j]=0,n-1
    for a,b in combinations(ref,2):
        if (mode=="dense" and rng.random()<.50 or
            mode=="chain" and rank[a]%3==rank[b]%3 or
            mode in {"narrow","tight","moderate"} and rng.random()<.18):
            pre[b]|=1<<a
    for a in ref:
        for b in ref:
            if pre[b]>>a&1:
                pre[b]|=pre[a]
            if hi[a]<=lo[b] and a!=b:
                assert rank[a]<rank[b]; pre[b]|=(1<<a)|pre[a]
    o=[rng.randrange(0,60) for _ in ref]; p=[rng.randrange(1,60) for _ in ref]
    if mode=="equal":
        o=[3*z for z in p]
    G=[[rng.randrange(0,100001) for _ in ref] for _ in ref]
    R=[[rng.randrange(0,1001) if mode!="correlated" else G[a][b]//100 for b in ref] for a in ref]
    Q=rng.randrange(1,100001)*n; C0=sum(o)+3*sum(p)
    def totals(seq):
        c=C0+sum(o[a]*p[b] for a,b in combinations(seq,2))
        g=Q+sum(G[a][b] for a,b in zip(seq,seq[1:]))
        r=sum(R[a][b] for a,b in zip(seq,seq[1:]))
        return g,c,r
    base=totals(ref)[1]
    B=base if mode=="tight" else base*rng.randrange(100,145)//100
    K=500000*B
    brute=[]; groups=defaultdict(list)
    for seq in permutations(range(n)):
        mask=0
        for t,j in enumerate(seq):
            if not(lo[j]<=t<=hi[j]) or pre[j]&~mask:
                break
            mask|=1<<j
        else:
            g,c,r=totals(seq)
            stats["structural_permutations"]+=1
            if c<=B:
                brute.append((g,c,500000*c+B*r,seq))
            mask=0
            for t in range(n+1):
                groups[mask,seq[t-1] if t else n].append((g,c,r,seq[t:]))
                if t<n:
                    mask|=1<<seq[t]
    assert brute
    stats["feasible_permutations"]+=len(brute)
    def best(xs):
        w=None
        for x in xs:
            if w is None or true_cmp(x,w,K)>0:
                w=x
        return w
    oracle=best(brute)
    U=(1<<n)-1
    def mask_ids(m):
        return [j for j in range(n) if (m>>j)&1]
    @lru_cache(None)
    def suffix(mask,last):
        """Independent gain bounds and cheapest continuation, conditioned on state."""
        if mask==U:
            return 0,0,0
        t=mask.bit_count(); W=sum(o[j] for j in mask_ids(mask))
        gl=10**12; gu=-1; c=10**12
        for j in mask_ids(U^mask):
            if not(lo[j]<=t<=hi[j]) or pre[j]&~mask:
                continue
            y=suffix(mask|1<<j,j)
            if y is None:
                continue
            g0=G[last][j] if last<n else 0
            gl=min(gl,g0+y[0]); gu=max(gu,g0+y[1]); c=min(c,W*p[j]+y[2])
        return None if gu<0 else (gl,gu,c)
    def billmin(a,b):
        if pre[b]>>a&1:
            return o[a]*p[b]
        if pre[a]>>b&1:
            return o[b]*p[a]
        return min(o[a]*p[b],o[b]*p[a])
    @lru_cache(None)
    def pair_tail(mask):
        A=mask_ids(mask); T=mask_ids(U^mask)
        return sum(o[a] for a in A)*sum(p[b] for b in T)+sum(billmin(a,b) for a,b in combinations(T,2))
    # Verify pair bound and its all-child incremental formula against the independent DP.
    for m,last in groups:
        assert pair_tail(m)<=suffix(m,last)[2]
        for j in mask_ids(U^m):
            if pre[j]&~m:
                continue
            W=sum(o[a] for a in mask_ids(m))
            assert W*p[j]+pair_tail(m|1<<j)-pair_tail(m) \
                    ==sum(o[j]*p[v]-billmin(j,v) for v in mask_ids(U^m) if v!=j)>=0
            stats["pair_delta_checks"]+=1
    def dp(kind):
        d={(0,n):[(Q,C0,500000*C0,())]}; kept=1
        for t in range(n):
            nd=defaultdict(list)
            for (m,last), ls in d.items():
                W=sum(o[a] for a in mask_ids(m))
                for j in mask_ids(U^m):
                    if not(lo[j]<=t<=hi[j]) or pre[j]&~m:
                        continue
                    key=m|1<<j,j; y=suffix(*key)
                    if y is None:
                        continue
                    dc=W*p[j]; dg=G[last][j] if last<n else 0
                    dj=500000*dc+(B*R[last][j] if last<n else 0)
                    ll=nd[key]
                    for g,c,z,seq in ls:
                        if c+dc+y[2]>B:
                            continue
                        x=(g+dg,c+dc,z+dj,seq+(j,))
                        if any(dominates(a,x,y,K,kind) for a in ll):
                            continue
                        ll[:]=[a for a in ll if not dominates(x,a,y,K,kind)]
                        ll.append(x)
            d=nd; kept+=sum(map(len,d.values()))
        w=best(x for ls in d.values() for x in ls)
        assert true_cmp(w,oracle,K)==0
        stats["labels_"+kind]+=kept
        return kept
    cnt=[dp(q) for q in ("plain","old","new")]
    stats["cases_new_reduces_old"]+=int(cnt[-1]<cnt[-2])

def block_checks(seed,stats):
    rng=Random(seed+999)
    for _ in range(240):
        n=rng.randrange(3,10)
        ord=list(range(n)); rng.shuffle(ord)
        cuts=sorted(rng.sample(range(1,n),rng.randrange(1,min(n,6))))
        blocks=[ord[a:b] for a,b in zip([0]+cuts,cuts+[n])]
        O=[rng.randrange(60) for _ in range(n)]; P=[rng.randrange(1,60) for _ in range(n)]
        T=[sum(O[i] for i in b) for b in blocks]; V=[sum(P[i] for i in b) for b in blocks]
        v0=sum(O[i]*P[j] for b in blocks for i,j in combinations(b,2))
        order=sorted(range(len(blocks)),key=lambda i:F(T[i],V[i]))
        def amount(seq):
            return v0+sum(T[i]*V[j] for i,j in combinations(seq,2))
        base=v0+sum(min(T[i]*V[j],T[j]*V[i]) for i,j in combinations(order,2))
        assert amount(order)==base
        constrained=[(i,j) for i,j in combinations(range(len(blocks)),2) if rng.random()<.35]
        forced=set(constrained)
        for k in range(len(blocks)):
            for i in range(len(blocks)):
                for j in range(len(blocks)):
                    if (i,k) in forced and (k,j) in forced: forced.add((i,j))
        lower=v0+sum(T[i]*V[j] if (i,j) in forced else T[j]*V[i] if (j,i) in forced else min(T[i]*V[j],T[j]*V[i]) for i,j in combinations(order,2))
        got=min(amount(seq) for seq in permutations(order) if all(seq.index(i)<seq.index(j) for i,j in constrained))
        assert base<=lower<=got
        stats["block_pair_bounds"]+=1
        stats["block_precedence_exact"]+=int(lower==got)

def upper_checks(seed,stats):
    rng=Random(seed)
    for _ in range(320):
        lo=rng.randrange(1,34); hi=rng.randrange(lo,70); K0=200
        xs=[(rng.randrange(lo,hi+1),rng.randrange(90)) for j in range(rng.randrange(2,11))]
        hs=rng.sample(range(1,85),4)
        bs=[max(F(x,h)-F(j,K0) for x,j in xs) for h in hs]
        def upper(x):
            return min(b-F(x,h) for b,h in zip(bs,hs))
        cand={lo,hi,*[h for h in hs if lo<=h<=hi]}
        for a,b in combinations(range(len(hs)),2):
            q=(bs[a]-bs[b])/(F(1,hs[a])-F(1,hs[b]))
            for x in (floor(q),ceil(q)):
                if lo<=x<=hi:
                    cand.add(x)
        def gt(x,y):
            if x==y: return False
            a,b=log_ratio(x,y)
            d=upper(y)-upper(x)
            assert not a<=d<=b
            return a>d
        w=next(iter(cand))
        for x in cand:
            if gt(x,w): w=x
        assert not any(gt(x,w) for x in range(lo,hi+1))
        stats["envelope_intervals"]+=1
        for x,j in xs:
            assert upper(x)>=-F(j,K0)
        anchor_global=min(log_ratio(h,1)[0]-1+b for h,b in zip(hs,bs))
        if log_ratio(w,1)[1]+upper(w)<anchor_global:
            stats["envelope_strictly_below_one_anchor"]+=1

def counterexample(stats):
    # Handoff example as exact normalized (X,C) and no risk.
    a=(100,279,500000*279,()); b=(150,3879,500000*3879,()); c=(200,7279,500000*7279,())
    K=500000*10000
    assert true_cmp(b,a,K)>0 and true_cmp(b,c,K)>0
    assert F(3879-279,10000*50)>F(7279-3879,10000*50)
    stats["unsupported_counterexample"]=True

def main():
    p=ArgumentParser(); p.add_argument("--cases",type=int,default=100)
    p.add_argument("--seed",type=int,default=170393); a=p.parse_args()
    stats=defaultdict(int); counterexample(stats); block_checks(a.seed,stats); upper_checks(a.seed,stats)
    modes=("free","moderate","chain","dense","narrow","tight","equal","correlated")
    for i in range(a.cases):
        solve_case(5+(i//8)%4,a.seed*1000+i,modes[i%len(modes)],stats)
    print(json.dumps({"seed":a.seed,"cases":a.cases,**stats},indent=2))

if __name__=="__main__":
    main()
