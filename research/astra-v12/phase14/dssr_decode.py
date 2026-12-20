#!/usr/bin/env python3
"""Warm development diagnostic: rank projection from relaxed (possibly repeated) paths.
All score claims are checked against the original instance; witness generation,
matrix training and relaxed path runs are excluded from this diagnostic's timer.
No blind input and no submissions.
"""
from pathlib import Path
import time,sys,math,csv,re,json
import numpy as np
from scipy.optimize import linear_sum_assignment
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'phase13'))
from benchmark import read_problem,score_order,parse_output
from dssr_check import FORB
INF=1<<59
def read_red(p):
    with open(p,'rb') as f:
        n=int(np.fromfile(f,dtype=np.int32,count=1)[0]);A=np.fromfile(f,dtype=np.int64,count=(n+1)**2).reshape(n+1,n+1);D=np.fromfile(f,dtype=np.int64,count=n*n).reshape(n,n)
    assert np.all((A>=0)|(A==FORB)) and np.all((D>=0)|(D==FORB))
    return np.where(A==FORB,INF,A),np.where(D==FORB,INF,D)
def min_marg(A,D):
    n=len(D);F=np.full((n,n),INF,np.int64);H=F.copy()
    F[0]=np.minimum(INF,A[n,:n]+D[:,0])
    for t in range(1,n):F[t]=np.minimum(INF,(F[t-1,:,None]+A[:n,:n]).min(axis=0)+D[:,t])
    H[-1]=A[:n,n]
    for t in range(n-2,-1,-1):H[t]=np.minimum(INF,(A[:n,:n]+D[:,t+1][None,:]+H[t+1,None,:]).min(axis=1))
    mm=np.minimum(INF,F+H).T
    base=int(mm[:,0].min());return mm-base,base
def static_loss(A,D,p):
    n=len(D);q=np.array([n,*p,n]);a=A[q[:-1],q[1:]];d=D[p,np.arange(n)]
    return (int(a.sum()+d.sum()) if np.all(a<INF) and np.all(d<INF) else None)
def cycles(p,q):
    pos=np.empty(len(p),int);pos[p]=np.arange(len(p));s=pos[q]
    seen=set();res=[]
    for t in range(len(p)):
        if t in seen:continue
        c=[];i=t
        while i not in seen:seen.add(i);c.append(i);i=s[i]
        if len(c)>1:res.append(np.array(c))
    assert sum(map(len,res))==np.count_nonzero(p!=q)
    return res
def trial(p,q,P,A,D):
    # Monotone budget/actual score checked when subsets are accepted.
    base=score_order(P,p.tolist())['score'];best=base;bp=p.copy();tests=0;legal=0
    def run(c):
        nonlocal best,bp,tests,legal
        tests+=1
        try:s=score_order(P,c.tolist())['score'];legal+=1
        except ValueError:return
        if s>best:best=s;bp=c.copy()
    run(q)
    cs=cycles(p,q)
    # Rank-separator masks guarantee every subset passes precedence and windows.
    # Evaluate all single and pair flips. 16 largest by changed rank support.
    if len(cs)>16:cs=sorted(cs,key=len,reverse=True)[:16]
    for i,c in enumerate(cs):
        u=p.copy();u[c]=q[c];run(u)
        for d in cs[:i]:
            v=u.copy();v[d]=q[d];run(v)
    # One monotone greedy sweep from best observed result.
    for c in cs:
        u=bp.copy();u[c]=q[c];run(u)
    return best,bp,tests,legal,len(cs)
def project(W,mask):
    # A finite witness perfect matching exists. Scale matrices safely as floats
    # only for proposing candidates; no upper bound depends on this AP.
    M=np.where(mask,W,1e18)
    i,t=linear_sum_assignment(M)
    if not np.all(mask[i,t]):raise ValueError('no allowed matching')
    q=np.empty(len(i),int);q[t]=i;return q
def paths(path,n):
    rr=[]
    for line in path.read_text().splitlines():
        if line.startswith('path '):
            p=np.fromstring(line[5:],sep=' ',dtype=int)
            if len(p)==n:rr.append(p)
    return rr
def run(case,work=None,witness_dir=None,witness_suffix=".out",kinds=("local4","exact4","regret4","ng4")):
    work=work or ROOT/"bin"
    witness_dir=witness_dir or ROOT.parent/"phase12/dev/witnesses"
    begin=time.monotonic();P=read_problem(str(ROOT.parent/'phase12/dev/inputs'/f'{case}.in'));n=P.n
    p=np.array(parse_output(witness_dir/f'{case}{witness_suffix}'),dtype=int);initial=score_order(P,p.tolist())['score']
    A,D=read_red(work/f'{case}.red');mm,L0=min_marg(A,D)
    actual=static_loss(A,D,p);assert actual is not None and actual>=L0
    pos=np.empty(n,int);pos[p]=np.arange(n)
    lo=np.array([x[0] for x in P.win]);hi=np.array([x[1] for x in P.win])
    for i,j in P.edges:
        # Any placement below/above a separator respects the edge.
        k=(pos[i]+pos[j])//2;hi[i]=min(hi[i],k);lo[j]=max(lo[j],k+1)
    rank=np.arange(n)
    mask=(D<INF)&(rank[None,:]>=lo[:,None])&(rank[None,:]<=hi[:,None]);assert np.all(mask[p,rank])
    finite=mm[(mm<INF//2)&mask];scale=max(1,np.median(finite))
    Wm=np.minimum(mm/scale,1e10)
    candidates=[('minmarg',Wm)]
    for kind in kinds:
        pp=paths(work/f'{case}.{kind}.log',n)
        if not pp:continue
        # Last eight donor routes: favor repeated-path rank support without
        # counting any duplicate task as already scheduled.
        freq=np.zeros((n,n))
        for q in pp[-8:]:freq[q,rank]+=1
        freq/=len(pp[-8:])
        candidates.append((kind+'-support',Wm/(1+Wm)-freq))
        for idx,q in [('last',pp[-1])]:
            # Neighbor-conditioned projection: node may choose any allowed
            # rank. If adjacent donor is same task, soft clip its cost.
            prev=np.r_[n,q[:-1]];nxt=np.r_[q[1:],n]
            loc=A[prev,:n].T+A[:n,nxt]+D
            vals=loc[(loc<INF//2)&mask];u=max(1,np.median(vals)) if len(vals) else 1
            loc=np.minimum(loc/u,10.)
            candidates.append((kind+'-'+idx,loc+Wm/(1+Wm)))
    best=initial;bp=p.copy();total_tests=0;total_legal=0;records=[]
    for name,w in candidates:
        q=project(w,mask)
        assert len(set(q))==n
        try:direct=score_order(P,q.tolist())['score']
        except ValueError as e:
            assert str(e)=='budget',str(e);direct=None
        bestq,bq,tests,legal,ncyc=trial(p,q,P,A,D)
        total_tests+=tests;total_legal+=legal
        if bestq>best:best=bestq;bp=bq
        records.append(dict(case=case,n=n,mode=name,initial=initial,direct=direct,subset_best=bestq,improvement=bestq-initial,
                            static_origin=actual,static_projected=static_loss(A,D,q),static_best=static_loss(A,D,bq),
                            moved=int(np.count_nonzero(p!=q)),cycles=ncyc,tested=tests,legal=legal))
    info=dict(case=case,n=n,initial=initial,best=best,improvement=best-initial,tests=total_tests,legal=total_legal,
              static_original=actual,static_final=static_loss(A,D,bp),base=L0,wall=time.monotonic()-begin)
    out=work/f'{case}.decoded.out';out.write_text(' '.join(map(str,bp+1))+'\n')
    return info,records
def main():
    cases=['D1-01','D1-03','D1-05','D1-12','DS-04','DS-06','DS-08','DS-11']
    mature='--mature' in sys.argv
    rows=[];details=[]
    for case in cases:
        r,d=run(case, ROOT/'bin/mature',ROOT.parent/'phase13/v47_vs_mixed_dev/r1',".baseline.out",("regret4","ng4")) if mature else run(case);rows.append(r);details.extend(d);print(json.dumps(r),flush=True)
    for name,rs in [('dssr_decode_development.csv',rows),('dssr_decode_detail.csv',details)]:
        with (ROOT/(name.replace('dssr_decode_','dssr_decode_mature_') if mature else name)).open('w') as f:
            wr=csv.DictWriter(f,fieldnames=rs[0].keys());wr.writeheader();wr.writerows(rs)
if __name__=='__main__':main()
