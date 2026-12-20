#!/usr/bin/env python3
"""Development diagnostic: global ordered-block set partitioning from relaxed paths.
Fixed anchors separate all block arc contributions. Independent actual score gate.
SciPy MILP is an offline experiment, not the deployable 4.3-second C++ solver.
"""
from pathlib import Path
import os,sys,time,json,csv,math
import numpy as np
from scipy.optimize import milp,linprog,Bounds,LinearConstraint
from scipy.sparse import coo_matrix,vstack,csr_matrix
from dssr_decode import ROOT,paths,static_loss,read_red
from benchmark import read_problem,score_order,parse_output
def closure(cols,p,nblocks):
    # Propagate mandatory column when a rank block or a task has exactly one
    # incident active column. The incumbent makes contradictions impossible.
    maps=[set() for _ in range(len(p)+nblocks)]
    for c,(bi,seq,*_) in enumerate(cols):
        for x in [len(p)+bi,*seq]:maps[x].add(c)
    active=np.ones(len(cols),bool);fixed=set();queue=[i for i,h in enumerate(maps) if len(h)==1]
    while queue:
        a=queue.pop()
        if len(maps[a])!=1:continue
        c=next(iter(maps[a]));bi,seq,*_=cols[c]
        if c in fixed:continue
        fixed.add(c)
        for q in [len(p)+bi,*seq]:
            for d in list(maps[q]):
                if d==c:continue
                if not active[d]:continue
                active[d]=False;b2,s2,*_=cols[d]
                for z in [len(p)+b2,*s2]:
                    maps[z].discard(d)
                    if len(maps[z])==1:queue.append(z)
    return len(fixed),int(active.sum())
def run(case,b,seed_dir='mature',deadline=1.5,keep=48,price_rounds=0):
    start=time.monotonic()
    P=read_problem(str(ROOT.parent/'phase12/dev/inputs'/f'{case}.in'));n=P.n
    inp=ROOT.parent/'phase13/v47_vs_mixed_dev/r1'/f'{case}.baseline.out'
    p=np.array(parse_output(inp),dtype=int)
    init=score_order(P,p.tolist());base=init['score'];bill=init['cost'];slack=P.budget-bill
    gain=np.asarray(P.gain,dtype=np.int64);risk=np.asarray(P.risk,dtype=np.int64)
    O=np.asarray(P.out,dtype=np.int64);F=np.asarray(P.pin,dtype=np.int64)
    Q=sum(P.quality)+init['gain_milli'];B=P.budget
    pos=np.empty(n,int);pos[p]=np.arange(n)
    lo=np.array([x[0] for x in P.win]);hi=np.array([x[1] for x in P.win])
    for i,j in P.edges:k=(pos[i]+pos[j])//2;hi[i]=min(hi[i],k);lo[j]=max(lo[j],k+1)
    # Deterministic rank anchors, every (b+1)-th rank. No seed optimization.
    fixed=np.zeros(n,bool);fixed[b::b+1]=True
    movable=np.ones(n,bool);movable[p[fixed]]=False
    blocks=[]
    l=0
    while l<n:
        if fixed[l]:l+=1;continue
        r=l+1
        while r<n and not fixed[r]:r+=1
        blocks.append((l,r));l=r
    k=len(blocks)
    donors=[]
    for mode in ('regret4','ng4'):
        donors+=paths(ROOT/'bin'/seed_dir/f'{case}.{mode}.log',n)
    pools={}
    for w in range(1,b+1):
        pool=set()
        for l,r in blocks:
            if r-l==w:pool.add(tuple(p[l:r]))
        for q in donors:
            for t in range(n-w+1):
                s=tuple(q[t:t+w])
                if len(set(s))==w and np.all(movable[list(s)]):pool.add(s)
        pools[w]=np.array(sorted(pool),dtype=int).reshape(-1,w)
    OP=np.r_[0,np.cumsum(O[p],dtype=np.int64)];FP=np.r_[0,np.cumsum(F[p],dtype=np.int64)]
    def internal(ss):
        return sum(O[ss[:,i]]*F[ss[:,j]] for i in range(ss.shape[1]) for j in range(i+1,ss.shape[1]))
    cols=[];valid_cols=0;rawpos=0;raw_block_best=[]
    for bi,(l,r) in enumerate(blocks):
        w=r-l;ss=pools[w]
        ok=np.ones(len(ss),bool)
        for t in range(w):ok&=(lo[ss[:,t]]<=l+t)&(hi[ss[:,t]]>=l+t)
        ss=ss[ok];valid_cols+=len(ss);assert len(ss)>0
        G=np.zeros(len(ss),np.int64);R=G.copy()
        for a,bx in zip(range(w-1),range(1,w)):
            G+=gain[ss[:,a],ss[:,bx]];R+=risk[ss[:,a],ss[:,bx]]
        if l:G+=gain[p[l-1],ss[:,0]];R+=risk[p[l-1],ss[:,0]]
        if r<n:G+=gain[ss[:,-1],p[r]];R+=risk[ss[:,-1],p[r]]
        old=p[l:r];ix=np.where(np.all(ss==old[None,:],axis=1))[0];assert len(ix)==1;i0=int(ix[0])
        g=G-G[i0];rr=R-R[i0]
        dO=O[ss].sum(axis=1)-O[old].sum();dF=F[ss].sum(axis=1)-F[old].sum()
        cc=internal(ss);C=cc-(cc[i0] if not isinstance(cc,int) else cc)+dO*(FP[n]-FP[r])+dF*OP[l]
        # internal no edges at w=1; other terms vectorized int64.
        C=np.asarray(C,dtype=np.int64)
        proxy=g/max(1,Q)-rr/500000.-C/B
        rawpos+=int(np.count_nonzero(proxy>1e-12));raw_block_best.append(float(np.max(proxy)))
        if len(ss)>keep:ii=np.argpartition(proxy,-keep)[-keep:];ii=np.r_[ii,i0] if i0 not in ii else ii
        else:ii=np.arange(len(ss))
        for j in ii:
            cols.append((bi,tuple(map(int,ss[j])),float(proxy[j]),int(C[j]),int(dO[j]),int(dF[j])))
    assert len(cols)>=k
    forced,remaining=closure(cols,p,k)
    # Set partitioning equalities: exactly one column for each block, each
    # non-anchor task covered exactly once. Anchor task rows omitted.
    task_ids={i:r for r,i in enumerate(np.flatnonzero(movable))}
    m=len(task_ids)+k
    lower=np.r_[np.ones(m),-np.inf];upper=np.r_[np.ones(m),slack/B+1e-12]
    def model():
        I=[];J=[]
        for c,(bi,seq,*_) in enumerate(cols):
            I.append(len(task_ids)+bi);J.append(c)
            for i in seq:I.append(task_ids[i]);J.append(c)
        A=coo_matrix((np.ones(len(I)),(I,J)),shape=(m,len(cols))).tocsr()
        linear=np.asarray([z[3]/B for z in cols]);A=vstack([A,csr_matrix(linear[None,:])],format='csr')
        return A,-np.asarray([z[2] for z in cols])
    def lp_budget(A,c):
        # Upper bound 1 is already implied by the row of each slot block.
        # Omit it so pricing has exactly task+block+budget dual terms.
        return linprog(c,A_eq=A[:-1],b_eq=np.ones(m),A_ub=A[-1:],b_ub=np.array([upper[-1]]),bounds=(0,None),method="highs",options={"time_limit":deadline})
    def price(lp):
        # Exact enumeration of all ordered distinct pairs within separator
        # windows, for a given floating LP dual proposal. Not a strict
        # continuous proof; LP/IP solutions are always heuristic proposals.
        assert b==2 and lp.success
        u=np.zeros(n)
        for i,j in task_ids.items():u[i]=lp.eqlin.marginals[j]
        v=lp.eqlin.marginals[len(task_ids):];mu=float(lp.ineqlin.marginals[0])
        seen=[set() for _ in blocks]
        for bi,seq,*_ in cols:seen[bi].add(seq)
        added=[];worst=0.
        for bi,(l,r) in enumerate(blocks):
            ix=np.flatnonzero(movable&(lo<=l)&(hi>=l));old=p[l:r]
            if r-l==1:
                G=np.zeros(len(ix),np.int64);R=G.copy()
                if l:G+=gain[p[l-1],ix];R+=risk[p[l-1],ix]
                if r<n:G+=gain[ix,p[r]];R+=risk[ix,p[r]]
                o=int(old[0]);G0=(int(gain[p[l-1],o]) if l else 0)+(int(gain[o,p[r]]) if r<n else 0)
                R0=(int(risk[p[l-1],o]) if l else 0)+(int(risk[o,p[r]]) if r<n else 0)
                dO=O[ix]-O[o];dF=F[ix]-F[o];C=dO*(FP[n]-FP[r])+dF*OP[l]
                w=(G-G0)/max(1,Q)-(R-R0)/500000.-C/B
                rc=w+u[ix]+v[bi]+mu*C/B
                for j in np.argsort(rc)[-8:][::-1]:
                    seq=(int(ix[j]),)
                    if seq in seen[bi] or rc[j]<=1e-8:continue
                    worst=max(worst,float(rc[j]));added.append((bi,seq,float(w[j]),int(C[j]),int(dO[j]),int(dF[j])))
                continue
            iy=np.flatnonzero(movable&(lo<=l+1)&(hi>=l+1));a=ix[:,None];bb=iy[None,:]
            G=gain[a,bb].copy();R=risk[a,bb].copy()
            if l:G+=gain[p[l-1],a];R+=risk[p[l-1],a]
            if r<n:G+=gain[bb,p[r]];R+=risk[bb,p[r]]
            x,y=map(int,old)
            G0=int(gain[x,y])+(int(gain[p[l-1],x]) if l else 0)+(int(gain[y,p[r]]) if r<n else 0)
            R0=int(risk[x,y])+(int(risk[p[l-1],x]) if l else 0)+(int(risk[y,p[r]]) if r<n else 0)
            dO=O[a]+O[bb]-O[x]-O[y];dF=F[a]+F[bb]-F[x]-F[y]
            C=O[a]*F[bb]-O[x]*F[y]+dO*(FP[n]-FP[r])+dF*OP[l]
            w=(G-G0)/max(1,Q)-(R-R0)/500000.-C/B
            rc=w+u[a]+u[bb]+v[bi]+mu*C/B
            rc[a==bb]=-np.inf
            invx={int(x):j for j,x in enumerate(ix)};invy={int(y):j for j,y in enumerate(iy)}
            for x,y in seen[bi]:
                rc[invx[x],invy[y]]=-np.inf
            flat=rc.ravel();q=min(8,len(flat))
            if not q:continue
            for j in np.argpartition(flat,-q)[-q:]:
                if flat[j]<=1e-8:continue
                x,y=np.unravel_index(j,rc.shape);seq=(int(ix[x]),int(iy[y]))
                worst=max(worst,float(flat[j]));added.append((bi,seq,float(w[x,y]),int(C[x,y]),int(dO[x,y]),int(dF[x,y])))
        return added,worst
    initial_cols=len(cols)
    A,c=model();pre=time.monotonic()-start
    lp1=linprog(c,A_eq=A[:-1],b_eq=np.ones(m),bounds=(0,None),method="highs",options={"time_limit":deadline})
    lp2=lp_budget(A,c);lp_start=None if lp2.fun is None else -float(lp2.fun);history=[]
    for r in range(price_rounds):
        if not lp2.success:break
        add,violation=price(lp2)
        history.append([r,len(cols),None if lp2.fun is None else -float(lp2.fun),len(add),violation])
        if not add:break
        cols.extend(add);A,c=model();lp2=lp_budget(A,c)
    if price_rounds:
        forced,remaining=closure(cols,p,k)
    if price_rounds:
        (ROOT/'bin'/seed_dir/f'{case}.price{b}.history.json').write_text(json.dumps(history,indent=2))
    sol=milp(c,integrality=np.ones(len(cols)),bounds=Bounds(0,1),constraints=LinearConstraint(A,lower,upper),
             options={'time_limit':deadline,'mip_rel_gap':.001})
    guess=None;new=None;actual=None;delta_linear=None;cross=None;selected=None;err=None
    if sol.x is not None and np.max(np.abs(sol.x-np.rint(sol.x)))<1e-6:
        sel=np.flatnonzero(sol.x>.5)
        q=p.copy();chosen={}
        for z in sel:
            bi,seq,*rest=cols[z]
            if bi in chosen:raise ValueError('duplicate rank block')
            chosen[bi]=(seq,*rest);l,r=blocks[bi];q[l:r]=seq
        if len(chosen)!=k or len(set(q))!=n:raise ValueError('invalid exact cover')
        delta_linear=sum(chosen[bi][2] for bi in range(k));cross=sum(chosen[a][3]*chosen[b][4] for a in range(k) for b in range(a+1,k))
        realbill=0;context=P.initial
        for i in q.tolist():realbill+=context*P.pin[i]+P.out[i]*P.pout[i];context+=P.out[i]
        assert realbill==bill+delta_linear+cross,(case,realbill,bill,delta_linear,cross)
        guess=q;selected=sum(tuple(p[l:r])!=chosen[bi][0] for bi,(l,r) in enumerate(blocks))
        try:actual=score_order(P,q.tolist())['score'];new=max(actual,base)
        except ValueError as e:err=str(e);assert err=='budget',err
    final=p if actual is None or actual<=base else guess
    output=ROOT/'bin'/seed_dir/f'{case}.block{b}{".price" if price_rounds else ""}.out';output.write_text(' '.join(map(str,final+1))+'\n')
    return dict(case=case,n=n,b=b,anchors=int(fixed.sum()),blocks=k,pool=sum(map(len,pools.values())),rawcols=valid_cols,initial_cols=initial_cols,cols=len(cols),priced_rounds=len(history),lp_start=lp_start,forced=forced,
                activecols=remaining,positive_rawcols=rawpos,positive_blocks=sum(x>1e-12 for x in raw_block_best),independent_proxy_bound=sum(raw_block_best),lp_cover_only=None if lp1.fun is None else -float(lp1.fun),lp_cover_budget=None if lp2.fun is None else -float(lp2.fun),milp_status=int(sol.status),selected=selected,base=base,candidate=actual,best=max(base,actual if actual is not None else base),
                delta=0 if actual is None else max(0,actual-base),proxy=None if sol.fun is None else -float(sol.fun),linear_bill_delta=delta_linear,
                cross_bill_delta=cross,error=err,pre=pre,wall=time.monotonic()-start)
def main():
    cases=['D1-01','D1-03','D1-05','D1-12','DS-04','DS-06','DS-08','DS-11']
    priced="--price" in sys.argv
    rows=[]
    for case in cases:
        for b in ([2] if priced else [2,3]):
            z=run(case,b,price_rounds=6 if priced else 0);rows.append(z);print(json.dumps(z),flush=True)
    with (ROOT/('dssr_block_price_development.csv' if priced else 'dssr_block_decode_development.csv')).open('w') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys());wr.writeheader();wr.writerows(rows)
if __name__=='__main__':main()
