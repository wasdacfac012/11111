#!/usr/bin/env python3
"""Post-blind independent C14-08 certificate; no C++ model, no chain cover, all exact integers."""
from pathlib import Path
from decimal import Decimal, localcontext
from fractions import Fraction
import argparse, hashlib, json, sys, time
sys.setrecursionlimit(20000)

def parse(p):
    it=iter(Path(p).read_text().split())
    def integer():return int(next(it))
    def milli():
        s=next(it);a,b,frac=s.partition('.')
        return int(a)*1000+int((frac+'000')[:3])
    n,initial,B=integer(),integer(),integer()
    q=[];tok=[];fee=[];out=[]
    for _ in range(n):
        q.append(milli());tok.append(integer());fee.append(integer());out.append(integer())
    g=[[milli()for _ in range(n)]for _ in range(n)]
    r=[[milli()for _ in range(n)]for _ in range(n)]
    pred=[0]*n
    for _ in range(integer()):
        i,j=integer()-1,integer()-1;pred[j]|=1<<i
    wins=[(integer()-1,integer()-1)for _ in range(n)]
    assert next(it,None) is None
    return n,initial,B,q,tok,fee,out,g,r,pred,wins
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def cert(inp,witness,H):
    start=time.monotonic()
    n,initial,B,q,tok,fee,out,g,r,pred,wins=parse(inp)
    Q=sum(q);DEN=Q+100000*(n-1);S=500000;FULL=(1<<n)-1
    fixed=initial*sum(fee)+sum(a*b for a,b in zip(tok,out))
    def eval_path(path):
        assert len(path)==n and len(set(path))==n
        mask=O=G=R=C=0;i=-1
        for t,j in enumerate(path):
            assert 0<=j<n and wins[j][0]<=t<=wins[j][1] and pred[j]&~mask==0
            C+=O*fee[j];O+=tok[j];mask|=1<<j
            if i!=-1:G+=g[i][j];R+=r[i][j]
            i=j
        assert mask==FULL
        assert C+fixed<=B
        return Q+G,C,R
    path0=[int(x)-1 for x in Path(witness).read_text().split()]
    X0,C0,R0=eval_path(path0)
    def score(X,C,R):
        with localcontext() as ctx:
            ctx.prec=100
            return 100*Decimal(X)/DEN*(-Decimal(C+fixed)/B-Decimal(R)/S).exp()
    sw=score(X0,C0,R0)
    print('Incumbent',X0,C0+fixed,R0,str(sw),flush=True)
    # At layer t have exactly t tasks visited. Reject any mask missing a
    # task whose original deadline is before t. This is necessary only;
    # no strengthened windows, chain order, or C++-derived structure.
    active=[sum(1<<j for j,(lo,hi) in enumerate(wins) if lo<=t<=hi) for t in range(n)]
    due=[sum(1<<j for j,(_,hi) in enumerate(wins) if hi<t) for t in range(n+1)]
    layers=[{0}];O={0:0};edges={}
    for t in range(n):
        follow=set()
        for v in layers[-1]:
            a=active[t]&~v
            rr=[]
            while a:
                b=a&-a;a-=b;j=b.bit_length()-1
                if pred[j]&~v:continue
                u=v|b
                if due[t+1]&~u:continue
                follow.add(u);O[u]=O[v]+tok[j];rr.append((u,j,O[v]*fee[j]))
            edges[v]=rr
        layers.append(follow)
    assert layers[-1]=={FULL}
    # Suffix min cost and removing dead prefixes; cmin independent of last.
    d={FULL:0}
    for layer in reversed(layers[:-1]):
        for v in layer:
            e=[(u,j,c)for u,j,c in edges[v]if u in d]
            edges[v]=e
            if e:d[v]=min(c+d[u]for u,j,c in e)
    # Exact forward min bill: an edge is on a budget-feasible full path
    # iff its min prefix and min suffix bills fit. Then recalculate layers
    # of states reachable in the retained graph.
    f={0:0}
    for layer in layers[:-1]:
        for v in layer:
            if v not in f or v not in d:continue
            for u,j,c in edges[v]:
                z=f[v]+c
                if z<f.get(u,10**100):f[u]=z
    assert fixed+f[FULL]<=B
    n_edges_before=sum(len(edges[v])for v in d if v!=FULL)
    reachable=[{0}];last={0:{-1}};trimmed=0
    for layer in layers[:-1]:
        follow=set()
        for v in layer:
            if v not in f or v not in d:continue
            old=edges[v]
            keep=[(u,j,c)for u,j,c in old if fixed+f[v]+c+d[u]<=B]
            trimmed+=len(old)-len(keep);edges[v]=keep
        for v in reachable[-1]:
            for u,j,c in edges[v]:
                follow.add(u);last.setdefault(u,set()).add(j)
        reachable.append(follow)
    assert reachable[-1]=={FULL}
    # Recompute min resource suffix on safe retained graph.
    dm={FULL:0}
    for layer in reversed(reachable[:-1]):
        for v in layer:
            assert edges[v]
            dm[v]=min(c+dm[u]for u,j,c in edges[v])
    print('Original reachable masks',sum(map(len,layers)),'coreachable',len(d),'retained',sum(map(len,reachable)),'last-states',sum(map(len,last.values())),'trimmed edges',trimmed,flush=True)
    def weight(gg,rr,cc):return (S*gg-H*rr)*B-S*H*cc
    # Exact integer suffix maximization over ALL retained transitions.
    U={(FULL,i):0 for i in last[FULL]}
    for layer in reversed(reachable[:-1]):
        for v in layer:
            for i in last[v]:
                U[v,i]=max(weight(0 if i<0 else g[i][j],0 if i<0 else r[i][j],c)+U[u,j]
                           for u,j,c in edges[v])
    # Tangent log score. For H>=X0, t=(H-X0)/H, the slack
    # log(H/X0)+(X0-H)/H = sum_{k>=2} t^k/k <= t^2/(2(1-t)).
    # W*=W(witness). Any W <= floor(W* - H B S slack_upper) cannot beat.
    # CT-03/08 cold Price chooses H < X0. For u=(X0-H)/H >= 0,
    # u-log(1+u)=integral_0^u t/(1+t)dt <= u^2/2.
    # Thus both signs of H-X0 are now safely covered, with no H re-selection.
    assert H>0 and X0>0
    z=Fraction(H-X0,H)
    slack=z*z/(2*(1-z)) if z>=0 else z*z/2
    cut_frac=Fraction(weight(X0-Q,R0,C0))-H*B*S*slack
    cutoff=cut_frac.numerator//cut_frac.denominator
    print('Exact integer max W',U[0,-1],'cutoff',cutoff,'excess',U[0,-1]-cutoff,flush=True)
    calls=cuts=floors=leaves=ties=better=unresolved=0
    audited=[];best=sw
    # More than sufficient rational log interval, independent of Decimal.
    def compare_exact(X,C,R):
        a=Fraction(X-X0,X+X0);p=2*a;target=Fraction(C-C0,B)+Fraction(R-R0,S)
        if a==0:return (0 if target==0 else -1 if target>0 else 1),0
        s=Fraction(0);term=a;aa=a*a
        for k in range(128):
            s+=2*term/(2*k+1);term*=aa
            rem=2*abs(term)/((2*k+3)*(1-aa))
            lo,hi=(s,s+rem)if a>0 else(s-rem,s)
            if hi<target:return -1,k+1
            if lo>target:return 1,k+1
        return None,128
    prefix=[]
    def visit(v,i,gg,rr,cc,W):
        nonlocal calls,cuts,floors,leaves,ties,better,unresolved,best
        calls+=1
        if fixed+cc+dm[v]>B:floors+=1;return
        if W+U[v,i]<=cutoff:cuts+=1;return
        if v==FULL:
            leaves+=1
            X=Q+gg
            sc=score(X,cc,rr);best=max(best,sc)
            verdict,terms=compare_exact(X,cc,rr)
            if verdict is None:unresolved+=1
            elif verdict==0:ties+=1
            elif verdict>0:better+=1
            audited.append(dict(X=X,bill=cc+fixed,risk=rr,score=str(sc),verdict=verdict,log_terms=terms,route=' '.join(str(j+1)for j in prefix)))
            return
        for u,j,c in edges[v]:
            dg=0 if i<0 else g[i][j];dr=0 if i<0 else r[i][j]
            prefix.append(j)
            visit(u,j,gg+dg,rr+dr,cc+c,W+weight(dg,dr,c))
            prefix.pop()
    visit(0,-1,0,0,0,0)
    return dict(input_sha=sha(inp),witness_sha=sha(witness),n=n,H=H,X=X0,bill=C0+fixed,risk=R0,score=str(sw),
                fixed_bill=fixed,raw_reachable_masks=sum(map(len,layers)),coreachable_masks=len(d),budget_retained_masks=sum(map(len,reachable)),
                budget_retained_last_states=sum(map(len,last.values())),before_budget_edges=n_edges_before,trimmed_edges=trimmed,
                root_max_W=str(U[0,-1]),cutoff=str(cutoff),root_excess=str(U[0,-1]-cutoff),tangent_slack_bound=str(slack),
                calls=calls,price_cuts=cuts,budget_cuts=floors,leaves=leaves,ties=ties,better=better,unresolved=unresolved,best_decimal_seen=str(best),
                global_optimal=better==0 and unresolved==0,seconds=time.monotonic()-start,leaf_audit=audited)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input');p.add_argument('witness');p.add_argument('--H',type=int,default=49999997);p.add_argument('--out',required=True)
    a=p.parse_args();r=cert(a.input,a.witness,a.H)
    Path(a.out).write_text(json.dumps(r,indent=2)+'\n')
    print(json.dumps({k:v for k,v in r.items()if k!='leaf_audit'},indent=2))
    if not r['global_optimal']:sys.exit(2)
