#!/usr/bin/env python3
"""Post-reveal CF08: independently test generalized support with arbitrary rational H and H*eta."""
from pathlib import Path
from fractions import Fraction as F
import json,sys,time,math
p=Path(__file__).resolve().parent
root=p.parents[2]
sys.path.insert(0,str(root/'phase14/price_extra'))
from audit_price_independent_bothsign import parse
sys.setrecursionlimit(20000)
case='CF-08'
a=json.loads((p/f'{case}.independent.json').read_text()); n,initial,B,q,tok,fee,out,g,r,pred,wins=parse(root/'phase14/fusion/blind/inputs'/f'{case}.in')
S=500000;Q=sum(q);FULL=(1<<n)-1;fixed=initial*sum(fee)+sum(x*y for x,y in zip(tok,out))
# Rebuild raw graph, discard only original-dead masks and edges without any budget feasible route.
active=[sum(1<<j for j,(lo,hi) in enumerate(wins) if lo<=t<=hi) for t in range(n)]
due=[sum(1<<j for j,(_,hi) in enumerate(wins) if hi<t) for t in range(n+1)]
layers=[{0}];O={0:0};edges={}
for t in range(n):
    follow=set()
    for v in layers[-1]:
        u=active[t]&~v;ee=[]
        while u:
            b=u&-u;u-=b;j=b.bit_length()-1
            if pred[j]&~v or due[t+1]&~(v|b):continue
            w=v|b;follow.add(w);O[w]=O[v]+tok[j];ee.append((w,j,O[v]*fee[j]))
        edges[v]=ee
    layers.append(follow)
assert layers[-1]=={FULL}
d={FULL:0}
for layer in reversed(layers[:-1]):
    for v in layer:
        edges[v]=[z for z in edges[v] if z[0] in d]
        if edges[v]:d[v]=min(c+d[w] for w,j,c in edges[v])
f={0:0}
for layer in layers[:-1]:
    for v in layer:
        if v not in f or v not in d:continue
        for w,j,c in edges[v]:f[w]=min(f.get(w,10**100),f[v]+c)
reachable=[{0}];last={0:{-1}}
for layer in layers[:-1]:
    for v in layer:
        edges[v]=[z for z in edges[v] if v in f and v in d and fixed+f[v]+z[2]+d[z[0]]<=B]
    follow=set()
    for v in reachable[-1]:
        for w,j,c in edges[v]:follow.add(w);last.setdefault(w,set()).add(j)
    reachable.append(follow)
d={FULL:0}
for layer in reversed(reachable[:-1]):
    for v in layer:d[v]=min(c+d[w] for w,j,c in edges[v])
# Every appended halfplane arises from a known fully legal route.
leaf=list(a['leaf_audit'])
def halfplanes():
    return [((z['risk']-a['risk'])*B,(z['bill']-a['bill'])*S,(z['X']-a['X'])*B*S) for z in leaf]
def choose():
    lo=F(0);hi=None;L=U=None
    yl=[(F(1),F(0),'eta>=1')];yu=[];ineq=[]
    for i,(r,c,z) in enumerate(halfplanes()):
        if c>0:yl.append((F(-r,c),F(z,c),i))
        elif c<0:yu.append((F(-r,c),F(z,c),i))
        else:ineq.append((F(r),F(z),(i,)))
    for m,k,i in yl:
        for n,g,j in yu:ineq.append((n-m,k-g,(i,j)))
    for p,q,i in ineq:
        if p>0 and q/p>lo:lo=q/p;L=i
        elif p<0 and (hi is None or q/p<hi):hi=q/p;U=i
        elif p==0 and q>0:return None,dict(reason='constant',source=i)
    if hi is not None and (hi<=0 or lo>hi):
        return None,dict(lo=str(lo),hi=str(hi),lower=L,upper=U)
    x=(lo+hi)/2 if hi is not None else lo+1
    assert x>0
    l=max(m*x+k for m,k,i in yl)
    h=min(m*x+k for m,k,i in yu) if yu else l+1
    y=(l+h)/2
    assert l<=y<=h
    assert all(r*x+c*y>=z for r,c,z in halfplanes())
    return (x,y),dict(lo=str(lo),hi=str(hi),lower=L,upper=U)
def evaluate(path):
    v=0;G=R=C=0;O=0;i=-1
    assert len(path)==n and len(set(path))==n
    for t,j in enumerate(path):
        assert 0<=j<n and wins[j][0]<=t<=wins[j][1] and pred[j]&~v==0
        if i>=0:G+=g[i][j];R+=r[i][j]
        C+=O*fee[j];O+=tok[j];v|=1<<j;i=j
    assert fixed+C<=B
    return dict(X=Q+G,risk=R,bill=fixed+C,route=' '.join(str(j+1) for j in path))
def separation(x,y):
    D=math.lcm(x.denominator,y.denominator)
    b=int(x*D)*B; c=int(y*D)*S; k=B*S*D
    def w(i,j,cc):return (0 if i<0 else k*g[i][j]-b*r[i][j])-c*cc
    U={(FULL,i):0 for i in last[FULL]}
    for layer in reversed(reachable[:-1]):
        for v in layer:
            for i in last[v]:
                U[v,i]=max(w(i,j,cc)+U[z,j] for z,j,cc in edges[v])
    wit=k*(a['X']-Q)-b*a['risk']-c*(a['bill']-fixed)
    prefix=[];calls=0;cuts=0
    def dfs(v,i,rr,cc):
        nonlocal calls,cuts
        calls+=1
        if fixed+cc+d[v]>B or rr+U[v,i]<=wit:
            cuts+=1;return None
        if v==FULL:return evaluate(prefix)
        ee=sorted(edges[v],key=lambda z:w(i,z[1],z[2])+U[z[0],z[1]],reverse=True)
        for u,j,cost in ee:
            prefix.append(j);ans=dfs(u,j,rr+w(i,j,cost),cc+cost);prefix.pop()
            if ans is not None:return ans
    ans=dfs(0,-1,0,0)
    rec=dict(x=str(x),y=str(y),eta=str(y/x),root_upper=str(U[0,-1]),witness_value=str(wit),calls=calls,cuts=cuts,competitor=ans)
    if ans:
        zz=(ans['X']-a['X'])*B*S-(ans['risk']-a['risk'])*B*x-(ans['bill']-a['bill'])*S*y
        assert zz>0;rec['competitor_excess']=str(zz)
    return ans,rec
result=dict(case=case,raw_masks=sum(map(len,layers)),retained_states=sum(map(len,last.values())),initial_leaves=len(leaf),iterations=[])
for t in range(100):
    pt,cert=choose()
    if pt is None:
        result.update(status='UNSUPPORTED',infeasibility=cert);break
    ans,rec=separation(*pt)
    result['iterations'].append(rec)
    if ans is None:
        result.update(status='SUPPORTED',support_x=str(pt[0]),support_y=str(pt[1]));break
    leaf.append(ans)
else:result.update(status='UNRESOLVED_ITERATION_LIMIT')
(p/'support_separate.json').write_text(json.dumps(result,indent=2)+'\n')
print(result['status'],'iterations',len(result['iterations']))
for rr in result['iterations']:print(rr['x'],rr['eta'],rr['calls'],rr['competitor_excess'] if rr['competitor'] is not None else 'none')
if 'infeasibility' in result:print(result['infeasibility'])
