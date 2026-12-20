#!/usr/bin/env python3
"""Independent original-constraint enumeration + PDB interval inequalities audit."""
import csv, itertools, pathlib, subprocess, json, decimal, sys, resource
D=decimal.Decimal
decimal.getcontext().prec=60
R=pathlib.Path(__file__).resolve().parents[1]
OUT=R/'phase14/bound_small_v2.csv'
EXE=R/'phase14/bin/bound_pdb_v2'
def parse(p):
    s=p.read_text().split(); ii=iter(s); n,i,B=map(int,[next(ii),next(ii),next(ii)])
    q=0; o=[]; f=[]; fixed=0
    for _ in range(n):
        v,t,p,u=next(ii),int(next(ii)),int(next(ii)),int(next(ii))
        q+=int(D(v)*1000);o.append(t);f.append(p);fixed+=i*p+t*u
    g=[[int(D(next(ii))*1000) for j in range(n)] for a in range(n)]
    r=[[int(D(next(ii))*1000) for j in range(n)] for a in range(n)]
    m=int(next(ii));pr=[0]*n
    for _ in range(m):
        a,b=int(next(ii))-1,int(next(ii))-1;pr[b]|=1<<a
    L=[];H=[]
    for _ in range(n):L.append(int(next(ii))-1);H.append(int(next(ii))-1)
    return n,B,q,o,f,fixed,g,r,pr,L,H
def check(p):
    n,B,q,o,f,fix,g,r,pr,L,H=parse(p)
    structural=0;valid=0;best=D(-1)
    nn=q+(n-1)*100000
    def score(c,gg,rr):return 100*D(q+gg)/nn*(-D(c)/B-D(rr)/500000).exp() if nn else D(100)*(-D(c)/B-D(rr)/500000).exp()
    def dfs(path,mask,out,c,gg,rr):
        nonlocal structural,valid,best
        t=len(path)
        if t==n:
            structural+=1
            if c<=B:
                valid+=1;best=max(best,score(c,gg,rr))
            return
        for j in range(n):
            if mask>>j&1 or pr[j]&~mask or not L[j]<=t<=H[j]:continue
            dfs(path+[j],mask|1<<j,out+o[j],c+out*f[j],gg+(g[path[-1]][j] if t else 0),rr+(r[path[-1]][j] if t else 0))
    dfs([],0,0,fix,0,0)
    records=[]
    for mu in [0,1000,7000,512000]:
        x=subprocess.run([str(EXE),'3.5','-','2','audit',str(mu)],input=p.read_bytes(),capture_output=True,timeout=4.3)
        d=json.loads(x.stderr.decode().strip().splitlines()[-1]); assert x.returncode==0 and d['audit_ok'],(p,x.stderr)
        assert d['audit_routes']==structural,(p,d['audit_routes'],structural)
        pth=[int(a)-1 for a in x.stdout.split()]
        assert len(pth)==n and sorted(pth)==list(range(n))
        c=fix;out=gg=rr=mask=0
        for t,j in enumerate(pth):
            assert L[j]<=t<=H[j] and not pr[j]&~mask
            c+=out*f[j];out+=o[j];mask|=1<<j
            if t:gg+=g[pth[t-1]][j];rr+=r[pth[t-1]][j]
        assert c<=B and abs(score(c,gg,rr)-best)<D('1e-30'),(p,best,score(c,gg,rr))
        records.append(dict(case=p.stem,n=n,mu=mu,structural=structural,valid=valid,prefixes=d['audit_prefixes'],partitions=d['partitions'],score=str(best),root_ub_approx=d['root_score_ub_approx'],status='OK'))
    return records
rows=[]
for path in sorted((R/'phase12/small_exact/inputs').glob('*.in')):
    rows+=check(path)
with OUT.open('w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print(f"OK {len(rows)} runs, {sum(x['structural'] for x in rows)} structural paths, {sum(x['prefixes'] for x in rows)} prefix checks; exact optimum always recovered by exhaustive audit")
