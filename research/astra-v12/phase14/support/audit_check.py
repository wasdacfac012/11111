#!/usr/bin/env python3
"""Read-only independent replay of C14-08 supported ceiling exclusion."""
from pathlib import Path
import json,importlib.util
P=Path(__file__).resolve().parent;q=P.parent/'benchmark/audit_price_independent.py'
sp=importlib.util.spec_from_file_location('p',q);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
inp=P.parent/'benchmark/blind/inputs/C14-08.in';w=P/'cut_witness.out'
z=m.cert(inp,w,49999997);old=json.loads((P/'cut_witness_certificate.json').read_text())
assert {k:v for k,v in z.items()if k!='seconds'}=={k:v for k,v in old.items()if k!='seconds'}
print('Recomputed complete exact threshold enumeration matches archived fields other than time.')
assert z['better']==4 and z['unresolved']==0 and z['ties']==1
n,I,B,q,tok,fee,out,g,r,pred,win=m.parse(inp)
Q=sum(q);D=500000
Cfixed=I*sum(fee)+sum(a*b for a,b in zip(tok,out))
def metrics(seq):
 assert len(seq)==n;mask=O=G=R=0;C=Cfixed;last=-1
 for t,x in enumerate(seq):
  j=x-1
  assert 0<=j<n and not mask>>j&1 and win[j][0]<=t<=win[j][1] and pred[j]&~mask==0
  C+=O*fee[j];O+=tok[j];mask|=1<<j
  if last>=0:G+=g[last][j];R+=r[last][j]
  last=j
 assert mask==(1<<n)-1 and C<=B
 return Q+G,R,C
A=metrics(list(map(int,w.read_text().split())))
assert A==(z['X'],z['risk'],z['bill'])
W=(D*(A[0]-Q)-z['H']*A[1])*B-D*z['H']*(A[2]-Cfixed)
assert W==int(z['root_max_W'])
print('Exact support attained by feasible A at H,mu=1',A,W)
docs=json.loads((P/'separation_routes.json').read_text())
verified={tuple(d['triple']):metrics(d['permutation'])for d in docs}
assert all(a==b for a,b in verified.items())
strict={tuple((r['X'],r['risk'],r['bill'])) for r in z['leaf_audit']if r['verdict']==1}
checks=json.loads((P/'separations.json').read_text())
assert len(checks)==len(strict)==4 and {tuple(c['target'])for c in checks}==strict
for c in checks:
 t=tuple(c['target']);flag,dj,dc,u,v,a,b=c['pair'];a=tuple(a);b=tuple(b)
 assert set((t,a,b))<=verified.keys() and u>0 and v>0
 assert u*a[0]+v*b[0]==(u+v)*t[0]
 dc2=(u+v)*t[2]-u*a[2]-v*b[2]
 dr2=(u+v)*t[1]-u*a[1]-v*b[1]
 dj2=D*dc2+B*dr2
 assert dc2==dc>=0 and dj2==dj>0 and flag is True
 print('EXCLUDED',t,'rivals',a,b,'u,v',u,v,'dC',dc,'dJ',dj)
print('All four strictly better feasible routes excluded for every H>0 and mu>=1.')
