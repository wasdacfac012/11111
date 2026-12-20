"""Test whether best observed supported route is also true second and therefore the supported ceiling."""
from pathlib import Path
import importlib.util,json
P=Path(__file__).resolve().parent
p=P.parent/'benchmark/audit_price_independent.py'
sp=importlib.util.spec_from_file_location('check',p);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
c=json.loads((P/'evidence.json').read_text())['C14-08']
ev=c['certificate'];A=ev['left'];B=c['B'];D=500000;w=c['opt']
u,v=ev['counts'];a=A['raw'];b=ev['right']['raw']
assert u>0 and v>0 and u*a[0]+v*b[0]==(u+v)*w[0]
dC=(u+v)*w[2]-u*a[2]-v*b[2]
dJ=D*dC+B*((u+v)*w[1]-u*a[1]-v*b[1])
assert dC>0 and dJ>0
t=P/'cut_witness.out'
t.write_text(' '.join(map(str,A['path']))+'\n')
z=m.cert(P.parent/'benchmark/blind/inputs/C14-08.in',t,49999997)
(P/'cut_witness_certificate.json').write_text(json.dumps(z,indent=2)+'\n')
print(z['better'],z['ties'],z['unresolved'],z['leaves'],z['calls'])
for r in z['leaf_audit']:
 if r['verdict']>=0:print(r['X'],r['risk'],r['bill'],r['score'][:26])
Q=sum(m.parse(P.parent/'benchmark/blind/inputs/C14-08.in')[3])
H=z['H'];F=z['fixed_bill']
WA=(D*(a[0]-Q)-H*a[1])*B-D*H*(a[2]-F)
print('A maximizes W at H:',WA==int(z['root_max_W']))
assert WA==int(z['root_max_W'])
assert z['unresolved']==0
# For each strictly better leaf find two feasible rivals proving exclusion.
from itertools import permutations
routes=[(r['X'],r['risk'],r['bill'])for r in z['leaf_audit']]
extra=[(b,ev['right']['path'])]
for line in (P/'C14-08.log').read_text().splitlines():
 if line.startswith('{'):continue
 kind,h,x,r,c0,*rt=line.split()
 extra.append(((int(x),int(r),int(c0)),list(map(int,rt))))
routes+=list(set(tuple(x) for x,_ in extra))
checks=[]
for target in [r for r in z['leaf_audit'] if r['verdict']==1]:
 x,r,cost=target['X'],target['risk'],target['bill']
 options=[]
 for i,j in permutations(range(len(routes)),2):
  a,b=routes[i],routes[j]
  if a[0]<x<b[0]:
   u,v=b[0]-x,x-a[0]
   dc=(u+v)*cost-u*a[2]-v*b[2]
   dj=D*dc+B*((u+v)*r-u*a[1]-v*b[1])
   if dj>0: options.append((dc>=0,dj,dc,u,v,a,b))
 print('separating',x,max(options) if options else None)
 checks.append(dict(target=[x,r,cost],pair=max(options) if options else None))
(P/'separations.json').write_text(json.dumps(checks,indent=2)+'\n')
assert z['better']==len(checks)==4 and all(row['pair'] and row['pair'][0] for row in checks)
# Standalone integer revalidation of every route needed for the separating planes.
n,I,B,q,tok,fee,out,g,r,pred,wins=m.parse(P.parent/'benchmark/blind/inputs/C14-08.in')
routes_by_triple={tuple(t):rr for t,rr in extra}
for row in z['leaf_audit']:routes_by_triple[(row['X'],row['risk'],row['bill'])]=list(map(int,row['route'].split()))
required={tuple(route) for rec in checks for route in (rec['target'],*rec['pair'][-2:])}
proof=[]
for route in sorted(required):
 path=[x-1 for x in routes_by_triple[route]]
 assert sorted(path)==list(range(n))
 mask=o=R=G=0;C=I*sum(fee)+sum(x*y for x,y in zip(tok,out))
 for k,i in enumerate(path):
  assert wins[i][0]<=k<=wins[i][1] and pred[i]&~mask==0
  C+=o*fee[i];o+=tok[i];mask|=1<<i
  if k:R+=r[path[k-1]][i];G+=g[path[k-1]][i]
 assert C<=B and route==(sum(q)+G,R,C)
 proof.append(dict(triple=route,permutation=[x+1 for x in path]))
(P/'separation_routes.json').write_text(json.dumps(proof)+'\n')
print('VERIFIED exact support ceiling',z['score'],'routes',len(proof))
