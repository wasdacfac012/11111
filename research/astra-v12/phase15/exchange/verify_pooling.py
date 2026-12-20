import sys,subprocess as sb,re,itertools as it
from pathlib import Path
sys.path.insert(0,'phase12')
from small_exact import mk,encode
import benchmark as b
root=Path('phase15/exchange');name=sys.argv[1];e=root/name
rows=[];tmp=root/'pooling_sample.out'
for seed in range(1050302,1050428):
 p,w=mk(seed);tmp.write_text(' '.join(str(k+1) for k in w))
 r=sb.run([str(e),str(tmp),'test'],input=encode(p),capture_output=True)
 assert r.returncode==0,(seed,r.stderr)
 x=dict(re.findall(r'(\w+)=([\d.-]+)',r.stderr.decode()))
 n=p.n;best=[10**22]*(n*n);res=10**22;total=0
 for a in it.permutations(range(n)):
  cost=0;t=0;total+=1
  for v in a:
   cost+=t*p.pin[v];t+=p.out[v]
  res=min(res,cost)
  for i,j in zip(a,a[1:]):best[i*n+j]=min(best[i*n+j],cost)
 def mm(a,b):return min(p.out[a]*p.pin[b],p.out[b]*p.pin[a])
 for i in range(n):
  for j in range(n):
   if i==j:continue
   d=p.out[i]*p.pin[j]-mm(i,j)
   for k in range(n):
    if k!=i and k!=j:d+=min(p.out[k]*(p.pin[i]+p.pin[j]),p.pin[k]*(p.out[i]+p.out[j]))-mm(i,k)-mm(j,k)
   assert d==best[i*n+j]-res
 rows.append(dict(seed=seed,n=n,perms=total,pairs=n*(n-1),**x))
b.save_csv(root/(name+'_small.csv'),rows)
print('passed',len(rows),sum(x['perms'] for x in rows),sum(x['pairs'] for x in rows),sum(int(x['verified']) for x in rows));tmp.unlink()
