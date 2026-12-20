from pathlib import Path
import os,sys,subprocess as sb,csv,math,re,itertools
sys.path.insert(0,'phase12')
import benchmark as b
from small_exact import mk,encode
root=Path('phase15/exchange');name=sys.argv[1];e=root/name
rows=[];tmp=root/'islandcase.out'
for seed in range(1050302,1050400):
 p,w=mk(seed)
 if name=='island': cuts=[i for i in range(p.n+1) if i%3!=1 or i==p.n]
 elif name=='solo':cuts=list(range(p.n+1))
 else:cuts=list(range(p.n+1))
 oldw=w.copy();w=[x for lane in range(3) for i,x in enumerate(w) if i%3==lane]
 blocks=[w[i:j] for i,j in zip(cuts,cuts[1:])]
 m=len(blocks)
 hh=sum(p.quality)+sum(p.gain[x][y] for x,y in zip(oldw,oldw[1:]))
 worst=-10**50
 best=worst;valid=0
 for a in itertools.permutations(range(m)):
  mask=0;ok=True
  for x in a:
   mask|=1<<x
   if (mask^(mask<<1)^1).bit_count()>(2*int(os.environ.get("ISLANDS","2"))+1):ok=False;break
  if not ok:continue
  z=sum((blocks[x]for x in a),[])
  pos={j:i for i,j in enumerate(z)}
  if any(pos[x]>=pos[y] for x,y in p.edges) or any(not p.win[j][0]<=i<=p.win[j][1] for i,j in enumerate(z)):continue
  valid+=1
  c=sum(sum(p.out[i]for i in blocks[x])*sum(p.pin[j] for j in blocks[y]) for k,x in enumerate(a) for y in a[k+1:])
  s=sum((500000*p.gain[blocks[x][-1]][blocks[y][0]]-hh*p.risk[blocks[x][-1]][blocks[y][0]])*p.budget for x,y in zip(a,a[1:]))-500000*hh*c
  best=max(best,s)
 assert best>worst
 tmp.write_text(' '.join(str(k+1) for k in oldw))
 r=sb.run([str(e),str(tmp),'test'],input=encode(p),capture_output=True)
 assert r.returncode==0,(seed,r.stderr)
 x=dict(re.findall(r'(\w+)=([\d.-]+)',r.stderr.decode()))
 assert int(x['best'])==best,(seed,best,int(x['best']))
 rows.append(dict(seed=seed,n=p.n,m=m,perm=math.factorial(m),valid=valid,**x))
b.save_csv(root/(name+os.environ.get("ISLANDS","2")+'_small.csv'),rows)
print('passed',len(rows),sum(x['perm'] for x in rows),sum(x['valid'] for x in rows));tmp.unlink()
