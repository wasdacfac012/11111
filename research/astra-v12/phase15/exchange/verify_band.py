from pathlib import Path
import os,sys,subprocess as sb,csv,math,re,itertools
sys.path.insert(0,'phase12')
import benchmark as b
from small_exact import mk,encode
root=Path('phase15/exchange');name=sys.argv[1];e=root/name
rows=[];tmp=root/'sampleband.out'
for seed in range(1050302,1050428):
 p,w=mk(seed)
 def objective(a):
  pos={j:i for i,j in enumerate(a)}
  if any(pos[x]>=pos[y] for x,y in p.edges) or any(not p.win[j][0]<=i<=p.win[j][1] for i,j in enumerate(a)): return -1
  t,c,g,r=p.initial,0,0,0
  for j in a:c+=t*p.pin[j]+p.out[j]*p.pout[j];t+=p.out[j]
  if c>p.budget:return -1
  for x,y in zip(a,a[1:]):g+=p.gain[x][y];r+=p.risk[x][y]
  return 100*(sum(p.quality)+g)/(sum(p.quality)+100000*(p.n-1))*math.exp(-r/500000-c/p.budget)
 s0=objective(w)
 valid=0;best=-1
 for a in itertools.permutations(range(p.n)):
  f=objective(a)
  if f>=0:valid+=1
  if f>best:best=f;opt=a
 for initial,path in [(s0,w),(best,opt)]:
  tmp.write_text(' '.join(str(k+1) for k in path))
  r=sb.run([str(e),str(tmp),'test'],input=encode(p),capture_output=True)
  assert r.returncode==0,(seed,r.stderr)
  x=dict(re.findall(r'(\w+)=([\d.-]+)',r.stderr.decode()))
  f=objective([int(y)-1 for y in r.stdout.split()])
  assert int(x['interrupted'])==0 and (f>initial+1e-11)==(best>initial+1e-11) and f+1e-11>=initial and f<=best+1e-10,(seed,f,best,initial)
  rows.append(dict(seed=seed,n=p.n,perm=math.factorial(p.n),valid=valid,opt=best,**x))
b.save_csv(root/(name+'_small.csv'),rows)
print('passed',len(rows),sum(x['perm'] for x in rows[::2]),sum(x['valid'] for x in rows[::2]));tmp.unlink()
