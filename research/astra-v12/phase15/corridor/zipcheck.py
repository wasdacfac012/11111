from dev import *
import random,tempfile,subprocess,itertools
def make(seed,n,typ):
 r=random.Random(seed);res=range(n);L=r.randint(10,200000)
 perm=r.sample(list(res),n)
 q=[r.randint(1,100000)for i in res];p=[r.randint(1,10000)for i in res];o=[r.randint(1,50000) if typ==2 else 2*x for x in p];y=[r.randint(1,10000)for i in res]
 g=[[r.randrange(100001) if i!=j else 0 for j in res] for i in res]
 sc=[[r.randrange(1001) if i!=j else 0 for j in res] for i in res]
 ed=[(a,b) for i,a in enumerate(perm) for b in perm[i+1:] if typ and r.random()<.14]
 win=[(r.randint(0,perm.index(i)),r.randint(perm.index(i),n-1))if seed%2 else (0,n-1)for i in res]
 def ch(order):
  s=L;c=0;G=0;R=0
  for i,j in enumerate(order):
   c+=s*p[j]+o[j]*y[j];s+=o[j]
   if i:G+=g[order[i-1]][j];R+=sc[order[i-1]][j]
  return G,R,c
 G,R,c=ch(perm);B=c+r.randint(0,c//8);H=G+sum(q)
 def scalar(order):
  g,r,c=ch(order);return (500000*g-H*r)*B-H*500000*c
 def feasible(order):
  return all(order.index(a)<order.index(b) for a,b in ed) and all(win[x][0]<=i<=win[x][1] for i,x in enumerate(order))
 def f(v):return f'{v//1000}.{v%1000:03d}'
 data=[f'{n} {L} {B}']+[f'{f(q[i])} {o[i]} {p[i]} {y[i]}'for i in res]+[' '.join(map(f,row))for row in g+sc]+[str(len(ed))]+[f'{i+1} {j+1}' for i,j in ed+win]
 return ('\n'.join(data)+'\n').encode(),perm,scalar,feasible
def orders(perm,a,b,m):
 def recurse(src,t,left,right):
  if t==m:yield perm[:a]+left+perm[a+m:b]+right+perm[b+m:];return
  for i,j in ((0,0),(0,1),(1,1)):
   if not src[i]:continue
   mid=list(src);x=src[i][0];mid[i]=mid[i][1:]
   if not mid[j]:continue
   y=mid[j][0];mid[j]=mid[j][1:]
   yield from recurse(mid,t+1,left+[x],right+[y])
   yield from recurse(mid,t+1,left+[y],right+[x])
 yield from recurse([perm[a:a+m],perm[b:b+m]],0,[],[])
if __name__=='__main__':
 out=[]
 with tempfile.TemporaryDirectory()as d:
  td=Path(d)
  for h in range(180):
   typ=h%3;m=1+(h//3)%5;n=2*m+2;a=h%2;b=a+m+1
   data,perm,scalar,ok=make(47900+h,n,typ)
   best=scalar(perm);tot=valid=0;paths=set()
   for v in orders(perm,a,b,m):
    tot+=1;paths.add(tuple(v))
    if ok(v):best=max(best,scalar(v));valid+=1
   (td/'p').write_bytes(data);(td/'w').write_text(' '.join(str(i+1)for i in perm))
   r=subprocess.run([P/'zip','0.8','0',td/'w',str(a),str(b),str(m)],input=data,capture_output=True,check=True)
   z=json.loads(r.stderr);found=int(z['last_scalar'])
   if typ==0:assert found==best
   assert found<=best
   (td/'o').write_bytes(r.stdout);pr=read_problem(td/'p')
   check(pr,td/'o');read_problem.cache_clear()if hasattr(read_problem,'cache_clear')else None
   assert tuple(int(x)-1 for x in r.stdout.split())in paths
   out.append(dict(seed=h+47900,type=typ,m=m,paths=tot,feasible=valid,distinct=len(paths),opt=best,scalar=found,matched=int(best==found),improved=z['wins']))
 with (P/'zipcheck.csv').open('w')as f:
  w=csv.DictWriter(f,out[0].keys());w.writeheader();w.writerows(out)
 for typ in range(3):
  sel=[x for x in out if x['type']==typ]
  print(typ,len(sel),{k:sum(x[k]for x in sel)for k in ('paths','feasible','distinct','matched','improved')})
