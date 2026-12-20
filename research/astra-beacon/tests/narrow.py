import argparse, pathlib, hashlib, csv, importlib.util
p=argparse.ArgumentParser();p.add_argument('dest',type=pathlib.Path);p.add_argument('salt');p.add_argument('generator',type=pathlib.Path);a=p.parse_args()
sp=importlib.util.spec_from_file_location('a',a.generator);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
key=hashlib.sha256(a.salt.encode()).digest()
for t in ['inputs','witnesses']:(a.dest/t).mkdir(parents=True,exist_ok=False)
out=[]
for i,(n,k,shape,rew,rad,slack) in enumerate([
 (500,2,'chain','paired',.29,.10),(500,2,'chain','trade',.36,.003),(500,3,'chain','paired',.28,.26),
 (420,3,'flat','shelf',.41,.21),(499,3,'chain','skew',.10,.005),(500,4,'chain','trade',.25,.15),
 (498,4,'chain','ribbon',.36,.06),(360,4,'flat','paired',.16,.29),(260,5,'chain','paired',.33,.20),
 (110,5,'chain','trade',.19,.014),(35,3,'chain','paired',.18,.12),(19,2,'chain','trade',.48,.002)],1):
 s=f'N{i:02}';d=dict(group='V3',template=str(i),nmid=str(n),shape=shape,degree='1.00',partial='1.0',radius=str(rad),noise='.045',headroom=str(slack),reward=rew)
 def r(t):return m.rng(key,s+'-'+t)
 L,j=m.jobs(n,d,r('agents'))
 order=m.latent(d,j,r('witness'));lo,hi=m.windows(order,d,r('windows'))
 if i in (1,6):lo[:]=0;hi[:]=n-1
 z=r('chains');blockids=z.integers(k,size=n);blockids[:k]=z.permutation(k)
 stacks=[[]for h in range(k)]
 for r0,v in zip(blockids,order):stacks[int(r0)].append(int(v))
 edges=[(u,v)for b in stacks for u,v in zip(b,b[1:])]
 if i%4==0:edges+=list({(int(order[u]),int(order[v]))for u,v in zip(z.integers(0,n//2,size=n//10),z.integers(n//2,n,size=n//10))}-set(edges))
 c0,c1,B,nom=m.costs(j,L,order,d,r('budget'));g,w=m.matrices(d,j,order,r('arcs'))
 body=m.encode(n,L,B,j,g,w,edges,lo,hi);ans=(' '.join(str(t+1)for t in order)+'\n').encode()
 (a.dest/'inputs'/f'{s}.in').write_bytes(body);(a.dest/'witnesses'/f'{s}.out').write_bytes(ans)
 out.append(dict(case=s,type=shape,n=n,chains_at_most=k,m=len(edges),budget=B,window_volume=int((hi-lo+1).sum()),sha256=m.digest(body)))
with (a.dest/'manifest.csv').open('w',newline='')as f:
 w=csv.DictWriter(f,list(out[0]));w.writeheader();w.writerows(out)
