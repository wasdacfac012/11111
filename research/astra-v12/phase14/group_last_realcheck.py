#!/usr/bin/env python3
# Historical exact small instances, not new blind; exact rational tangent audit.
from pathlib import Path
from fractions import Fraction as F
from itertools import permutations
import subprocess, tempfile, csv, sys
P=Path(__file__).resolve().parent; old=P.parent/'phase12/small_exact'; T=10**10
cases=legal=pruned=nontrivial=fail=0
for p in sorted((old/'inputs').glob('*.in'))[:30]:
 a=p.read_text().split();it=iter(a);n,L,B=map(int,(next(it),next(it),next(it)));q=[];o=[];f=[];p0=[]
 def scaled(s):return int(F(s)*1000)
 for i in range(n):q.append(scaled(next(it)));o.append(int(next(it)));f.append(int(next(it)));p0.append(int(next(it)))
 g=[[scaled(next(it))for j in range(n)]for i in range(n)];r=[[scaled(next(it))for j in range(n)]for i in range(n)];m=int(next(it));edges=[(int(next(it))-1,int(next(it))-1)for _ in range(m)];win=[(int(next(it))-1,int(next(it))-1)for _ in range(n)]
 wp=old/'optima'/f'{p.stem}.out';w=tuple(int(i)-1 for i in wp.read_text().split());H=sum(q)+sum(g[i][j]for i,j in zip(w,w[1:]));
 if H<=0:continue
 with tempfile.TemporaryDirectory() as td:
  mat=Path(td)/'root.bin'
  z=subprocess.run([P/'bin/group_last_root',wp,mat],input=p.read_bytes(),capture_output=True)
  if z.returncode:print(p.stem,'root_error',z.returncode,z.stderr.decode()[-100:],flush=True);fail+=1;continue
  v=z.stdout.decode().split();top=int(v[3]);const=int(v[5]);cutoff=int(v[7]);
  z2=subprocess.run([P/'bin/group_last_ap',mat],capture_output=True,check=True,text=True)
  rows=list(csv.DictReader(z2.stdout.splitlines()));lb={int(row['t']):int(row['conditional_loss'])for row in rows}
  pp=sum(int(row['pruned_at_cutoff'])for row in rows);pruned+=pp;nontrivial+=sum(int(row['pruned_at_cutoff'])for row in rows if int(row['t'])>1);cases+=1
  for route in permutations(range(n)):
   ix=[0]*n
   for i,x in enumerate(route):ix[x]=i
   if any(ix[x]<l or ix[x]>h for x,(l,h) in enumerate(win))or any(ix[x]>=ix[y]for x,y in edges):continue
   C=sum(f[x]*(L+sum(o[y]for y in route[:t]))+o[x]*p0[x]for t,x in enumerate(route))
   if C>B:continue
   t=n
   while t and route[t-1]==w[t-1]:t-=1
   if not t:continue
   G=sum(g[i][j]for i,j in zip(route,route[1:]));R=sum(r[i][j]for i,j in zip(route,route[1:]));target=T*(F(G,H)-F(R,500000)-F(C,B))
   assert F(top+const-lb[t])>=target,(p.stem,t,route,top,const,lb[t],target)
   legal+=1
  print(p.stem,n,pp,'root_cutoff',cutoff,flush=True)
print('cases',cases,'nonwitness_feasible_checked',legal,'pruned_classes',pruned,'nontrivial_pruned',nontrivial,'root_errors',fail,flush=True)
