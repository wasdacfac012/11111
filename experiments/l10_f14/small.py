from itertools import permutations
from random import Random
import sys,math,subprocess
r=Random(3543)
for trial in range(16):
 n=7
 l=r.randrange(1,51)
 jobs=[(r.randrange(101),r.randrange(41),r.randrange(1,25),r.randrange(1,25)) for i in range(n)]
 if trial%4==0:jobs=[(s,4*c,c,d)for s,o,c,d in jobs]
 total=sum(q for q,*_ in jobs)
 ref=list(range(n));r.shuffle(ref)
 A=[[r.randrange(101)if i!=j else 0 for j in range(n)]for i in range(n)]
 R=[[r.randrange(1001)if i!=j else 0 for j in range(n)]for i in range(n)]
 E=[(a,b)for i,a in enumerate(ref)for b in ref[i+1:] if r.random()<.14]
 W=[(r.randrange(ref.index(i)+1),r.randrange(ref.index(i),n)) for i in range(n)]
 if trial%3==0:E=[];W=[(0,n-1)]*n
 def cost(p):
  t=l;c=0
  for i in p:
   q,o,x,y=jobs[i];c+=x*t+y*o;t+=o
  return c
 B=cost(ref)
 def score(p):
  if len(p)!=n or sorted(p)!=list(range(n))or any(not W[i][0]<=k<=W[i][1]for k,i in enumerate(p)) or any(p.index(a)>p.index(b)for a,b in E):return -1
  c=cost(p)
  if c>B:return -1
  return 100*(total+sum(A[u][v]for u,v in zip(p,p[1:])))/(total+100*(n-1))*math.exp(-c/B-sum(R[u][v]for u,v in zip(p,p[1:]))*2e-6)
 best=max(score(p)for p in permutations(range(n)))
 data=[[n,l,B],*jobs,*A,*[[x/1000 for x in row]for row in R],[len(E)],*[(a+1,b+1)for a,b in E],*[(a+1,b+1)for a,b in W]]
 raw=''.join(' '.join(map(str,row))+'\n'for row in data).encode()
 answer=subprocess.check_output(['./'+sys.argv[1]],input=raw,timeout=5)
 point=score([int(x)-1 for x in answer.split()])
 assert abs(point-best)<1e-8,(trial,point,best)
print('16/16 optimal')
