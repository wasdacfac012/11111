from functools import lru_cache
from itertools import combinations
from glob import glob
from pathlib import Path
def analyze(A):
 n=len(A[0]);pairs=set(zip(A[0],A[0][1:]));
 for p in A[1:]:pairs&=set(zip(p,p[1:]))
 heads=[A[0][0]]+[v for u,v in zip(A[0],A[0][1:]) if (u,v) not in pairs]
 m=len(heads);conflict=[0]*m
 for p in A[1:]:
  b=[p.index(h) for h in heads]
  for i in range(m):conflict[i]|=sum(1<<j for j in range(i) if b[j]>b[i])
 @lru_cache(None)
 def count(C):
  if C==0:return 1,0
  u=C.bit_length()-1;d,e=count(C^(1<<u));f,g=count(C&conflict[u])
  return d+f,e+f+g
 v=count((1<<m)-1);return (m,*v,count.cache_info().currsize)
if __name__=='__main__':
 for f in sorted(glob('archive/*.txt')):
  A=[list(map(int,l.split()))for l in open(f) if len(l.split())>5]
  if len(A)<3:continue
  print(f,len(A),analyze(A[:3]),min((analyze([A[j]for j in i])for i in combinations(range(min(8,len(A))),3)),key=lambda x:x[1]))
