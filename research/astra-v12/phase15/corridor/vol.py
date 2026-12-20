from dev import *
import math,statistics
def cover(P,paths):
 n,L,B,q,o,pin,pout,g,r,ed,win=P
 from collections import defaultdict
 reach=[set()for i in range(n)]
 for i,j in ed:reach[i].add(j)
 for i in range(n):
  for j in range(n):
   if i!=j and win[i][1]<=win[j][0]:reach[i].add(j)
 for i in paths[0][::-1]:
  for j in list(reach[i]):reach[i]|=reach[j]
 owner=[-1]*n
 def augment(i):
  if i in seen:return False
  seen.add(i)
  for j in sorted(reach[i]):
   if owner[j]==-1 or augment(owner[j]):
    owner[j]=i;return True
  return False
 for i in range(n):
  seen=set();augment(i)
 nex=[-1]*n
 for j,i in enumerate(owner):
  if i>=0:nex[i]=j
 chain=[-1]*n;k=0
 for i in range(n):
  if owner[i]!=-1: continue
  while i!=-1:
   chain[i]=k;i=nex[i]
  k+=1
 return k,chain
def get(ins,sources):
 paths=[[int(x)-1 for x in w.read_text().split()] for w in sources]
 P=read_problem(ins);n=P[0];k,chain=cover(P,paths)
 unit=[[0]*k for _ in paths]
 stats=[[]for _ in range(6)]
 for t in range(n):
  for r,p in enumerate(paths):unit[r][chain[p[t]]]+=1
  ds=[(max(m)-min(m),len(set(m)))for m in zip(*unit)]
  d=sum(x[0]for x in ds)//2
  v=math.prod(a+1 for a,b in ds);w=math.prod(b for a,b in ds)
  row=[1]
  for a,b in ds:
   nr=[0]*(len(row)+a)
   for u,m in enumerate(row):
    for j in range(a+1):nr[u+j]+=m
   row=nr
  for col,v in zip(stats,[d,v,w,row[t-sum(min(m)for m in zip(*unit))],sum(a>0 for a,b in ds),max(a for a,b in ds)]):col.append(v)
 print(ins.stem,k,*[(round(statistics.median(col)),max(col),sum(col))for col in stats])
if __name__=='__main__':
 for j in [3,6,13,17,23]:
  name=f'S03-{j:02d}'
  sources=[Path('phase15/bench/dev/r1')/(name+'.fused.out')]+[Path('upload15/Primal/formal_historical_S03_macro')/(r+'_'+name+'_control.out') for r in ['R1','R2']]
  for size in [2,3]:get(Path('phase15/s03')/(name+'.in'),sources[:size])
