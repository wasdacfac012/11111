from pathlib import Path
import random
rng=random.Random(976731)
for case in ('001','006','015','020','025','054','072'):
 p=(Path('../../scratch/I/inputs')/('V'+case+'.in')).read_text().splitlines()
 n=int(p[0].split()[0]);m=int(p[1+3*n]);edge=[tuple(int(z)-1 for z in q.split())for q in p[2+3*n:2+3*n+m]]
 adj=[[]for i in range(n)]
 for i,j in edge:adj[i].append(j)
 for closed in (0,1):
    if closed:
       for i in range(n):
          reached=set(adj[i]);q=list(reached)
          for j in q:
             for v in adj[j]:
                if v not in reached:reached.add(v);q.append(v)
          adj[i]=q
    observed=set()
    for trial in range(100):
       trace=[-1]*n;mark=[-1]*n
       seq=list(range(n));rng.shuffle(seq)
       for a in adj:rng.shuffle(a)
       def find(x):
          if mark[x]==t:return False
          mark[x]=t
          for y in adj[x]:
             if trace[y]<0:trace[y]=x;return True
          for y in adj[x]:
             if find(trace[y]):trace[y]=x;return True
          return False
       for t in seq:find(t)
       observed.add(tuple(trace))
    order=list(observed)
    print(case,closed,len(order),trace.count(-1),max(sum(a!=b for a,b in zip(q,order[0]))for q in order))
