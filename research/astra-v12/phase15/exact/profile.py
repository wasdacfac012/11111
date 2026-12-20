from pathlib import Path
from collections import Counter
import itertools
def case(s):
    s='S03-'+s
    a=list(map(lambda x:int(x)-1,(Path('phase15/bench/dev/r1')/(s+'.fused.out')).read_text().split()))
    z=(Path('phase15/s03')/(s+'.in')).read_text().splitlines()
    n,_,B=map(int,z[0].split());m=int(z[3*n+1])
    edges=[tuple(int(x)-1 for x in r.split())for r in z[3*n+2:3*n+2+m]]
    lo,hi=zip(*[(int(l)-1,int(r)-1)for l,r in (z[i].split()for i in range(3*n+2+m,4*n+2+m))])
    succ=[[]for i in a];pred=[[]for i in a]
    for i,j in edges:succ[i].append(j);pred[j].append(i)
    anc=[0]*n
    for i in a:
        for j in pred[i]:anc[i]|=anc[j]|(1<<j)
    rank={v:i for i,v in enumerate(a)};opl=[sum(all(rank[j]<p for j in pred[i])and lo[i]<=p<=hi[i]for i in a[p:])for p in range(n)]
    print(s,n,m,round(sum(t.bit_count()for t in anc)*2/n/(n-1),3),sum(1 for l,r in zip(lo,hi)if r-l==n-1),round(sum(r-l+1 for l,r in zip(lo,hi))/n,1),round(sum(opl)/n,1),max(opl),round(sum(i in pred[j]for i,j in zip(a,a[1:]))/n,2))
for s in '03 06 13 17 23 02 07 10 15 19 01 08 11 14 21 24 04 25 05 12 18 22'.split():case(s)
