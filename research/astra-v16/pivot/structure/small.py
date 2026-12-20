from itertools import combinations,permutations
from random import Random
r=Random(13091)
cases=checked=0
for n in range(3,9):
 p=tuple(range(n))
 o=[r.randint(0,50000) for _ in p];f=[r.randint(1,10000) for _ in p]
 def bill(q):return sum(o[q[i]]*f[q[j]] for i in range(n) for j in range(i+1,n))
 def arc(q):return set(zip((n,)+q,q+(n,)))
 def flip(a,b,c,d):return sum(o[c:d])*sum(f[a:b])-sum(o[a:b])*sum(f[c:d])
 predicted={}
 for i,j,k in combinations(range(n+1),3):
    q=p[:i]+p[j:k]+p[i:j]+p[k:]
    predicted[q]=(3,flip(i,j,j,k))
 for i,j,k,l in combinations(range(n+1),4):
    q=p[:i]+p[k:l]+p[j:k]+p[i:j]+p[l:]
    predicted[q]=(4,flip(i,k,j,l))
 a=arc(p)
 for q in permutations(p):
    cases+=1;d=len(arc(q)-a)
    if 0<d<=4:
       checked+=1
       assert predicted.pop(q)==(d,bill(q)-bill(p))
 assert not predicted
print(cases,checked)
