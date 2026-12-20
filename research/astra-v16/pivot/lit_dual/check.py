"""Independent toy check of the proposed Smith charge and the split filter."""
import itertools,random
g=random.Random(181813)
count=orders=valid=prefixes=0
for k in range(30):
 n=4+k%4
 o=[g.randrange(31) for _ in range(n)]
 p=[g.randrange(1,31) for _ in range(n)]
 edges=[(i,j)for i in range(n) for j in range(i+1,n)if g.random()<.16]
 windows=[(g.randrange(i+1),g.randrange(i,n))for i in range(n)]
 v=set(range(n));e=[[max(0,o[i]*p[j]-p[i]*o[j])for j in range(n)]for i in range(n)]
 smith=sum(min(o[i]*p[j],o[j]*p[i]) for i in v for j in v if i<j)
 for route in itertools.permutations(range(n)):
    orders+=1
    if any(route.index(i)>route.index(j)for i,j in edges)or any(not windows[x][0]<=t<=windows[x][1]for t,x in enumerate(route)):continue
    valid+=1
    charge=smith
    for t,x in enumerate(route):
       past=set(route[:t]);future=set(route[t+1:]);labels=v-{x}
       def bound(A,B):
          D=labels-B;U=labels&(B-A);m=len(future)-len(D)
          assert 0<=m<=len(U) and A<=past<=B
          return sum(e[x][y] for y in D)+sum(sorted(e[x][y] for y in U)[:m])
       M={a for a,b in edges if b==x}
       if t:M.add(route[t-1])
       P=v-{j for j in v if windows[j][0]>=t}
       b=bound(M,P)
       M|={u for u in past if g.getrandbits(1)}
       P-={u for u in future if g.getrandbits(1)}
       c=bound(M,P)
       d=bound(past,past)
       assert 0<=b<=c<=d
       charge+=d;prefixes+=1
    assert charge==sum(o[x]*p[y]for t,x in enumerate(route) for y in route[t+1:])
 # Test partial interval: If task x at a, bar x through b. Verify on every
 # three-label string of length n, including invalid relaxed words.
 a,b=sorted(g.sample(range(n),2))
 for s in itertools.product(range(3),repeat=n):
    bit=False;accept=True
    for i,z in enumerate(s):
       if i==a:bit=z==0
       elif i<=b and bit and z==0:accept=False
       if i==b:bit=False
    assert accept==(s[a]!=0 or 0 not in s[a+1:b+1])
    count+=1
print("cases permutations valid prefixes split_words")
print(30,orders,valid,prefixes,count)
