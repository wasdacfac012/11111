"""Exact integer audit of the adjacency projection, synthetic DAGs only."""
from itertools import permutations
import json,random
def sample(t):
 rng=random.Random(421587+t)
 n=5;d=n;V=list(range(n));N=V+[d];INF=10**12
 p=[rng.randint(1,7)for _ in V];o=[rng.randint(1,25)for _ in V]
 R=sorted(V,key=lambda i:o[i]/p[i]);u,v=R[-1],R[0]
 c=[[o[i]*p[j]for j in V]for i in V]
 # H is a scaled additive risk charge. No reward term or budget truncation.
 H=[[rng.randint(0,320)if i!=j and d not in (i,j)else 0 for j in N]for i in N]
 base=2*sum(c[u][v]if {i,j}=={u,v}else min(c[i][j],c[j][i])for i in V for j in V if i<j)
 D=[[2*max(0,c[i][j]-c[j][i]) if {i,j}!={u,v}else 0 for j in V]for i in V]
 lam={k:min(D[u][k],D[k][v])for k in V if k not in (u,v)}
 routes=[]
 for order in permutations(V):
    if order.index(u)>order.index(v):continue
    arcs=list(zip((d,)+order,order+(d,)))
    real=8*sum(c[x][y]for a,x in enumerate(order)for y in order[a+1:])+sum(H[i][j]for i,j in arcs)
    routes.append((order,arcs,real))
 opt=min(z for _,_,z in routes)
 answers=[]
 for fraction in (0,1,2):
    A=[[0]*n for _ in V];W=[row[:]for row in D];L=base
    for k,w in lam.items():
       a=w*fraction//2;L+=a
       W[u][k]-=a;W[k][v]-=a;A[k][u]+=a;A[k][v]-=a
    M=[[INF]*(n+1)for _ in N]
    for order,arcs,real in routes:
       value=4*L
       for slot,(i,j)in enumerate(arcs):
          past=order[:slot];future=order[slot:]
          q=H[i][j]
          for x,pre in ((i,past[:-1]),(j,past)):
             if x==d:continue
             charge=sum(A[x][k]for k in pre);assert charge>=0
             q+=2*charge+sum(W[k][x]if k in pre else W[x][k]for k in V if x!=k)
          M[i][j]=min(M[i][j],q);value+=q
       assert value==real
    ap=4*L+min(sum(M[i][col[i]]for i in N)for col in permutations(N))
    assert ap<=opt
    answers.append(ap)
 return dict(t=t,o=o,p=p,u=u,v=v,H=H,ap=answers,optimum=opt)
if __name__=='__main__':
 rows=[sample(t)for t in range(100)]
 better=[r for r in rows if r['ap'][2]>r['ap'][0]]
 worse=[r for r in rows if r['ap'][2]<r['ap'][0]]
 interior=[r for r in rows if r['ap'][1]>max(r['ap'][0],r['ap'][2])]
 print(json.dumps(dict(count=len(rows),routes=6000,checks=18000,better=len(better),worse=len(worse),interior=len(interior),
    total=[sum(r['ap'][k]for r in rows)for k in range(3)],
    joint=sum(max(r['ap']) for r in rows),truth=sum(r['optimum']for r in rows),
    examples=[z[0]for z in (better,worse,interior)if z]),indent=1))
