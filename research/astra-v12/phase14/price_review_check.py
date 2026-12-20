#!/usr/bin/env python3
"""Independent integer + high precision checks of price_main.inc threshold.
No inputs from formal blind or competition; new synthetic small diagnostics."""
import itertools,random,json,math
from decimal import Decimal,localcontext
A=500000
LIMIT=(1<<127)-1
SENTINEL=-(1<<124)
rnd=random.Random(20261220220401)
def floor_cut(Q,H,B,F,X,R,C):
 assert X>0 and H>0
 s=X+H;delta=X-H
 num,den=(2*delta,s) if delta>=0 else (2*delta*s,s*s-delta*delta)
 u=H*A*B
 # Two independent forms: C++ quotient/remainder decomposition and one exact
 # Python arbitrary precision fraction. // divides negative toward -infty.
 term=(u//den)*num+((u%den)*num)//den
 assert term==(u*num)//den
 parts=(A*B*(H-Q),-H*B*R,-A*H*(C-F),term)
 assert all(abs(v)<=LIMIT for v in (u,den,num,(u//den)*num,(u%den)*num,*parts,sum(parts)))
 return sum(parts)
def W(Q,H,B,F,x,r,c):return A*B*(x-Q)-H*B*r-A*H*(c-F)
def decimal_log_score(x,r,c,B):
 with localcontext() as ctx:
  ctx.prec=90
  return Decimal(x).ln()-Decimal(r)/A-Decimal(c)/B
def decimal_T(Q,H,B,F,X,R,C):
 with localcontext() as ctx:
  ctx.prec=100
  return Decimal(A*B)*(H-Q+Decimal(H)*(Decimal(X)/H).ln())-H*B*R-A*H*(C-F)
counts=dict(boundary_checks=0,synthetic_cases=0,structural_permutations=0,budget_legal=0,plane_tests=0,root_nonanchor_tests=0,root_nonanchor_pruned=0,witness_anchored_root_certs=0,branch_cuts=0,nonanchor_branch_cut=0,checked_descendants=0,leaf_evals=0)
# Adversarial and random integer domains; cost includes fixed F and feasible C.
XMAX=99_900_000
for X,H,B,F in itertools.product([1,2,15,100_000,49_900_000,XMAX-1,XMAX],
                                  [1,2,15,100_000,49_900_000,XMAX-1,XMAX],
                                  [1,10**10,10**15],[0,1]):
 if F>B:continue
 R=499_000;C=B;Q=min(X,50_000_000)
 t=floor_cut(Q,H,B,F,X,R,C)
 tt=decimal_T(Q,H,B,F,X,R,C)
 assert Decimal(t)<=tt,(X,H,t,tt)
 if H==X:assert t==W(Q,H,B,F,X,R,C) 
 else:assert t<W(Q,H,B,F,X,R,C)
 counts['boundary_checks']+=1
for _ in range(15000):
 X=rnd.randint(1,XMAX);H=rnd.choice([max(1,X-1),min(XMAX,X+1),rnd.randint(1,XMAX),X])
 B=rnd.randint(1,10**15);F=rnd.randrange(B+1);C=rnd.randint(F,B);R=rnd.randrange(499001);Q=rnd.randint(0,min(X,50_000_000))
 t=floor_cut(Q,H,B,F,X,R,C);tt=decimal_T(Q,H,B,F,X,R,C)
 assert Decimal(t)<=tt,(X,H,t,tt)
 if H==X:assert t==W(Q,H,B,F,X,R,C)
 else:assert t<W(Q,H,B,F,X,R,C)
 counts['boundary_checks']+=1
# True routing tiny problem: random DAG and windows generated about a hidden
# feasible route. Compute all structural permutations independently.
for trial in range(72):
 n=3+trial%5
 hidden=list(range(n));rnd.shuffle(hidden);rank={i:t for t,i in enumerate(hidden)}
 pred=[0]*n
 for i,j in itertools.permutations(range(n),2):
  if rank[i]<rank[j] and rnd.random()<.16:pred[j]|=1<<i
 lo=[rnd.randint(0,rank[i]) for i in range(n)]
 hi=[rnd.randint(rank[i],n-1) for i in range(n)]
 Q=rnd.randint(1,100000*n)
 o=[rnd.randint(0,50000) for _ in range(n)];p=[rnd.randint(1,10000) for _ in range(n)]
 F=rnd.randrange(10**8)
 G=[[rnd.randrange(100001) for _ in range(n)] for i in range(n)]
 R=[[rnd.randrange(1001) for _ in range(n)] for i in range(n)]
 data=[]
 for route in itertools.permutations(range(n)):
  mask=0
  for t,i in enumerate(route):
   if not (lo[i]<=t<=hi[i]) or pred[i]&~mask:break
   mask|=1<<i
  else:
   X=Q+sum(G[i][j] for i,j in zip(route,route[1:]));r=sum(R[i][j] for i,j in zip(route,route[1:]))
   C=F+sum(o[i]*p[j] for t,j in enumerate(route) for i in route[:t])
   data.append((route,X,r,C))
 assert data
 hiddenC=next(z[3] for z in data if z[0]==tuple(hidden))
 B=rnd.randint(hiddenC,max(hiddenC,max(z[3] for z in data)))
 legal=[z for z in data if z[3]<=B]
 S={z[0]:decimal_log_score(z[1],z[2],z[3],B) for z in legal}
 truth=max(legal,key=lambda z:S[z[0]])
 initial=rnd.choice(legal)
 counts['synthetic_cases']+=1;counts['structural_permutations']+=len(data);counts['budget_legal']+=len(legal)
 Hs=sorted(set(max(1,x) for x in (initial[1]-10_000, initial[1]-1, initial[1], initial[1]+1,initial[1]+10_000,truth[1])))
 # exact exhaustive scalar support maxima conditioned on complete prefixes
 # (independent of graph DP implementation). These include overbudget suffix.
 bank=[]
 for H in Hs:
  mx={};counts['plane_tests']+=1
  for route,x,r,c in data:
   v=W(Q,H,B,F,x,r,c)
   for t in range(n+1):
    prefix=route[:t]
    if prefix not in mx or v>mx[prefix]:mx[prefix]=v
  cut=floor_cut(Q,H,B,F,truth[1],truth[2],truth[3])
  if H!=truth[1]:
   counts['root_nonanchor_tests']+=1
   assert mx[()]>cut
  elif mx[()]<=cut:counts['witness_anchored_root_certs']+=1
  # Independent scalar DP for best alternative route by first divergence
  # from a known witness. Only diverged states enter D; the single equal
  # witness prefix is injected explicitly at each layer.
  output=[0]*(1<<n)
  for mask in range(1,1<<n):b=mask&-mask;output[mask]=output[mask^b]+o[b.bit_length()-1]
  D={};maskW=0;lastW=n;preW=0;wr=truth[0]
  def edge(mask,last,j):
   return (A*(0 if last==n else G[last][j])-H*(0 if last==n else R[last][j]))*B-A*H*output[mask]*p[j]
  def ready(mask,t,j):return not (mask>>j&1) and lo[j]<=t<=hi[j] and not (pred[j]&~mask)
  for t in range(n):
   E={}
   for (mask,last),z in D.items():
    for j in range(n):
     if ready(mask,t,j):
      key=(mask|1<<j,j);E[key]=max(E.get(key,SENTINEL),z+edge(mask,last,j))
   j0=wr[t]
   assert ready(maskW,t,j0)
   for j in range(n):
    if j!=j0 and ready(maskW,t,j):
     key=(maskW|1<<j,j);E[key]=max(E.get(key,SENTINEL),preW+edge(maskW,lastW,j))
   preW+=edge(maskW,lastW,j0);maskW|=1<<j0;lastW=j0
   D=E
  alt=max((W(Q,H,B,F,x,r,c) for a,x,r,c in data if a!=wr),default=SENTINEL)
  assert max(D.values(),default=SENTINEL)==alt
  bank.append((H,mx))
 # Independent multi-plane tree search using exact exhaustive suffix support;
 # update legal witness only at leaves. Audit every rejected subtree against
 # independently enumerated feasible descendants and true Decimal objective.
 incumbent=initial
 all_prefixes=set(a[:t] for a,*_ in data for t in range(n+1))
 def visit(prefix):
  global incumbent
  for H,mx in bank:
   if mx[prefix]<=floor_cut(Q,H,B,F,incumbent[1],incumbent[2],incumbent[3]):
    counts['branch_cuts']+=1
    if H!=incumbent[1]:counts['nonanchor_branch_cut']+=1
    for z in legal:
     if z[0][:len(prefix)]==prefix:
      counts['checked_descendants']+=1
      assert S[z[0]]<=S[incumbent[0]],(trial,H,prefix,z,incumbent)
    return
  if len(prefix)==n:
   counts['leaf_evals']+=1
   if prefix in S and S[prefix]>S[incumbent[0]]:
    incumbent=next(z for z in legal if z[0]==prefix)
   return
  for j in range(n):
   child=prefix+(j,)
   if child in all_prefixes:visit(child)
 visit(())
 assert S[incumbent[0]]==S[truth[0]],(trial,incumbent,truth)
print(json.dumps(counts,indent=2))
