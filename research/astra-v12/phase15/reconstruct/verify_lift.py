"""Independent prover for the pair-orientation assignment and overlapping arc dual.
No data from solver internals other than integer price vectors and claimed values.
All cuts checked with exact integer arithmetic. The numerical score upper uses Fraction.
"""
import os,sys,csv,hashlib,time,json
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'phase14/fast'))
from bench_roots import read_problem,check
assert __debug__
T=10**10; M=10**6
def arith(n,Q,H,y2):
    t=F(Q-H,H)+F(y2,2*T)
    assert -2<=t<=0
    u=s=F(1)
    # exp(t) has nonpositive remainder after an even Taylor order at t<=0.
    for k in range(1,41):u*=t/k;s+=u
    v=100*H*s/(Q+100000*(n-1))
    return D(-((-v.numerator*10**12)//v.denominator))/D(10**12)
def check_one(case,folder):
 inp=ROOT/'phase15/s03'/(case+'.in')
 k=folder/(case+'.nums')
 metadata=next(z for z in csv.DictReader((HERE/'s03_915_cases.csv').open())if z['case']==case)
 assert hashlib.sha256(inp.read_bytes()).hexdigest()==metadata['input_sha256']
 pr=read_problem(inp)
 n,L,B,q,o,f,pay,g,r,ed,win=pr
 warm=ROOT/'phase15/bench/dev/r1'/(case+'.fused.out')
 seed,bill,G,R=check(pr,warm) if warm.exists() else (D(0),B,None,None)
 fcert=k.open();take=lambda:list(map(int,next(fcert).split()))
 nn,H,mu,tau,base,claim,proposed,npair,ne=take()
 Q=sum(q);assert n==nn and 0<H<=Q+100000*(n-1) and 10**6<=mu<=10**8 and 0<tau<10**12
 invpairs={}
 for _ in range(npair):
    i,j,a,b,c,d=take();assert(i,j)not in invpairs
    assert max(map(abs,[a,b,c,d]))<=10**13
    invpairs[i,j]=a,b,c,d
 U=[];V=[];mate=[]
 for i in range(n+1):
    a,b,c=take();U.append(a);V.append(b);mate.append(c)
 assert sorted(mate)==list(range(n+1)) and -sum(U)-sum(V)==claim
 shift={}
 for _ in range(ne):
    i,j,p=take()
    assert abs(p)<=tau//4 and (i,j)not in shift
    shift[i,j]=p
 # Optional triangle extension. For distinct i,j,k the sum
 # [j before i]+[k before j]+[i before k] is 1 or 2.
 # A nonnegative multiplier times (sum-1) may be added.
 tri_price={};extra=0
 line=fcert.readline().strip()
 if line:
    nt=int(line)
    assert 0<=nt<=n*n
    for _ in range(nt):
       i,j,k,v=take()
       assert len({i,j,k})==3 and 0<=v<=10**9
       extra-=v
       for u,w in ((i,j),(j,k),(k,i)):
          if (u,w) in invpairs:tri_price[u,w]=tri_price.get((u,w),0)-v
          else:
             assert (w,u) in invpairs
             tri_price[w,u]=tri_price.get((w,u),0)+v;extra+=v
 assert not fcert.read().strip()
 # Derive the necessary order and rank constraints independently by fixed point.
 def closure(arr):
    for h in range(n):arr|=arr[:,h,None]&arr[None,h,:]
    assert not np.diag(arr).any()
 m=np.zeros((n,n),dtype=bool)
 for i,j in ed:m[i,j]=1
 closure(m)
 lo=np.maximum([v[0]for v in win],m.sum(0));hi=np.minimum([v[1]for v in win],n-1-m.sum(1))
 for _ in range(n):
    change=False
    for i,j in ed:
        if lo[j]<=lo[i]:lo[j]=lo[i]+1;change=True
        if hi[i]>=hi[j]:hi[i]=hi[j]-1;change=True
    if not change:break
 assert (lo<=hi).all()
 m|=(hi[:,None]<=lo[None,:]);np.fill_diagonal(m,False);closure(m)
 c0=L*sum(f)+sum(x*y for x,y in zip(o,pay))
 cost=np.multiply.outer(o,f);minc=np.minimum(cost,cost.T)
 while True:
    anc=np.where(m,cost,np.where(m.T,cost.T,minc))
    smith=c0+int(np.triu(anc,1).sum());assert smith<=bill
    new=(cost.T-cost>B-smith)&~(m|m.T)
    if not new.any():break
    m|=new;closure(m)
 # Independently recover coefficients on the event that k precedes i.
 A=np.zeros((n+1,n),np.int64);B1=A.copy()
 cons=T//M*(mu-M)-T//M*mu*smith//B
 assert cons==base
 cons+=extra
 nvar=0
 for i in range(n):
  for j in range(i+1,n):
    if m[i,j] or m[j,i]:continue
    x,y=(i,j)if cost[i,j]<=cost[j,i]else(j,i)
    inv=int(cost[y,x]-cost[x,y])*mu*(T//M)//B
    h=invpairs[x,y];nvar+=1
    assert sum(h)==inv+tri_price.get((x,y),0)
    A[x,y],B1[x,y],A[y,x],B1[y,x]=h[0],h[1],-h[2],-h[3]
    cons-=h[2]+h[3]
 assert nvar==len(invpairs)
 # For each allowed arc, encode charge arrays for each side. Correctness is
 # independent of the Hungarian algorithm, its costs and traceback.
 inf=10**15
 where={};arccost={};reds={};byin=[[]for _ in range(n+1)];byout=[[]for _ in range(n+1)]
 cnt=0
 for i in range(n+1):
  for j in range(n+1):
    if i==j:continue
    if i==n:
      if lo[j]!=0 or m[:,j].any():continue
      left=np.zeros(n,dtype=bool);right=~left;right[j]=0
    elif j==n:
      if hi[i]!=n-1 or m[i].any():continue
      left=np.ones(n,dtype=bool);right=~left;left[i]=0
    else:
      t0=max(lo[i],lo[j]-1);t1=min(hi[i],hi[j]-1)
      if t0>t1 or m[j,i]:continue
      left=m[:,i]|m[:,j]|(hi<t0+2);right=m[i]|m[j]|(lo>=t1)
      left[[i,j]]=False;right[[i,j]]=False
      if (left&right).any()or left.sum()>t1 or n-2-right.sum()<t0:continue
    cnt+=1
    left_cost=A[i]+B1[j]
    # Endpoint i is explicitly on the left of j and j on its right.
    if i<n:left[i]=True
    if j<n:right[j]=True
    cost_lo=np.where(left,left_cost,np.where(right,0,np.minimum(left_cost,0)))
    W=(0 if n in(i,j)else (T*g[i][j]+H-1)//H-(T//500000)*r[i][j])-int(cost_lo.sum())
    d=-U[i]-V[j]-W;assert d>=0
    if d<tau:
       assert(i,j)in shift
       reds[i,j]=d;byin[j].append(i);byout[i].append(j)
       # Regret arrays for choosing each side. Actual endpoints are excluded
       # below by a separate indexing argument.
       where[i,j]=np.where(right,inf,left_cost-cost_lo),np.where(left,inf,-cost_lo)
 assert set(reds)==set(shift) and all(reds.get((i,j))==0 for i,j in enumerate(mate))
 # At the virtual point we deliberately ignore overlap and join both ends.
 # Otherwise common k before/after, k=h before the second arc and k=j after the
 # first are all checked. Arrays are int64, 500*2*10^15 < 2^63.
 tot=0;nc=0
 for i in range(n+1):
  least=tau-2*(tau//4)
  for h in byin[i]:
   for j in byout[i]:
    if h==j:continue
    d=reds[h,i]+reds[i,j]
    if d>=tau:continue
    if i!=n:
      if h!=n and j!=n and(m[j,h]or max(lo[h],lo[i]-1,lo[j]-2)>min(hi[h],hi[i]-1,hi[j]-2)):continue
      a,b=where[h,i];c,e=where[i,j]
      lost=np.minimum(a+c,b+e);lost[i]=0
      if h<n:lost[h]=c[h]
      if j<n:lost[j]=b[j]
      d+=int(lost.sum())
    if d<tau:
     nc+=1;least=min(least,d+shift[h,i]-shift[i,j])
  tot+=least
 assert tot==proposed,(tot,proposed)
 v=arith(n,Q,H,2*(cons+claim)-tot)
 assert v>=seed
 return dict(case=case,n=n,witness=seed if G is not None else "",H=H,mu=mu,arc_count=cnt,low_count=ne,triples=nc,prev=D(metadata['upper']),plain=arith(n,Q,H,2*(cons+claim)),upper=v,change=D(metadata['upper'])-v,nums_sha=hashlib.sha256(k.read_bytes()).hexdigest(),input_sha=metadata['input_sha256'])
if __name__=='__main__':
 folder=HERE/(sys.argv[1]if len(sys.argv)>1 else 'proof')
 out=[]
 for file in sorted(folder.glob('S03-*.nums')):
    row=check_one(file.stem,folder)
    print(row,flush=True);out.append(row)
 assert out
 with (folder/'verified.csv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=list(out[0]))
    writer.writeheader();writer.writerows(out)
 print('total tightening',sum(max(D(0),x['change'])for x in out))
