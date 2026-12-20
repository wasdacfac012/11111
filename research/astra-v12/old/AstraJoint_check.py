from random import Random
from pathlib import Path
from subprocess import run
from itertools import permutations
from decimal import Decimal as D,getcontext
import sys
getcontext().prec=65
T=10**10
cnt=matched=valid=improve=permutations_checked=0
def check(seed,exe):
    global cnt,matched,valid,improve,permutations_checked
    z=Random(seed*1239857+371972)
    n=2+seed%6;v=range(n);base=z.sample(list(v),n)
    q=[z.randrange(100000) for _ in v]
    o=[z.choice([0,0,1,z.randrange(1,50001)]) if seed%3==0 else z.randrange(1,50001)for _ in v]
    f=[z.randrange(1,10001)for _ in v];p=[z.randrange(1,10001)for _ in v]
    if seed%5==2:o=[f[i]for i in v]
    g=[[0 if i==j else z.randrange(100001)for j in v]for i in v]
    r=[[0 if i==j else z.randrange(1001)for j in v]for i in v]
    L=z.randrange(1,200001)
    ed=[(i,j)for i in v for j in v if seed%7 and base.index(i)<base.index(j) and z.random()<.14]
    win=[(z.randint(0,base.index(i)),z.randint(base.index(i),n-1))if seed%4 else (0,n-1)for i in v]
    def bill(path):
       return sum(f[i]*(L+sum(o[j]for j in path[:t]))+o[i]*p[i] for t,i in enumerate(path))
    B=bill(base)+z.choice([0,z.randrange(10**9),10**14])
    def fm(x):return f"{x//1000}.{x%1000:03}"
    rows=[f"{n} {L} {B}"]+[f"{fm(q[i])} {o[i]} {f[i]} {p[i]}"for i in v]+[' '.join(map(fm,w))for w in g+r]+[str(len(ed))]+[f"{i+1} {j+1}"for i,j in ed+win]
    witness=' '.join(str(i+1)for i in base)
    args=['./'+exe,'-',str(6 if seed%3==0 else 0),str(z.randint(1,n)),str(z.choice([0,0,z.randrange(50001)])),str(z.choice([0,0,z.randrange(10001)])),str(5),str(z.randint(1000000,5000000) if seed%4 else 1000000),'2',str(1 if seed%3==0 else seed+2)]
    inp='\n'.join(rows+[witness])+'\n'
    qs=run(args,input=inp,text=True,capture_output=True)
    if qs.returncode:print('ERROR',seed,args,qs.stderr);raise RuntimeError
    out=qs.stdout.splitlines()
    meta=out[0].split()
    _,threshold,constant,top,gap=out[1].split()
    threshold,constant,top,gap=map(int,[threshold,constant,top,gap]);assert gap==top-threshold
    arr={'s':{},'e':{}}
    for line in out[2:]:
        key,i,j,val,pen=line.split();arr[key][int(i),int(j)]=int(val),int(pen)
    def ev(path):
       G=sum(g[i][j]for i,j in zip(path,path[1:]));R=sum(r[i][j]for i,j in zip(path,path[1:]))
       return G,R,bill(path)
    G0,R0,C0=ev(base);H=G0+sum(q)
    def score(G,R,C):
       return D(100)*(sum(q)+G)/(sum(q)+100000*(n-1)) * (-D(C)/B-D(R)/500000).exp()
    lower=D(meta[16]); upper=D(meta[18]); plain=D(meta[17])
    assert lower <= score(G0,R0,C0) <= min(upper,plain)
    # Recompute the unclipped outward-rounded tangent in independent decimal arithmetic.
    bound=D(100)*H/(sum(q)+100000*(n-1)) * (D(sum(q)-H)/H+D(constant+top)/T).exp()
    assert upper>=min(D(100),bound),(seed,bound,upper)
    sols={}
    for key,tab in arr.items():
       m=n+(key=='e');forced={}
       for sol in permutations(range(m)):
          free=[(i,j)for i,j in enumerate(sol)]
          if not all(x in tab for x in free):continue
          val=sum(tab[x][0]for x in free);matched+=1
          for x in free:forced[x]=max(forced.get(x,-10**25),val)
       ub=max(forced.values());sols[key]=ub
       for x,(_,p1)in tab.items():
          if x in forced:assert p1==ub-forced[x],(seed,x,p1,ub-forced[x])
          else:assert p1>10**15
    assert top==sum(sols.values())
    for seq in permutations(v):
       permutations_checked+=1
       if any((seq.index(u)>=seq.index(w))for u,w in ed):continue
       if any(not win[i][0]<=t<=win[i][1]for t,i in enumerate(seq)):continue
       G,R,C=ev(seq)
       if C>B:continue
       valid+=1
       assert lower<=upper and score(G,R,C)<=min(upper,plain)

       # Exact integer comparison of tangent excess to the pair of charges.
       lhs=T*(500000*B*(G-G0)-B*H*(R-R0)-500000*H*(C-C0))
       den=500000*B*H
       arcs=list(zip((n,)+seq,seq+(n,)))
       pairs=[(i,t)for t,i in enumerate(seq)]
       val=sum(arr['s'][x][0]for x in pairs)+sum(arr['e'][x][0]for x in arcs)
       assert lhs<=(val-threshold)*den,(seed,seq,lhs,(val-threshold)*den)
       assert val<=top
       for ix,x in enumerate(arcs):
          i,j=x
          extra=max(arr['s'][i,ix-1][1] if i<n else 0,arr['s'][j,ix][1] if j<n else 0)
          assert top-arr['e'][x][1]-extra>=val
          assert top-arr['e'][x][1]>=val
          if lhs>0:assert arr['e'][x][1]<gap
       if lhs>0:improve+=1
    cnt+=1
for k in range(int(sys.argv[2])if len(sys.argv)>2 else 90):
 check(k,sys.argv[1])
 if k%60==0:print(k,matched,valid,improve,flush=True)
print('PASS',cnt,permutations_checked,matched,valid,improve,flush=True)
