"""Independent audit via direct integer pair repricing. No max-flow routine or search cache from the solver."""
from pathlib import Path
import sys,hashlib,json,csv,time
import numpy as np
hist,fresh=map(Path,sys.argv[1:3])
def audit(r):
 p=(hist if r['case'].startswith('case')else fresh)/(r['case']+'.in')
 data=p.read_bytes();assert hashlib.sha256(data).hexdigest()==r['sha256']
 lines=data.splitlines()
 n,t0,budget=map(int,lines[0].split());jobs=[tuple(map(int,l.split()[1:]))for l in lines[1:n+1]]
 count=int(lines[3*n+1]);edges=[tuple(int(x)-1 for x in l.split())for l in lines[3*n+2:3*n+2+count]]
 windows=[tuple(int(x)-1 for x in l.split())for l in lines[-n:]]
 route=r['route'];assert sorted(route)==list(range(n));rank={x:i for i,x in enumerate(route)}
 assert all(rank[a]<rank[b]for a,b in edges)
 assert all(l<=rank[i]<=h for i,(l,h)in enumerate(windows))
 c=0;t=t0
 for x in route:o,f,h=jobs[x];c+=o*h+f*t;t+=o
 assert c==r['upper']and c<=budget
 # Route certified above is a valid topological order for both passes.
 raw=[set()for _ in range(n)];post=[set()for _ in range(n)]
 pred=[set()for _ in range(n)];succ=[set()for _ in range(n)]
 for i,j in edges:raw[j].add(i);post[i].add(j)
 lo,hi=map(list,zip(*windows))
 for x in route:
    for a in raw[x]:pred[x]|={a}|pred[a];lo[x]=max(lo[x],lo[a]+1)
    lo[x]=max(lo[x],len(pred[x]))
 for x in reversed(route):
    for b in post[x]:succ[x]|={b}|succ[b];hi[x]=min(hi[x],hi[b]-1)
    hi[x]=min(hi[x],n-1-len(succ[x]))
 for j in route:
    for i in range(n):
       if i!=j and hi[i]<=lo[j]:pred[j].add(i)
    for i in list(pred[j]):pred[j]|=pred[i]
    assert all(rank[i]<rank[j]for i in pred[j])
 # Check each sparse interval price separately. No graph or flow optimality is assumed.
 A=np.zeros((n,n),dtype=np.int64)
 assert sum(abs(h)for _,_,_,h in r['flow'])<10**15
 for u,k,v,h in r['flow']:
    assert 0<=k<n and 0<=v<n and 0<=u<n and u in pred[v]and k not in (u,v)and h>=0
    A[k,u]+=h;A[k,v]-=h
 o,f,h=map(lambda z:np.array(z,dtype=np.int64),zip(*jobs))
 C=2*np.outer(o,f)-A.T
 mask=np.zeros_like(C,dtype=bool)
 for x in range(n):mask[list(pred[x]),x]=True
 D=np.where(mask|mask.T,0,np.maximum(0,C-C.T))
 base=2*sum(t0*f0+h0*o0 for o0,f0,h0 in jobs)+int(C[mask].sum())+int(np.triu(np.where(mask|mask.T,0,C-D),1).sum())
 assert base==r['lb2']<=2*c,(r['case'],base,r['lb2'])
 if base==2*c:return [n,len(r['flow']),base,c,0,0]
 # No pair exclusions in default mode. Plain subset traversal on all potentially cheaper prefixes.
 forbid=[sum(1<<i for i in pred[j])for j in range(n)]
 expired=[sum(1<<i for i in range(n)if hi[i]<t)for t in range(n)]
 if 'screen' in sys.argv[3:]:
    for i in range(n):
       # If i precedes j, each k is either after i or before j.
       paid=D[i]+np.minimum(D[i,:,None],D).sum(axis=0)
       forbid[i]|=sum(1<<int(j)for j in np.flatnonzero(paid>=2*c-base)if int(j)!=i)
 chg=(A-D).T.copy()
 states={0:(base,D.sum(axis=1))}
 steps=visited=0
 for depth in range(n):
    successors={};visited+=len(states)
    for done,(bill,openinc) in states.items():
       if expired[depth]&~done:continue
       assert bill<2*c
       for i in np.flatnonzero(openinc < 2*c-bill).tolist():
          bit=1<<i
          if done&bit or not lo[i]<=depth<=hi[i]or forbid[i]&~done:continue
          d=int(openinc[i]);assert d>=0
          mask2=done|bit;steps+=1
          if mask2 not in successors or bill+d<successors[mask2][0]:
             successors[mask2]=(bill+d,openinc+chg[i])
    states=successors
    if not states:break
 assert not states
 return [n,len(r['flow']),base,c,steps,visited]
w=csv.writer(sys.stdout);w.writerow(['case','n','flows','base2','proven_min','visited','states'])
for r in map(json.loads,open('certificates.jsonl')):
 w.writerow([r['case'],*audit(r)]);sys.stdout.flush()
