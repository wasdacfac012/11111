"""Certified forced rank separators, using direct precedences and separated windows only."""
import argparse,itertools,random
from pathlib import Path
def cuts(p,lo,hi,arcs):
 n=len(p);rank=[0]*n
 for i,u in enumerate(p):rank[u]=i
 direct=[0]*n
 for u,v in arcs:
    assert rank[u]<rank[v]
    direct[rank[v]]|=1<<rank[u]
 byhi=sorted(p,key=hi.__getitem__)
 bylo=sorted(p,key=lo.__getitem__)
 m=0;mask=0
 for v in bylo:
   while m<n and hi[byhi[m]]<lo[v]:
      u=byhi[m];assert rank[u]<rank[v];mask|=1<<rank[u];m+=1
   direct[rank[v]]|=mask
 for j in range(n):
   x=direct[j]
   while x:
      v=x&-x;x-=v;direct[j]|=direct[v.bit_length()-1]
 shared=(1<<n)-1;out=[]
 for k in range(n-1,0,-1):
   shared&=direct[k]
   if shared&((1<<k)-1)==(1<<k)-1:out.append(k)
 return out[::-1]
def parse(inp,out):
 w=inp.read_bytes().split();n=int(w[0]);d=3+4*n+2*n*n;L=int(w[d]);a=d+1;z=a+2*L
 arcs=[(int(w[k])-1,int(w[k+1])-1)for k in range(a,z,2)]
 lo=[int(w[z+2*i])-1 for i in range(n)];hi=[int(w[z+2*i+1])-1 for i in range(n)]
 p=[int(t)-1 for t in out.read_bytes().split()]
 return p,lo,hi,arcs
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--folder',type=Path);a.add_argument('--runs',type=Path);a.add_argument('--self-test',action='store_true');q=a.parse_args()
 if q.self_test:
  rng=random.Random(532714115);total=cc=strong=0
  for t in range(320):
    n=rng.randint(3,7);p=list(range(n));rng.shuffle(p);ind={u:r for r,u in enumerate(p)}
    lo=[rng.randrange(ind[u]+1) for u in range(n)];hi=[rng.randrange(ind[u],n)for u in range(n)]
    e=[(u,v)for u,v in itertools.combinations(p,2)if rng.random()<.40]
    C=cuts(p,lo,hi,e);cc+=len(C);strong+=bool(C)
    for a0 in itertools.permutations(p):
       pos={u:k for k,u in enumerate(a0)}
       if any(not lo[u]<=pos[u]<=hi[u] for u in p)or any(pos[u]>=pos[v]for u,v in e):continue
       total+=1
       assert all(set(p[:k])==set(a0[:k])for k in C)
  print('PASS',320,'cases;',total,'feasible window/precedence orders;',cc,'certified separators in',strong,'cases')
 if q.folder:
  Z=[]
  for inp in sorted(q.folder.glob('*.in')):
    out=q.runs/('R1_'+inp.stem+'_f15.out')
    p,lo,hi,e=parse(inp,out);z=cuts(p,lo,hi,e)
    sizes=[b-a for a,b in zip([0]+z,z+[len(p)])];Z.append((inp.stem,len(p),len(z),max(sizes),max(sizes)/len(p)))
  print('case,n,cuts,max_stage,max_stage_ratio')
  for z in Z:print(','.join(map(str,z)))
