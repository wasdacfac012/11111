from dev import *
for i in sorted(Path('phase15/s03').glob('S03-*.in')):
 w=Path('phase15/bench/dev/r1')/(i.stem+'.fused.out')
 n,L,B,q,o,pin,pout,g,r,ed,win=read_problem(i)
 P=[int(x)-1 for x in w.read_text().split()];pos={x:i for i,x in enumerate(P)}
 mi=[n]*n;ma=[-1]*n
 for x,y in ed:mi[pos[x]]=min(mi[pos[x]],pos[y]);ma[pos[y]]=max(ma[pos[y]],pos[x])
 couples=[(x,y)for x in range(n)for y in range(x,n) if y<mi[x]and x>ma[y]and win[P[x]][1]>=y and win[P[y]][0]<=x]
 starts=[0]*n;ends=[0]*n
 for x,y in couples:starts[x]+=1;ends[y]+=1
 quota=[0]
 for x in range(n):quota.append(quota[-1]+ends[x-1]*starts[x])
 print(i.stem,n,len(couples),sum(starts[x]*(n-x)for x in range(n)),sum(quota[y]-quota[x] for x,y in couples),quota[n]*n)
