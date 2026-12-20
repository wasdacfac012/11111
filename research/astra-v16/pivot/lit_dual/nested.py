"""Verify the nested 3+3 feasibility query and score decomposition."""
from itertools import combinations
from random import Random
from math import exp
g=Random(196858)
pairs=ok=repaired=0
for case in range(100):
 n=6+case%7;p=list(range(n));U=n+1
 o=[g.randrange(41) for i in p];f=[g.randrange(1,45) for i in p]
 E=[(i,j)for i,j in combinations(p,2)if g.random()<.05]
 L=[0 if case%4==0 else g.randrange(i+1)for i in p]
 H=[n-1 if case%4==0 else g.randrange(i,n)for i in p]
 G=[[g.randrange(100001)for _ in p]for _ in p];R=[[g.randrange(1001)for _ in p]for _ in p]
 def stats(v):
    return (sum(o[i]*f[j] for i,j in combinations(v,2)),
            sum(G[i][j]for i,j in zip(v,v[1:])),sum(R[i][j]for i,j in zip(v,v[1:])))
 C,A,T=stats(p);B=C+g.randrange(3000)+1;Q=n*50000
 def delta(v):return tuple(x-y for x,y in zip(stats(v),(C,A,T)))
 def truth(v):
    return stats(v)[0]<=B and all(v.index(i)<v.index(j)for i,j in E)and all(L[i]<=t<=H[i]for t,i in enumerate(v))
 def legal(a,b,c):return all(not(a<=i<b<=j<c)for i,j in E)
 def rotate(a,b,c):return p[:a]+p[b:c]+p[a:b]+p[c:]
 for six in combinations(range(U),6):
    for mode in range(2):
       if mode:a,b,d,e,h,c=six
       else:a,d,e,h,b,c=six
       pairs+=1
       left,right,z=(b,c,a-b) if mode else (a,b,c-b)
       hold=range(a,b) if mode else range(b,c);shift=c-b if mode else a-b
       bad=[i for i in range(left,right)if not L[i]<=i+z<=H[i]]
       q=rotate(a,b,c);w=rotate(d,e,h)
       v=q[:d+z]+q[e+z:h+z]+q[d+z:e+z]+q[h+z:]
       cx,gx,rx=delta(q);cy,gy,ry=delta(w)
       assert stats(v)==(C+cx+cy,A+gx+gy,T+rx+ry)
       lo=max(L[i]-j for j,i in enumerate(w[d:h],d));hi=min(H[i]-j for j,i in enumerate(w[d:h],d))
       target=legal(a,b,c)and legal(d,e,h)and all(L[i]<=i+shift<=H[i]for i in hold)and (not bad or d<=bad[0]<=bad[-1]<h)and lo<=z<=hi and cy<=B-C-cx
       assert target==truth(v)
       if target:
          c0,g0,r0=stats(v)
          y=exp(-ry/500000-cy/B)*(Q+A+gx+gy)
          assert abs(y*exp(-(T+rx)/500000-(C+cx)/B)-(Q+g0)*exp(-r0/500000-c0/B))<1e-6
          ok+=1;repaired+=not truth(q)and not truth(w)
print('cases nested_pairs valid both_singles_invalid')
print(100,pairs,ok,repaired)
