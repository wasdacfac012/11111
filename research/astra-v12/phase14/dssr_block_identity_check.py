#!/usr/bin/env python3
"""Independent complete enumeration of anchor-block bill and G/R decomposition.
Synthetic small instances; no real solver data, no LP/numeric objective claim.
"""
import random,itertools,json
def check(seed=20261226):
    rng=random.Random(seed);counts={'instances':0,'permutations':0,'nonzero_cross':0,'failures':0}
    for n in range(3,9):
        for b in (2,3):
            for rep in range(12):
                p=list(range(n));rng.shuffle(p)
                O=[rng.randrange(1,100) for _ in p];F=[rng.randrange(1,100) for _ in p]
                post=[rng.randrange(1,100) for _ in p];initial=rng.randrange(1,100)
                G=[[rng.randrange(100000) for j in p] for i in p];R=[[rng.randrange(1000) for j in p] for i in p]
                fixed={t for t in range(n) if t%(b+1)==b}
                free=[t for t in range(n) if t not in fixed]
                blocks=[];l=0
                while l<n:
                    if l in fixed:l+=1;continue
                    r=l+1
                    while r<n and r not in fixed:r+=1
                    blocks.append((l,r));l=r
                def real(q):
                    x=initial;C=0
                    for i in q:C+=x*F[i]+O[i]*post[i];x+=O[i]
                    return C,sum(G[i][j] for i,j in zip(q,q[1:])),sum(R[i][j] for i,j in zip(q,q[1:]))
                def ci(q,l,r):return sum(O[q[i]]*F[q[j]] for i in range(l,r) for j in range(i+1,r))
                def arcs(q,l,r,M):return sum(M[q[i]][q[i+1]] for i in range(max(0,l-1),min(r,n-1)))
                orig=real(p);counts['instances']+=1
                for perm in itertools.permutations([p[t] for t in free]):
                    q=p[:]
                    for t,i in zip(free,perm):q[t]=i
                    delta=[];dg=dr=0
                    for l,r in blocks:
                        do=sum(O[i] for i in q[l:r])-sum(O[i] for i in p[l:r])
                        df=sum(F[i] for i in q[l:r])-sum(F[i] for i in p[l:r])
                        dl=ci(q,l,r)-ci(p,l,r)+do*sum(F[i] for i in p[r:])+df*sum(O[i] for i in p[:l])
                        delta.append((dl,do,df))
                        dg+=arcs(q,l,r,G)-arcs(p,l,r,G);dr+=arcs(q,l,r,R)-arcs(p,l,r,R)
                    cross=sum(delta[i][1]*delta[j][2] for i in range(len(delta)) for j in range(i+1,len(delta)))
                    want=(orig[0]+sum(d[0] for d in delta)+cross,orig[1]+dg,orig[2]+dr)
                    got=real(q);assert got==want,(n,b,p,q,got,want)
                    counts['permutations']+=1;counts['nonzero_cross']+=cross!=0
    return counts
if __name__=='__main__':print(json.dumps(check(),indent=2))
