#!/usr/bin/env python3
"""Independent full enumeration for rank-indexed ng memory."""
import pathlib,tempfile,subprocess,random,itertools,json
from dssr_check import dump,FORB,ROOT
def admissible(p,mem):
    history=set()
    for t,i in enumerate(p):
        if i in history:return False
        history=(history|{i})&set(mem.get((t,i),[]))
    return True
def invoke(file,B,width,rounds,mem,mp):
    mp.write_text(''.join(f'{t} {i} {k}\n' for (t,i),v in mem.items() for k in v))
    ret=subprocess.run([str(ROOT/'bin/face_ng'),str(file),str(width),str(B),str(rounds),'500',str(mp)],check=True,capture_output=True,text=True)
    rs=[];nm={}
    for l in ret.stdout.splitlines():
        z=l.split()
        if z[0]=='base':base=int(z[1])
        elif z[0]=='round':rs.append(dict(k=int(z[2]),v=int(z[4]),p=None))
        elif z[0]=='path':rs[-1]['p']=tuple(map(int,z[1:]))
        elif z[0]=='memory':t,i,k=map(int,z[1:]);nm.setdefault((t,i),[]).append(k)
        else:raise ValueError(l)
    return base,rs,nm
def main():
    rng=random.Random(20261225)
    totals=dict(instances=0,enumerated_paths=0,distinct_paths=0,oracle_calls=0,adaptive_rounds=0,clipped_calls=0,failures=0)
    with tempfile.TemporaryDirectory() as tdir:
        file=pathlib.Path(tdir)/'mat.bin';mp=pathlib.Path(tdir)/'ng.txt'
        for n in range(2,7):
            for trial in range(24):
                perm=list(range(n));rng.shuffle(perm)
                A=[[rng.randrange(18) if i!=j and rng.random()<.85 else FORB for j in range(n+1)] for i in range(n+1)]
                D=[[rng.randrange(18) if rng.random()<.83 else FORB for t in range(n)] for i in range(n)]
                for i,j in zip([n]+perm,perm+[n]):A[i][j]=rng.randrange(18)
                for t,i in enumerate(perm):D[i][t]=rng.randrange(18)
                vals=[]
                for p in itertools.product(range(n),repeat=n):
                    es=[A[i][j] for i,j in zip((n,)+p,p+(n,))]+[D[i][t] for t,i in enumerate(p)]
                    if FORB not in es:vals.append((sum(es),p))
                assert vals
                true=[(v,p) for v,p in vals if len(set(p))==n]
                assert true;exact=min(true)[0];base=min(vals)[0]
                totals['instances']+=1;totals['enumerated_paths']+=len(vals);totals['distinct_paths']+=len(true)
                dump(A,D,file)
                for width in range(1,min(5,n+1)):
                    mem={(t,i):rng.sample(range(n),rng.randint(0,width)) for t in range(n) for i in range(n)}
                    val=min(v for v,p in vals if admissible(p,mem))
                    assert val<=exact and all(admissible(p,mem) for _,p in true)
                    for B in [rng.randrange(0,200),10**6]:
                        b,rs,nm=invoke(file,B,width,1,mem,mp);q=rs[0]
                        assert b==base and q['v']==min(val,B+1),(n,trial,width,B,q,val)
                        assert all(z==nm.get(x,[]) for x,z in mem.items())
                        totals['oracle_calls']+=1
                        if B<val:totals['clipped_calls']+=1;assert q['p'] is None
                        else:assert (val,q['p']) in vals and admissible(q['p'],mem)
                    b,rs,nm=invoke(file,10**6,width,12,{},mp)
                    # independently reconstruct the adaptive ng memory each round
                    cur={}
                    for index,q in enumerate(rs):
                        ev=min(v for v,p in vals if admissible(p,cur))
                        assert q['v']==ev<=exact and (ev,q['p']) in vals and admissible(q['p'],cur)
                        totals['adaptive_rounds']+=1
                        if index+1==len(rs):break
                        p=q['p'];last={};cycles=[]
                        for t,i in enumerate(p):
                            if i in last:cycles.append((last[i],t))
                            last[i]=t
                        for a,b in sorted(cycles,key=lambda ab:(ab[1]-ab[0],ab[0])):
                            i=p[a]
                            if any(i not in cur.get((t,p[t]),[]) and len(cur.get((t,p[t]),[]))>=width for t in range(a,b)):continue
                            for t in range(a,b):
                                h=cur.setdefault((t,p[t]),[])
                                if i not in h:h.append(i)
                    assert nm==cur
    print(json.dumps(totals,indent=2))
if __name__=='__main__':main()
