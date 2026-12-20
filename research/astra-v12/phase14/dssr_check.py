#!/usr/bin/env python3
"""Independent complete enumeration check for FaceDSSR local-memory relaxation."""
import pathlib,tempfile,subprocess,random,itertools,json
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent
FORB=-(1<<60)
def dump(A,D,file):
    with open(file,'wb') as f:
        np.array(len(D),dtype=np.int32).tofile(f)
        np.array(A,dtype=np.int64).tofile(f)
        np.array(D,dtype=np.int64).tofile(f)
def invoke(file,width,B,rounds,mode,limit,cuts,cutpath):
    cutpath.write_text(''.join(' '.join(map(str,c))+'\n' for c in cuts))
    ret=subprocess.run([str(ROOT/'bin/face_dssr'),str(file),str(width),str(B),str(rounds),str(mode),str(limit),str(cutpath)],check=True,capture_output=True,text=True)
    lines=ret.stdout.splitlines();res=[];final=[]
    for l in lines:
        z=l.split()
        if z[0]=='base':base=int(z[1])
        elif z[0]=='round':
            r,k,B,v,u=map(int,z[1:6]);res.append(dict(round=r,k=k,B=B,v=v,u=u,sec=float(z[6]),arcs=int(z[7]),actual_arcs=int(z[8]),states=int(z[9]),loops=int(z[10]),p=None))
        elif z[0]=='path':res[-1]['p']=tuple(map(int,z[1:]))
        elif z[0]=='cut':final.append(tuple(map(int,z[1:])))
        else:raise ValueError(l)
    return base,res,final
def allowed(p,cuts):
    for i,l,r,e in cuts:
        q=p[l:r+1].count(i)
        if q>1 or (e and q!=1):return False
    return True
def main():
    rng=random.Random(20261224)
    counts=dict(instances=0,enumerated_paths=0,distinct_paths=0,independent_oracles=0,adaptive_rounds=0,clipped=0,exact_return=0)
    with tempfile.TemporaryDirectory() as td:
        file=pathlib.Path(td)/'mat.bin';cutpath=pathlib.Path(td)/'cuts.txt'
        for n in range(2,7):
            for sample in range(20):
                w=list(range(n));rng.shuffle(w)
                A=[[rng.randrange(10) if i!=j and rng.random()<.85 else FORB for j in range(n+1)] for i in range(n+1)]
                D=[[rng.randrange(10) if rng.random()<.7 else FORB for t in range(n)] for i in range(n)]
                path=[n]+w+[n]
                for i,j in zip(path,path[1:]):A[i][j]=rng.randrange(10)
                for t,i in enumerate(w):D[i][t]=rng.randrange(10)
                vals=[]
                for p in itertools.product(range(n),repeat=n):
                    es=[A[i][j] for i,j in zip((n,)+p,p+(n,))]+[D[i][t] for t,i in enumerate(p)]
                    if FORB not in es:vals.append((sum(es),p))
                assert vals
                true=[(v,p) for v,p in vals if len(set(p))==n]
                assert true
                best=min(vals)[0]
                counts['instances']+=1;counts['enumerated_paths']+=len(vals);counts['distinct_paths']+=len(true)
                dump(A,D,file)
                for mode in [0,1,2]:
                    # manual interval set with arbitrary at-most-once cuts and safe exact ones
                    occ=[0]*n;cuts=[];width=rng.randrange(1,5)
                    for _ in range(12):
                        i=rng.randrange(n);e=rng.randrange(2)
                        if e:ts=[t for t in range(n) if D[i][t]!=FORB];l,r=min(ts),max(ts)
                        else:l,r=sorted(rng.sample(range(n),2))
                        c=i,l,r,e
                        if max(occ[l:r+1])>=width or c in cuts:continue
                        cuts.append(c)
                        for t in range(l,r+1):occ[t]+=1
                    expected=min(v for v,p in vals if allowed(p,cuts))
                    for B in [rng.randrange(0,100),10**6]:
                        base,rs,retcuts=invoke(file,width,B,1,mode,100,cuts,cutpath)
                        assert base==best,(base,best)
                        assert len(rs)==1 and retcuts==cuts
                        q=rs[0];counts['independent_oracles']+=1
                        assert q['v']==min(expected,B+1),(n,sample,expected,B,q)
                        if expected<=B:
                            counts['exact_return']+=1;assert q['p'] is not None and (expected,q['p']) in vals and allowed(q['p'],cuts)
                        else:
                            counts['clipped']+=1;assert q['p'] is None
                    # autonomous DSSR: final exact oracle is independently enumerated
                    base,rs,retcuts=invoke(file,width,10**6,6,mode,2,[],cutpath)
                    assert base==best
                    assert all(rs[k]['v']<=rs[k+1]['v'] for k in range(len(rs)-1))
                    assert rs[0]['v']==best
                    assert rs[-1]['v']==min(v for v,p in vals if allowed(p,retcuts))
                    for q in rs:
                        counts['adaptive_rounds']+=1
                        prefix=retcuts[:q['k']]
                        ev=min(v for v,p in vals if allowed(p,prefix))
                        assert q['v']==ev<=min(v for v,p in true)
                        assert q['p'] is not None and (ev,q['p']) in vals and allowed(q['p'],prefix)
    counts['failures']=0
    print(json.dumps(counts,indent=2))
if __name__=='__main__':main()
