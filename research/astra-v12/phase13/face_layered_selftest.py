#!/usr/bin/env python3
import itertools,json,numpy as np
from face_joint import FORB,Oracle
from face_layered import PathOracle,reduced
from face_joint import anchor_route
def main():
    rng=np.random.default_rng(20261222);checks=0;real=0;paths=0
    for n in range(2,7):
        ap_oracle=Oracle()
        for sample in range(16):
            A=rng.integers(-20,21,(n+1,n+1),dtype=np.int64);D=rng.integers(-20,21,(n,n),dtype=np.int64)
            A[rng.random(A.shape)<0.15]=FORB;D[rng.random(D.shape)<0.15]=FORB
            np.fill_diagonal(A,FORB)
            witness=rng.permutation(n)
            a,d=anchor_route(n,witness)
            # Ensure at least one valid distinct path.
            A[np.arange(n+1),a]=rng.integers(-20,21,n+1);D[np.arange(n),d]=rng.integers(-20,21,n)
            p=ap_oracle.call(A,D);RA,RD=reduced(A,D,p);po=PathOracle(RA,RD)
            rho=rng.integers(-50,51,n,dtype=np.int64)
            # Enumerate all n^n sequences (repetition permitted) in NumPy.
            seq=np.asarray(list(itertools.product(range(n),repeat=n)),dtype=np.int64)
            v=np.c_[np.full(len(seq),n),seq,np.full(len(seq),n)]
            aa=RA[v[:,:-1],v[:,1:]];dd=RD[seq,np.arange(n)]
            ok=np.all(aa!=FORB,axis=1)&np.all(dd!=FORB,axis=1)
            seq=seq[ok];r=aa[ok].sum(1)+dd[ok].sum(1)
            actualmin=int((r+rho[seq].sum(1)-rho.sum()).min())
            q=po.call(rho)
            assert q[0]==actualmin;checks+=1;paths+=len(seq)
            z=po.call(np.zeros(n,np.int64),tight=True)
            assert (z is not None)==(int(r.min())==0);checks+=1
            for route in itertools.permutations(range(n)):
                route=np.asarray(route);a,d=anchor_route(n,route)
                aw=A[np.arange(n+1),a];dw=D[np.arange(n),d]
                if np.any(aw==FORB) or np.any(dw==FORB):continue
                true=int(aw.sum()+dw.sum())
                assert true==p.value-po.cost(route)
                assert true<=p.value-q[0]
                real+=1
    print(json.dumps({'exact_dp_checks':checks,'allowed_repeated_paths_enumerated':paths,'distinct_route_bound_checks':real},indent=2))
if __name__=='__main__':main()
