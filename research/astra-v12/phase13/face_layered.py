#!/usr/bin/env python3
"""Development-only common path relaxation. Exact DP certificates; no routes emitted."""
import argparse,json,sys,time,subprocess,tempfile,itertools
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from face_joint import Oracle,load,FORB,LIMIT,ROOT
class PathOracle:
    def __init__(self,A,D):
        self.A=A;self.D=D;self.n=len(D);self.tmp=tempfile.TemporaryDirectory(prefix='astra_path_');self.path=Path(self.tmp.name)/'red.bin';self.calls=0;self.seconds=0
    def call(self,rho,tight=False):
        A=self.A;D=self.D;rho=np.asarray(rho,np.int64)
        if tight:A=np.where(A==0,A,FORB);D=np.where(D==0,D,FORB)
        with self.path.open('wb') as f:np.asarray(self.n,dtype=np.int32).tofile(f);A.astype(np.int64).tofile(f);D.astype(np.int64).tofile(f);rho.tofile(f)
        t=time.monotonic()
        s=subprocess.run([str(ROOT/'bin/face_path_dp'),str(self.path)],capture_output=True,text=True,check=True).stdout.strip()
        self.seconds+=time.monotonic()-t;self.calls+=1
        if s=='infeasible':return None
        lines=s.splitlines();val,raw=map(int,lines[0].split());p=np.fromstring(lines[1],sep=' ',dtype=np.int64)
        c=np.bincount(p,minlength=self.n)
        assert val==raw+int(rho@(c-1))
        assert raw==self.cost(p)
        return val,raw,p,c
    def cost(self,p):
        v=np.r_[self.n,p,self.n]
        weights=self.A[v[:-1],v[1:]]
        pos=self.D[p,np.arange(self.n)]
        assert np.all(weights!=FORB) and np.all(pos!=FORB)
        return int(weights.sum()+pos.sum())

def reduced(A,D,root):
    RA=np.where(A==FORB,FORB,root.ua[:,None]+root.va[None,:]-A)
    RD=np.where(D==FORB,FORB,root.ud[:,None]+root.vd[None,:]-D)
    assert np.all((RA==FORB)|(RA>=0)) and np.all((RD==FORB)|(RD>=0))
    return RA,RD

def master(po,witness,iterations=30,scale=10**7,penalty=None):
    n=po.n;C=[];R=[];P=set();history=[];best=-10**30;best_rho=np.zeros(n,np.int64)
    def add(p):
        if p.tobytes() in P:return False
        P.add(p.tobytes());C.append(np.bincount(p,minlength=n));R.append(po.cost(p)/scale);return True
    add(witness)
    q=po.call(np.zeros(n,np.int64))
    assert q is not None
    add(q[2]);best=q[0];initial=q
    # L1-soft restricted master if penalty is supplied: each task quota can
    # deviate at cost penalty, boxing dual prices; witness remains feasible.
    for itr in range(iterations):
        k=len(R)
        E=np.r_[np.asarray(C,float).T,np.ones((1,k))]
        if penalty is None:
            obj=np.asarray(R)
        else:
            E=np.c_[E,np.r_[np.eye(n),np.zeros((1,n))],np.r_[-np.eye(n),np.zeros((1,n))]]
            obj=np.r_[R,np.full(2*n,penalty)]
        r=linprog(obj,A_eq=E,b_eq=np.ones(n+1),bounds=(0,None),method='highs')
        if not r.success:raise RuntimeError('path restricted master '+r.message)
        rho=np.rint(-r.eqlin.marginals[:n]*scale).astype(np.int64)
        rho-=int(np.median(rho))
        if np.max(np.abs(rho))>LIMIT:history.append({'event':'price overflow'});break
        q=po.call(rho)
        if q[0]>best:best=q[0];best_rho=rho.copy()
        new=add(q[2])
        history.append(dict(iteration=itr,lower=q[0],best_lower=best,restricted_upper_numeric=r.fun*scale,columns=len(R),unique=int(np.count_nonzero(q[3])),new=new))
        if not new:break
    return initial,best,best_rho,history

def analyze(A,D,witness,iters=24,penalty=None):
    root=Oracle().call(A,D);RA,RD=reduced(A,D,root);po=PathOracle(RA,RD)
    actual=po.cost(witness)
    assert len(set(witness))==len(D)
    st=time.monotonic();tight=po.call(np.zeros(len(D),np.int64),tight=True)
    q,best,rho,history=master(po,witness,iters,penalty=penalty)
    assert q[0]>=0 and best<=actual
    return dict(n=len(D),base_value=root.value,witness_gap=actual,tight_path_exists=tight is not None,tight_path_unique=int(np.count_nonzero(tight[3])) if tight is not None else 0,
                first_reduction=q[0],first_path_unique=int(np.count_nonzero(q[3])),best_reduction=best,best_history=history,
                ap_ub_value=root.value-best,dp_calls=po.calls,dp_sec=po.seconds,sec=time.monotonic()-st)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('matrix');ap.add_argument('witness');ap.add_argument('--iters',type=int,default=24);ap.add_argument('--penalty',type=float);args=ap.parse_args()
    A,D=load(args.matrix);w=np.loadtxt(args.witness,dtype=np.int64).reshape(-1)-1
    print(json.dumps(analyze(A,D,w,args.iters,args.penalty),indent=2))
if __name__=='__main__':main()
