#!/usr/bin/env python3
"""Development-only exact-certified joint mixed-cut face pricing.
LP is heuristic numeric proposal; every value reported as a bound is rechecked
by exact integer APs. No routes are emitted or hidden instances read."""
import argparse, os, sys, subprocess, tempfile, time, math, json
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.optimize import linprog, linear_sum_assignment
ROOT=Path(__file__).resolve().parent
FORB=-1<<60; LIMIT=4*10**13; SCALE=10**10
@dataclass
class AP:
    a:np.ndarray; d:np.ndarray; ua:np.ndarray; va:np.ndarray; ud:np.ndarray; vd:np.ndarray; av:int; dv:int
    @property
    def value(self):return self.av+self.dv

class Oracle:
    def __init__(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='astra_face_')
        self.path=Path(self.tmp.name)/'w.bin';self.calls=0;self.seconds=0.0
    def call(self,A,D):
        n=len(D)
        if np.any((A!=FORB)&(np.abs(A)>LIMIT)) or np.any((D!=FORB)&(np.abs(D)>LIMIT)):raise OverflowError('oracle weight limit')
        with self.path.open('wb') as f: np.asarray(n,dtype=np.int32).tofile(f); np.asarray(A,dtype=np.int64).tofile(f);np.asarray(D,dtype=np.int64).tofile(f)
        t=time.monotonic()
        run=subprocess.run([str(ROOT/'bin/face_exact_ap'),str(self.path)],capture_output=True,check=True,text=True)
        self.calls+=1; self.seconds+=time.monotonic()-t
        lines=run.stdout.splitlines();av,dv=map(int,lines[0].split()); a,ua,va,d,ud,vd=[np.fromstring(s,sep=' ',dtype=np.int64) for s in lines[1:]]
        p=AP(a,d,ua,va,ud,vd,av,dv)
        assert av==sum(A[np.arange(n+1),a]) and dv==sum(D[np.arange(n),d])
        assert np.all((A==FORB)|(ua[:,None]+va[None,:]>=A)) and np.all((D==FORB)|(ud[:,None]+vd[None,:]>=D))
        return p

def load(path):
    with open(path,'rb') as f:
        n=int(np.fromfile(f,dtype=np.int32,count=1)[0])
        A=np.fromfile(f,dtype=np.int64,count=(n+1)**2).reshape(n+1,n+1)
        D=np.fromfile(f,dtype=np.int64,count=n*n).reshape(n,n)
    return A,D

@dataclass
class Cut:
    S:np.ndarray; h:np.ndarray; kind:int=0; task:int=-1
    # kind=0 variation; kind=1 start anchor; kind=2 finish anchor
    def key(self):return (self.kind,self.task,self.S.tobytes(),self.h.tobytes())
    def coefficient(self,ar,ac,dr,dc):
        if self.kind==0:
            n=len(self.S);pad=np.r_[self.S,False]
            return (pad[ar]&~pad[ac]).astype(np.int8), -(self.S[dr]*self.h[dc]).astype(np.int8)
        if self.kind==1:
            return -((ar==len(self.S))&(ac==self.task)).astype(np.int8), ((dr==self.task)&(dc==0)).astype(np.int8)
        return -((ar==self.task)&(ac==len(self.S))).astype(np.int8), ((dr==self.task)&(dc==len(self.S)-1)).astype(np.int8)
    def weights(self,n):
        if self.kind==0:
            p=np.r_[self.S,False]
            return (p[:,None]&~p[None,:]).astype(np.int8), -(self.S[:,None]*self.h[None,:]).astype(np.int8)
        A=np.zeros((n+1,n+1),np.int8);D=np.zeros((n,n),np.int8)
        if self.kind==1:A[n,self.task]=-1;D[self.task,0]=1
        else:A[self.task,n]=-1;D[self.task,n-1]=1
        return A,D
    def values(self,a,d):
        n=len(d)
        if self.kind==0:
            p=np.r_[self.S,False]
            return int((p&~p[a]).sum()), -int(self.h[d[self.S]].sum())
        if self.kind==1:return -int(a[n]==self.task),int(d[self.task]==0)
        return -int(a[self.task]==n),int(d[self.task]==n-1)

def anchors(n):
    return [Cut(np.zeros(n,bool),np.zeros(n,np.int8),k,i) for k in (1,2) for i in range(n)]

def dense_from_ap(p):
    n=len(p.d);x=np.zeros((n+1,n+1));y=np.zeros((n,n))
    x[np.arange(n+1),p.a]=1;y[np.arange(n),p.d]=1
    return x,y

def tight_masks(A,D,p):
    return (A!=FORB)&(p.ua[:,None]+p.va[None,:]==A),(D!=FORB)&(p.ud[:,None]+p.vd[None,:]==D)

def frac_cut(x,y,S):
    z=y[S].sum(axis=0);diff=np.r_[z[:-1]-z[1:],z[-1]]
    lam=(diff>1e-9).astype(np.int8);h=lam-np.r_[np.int8(0),lam[:-1]]
    c=Cut(S.copy(),h)
    pad=np.r_[S,False]
    vio=float(diff[lam>0].sum()-x[pad][:,~pad].sum())
    return c,vio

def cycles(m):
    n=len(m)-1;seen=np.zeros(n+1,bool)
    for i in range(n,-1,-1):
        if seen[i]:continue
        v=[];p=i
        while not seen[p]:
            seen[p]=True
            if p!=n:v.append(p)
            p=int(m[p])
        if v:yield np.asarray(v),i==n

def segment_cuts(x,y,limit=24,existing=(),allow_anchors=True):
    """Exact violation for each sampled S; exhaustive segment score over
       rounded max-weight cycle cover. Rounded cover only supplies candidates."""
    n=len(y);_,m=linear_sum_assignment(x,maximize=True)
    dy=np.c_[y[:,:-1]-y[:,1:],y[:,-1]]
    cand=[]
    for v,openpath in cycles(m):
        l=len(v);order=v if openpath else np.r_[v,v]
        px=np.pad(x[order[:,None],order[None,:]],((1,0),(1,0))).cumsum(axis=0).cumsum(axis=1)
        py=np.r_[np.zeros((1,n)),dy[order].cumsum(axis=0)]
        for a in range(l):
            ends=np.arange(a+1,l+1 if openpath else a+l+1)
            if not openpath and a>0:ends=ends[:-1]
            if not len(ends):continue
            cross=ends-a-(px[ends,ends]-px[ends,a]-px[a,ends]+px[a,a])
            vio=np.maximum(py[ends]-py[a],0).sum(axis=1)-cross
            k=int(np.argmax(vio))
            select={k}
            for leng in (2,4,8,16,32,64,128):
                if leng<=len(ends):select.add(leng-1)
            for k in select:
                if vio[k]>1e-7:
                    seq=order[a:ends[k]]
                    cand.append((float(vio[k]),seq.copy()))
    # Separate true anchor equalities (one side suffices by row/column sums).
    result=[];keys={c.key() for c in existing};sets=[]
    if allow_anchors:
        for k,vi in [(1,x[n,:n]-y[:,0]),(2,x[:n,n]-y[:,-1])]:
            for j in np.flatnonzero(vi>1e-7):
                c=Cut(np.zeros(n,bool),np.zeros(n,np.int8),k,int(j))
                if c.key() not in keys:
                    result.append((c,float(vi[j]))); keys.add(c.key())
    # Diverse path-segment cuts: first strongest raw violation, then normalized.
    if cand:
        top=max(cand,key=lambda p:p[0])
        cand.sort(key=lambda p:p[0]/math.sqrt(len(p[1])),reverse=True)
        cand.insert(0,top)
    for v,seq in cand:
        S=np.zeros(n,bool);S[seq]=True
        c,actual=frac_cut(x,y,S)
        if actual<=1e-7 or c.key() in keys:continue
        # Within a batch avoid pursuing near-identical large path segments.
        if any((S&B).sum()/(S|B).sum()>0.80 for B in sets):continue
        result.append((c,actual));sets.append(S);keys.add(c.key())
        if len(sets)>=limit:break
    return result

def face_lp(A,D,p,cuts):
    ta,td=tight_masks(A,D,p);ar,ac=np.nonzero(ta);dr,dc=np.nonzero(td)
    n=len(D);na=len(ar);nd=len(dr);k=len(cuts);ne=na+nd
    j=np.arange(ne)
    ii=np.r_[ar,dr+2*(n+1),ac+n+1,dc+2*(n+1)+n]
    # Each edge coefficient is 1 in its row and column equality.
    E=sparse.coo_matrix((np.ones(2*ne),(ii,np.r_[j,j])),shape=(4*n+2,ne+k)).tocsc()
    rr=[];cc=[];vv=[]
    for idx,c in enumerate(cuts):
        ga,gd=c.coefficient(ar,ac,dr,dc);g=np.r_[ga,gd]
        nz=np.flatnonzero(g)
        rr.append(np.r_[np.full(len(nz),idx),idx]);cc.append(np.r_[nz,ne+idx]);vv.append(np.r_[-g[nz],-1])
    U=sparse.coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(k,ne+k)).tocsc()
    res=linprog(np.r_[np.zeros(ne),np.ones(k)],A_eq=E,b_eq=np.ones(4*n+2),A_ub=U,b_ub=np.zeros(k),bounds=(0,None),method='highs')
    if not res.success:raise RuntimeError('face LP: '+res.message)
    x=np.zeros_like(A,dtype=float);y=np.zeros_like(D,dtype=float)
    x[ar,ac]=res.x[:na];y[dr,dc]=res.x[na:ne]
    return res,x,y,ta,td

def combine(cuts,prices,n):
    da=np.zeros((n+1,n+1),np.int64);dd=np.zeros((n,n),np.int64)
    for c,w in zip(cuts,prices):
        if w:
            a,d=c.weights(n);da+=np.int64(w)*a.astype(np.int64);dd+=np.int64(w)*d.astype(np.int64)
    return da,dd

def exact_direction(oracle,ta,td,cuts,lp):
    d=np.maximum(0,-lp.ineqlin.marginals)
    n=len(td)
    for scale in (100,1000,10000,100000,1000000):
        price=np.rint(scale*d).astype(np.int64)
        gcd=int(np.gcd.reduce(price))
        if not gcd:continue
        price//=gcd
        da,dd=combine(cuts,price,n)
        p=oracle.call(np.where(ta,da,FORB),np.where(td,dd,FORB))
        if p.value<0:return price,da,dd,p.value
    return None

def repriced(oracle,A,D,da,dd,step):
    return oracle.call(np.where(A==FORB,FORB,A+step*da),np.where(D==FORB,FORB,D+step*dd))

def line_search(oracle,A,D,p,da,dd,maxeval=18):
    lo=0;hi=1;best=p;bstep=0;evals=0
    maxcoeff=max(int(np.abs(da).max()),int(np.abs(dd).max()),1)
    maxbase=max(int(np.abs(A[A!=FORB]).max()),int(np.abs(D[D!=FORB]).max()))
    maxstep=min(10**10,max(1,(LIMIT-maxbase)//maxcoeff))
    def test(step):
        nonlocal best,bstep,evals
        q=repriced(oracle,A,D,da,dd,step);evals+=1
        if q.value<best.value:best=q;bstep=step
        slope=int(da[np.arange(len(A)),q.a].sum()+dd[np.arange(len(D)),q.d].sum())
        return slope
    while evals<maxeval//2:
        s=test(hi)
        if s>=0 or hi==maxstep:break
        lo=hi;hi=min(maxstep,hi*8)
    while hi-lo>1 and evals<maxeval:
        mid=(lo+hi)//2
        if test(mid)<0:lo=mid
        else:hi=mid
    return best,bstep,evals

def anchor_route(n,p):
    a=np.empty(n+1,np.int64);d=np.empty(n,np.int64);a[n]=p[0]
    for t,j in enumerate(p):d[j]=t;a[j]=p[t+1] if t+1<n else n
    return a,d

def global_master(oracle,A,D,root,cuts,witness,seeds,iterations=30):
    """Dantzig-Wolfe restricted master; master reward is a lower bound
       (on relaxed maximization), exact repriced AP is certified upper."""
    n=len(D);idsa={};idsd={};va=[];vd=[];ga=[];gd=[]
    def push(a,d):
        if a.tobytes() not in idsa:
            idsa[a.tobytes()]=len(va)
            va.append((root.av-int(A[np.arange(n+1),a].sum()))/1e7)
            ga.append([c.values(a,d)[0] for c in cuts])
        if d.tobytes() not in idsd:
            idsd[d.tobytes()]=len(vd)
            vd.append((root.dv-int(D[np.arange(n),d].sum()))/1e7)
            gd.append([c.values(a,d)[1] for c in cuts])
    aw,dw=anchor_route(n,witness)
    assert np.all(A[np.arange(n+1),aw]!=FORB) and np.all(D[np.arange(n),dw]!=FORB)
    assert all(sum(c.values(aw,dw))>=0 for c in cuts)
    push(aw,dw);push(root.a,root.d)
    for p in seeds:push(p.a,p.d)
    best=root.value;best_mu=np.zeros(len(cuts),np.int64);history=[];lower=None
    for itr in range(iterations):
        na=len(va);nd=len(vd)
        E=np.array([[1]*na+[0]*nd,[0]*na+[1]*nd],float)
        G=np.c_[np.asarray(ga,float).T,np.asarray(gd,float).T]
        r=linprog(np.r_[va,vd],A_eq=E,b_eq=[1,1],A_ub=-G,b_ub=np.zeros(len(cuts)),bounds=(0,None),method='highs')
        if not r.success:raise RuntimeError('restricted master '+r.message)
        # r.fun is restricted loss: root-r.fun*scale is a feasible
        # restricted convex-combination reward (approx only, not a certified bound).
        price=np.rint(np.maximum(0,-r.ineqlin.marginals)*1e7).astype(np.int64)
        da,dd=combine(cuts,price,n)
        try:q=repriced(oracle,A,D,da,dd,1)
        except OverflowError:
            history.append({'halt':'price overflow'});break
        if q.value<best:best=q.value;best_mu=price.copy()
        newA=q.a.tobytes() not in idsa;newD=q.d.tobytes() not in idsd
        lower=root.value-r.fun*1e7
        history.append({'i':itr,'upper':q.value,'best_upper':best,'master_lower_numeric':lower,'newA':newA,'newD':newD,'active':int(np.count_nonzero(price))})
        push(q.a,q.d)
        if not newA and not newD:break
    return best,best_mu,history

def analyze(A,D,oracle,rounds=3,seps=6,cutlimit=24,anchor=True,master=0,witness=None):
    baseA=A.copy();baseD=D.copy()
    orig=oracle.call(A,D);p=orig;cuts=[];history=[];seeds=[p]
    for rnd in range(rounds):
        x,y=dense_from_ap(p);cert=None
        ta,td=tight_masks(A,D,p)
        for itr in range(seps):
            cand=segment_cuts(x,y,cutlimit,cuts,anchor)
            if not cand:
                # If already cut LP had zero residual and no detected new cuts.
                history.append(dict(round=rnd,iteration=itr,event='no_candidate',cuts=len(cuts)));break
            cuts.extend(c for c,v in cand)
            lp,x,y,ta,td=face_lp(A,D,p,cuts)
            entry=dict(round=rnd,iteration=itr,cuts=len(cuts),new=len(cand),max_violation=max(v for c,v in cand),face_loss=lp.fun,tightA=int(ta.sum()),tightD=int(td.sum()))
            if lp.fun>1e-7:
                cert=exact_direction(oracle,ta,td,cuts,lp)
                if cert:
                    prices,da,dd,der=cert;entry.update(event='joint_descent',derivative=der,active=int(np.count_nonzero(prices)))
                    # Individual derivative oracle: test all active directions independently.
                    indiv=[]
                    for c,w in zip(cuts,prices):
                        if not w:continue
                        aa,dd0=c.weights(len(D))
                        q=oracle.call(np.where(ta,aa,FORB),np.where(td,dd0,FORB));indiv.append(q.value)
                    entry.update(individual_nonnegative=sum(v>=0 for v in indiv),individual_count=len(indiv),individual_max=max(indiv))
                else:entry.update(event='numeric_only')
                history.append(entry);break
            history.append(entry)
        if not cert:break
        prices,da,dd,der=cert
        q,step,evals=line_search(oracle,A,D,p,da,dd)
        history[-1].update(step=step,before=p.value,after=q.value,reduction=p.value-q.value,evals=evals)
        if not step:break
        A=np.where(A==FORB,FORB,A+step*da);D=np.where(D==FORB,FORB,D+step*dd);p=q;seeds.append(p)
    result={'n':len(D),'base_value':orig.value,'joint_value':p.value,'joint_reduction':orig.value-p.value,'cuts':len(cuts),'history':history}
    if master and cuts and witness is not None:
        best,mu,his=global_master(oracle,baseA,baseD,orig,cuts,witness,seeds,master)
        result.update(master_value=best,master_reduction=orig.value-best,master_history=his,master_active=int(np.count_nonzero(mu)))
    result.update(ap_calls=oracle.calls,ap_sec=oracle.seconds)
    return result

def main():
    ap=argparse.ArgumentParser();ap.add_argument('matrix');ap.add_argument('--rounds',type=int,default=3);ap.add_argument('--seps',type=int,default=6);ap.add_argument('--cuts',type=int,default=24);ap.add_argument('--no-anchors',action='store_true');ap.add_argument('--master',type=int,default=0);ap.add_argument('--witness');args=ap.parse_args()
    A,D=load(args.matrix);oracle=Oracle();start=time.monotonic()
    witness=np.loadtxt(args.witness,dtype=np.int64).reshape(-1)-1 if args.witness else None
    result=analyze(A,D,oracle,args.rounds,args.seps,args.cuts,not args.no_anchors,args.master,witness)
    result['sec']=time.monotonic()-start
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
