#!/usr/bin/env python3
import itertools, json, numpy as np
from scipy.optimize import linprog
from face_joint import Oracle, FORB, Cut, anchors, face_lp, exact_direction, combine, tight_masks, repriced, anchor_route, global_master, segment_cuts, dense_from_ap

def allperms(n):
    return np.asarray(list(itertools.permutations(range(n))),np.int64)

def cuts_all(n):
    for s in range(1,1<<n):
        S=np.asarray([(s>>i)&1 for i in range(n)],bool)
        for mask in range(1,1<<n):
            lam=np.asarray([(mask>>i)&1 for i in range(n)],np.int8)
            h=lam-np.r_[np.int8(0),lam[:-1]]
            yield Cut(S.copy(),h)

def exact_joint_derivative(pA,pD,cuts,weights):
    ga=np.array([[c.values(a,pD[0])[0] for a in pA] for c in cuts],np.int64)
    gd=np.array([[c.values(pA[0],d)[1] for d in pD] for c in cuts],np.int64)
    return int((weights@ga).max()+(weights@gd).max())

def test():
    rng=np.random.default_rng(20261221);oracle=Oracle();checks=0;face_checks=0;der_checks=0;route_checks=0;nontrivial=None
    for n in (3,4,5):
        permsA=allperms(n+1);permsD=allperms(n)
        permsA=permsA[np.all(permsA!=np.arange(n+1),axis=1)]
        basecuts=list(cuts_all(n))
        for sample in range(60):
            A=rng.integers(0,3,(n+1,n+1),dtype=np.int64);np.fill_diagonal(A,FORB)
            D=rng.integers(0,3,(n,n),dtype=np.int64)
            pa_score=A[np.arange(n+1),permsA].sum(axis=1)
            pd_score=D[np.arange(n),permsD].sum(axis=1)
            pA=permsA[pa_score==pa_score.max()];pD=permsD[pd_score==pd_score.max()]
            p=oracle.call(A,D)
            assert p.value==pa_score.max()+pd_score.max()
            ta,td=tight_masks(A,D,p)
            # Exhaustive equality graph characterization.
            assert np.array_equal(ta[np.arange(n+1),permsA].all(1),pa_score==pa_score.max())
            assert np.array_equal(td[np.arange(n),permsD].all(1),pd_score==pd_score.max())
            checks+=1
            # Keep only cuts which individually have nonnegative right derivative
            # but have some strictly violating optimal pair.
            active=[]
            for c in basecuts:
                ga=np.array([c.values(a,pD[0])[0] for a in pA])
                gd=np.array([c.values(pA[0],d)[1] for d in pD])
                if ga.max()+gd.max()>=0 and ga.min()+gd.min()<0:active.append(c)
            if not active:continue
            if len(active)>128:active=[active[k] for k in rng.choice(len(active),128,replace=False)]
            lp,x,y,ta,td=face_lp(A,D,p,active)
            # Independent full vertex master (all optimal APs).
            na=len(pA);nd=len(pD);k=len(active)
            G=np.array([[*[c.values(a,pD[0])[0] for a in pA],*[c.values(pA[0],d)[1] for d in pD]] for c in active],float)
            E=np.array([[1]*na+[0]*nd+[0]*k,[0]*na+[1]*nd+[0]*k],float)
            res=linprog(np.r_[np.zeros(na+nd),np.ones(k)],A_ub=-np.c_[G,np.eye(k)],b_ub=np.zeros(k),A_eq=E,b_eq=[1,1],bounds=(0,None),method='highs')
            assert res.success and abs(res.fun-lp.fun)<1e-7
            face_checks+=1
            if lp.fun>1e-7:
                cert=exact_direction(oracle,ta,td,active,lp)
                if cert is None:raise RuntimeError('failed direction certificate')
                price,da,dd,der=cert;assert der==exact_joint_derivative(pA,pD,active,price)<0
                ids=np.flatnonzero(price)
                for j in ids:assert exact_joint_derivative(pA,pD,[active[j]],np.array([1]))>=0
                der_checks+=1
                # Scale base weights by 1000: integer first step then exactly dominates original gap.
                fac=1+8*n*max(int(np.abs(da).max()),int(np.abs(dd).max()),1)
                q=repriced(oracle,np.where(A==FORB,FORB,A*fac),D*fac,da,dd,1)
                assert q.value==p.value*fac+der
                for route in permsD:
                    aw,dw=anchor_route(n,route)
                    for j in ids:
                        assert sum(active[j].values(aw,dw))>=0;route_checks+=1
                    true=int(A[np.arange(n+1),aw].sum()+D[np.arange(n),dw].sum())*fac
                    assert true<=q.value
                if nontrivial is None:
                    nontrivial=dict(n=n,sample=sample,A=A.tolist(),D=D.tolist(),face_A=len(pA),face_D=len(pD),loss=lp.fun,price=price[ids].tolist(),derivative=der,cuts=[{'S':np.flatnonzero(active[j].S).tolist(),'h':active[j].h.tolist()} for j in ids],single_derivatives=[exact_joint_derivative(pA,pD,[active[j]],np.array([1])) for j in ids],base_scale=fac,old=p.value*fac,new=q.value)
    assert nontrivial is not None,'no multiprice case'
    print(json.dumps(dict(optimal_face_checks=checks,independent_master_checks=face_checks,joint_direction_checks=der_checks,safe_route_cut_checks=route_checks,oracle_calls=oracle.calls,example=nontrivial),indent=2))
if __name__=='__main__':test()
