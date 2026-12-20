#!/usr/bin/env python3
"""Exact necessary linear support inequalities from independently audited feasible leaves."""
from pathlib import Path
from fractions import Fraction as F
import json
d=Path(__file__).resolve().parent
root=d.parents[2]
out={}
for case in ('CF-03','CF-08'):
    a=json.loads((d/f'{case}.independent.json').read_text())
    B=int((root/'phase14/fusion/blind/inputs'/f'{case}.in').read_text().split(None,3)[2]);S=500000
    # X-linear objective maximizer at x=H,y=eta*H:
    # each legal competitor provides A*x+C*y >= D.
    comb=[((z['risk']-a['risk'])*B,(z['bill']-a['bill'])*S,(z['X']-a['X'])*B*S) for z in a['leaf_audit']]
    def project(ineq):
        lo=F(0);hi=None;L=U=None;const=[]
        for p,q,i in ineq:
            if p>0 and q/p>lo:lo=q/p;L=i
            elif p<0 and (hi is None or q/p<hi):hi=q/p;U=i
            elif p==0 and q>0:const.append(i)
        return dict(lo=str(lo),hi=None if hi is None else str(hi),lo_float=float(lo),hi_float=None if hi is None else float(hi),lower_sources=L,upper_sources=U,inconsistent_constant=const,empty=bool(const or (hi is not None and (hi<=0 or lo>hi))))
    singly=project([(F(r+c),F(z),(i,)) for i,(r,c,z) in enumerate(comb)])
    boundsL=[(F(1),F(0),'eta>=1')];boundsU=[];ineq=[]
    for i,(r,c,z) in enumerate(comb):
        if c>0:boundsL.append((F(-r,c),F(z,c),i))
        elif c<0:boundsU.append((F(-r,c),F(z,c),i))
        else:ineq.append((F(r),F(z),(i,)))
    for m,k,i in boundsL:
        for n,g,j in boundsU:ineq.append((n-m,k-g,(i,j)))
    jointly=project(ineq)
    route=(d/f'{case}.price.out').read_text().split()
    same=[route==(root/'phase14/fusion/formal'/f'r{i}'/f'{case}.candidate.out').read_text().split() for i in (1,2)]
    out[case]=dict(n=a['n'],H=a['H'],X=a['X'],B=B,price_witness_matches_formal_rounds=same,all_eta1=singly,all_eta_ge1=jointly,
                   leaf_indexed_linear_inequalities=comb,convention='r*H+c*(H*eta)>=z; H>0 eta>=1, indices refer to independent JSON leaf_audit, zeros based.')
(d/'support.json').write_text(json.dumps(out,indent=2)+'\n')
for k,v in out.items():print(k,v['all_eta1'],v['all_eta_ge1'])
