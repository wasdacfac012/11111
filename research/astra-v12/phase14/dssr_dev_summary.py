#!/usr/bin/env python3
"""Summarize saved exact-DP logs; seconds are per-oracle reported wall time."""
from pathlib import Path
import csv,math
R=Path(__file__).resolve().parent
def main():
    rows=[]
    for label in ('weak','mature'):
        d=R/'dssr_dev'/label
        for f in sorted(d.glob('*.root')):
            case=f.stem;n,root,ub,T,_=map(float,f.read_text().split())
            for log in sorted(d.glob(case+'.*4.log')):
                rs=[]
                for line in log.read_text().splitlines():
                    if line.startswith('round '):
                        z=line.split();r,k,B,v,u=map(int,z[1:6]);sec=float(z[6]);rs.append((r,k,B,v,u,sec))
                if not rs:continue
                r,k,B,v,u,_=rs[-1];L0=rs[0][3]
                rows.append(dict(seed=label,case=case,n=int(n),mode=log.name.split('.')[1],rounds=r+1,tracked=k,base=L0,bound=v,distinct=u,
                                 clipped=int(v==B+1 and u==0),root_score_ub=ub,
                                 tightened_ub=ub*math.exp(-v/T),extra_score_ub_reduction=ub*(math.exp(-L0/T)-math.exp(-v/T)),
                                 dp_seconds=sum(q[-1] for q in rs)))
    with (R/'dssr_bound_development.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
if __name__=='__main__':main()
