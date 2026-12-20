#!/usr/bin/env python3
"""Read-only independent scorer for development witness experiments."""
import argparse,csv,json
from decimal import Decimal
from pathlib import Path
from bench_roots import ROOT,P,read_problem,check,sha

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('instance',type=Path)
    ap.add_argument('output',type=Path)
    ap.add_argument('--reference',default='dev_mixed_412',help='group from bench_roots.csv')
    ap.add_argument('--solver',default='baseline',help='reference solver/mode')
    ap.add_argument('--round',default='1')
    a=ap.parse_args()
    ip=a.instance.resolve();op=a.output.resolve()
    ih=sha(ip)
    p=read_problem(ip)
    try:
        score,cost,gain,risk=check(p,op)
        report=dict(status='OK',score=str(score),cost=cost,gain_milli=gain,risk_milli=risk)
    except (AssertionError,ValueError,FileNotFoundError):
        score=Decimal(0);report=dict(status='INVALID_WITNESS',score='0')
    with (P/'bench_roots.csv').open() as f:
        ref=[r for r in csv.DictReader(f) if r['input_sha256']==ih and r['group']==a.reference and r['solver']==a.solver and r['round']==a.round]
    assert len(ref)<=1
    if ref:
        r=ref[0];base=Decimal(r['decimal_score']);report.update(reference=r['output'],reference_score=str(base),delta=str(score-base),reference_internal_s=r['internal_s'])
    else:report.update(reference=None)
    report.update(input_sha256=ih,output_sha256=sha(op) if op.is_file() else None,classification='OFFLINE DEVELOPMENT SCORE ONLY')
    print(json.dumps(report,indent=2))
    if report['status']!='OK':raise SystemExit(1)
if __name__=='__main__':main()
