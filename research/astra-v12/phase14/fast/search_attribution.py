#!/usr/bin/env python3
"""Post-reveal cold-pair search attribution. Read-only on historical inputs and outputs; no solver invocation."""
from pathlib import Path
from decimal import Decimal,localcontext
import sys,csv,hashlib,json,statistics as st
P=Path(__file__).resolve().parent; ROOT=P.parents[1];sys.path.insert(0,str(ROOT/'phase13'))
from benchmark import read_problem,parse_output,score_order
D=Decimal
def csvread(p):return list(csv.DictReader(open(p)))
def csvwrite(path,rows):
    with path.open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def avg(v):return sum(v,D(0))/len(v)
def main():
  rows=[];case_pairs=[]
  with localcontext()as ctx:
    ctx.prec=60
    meta={x['case']:x for x in csvread(P/'pair_bench/results.csv')}
    for x in csvread(P/'pair_primal.csv'):
        case=x['case']; cohort='formal-post-reveal' if case in meta else 'development'
        assert x['status']=='OK'
        if case in meta:
            q=meta[case];fn=ROOT/q['input'];assert sha(fn)==q['input_sha256']
            fd=fn.parent.parent.parent/'formal'; comp={r['case']:r for r in csvread(fd/'comparison.csv')}[case]
            # Pair_primal's reference is the formal candidate arithmetic mean. Recompute both rounds.
            refs=[('formal-candidate',f'r{i}',fd/f'r{i}'/f'{case}.candidate.out',comp[f'candidate_r{i}_out_sha256'],comp[f'candidate_r{i}_score'])for i in (1,2)]
            refs += [('formal-baseline',f'r{i}',fd/f'r{i}'/f'{case}.baseline.out',comp[f'baseline_r{i}_out_sha256'],comp[f'baseline_r{i}_score'])for i in (1,2)]
        else:
            fn=ROOT/'phase12/dev/inputs'/f'{case}.in'
            refs=[('dev-reference','r1',ROOT/'phase12/dev_baseline/r1'/f'{case}.baseline.out',None,x['reference'])]
            # Supplementary mature V47 vs mixed development comparisons (not original pair_primal reference).
            for i in (1,2):
                for solver in ('baseline','candidate'):
                    path=ROOT/'phase13/v47_vs_mixed_dev'/f'r{i}'/f'{case}.{solver}.out'
                    if path.exists():refs.append((f'dev-v47-vs-mixed-{solver}',f'r{i}',path,None,None))
        p=read_problem(str(fn));Q=D(sum(p.quality));B=D(p.budget);coldpath=P/'pair_primal'/f'{case}.out';cp=parse_output(coldpath);s=score_order(p,cp,True);Y=Q+s['gain_milli'];sc=s['score']
        assert abs(sc-D(x['actual']))<D('1e-9')
        mainref=[];primary='formal-candidate' if case in meta else 'dev-reference'
        for tag,round_no,path,h,expected in refs:
            if h:assert sha(path)==h
            seq=parse_output(path);t=score_order(p,seq,True);z=t['score']
            if expected is not None:assert abs(z-D(expected))<D('1e-8'),(case,tag,z,expected)
            g=((Q+t['gain_milli'])/Y).ln();r=D(s['risk_milli']-t['risk_milli'])/500000;c=D(s['cost']-t['cost'])/B;desc={'gain':g,'risk':r,'fee':c};total=(z/sc).ln();assert abs(g+r+c-total)<D('1e-56')
            shared=len(set(zip(cp,cp[1:])) & set(zip(seq,seq[1:])))
            row=dict(case=case,cohort=cohort,reference=tag,round=round_no,n=p.n,Q=Q,budget=p.budget,cold_score=sc,ref_score=z,point_loss=z-sc,cold_gain=s['gain_milli'],ref_gain=t['gain_milli'],cold_risk=s['risk_milli'],ref_risk=t['risk_milli'],cold_fee=s['cost'],ref_fee=t['cost'],cold_budget_used=D(s['cost'])/B,ref_budget_used=D(t['cost'])/B,log_loss_gain=g,log_loss_risk=r,log_loss_fee=c,log_loss_total=total,dominant=max(desc,key=desc.get),shared_arcs=shared,cold_out_sha256=sha(coldpath),ref_out_sha256=sha(path),ref_path=str(path.relative_to(ROOT)))
            rows.append(row)
            if tag==primary:mainref.append(row)
        # Log decomposition averaged over rounds equals ratio to geometric mean (never erroneously to arithmetic).
        # For arithmetic mean, add explicit Jensen correction log(arithmetic/geometric).
        scores=[r['ref_score']for r in mainref];a=avg(scores);assert abs(a-D(x['reference']))<D('1e-8')
        g,r,c=(avg([z[k]for z in mainref])for k in ('log_loss_gain','log_loss_risk','log_loss_fee'))
        geo_loss=g+r+c;arith_loss=(a/sc).ln();j=arith_loss-geo_loss
        assert j>=-D('1e-56')
        desc={'gain':g,'risk':r,'fee':c}
        case_pairs.append(dict(case=case,cohort=cohort,n=p.n,cold_score=sc,ref_arithmetic_mean=a,point_loss=a-sc,log_loss_gain=g,log_loss_risk=r,log_loss_fee=c,log_loss_geometric=geo_loss,log_mean_correction=j,log_loss_arithmetic=arith_loss,dominant=max(desc,key=desc.get),cold_budget_used=D(s['cost'])/B,ref_budget_used=avg([z['ref_budget_used']for z in mainref]),cold_gain=s['gain_milli'],ref_gain=avg([D(z['ref_gain'])for z in mainref]),cold_risk=s['risk_milli'],ref_risk=avg([D(z['ref_risk'])for z in mainref]),shared_arc_fraction=avg([D(z['shared_arcs'])/D(p.n-1)for z in mainref])))
    csvwrite(P/'search_attribution_rounds.csv',rows);csvwrite(P/'search_attribution.csv',case_pairs)
    for cohort in ('formal-post-reveal','development'):
        a=[r for r in case_pairs if r['cohort']==cohort];print('\n',cohort,len(a),'point_total',sum(r['point_loss'] for r in a))
        for k in ('log_loss_gain','log_loss_risk','log_loss_fee','log_loss_geometric','log_mean_correction','cold_budget_used','ref_budget_used','shared_arc_fraction'):
            print(k,float(avg([r[k]for r in a])))
        print('dom', {k:sum(r['dominant']==k for r in a)for k in ('gain','risk','fee')})
    print('\nname point_loss gain risk fee dominant')
    for a in case_pairs:print(a['case'],*[f'{a[k]:.8f}' for k in ('point_loss','log_loss_gain','log_loss_risk','log_loss_fee')],a['dominant'])
if __name__=='__main__':main()
