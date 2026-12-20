from decimal import Decimal as D, localcontext, ROUND_CEILING
from pathlib import Path
import csv,sys
r=Path(sys.argv[1]).resolve()/'global/fresh'
with open('bounds.csv','w') as table,open('bound_rationals.csv','w') as vals:
 w=csv.writer(table);v=csv.writer(vals)
 w.writerow(['case','family','n','sha256','smith','budget','half_slot_bound','baseline','joined','arc_only_upper','joint_upper','best_verified_upper','baseline_gap','joined_gap'])
 v.writerow(['case','n','H','normalizer','smith','budget','twice_slot_bound','arcs','mu','joint','numerator','denominator','exp_upper','score_upper','offline_s'])
 for row in csv.DictReader(open('joined.csv')):
    i=row['id'];data=(r/f'{i}.bound').read_text().splitlines()
    best=[D('Infinity'),D('Infinity')]
    assert len(data)>=2
    with localcontext() as c:
      c.prec=70;c.rounding=ROUND_CEILING
      for s in data:
        x=s.split();n,h,den,m,b,p,arcs,mu,j,u,d=map(int,x[:-1])
        # exp uses nearest-even independently of the context rounding mode.
        # next_plus then bounds it from above.
        e=(D(u)/D(d)).exp().next_plus()
        val=(100*h*e/D(den)).quantize(D('0.000000000001'))
        v.writerow([i,*x[:-1],e,val,x[-1]])
        best[j]=min(best[j],val)
    u=min(best)
    assert u+ D('0.0000000001')>=max(D(row['baseline']),D(row['candidate']))
    w.writerow([i,row['family'],n,row['sha256'],m,b,D(p)/2,row['baseline'],row['candidate'],*best,u,u-D(row['baseline']),u-D(row['candidate'])])
