import sys,csv,json
from pathlib import Path
P=Path(__file__).resolve().parents[2];sys.path.insert(0,str(P/'phase12'))
from benchmark import read_problem
D=P/'phase14/fast/rolling_release_dev';R=[]
for r in csv.DictReader((D/'results.csv').open()):
 d=json.loads((D/(r['case']+'.err')).read_text())
 if d['passes']!=1:continue
 p=read_problem(str(P/'phase12/dev/inputs'/ (r['case']+'.in')))
 a=[int(x)-1 for x in (P/'phase13/v47_vs_mixed_dev/r1'/(r['case']+'.baseline.out')).read_text().split()]
 H=d['H'];mu=d['mu'];T=10**9;M=10**6
 o=0;v=0
 for t,j in enumerate(a):
  if t:v+=(T*p.gain[a[t-1]][j]+H-1)//H-(T//500000)*p.risk[a[t-1]][j]
  v-=T//M*mu*o*p.pin[j]//p.budget;o+=p.out[j]
 R.append(dict(case=r['case'],scalar_opt=d['scalar'],warm_scalar=v,delta=d['scalar']-v,normalized=(d['scalar']-v)/T))
with (D/'scalar_gap.csv').open('w')as f:
 w=csv.DictWriter(f,list(R[0]));w.writeheader();w.writerows(R)
print('single-pass',len(R),'scalar tie',sum(x['delta']==0 for x in R),'scalar strict improvement',sum(x['delta']>0 for x in R),'max normalized gain',max(x['normalized']for x in R))
print('positive',[(x['case'],x['normalized'])for x in R if x['delta']>0])
