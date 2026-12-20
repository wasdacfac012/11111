import csv,json,hashlib
from pathlib import Path
from decimal import Decimal as D,getcontext
getcontext().prec=80
P=Path(__file__).resolve().parent
def rows(f):return list(csv.DictReader(f.open()))
prev=rows(P/'reconstruct/s03_915_cases.csv')
hist={r['case']:r for r in rows(P/'bench/S01/formal/comparison.csv')}
lift={r['case']:r for r in rows(P/'reconstruct/adaptive/verified.csv')}
a=[]
for r in sorted(prev,key=lambda r:r['case']):
 c=r['case'];w=hist[c];y=lift.get(c)
 assert w['sha256']==r['input_sha256']==hashlib.sha256((P/'s03'/(c+'.in')).read_bytes()).hexdigest()
 h=D(r['upper']);v=D(w['candidate_decimal_mean'])
 if y:
  assert y['nums_sha']==hashlib.sha256((P/'reconstruct/adaptive'/(c+'.nums')).read_bytes()).hexdigest() and y['input_sha']==w['sha256']
  assert D(y['prev'])==h
 j=min(h,D(y['upper']))if y else h
 assert v<=j
 a.append(dict(case=c,kind=r['branch'],candidate=w['candidate_mean'],delta=w['delta'],prior=h,adaptive=y['upper']if y else '',upper=j,cut=h-j,remaining=j-v,input_sha=w['sha256']))
assert len(a)==25 and sum(r['prior']for r in a)==D('917.639359835372')
with (P/'adaptive_bounds.csv').open('w')as f:
 writer=csv.DictWriter(f,fieldnames=list(a[0]));writer.writeheader();writer.writerows(a)
print(json.dumps({k:str(sum(D(j[k])for j in a))for k in ['candidate','delta','prior','upper','cut','remaining']},indent=2))
