"""Separate a nonlinear optimum from every nonnegative Lagrange multiplier and tangent, by two *legal* routes."""
from pathlib import Path
from fractions import Fraction as F
import sys,json,itertools,decimal
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parents[1]/'phase13'))
from benchmark import score_order,parse_output,read_problem
result={}
for c,b in [('C14-08','benchmark'),('CT-03','tide'),('CT-08','tide')]:
 p=read_problem(str(P.parent/b/'blind/inputs'/(c+'.in')))
 proof=P.parent/('benchmark/post_exact_independent.json' if b=='benchmark' else 'price_extra/'+c+'.independent.json')
 ref=json.loads(proof.read_text())
 assert ref['global_optimal']
 Q=sum(p.quality);B=p.budget;S=500000
 def score(path):
  a=score_order(p,path,True)
  return (Q+a['gain_milli'],a['risk_milli'],a['cost']),a['score']
 w,v=score(parse_output(P/(c+'.out')))
 assert w==(ref['X'],ref['risk'],ref['bill'])
 z={};hit=[];cand=[]
 for i,s in enumerate((P/(c+'.log')).read_text().splitlines()):
  if s.startswith('{'):continue
  u,h,x,r,k,*path=s.split();k=int(k);a=(int(x),int(r),k)
  a2,sc=score([int(j)-1 for j in path]);assert a2==a and k<=B and sc<=v
  if u=='candidate':
   cand.append(sc)
   if w==a:hit.append(int(h))
  if a!=w:z[a]={'line':i+1,'raw':a,'score':str(sc),'path':list(map(int,path))}
 cert=[]
 for a,d in itertools.permutations(z,2):
  if not a[0]<w[0]<d[0]:continue
  m=d[0]-w[0];n=w[0]-a[0];tot=m+n
  savedC=tot*w[2]-m*a[2]-n*d[2]
  savedR=tot*w[1]-m*a[1]-n*d[1]
  savings=S*savedC+B*savedR
  if savedC>=0 and savings>0:
   cert.append(dict(left=z[a],right=z[d],counts=[m,n],C_advantage=savedC,R_advantage=savedR,J_advantage=savings,log_margin=str(F(savings,tot*B*S)),min_actual=min(z[a]['score'],z[d]['score'])))
 result[c]=dict(n=p.n,B=B,opt=w,score=str(v),best_observed_support=str(max(cand)),support_loss=str(v-max(cand)),prices_hitting=hit,unique_rivals=len(z),cert_count=len(cert))
 if cert:
  assert not hit
  result[c]['certificate']=max(cert,key=lambda x:F(x['log_margin']))
  print(c,'strict certificate',len(cert),{k:(a['raw']if isinstance(a,dict)else a)for k,a in result[c]['certificate'].items()})
 print(c,'observed delta',v-max(cand),'hits',hit)
(P/'evidence.json').write_text(json.dumps(result,indent=2)+'\n')
