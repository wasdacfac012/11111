from pathlib import Path
from collections import defaultdict
import csv,sys,math
base=Path(sys.argv[1])/'global/fresh'
data=defaultdict(float)
def contribution(i):
 with (base/f'{i}.in').open() as f:
  n,initial,budget=map(int,f.readline().split())
  task=[f.readline().split() for _ in range(n)]
  Q=sum(round(float(x[0])*1000) for x in task)
  o=[int(x[1]) for x in task];p=[int(x[2]) for x in task]
  g=[f.readline().split() for _ in range(n)]
  r=[f.readline().split() for _ in range(n)]
  q=[int(x)-1 for x in (base/f'{i}.protect').read_text().split()]
 raw=[0]*5;gain=[0]*5;risk=[0]*5;total=0
 for j,x in enumerate(q):
  y=q[j-1];h=5*j//n
  if j:
   gain[h]+=round(float(g[y][x])*1000)
   risk[h]+=round(float(r[y][x])*1000)
  raw[h]+=total*p[x];total+=o[x]
 return Q,budget,raw,gain,risk
other={(int(x['case']),int(x['route']),int(x['part'])):x for x in csv.DictReader(open('prefix.csv')) if x['model']=='2'}
for i,row in enumerate(csv.DictReader(open('protect.csv')),1):
 Q,B,C,G,R=contribution(i)
 for k,name in enumerate(['initial','joined','baseline']):
  old=float(row[name]);new=float(row['verified_best'])
  v=Q+sum(G);u=Q+float(other[i,k,-1]['gain'])
  h=(new-old)/math.log(new/old)
  a=math.log(v/u)/(v-u)
  for t in range(5):
   r=other[i,k,t]
   items=[(G[t]-float(r['gain']))*h*a,(float(r['risk'])-R[t])*h/500000,(float(r['bill'])-C[t])*h/B]
   for j,x in enumerate(items):
    for case in [0,i]:
     for part in [-1,t]:data[case,k,part,j]+=x
  assert abs(sum(data[i,k,-1,j] for j in range(3))-(new-old))<1.e-8
with open('protect_parts.csv','w') as f:
 w=csv.writer(f);w.writerow(['case','old_route','part','gain_points','risk_points','bill_points','sum_points'])
 for k in range(3):
  for i in range(6):
   for t in range(-1,5):
    a=[data[i,k,t,j] for j in range(3)]
    w.writerow([i,k,t,*[round(x,10) for x in a+[sum(a)]]])
