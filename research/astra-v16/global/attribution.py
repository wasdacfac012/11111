import csv,math
from pathlib import Path
rows={(int(r['case']),int(r['route']),int(r['part'])):r for r in csv.DictReader(open('prefix.csv')) if r['model']=='2'}
bound={int(r['case']):r for r in csv.DictReader(open('bounds.csv'))}
cold={int(r['id']):r for r in csv.DictReader(open('joined.csv'))}
norm={int(r['case']):r for r in csv.DictReader(open('bound_rationals.csv'))}
from collections import defaultdict
a=defaultdict(lambda:[0.]*6)
for i in range(1,6):
 B=float(bound[i]['budget']);Q=int(norm[i]['normalizer'])-100000*(int(norm[i]['n'])-1)
 for j in (0,1):
  old=float(cold[i]['initial' if j==0 else 'candidate']);new=float(cold[i]['baseline'])
  u=Q+float(rows[i,j,-1]['gain']);v=Q+float(rows[i,2,-1]['gain'])
  k=math.log(v/u)/(v-u) if v!=u else 1/u
  h=(new-old)/math.log(new/old) if old!=new else old
  for t in range(5):
   l,r=rows[i,j,t],rows[i,2,t]
   G=(float(r['gain'])-float(l['gain']))*k*h
   R=(float(l['risk'])-float(r['risk']))*h/500000
   C=(float(l['excess'])-float(r['excess']))*h/B
   F=(float(l['bill'])-float(r['bill']))*h/B
   L=(float(l['loss_sum'])-float(r['loss_sum']))
   for c in (0,i):
    for part in (-1,t):
      for b,x in enumerate((G,R,C,F,G+R+C,L)):a[c,j,part][b]+=x
  assert abs(a[i,j,-1][4]-(new-old))<1e-8
with open('attribution.csv','w') as f:
 w=csv.writer(f);w.writerow(['case','route','part','gain_points','risk_points','smith_fee_points','raw_fee_points','sum_points','ap_delta'])
 for key,v in sorted(a.items()):w.writerow([*key,*[round(x,9) for x in v]])
