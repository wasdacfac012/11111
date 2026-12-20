#!/usr/bin/env python3
import sys,subprocess,json,random,csv
from decimal import Decimal
from pathlib import Path
P=Path(__file__).resolve().parents[1];sys.path.insert(0,str(P))
from rolling_check import make,examine,encode
D=P/'fast'/'rolling_release_small';D.mkdir(exist_ok=True)
BIN=P/'bin'/'rolling_release'
rows=[];tot=0;valid=0;im=0
for k in range(72):
 p=make(3000+k);v=examine(p);good=[a for a in v if a[3]<=p.budget]
 warm=random.Random(k).choice(good)[0]
 inp=D/f'P{k:03}.in';wt=D/f'P{k:03}.warm';ad=D/f'P{k:03}.interval';inp.write_bytes(encode(p));wt.write_text(' '.join(str(i+1)for i in warm)+'\n')
 for mu in (0,1000000,4000000):
  z=subprocess.run([str(BIN),'.8',str(wt),str(3+k%6),str(ad),str(mu)],input=inp.read_bytes(),capture_output=True,timeout=2)
  assert z.returncode==0,(k,z.stderr.decode())
  d=json.loads(z.stderr);raw=ad.read_text().splitlines();H,m,T=map(int,raw[0].split());w=[tuple(map(int,s.split()))for s in raw[1:]]
  assert d['complete_scalar']==1 and not d['cap']
  restricted=[a for a in v if all(w[j][0]<=t<=w[j][1]for t,j in enumerate(a[0]))]
  assert warm in [a[0]for a in restricted]
  def obj(a):return sum((T*g+H-1)//H for g in a[2])-T//500000*a[4]-sum(T//1000000*m*c//p.budget for c in a[1])
  true=max(map(obj,restricted));assert d['scalar']==true,(k,d,true,w)
  result=tuple(int(i)-1 for i in z.stdout.split());ev={a[0]:a[5]for a in good}
  assert result in ev and ev[result]>=ev[warm]
  tot+=len(restricted);valid+=sum(a[3]<=p.budget for a in restricted);im+=ev[result]>ev[warm]
  rows.append(dict(case=k,n=p.n,mu=m,scalar_opt=true,paths=len(restricted),before=str(ev[warm]),after=str(ev[result]),max_displacement=d['max_displacement'],width=d['width']))
 print(k+1, len(rows),tot,valid,im,flush=True) if (k+1)%12==0 else None
with (D/'results.csv').open('w')as f:
 wr=csv.DictWriter(f,list(rows[0]));wr.writeheader();wr.writerows(rows)
print('PASS',len(rows),'restricted geom',tot,'budget valid',valid,'improved',im)
