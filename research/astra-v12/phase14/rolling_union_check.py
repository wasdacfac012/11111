#!/usr/bin/env python3
"""Independent exact enumeration of sampled route-union DAG, not chain-DP implementation."""
import sys,random,subprocess,json,csv,itertools,dataclasses
from decimal import Decimal,getcontext
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from rolling_check import ROOT,make,examine,encode
getcontext().prec=60
DIR=ROOT/'phase14/rolling_union_small';DIR.mkdir(exist_ok=True)
BIN=ROOT/'phase14/bin/rolling_union_cuts'
def main():
 rows=[];n_complete=0;total_union=0;total_all=0;cut=0;aff=0;im=0;sumgain=Decimal(0)
 for seed in range(192):
  p=make(1000+seed);v=examine(p)
  # Tight budgets selected independently from all geometric route bills.
  if seed%2==0:
   lo=min(a[3]for a in v);hi=max(a[3]for a in v)
   b=lo+(hi-lo)*[0,1,5,20,100][seed%5]//100
   p=dataclasses.replace(p,budget=b);v=examine(p)
  path=DIR/f'U{seed:03}.in';path.write_bytes(encode(p));sp=DIR/f'U{seed:03}.paths'
  z=subprocess.run([str(BIN),'.7','-','48000000','audit',str(sp)],input=path.read_bytes(),capture_output=True,timeout=2)
  assert z.returncode==0,(seed,z.returncode,z.stderr.decode())
  d=json.loads(z.stderr)
  bestpath=tuple(int(i)-1 for i in z.stdout.split());actual={a[0]:a[5]for a in v if a[3]<=p.budget}
  assert bestpath in actual;opt=max(actual.values())
  assert Decimal(str(d['score_upper']))+Decimal('1e-12')>=opt
  assert abs(Decimal(str(d['score']))-actual[bestpath])<Decimal('1e-12')
  paths=[tuple(int(i)-1 for i in l.split())for l in sp.read_text().splitlines()]
  geom={a[0]for a in v};assert all(x in geom for x in paths)
  # Independent DAG indexed by visited TASK sets, not chain progress.
  E=set()
  for x in paths:
   mask=0
   for j in x:
    E.add((mask,j));mask|=1<<j
  def included(p):
   mask=0
   for j in p:
    if (mask,j)not in E:return False
    mask|=1<<j
   return True
  vu=[a for a in v if included(a[0])];fu=[a for a in vu if a[3]<=p.budget]
  uopt=max((a[5]for a in fu),default=Decimal(-1))
  if d['union_complete']:
   n_complete+=1;total_union+=len(vu)
   assert actual[bestpath]+Decimal('1e-12')>=uopt,(seed,actual[bestpath],uopt,d)
  total_all+=len(v);cut+=d['scalar_union_cuts'];aff+=d['affine_union_cuts']
  gain=max(Decimal(0),Decimal(str(d['score']))-Decimal(str(d['pre_union'])))
  if gain>Decimal('1e-12'):im+=1;sumgain+=gain
  rows.append({'case':path.stem,'n':p.n,'chains':d['chains'],'all_geo':len(v),'all_budget':len(actual),'sampled':len(paths),'union_geo':len(vu),'union_budget':len(fu),'restricted_opt':str(uopt),'global_opt':str(opt),'actual':str(actual[bestpath]),'upper':d['score_upper'],'union_complete':d['union_complete'],'scalar_cuts':d['scalar_union_cuts'],'affine_cuts':d['affine_union_cuts'],'gain':str(gain)})
  if (seed+1)%24==0:print(seed+1,n_complete,total_union,total_all,cut,aff,im,flush=True)
 with (DIR/'results.csv').open('w') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
 print('PASS',len(rows),'complete sampled graphs',n_complete,'enumerated sampled geometric paths',total_union,'all geometric paths',total_all,'strict tangent prunes',cut,'strict affine prunes',aff,'improved',im,'total gains',sumgain)
if __name__=='__main__':main()
