"""Offline integrity and arithmetic checks for archived development data."""
from pathlib import Path
from decimal import Decimal
from zipfile import ZipFile
from hashlib import sha256
import csv,os,re
root=Path(__file__).resolve().parent
os.chdir(root)
def rows(name):
 with open(name+'.csv') as f:return list(csv.DictReader(f))
a=rows('joined');b=rows('bounds');c=rows('protect')
assert len(a)==len(b)==len(c)==5
with ZipFile('fresh_inputs.zip') as inp, ZipFile('prefix.zip') as p:
 for row,u,t in zip(a,b,c):
  i=row['id']
  assert sha256(inp.read(i+'.in')).hexdigest()==row['sha256']==u['sha256']
  assert Decimal(row['candidate'])+Decimal(u['joined_gap'])==Decimal(u['best_verified_upper'])
  assert Decimal(t['verified_best'])-Decimal(row['candidate'])==Decimal(t['delta_joined'])
  assert len(p.read(i+'.prefix').splitlines())==int(u['n'])*9+1
for name in ('attribution','protect_parts'):
 for row in rows(name):
  bfield='smith_fee_points' if name=='attribution' else 'bill_points'
  assert abs(sum(Decimal(row[k]) for k in ('gain_points','risk_points',bfield))-Decimal(row['sum_points']))<Decimal('1e-7')
assert len(rows('prefix'))==324
d=rows("cascade")
assert len(d)==5
for ref,row in zip(a,d):
 assert row["sha256"]==ref["sha256"] and row["status"]=='0'
 assert Decimal(row["candidate"])-Decimal(row["baseline"])==Decimal(row["delta"])
 assert Decimal(row["candidate"])-Decimal(row["initial"])==Decimal(row["delta_initial"])
assert len(rows("coverage"))==10
for row in rows("coverage"):
 assert int(row["minimum_k"])<=int(row["minimum_k0"])
 assert int(row["minimum_jump"])<=int(row["minimum_jump0"])
checks=[]
for method in ("portable","interlock","flex","jumps","cascade"):
 checks.append([int(v) for v in re.findall(r"=(\d+)",Path("test_"+method+".txt").read_text())])
assert tuple(map(sum,zip(*checks)))==(4500,35498880,663434,3255,85170,0)
for stage in ('port','mix','flex','jump'):
 table=rows(stage)
 assert len(table)==12 and len(set(r['case'] for r in table))==12
 with ZipFile(stage+'_routes.zip') as z:
  for r in table:
   assert Decimal(r['candidate'])-Decimal(r['base'])==Decimal(r['delta'])
   i=r['case'];label=('fresh/'+i[3:] if i.startswith('new') else i[1:])+'.'+stage
   q=list(map(int,z.read(label).split()))
   assert len(q)>=1 and sorted(q)==list(range(1,len(q)+1))
for f in sorted(root.glob('*.zip')):
 with ZipFile(f) as z:assert z.testzip() is None
print('5 input hashes, 5 bounds, 19395 prefix decisions, attribution sums, 48 forced-fragment routes, all zip CRC checks passed')
