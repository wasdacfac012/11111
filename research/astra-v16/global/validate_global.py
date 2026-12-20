"""Offline integrity and arithmetic checks for archived development data."""
from pathlib import Path
from decimal import Decimal
from zipfile import ZipFile
from hashlib import sha256
import csv,os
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
for f in sorted(root.glob('*.zip')):
 with ZipFile(f) as z:assert z.testzip() is None
print('5 input hashes, 5 bounds, 19395 prefix decisions, attribution sums, all zip CRC checks passed')
