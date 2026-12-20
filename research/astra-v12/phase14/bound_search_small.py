#!/usr/bin/env python3
"""Check actual capped search mode separately from exhaustive model audit."""
import csv,json,pathlib,subprocess,tempfile
from decimal import Decimal as D
R=pathlib.Path(__file__).resolve().parents[1]
EXE=R/'phase14/bin/bound_pdb_v2';score=R/'phase12/bin/scorer'
rows=[]
for ref in csv.DictReader((R/'phase12/small_exact/results.csv').open()):
 p=R/'phase12/small_exact/inputs'/f"{ref['case']}.in"
 with tempfile.TemporaryDirectory() as td:
  f=pathlib.Path(td)/'ans'
  x=subprocess.run([str(EXE),'3.65','-','2','search','1000','1','1'],input=p.read_bytes(),capture_output=True,timeout=4.3)
  f.write_bytes(x.stdout)
  z=subprocess.run([str(score),str(p),str(f)],capture_output=True)
  d=dict(s.split(': ',1) for s in z.stdout.decode().splitlines() if ': ' in s)
  valid=x.returncode==0 and d.get('valid')=='yes'
  value=D(d['points']) if valid else D(0)
  diag=json.loads(x.stderr.decode().strip().splitlines()[-1])
  opt=D(ref['opt_score']);equal=valid and abs(value-opt)<D('1e-9')
  rows.append(dict(case=ref['case'],n=ref['n'],score=str(value),exact=str(opt),gap=str(opt-value),valid=valid,equal=equal,actual_search_completed=diag['completed'],merge_reject=diag['merge_reject'],merge_dominated=diag['merge_dominated']))
with (R/'phase14/bound_search_small.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('calls',len(rows),'valid',sum(x['valid'] for x in rows),'same_1e-9',sum(x['equal'] for x in rows),'max_gap',max(D(x['gap']) for x in rows))
