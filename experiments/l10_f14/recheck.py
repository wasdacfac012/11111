"""在 prepare.sh 准备的 work 目录中，使用原版 scorer 复判存档。"""
from pathlib import Path
from decimal import Decimal
from zipfile import ZipFile
import csv, subprocess, hashlib, tempfile
root=Path(__file__).resolve().parent
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
assert sha(Path('local_scorer.cpp'))=='b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e'
inputs=Path('inputs.sha256').read_text().splitlines()
assert len(inputs)==50
for line in inputs:
 h,f=line.split()
 assert sha(Path('inputs',f))==h
totals={}
with ZipFile(root/'outputs.zip')as z, tempfile.TemporaryDirectory(dir='.')as tmp:
 out=Path(tmp)/'path.out'
 for prefix,f in [('', 'runs.csv'),('repeat/','repeat.csv')]:
  for row in csv.DictReader((root/f).open()):
   v,c,s=row['version'],row['case'],row['seed']
   out.write_bytes(z.read(f'{prefix}{v}/{c}_{s}.out'))
   report=subprocess.check_output(['./scorer',f'inputs/{c}.in',out],text=True)
   data=dict(line.split(': ',1) for line in report.strip().splitlines())
   assert data['valid']=='yes' and Decimal(data['points'])==Decimal(row['points'])
   assert data['cost'].split()[0]==row['cost']
   bucket=totals.setdefault((prefix+v,c[:3],s),{})
   assert c not in bucket
   bucket[c]=Decimal(data['points'])
for r in csv.DictReader((root/'scores.csv').open()):
 v,g=r['version'],r['group']
 assert sha(root/f'AstraL10{v}.cpp')==r['sha256']
 for s in ['20261208','4018813','7388503']:
  d=totals[v,g,s]
  assert len(d)==25 and sum(d.values())==Decimal(r[s])
  print(v,g,s,sum(d.values()))

for version in ['F13','F14']:
 for seed in ['20261208','4018813','7388503']:
  d=totals['repeat/'+version,'S02',seed]
  assert len(d)==25
  print('repeat',version,'S02',seed,sum(d.values()))
