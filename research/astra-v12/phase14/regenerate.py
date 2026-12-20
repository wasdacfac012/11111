"""Rebuild official experimental inputs from revealed random keys. Refuse digest mismatches."""
import csv,hashlib,sys,runpy
from pathlib import Path
P=Path(__file__).resolve().parent
sha=lambda s:hashlib.sha256(s).hexdigest()
for suite in ('benchmark','tide','fusion'):
 b=P/suite;d=b/'blind'
 key=bytes.fromhex((d/'blind_seed_revealed.txt').read_text().strip())
 assert sha(key)==(b/'blind_seed_commitment.txt').read_text().strip()
 manifest={row['case']:row for row in csv.DictReader((d/'manifest.csv').open())}
 count=0
 for instance,witness,row in runpy.run_path(str(b/'generate.py'))['make_cases'](key):
  c=row['case'];m=manifest[c]
  for sub,data,target,suffix in [('inputs',instance,'sha256','.in'),('witnesses',witness,'witness_sha256','.out')]:
   assert sha(data)==m[target],c
   f=d/sub/(c+suffix);f.parent.mkdir(exist_ok=True)
   if f.exists():assert sha(f.read_bytes())==m[target],c
   else:f.write_bytes(data)
  count+=1
 assert count==len(manifest)==(36 if suite=='fusion' else 24)
 print(suite,count,"input and witness hashes verified")
