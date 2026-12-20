"""Retarget already proven development fixtures to their smallest possible budget."""
from pathlib import Path
import sys,csv,hashlib
base,out=map(lambda p:Path(p).resolve(),sys.argv[1:3])
out.mkdir(exist_ok=True)
for r in csv.DictReader(open('extra.csv')):
 assert r['cut_proofs']=='2'and r['min_bill_proven']
 name=r['case']+'.in';data=(base/name).read_bytes();assert hashlib.sha256(data).hexdigest()==r['sha256']
 line,body=data.split(b'\n',1);n,t,b=map(int,line.split())
 new=int(r['min_bill_proven']);assert new<=b
 (out/name).write_bytes(f'{n} {t} {new}\n'.encode()+body)
