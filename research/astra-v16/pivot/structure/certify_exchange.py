import zipfile,csv,subprocess,sys,tempfile
from pathlib import Path
from decimal import Decimal
exe=Path(sys.argv[1]).resolve()
def arcs(data):
 v=[0,*map(int,data.split()),0]
 return set(zip(v,v[1:]))
with zipfile.ZipFile('parents.zip') as archive,tempfile.TemporaryDirectory() as d:
 for row in csv.DictReader(open('exchanges.csv')):
    code=row['case']
    path=next(p for p in archive.namelist() if p.startswith(code+'.') and p.endswith('.in'))
    inp=Path(d)/'x.in';inp.write_bytes(archive.read(path))
    pool=set().union(*(arcs(p) for p in archive.read(path[:-2]+'pool').splitlines() if p.strip()))
    for ext,field,count in [('.route','result','result_novel'),('.route.novel','best3plus','novelty'),('.route.wide','best7plus','novelty7')]:
       q=Path(code+ext)
       if not q.read_bytes().strip():assert row[field].startswith('-1.');continue
       result=subprocess.check_output([exe,inp,q],text=True)
       value=Decimal(result.split('points: ')[-1])
       assert abs(value-Decimal(row[field]))<=Decimal('6e-11')
       missing=len(arcs(q.read_bytes())-pool)
       assert missing==int(row[count])
       print(q,value,missing,len(arcs(q.read_bytes())-arcs(archive.read(path[:-2]+'pool').splitlines()[0])))
