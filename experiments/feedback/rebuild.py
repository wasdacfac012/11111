"""按冻结参数重建逐点预算模拟组。要在本目录先编译原版评分器。"""
from pathlib import Path
import csv, hashlib, tempfile
from generate import build
from zipfile import ZipFile
import os
os.chdir(Path(__file__).resolve().parent)
assert hashlib.sha256(Path('local_scorer.cpp').read_bytes()).hexdigest()=='b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e'
budgets={int(r['case']):int(r['new'])for r in csv.DictReader(open('budgets.csv'))}
expected=Path('fixed.sha256').read_text().splitlines()
root=Path('validation')
root.mkdir(exist_ok=True)
with tempfile.TemporaryDirectory(dir='.') as t:
    files=[]
    for p in csv.DictReader(open('profiles.csv')):
        i=int(p['point'])
        path=Path(t)/f'{i:02}.in'
        build(p,916127,path)
        head,rest=path.read_bytes().split(b'\n',1)
        raw=head.rsplit(b' ',1)[0]+b' '+str(budgets[i]).encode()+b'\n'+rest
        target=root/path.name
        assert f'{hashlib.sha256(raw).hexdigest()}  {target.as_posix()}'==expected[i-1]
        if target.exists():
            assert target.read_bytes()==raw
        if not target.exists():target.write_bytes(raw)
        files.append(target)
    assert len(set(files))==len(expected)==len(budgets)==25
if not Path('inputs.zip').exists():
    with ZipFile('inputs.zip','w',compression=8,compresslevel=4)as z:
        for f in files:z.write(f)
with ZipFile('inputs.zip')as z:
    for f in files:assert z.read(f.as_posix())==f.read_bytes()
print('25 份输入逐字节重建成功')
