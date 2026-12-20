"""Predeclared mixed and slack stress panels. Only generated inputs; no parent routes."""
from pathlib import Path
from sys import argv,path
import os,hashlib,shutil
root=Path(argv[1]).resolve()
os.chdir(root)
path.insert(0,str(Path(__file__).resolve().parents[1]/'validation'))
import stress
stress.SEED=993614257
out=Path('bench')
out.mkdir()
for name in ('ordinary','structure','budget'):(out/name).mkdir()
for src in Path('test').glob('*.in'):
    kind='structure' if src.stem in stress.MODES else 'ordinary'
    shutil.copyfile(src,out/kind/src.name)
pairs=[(140,180),(180,520),(220,80),(250,1000),(280,350),
       (315,150),(345,600),(385,300),(430,50),(470,200)]
for k,(n,ppm) in enumerate(pairs,1):
    dest=out/'budget'/f'b{k:02}_n{n}_s{ppm}.in'
    stress.build(k,n,'near_budget',dest)
    first,rest=dest.read_bytes().split(b'\n',1)
    count,a,cap=map(int,first.split())
    c=(cap*4000+4000)//4001
    assert c+c//4000==cap and c>4000
    # Generator originally validated the same witness at c + floor(c/4000).
    # A smaller extra budget remains feasible, since the witness costs c.
    new=c+(c*ppm)//1000000
    assert c<=new<=10**15
    dest.write_bytes(f'{count} {a} {new}\n'.encode()+rest)
items=sorted(out.glob('*/*.in'))
assert len(items)==20
(out/'inputs.sha256').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p.relative_to(out))+'\n' for p in items))
