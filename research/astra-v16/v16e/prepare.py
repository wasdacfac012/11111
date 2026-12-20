"""Combine previously revealed cases without accessing any other transfer group."""
from pathlib import Path
from hashlib import sha256
import sys,shutil
work=Path(sys.argv[1]);panel=Path(sys.argv[2]);u1=Path(sys.argv[3]);d=Path(__file__).resolve().parent
manifest=d/'inputs.sha256'
work.mkdir(parents=True,exist_ok=False)
expected={'U1/V010.in','U1/V022.in'}
for line in manifest.read_text().strip().splitlines():
    h,p=line.split()
    assert p.startswith(('grid/','regular/'))or p in expected
    original=(u1/Path(p).name)if p in expected else panel/p
    assert sha256(original.read_bytes()).hexdigest()==h
    target=work/p
    target.parent.mkdir(exist_ok=True)
    shutil.copyfile(original,target)
shutil.copyfile(manifest,work/manifest.name)
