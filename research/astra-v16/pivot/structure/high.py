from pathlib import Path
import sys,zipfile,tempfile,subprocess,hashlib
exe=Path(sys.argv[1]).resolve()
root=Path(__file__).resolve().parents[2]
if len(sys.argv)>2:
    src=Path(sys.argv[2]).resolve()
    with zipfile.ZipFile(root/'dual/orbit/orbit.zip') as frozen,zipfile.ZipFile('parents.zip','w',zipfile.ZIP_DEFLATED) as z:
        for label,k in [('chain','001'),('flat','002'),('open','005')]:
            raw=(src/'I/inputs'/f'V{k}.in').read_bytes()
            p=(src/'warm'/f'{k}.out').read_bytes().strip()+b'\n'+frozen.read(f'orbit{k}.parents')
            z.writestr(f'V{k}.{label}.in',raw);z.writestr(f'V{k}.{label}.pool',p)
        for label,i in [('band',4),('scarce',5)]:
            raw=(src/'Astra_research/reproduce/V-470256139'/f'{i:02}.in').read_bytes()
            p=b'\n'.join((root/'validation/BlindC/runs'/f'{i-1:03}-{r}-{v}.out').read_bytes().strip() for v in ('baseline','candidate') for r in (1,2))
            z.writestr(f'C{i:02}.{label}.in',raw);z.writestr(f'C{i:02}.{label}.pool',p)
with zipfile.ZipFile('parents.zip') as z,tempfile.TemporaryDirectory() as folder:
 print('case,family,sha256,set,n,parents,arcs,actual,target,upper_cents,joint,partition,cycle,necessary',flush=True)
 for path in z.namelist():
    if not path.endswith('.in'):continue
    key,family,_=path.split('.')
    f=Path(folder)/'pool'
    raw=z.read(path);f.write_bytes(z.read(path[:-2]+'pool'))
    out=subprocess.check_output([exe,f],input=raw).decode().splitlines()
    assert len(out)==2
    for line in out:print(f'{key},{family},{hashlib.sha256(raw).hexdigest()},{line}',flush=True)
