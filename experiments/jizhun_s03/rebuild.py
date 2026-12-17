"""Build S03 from S02 in the original GitHub archive, with no changes to the scoring code."""
from pathlib import Path
import sys, csv, io, hashlib, zipfile
from decimal import Decimal
HERE=Path(__file__).resolve().parent
def sha(b):return hashlib.sha256(b).hexdigest()
def milli(x):
    a,_,b=x.partition(b'.')
    return 1000*int(a)+int((b+b'000')[:3])
def fmt(x):
    return (str(x//1000)+'.'+str(x%1000).zfill(3)).encode()
def make(data,params):
    a=data.split()
    n=int(a[0])
    assert int(params['n'])==n
    off=int(params['risk_shift'])
    ppm=int(params['gain_ppm'])
    def line(i,j):
        return b' '.join(a[i:j])+b'\n'
    b=bytearray(line(0,3))
    k=3
    for _ in range(n):
        b.extend(line(k,k+4))
        k+=4
    for i in range(n):
        if ppm!=1000000:
            a[k:k+n]=[fmt((milli(x)*ppm+500000)//1000000) for x in a[k:k+n]]
        b.extend(line(k,k+n))
        k+=n
    lut=[fmt(min(1000,max(0,i+off))) for i in range(1001)]
    cache={}
    count=0
    for i in range(n):
        if off:
            for j in range(n):
                if i==j:continue
                t=a[k+j]
                if t not in cache:
                    v=milli(t)
                    cache[t]=(lut[v],int(v+off<0 or v+off>1000))
                a[k+j],change=cache[t]
                count+=change
        b.extend(line(k,k+n))
        k+=n
    assert count==int(params['clipped'])
    m=int(a[k]); b.extend(line(k,k+1));k+=1
    for _ in range(m+n):
        b.extend(line(k,k+2))
        k+=2
    assert k==len(a)
    return bytes(b)
def put(dest,data):
    if dest.exists() and dest.read_bytes()!=data:
        raise ValueError('Refusing to overwrite '+str(dest))
    dest.write_bytes(data)
def rebuild(archive,dest):
    shots=list(csv.DictReader((HERE/'screenshot.csv').open()))
    pars=list(csv.DictReader((HERE/'fit.csv').open()))
    assert len(shots)==len(pars)==25
    assert sum(Decimal(c['points']) for c in shots)==Decimal('905.6643687809')
    z=zipfile.ZipFile(archive)
    original=z.read('inputs.sha256')
    assert sha(original)=='a34b7e1a9e3cc7e9a5ce8374dc0c36debc728be3328d4ab56fbc90093f747599'
    scorer=z.read('local_scorer.cpp')
    assert sha(scorer)=='b667d71cbbe894311f16f688139922a632a0dd3aace1f9dc83758a8df46cd22e'
    hashes={name:h for h,name in map(str.split,original.decode().splitlines())}
    folder=dest/'inputs'
    folder.mkdir(parents=True,exist_ok=True)
    put(dest/'local_scorer.cpp',scorer)
    lines=[]
    for i,(row,shot) in enumerate(zip(pars,shots),1):
        assert int(row['case'])==int(shot['case'])==i and row['screenshot']==shot['points']
        key=f'S02-{i:02d}.in'; name=f'S03-{i:02d}.in'
        raw=z.read('inputs/'+key)
        assert sha(raw)==hashes[key]
        out=make(raw,row)
        put(folder/name,out)
        lines.append(f'{sha(out)}  {name}\n')
    manifest=''.join(lines).encode()
    if (HERE/'S03.sha256').exists():
        assert manifest==(HERE/'S03.sha256').read_bytes()
    put(dest/'S03.sha256',manifest)
    print('S03',len(lines),sha(manifest))
if __name__=='__main__':
    rebuild(Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parents[1]/'handoff/Astra_L10Fast_full.zip',
            Path(sys.argv[2]) if len(sys.argv)>2 else Path.cwd())
