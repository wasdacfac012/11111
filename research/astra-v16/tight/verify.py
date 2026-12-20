"""Replay four offline certificates. First pass supplies an adaptive/ folder
from phase15/reconstruct at project commit 2421733d48a638fee95cf0036fca4c5ce5e0b5b5.
The archive is unpacked into a temporary directory and the checks use integers.
Usage: python3 verify.py INPUT_DIR ADAPTIVE_DIR ./check
"""
import base64, csv, hashlib, io, json, lzma, subprocess as sp, sys, tempfile
from decimal import Decimal as D
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent
CASES=('05','12','18','22')
def digest(blob):return hashlib.sha256(blob).hexdigest()
def unpack(folder, dest):
    index=json.loads((folder/'proofs.json').read_text())
    assert 0<index['parts']<30
    compressed=base64.b64decode(b''.join((folder/f'part-{i:02d}.b64').read_bytes().strip() for i in range(index['parts'])), validate=True)
    buf=io.BytesIO(lzma.decompress(compressed,memlimit=67108864))
    for d in CASES:
        name='S03-'+d+'.nums'
        size,sig=index['files'][name]
        block=buf.read(size)
        assert len(block)==size and digest(block)==sig
        (dest/name).write_bytes(block)
    assert not buf.read()
def upper(n,Q,k,H,raw,drop):
    t=F(Q-H,H)+F(k*raw-drop,k*10**10)
    assert -2<=t<=0
    s=q=F(1)
    for i in range(1,41):q*=t/i;s+=q
    value=100*H*s/(Q+100000*(n-1))
    return D(-((-value.numerator*10**12)//value.denominator))/D(10**12)
def table(get):
    assert __debug__
    src=list(csv.DictReader((HERE/'reference.csv').open()))
    total=D(0)
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('case,n,k,low_windows,old_upper,new_upper,reduction,v15_mean,gap,integer_drop,price_sha256'.split(','))
    for d,row in zip(CASES,src,strict=True):
        assert row['case']=='S03-'+d
        data=get(d,row).split()
        n,Q,k,cap,H,mu,raw,drop,leaves,trials=map(int,data[:10])
        u=upper(n,Q,k,H,raw,drop)
        assert u<=D(data[10])+D('0.000000000001')
        old=D(row['upper']);candidate=D(row['candidate'])
        assert candidate<=u
        total+=old-u
        w.writerow([row['case'],n,k,leaves,old,u,old-u,candidate,u-candidate,drop,digest((HERE/'results'/f'{d}.cert').read_bytes())])
    print('Total reduction',total,'S03 merged upper',D('917.573004255154')-total,file=sys.stderr)
def main():
    inputs,archive,exe=map(Path,sys.argv[1:])
    with tempfile.TemporaryDirectory()as temp:
        dest=Path(temp)
        unpack(archive,dest)
        def replay(d,row):
            cert=HERE/'results'/f'{d}.cert'
            sample=(inputs/f'S03-{d}.in').read_bytes()
            assert digest(sample)==row['input_sha']
            line=sp.check_output([exe.resolve(),dest/f'S03-{d}.nums',cert],input=sample,text=False).decode('ascii')
            prior=(HERE/'results'/f'{d}.verified').read_text()
            assert line.split()[:-1]==prior.split()[:-1]
            return line
        table(replay)
if __name__=='__main__': main()
