"""Verify all 25 inputs without re-running the solver or relying on line layout."""
from pathlib import Path as P
from decimal import Decimal as D
import csv, hashlib, sys, zipfile, re
from functools import lru_cache
HERE=P(__file__).resolve().parent
@lru_cache(maxsize=120000)
def milli(x):
    if not re.fullmatch(rb'[0-9]{1,3}(?:\.[0-9]{1,3})?',x):raise ValueError(x)
    return int(D(x.decode())*1000)
def run(archive,directory):
    params=list(csv.DictReader((HERE/'fit.csv').open(encoding='utf8')))
    raw=zipfile.ZipFile(archive)
    hashes={x.split()[1]:x.split()[0] for x in (directory/'S03.sha256').read_text().splitlines()}
    assert len(hashes)==len(params)==25
    total=clamps=0
    for i,row in enumerate(params,1):
        key=f'S03-{i:02d}.in'
        before=raw.read(f'inputs/S02-{i:02d}.in').split()
        payload=(directory/'inputs'/key).read_bytes()
        assert hashlib.sha256(payload).hexdigest()==hashes[key]
        after=payload.split()
        n=int(row['n'])
        assert n==int(before[0]) and 1<=n<=500
        s=3+4*n;r=s+n*n;m=r+n*n
        assert len(before)==len(after)==m+1+2*int(before[m])+2*n
        assert before[:s]==after[:s] and before[m:]==after[m:]
        delta=int(row['risk_shift']);ppm=int(row['gain_ppm'])
        assert (i==20 and delta==0 and ppm==930679) or (i!=20 and ppm==1000000)
        clip=0
        for j in range(n*n):
            g=milli(after[s+j]);v=milli(after[r+j])
            assert 0<=g<=100000 and 0<=v<=1000
            expected_q,frac=divmod(milli(before[s+j])*ppm,10**6)
            assert g==expected_q+(frac>=500000)
            if j%(n+1)==0:assert v==g==0
            else:
                tmp=milli(before[r+j])+delta
                assert v==max(0,min(tmp,1000))
                clip+=int(tmp<0 or tmp>1000)
        assert clip==int(row['clipped'])
        total+=n*(n-1);clamps+=clip
    print(f'25/25 verified | {total} directed pairs | {clamps} risk values clipped | constraints unchanged')
if __name__=='__main__':
    run(P(sys.argv[1]) if len(sys.argv)>1 else HERE.parents[1]/'handoff/Astra_L10Fast_full.zip',P(sys.argv[2]) if len(sys.argv)>2 else P.cwd())
