"""Usage: python3 replay.py /path/to/reduced_connectivity /path/to/S03/inputs /path/to/gsd"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D
from hashlib import sha256
from subprocess import check_output
import csv,sys,json

def upper(n,H,Q,const,top,delta):
    # 1/exp(y) <= 1/(sum_{i=0}^{36} y^i/i!) for y>=0.
    T=10**10
    y=F(H-Q,H)-F(const+top-delta,T)
    if y<0:
        raise ValueError('outside scope of the negative exponent replay')
    s=t=F(1)
    for i in range(1,37):
        t=t*y/i
        s+=t
    exact=F(100*H,Q+100000*(n-1))/s
    return D(-(-exact*T//1))/T

base,inputs,exe=map(lambda x:Path(x).resolve(),sys.argv[1:])
known=json.loads((base/'matrices/inputs.json').read_text())
fields='case mode pair path delta successful cuts multi max_demand cpu_ms previous_scc gap_before old_ub upper_after reduction'.split()
out=csv.DictWriter(sys.stdout,fieldnames=fields,lineterminator='\n')
out.writeheader()
with (base/'joint_root_audit.csv').open() as f:
    for info in csv.DictReader(f):
        k=info['case']
        ins=inputs/(k+'.in')
        rc=base/'matrices'/(k+'.rc')
        if sha256(ins.read_bytes()).hexdigest()!=known[k]['instances_sha256'] or sha256(rc.read_bytes()).hexdigest()!=info['sha256_rc']:
            raise ValueError('hash mismatch')
        cert=rc.with_suffix('.cert').read_text().split()
        vals=tuple(map(int,cert[:11]))
        args=(*vals[:3],vals[7],vals[10])
        old=upper(*args,0)
        if old!=D(cert[18]) or vals[10]-vals[8]!=int(info['original_gap']):
            raise ValueError('root certificate fields differ')
        for result in check_output([exe,ins,rc],text=True).splitlines():
            row=dict(zip(fields,[k,*result.rsplit(',',9)[1:]]))
            new=upper(*args,int(row['delta']))
            row.update(previous_scc=info['scc_bound'],gap_before=info['original_gap'],old_ub=old,upper_after=new,reduction=old-new)
            out.writerow(row)
