from pathlib import Path
from decimal import Decimal as D, getcontext, ROUND_CEILING
import sys,subprocess,csv,hashlib
app,I,G=map(lambda x:Path(x).resolve(),sys.argv[1:4])
cases=[I/f'V{i:03}.in' for i in [*range(1,26),58,59]]+sorted(G.glob('*.in'))
w=csv.writer(sys.stdout);w.writerow('case hash H Q n lower scale upper'.split())
ctx=getcontext();ctx.prec=65;ctx.rounding=ROUND_CEILING
for path in cases:
    data=path.read_bytes()
    args=subprocess.check_output([app],input=data).split()
    H,Q,n,T,S=map(int,args)
    z=D((Q-H)*2*S-T*H)/(2*S*H)
    E=z.exp().next_plus()
    U=min(D(100),100*H*E/(Q+100000*(n-1)))
    w.writerow([path.stem,hashlib.sha256(data).hexdigest(),H,Q,n,T,S,U.quantize(D('1e-12'))])
