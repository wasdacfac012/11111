"""Validate the actual C++ exp_interval endpoints against Decimal(100)."""
from decimal import Decimal, localcontext
from pathlib import Path
import subprocess
import sys

binary = sys.argv[1] if len(sys.argv)>1 else "/tmp/pareto_check"
rows = subprocess.check_output([binary,"--expdump"], text=True).splitlines()
P = 1 << 56
max_width = 0
with localcontext() as ctx:
    ctx.prec=100
    for row in rows:
        b,c,r,lo,hi = map(int,row.split(","))
        x=(Decimal(-c)/Decimal(b)-Decimal(r)/Decimal(500000)).exp()*Decimal(P)
        assert lo <= x <= hi, (row,x)
        max_width=max(max_width,hi-lo)
print(f"{len(rows)} C++ intervals independently validated at Decimal precision=100; maximum width={max_width} scaled units ({max_width/P:.3e} unscaled)")
