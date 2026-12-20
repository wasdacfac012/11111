#!/usr/bin/env python3
"""Create exact reduced matrices for the DSSR development-only diagnostics."""
from pathlib import Path
import sys,subprocess
R=Path(__file__).resolve().parent
sys.path.insert(0,str(R.parent/'phase13'))
from face_joint import Oracle,load
from face_layered import reduced
from dssr_check import dump
cases=['D1-01','D1-03','D1-05','D1-12','DS-04','DS-06','DS-08','DS-11']
if len(sys.argv)!=2 or sys.argv[1] not in ('weak','mature'):raise SystemExit('weak|mature')
mature=sys.argv[1]=='mature'
out=R/'bin'/('mature' if mature else '')
out.mkdir(parents=True,exist_ok=True)
for case in cases:
    if mature:
        path=out/f'{case}.bin'
        inp=R.parent/'phase12/dev/inputs'/f'{case}.in'
        witness=R.parent/'phase13/v47_vs_mixed_dev/r1'/f'{case}.baseline.out'
        with inp.open('rb') as a,(out/f'{case}.root').open('wb') as b,(out/f'{case}.root.log').open('wb') as c:
            subprocess.run([str(R.parent/'phase13/bin/face_root_dump'),str(witness),'2',str(path)],stdin=a,stdout=b,stderr=c,check=True,timeout=10)
    else:path=R.parent/'phase13/face_dev'/f'{case}.bin'
    A,D=load(path);RA,RD=reduced(A,D,Oracle().call(A,D));dump(RA,RD,out/f'{case}.red')
