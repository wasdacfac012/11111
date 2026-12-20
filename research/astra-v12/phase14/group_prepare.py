#!/usr/bin/env python3
import sys,pathlib,json
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'phase13'))
from face_joint import load,Oracle,FORB
from face_layered import reduced
for p in sorted((ROOT.parent/'phase13/face_dev').glob('*.bin')):
 if '.direction.' in p.name:continue
 A,D=load(p);root=Oracle().call(A,D);RA,RD=reduced(A,D,root);n=len(D)
 w=np.loadtxt(ROOT.parent/'phase12/dev/witnesses'/f'{p.stem}.out',dtype=np.int64).reshape(-1)-1
 v=np.r_[n,w,n];gap=int(RA[v[:-1],v[1:]].sum()+RD[w,np.arange(n)].sum())
 with (ROOT/'groups_dev'/p.name).open('wb') as f:
  np.array(n,np.int32).tofile(f);RA.astype(np.int64).tofile(f);RD.astype(np.int64).tofile(f);w.astype(np.int32).tofile(f)
 print(p.stem,n,gap,flush=True)
