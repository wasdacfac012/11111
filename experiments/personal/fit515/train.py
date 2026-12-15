from pathlib import Path
import numpy as np
p=Path('phase_fit')
files=sorted(p.glob('*.bin'))
assert len(files)==50
a=np.concatenate([np.fromfile(f,dtype=np.float32).reshape((-1,17)) for f in files]).astype(float)
assert np.isfinite(a).all()
y=a[:,16]
x=np.ascontiguousarray(a[:,:16])
b=np.zeros(16)
for j in range(14):
 t=x@b
 z=1./(1.+np.exp(-t.clip(-60,60)))
 g=x.T@(y-z)-1.4*b
 h=x.T@(x*(z*(1-z))[:,None])+1.4*np.eye(16)
 d=np.linalg.solve(h,g)
 b+=d
 if np.linalg.norm(d)<1.e-8:break
out=','.join(format(v,'.6g')for v in b)
(p/'weights').write_text(out)
print(sum(f.stat().st_size>0 for f in files),len(y),out)
