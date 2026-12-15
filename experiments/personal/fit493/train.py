from pathlib import Path
import numpy as np
p=Path('node_fit')
files=sorted(p.glob('*.bin'))
assert len(files)==50
a=np.concatenate([np.fromfile(f,dtype=np.float32).reshape((-1,21)) for f in files]).astype(float)
x=a[:,:20]
y=a[:,20]
w=np.ones(len(y))
for k in range(6):
 b=np.linalg.solve(x.T@(w[:,None]*x)+.6*np.eye(20),x.T@(w*y))
 w=np.minimum(1.,.086/(np.abs(x@b-y)+1e-7))
out=','.join(format(a,'.5g')for a in b)
(p/'weights').write_text(out)
print(len(y),out)
