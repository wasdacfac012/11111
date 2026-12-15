from pathlib import Path
import numpy as np
p=Path('pos_fit')
files=sorted(p.glob('*.bin'))
assert len(files)==50
a=np.concatenate([np.fromfile(f,dtype=np.float32).reshape((-1,27)) for f in files]).astype(float)
x=a[:,:24]
y=a[:,24:]
def fit(z):return np.linalg.solve(x.T@x+.1*np.eye(24),x.T@z.mean(axis=1))
b=fit(y)
c=fit(np.abs(y-(x@b)[:,None]))
out=','.join(format(a,'.5g')for a in np.r_[b,c])
(p/'weights').write_text(out)
print(len(y),out)
