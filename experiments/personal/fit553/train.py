from pathlib import Path
import numpy as np
p=Path('value_fit')
files=sorted(p.glob('*.bin'))
assert len(files)==50
x=np.concatenate([np.fromfile(f,dtype=np.float32).reshape(-1,13)for f in files]).astype(float)
assert np.isfinite(x).all() and len(x)>10000
y=x[:,-1];x=np.ascontiguousarray(x[:,:-1])
b=np.linalg.solve(x.T@x+np.eye(12)*10,x.T@y)
out=','.join(format(v,'.6g') for v in b)
(p/'weights').write_text(out)
print('files',sum(f.stat().st_size>0 for f in files),'rows',len(y),out)
