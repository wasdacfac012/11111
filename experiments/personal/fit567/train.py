from pathlib import Path
import numpy as np
directory=Path('value_fit')
files=sorted(directory.glob('*.bin'))
assert len(files)==50
data=np.vstack([np.fromfile(p,dtype=np.float32).reshape(-1,21) for p in files])
assert np.isfinite(data).all()
def solve(x):
    reg=3.
    v=np.zeros(x.shape[1])
    for _ in range(15):
        t=1/(1+np.exp(np.clip(x@v,-35,35)))
        g=x.T@t-reg*v
        h=x.T@((t*(1-t))[:,None]*x)+reg*np.eye(x.shape[1])
        d=np.linalg.solve(h,g)
        v+=d
        if np.linalg.norm(d)<1e-9:break
    assert v[0]>0
    return v/v[0]
out=[]
for i in range(3):
    x=data[data[:,0]==i,1:].astype(np.float64)
    print('类型',i,'样本',len(x))
    v=solve(x)
    print(np.round(v,4))
    out.append(','.join(format(q,'.6g') for q in v))
(directory/'weights').write_text('\n'.join(out)+'\n')
