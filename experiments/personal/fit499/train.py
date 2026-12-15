from pathlib import Path
import numpy as np
p=Path('order_fit')
files=sorted(p.glob('*.bin'))
assert len(files)==50
a=np.concatenate([np.fromfile(f,dtype=np.float32).reshape((-1,16)) for f in files]).astype(float)
assert a[-1,14]<0
ok=a[:,14]>=0
y=a[ok,14]
x=a[ok,:14]
k=np.flatnonzero(np.r_[True,~ok[:-1]][ok])
assert np.all(np.add.reduceat(y,k)==1.)
count=np.diff(np.r_[k,len(y)])
b=np.zeros(14)
for j in range(10):
 z=x@b
 z=np.exp(z-np.maximum.reduceat(z,k).repeat(count))
 z/=np.add.reduceat(z,k).repeat(count)
 u=z[:,None]*x
 m=np.add.reduceat(u,k,axis=0)
 g=(y-z)@x-.38*b
 h=x.T@u-m.T@m+.38*np.eye(len(b))
 d=np.linalg.solve(h,g)
 b+=d*min(1.,4./(1e-15+np.max(np.abs(d))))
out=','.join(format(v,'.6g')for v in b)
(p/'weights').write_text(out)
print(np.sum([f.stat().st_size>0 for f in files]),len(count),len(y),out)
