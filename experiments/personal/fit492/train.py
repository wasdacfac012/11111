from pathlib import Path
import numpy as np
p=Path('edge_fit')
data=sorted(p.glob('*.bin'))
assert len(data)==50
x=[];w=[];rng=np.random.default_rng(654311)
for f in data:
 a=np.fromfile(f,dtype=np.float32).reshape((-1,21))
 keep=(a[:,-1]>0)|(rng.random(len(a))<.055)
 x.append(a[keep]);w.append(np.where(a[keep,-1]>0,1.,1/.055))
x=np.concatenate(x).astype(float)
W=np.concatenate(w)
y=x[:,-1];x=np.ascontiguousarray(x[:,:-1])
assert np.isfinite(x).all()
print('rows',len(y),'labels',sum(y),flush=True)
def fit(reg):
 b=np.zeros(20);b[0]=-4
 for i in range(26):
  z=x@b
  prob=1/(1+np.exp(-z.clip(-60,60)))
  g=x.T@(W*(prob-y))+b*reg
  H=x.T@(x*(W*prob*(1-prob))[:,None])+np.eye(20)*reg
  h=np.linalg.solve(H,g)
  def obj(z,b):return W@(np.logaddexp(0,z)-y*z)+.5*reg*(b@b)
  loss=obj(z,b)
  for k in range(20):
   trial=b-h*2**(-k)
   if obj(x@trial,trial)<=loss:break
  b=trial
  if max(abs(h))<.0001:break
 return b
b=fit(.8)
print('iterations finished',flush=True)
out=','.join(format(a,'.5g')for a in b)
(p/'weights').write_text(out)
print(out)
