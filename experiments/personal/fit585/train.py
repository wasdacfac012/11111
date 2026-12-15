from pathlib import Path
import numpy as np
p=Path('edge_fit')
files=sorted(p.glob('*.bin'))
assert len(files)==50
data=np.concatenate([np.fromfile(a,np.float32).reshape(-1,18,21) for a in files])
data=data[data[:,:,20].sum(1)>0]
assert np.isfinite(data).all()
print('有标签的候选列表',len(data),flush=True)
rng=np.random.default_rng(68525)
gain=np.array([1,3,2,4,5,2,5,3,2,5,1,1,2,3,2,2,2,3,4,1])
x=data[:,:,:20]*gain
y=data[:,:,20].astype(float)
present=x[:,:,0]>0
target=y/y.sum(1,keepdims=True)
W=rng.standard_normal((20,12))*.27
h=rng.standard_normal(12)*.39
v=np.zeros(20);v[1]=4;v[2]=1.8
params=[W,h,v]
first=[np.zeros_like(a) for a in params]
second=[np.zeros_like(a) for a in params]
t=0
for epoch in range(22):
    perm=rng.permutation(len(x))
    loss=0
    for i in range(0,len(perm),512):
        a=perm[i:i+512]
        X=np.ascontiguousarray(x[a].reshape(-1,20))
        raw=X@W
        f=1/(1+np.abs(raw));z=raw*f
        score=(z@h+X@v).reshape(-1,18)
        score[~present[a]]=-1.e6
        vals=np.exp(score-score.max(1,keepdims=True))
        prob=vals/vals.sum(1,keepdims=True)
        loss-=(np.log(1.e-22+prob)*target[a]).sum()
        d=((prob-target[a])/len(a)).ravel()
        grads=[X.T@((d[:,None]*h)*(f*f)),z.T@d,X.T@d]
        t+=1
        for u,du,m,s in zip(params,grads,first,second):
            du+=.00016*u
            m*=.9;m+=.1*du;s*=.99;s+=.01*du*du
            u-=(.016*(1-epoch/26))*m/(1-.9**t)/(np.sqrt(s/(1-.99**t))+1.e-7)
    print(epoch,round(loss/len(x),5),flush=True)
q=np.concatenate([(W*gain[:,None]).T.ravel(),h,v*gain])
assert np.abs(q).max()<31 and len(q)==272
(p/'weights').write_text(','.join(map(str,np.rint(1024*q).astype(int)))+'\n')
