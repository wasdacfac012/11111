from pathlib import Path
import numpy as np
p=Path('edge_fit')
files=sorted(p.glob('*.bin'))
assert len(files)==50
raw=[]
offset=0
for file in files:
    d=np.fromfile(file,np.float32).reshape(-1,23)
    d[:,21:]+=offset
    offset=1+int(d[:,21:].max())
    raw.append(d)
D=np.concatenate(raw).astype(np.float64)
assert np.isfinite(D).all()
gain=np.array([1,3,2,4,5,2,5,3,2,5,1,1,2,3,2,2,2,3,4,1])
x=D[:,:20]*gain
y=D[:,20]
u,v=D[:,21:].astype(np.int32).T
print('节点',offset,'候选',len(y),'命中次数',int(y.sum()),flush=True)
rng=np.random.default_rng(14897041)
W=rng.standard_normal((20,10))*.22
hidden=rng.standard_normal(10)*.29
direct=np.zeros(20)
direct[1]=4.
direct[2]=1.9
alpha=np.full(6,.68)
par=[W,hidden,direct,alpha]
def fg(A,b,U,V,par):
    W,h,d,t=par
    H=A@W
    R=1/(1+abs(H))
    Z=H*R
    s=Z@h+A@d
    ops=[]
    for a,key in zip(t,[U,V]*3):
        e=np.exp(s)
        c=np.bincount(key,weights=e)[key]
        l=np.log(c)
        ops.append((key,e/c,l))
        s=s-a*l
    e=np.exp(s)
    loss=0.
    delta=np.zeros_like(s)
    for key in (U,V):
        c=np.bincount(key,weights=e)[key]
        tot=np.bincount(key,weights=b)[key]
        loss+=b@(np.log(c)-s)
        delta+=e/c*tot-b
    da=np.zeros_like(t)
    for i in range(len(ops)-1,-1,-1):
        key,w,l=ops[i]
        da[i]=-delta@l
        delta-=t[i]*w*np.bincount(key,weights=delta)[key]
    g=[A.T@((delta[:,None]*h[None,:])*R*R),Z.T@delta,A.T@delta,da]
    scale=2*b.sum()
    return loss/scale,[a/scale for a in g]
z=len(raw[0])
sample=x[:z],y[:z],u[:z],v[:z]
grad=fg(*sample,par)[1]
for j in range(len(par)):
    vec=rng.standard_normal(par[j].shape)
    def check(s):
        pars=list(par)
        pars[j]=pars[j]+s*vec
        return fg(*sample,pars)[0]
    assert abs((check(1e-6)-check(-1e-6))*5e5-np.sum(grad[j]*vec))<1e-6
m=[np.zeros_like(a) for a in par]
r=[np.zeros_like(a) for a in par]
s=0
bounds=np.cumsum([0]+list(map(len,raw)))
for epoch in range(20):
    loss=0.
    for g in rng.permutation(25):
        a,b=bounds[2*g],bounds[2*g+2]
        l,grad=fg(x[a:b],y[a:b],u[a:b],v[a:b],par)
        loss+=l
        s+=1
        for i,(q,d) in enumerate(zip(par,grad)):
            m[i]=.9*m[i]+.1*d
            r[i]=.99*r[i]+.01*d*d
            q-=(.023 if epoch<15 else .007)*(m[i]/(1-.9**s))/(np.sqrt(r[i]/(1-.99**s))+1e-7)
        alpha[:]=np.clip(alpha,.04,1.3)
    print(epoch,round(loss/25,6),np.round(alpha,3),flush=True)
out=np.r_[((W*gain[:,None]).T).flatten(),hidden,direct*gain,alpha]
assert np.max(abs(out))<31.9 and np.isfinite(out).all()
(p/'weights').write_text(','.join(map(str,np.rint(out*1024).astype(int)))+'\n')
