from pathlib import Path
import numpy as np
p=Path('edge_fit')
data=sorted(p.glob('*.bin'))
assert len(data)==50
rng=np.random.default_rng(112046)
x=[];w=[]
for f in data:
 a=np.fromfile(f,dtype=np.float32).reshape((-1,21))
 keep=(a[:,-1]>0)|(rng.random(len(a))<.023)
 x.append(a[keep]);w.append(np.where(a[keep,-1]>0,1.,1/.023))
x=np.concatenate(x)
W=np.concatenate(w)
y=x[:,-1].astype('d')
x=np.ascontiguousarray(x[:,:-1].T)
assert np.all(np.isfinite(x))
print('rows',len(y),'mass',round(sum(y)),flush=True)
# 分出足够多高收益的档位，同时保留没有特征差异的情况
values=[];bins=[]
for j,a in enumerate(x):
 q=np.unique(np.quantile(a,np.linspace(.01,.99,39)))
 q=np.rint(q*4096).astype('int32')
 q=np.unique(q[(q>-32767)&(q<32767)])
 values.append(q)
 bins.append(np.searchsorted(q,a*4096,side='left').astype('i'))
z=np.full(len(y),-5.0)
allparts=[]
for b in range(32):
 prob=1/(1+np.exp(-z))
 g=W*(y-prob);h=W*prob*(1-prob)
 cell=np.zeros(len(y),dtype=np.int32)
 tree=[]
 for depth in range(4):
    best=-1e30
    for j in rng.choice(np.arange(1,20),13,replace=False):
        n=len(values[j])+1
        loc=cell*n+bins[j]
        shape=(1<<depth,n)
        G=np.bincount(loc,weights=g,minlength=n<<depth).reshape(shape).cumsum(1)
        H=np.bincount(loc,weights=h,minlength=n<<depth).reshape(shape).cumsum(1)
        dG=G[:,[-1]]-G;dH=H[:,[-1]]-H
        score=(G*G/(H+5)+dG*dG/(dH+5)).sum(0)[:-1]
        if len(score) and score.max()>best:
            cut=score.argmax()
            best=score[cut];node=(int(j),int(values[j][cut]))
    j,v=node
    tree+=node
    cell=(cell<<1)+(x[j]*4096>v)
 a=np.bincount(cell,weights=g,minlength=16)/(np.bincount(cell,weights=h,minlength=16)+5.)
 leaf=np.rint(.34*np.clip(a,-2.2,2.2)*4096).astype(int)
 z+=leaf[cell]/4096
 tree+=list(leaf)
 allparts.append('{'+','.join(map(str,tree))+'}')
 if b%4==3:print(b,round(W@(np.logaddexp(0,z)-y*z),3),flush=True)
(p/'weights_boost').write_text(',\n'.join(allparts))
