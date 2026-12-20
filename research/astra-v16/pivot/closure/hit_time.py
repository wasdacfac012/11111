"""Exact finite-horizon compressed chain decoder, compared with explicit dense recurrence."""
import numpy as np,json
rng=np.random.default_rng(392015302)
worst=0.;tests=entries=0
for n in range(3,10):
 for rank in (1,2,3):
    v=rng.random((n,rank,n));u=rng.random((n,n,rank))
    v*=rng.random((n,1,n))>.13
    v[:,:,0]+=1.e-4
    v/=v.sum(axis=2,keepdims=True);u/=u.sum(axis=2,keepdims=True)
    p=u@v
    chains=[list(range(i,n,3))for i in range(3)]
    dense=[];compressed=[]
    for c in chains:
       m=len(c);f=np.zeros((n,m+1));f[:,m]=1
       dense.append(f)
       b=np.zeros((1,m+1));b[:,m]=1;compressed.append(b)
    for t in range(n-1,-1,-1):
       later=u[t+1]if t+1<n else np.ones((n,1))
       shared=v[t]@later
       for idx,c in enumerate(chains):
          f=dense[idx];b=compressed[idx]
          local=f.copy();local[c,:]=0
          for i,y in enumerate(c):local[y,i]=f[y,i+1]
          dense[idx]=p[t]@local
          g=(shared-v[t][:,c]@later[c])@b
          for i,y in enumerate(c):g[:,i]+=v[t][:,y]*(later[y]@b[:,i+1])
          compressed[idx]=g
          err=np.max(abs(dense[idx]-u[t]@g));worst=max(worst,float(err))
          entries+=dense[idx].size;tests+=1
assert worst<1.e-12
print(json.dumps(dict(instances=21,tests=tests,entries=entries,maximum_error=worst)))
