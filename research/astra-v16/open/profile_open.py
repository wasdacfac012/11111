import os,numpy as np
for k in (5,8,9):
 d=np.fromstring(open(f'../../scratch/I/inputs/V{k:03}.in').read(),sep=' ');n,p,B=d[:3];n=int(n); d=d[3:]; q,t,f,u=d[:4*n].reshape(n,4).T;d=d[4*n:];g,r=d[:2*n*n].reshape(2,n,n)
 perm=np.fromstring(open(f'../../scratch/warm/{k:03}.out').read(),sep=' ',dtype=int)-1
 H=q.sum()+g[perm[:-1],perm[1:]].sum();w=g-r*0.002*H
 s=np.argsort(t/f);rank=np.argsort(s)
 rem=np.multiply.outer(t,f);fixed=u@t+p*f.sum()
 def price(x):return fixed+np.triu(rem[np.ix_(x,x)],1).sum()
 print(k,n, f'H={H:.2f} B={B:.2e} smith={price(s)/B:.6f} real={price(perm)/B:.6f} delta={(price(perm)-price(s))*H/B/n:.3f}')
 print('rank displacement',np.percentile(np.abs(rank[perm]-np.arange(n)),[25,50,75,90,98,100]))
 a=w[perm[:-1],perm[1:]];print('edges risk/gain',r[perm[:-1],perm[1:]].mean(),g[perm[:-1],perm[1:]].mean(),a.mean(),np.percentile(a,[0,1,10,50,90,99,100]),'best',w.max(1).mean());print('ranks',np.percentile((w[perm[:-1],:]>=a[:,None]).sum(1),[25,50,75,90,98,100]))
