import numpy as np,sys
from pathlib import Path
sys.path.insert(0,'phase12')
import benchmark as b
for t in '01 02 03 07 08 10 11 14 15 19 21 24'.split():
 root=Path('phase15')
 p=b.read_problem(str(root/'s03'/('S03-'+t+'.in')))
 r=np.array(list(map(int,(root/'bench/dev/r1'/('S03-'+t+'.fused.out')).read_text().split())))-1
 a=np.array(p.gain)[np.ix_(r,r)];rr=np.array(p.risk)[np.ix_(r,r)]
 h=np.sum(p.quality)+np.diagonal(a,1).sum()
 w=a-h*rr/500000.
 obs=np.diagonal(w,1);n=p.n
 d=np.array(p.out)/np.array(p.pin);target=np.argsort(np.argsort(d))[r]
 dur=np.array(p.win)[r]-np.arange(n)[:,None]
 print(t,'n',n,'moving',np.round(np.percentile(np.abs(np.diff(target)),[10,50,90]),0),'windows',np.round(np.percentile(np.abs(dur),[5,20,50]),0),'gain_loss quantiles',np.round(np.percentile(np.max(w[:-1,:],axis=1)-obs,[10,50,90,99,100]),0), 'rank avg',np.round(np.mean(np.sum(w[:-1]>obs[:,None],axis=1)),1))
