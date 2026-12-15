"""Deterministic simulation. The witness is verified and then discarded."""
import hashlib, csv, subprocess, tempfile, sys
from pathlib import Path
import numpy as np
def build(p,seed,path):
    i,n=int(p['point']),int(p['n'])
    s=p['family']
    g=np.random.Generator(np.random.PCG64([seed,i]))
    u=g.random
    initial=int(g.integers(5000,195001))
    q=g.integers(15000,99001,size=n)
    a,b,c=g.integers(400,9800,size=(3,n))
    a *= 4
    if s=='flat':
        a=4*b
    if s=='chains':
        a[u(n)<.08]=0
    if s=='scarce':
        b=np.maximum(1,b**2//9800)
    witness=np.argsort(a/b+g.normal(0,{'open':0,'scarce':.035,'chains':1.4,'band':3.5,'flat':2.0}[s],n))
    inv=np.argsort(witness)
    price=int((a*c + b*(initial+np.cumsum(a[witness])[inv]-a)).sum())
    B=int(round(price*float(p['slack'])))
    assert price<=B<=10**15
    w={'open':n,'flat':n//3,'chains':n//2,'scarce':n//5,'band':min(n,10+int(u()*23))}[s]
    l=np.maximum(0,inv-g.integers(w//3,w+1,size=n))
    r=np.minimum(n-1,inv+g.integers(w//3,w+1,size=n))
    edges=set()
    if s=='open':
        l[:]=0;r[:]=n-1
    else:
        if s=='chains':
            k=max(4,n//33)
            color=g.integers(k,size=n)
            for j in range(k):
                line=witness[color==j]
                edges.update(zip(line,line[1:]))
        count=min(n*(n-1)//2,5000,int(n*{'chains':1.12,'band':1.85,'flat':.48,'scarce':.75}[s]))
        while len(edges)<count:
            x,y=sorted(g.integers(n,size=2))
            if x<y:edges.add((witness[x],witness[y]))
    group=g.integers(max(2,n//20),size=n)
    similar=group[:,None]==group
    z=u((n,n))
    if s=='chains':
        z=.70*z+.30*similar
    elif s=='flat':
        z=.65*z+.35*(z>1-min(.5,6/n))
    elif s=='band':
        z=.25*similar+.75*z**1.45
    elif s=='scarce':
        z=.18*u((n,1))+.82*z
    else:
        z=.6*z+.4*(z>1-min(.5,10/n))
    risk=.018+.67*u((n,n))+.12*(1-z)
    if s in ('scarce','open'):risk+=.14*z
    gain=np.rint(z*100000*float(p['strength'])).astype(int)
    risk=np.rint(risk*1000).astype(int)
    np.fill_diagonal(gain,0);np.fill_diagonal(risk,0)
    assert 0<=gain.min()<=gain.max()<=100000 and 0<=risk.min()<=risk.max()<=1000
    with path.open('w',encoding='ascii',newline='\n') as f:
        print(n,initial,B,file=f)
        for x,t,h,y in zip(q,a,b,c):print(f'{x//1000}.{x%1000:03d}',t,h,y,file=f)
        for mat in (gain,risk):
            np.savetxt(f,mat*0.001,fmt='%.3f')
        print(len(edges),file=f)
        for x,y in sorted(edges):print(x+1,y+1,file=f)
        for x,y in zip(l,r):print(x+1,y+1,file=f)
    with tempfile.NamedTemporaryFile('w') as f:
        print(*(witness+1),file=f);f.flush()
        out=subprocess.check_output(['./local_scorer',path,f.name],text=True)
        assert f'cost: {price} / {B}' in out
    return price,q.sum()/1000
def manifest(folder):
    files=sorted(Path(folder).glob('*.in'))
    assert len(files)==25
    return ''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+str(f)+'\n' for f in files)
if __name__=='__main__':
    folder=Path(sys.argv[1]);folder.mkdir(exist_ok=True)
    for p in csv.DictReader(open('profiles.csv')):
        build(p,int(sys.argv[2]),folder/f"{int(p['point']):02}.in")
    sums=manifest(folder)
    fp=Path(str(folder)+'.sha256')
    if fp.exists():assert fp.read_text()==sums
    else:fp.write_text(sums)
