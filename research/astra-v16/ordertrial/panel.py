"""New independent five ordinary cases and a four by three resource-stress grid."""
import csv,hashlib,subprocess,sys,os
from pathlib import Path
import numpy as np
d=Path(__file__).resolve().parent
sys.path.insert(0,str(d/'../validation'))
import generate
seed_ordinary=736281950
seed_grid=302918743
root=Path(sys.argv[1]).resolve()
os.chdir(root)
folder=Path('panel')
folder.mkdir()
for name in ['regular','grid']:(folder/name).mkdir()
profiles=list(csv.DictReader((d/'../validation/profiles.csv').open()))
for i in [14,15,17,4,12]:
    item=profiles[i-1]
    generate.build(item,seed_ordinary,folder/'regular'/(item['family']+'.in'))
def build(a,b,ppm,density,target):
    g=np.random.Generator(np.random.PCG64([seed_grid,a,b]))
    n=[260,320,390,460][(a+b)%4]
    initial=int(g.integers(1,200001))
    o=g.integers(1,50001,n,dtype=np.int64)
    price=g.integers(100,10001,n,dtype=np.int64)
    out=g.integers(1,10001,n,dtype=np.int64)
    quality=g.integers(1000,100001,n,dtype=np.int64)
    smith=np.argsort(o/price,kind="stable")
    ranks=np.argsort(smith)
    jitter=np.clip(g.normal(0,1.7,n),-4.5,4.5)
    witness=np.argsort(ranks+jitter,kind="stable")
    pos=np.argsort(witness)
    def cost(order):
        return int(np.dot(price[order],initial+np.cumsum(o[order])-o[order])+np.dot(o,out))
    base=cost(smith);c=cost(witness);budget=c+c*ppm//1000000
    low=np.maximum(0,pos-g.integers(n//8,n//3+1,n))
    high=np.minimum(n-1,pos+g.integers(n//8,n//3+1,n))
    i,j=np.triu_indices(n,1)
    x,y=witness[i],witness[j]
    inversions=np.where(o[x]*price[y]>o[y]*price[x])[0]
    forced=g.choice(inversions,size=min(len(inversions),max(3,n//31)),replace=False)
    edges={(int(x[k]),int(y[k]))for k in forced}
    assert len(edges)>=1
    required=min(5000,round(n*density))
    for k in g.permutation(len(i)):
        if len(edges)>=required:break
        edges.add((int(x[k]),int(y[k])))
    assert c>base and budget<=10**15
    z=g.random((n,n))
    risk=.73*g.random((n,n))+.23*(z if (a+b)%2 else 1-z)
    gain=np.rint(z*100000).astype(np.int32)
    risk=np.rint(risk*1000).astype(np.int32)
    np.fill_diagonal(gain,0);np.fill_diagonal(risk,0)
    with target.open('x',encoding='ascii',newline='\n')as f:
        print(n,initial,budget,file=f)
        for i in range(n):
            q=quality[i]
            print(f'{q//1000}.{q%1000:03d}',o[i],price[i],out[i],file=f)
        for matrix in (gain,risk):np.savetxt(f,matrix*.001,fmt='%.3f')
        print(len(edges),file=f)
        for u,v in sorted(edges):print(u+1,v+1,file=f)
        for u,v in zip(low,high):print(u+1,v+1,file=f)
    tmp=target.with_suffix('.witness')
    try:
        with tmp.open('x')as f:print(*(witness+1),file=f)
        score=subprocess.check_output(['./local_scorer',target,tmp],text=True)
        assert 'valid: yes' in score and f'cost: {c} / {budget}' in score
    finally:tmp.unlink(missing_ok=True)
    return [target.stem,n,ppm,density,len(edges),len(forced),base,c,budget]
with (folder/'grid.csv').open('x',newline='')as f:
    w=csv.writer(f);w.writerow(['name','n','ppm','m_over_n','edges','forced_inversions','smith','witness','cap'])
    for a,ppm in enumerate([70,250,900,3000]):
        for b,density in enumerate([.7,3,9]):
            w.writerow(build(a,b,ppm,density,folder/'grid'/f'cell{a+1}{b+1}.in'))
files=sorted(folder.glob('*/*.in'))
assert len(files)==17
(folder/'inputs.sha256').write_text(''.join(hashlib.sha256(i.read_bytes()).hexdigest()+'  '+str(i.relative_to(folder))+'\n'for i in files))
