from random import Random
import subprocess as sp, tempfile,sys
from pathlib import Path
z=Random(941512)
tot=0
for seed in range(300):
    n=2+seed%7;v=range(n)
    order=z.sample(list(v),n);rank=[order.index(i) for i in v]
    f=[z.randrange(1,10000)for i in v]
    a=[4*i for i in f] if seed%3==0 else [z.randrange(50000)for i in v]
    jobs=[f"{z.randrange(1,100)} {a[i]} {f[i]} 13" for i in v]
    c=sum(f[i]*(1+sum(a[j] for j in order[:rank[i]]))+a[i]*13 for i in v)
    m=[' '.join(str(z.randint(0,lim)/1000) for j in v) for lim in [100000,1000] for i in v]
    ed=[f"{i+1} {j+1}"for i in v for j in v if rank[i]<rank[j] and z.random()<.19]
    win=[f"{z.randint(1,i+1)} {z.randint(i+1,n)}" if seed%2 else f"1 {n}" for i in rank]
    data='\n'.join([f"{n} 1 {c}",*jobs,*m,str(len(ed)),*ed,*win])+'\n'
    with tempfile.NamedTemporaryFile('w')as out:
        print(*(x+1 for x in order),file=out,flush=True)
        x=sp.run([sys.argv[1],out.name,'0',str(1+seed%n),'1',str(1+seed%20)],input=data,text=True,stdout=sp.PIPE,stderr=sp.PIPE)
        assert x.returncode==0,(seed,x.stderr)
        tot+=1
print('PASS',tot,'restricted linear optimum, n=2..8, varying contiguous strings')
