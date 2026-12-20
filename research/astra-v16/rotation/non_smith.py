"""Independent development fixtures with non-Smith but certified feasible orders."""
from pathlib import Path
import os,sys,random,subprocess,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'validation'))
import stress
os.chdir(Path(sys.argv[1]).resolve())
out=Path('nonsmith')
out.mkdir()
stress.SEED=234130123
fixture=[(180,50),(240,200),(260,500),(300,90),(330,350),(360,700),(390,120),(420,1000),(450,250),(490,50)]
rows=['case,n,ppm,seed,smith,witness,budget,forced,sha256']
for k,(n,ppm) in enumerate(fixture,1):
    seed=stress.SEED+7*k
    rng=random.Random(seed)
    inp=out/f'case{k:02}.in'
    _,_,smith,_=stress.build(k,n,'near_budget',inp)
    data=inp.read_text().splitlines()
    _,initial,_=map(int,data[0].split())
    jobs=[list(map(int,line.split()[1:]))for line in data[1:n+1]]
    v=sorted(range(n),key=lambda i:jobs[i][0]/jobs[i][1])
    old={x:i for i,x in enumerate(v)}
    # Reverse short disjoint runs at random locations. Every reversed run
    # receives an explicit precedence edge incompatible with the Smith order.
    forced=[]
    cursor=0
    while cursor<n-8:
        z=rng.randint(2,5)
        s=cursor+rng.randint(0,2)
        u,w=v[s],v[s+z-1]
        if jobs[u][0]*jobs[w][1]<jobs[u][1]*jobs[w][0]:
            forced.append((w,u))
            v[s:s+z]=reversed(v[s:s+z])
        cursor=s+z+rng.randint(4,12)
    inv={x:i for i,x in enumerate(v)}
    assert forced and all(inv[i]<inv[j] and old[i]>old[j]for i,j in forced)
    ne=int(data[3*n+1]);e=set(forced)
    for line in data[3*n+2:3*n+2+ne]:
        a,b=(int(t)-1 for t in line.split())
        e.add((a,b)if inv[a]<inv[b]else(b,a))
    bounds=[]
    for x,line in enumerate(data[-n:]):
        a,b=map(int,line.split())
        bounds.append((min(a,inv[x]+1),max(b,inv[x]+1)))
    cost=0;tok=initial
    for i in v:
        o,p,q=jobs[i]
        cost+=p*tok+o*q;tok+=o
    assert cost>smith
    budget=cost+cost*ppm//1000000
    with inp.open('w')as f:
        print(n,initial,budget,file=f)
        print('\n'.join(data[1:3*n+1]),file=f)
        print(len(e),file=f)
        for i,j in sorted(e):print(i+1,j+1,file=f)
        for i,j in bounds:print(i,j,file=f)
    witness=inp.with_suffix('.witness')
    witness.write_text(' '.join(str(x+1)for x in v)+'\n')
    answer=subprocess.check_output(['./local_scorer',inp,witness],text=True)
    assert 'valid: yes' in answer and f'cost: {cost} / {budget}' in answer
    witness.unlink()
    rows.append(f'{inp.stem},{n},{ppm},{seed},{smith},{cost},{budget},{len(forced)},'+hashlib.sha256(inp.read_bytes()).hexdigest())
(out/'metadata.csv').write_text('\n'.join(rows)+'\n')
