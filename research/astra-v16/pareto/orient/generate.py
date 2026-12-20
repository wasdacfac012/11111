"""Development inputs with inversions of different widths and known affordable witnesses."""
import math,random,hashlib,subprocess,tempfile,sys
from pathlib import Path
root,scorer=map(lambda x:Path(x).resolve(),sys.argv[1:3]);root.mkdir(exist_ok=True)
print('case,n,seed,block,edges,witness,budget,sha256')
for idx,n in enumerate([128,200,264,328,416,500]):
 seed=72611973+7927*idx;rng=random.Random(seed)
 name=f'fresh{idx:02}'
 jobs=[(rng.randrange(1,100001),rng.randrange(1,50001),rng.randrange(1,10001),rng.randrange(1,10001))for i in range(n)]
 seq=sorted(range(n),key=lambda i:jobs[i][1]/jobs[i][2])
 init=rng.randint(1,200000)
 b=[4,9,16,5,10,6][idx]
 e=set()
 for x in range(0,n,b):
    group=seq[x:x+b]
    rng.shuffle(group);seq[x:x+b]=group
    for i,y in enumerate(group):
       for z in group[i+1:]:
          if rng.random()<.27:e.add((y,z))
 for k in range(n*[1,4,6,4,7,4][idx]):
    i,j=sorted(rng.sample(range(n),2));e.add((seq[i],seq[j]))
 w=[None]*n;load=init;c=0
 for i,t in enumerate(seq):
    q,o,p,h=jobs[t];c+=load*p+o*h;load+=o
    d=n//6
    if idx==3:d=4
    w[t]=(max(1,i+1-rng.randint(2,d)),min(n,i+1+rng.randint(2,d)))
 B=c+c*25//10**6
 def fmt(x):return f'{x//1000}.{x%1000:03}'
 rows=[f'{n} {init} {B}']+[' '.join(map(str,[fmt(q),o,p,h]))for q,o,p,h in jobs]
 for m in [100000,1000]:
    rows+=[' '.join(fmt(rng.randint(0,m)if i!=j else 0)for j in range(n))for i in range(n)]
 rows+=[str(len(e))]+[f'{x+1} {y+1}'for x,y in sorted(e)]+[f'{l} {h}'for l,h in w]
 p=root/(name+'.in');p.write_text('\n'.join(rows)+'\n')
 with tempfile.NamedTemporaryFile()as a:
    a.write((' '.join(str(x+1)for x in seq)+'\n').encode());a.flush()
    s=subprocess.check_output([scorer,p,a.name],text=True);assert f'cost: {c} / ' in s and 'valid: yes' in s
 print(name,n,seed,b,len(e),c,B,hashlib.sha256(p.read_bytes()).hexdigest(),sep=',',flush=True)
