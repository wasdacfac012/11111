import math, random, subprocess as sp, pathlib, itertools as it, sys, tempfile
z=random.Random(45261541);exe=pathlib.Path(sys.argv[1]).resolve()
checked=valid=changed=strict=0
with tempfile.TemporaryDirectory() as d:
  for t in range(350):
    a,b=z.randrange(2,5),z.randrange(2,5);n=a+b+1
    u=list(range(n));z.shuffle(u);L=z.randint(500,2000)
    i,j=z.randrange(a),z.randrange(a+1,n)
    start=list(u);hybrid=list(start);hybrid[i],hybrid[j]=hybrid[j],hybrid[i]
    pos={x:k for k,x in enumerate(start)}
    e=[(x,y)for x,y in it.combinations(start,2)if z.random()<.11]
    lo=[max(0,pos[h]-z.randrange(n))for h in range(n)]
    hi=[min(n-1,pos[h]+z.randrange(n))for h in range(n)]
    if t%3==0:lo=[0]*n;hi=[n-1]*n
    o=[z.randrange(101)for _ in u];p=[z.randrange(1,90)for _ in u]
    q=[z.randrange(1,90)for _ in u];g=[[z.randrange(101)for _ in u]for _ in u];r=[[z.randrange(1001)for _ in u]for _ in u]
    for h in range(n):g[h][h]=r[h][h]=0
    def bill(x):return L*sum(p)+sum(o)+sum(o[v]*p[w] for k,v in enumerate(x)for w in x[k+1:])
    B=bill(start)+z.randrange(1000)
    def score(x):
       if len(x)!=n or set(x)!=set(u):return -math.inf
       ix={a:b for b,a in enumerate(x)}
       if any(not lo[v]<=k<=hi[v]for k,v in enumerate(x))or any(ix[v]>=ix[w]for v,w in e):return -math.inf
       C=bill(x)
       if C>B:return -math.inf
       G=sum(g[v][w]for v,w in zip(x,x[1:]))
       R=sum(r[v][w]for v,w in zip(x,x[1:]))
       return math.log(G+sum(q))-C/B-R/500000
    anchor=pathlib.Path(d)/'warm';anchor.write_text(' '.join(str(x+1)for x in start)+'\n')
    best=score(start)
    for x,y in it.product(it.permutations(hybrid[:a]),it.permutations(hybrid[a+1:])):
       now=score((*x,hybrid[a],*y));checked+=1
       if math.isfinite(now):valid+=1;best=max(best,now)
    inp='\n'.join([f'{n} {L} {B}']+[f'{q[h]} {o[h]} {p[h]} 1'for h in range(n)]
                 +[' '.join(map(str,row))for row in g]+[' '.join(f'{v/1000:.3f}'for v in row)for row in r]
                 +[str(len(e))]+[f'{v+1} {w+1}'for v,w in e]+[f'{lo[h]+1} {hi[h]+1}'for h in range(n)])+'\n'
    rr=sp.run([exe,anchor,'2','97',f'{i}:{j}:0:{a}:{a+1}:{n}'],input=inp,capture_output=True,text=True,check=True,timeout=3)
    ans=[int(v)-1 for v in rr.stdout.split()]
    assert abs(score(ans)-best)<1e-11,(t,rr.stderr,best,score(ans))
    strict+=score(start)+1e-10<best;changed+=ans!=start
print('PASS 350 fixed cross-exchange fixtures; enumerated',checked,'valid',valid,'strict improvements',strict,'changed',changed)
