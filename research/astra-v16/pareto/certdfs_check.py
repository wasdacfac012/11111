"""Small independent truth and paired bounded proof diagnostics on synthetic development inputs."""
import decimal,subprocess,itertools,json,hashlib,random,resource,time,sys
from pathlib import Path
decimal.getcontext().prec=60
D=decimal.Decimal
if __name__=="__main__":exe=Path(sys.argv[1]).resolve()
def generate(t,n,kind):
 z=random.Random(46207151+t*124817)
 ids=list(range(n));ref=z.sample(ids,n);rank={x:i for i,x in enumerate(ref)}
 init=z.randint(1,200000)
 q=[z.randrange(100001) for _ in ids]
 o=[z.randint(0,50000) for _ in ids]
 p=[z.randint(1,10000) for _ in ids]
 h=[z.randint(1,10000) for _ in ids]
 w=[(z.randint(0,i),z.randint(i,n-1)) for i in map(rank.get,ids)]
 pred=[(x,y) for x in ids for y in ids if rank[x]<rank[y] and z.random()<0.17]
 if kind=='small':
    if t%2==0:w=[(0,n-1)]*n
    if t%3==0:pred=[]
    if t%4==0:o=[p[i]*2 for i in ids]
    if t%11==0:o=[0]*n
    if t%13==0:q=[0]*n
 elif kind in ('full','flat'):
    w=[(0,n-1)]*n;pred=[]
    if kind=='flat':o=[p[i]*3 for i in ids]
 elif kind=='chain':
    pred=list(dict.fromkeys(pred+[(ref[i],ref[i+5]) for i in range(n-5)]))
 elif kind=='wide':
    w=[(max(0,rank[i]-n//4),min(n-1,rank[i]+n//4)) for i in ids]
 makezero=kind=='small' and t%17==0
 g=[[0 if i==j or makezero else z.randrange(100001) for j in ids]for i in ids]
 r=[[0 if i==j else (g[i][j]//100 if t%5==2 else z.randrange(1001)) for j in ids]for i in ids]
 def price(seq):
    c=init;s=0
    for x in seq:s+=p[x]*c+o[x]*h[x];c+=o[x]
    return s
 B=price(ref)+(z.choice([0,0,10**8,10**14]) if kind=='small' else 0)
 def merit(seq):
    assert sorted(seq)==ids
    if any(not w[i][0]<=j<=w[i][1] for j,i in enumerate(seq)):return None
    if any(seq.index(i)>seq.index(j)for i,j in pred):return None
    c=price(seq)
    if c>B:return None
    X=sum(q)+sum(g[i][j]for i,j in zip(seq,seq[1:]))
    R=sum(r[i][j]for i,j in zip(seq,seq[1:]))
    return X*(-D(500000*c+B*R)/D(500000*B)).exp()*100/(sum(q)+100000*(n-1))
 def fmt(x):return f'{x//1000}.{x%1000:03d}'
 lines=[f'{n} {init} {B}']+[f'{fmt(q[i])} {o[i]} {p[i]} {h[i]}'for i in ids]
 lines+=[' '.join(map(fmt,row)) for row in g+r]+[str(len(pred))]+[f'{i+1} {j+1}'for i,j in pred+w]
 return ('\n'.join(lines)+'\n').encode(),merit
def cap():resource.setrlimit(resource.RLIMIT_AS,(268435456,268435456))
def run(blob,merit,mode,budget):
 start=time.monotonic()
 try:p=subprocess.run([exe,str(mode),str(budget)],input=blob,capture_output=True,preexec_fn=cap,timeout=4.30)
 except subprocess.TimeoutExpired:return dict(status='timeout',score='0',wall=time.monotonic()-start)
 wall=round(time.monotonic()-start,6)
 r=dict(x.split('=')for x in p.stderr.decode().split() if '=' in x)
 if p.returncode:return dict(status='exit'+str(p.returncode),score='0',wall=wall,log=p.stderr.decode().strip())
 seq=tuple(int(x)-1 for x in p.stdout.split())
 value=merit(seq)
 assert value is not None
 return dict(**r,score=str(value),wall=wall,order=p.stdout.decode().strip())
if __name__=="__main__":
 if len(sys.argv)==2:
  perms=feasible=cases=improve=cuts=extra=crossed=0
  for t in range(140):
     n=2+t%7;blob,merit=generate(t,n,'small')
     best=D(-1)
     for seq in itertools.permutations(range(n)):
        value=merit(seq);perms+=1
        if value is not None:feasible+=1;best=max(best,value)
     r=run(blob,merit,1,3.92)
     assert r['status']=='complete' and D(r['score'])==best,(t,r,best)
     cases+=1;improve+=int(r['records'])>1;cuts+=int(r['cut']);extra+=int(r['extra']);crossed+=int(r['crossed'])
  print(json.dumps(dict(cases=cases,permutations=perms,feasible=feasible,improved=improve,pruned=cuts,extra=extra,crossed=crossed)))
 else:
  for idx,n in enumerate((12,16,20,24,30,36,48)):
     for a,kind in enumerate(('full','flat','chain','wide')):
        t=18000+100*idx+a
        blob,merit=generate(t,n,kind)
        order=[1,0] if "reverse" in sys.argv[3:] else [0,1]
        rows=[None,None]
        for mode in order:rows[mode]=run(blob,merit,mode,float(sys.argv[2]))
        if all(q['status']=='complete' for q in rows):assert rows[0]['score']==rows[1]['score']
        print(json.dumps(dict(case=kind+str(n),seed=46207151+t*124817,sha256=hashlib.sha256(blob).hexdigest(),prices=rows[0],blocks=rows[1])),flush=True)
