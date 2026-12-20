from pathlib import Path
import random,itertools,tempfile,subprocess,csv,sys,os,json,math
from decimal import Decimal as D,getcontext
sys.dont_write_bytecode=True
getcontext().prec=70
P=Path(__file__).resolve().parent
os.chdir(P)
def fm(x):return f'{x//1000}.{x%1000:03d}'
def perms(w,L):
 n=len(w)
 yield w
 for seq in [w,w[::-1]]:
    for k in range(2,(n+1)//2+1):
        for p in itertools.combinations(range(n+1),2*k):
            if any(p[j+1]-p[j]>L for j in range(0,2*k,2)):continue
            s=seq[:p[0]]
            for j in range(2,2*k,2):
                s+=seq[p[j]:p[j+1]]+seq[p[j-1]:p[j]]
            s+=seq[p[0]:p[1]]+seq[p[-1]:]
            yield s if seq==w else s[::-1]
def combos(w,L):
  buckets=[[] for _ in w]
  for t in perms(w,L):
    if t==w:continue
    idx=[j for j,x in enumerate(t)if x!=w[j]]; j=idx[0]; k=idx[-1]+1
    buckets[j].append((k,t[j:k]))
  def dfs(i,s):
    yield s
    for j in range(i,len(w)):
        for k,b in buckets[j]:
           yield from dfs(k+1,s[:j]+b+s[k:])
  yield from dfs(0,w)
def main(seed):
 z=random.Random(150460+seed); n=3+seed%8; idx=list(range(n));w=z.sample(idx,n)
 Q=[z.randint(1000,100000)for i in idx];f=[z.randint(1,10000)for i in idx];p=[z.randint(1,10000)for i in idx]
 k=z.choice([0,1,2,4]);o=[k*x for x in f] if (seed//8)%2==0 else [z.randint(0,50000)for i in idx]
 flat=all(o[i]*f[0]==o[0]*f[i]for i in idx)
 g=[[z.randint(0,100000) if i!=j else 0 for j in idx]for i in idx]
 r=[[z.randint(0,1000) if i!=j else 0 for j in idx]for i in idx]
 def val(s):
    cost=sum(f[j]*(100+sum(o[i]for i in s[:t]))+o[j]*p[j] for t,j in enumerate(s))
    X=sum(Q)+sum(g[i][j]for i,j in zip(s,s[1:]))
    risk=sum(r[i][j]for i,j in zip(s,s[1:]))
    return cost,X,risk
 F,H,T=val(w);B=F+z.choice([0,1000000,10**12])
 e=[(i,j) for i in idx for j in idx if w.index(i)<w.index(j) and z.random()<(.15 if seed%3 else 0)]
 win=[(z.randint(0,w.index(i)),z.randint(w.index(i),n-1))if seed%3 else (0,n-1)for i in idx]
 rows=[f'{n} 100 {B}']+[f'{fm(Q[i])} {o[i]} {f[i]} {p[i]}'for i in idx]+[' '.join(map(fm,y))for y in g+r]+[str(len(e))]+[f'{i+1} {j+1}' for i,j in e+win]
 inp=('\n'.join(rows)+'\n').encode()
 L=z.randint(1,n)
 def geom(s):return sorted(s)==idx and all(win[i][0]<=t<=win[i][1] for t,i in enumerate(s)) and all(s.index(i)<s.index(j)for i,j in e)
 def score(s):
    C,X,R=val(s);return D(X)*(-D(C)/B-D(R)/500000).exp()
 top=0;allseq=ok=0
 bestscore=score(w)
 for s in combos(w,L):
    allseq+=1
    if not geom(s):continue
    ok+=1;C,X,R=val(s);d=500000*(X-H)-H*(R-T)
    d=d*B-500000*H*(C-F)
    if C<=B:
        top=max(top,d)
        if d>0:bestscore=max(bestscore,score(s))
 with tempfile.TemporaryDirectory(dir=P)as d:
    v=Path(d)/'w.out';v.write_text(' '.join(str(i+1)for i in w))
    t=subprocess.run(['./combo',str(v),'1',str(L)],input=inp,capture_output=True,check=True)
    info=json.loads(t.stderr)
    out=[int(x)-1 for x in t.stdout.split()]
    assert geom(out) and val(out)[0]<=B and score(out)>=score(w),(seed,out)
    assert score(out)==bestscore,(seed,info,score(out),bestscore)
    assert info['complete'] and top==info['best_tangent'],(seed,info,top)
    return dict(seed=seed,n=n,L=L,flat=flat,allseq=allseq,ok=ok,top=top,improved=score(out)>score(w),blocks=info['picked'])
rows=[main(t)for t in range(192)]
with open('combo_small.csv','w',newline='') as f:
 w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
print('PASS',len(rows),{k:sum(r[k]for r in rows)for k in ('flat','allseq','ok','improved')})
