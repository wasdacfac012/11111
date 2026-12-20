"""Independent integer replay of cold and entropy construction routes from archived data."""
from pathlib import Path
from decimal import Decimal as D,getcontext
import json,sys,hashlib,collections
getcontext().prec=60
def parse(path):
 tokens=iter(path.read_bytes().split())
 def take():return int(next(tokens))
 def unit():return int(D(next(tokens).decode())*1000)
 n=take();base=take();budget=take()
 jobs=[(unit(),take(),take(),take())for i in range(n)]
 quality=sum(a[0]for a in jobs)
 gain=[[unit()for j in range(n)]for i in range(n)]
 risk=[[unit()for j in range(n)]for i in range(n)]
 pairs=[(take()-1,take()-1)for _ in range(take())]
 intervals=[(take()-1,take()-1)for i in range(n)]
 assert not list(tokens)
 def replay(order):
    seq=[int(x)-1 for x in order.split()]
    assert sorted(seq)==list(range(n))
    pos=[-1]*n;q=quality;r=0;c=0;load=base
    for i,v in enumerate(seq):
       assert intervals[v][0]<=i<=intervals[v][1]
       pos[v]=i
       if i:q+=gain[seq[i-1]][v];r+=risk[seq[i-1]][v]
       _,o,p,h=jobs[v]
       c+=load*p+o*h;load+=o
    assert all(pos[x]<pos[y]for x,y in pairs)and c<=budget
    return 100*D(q)*(-D(c)/budget-D(r)/500000).exp()/max(1,quality+100000*(n-1))
 return replay
I,F=map(Path,sys.argv[1:3])
cases=collections.defaultdict(list)
for f in sys.argv[3:]:
 for rec in map(json.loads,open(f)):cases[rec['case']].append(rec)
status=collections.Counter()
for name,runs in cases.items():
 p=(I if name.startswith('V')else F)/(name+'.in')
 sig=hashlib.sha256(p.read_bytes()).hexdigest();replay=parse(p)
 for r in runs:
    assert r['sha256']==sig
    score=D(str(r['score']));status[r['status']]+=1
    if r['status']=='OK':assert abs(replay(r['order'])-score)<D('0.000000000060')
    else:assert score==0
print(json.dumps(dict(inputs=len(cases),status=status)))
