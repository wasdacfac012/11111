from pathlib import Path
import csv,zipfile,math
from decimal import Decimal as D
def check(raw,route):
 f=iter(raw.splitlines())
 n,initial,budget=map(int,next(f).split())
 p=[int(x)-1 for x in route.split()]
 assert sorted(p)==list(range(n))
 rank=[p.index(i) for i in range(n)]
 q=0;o=[];fee=[];bill=0
 for i in range(n):
   a,b,c,d=next(f).split()
   q+=int(D(a.decode())*1000)
   o.append(int(b));fee.append(int(c));bill+=int(d)*int(b)
 amount=initial
 for i in p:bill+=amount*fee[i];amount+=o[i]
 assert bill<=budget
 values=[]
 for j in range(2):
   v=0
   for i in range(n):
      row=next(f).split();assert len(row)==n
      if rank[i]+1<n:v+=int(D(row[p[rank[i]+1]].decode())*1000)
   values.append(v)
 for _ in range(int(next(f))):
    a,b=map(int,next(f).split());assert rank[a-1]<rank[b-1]
 for i in range(n):
    lo,hi=map(int,next(f).split());assert lo<=rank[i]+1<=hi
 return D(100*(q+values[0]))/D(q+100000*(n-1))*(-D(bill)/budget-D(values[1])/500000).exp()
with zipfile.ZipFile('parents.zip') as z:
 for r in csv.DictReader(open('ledger_bench.csv')):
    assert r['status']=='OK';c=r['case']
    path=next(p for p in z.namelist() if p.startswith(c+'.') and p.endswith('.in'))
    orig=check(z.read(path),z.read(path[:-2]+'pool').splitlines()[0])
    ans=check(z.read(path),Path(c+'.k1').read_bytes())
    assert abs(D(r['score'])-ans)<D('1e-10') and abs(D(r['anchor'])-orig)<D('1e-10')
    print(c,orig,ans,ans-orig)
