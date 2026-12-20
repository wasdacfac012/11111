"""Fraction of the excess budget still uncommitted at route quartiles.
Measured in physical route order, independent of search orientation.
"""
from pathlib import Path
import csv,zipfile,sys
root=Path(__file__).resolve().parent
def read(b):return [int(x)-1 for x in b.split()]
def account(inp,p):
    lines=inp.read_text().splitlines();n,T,B=map(int,lines[0].split())
    o=[];f=[];base=0
    for row in lines[1:n+1]:
       _,a,b,c=row.split();a,b,c=map(int,(a,b,c))
       o.append(a);f.append(b);base+=T*b+a*c
    base+=sum(min(o[a]*f[b],o[b]*f[a])for a in range(n)for b in range(a))
    available=B-base;assert available>0
    paid=[0]
    for t,x in enumerate(p):
       paid.append(paid[-1]+sum(max(0,o[x]*f[y]-o[y]*f[x])for y in p[t+1:]))
    assert paid[-1]<=available
    return ['%.10f'%((available-paid[h*n//4])/available)for h in range(1,5)]
with zipfile.ZipFile(root/'development_routes.zip')as a,(root/'wallet.csv').open('w')as f:
 w=csv.writer(f);w.writerow(['case','method','q1','q2','q3','q4'])
 for d in ('001','009','014','016','022','023'):
    for folder in ('anchors','direct','twoside','reserve','forward'):
       path=root/folder/(d+'.out')
       if folder=='anchors':route=read(a.read('anchors/'+d+'.out'))
       elif path.exists()and path.read_text().strip():route=read(path.read_bytes())
       else:continue
       w.writerow(['V'+d,folder,*account(Path(sys.argv[1])/('V'+d+'.in'),route)])
