"""Attribution of log-score difference by four rank blocks.
Usage: python3 quarters.py I_inputs_directory
"""
from pathlib import Path
from decimal import Decimal as D,getcontext
import sys,zipfile,csv
getcontext().prec=40
root=Path(__file__).resolve().parent
def num(x):return int(D(x)*1000)
def order(b):return [int(i)-1 for i in b.split()]
def compare(path,anchor,trial):
 lines=path.read_text().splitlines()
 n,T,B=map(int,lines[0].split());Q=0;o=[];f=[]
 for x in lines[1:n+1]:
    a,b,c,_=x.split();Q+=num(a);o.append(int(b));f.append(int(c))
 gain=[list(map(num,x.split()))for x in lines[n+1:2*n+1]]
 risk=[list(map(num,x.split()))for x in lines[2*n+1:3*n+1]]
 def parts(q):
    assert sorted(q)==list(range(n))
    g=[0]*4;r=g.copy();b=g.copy()
    for t,x in enumerate(q):
      for h,y in enumerate(q[:t]):
         d=max(0,o[y]*f[x]-o[x]*f[y])
         b[4*t//n]+=d;b[4*h//n]+=d
         if h==t-1:
            for i in [4*t//n,4*h//n]:
               g[i]+=gain[y][x];r[i]+=risk[y][x]
    return g,r,b
 x=parts(anchor);y=parts(trial)
 X=D(Q)+D(sum(x[0]))/2;Y=D(Q)+D(sum(y[0]))/2
 H=(Y-X)/(Y.ln()-X.ln())if X!=Y else X
 res=[]
 for t in range(4):
   g,r,c=[D(y[j][t]-x[j][t])/2 for j in range(3)]
   row=[g/H,-r/500000,-c/B]
   res.append([str(100*v) for v in row+[sum(row)]])
 return res
with zipfile.ZipFile(root/'development_routes.zip')as archive,(root/'quarters.csv').open('w')as f:
 w=csv.writer(f);w.writerow('case,solver,quarter,gain_log,risk_log,bill_log,delta_100log'.split(','))
 for d in ('001','009','014','016','022','023'):
    q=order(archive.read('anchors/'+d+'.out'))
    for folder in ('direct','twoside','reserve','forward'):
       path=root/folder/(d+'.out')
       if not path.exists()or not path.read_text().strip():continue
       rows=compare(Path(sys.argv[1])/('V'+d+'.in'),q,order(path.read_bytes()))
       print(d,folder,*[round(float(v[-1]),5)for v in rows])
       for i,z in enumerate(rows,1):w.writerow(['V'+d,folder,i,*z])
