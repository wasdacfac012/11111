"""Rebuild offline C++ proof and independently check the archived score.
Use --archive to check the archived log instead of rerunning the proof."""
from decimal import Decimal as D, getcontext
from pathlib import Path
import argparse, hashlib, resource, subprocess, tempfile
here=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--archive',action='store_true')
args=p.parse_args()
getcontext().prec=70
for line in (here/'clock_manifest.sha256').read_text().splitlines():
    digest,name=line.split()
    assert hashlib.sha256((here/name).read_bytes()).hexdigest()==digest,name
def milli(s):
    x=D(s)*1000
    assert x==int(x)
    return int(x)
it=iter((here/'S03-24.in').read_text().split())
n,initial,budget=(int(next(it)) for _ in range(3))
jobs=[(milli(next(it)),int(next(it)),int(next(it)),int(next(it))) for _ in range(n)]
gain,risk=[[[milli(next(it)) for _ in range(n)] for _ in range(n)] for _ in range(2)]
edges=[(int(next(it))-1,int(next(it))-1) for _ in range(int(next(it)))]
windows=[(int(next(it))-1,int(next(it))-1) for _ in range(n)]
assert next(it,None) is None
anchor=[int(x)-1 for x in (here/'S03-24.anchor').read_text().split()]
assert sorted(anchor)==list(range(n))
pos={j:i for i,j in enumerate(anchor)}
assert all(pos[u]<pos[v] for u,v in edges)
assert all(lo<=pos[i]<=hi for i,(lo,hi) in enumerate(windows))
C=sum((initial*p+o*c) for q,o,p,c in jobs)
C+=sum(jobs[u][1]*jobs[v][2] for u in anchor for v in anchor if pos[u]<pos[v])
assert C<=budget
Q=sum(j[0] for j in jobs)
G,R=[sum(m[i][j] for i,j in zip(anchor,anchor[1:])) for m in (gain,risk)]
H=Q+G
s=100*D(H)/(Q+100000*(n-1))*(-D(C)/budget-D(R)/500000).exp()
target=10**10*G//H-20000*R+(-10**10*C//budget)
def limit():
    resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
if args.archive:
    log=(here/'proof.log').read_text()
else:
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'cert'
        subprocess.run(['g++','-O3','-std=c++17','-march=native',here/'cert.cpp','-o',exe],check=True)
        with (here/'S03-24.in').open('rb') as src:
            r=subprocess.run([exe,here/'S03-24.anchor','165','prove','3000000000',here/'S03-24.prices','1'],
                             stdin=src,preexec_fn=limit,check=True,capture_output=False,text=True,stdout=subprocess.PIPE)
        log=r.stdout
rows={l.split()[0]:l.split()[1:] for l in log.splitlines() if l.strip()}
assert [int(x) for x in rows['target'][::2]]==[target,H,Q,R,C,budget,165,1]
assert rows['out'][1]!='FAIL' and int(rows['out'][5])==0
assert rows['tangent_excess_count']==['0']
lo,hi=map(D,rows['GLOBAL_OPTIMUM'])
assert lo<=s<=hi
print('archived log checked' if args.archive else 'recomputed proof checked')
print('nodes',rows['out'][2],'leaves',rows['out'][3])
print('points',s)
print('certified score interval',lo,hi)
# A strict integer separation below the witness means ties are searched too.
from fractions import Fraction
gap=10**10*(Fraction(G,H)-Fraction(R,500000)-Fraction(C,budget))-target
assert gap>0 and int(rows['out'][3])==1 and int(rows['out'][5])==0
print('strict separation in integer objective units',gap)
print('unique optimal permutation for this input')
