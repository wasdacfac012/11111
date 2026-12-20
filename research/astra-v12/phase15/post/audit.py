#!/usr/bin/env python3
"""Post-hoc B01 price bounds. Neither formal scores nor solvers are modified."""
from pathlib import Path
import csv,hashlib,json,os,sys,subprocess,time,traceback,concurrent.futures
from decimal import Decimal as D,getcontext
getcontext().prec=80
P=Path(__file__).resolve().parent
os.chdir(P)
B=P.parent/'bench'/'B01'
A=B/'formal'
I=B/'blind'/'inputs'
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def rows(f):
 with open(f)as h:return list(csv.DictReader(h))
def ident(row):return row['case']+'.'+row['solver']
def witness(row):return A/('r'+row['round'])/(ident(row)+'.out')
runs=rows(A/'audited_runs.csv')
comparisons=rows(A/'comparison.csv')
assert len(comparisons)==37 and len(runs)==148
def data(m):
 c=m['case'];v=I/(c+'.in');rs=[r for r in runs if r['case']==c]
 assert len(rs)==4 and sha(v)==m['sha256']
 for t in rs:assert t['status']=='OK' and sha(witness(t))==t['out_sha256']
 a=max(rs,key=lambda r:D(r['decimal_score']));h=witness(a)
 return c,v,rs,a,h
def actions(m):
 c,v,rs,a,h=data(m)
 h=os.path.relpath(h);n=int(m['n'])
 if D(a['decimal_score'])==0:
    t=v.read_text().split()
    assert all(D(t[3+4*i])==0 for i in range(n))
    assert all(D(x)==0 for x in t[3+4*n:3+4*n+n*n])
    yield 'zero',[]
    return
 yield 'joint',['./joint',h]
 yield 'pair',['./pair',h,'350','2.65']
 if m['type'].startswith('tight'):
    nb=24 if n>=380 else 40 if n>=260 else 64 if n>=170 else 112
    yield 'joint14',['./joint',h,'10',str(nb),'0','0','60','14000000','2.75']
 if m['type'].startswith('flat'):
    yield 'cutfast',['../bench/cutfast',h,'16','5','85','10','0']
def process(cpu):
 cpu=int(cpu);os.sched_setaffinity(0,{cpu})
 for m in comparisons[cpu::2]:
    c,v,rs,a,h=data(m)
    for alg,cmd in actions(m):
       d=P/'raw'/c;d.mkdir(exist_ok=True,parents=True)
       file=d/(alg+'.json')
       if file.is_file():continue
       st=time.monotonic()
       if cmd:
          proc=subprocess.run(cmd,input=v.read_bytes(),capture_output=True)
          code=proc.returncode;out=proc.stdout;err=proc.stderr
       else:
          code=0;out=b'0\n';err=b'all task qualities and all adjacency gains are zero\n'
       secs=time.monotonic()-st
       (d/(alg+'.out')).write_bytes(out);(d/(alg+'.err')).write_bytes(err)
       record=dict(case=c,method=alg,cmd=cmd,input=os.path.relpath(v),sha256=sha(v),cpu=cpu,witness=os.path.relpath(h),witness_sha256=sha(h),witness_decimal=a['decimal_score'],exit=code,wall_s=secs,binary_sha256=sha(cmd[0])if cmd else '',stdout_sha256=hashlib.sha256(out).hexdigest(),stderr_sha256=hashlib.sha256(err).hexdigest())
       file.write_text(json.dumps(record,indent=2)+'\n')
       print(c,alg,code,'%.3f'%secs,flush=True)
if __name__=='__main__':
 assert os.sched_getaffinity(0)=={0,1}
 with concurrent.futures.ProcessPoolExecutor(2)as pool:list(pool.map(process,[0,1]))
