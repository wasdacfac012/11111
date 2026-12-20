"""Developer-only cases, never consumes frozen inputs. Paths given explicitly."""
import sys, hashlib, json, tempfile, subprocess, csv, resource, time, random
from pathlib import Path
exe,scorer,I,S,H=map(lambda x:Path(x).resolve(),sys.argv[1:6])
def lim():
    resource.setrlimit(resource.RLIMIT_AS,(262144*1024,262144*1024))
def make(f,w):
    z=random.Random(415100+w)
    n=500
    order=z.sample(range(n),n)
    p=[z.randint(300,7000) for i in order];o=[z.randint(0,40000) for i in order]
    init=12000
    cost=sum(pi*(init+sum(o[order[j]] for j in range(order.index(i))))+o[i]*2700 for i,pi in enumerate(p))
    budget=cost*6//5
    def fmt(x):return f'{x//1000}.{x%1000:03d}'
    with f.open('w') as h:
        print(n,init,budget,file=h)
        for i in range(n):print(fmt(z.randint(10000,95000)),o[i],p[i],2700,file=h)
        for m in (100000,1000):
            for i in range(n):print(' '.join(fmt(z.randint(0,m) if i!=j else 0) for j in range(n)),file=h)
        step=w//2+2
        pred=[(i,j) for i,j in zip(order,order[step:])]
        print(len(pred),file=h)
        for i,j in pred:print(i+1,j+1,file=h)
        for i in range(n):
            k=order.index(i)
            print(1+max(0,k-w//2),1+min(n-1,k+(w-1)//2),file=h)
def run(f,out):
    name=f.stem
    begin=time.monotonic()
    try:
        proc=subprocess.run([exe,'3.90','audit',*sys.argv[6:]],input=f.read_bytes(),capture_output=True,timeout=4.3,preexec_fn=lim)
    except subprocess.TimeoutExpired:
        return dict(name=name,error='timeout')
    wall=time.monotonic()-begin
    rec=dict(name=name,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),wall_s=round(wall,6),exit=proc.returncode,stderr=proc.stderr.decode().strip())
    if not proc.returncode:
        out.write_bytes(proc.stdout)
        s=subprocess.run([scorer,f,out],capture_output=True,text=True)
        assert s.returncode==0 and 'valid: yes' in s.stdout
        rec.update(score=s.stdout.split('points: ')[1].strip(),order=proc.stdout.decode().strip())
    return rec
with tempfile.TemporaryDirectory() as d:
    root=Path(d)
    cases=[I/f'V{i:03d}.in' for i in [4,7,19,27,66,68]]+[S/f'S03-{i:02d}.in' for i in [9,16,20]]+[H/'small.in',H/'product.in']
    for w in (5,7,9,11,13,15,17):
        f=root/f'activ{w}.in';make(f,w);cases.append(f)
    for f in cases:print(json.dumps(run(f,root/'ans.out')),flush=True)
