"""Build controlled 500-job nonlinear tie/gap instances. No stored orders used."""
import decimal,sys,subprocess,tempfile,hashlib,json,time,resource
from pathlib import Path
from support_metrics import certificate
sup,meet,scorer,fixtures=map(lambda p:Path(p).resolve(),sys.argv[1:])
def lim():resource.setrlimit(resource.RLIMIT_AS,(262144*1024,262144*1024))
def make(f,loss):
    n=500
    with f.open('w') as h:
        print(n,1,5000,file=h)
        for _ in range(n):print('20.000 0 1 1',file=h)
        for mat in range(2):
            for i in range(n):
                row=['0.000']*n
                if i%2==1:
                    value=([20010-loss,667] if i==1 else [30000,1000])[mat]
                    row[i-1]=f'{value//1000}.{value%1000:03d}'
                print(' '.join(row),file=h)
        print(0,file=h)
        for i in range(n):print(i//2*2+1,i//2*2+2,file=h)
def run(f,s):
    start=time.monotonic()
    proc=subprocess.run([s,'3.90'],input=f.read_bytes(),capture_output=True,preexec_fn=lim,timeout=4.30)
    wall=time.monotonic()-start
    assert proc.returncode==0,proc.stderr
    out=root/'route.out';out.write_bytes(proc.stdout)
    score=subprocess.check_output([scorer,f,out],text=True).split('points: ')[1].strip()
    return dict(score=score,order=proc.stdout.decode().strip(),wall_s=round(wall,6),stderr=proc.stderr.decode().strip())
with tempfile.TemporaryDirectory() as d:
    root=Path(d)
    cases=[fixtures/'small.in',fixtures/'product.in']
    for loss in [0,1,3,4,29]:
        f=root/f'tie{loss}.in';make(f,loss);cases.append(f)
    for f in cases:
        rec=dict(case=f.name,hash=hashlib.sha256(f.read_bytes()).hexdigest(),support=run(f,sup),exact=run(f,meet))
        lines=f.read_text().splitlines();n=int(lines[0].split()[0])
        den=sum(int(decimal.Decimal(row.split()[0])*1000) for row in lines[1:n+1])+100000*(n-1)
        mode,cap=certificate(rec['support']['stderr'],den)
        gap=float(rec['exact']['score'])-float(rec['support']['score'])
        assert 0<=gap<=float(cap)+1.1e-10
        print(json.dumps(dict(mode=mode,gap=round(gap,10),cap=float(cap),exactCap=str(cap),**rec)),flush=True)
