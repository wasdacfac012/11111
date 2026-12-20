from pathlib import Path
import csv,subprocess as sp,resource,time,sys
root=Path('../../../scratch').resolve()
score=root/'Astra_research/reproduce/local_scorer'
b=sys.argv[1] if len(sys.argv)>1 else 'tree'
def limit():resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
w=csv.writer(sys.stdout)
w.writerow(['case','score','wall','cpu','loops','slope','status'])
for i in ('002 003 012 018 021 058 059' if b.startswith('flat') else '005 008 009 010 013 017 053 063 073').split():
    f=root/f'I/inputs/V{i}.in'
    out=root/f'{b}{i}.out'
    a=resource.getrusage(resource.RUSAGE_CHILDREN)
    with open(f,'rb')as fi,open(out,'wb') as fo:
        t=time.monotonic()
        p=sp.run([root/'dcoupled','90','15076213'],stdin=fi,stdout=fo,stderr=sp.PIPE,preexec_fn=limit)
        t=time.monotonic()-t
    z=resource.getrusage(resource.RUSAGE_CHILDREN)
    status='OK'
    cycles,slope=0,0
    v=0
    if p.returncode==0:
      r=sp.run([score,f,out],capture_output=True,text=True)
      if not r.stdout.startswith('valid: yes'):status='invalid'
      else:v=float(r.stdout.split()[-1])
    else:status=f'error{p.returncode}'
    (root/f'{b}{i}.log').write_bytes(p.stderr)
    for line in p.stderr.decode().splitlines():
       if line.startswith('loops '):cycles,slope=line.split()[1::2]
    w.writerow([i,v,round(t,5),round(z.ru_utime+z.ru_stime-a.ru_utime-a.ru_stime,5),cycles,slope,status])
    sys.stdout.flush()
