from pathlib import Path
from subprocess import run,check_output
import csv,time,os,sys,resource
root=Path(os.getenv('ASTRA_WORK','../../scratch')).resolve();root.mkdir(parents=True,exist_ok=True)
inputs=Path(os.getenv('ASTRA_INPUTS',str(root/'I'/'inputs'))).resolve()
def transform(variant):
 s=Path('inherit.cpp' if variant else 'emit.cpp').read_text()
 if not variant:
    i=s.index('    auto vv=bestSol;')
    j=s.index('   if(m->Dhi',i)
    s=s[:i]+s[j:]
 s=s.replace('trial<40','trial<6')
 f=root/f'fix{variant}.cpp'
 f.write_text(s)
 run(['g++','-O3','-std=c++17','-march=native','-DTRACE',str(f),'-o',str(f.with_suffix(''))],check=True)
for variant in [0,1]:
 transform(variant)
scorer=Path(os.getenv('ASTRA_SCORER',str(root/'Astra_research'/'reproduce'/'local_scorer'))).resolve()
def pre():
 resource.setrlimit(resource.RLIMIT_AS,(262144*1024,262144*1024))
def solve(case,variant,out):
 p=root/'s03'/'inputs'/('S03-'+case[1:]+'.in') if case.startswith('S') else inputs/('V'+case+'.in')
 tag=out/(case+str(variant))
 with open(p,'rb') as f,open(tag.with_suffix('.out'),'wb') as a,open(tag.with_suffix('.log'),'wb') as b:
  before=resource.getrusage(resource.RUSAGE_CHILDREN)
  start=time.monotonic()
  proc=run([str(root/f'fix{variant}'),'240','15076213'],stdin=f,stdout=a,stderr=b,preexec_fn=pre)
  wall=time.monotonic()-start
  after=resource.getrusage(resource.RUSAGE_CHILDREN)
  cpu=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime
 if proc.returncode:return [0,cpu,wall,'error']
 report=check_output([scorer,p,tag.with_suffix('.out')],text=True)
 tag.with_suffix('.verdict').write_text(report)
 return [float(report.split()[-1]),round(cpu,5),round(wall,5),'OK']
out=Path('fixed6')
out.mkdir(exist_ok=True)
w=csv.writer(sys.stdout)
w.writerow(['case','base','candidate','delta','cpu0','cpu1','wall0','wall1','status0','status1'])
for idx,case in enumerate(('005','008','009','010','013','017','053','063','073')):
 r={v:solve(case,v,out) for v in [idx%2,1-idx%2]}
 w.writerow([case,r[0][0],r[1][0],round(r[1][0]-r[0][0],10)]+[r[v][k] for k in (1,2,3) for v in [0,1]])
 sys.stdout.flush()
