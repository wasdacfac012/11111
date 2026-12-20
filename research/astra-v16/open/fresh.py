"""Deterministic independent multichain development set for second.py."""
from pathlib import Path
import sys,os,csv,subprocess as sp,resource,time,hashlib
here=Path(__file__).resolve().parent
root=Path(os.getenv('ASTRA_WORK',str(here/'../../scratch'))).resolve();root.mkdir(parents=True,exist_ok=True)
src=Path(os.getenv('ASTRA_GENERATOR',str(root/'Astra_research'/'reproduce'))).resolve()
scorer=src/'local_scorer'
def compile_variant(v):
 text=(here/f'chain{v}.cpp').read_text().replace('o.passes=1;o.freeEnd','o.passes=2;o.freeEnd')
 f=root/f'two{v}.cpp';f.write_text(text)
 sp.run(['g++','-O3','-std=c++17','-march=native','-DLIMITWORK=1600',f,'-o',root/f'chain{v}'],check=True)
def generate(path):
 sys.path.insert(0,str(src))
 import generate
 profiles=[p for p in csv.DictReader((src/'profiles.csv').open())if p['family']=='chains']
 allrows=[(seed,p) for seed in [186770391,196810921] for p in profiles]
 for index,n in enumerate((160,240,300,360)):
    allrows.append((186770391,dict(n=n,point=51+index,family='chains',slack=[1.08,1.15,1.4,1.65][index],strength=[.98,.86,.92,.97][index])))
 path.mkdir(parents=True,exist_ok=True);os.chdir(src)
 w=csv.writer((here/'fresh/manifest.csv').open('w'))
 w.writerow(['name','seed','point','n','slack','strength','sha256'])
 for i,(seed,p) in enumerate(allrows):
    name='M%02d'%(i+1)
    f=path/(name+'.in')
    generate.build(p,seed,f)
    w.writerow([name,seed,p['point'],p['n'],p['slack'],p['strength'],hashlib.sha256(f.read_bytes()).hexdigest()])
 os.chdir(here)
def pre():resource.setrlimit(resource.RLIMIT_AS,(256<<20,256<<20))
def run(f,v):
 tag=here/'fresh'/(f.stem+'_'+str(v))
 with open(f,'rb') as inp,open(tag.with_suffix('.out'),'wb') as a,open(tag.with_suffix('.log'),'wb') as b:
   old=resource.getrusage(resource.RUSAGE_CHILDREN);t=time.monotonic()
   p=sp.run([root/f'chain{v}','240','15076213'],stdin=inp,stdout=a,stderr=b,preexec_fn=pre)
   new=resource.getrusage(resource.RUSAGE_CHILDREN)
   wall=time.monotonic()-t;cpu=new.ru_utime+new.ru_stime-old.ru_utime-old.ru_stime
 if p.returncode:return (0.,cpu,wall,'error')
 r=sp.run([scorer,f,tag.with_suffix('.out')],capture_output=True,text=True)
 tag.with_suffix('.verdict').write_text(r.stdout+r.stderr)
 if r.returncode or not r.stdout.startswith('valid: yes'):return (0.,cpu,wall,'invalid')
 return (float(r.stdout.split()[-1]),cpu,wall,'OK')
if __name__=='__main__':
 os.chdir(here);out=here/'fresh';out.mkdir(exist_ok=True)
 path=root/'matrixdevelopment'/'inputs'
 if '--reuse' not in sys.argv:
    for v in (0,4):compile_variant(v)
 for v in (0,4):
    target=(here/f'chain{v}.cpp').read_text().replace('o.passes=1;o.freeEnd','o.passes=2;o.freeEnd')
    assert (root/f'two{v}.cpp').read_text()==target
 if '--existing' not in sys.argv:generate(path)
 w=csv.writer(sys.stdout);w.writerow(['case','base','candidate','delta','cpu0','cpu4','wall0','wall4','status0','status4'])
 for i,m in enumerate(csv.DictReader((out/'manifest.csv').open())):
    f=path/(m['name']+'.in');assert hashlib.sha256(f.read_bytes()).hexdigest()==m['sha256']
    r={v:run(f,v)for v in ([0,4]if i%2==0 else [4,0])}
    w.writerow([m['name'],r[0][0],r[4][0],round(r[4][0]-r[0][0],10)]+[r[v][k]for k in (1,2,3)for v in (0,4)])
    sys.stdout.flush()
